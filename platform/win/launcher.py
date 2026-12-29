"""Windows 本地模式启动器：建环境 → 写配置 → 起 API + worker → 开浏览器。

设计原则：

* 只用标准库（建 venv 之前本机可能什么都没有）
* 不碰 ``config/base.yaml``：Windows 的路径/执行方式写到 ``config/windows.yaml``
  这一层 profile 里，远程模式的那份配置原样保留
* 任何一步失败都把「下一步该敲什么命令」打出来，不要静默退出

常用命令（在 platform 目录下）::

    python win\\launcher.py check            # 体检：Python/依赖/配置/数据目录/端口
    python win\\launcher.py install          # 装 Web 层依赖（fastapi 等，很小）
    python win\\launcher.py install-analysis # 装分析绘图依赖（scanpy 等，较大）
    python win\\launcher.py config           # 重写 config/windows.yaml
    python win\\launcher.py start            # 默认：起服务并打开页面
    python win\\launcher.py stop             # 停掉上次启动的进程
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import webbrowser
from pathlib import Path

PLATFORM = Path(__file__).resolve().parents[1]   # .../platform
REPO = PLATFORM.parent                            # .../<仓库根>
VENV = PLATFORM / ".venv"
VENV_PY = VENV / "Scripts" / "python.exe"
# 离线安装包（0.3.27 起）自带 Python 运行时，不建 venv、不联网装依赖。
# 判据只看 runtime/python.exe 在不在——源码部署和旧包没有它，行为完全不变。
BUNDLED_PY = REPO / "runtime" / "python.exe"   # 安装包根下 runtime/（与 platform/ 同级）
DEMO_FLAG = PLATFORM / "demo.flag"


def _bundled() -> bool:
    return BUNDLED_PY.exists()


def _py() -> Path:
    """真正要用的 Python：离线安装包用内置的，否则用 venv 的。"""
    return BUNDLED_PY if _bundled() else VENV_PY


def _demo() -> bool:
    """演示版（只读）：安装器选了「演示版」时写入 demo.flag。"""
    return DEMO_FLAG.exists()
RUNS = PLATFORM / "runs"
PID_FILE = RUNS / "win_launcher.json"
PROFILE_FILE = PLATFORM / "config" / "windows.yaml"
# 演示数据放在仓库根的 data/（安装包带的就是这一份）；
# 老部署把原始数据放在 platform/data/raw 下，那里存在时继续用它。
_DATA_REPO = REPO / "data"
DATA_ROOT = _DATA_REPO if _DATA_REPO.is_dir() else PLATFORM / "data" / "raw"
IMAGE_SETS = PLATFORM / "data" / "image_sets"

WEB_MODULES = ("fastapi", "uvicorn", "yaml", "pydantic_settings", "paramiko",
               "numpy", "pandas")
ANALYSIS_MODULES = ("numpy", "pandas", "scipy", "sklearn", "scanpy", "anndata",
                    "matplotlib", "umap", "leidenalg", "celltypist", "tifffile",
                    "skimage", "PIL")

# pythonw.exe 启动的启动器没有控制台。此时任何 console 子进程（内嵌 python.exe
# 做依赖探测、taskkill 停服务）只要没带 CREATE_NO_WINDOW，Windows 都会给它新建
# 一个控制台窗口，表现为安装后自动启动与托盘退出时黑框一闪而过。
_NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0) if sys.platform == "win32" else 0


# ---------------------------------------------------------------- 基础工具

_HEADLESS = False
_LOG_PATH: Path | None = None


def _say(msg: str = "") -> None:
    print(msg, flush=True)


def _install_headless_logging() -> Path | None:
    """无控制台模式（pythonw.exe / 桌面快捷方式）：把启动器输出写进日志文件。

    快捷方式用 runtime/pythonw.exe 启动时 sys.stdout/stderr 是 None，print 会静默丢弃；
    重定向到 platform/runs/launcher.log，用户排错时能直接看。
    """
    global _LOG_PATH
    try:
        RUNS.mkdir(parents=True, exist_ok=True)
        log = RUNS / "launcher.log"
        if log.exists() and log.stat().st_size > 4 * 1024 * 1024:
            try:
                log.replace(RUNS / "launcher.old.log")
            except OSError:
                pass
        stream = open(log, "a", encoding="utf-8", buffering=1)
        sys.stdout = stream
        sys.stderr = stream
        _LOG_PATH = log
        return log
    except OSError:
        return None


def _error_box(title: str, text: str) -> None:
    """无控制台模式下的失败提示：pythonw 没有黑窗口，错误只能弹框 + 写日志。"""
    if sys.platform != "win32" or not _HEADLESS:
        return
    try:
        import ctypes

        ctypes.windll.user32.MessageBoxW(
            0, text, title, 0x10 | 0x40000)  # MB_ICONERROR | MB_TOPMOST
    except Exception:  # noqa: BLE001 - 弹框失败不影响退出码
        pass


def _utf8_stdout() -> None:
    """控制台按 UTF-8 输出，避免 GBK 下 emoji/长破折号直接抛 UnicodeEncodeError。"""
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:  # noqa: BLE001 - 老 Python / 重定向时忽略
            pass


def _posix(p: Path) -> str:
    """配置里统一写正斜杠：YAML 不用转义，脚本和 subprocess 都认。"""
    return str(p).replace("\\", "/")


def _run(cmd: list[str], timeout: int = 3600, quiet: bool = False) -> tuple[int, str]:
    """跑一个命令并回显输出（长任务需要用户看到进度）。

    ``quiet=True`` 用于内部探测（版本号、模块存在性）：不打印命令行，
    因为探测用的 ``-c`` 代码是多行的，打出来会淹没真正的结论。
    """
    if not quiet:
        shown = " ".join(cmd)
        _say("$ " + (shown if len(shown) <= 200 else shown[:200] + " …"))
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=timeout,
                           creationflags=_NO_WINDOW)
    except FileNotFoundError:
        return 127, f"找不到可执行文件：{cmd[0]}"
    except subprocess.TimeoutExpired:
        return 124, f"超时（>{timeout}s）：{' '.join(cmd)}"
    out = ((p.stdout or "") + (p.stderr or "")).strip()
    if out and not quiet:
        _say(out[-4000:])
    return p.returncode, out


def _ensure_pip(py: Path) -> bool:
    """没有 pip 的环境很常见（uv 建的 venv 默认不带），先补上再装包。"""
    rc, _ = _run([str(py), "-m", "pip", "--version"], timeout=120, quiet=True)
    if rc == 0:
        return True
    _say("当前环境没有 pip，先补一个（python -m ensurepip）…")
    rc, out = _run([str(py), "-m", "ensurepip", "--upgrade"], timeout=600, quiet=True)
    if rc != 0:
        _say("补 pip 失败：" + out[-600:])
        _say("手动处理：用 python -m venv 重建环境，或先装 pip（get-pip.py）")
        return False
    rc, _ = _run([str(py), "-m", "pip", "--version"], timeout=120, quiet=True)
    return rc == 0


def _pip(py: Path, *args: str, timeout: int = 3600) -> int:
    """``pip install`` 的薄封装：统一参数、必要时先补 pip。"""
    if not _ensure_pip(py):
        return 1
    return _run([str(py), "-m", "pip", "install", "--disable-pip-version-check",
                 "--no-input", *args], timeout=timeout)[0]


def _check_modules(py: Path, modules: tuple[str, ...]) -> list[str]:
    """返回缺失的模块名（列表为空即全部就绪）。"""
    code = ("import importlib, json, sys\n"
            "miss=[]\n"
            "for m in sys.argv[1:]:\n"
            "    try: importlib.import_module(m)\n"
            "    except Exception: miss.append(m)\n"
            "print(json.dumps(miss))\n")
    rc, out = _run([str(py), "-c", code, *modules], timeout=180, quiet=True)
    if rc != 0:
        return list(modules)
    for line in reversed(out.splitlines()):
        line = line.strip()
        if line.startswith("["):
            try:
                return list(json.loads(line))
            except ValueError:
                break
    return list(modules)


def _version_of(py: Path) -> str:
    rc, out = _run([str(py), "-c",
                    "import sys;print('%d.%d.%d' % sys.version_info[:3])"],
                   timeout=60, quiet=True)
    return out.splitlines()[-1].strip() if rc == 0 and out.strip() else "?"


def _port_free(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            s.bind(("127.0.0.1", port))
            return True
        except OSError:
            return False


def _healthy(port: int, timeout: float = 1.0) -> bool:
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/v1/health",
                                    timeout=timeout) as r:
            return r.status == 200
    except (urllib.error.URLError, OSError):
        return False


# ---------------------------------------------------------------- 选解释器 / 建 venv

def pick_python() -> tuple[list[str], str]:
    """选一个适合做分析的解释器：3.12 > 3.11 > 3.13 > 3.10。

    ``numba``（umap-learn / scanpy 的依赖）在新版本 Python 上跟进最慢，所以
    优先 3.12/3.11；只有 3.13 时也能跑，只是提示一句。
    """
    cands = [["py", "-3.12"], ["py", "-3.11"], ["py", "-3.13"],
             ["py", "-3.10"], ["py", "-3"], ["python"], ["python3"]]
    found: list[tuple[str, list[str], str]] = []
    for cmd in cands:
        try:
            p = subprocess.run(cmd + ["-c", "import sys;print('%d.%d' % sys.version_info[:2])"],
                               capture_output=True, text=True, timeout=20,
                               creationflags=_NO_WINDOW)
        except (FileNotFoundError, subprocess.TimeoutExpired):
            continue
        ver = (p.stdout or "").strip().splitlines()[-1] if p.stdout.strip() else ""
        if p.returncode == 0 and re.fullmatch(r"3\.\d{1,2}", ver):
            found.append((ver, cmd, shutil.which(cmd[0]) or cmd[0]))
    if not found:
        raise SystemExit("没有找到可用的 Python。请先安装 Python 3.12："
                         "https://www.python.org/downloads/windows/（勾选 Add to PATH）")
    order = {"3.12": 0, "3.11": 1, "3.13": 2, "3.10": 3}
    found.sort(key=lambda x: (order.get(x[0], 9), x[0]))
    ver, cmd, exe = found[0]
    minor = int(ver.split(".")[1]) if "." in ver else 0
    if int(ver.split(".")[0]) < 3 or minor < 10:
        raise SystemExit(f"Python {ver} 太旧，需要 3.10+（推荐 3.12）")
    if minor >= 13:
        _say(f"提示：当前 Python {ver}，scanpy/numba 在 3.13 上偶有安装问题。"
             "若后面装不上，装个 Python 3.12 再重跑本脚本。")
    _say(f"选用 Python {ver}（{exe}）")
    return cmd, ver


def ensure_venv(force: bool = False) -> Path:
    if _bundled():
        return BUNDLED_PY          # 自带运行时，不需要也不该建 venv
    if VENV_PY.exists() and not force:
        return VENV_PY
    if force and VENV.exists():
        _say(f"删除旧环境：{VENV}")
        shutil.rmtree(VENV, ignore_errors=True)
    if not VENV_PY.exists():
        cmd, _ = pick_python()
        _say(f"创建虚拟环境：{VENV}")
        rc, out = _run(cmd + ["-m", "venv", str(VENV)], timeout=600)
        if rc != 0 or not VENV_PY.exists():
            raise SystemExit("创建虚拟环境失败。请确认 Python 安装完整（含 venv 模块）。\n"
                             + out[-800:])
    return VENV_PY


def ensure_web_deps(auto: bool = True) -> bool:
    py = _py()
    missing = _check_modules(py, WEB_MODULES)
    if not missing:
        return True
    _say(f"缺少 Web 依赖：{', '.join(missing)}")
    if _bundled():
        # 离线安装包的依赖已在包里，缺了只能是安装损坏/被杀软删了文件
        _say("内置运行时不完整，请重新运行安装程序（或把被杀毒软件隔离的文件恢复）。")
        return False
    if not auto:
        _say(f"请先运行：{_posix(py)} -m pip install -e .")
        return False
    _say("正在安装（首次会下载若干包，约 1-3 分钟）…")
    rc = _pip(py, "-e", ".", timeout=3600)
    if rc != 0:
        rc = _pip(py, "fastapi", "uvicorn[standard]", "pydantic",
                  "pydantic-settings", "jinja2", "httpx", "pyyaml", "paramiko",
                  "numpy", "pandas",
                  timeout=3600)
    return rc == 0 and not _check_modules(py, WEB_MODULES)


# ---------------------------------------------------------------- 配置

CONFIG_TEMPLATE = """\
# Windows 本地模式（由 platform/win/launcher.py 生成，可手改但重新生成会覆盖）
#
# 与 base.yaml 是「深合并」关系：这里只写和远程模式不一样的部分。
#   remote_mode: false  → 分析在本机子进程里跑，不再连 Linux 服务器
#   wrapper: ""         → 不要 shell 包装脚本（Windows 上没有 .sh）
#   code_subdir 列为候选目录：主线脚本在 code/，独立模块在 platform/remote_scripts/
# 运行产物固定落在 platform/runs（与数据库同目录），不在这里单独配。
analysis:
  python: "{python}"
  wrapper: ""
  code_root: "{code_root}"
  code_subdir:
    - "code"
    - "platform/remote_scripts"
  remote_mode: false
  local_data_root: "{data_root}"

server:
  host: "127.0.0.1"
  port: {port}
"""


def _config_host() -> str:

    """监听地址：COSMX_HOST 优先，其次配置里的 server.host，最后 127.0.0.1。



    部署到内网/公网时要能被别的机器访问，127.0.0.1 只能本机打开。

    这里按行取值而不是正则：yaml 里的引号与反斜杠在正则里很容易写坏。

    """

    env = os.environ.get("COSMX_HOST", "").strip()

    if env:

        return env

    for p in (PROFILE_FILE, PLATFORM / "config" / "base.yaml"):

        if not p.exists():

            continue

        for line in p.read_text(encoding="utf-8").splitlines():

            s = line.strip()

            if s.startswith("host:"):

                return s.split(":", 1)[1].strip().strip('"').strip("'")

    return "127.0.0.1"





def _config_port() -> int:
    """已有配置里的端口，读不到就用 8765。"""
    for p in (PROFILE_FILE, PLATFORM / "config" / "base.yaml"):
        if p.exists():
            m = re.search(r"^\s*port:\s*(\d+)", p.read_text(encoding="utf-8"), re.M)
            if m:
                return int(m.group(1))
    return 8765


def write_config(force: bool = False) -> Path:
    if PROFILE_FILE.exists() and not force:
        return PROFILE_FILE
    DATA_ROOT.mkdir(parents=True, exist_ok=True)
    IMAGE_SETS.mkdir(parents=True, exist_ok=True)
    RUNS.mkdir(parents=True, exist_ok=True)
    text = CONFIG_TEMPLATE.format(
        python=_posix(_py()),
        code_root=_posix(REPO),
        data_root=_posix(DATA_ROOT),
        port=_config_port(),
    )
    PROFILE_FILE.write_text(text, encoding="utf-8")
    _say(f"已写入配置：{PROFILE_FILE}")
    return PROFILE_FILE


def _config_python_ok() -> bool:
    """profile 里登记的 python 还在不在——换过 venv 路径就得重写配置。"""
    if not PROFILE_FILE.exists():
        return False
    m = re.search(r'^\s*python:\s*"?([^"\n]+)"?', PROFILE_FILE.read_text(encoding="utf-8"), re.M)
    return bool(m and Path(m.group(1).strip()).exists())


# ---------------------------------------------------------------- 各子命令

def cmd_install(args: argparse.Namespace) -> int:
    ensure_venv(force=args.recreate)
    if not ensure_web_deps(auto=True):
        _say("Web 依赖安装失败，请看上面的报错。")
        return 1
    write_config(force=args.force_config)
    _say("Web 层就绪。可以用 «启动_Windows.bat» 或 python win\\launcher.py start 启动。")
    _say("要跑完整分析，再执行一次：python win\\launcher.py install-analysis")
    return 0


def cmd_install_analysis(args: argparse.Namespace) -> int:
    if _bundled():
        missing = _check_modules(BUNDLED_PY, ANALYSIS_MODULES)
        if missing:
            _say("本安装未含本地分析依赖（演示版）；需要跑新分析请用「完整本地分析版」安装包。")
            return 1
        _say("分析依赖已随安装包内置，无需安装。")
        return 0
    ensure_venv()
    req = PLATFORM / "requirements-win.txt"
    if not req.exists():
        _say(f"缺少依赖清单：{req}")
        return 1
    _say("安装分析依赖（scanpy / leidenalg / celltypist 等，首次约 5-15 分钟）…")
    rc = _pip(VENV_PY, "-r", str(req), timeout=7200)
    if rc != 0:
        _say("安装失败。常见原因：Python 版本过新（用 3.12 重建环境）、"
             "或网络需要代理。可手动执行：")
        _say(f'  {_posix(VENV_PY)} -m pip install -r {_posix(req)}')
        return rc
    missing = _check_modules(VENV_PY, ANALYSIS_MODULES)
    if missing:
        _say(f"仍缺：{', '.join(missing)}（部分脚本会因此失败）")
        return 1
    _say("分析依赖就绪。")
    return 0


def cmd_config(args: argparse.Namespace) -> int:
    if VENV_PY.exists():
        write_config(force=True)
    else:
        _say("先建环境：python win\\launcher.py install")
        return 1
    return 0


def cmd_check(args: argparse.Namespace) -> int:
    ok = True
    _say("=" * 60)
    _say("CosMx 平台 · Windows 运行环境体检")
    _say("=" * 60)
    _say(f"平台目录 : {PLATFORM}")
    _say(f"仓库根   : {REPO}")
    _say(f"系统     : {sys.platform} / Python {sys.version.split()[0]}")
    _say("")

    if _bundled():
        # 离线安装包自带 Python 运行时：不建 venv、不走系统 Python 探测。
        # 之前这里仍按 venv 检查，完整版安装后跑 check 会误报「虚拟环境未创建」。
        _say(f"[1] 内置 Python：{BUNDLED_PY}（Python {_version_of(BUNDLED_PY)}）")
        _say(f"[2] 虚拟环境：使用内置运行时（{BUNDLED_PY.parent}）")
        miss_web = _check_modules(BUNDLED_PY, WEB_MODULES)
        miss_an = _check_modules(BUNDLED_PY, ANALYSIS_MODULES)
        _say(f"    Web 依赖：{'就绪' if not miss_web else '缺 ' + ', '.join(miss_web)}")
        _say(f"    分析依赖：{'就绪' if not miss_an else '缺 ' + ', '.join(miss_an)}")
        _say(f"    安装类型：{'演示版（只读，无分析依赖）' if _demo() else '完整本地分析版'}")
        if miss_web:
            ok = False
        if not _demo() and miss_an:
            ok = False
    else:
        try:
            cmd, ver = pick_python()
            _say(f"[1] 可用 Python：{ver}（{' '.join(cmd)}）")
        except SystemExit as exc:
            _say(f"[1] 找不到 Python：{exc}")
            return 1

        if VENV_PY.exists():
            _say(f"[2] 虚拟环境：{VENV}（Python {_version_of(VENV_PY)}）")
            miss_web = _check_modules(VENV_PY, WEB_MODULES)
            miss_an = _check_modules(VENV_PY, ANALYSIS_MODULES)
            _say(f"    Web 依赖：{'就绪' if not miss_web else '缺 ' + ', '.join(miss_web)}")
            _say(f"    分析依赖：{'就绪' if not miss_an else '缺 ' + ', '.join(miss_an)}")
            if miss_web:
                ok = False
        else:
            _say(f"[2] 虚拟环境：未创建（{VENV}）")
            ok = False

    if PROFILE_FILE.exists():
        _say(f"[3] Windows 配置：{PROFILE_FILE}")
        _say(f"    analysis.python 存在：{_config_python_ok()}")
        text = PROFILE_FILE.read_text(encoding="utf-8")
        for key in ("remote_mode", "code_root", "local_data_root", "port"):
            m = re.search(rf"^\s*{key}:\s*(.+)$", text, re.M)
            if m:
                _say(f"    {key}: {m.group(1).strip()}")
        if not _config_python_ok():
            _say("    → Python 路径已失效，运行 python win\\launcher.py config 重写")
            ok = False
    else:
        _say("[3] Windows 配置：未生成（运行 python win\\launcher.py config）")
        ok = False

    _say(f"[4] 数据目录：{DATA_ROOT} "
         f"（{'存在' if DATA_ROOT.is_dir() else '不存在'}）")
    if DATA_ROOT.is_dir():
        subs = [d for d in DATA_ROOT.iterdir() if d.is_dir()]
        _say(f"    样本目录：{len(subs)} 个")
    _say(f"    运行目录：{RUNS}")

    port = _config_port()
    _say(f"[5] 端口 {port}：{'空闲' if _port_free(port) else '被占用'}"
         f"{'（服务已在运行？）' if _healthy(port) else ''}")

    _say("")
    _say("结论：" + ("可以启动 → 启动_Windows.bat" if ok else
                     "按上面提示补齐后再启动"))
    _say("=" * 60)
    return 0 if ok else 1


def _write_pid(api: int, worker: int, port: int) -> None:
    RUNS.mkdir(parents=True, exist_ok=True)
    PID_FILE.write_text(json.dumps({"api": api, "worker": worker,
                                    "launcher": os.getpid(), "port": port,
                                    "started_at": time.strftime("%Y-%m-%d %H:%M:%S")}),
                        encoding="utf-8")


def _kill(pid: int) -> None:
    if pid <= 0:
        return
    if sys.platform == "win32":
        # 不取 text=True：taskkill 在中文系统上输出 GBK，按 UTF-8 解会抛
        # UnicodeDecodeError（在读取线程里，看起来像停止失败）。输出也不用看。
        subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"],
                       capture_output=True, creationflags=_NO_WINDOW)
    else:
        try:
            os.kill(pid, 15)
        except OSError:
            pass


def cmd_stop(args: argparse.Namespace) -> int:
    if not PID_FILE.exists():
        _say("没有记录到由本脚本启动的进程。")
        port = _config_port()
        if _healthy(port):
            _say(f"但 {port} 端口上有服务在响应；如果是手动启动的，请回到那个窗口按 Ctrl+C。")
        return 0
    try:
        info = json.loads(PID_FILE.read_text(encoding="utf-8"))
    except ValueError:
        info = {}
    for key in ("api", "worker", "launcher"):
        pid = int(info.get(key) or 0)
        if pid and pid != os.getpid():
            _say(f"结束 {key}（PID {pid}）")
            _kill(pid)
    PID_FILE.unlink(missing_ok=True)
    _say("已停止。")
    return 0


def _spawn_child(cmd: list[str], name: str, env: dict[str, str]):
    """起 API/worker 子进程。

    无控制台模式必须 CREATE_NO_WINDOW + 重定向：否则 Windows 会给每个 console
    子进程（python.exe）各开一个黑框。输出写到 platform/runs/logs/<name>.log。
    控制台模式保持原样继承终端，方便开发时直接看 traceback。
    """
    if _HEADLESS and sys.platform == "win32":
        logdir = RUNS / "logs"
        logdir.mkdir(parents=True, exist_ok=True)
        fh = open(logdir / f"{name}.log", "a", encoding="utf-8", buffering=1)
        p = subprocess.Popen(cmd, cwd=str(PLATFORM), env=env,
                             stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.STDOUT,
                             creationflags=_NO_WINDOW)
        return p, fh
    return subprocess.Popen(cmd, cwd=str(PLATFORM), env=env), None


def _tray_icon_candidates() -> list[Path]:
    return [REPO / "mxscope.ico", REPO / "deploy" / "windows" / "mxscope.ico",
            PLATFORM / "win" / "mxscope.ico"]


class _TrayIcon:
    """Windows 通知区域图标（纯标准库 ctypes，不依赖第三方包）。

    * 左键单击/双击：在默认浏览器打开平台页面（关闭浏览器标签后点它即可回到页面）
    * 右键菜单：Open MxScope（打开页面）/ Exit MxScope（停掉 API + worker 并退出）
    * 关闭浏览器标签只会断开页面，不会停服务；退出由这里或 «停止 MxScope» 负责。

    实现在独立线程里跑隐藏窗口 + 消息循环，主线程继续监控 api/worker 子进程。
    """

    WM_TRAY = 0x8001          # 自定义回调消息（WM_APP + 1）
    CMD_OPEN = 1001
    CMD_EXIT = 1002

    def __init__(self, url: str, exit_event: threading.Event):
        self.url = url
        self.exit_event = exit_event
        self._thread: threading.Thread | None = None
        self._hwnd = None
        self._tid = None
        self._ready = threading.Event()
        self._ok = False

    def start(self) -> bool:
        if sys.platform != "win32":
            return False
        self._thread = threading.Thread(target=self._run, name="mxscope-tray", daemon=True)
        self._thread.start()
        self._ready.wait(timeout=4.0)
        return self._ok

    def stop(self) -> None:
        try:
            import ctypes

            user32 = ctypes.WinDLL("user32")
            user32.PostMessageW.argtypes = [ctypes.c_void_p, ctypes.c_uint,
                                            ctypes.c_size_t, ctypes.c_ssize_t]
            user32.PostThreadMessageW.argtypes = [ctypes.c_uint, ctypes.c_uint,
                                                  ctypes.c_size_t, ctypes.c_ssize_t]
            if self._hwnd:
                user32.PostMessageW(self._hwnd, 0x0010, 0, 0)  # WM_CLOSE
            if self._thread is not None:
                self._thread.join(timeout=1.5)
                if self._thread.is_alive() and self._tid:
                    user32.PostThreadMessageW(self._tid, 0x0012, 0, 0)  # WM_QUIT
                    self._thread.join(timeout=1.0)
        except Exception:  # noqa: BLE001
            pass

    def _open_browser(self) -> None:
        threading.Thread(target=webbrowser.open, args=(self.url,), daemon=True).start()

    def _run(self) -> None:
        try:
            self._run_inner()
        except Exception:  # noqa: BLE001 - 托盘不可用不能影响服务本身
            import traceback

            traceback.print_exc()
            self._ok = False
            self._ready.set()

    def _run_inner(self) -> None:
        import ctypes
        from ctypes import wintypes

        user32 = ctypes.WinDLL("user32", use_last_error=True)
        shell32 = ctypes.WinDLL("shell32", use_last_error=True)
        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        LRESULT = ctypes.c_ssize_t
        WNDPROC = ctypes.WINFUNCTYPE(LRESULT, wintypes.HWND, wintypes.UINT,
                                     wintypes.WPARAM, wintypes.LPARAM)

        class WNDCLASSW(ctypes.Structure):
            _fields_ = [("style", wintypes.UINT), ("lpfnWndProc", WNDPROC),
                        ("cbClsExtra", ctypes.c_int), ("cbWndExtra", ctypes.c_int),
                        ("hInstance", wintypes.HINSTANCE), ("hIcon", wintypes.HICON),
                        ("hCursor", wintypes.HANDLE), ("hbrBackground", wintypes.HBRUSH),
                        ("lpszMenuName", wintypes.LPCWSTR),
                        ("lpszClassName", wintypes.LPCWSTR)]

        class GUID(ctypes.Structure):
            _fields_ = [("Data1", wintypes.DWORD), ("Data2", wintypes.WORD),
                        ("Data3", wintypes.WORD), ("Data4", ctypes.c_ubyte * 8)]

        class NOTIFYICONDATAW(ctypes.Structure):
            _fields_ = [("cbSize", wintypes.DWORD), ("hWnd", wintypes.HWND),
                        ("uID", wintypes.UINT), ("uFlags", wintypes.UINT),
                        ("uCallbackMessage", wintypes.UINT), ("hIcon", wintypes.HICON),
                        ("szTip", ctypes.c_wchar * 128), ("dwState", wintypes.DWORD),
                        ("dwStateMask", wintypes.DWORD), ("szInfo", ctypes.c_wchar * 256),
                        ("uVersion", wintypes.UINT), ("szInfoTitle", ctypes.c_wchar * 64),
                        ("dwInfoFlags", wintypes.DWORD), ("guidItem", GUID),
                        ("hBalloonIcon", wintypes.HICON)]

        user32.DefWindowProcW.restype = LRESULT
        user32.DefWindowProcW.argtypes = [wintypes.HWND, wintypes.UINT,
                                          wintypes.WPARAM, wintypes.LPARAM]
        user32.RegisterClassW.restype = wintypes.ATOM
        user32.RegisterClassW.argtypes = [ctypes.POINTER(WNDCLASSW)]
        user32.CreateWindowExW.restype = wintypes.HWND
        user32.CreateWindowExW.argtypes = [
            wintypes.DWORD, wintypes.LPCWSTR, wintypes.LPCWSTR, wintypes.DWORD,
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            wintypes.HWND, wintypes.HMENU, wintypes.HINSTANCE, ctypes.c_void_p]
        user32.LoadImageW.restype = wintypes.HICON
        user32.LoadImageW.argtypes = [wintypes.HINSTANCE, wintypes.LPCWSTR,
                                      wintypes.UINT, ctypes.c_int, ctypes.c_int,
                                      wintypes.UINT]
        user32.LoadIconW.restype = wintypes.HICON
        user32.LoadIconW.argtypes = [wintypes.HINSTANCE, ctypes.c_void_p]
        user32.DestroyWindow.argtypes = [wintypes.HWND]
        user32.DestroyIcon.argtypes = [wintypes.HICON]
        user32.PostQuitMessage.argtypes = [ctypes.c_int]
        user32.PostMessageW.argtypes = [wintypes.HWND, wintypes.UINT,
                                        wintypes.WPARAM, wintypes.LPARAM]
        user32.GetMessageW.restype = wintypes.BOOL
        user32.GetMessageW.argtypes = [ctypes.POINTER(wintypes.MSG), wintypes.HWND,
                                       wintypes.UINT, wintypes.UINT]
        user32.TranslateMessage.argtypes = [ctypes.POINTER(wintypes.MSG)]
        user32.DispatchMessageW.restype = LRESULT
        user32.DispatchMessageW.argtypes = [ctypes.POINTER(wintypes.MSG)]
        user32.CreatePopupMenu.restype = wintypes.HMENU
        user32.AppendMenuW.restype = wintypes.BOOL
        user32.AppendMenuW.argtypes = [wintypes.HMENU, wintypes.UINT,
                                       ctypes.c_size_t, wintypes.LPCWSTR]
        user32.TrackPopupMenu.restype = ctypes.c_int
        user32.TrackPopupMenu.argtypes = [wintypes.HMENU, wintypes.UINT, ctypes.c_int,
                                          ctypes.c_int, ctypes.c_int, wintypes.HWND,
                                          ctypes.c_void_p]
        user32.DestroyMenu.argtypes = [wintypes.HMENU]
        user32.SetForegroundWindow.argtypes = [wintypes.HWND]
        user32.GetCursorPos.argtypes = [ctypes.POINTER(wintypes.POINT)]
        shell32.Shell_NotifyIconW.restype = wintypes.BOOL
        shell32.Shell_NotifyIconW.argtypes = [wintypes.DWORD,
                                              ctypes.POINTER(NOTIFYICONDATAW)]
        kernel32.GetModuleHandleW.restype = wintypes.HMODULE
        kernel32.GetModuleHandleW.argtypes = [wintypes.LPCWSTR]
        kernel32.GetCurrentThreadId.restype = wintypes.DWORD

        hinst = kernel32.GetModuleHandleW(None)
        self._tid = int(kernel32.GetCurrentThreadId())
        hicon = None
        for cand in _tray_icon_candidates():
            if Path(cand).is_file():
                hicon = user32.LoadImageW(None, str(cand), 1, 16, 16, 0x10)
                if hicon:
                    break
        if not hicon:
            hicon = user32.LoadIconW(None, ctypes.c_void_p(32512))  # IDI_APPLICATION

        nid = NOTIFYICONDATAW()
        cls_name = f"MxScopeTrayWnd_{os.getpid()}_{id(self)}"

        @WNDPROC
        def wndproc(hwnd, msg, wparam, lparam):
            try:
                if msg == self.WM_TRAY:
                    low = int(lparam) & 0xFFFF
                    if low in (0x0202, 0x0203):        # WM_LBUTTONUP / DBLCLK
                        self._open_browser()
                    elif low == 0x0205:                # WM_RBUTTONUP
                        show_menu(hwnd)
                    return 0
                if msg == 0x0111:                      # WM_COMMAND
                    cmd = int(wparam) & 0xFFFF
                    if cmd == self.CMD_OPEN:
                        self._open_browser()
                    elif cmd == self.CMD_EXIT:
                        self.exit_event.set()
                    return 0
                if msg == 0x0010:                      # WM_CLOSE
                    try:
                        shell32.Shell_NotifyIconW(2, ctypes.byref(nid))
                    except Exception:  # noqa: BLE001
                        pass
                    user32.DestroyWindow(hwnd)
                    return 0
                if msg == 0x0002:                      # WM_DESTROY
                    user32.PostQuitMessage(0)
                    return 0
            except Exception:  # noqa: BLE001
                pass
            return user32.DefWindowProcW(hwnd, msg, wparam, lparam)

        def show_menu(hwnd) -> None:
            menu = user32.CreatePopupMenu()
            if not menu:
                return
            user32.AppendMenuW(menu, 0x0000, self.CMD_OPEN, "Open MxScope")
            user32.AppendMenuW(menu, 0x0000, self.CMD_EXIT, "Exit MxScope")
            pt = wintypes.POINT()
            user32.GetCursorPos(ctypes.byref(pt))
            user32.SetForegroundWindow(hwnd)
            # TPM_RIGHTBUTTON | TPM_RETURNCMD：直接拿菜单项 ID，避免异步 WM_COMMAND
            cmd = user32.TrackPopupMenu(menu, 0x0002 | 0x0100, pt.x, pt.y, 0, hwnd, None)
            user32.DestroyMenu(menu)
            user32.PostMessageW(hwnd, 0, 0, 0)
            if cmd == self.CMD_OPEN:
                self._open_browser()
            elif cmd == self.CMD_EXIT:
                self.exit_event.set()

        wc = WNDCLASSW()
        wc.lpfnWndProc = wndproc
        wc.hInstance = hinst
        wc.hIcon = hicon
        wc.lpszClassName = cls_name
        if not user32.RegisterClassW(ctypes.byref(wc)):
            raise RuntimeError("RegisterClassW failed")
        hwnd = user32.CreateWindowExW(0, cls_name, "MxScope", 0, 0, 0, 0, 0,
                                      None, None, hinst, None)
        if not hwnd:
            raise RuntimeError("CreateWindowExW failed")
        self._hwnd = hwnd

        nid.cbSize = ctypes.sizeof(NOTIFYICONDATAW)
        nid.hWnd = hwnd
        nid.uID = 1
        nid.uFlags = 0x0001 | 0x0002 | 0x0004 | 0x0010  # MESSAGE|ICON|TIP|INFO
        nid.uCallbackMessage = self.WM_TRAY
        nid.hIcon = hicon
        nid.szTip = "MxScope — running"
        nid.szInfoTitle = "MxScope is running"
        nid.szInfo = "Click the tray icon to open the page; right-click it to exit."
        nid.dwInfoFlags = 0x0001 | 0x0010               # NIIF_INFO | NIIF_NOSOUND
        if not shell32.Shell_NotifyIconW(0, ctypes.byref(nid)):
            user32.DestroyWindow(hwnd)
            raise RuntimeError("Shell_NotifyIconW failed")

        self._ok = True
        self._ready.set()
        msg = wintypes.MSG()
        try:
            while user32.GetMessageW(ctypes.byref(msg), None, 0, 0) > 0:
                user32.TranslateMessage(ctypes.byref(msg))
                user32.DispatchMessageW(ctypes.byref(msg))
        finally:
            self._hwnd = None


def cmd_start(args: argparse.Namespace) -> int:
    port = int(args.port or _config_port())
    if _healthy(port):
        _say(f"服务已在 http://127.0.0.1:{port} 运行，直接打开页面。")
        if not args.no_browser:
            webbrowser.open(f"http://127.0.0.1:{port}/")
        return 0
    if not _port_free(port):
        for p in range(port + 1, port + 20):
            if _port_free(p):
                _say(f"端口 {port} 被占用，改用 {p}")
                port = p
                break
        else:
            _say(f"端口 {port}-{port + 19} 都被占用，请关掉占用程序或指定 --port")
            return 1

    ensure_venv()
    if not ensure_web_deps(auto=True):
        _say("Web 依赖没装好，先运行：python win\\launcher.py install")
        return 1
    # 配置缺失或登记的 python 已失效时自动重写，避免「改了路径后静默跑不动」
    if not PROFILE_FILE.exists() or not _config_python_ok():
        write_config(force=PROFILE_FILE.exists())
    else:
        _say(f"使用配置：{PROFILE_FILE}")

    env = os.environ.copy()
    env["COSMX_CONFIG_PROFILE"] = "windows"
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUNBUFFERED"] = "1"
    env["PYTHONPATH"] = os.pathsep.join(
        [str(PLATFORM / "src")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    if _demo():
        # 演示版只读：所有 POST/PUT/DELETE 由后端返回 403，页面顶部自动出演示横幅
        env["COSMX_READONLY"] = "1"
    # 分割补丁包把 Cellpose-SAM 权重放在 <安装目录>/models；指向它，避免联网下载
    _models = REPO / "models"
    if (_models / "cpsam_v2").exists():
        env["CELLPOSE_LOCAL_MODELS_PATH"] = str(_models)

    host = _config_host()
    py = _py()
    api_cmd = [str(py), "-m", "uvicorn", "cosmx_platform.main:app",
               "--host", host, "--port", str(port), "--log-level", "info"]
    worker_cmd = [str(py), "-m", "cosmx_platform.workers.worker"]

    _say("")
    _say("=" * 60)
    _say("  MxScope · CosMx 空间转录组智能全流程分析平台")
    _say(f"  地址：http://127.0.0.1:{port}/")
    _say(f"  计算：本机子进程（remote_mode=false）")
    _say(f"  运行模式：{'演示版（只读）' if _demo() else '完整本地分析版'}"
         f"{' · 内置运行时' if _bundled() else ''}")
    _say(f"  分析 Python：{_posix(py)}")
    if _HEADLESS:
        _say("  关闭服务：开始菜单 / 桌面的 «停止 MxScope» 快捷方式")
        _say(f"  运行日志：{RUNS / 'logs'}（启动器：{_LOG_PATH or RUNS / 'launcher.log'}）")
    else:
        _say("  关闭：本窗口按 Ctrl+C，或运行 «停止_Windows.bat»")
    _say("=" * 60)
    _say("")

    api, api_fh = _spawn_child(api_cmd, "api", env)
    worker, worker_fh = _spawn_child(worker_cmd, "worker", env)
    _write_pid(api.pid, worker.pid, port)

    url = f"http://127.0.0.1:{port}/"
    exit_event = threading.Event()
    tray = None
    if sys.platform == "win32" and not getattr(args, "no_tray", False):
        tray = _TrayIcon(url, exit_event)
        if tray.start():
            _say("  托盘图标：右下角（左键打开页面，右键 Exit MxScope 退出）")
        else:
            tray = None
            _say("  （托盘图标不可用；关闭服务请用 «停止 MxScope»）")
    def _stop_children() -> None:
        for proc in (api, worker):
            if proc.poll() is None:
                _kill(proc.pid)
        PID_FILE.unlink(missing_ok=True)

    try:
        # 等 API 起来再开浏览器；worker 起来的先后无所谓，它只是轮询队列
        ready = False
        for _ in range(120):
            if exit_event.is_set():
                _say("收到托盘退出请求，正在停止…")
                _stop_children()
                _say("已停止。")
                return 0
            if api.poll() is not None:
                _say(f"API 进程退出（code={api.returncode}），请查看上面的报错。")
                _kill(worker.pid)
                PID_FILE.unlink(missing_ok=True)
                return 1
            if _healthy(port):
                ready = True
                break
            time.sleep(0.5)
        if ready:
            _say(f"服务已就绪：http://127.0.0.1:{port}/")
            if not args.no_browser:
                webbrowser.open(url)
        else:
            _say("等了 60 秒仍未就绪，可能还在导入依赖；先用浏览器打开地址试试。")

        while True:
            if exit_event.is_set():
                _say("收到托盘退出请求，正在停止…")
                _stop_children()
                _say("已停止。")
                return 0
            if api.poll() is not None and worker.poll() is not None:
                _say("两个进程都已退出。")
                return 0 if ready else 1
            if worker.poll() is not None:
                _say(f"worker 退出（code={worker.returncode}），任务不会再被消费；"
                     "如需重启用 «停止_Windows.bat» 后重新启动。")
            if api.poll() is not None:
                if not PID_FILE.exists():
                    # «停止_Windows.bat» 走的是另一条进程，它结束后会删掉
                    # PID 文件；此时是我们被主动停掉，不算失败。
                    _say("服务已被停止。")
                    return 0
                _say(f"API 退出（code={api.returncode}），页面将无法访问。")
                _kill(worker.pid)
                return 1
            time.sleep(1.0)
    except KeyboardInterrupt:
        _say("\n正在停止…")
        _stop_children()
        _say("已停止。")
        return 0
    finally:
        if tray is not None:
            tray.stop()


def main(argv: list[str] | None = None) -> int:
    global _HEADLESS
    _HEADLESS = sys.stdout is None or sys.stderr is None
    if _HEADLESS:
        _install_headless_logging()
    _utf8_stdout()
    ap = argparse.ArgumentParser(
        prog="launcher.py", description="CosMx 平台 Windows 本地模式启动器")
    sub = ap.add_subparsers(dest="cmd")

    p_start = sub.add_parser("start", help="启动 API + worker（默认）")
    p_start.add_argument("--port", type=int, default=0, help="监听端口，默认取配置")
    p_start.add_argument("--no-browser", action="store_true", help="不自动打开浏览器")
    p_start.add_argument("--no-tray", action="store_true",
                         help="不显示系统托盘图标（排错/自动化测试用）")
    p_start.set_defaults(func=cmd_start)

    p_inst = sub.add_parser("install", help="建 venv 并安装 Web 层依赖")
    p_inst.add_argument("--recreate", action="store_true", help="删掉重建 .venv")
    p_inst.add_argument("--force-config", action="store_true", help="强制重写 windows.yaml")
    p_inst.set_defaults(func=cmd_install)

    sub.add_parser("install-analysis", help="安装分析/绘图依赖（较大）").set_defaults(
        func=cmd_install_analysis)
    sub.add_parser("config", help="重写 config/windows.yaml").set_defaults(func=cmd_config)
    sub.add_parser("check", help="环境体检（只读）").set_defaults(func=cmd_check)
    sub.add_parser("stop", help="停止由本脚本启动的进程").set_defaults(func=cmd_stop)

    args = ap.parse_args(argv)
    if not getattr(args, "func", None):
        args = ap.parse_args(["start"])
    try:
        rc = int(args.func(args))
    except SystemExit as exc:
        if isinstance(exc.code, str) and exc.code:
            _say(exc.code)
        rc = exc.code if isinstance(exc.code, int) else 1
    except Exception as exc:  # noqa: BLE001 - 无控制台时必须弹框，否则用户只看到「没反应」
        import traceback

        traceback.print_exc()
        _say(f"未处理异常：{exc}")
        rc = 1
    if _HEADLESS and rc != 0:
        where = str(_LOG_PATH or (RUNS / "launcher.log"))
        _error_box(
            "MxScope",
            f"MxScope 启动失败（退出码 {rc}）。\n\n"
            f"详细日志：\n{where}\n\n"
            "请确认安装完整（runtime 未被杀软隔离），或重新运行安装程序。")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())

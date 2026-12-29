#!/usr/bin/env python3
"""打「干净安装包」：源码 + 演示数据 + 双平台启停脚本。

产物（``dist/``）::

    mxscope-<version>/            解包即用的完整目录
    mxscope-<version>-all.zip     Windows 用
    mxscope-<version>-all.tar.gz  Linux 用（保留可执行位）

打包规则：
* 只带「跑起来需要的东西」：platform/（源码、脚本、模板）、code/（分析脚本）、
  data/（原始演示样本）、启动脚本；不带 .trash、.venv、日志、密钥。
* 演示快照（``dist/demo-snapshot`` 的 runs / runs_protein / runs_joint）默认装进
  ``platform/`` 下——与 Windows 安装器同一份预计算结果，Linux 包（zip/tar）也开箱
  自带旗舰基准与真实联合分析。``--no-demo-snapshot`` 可跳过。
* ``config/windows.yaml`` / ``linux.yaml`` / ``local.yaml`` 是上一台机器的绝对路径
  与服务器地址，不能带；安装时现生成。
* ``config/llm.json`` 存 API Key，绝不打包。
"""
from __future__ import annotations

import argparse
import os
import shutil
import stat
import subprocess
import sys
import tarfile
import time
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]      # .../platform
REPO = ROOT.parent                               # .../<repo>
DIST = REPO / "dist"

DEMO = ["kidney_tumor6", "protein_demo", "image_demo"]

SKIP_DIRS = {"__pycache__", ".venv", "runs", "runs_protein", "runs_joint",
             ".trash", ".git", "dist", "verification", ".pytest_cache",
             # 厂商导出的细胞类型 profile（第三方数据，不随安装包分发）
             "ref_profiles"}
SKIP_NAMES = {"platform.db", "windows.yaml", "linux.yaml", "local.yaml",
              # 基准/联调用的 profile：含分析服务器地址与内网路径，绝不进安装包
              "bench.yaml", "benchlocal.yaml", "bench.yaml.local.bak",
              "llm.json", "report_i18n_cache.json",
              # 本机样本注册表（含真实芯片/上机批次号），安装包只带 sources.example.yaml
              "sources.yaml",
              # ui.json 记的是本机的输出目录、蛋白样本绝对路径（客户机器名/盘符），
              # 带出去等于把上一台机器的目录结构塞进新装的机器
              "ui.json",
              "start.log", "start.err.log", "win_launcher.json",
              "hidden_module_jobs.json", "hidden_jobs.json",
              # .env 里有本机的 SSH 密码 / 模型密钥，绝不能进安装包
              ".env",
              # 签发私钥与已签发的 license 属于授权方/客户，不进通用安装包
              "license_priv.pem", "license.json",
              # 签发工具（命令行 + 图形界面）只给授权方用：随包发出去等于把
              # 「自己给自己签」的方便给了客户
              "make_license.py", "license_maker.py", "license_maker.bat",
              # 用户手册只在仓库发布，不随安装包分发（快速上手指南随包）
              "用户手册.md", "用户手册.pdf", "用户手册.docx",
              "User_Manual_en.md", "User_Manual_en.pdf", "User_Manual_en.docx"}
SKIP_SUFFIX = {".pyc", ".pyo", ".log", ".zip", ".bak"}


def version() -> str:
    for vf in (REPO / "VERSION", ROOT / "VERSION"):
        if vf.is_file():
            return vf.read_text(encoding="utf-8").strip()
    for line in (ROOT / "pyproject.toml").read_text(encoding="utf-8").splitlines():
        if line.startswith("version"):
            return line.split("=")[1].strip().strip('"')
    return "0.0.0"


def first_existing(*cands: Path) -> Path | None:
    """打包素材的「首选位置 → 兜底位置」查找。

    仓库版里这些东西在 ``platform/release/`` 与 ``data_local/``；只解压安装包来
    打补丁包的场景没有这两个目录，同名文件散在仓库根与 ``data/`` 下。两种布局
    都认，才不至于「在自己仓库里打不出包」。
    """
    for c in cands:
        if c.is_file():
            return c
    return None


def _normalize_shell(dst: Path) -> None:
    """Linux 上执行的 shell 脚本必须是 LF。

    Windows 工作区里这些文件可能是 CRLF（autocrlf / 旧检出），原样打进
    tar/zip 后 `./install.sh` 在真实 Linux 上直接报
    `/usr/bin/env: 'bash\\r': No such file or directory`（0.3.35 实测 rc=127）。
    修在打包这一层，不依赖每台打包机的 git 换行配置；.bat 保持 CRLF 不动。
    """
    if dst.suffix != ".sh":
        return
    data = dst.read_bytes()
    if b"\r\n" in data:
        dst.write_bytes(data.replace(b"\r\n", b"\n"))


def copy_first(dst: Path, *cands: Path) -> bool:
    src = first_existing(*cands)
    if src is None:
        return False
    shutil.copy2(src, dst)
    _normalize_shell(dst)
    return True


# 以「_」开头的文件一般是开发期草稿（截图、临时探针输出），不该进包。
# 但 `_remote_cosmx_*.py` 是**生产脚本**：STAGES 登记的就是
# `_remote_cosmx_ingest.py` / `_remote_cosmx_segmentation.py` /
# `_remote_cosmx_integration.py` / `_remote_cosmx_spatial_neighborhood.py`，
# 被这条规则一起剔掉后，装完机器上 ingest、分割核查、整合、空间邻域四条支线
# 永远找不到脚本（只表现为支线被静默跳过，不报错）。0.1.3 只白名单了前两个，
# 后两个仍然缺——这就是「包里还缺文件」。按前缀整组保留，避免再漏。
KEEP_UNDERSCORE_PREFIX = ("_remote_cosmx_",)


def _keep_underscore(name: str) -> bool:
    return name == "__init__.py" or name.startswith(KEEP_UNDERSCORE_PREFIX)


def copy_tree(src: Path, dst: Path, extra_skip: set[str] | None = None) -> None:
    skip = SKIP_DIRS | (extra_skip or set())
    for dirpath, dirnames, filenames in os.walk(src):
        # `_tmp*` 是测试留下的固定临时目录（如 tests/_tmp_intg 里的
        # provenance.json）：文件级规则只挡下划线开头的「文件」，目录会整棵
        # 带进包里，装完多出一个没人认领的 json。
        dirnames[:] = [d for d in dirnames if d not in skip
                       and not d.startswith("_tmp")]
        rel = Path(dirpath).relative_to(src)
        target = dst / rel
        target.mkdir(parents=True, exist_ok=True)
        for name in filenames:
            if name in SKIP_NAMES or Path(name).suffix in SKIP_SUFFIX:
                continue
            # 下划线开头的是开发期草稿（截图、临时探针输出）：曾经把 platform/_t1.png
            # 这类文件打进包里，装完多出几个没用的 png，看着像漏文件。
            # 但 __init__.py 必须留：漏掉后 Python 把这些目录当 namespace package，
            # worker 报 "cannot import name 'STAGES' ... (unknown location)"。
            if (name.startswith("_") and not _keep_underscore(name)):
                continue
            # 手工留的备份文件（app_v1_backup.html 之类）也别带出去
            if "_backup" in name or name.endswith((".old", ".orig")):
                continue
            dst_f = target / name
            shutil.copy2(Path(dirpath) / name, dst_f)
            _normalize_shell(dst_f)


EXEC_SUFFIX = {".sh"}


def _mode(p: Path) -> int:
    """归档里要写的权限位。.sh 给 0755，其余 0644。"""
    return 0o755 if p.suffix in EXEC_SUFFIX else 0o644


def _tarinfo(ti: tarfile.TarInfo) -> tarfile.TarInfo:
    """tar 条目规范化：权限由扩展名决定，属主清零，避免带出本机用户/组。"""
    ti.mode = 0o755 if (ti.isdir() or ti.name.endswith(".sh")) else 0o644
    ti.uid = ti.gid = 0
    ti.uname = ti.gname = "root"
    return ti


def write_linux_requirements(stage: Path) -> None:
    src = ROOT / "requirements-win.txt"
    text = src.read_text(encoding="utf-8")
    text = text.replace("# Windows 本地模式：分析/绘图依赖",
                        "# Linux / Windows 通用：分析/绘图依赖")
    text = text.replace("python win\\launcher.py install-analysis", "install.sh")
    # Linux 上 harmonypy 有 wheel，但 0.0.9 同样能跑；保持同一套版本，减少差异
    (stage / "requirements-linux.txt").write_text(text, encoding="utf-8", newline="\n")


def install_demo_snapshot(stage: Path, snap: Path) -> dict[str, int]:
    """把演示快照的 runs / runs_protein / runs_joint 装进 stage/platform/。

    此前只有 Windows 安装器带预计算演示结果，Linux 的 zip/tar 没带：README 说
    自带 6K/WTx/D4 与真实配对联合分析，解压后任务列表却是空的。这里统一成同一份快照。
    """
    counts: dict[str, int] = {}
    for sub in ("runs", "runs_protein", "runs_joint"):
        src = snap / sub
        if not src.is_dir():
            continue
        dst = stage / "platform" / sub
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        counts[sub] = sum(1 for f in dst.rglob("*") if f.is_file())
    return counts


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="")
    ap.add_argument("--no-data", action="store_true", help="不打演示数据")
    ap.add_argument("--skip-archive", action="store_true")
    ap.add_argument("--with-demo", action="store_true",
                    help="另外在包根放一份完整 demo-snapshot 目录（云上 compose 的 SNAPSHOT_DIR 用）")
    ap.add_argument("--no-demo-snapshot", action="store_true",
                    help="不把 dist/demo-snapshot 的预计算演示结果装进 platform/{runs,runs_protein,runs_joint}")
    args = ap.parse_args()

    ver = args.version or version()
    name = f"mxscope-{ver}"
    stage = DIST / name
    if stage.exists():
        shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True)

    print(f"[pack] {stage}")
    # 1) 应用本体
    copy_tree(ROOT, stage / "platform", extra_skip={"runs", ".trash", "release"})
    # 1.5) 出厂样本注册表：sources.yaml 被 SKIP_NAMES 排除了（含本机真实芯片号），
    #      但远程整合脚本与 samples 校验都要读它；这里用演示版模板补一份，
    #      保证装完即用，同时不泄露开发机的批次号。
    demo_sources = ROOT / "config" / "sources.demo.yaml"
    if demo_sources.is_file():
        shutil.copy2(demo_sources, stage / "platform" / "config" / "sources.yaml")
        print("  + platform/config/sources.yaml（演示版）")
    else:
        print("  ! 缺少 config/sources.demo.yaml，安装包将没有样本注册表")
    # 2) 分析脚本（code_root/code_subdir 要能找到）
    copy_tree(REPO / "code", stage / "code", extra_skip={"runs", "data"})
    for junk in (stage / "code").rglob("*"):
        # 同上：白名单里的生产脚本不能按「草稿」删掉
        if junk.is_file() and junk.name.startswith("_") and not _keep_underscore(junk.name):
            junk.unlink()
        elif junk.is_file() and junk.suffix == ".bak":
            junk.unlink()
    # 3) 演示数据
    if not args.no_data:
        for sample in DEMO:
            src = next((p for p in (REPO / "data_local" / sample,
                                    REPO / "data" / sample) if p.is_dir()), None)
            if src is None:
                print(f"  ! 缺少演示数据 {sample}（data_local/ 与 data/ 都没有）")
                continue
            print(f"  + data/{sample}")
            shutil.copytree(src, stage / "data" / sample)
    # 3.3) 预计算演示快照：Linux（zip/tar）与 Windows 安装器保持同一份
    snap = REPO / "dist" / "demo-snapshot"
    if args.no_demo_snapshot:
        print("  - 跳过演示快照（--no-demo-snapshot）")
    elif snap.is_dir():
        counts = install_demo_snapshot(stage, snap)
        if counts:
            plat = stage / "platform"
            size = sum(f.stat().st_size for f in plat.rglob("*")
                       if f.is_file() and f.relative_to(plat).parts[:1]
                       and f.relative_to(plat).parts[0] in counts)
            print(f"  + demo-snapshot → platform/{{runs,runs_protein,runs_joint}} "
                  f"({sum(counts.values())} 个文件 / {size/1e6:.1f} MB)")
        else:
            print(f"  ! {snap} 里没有 runs/runs_protein/runs_joint")
    else:
        print("  ! 没有 dist/demo-snapshot，先跑 platform/scripts/make_demo_snapshot.py")
    # 3.4) 可选：在包根再放一份完整快照（云上 compose 的 SNAPSHOT_DIR 需要独立目录）
    if getattr(args, "with_demo", False):
        if snap.is_dir():
            shutil.copytree(snap, stage / "demo-snapshot")
            print("  + demo-snapshot/（包根副本，云上演示用）")
        else:
            print("  ! 没有 dist/demo-snapshot，先跑 platform/scripts/make_demo_snapshot.py")
    # 3.5) 云部署资产：装好之后可以直接 docker compose 起演示实例
    cloud = REPO / "deploy" / "cloud"
    if cloud.is_dir():
        shutil.copytree(cloud, stage / "deploy" / "cloud")
        print("  + deploy/cloud")
    # 4) 启停脚本（release/ 是本仓库的正式来源；打补丁包时回退到仓库根）
    for script in ("install.sh", "start.sh"):
        if copy_first(stage / script, ROOT / "release" / script, REPO / script):
            (stage / script).chmod(0o755)
        else:
            print(f"  ! 缺少 {script}")
    for src_name, dst_name in (("安装_Windows.bat", "install-windows.bat"),
                               ("启动_Windows.bat", "start-windows.bat"),
                               ("停止_Windows.bat", "stop-windows.bat")):
        # 顺序很重要：仓库根的 install-windows.bat 等是**安装包级**脚本
        # （cd 到包根再调 platform\win\launcher.py）；platform/ 下那几个中文名的
        # 是在 platform 目录内直接用的（cd %~dp0 后调 win\launcher.py），
        # 放到包根会找不到 win\launcher.py。所以先取包级，最后才回退到中文名。
        if not copy_first(stage / dst_name, REPO / dst_name,
                          ROOT / "release" / src_name, ROOT / src_name):
            print(f"  ! 缺少 {dst_name}")
    # README 在 release/ 里（安装包首页）；安装包自带的 README 就是产品说明，
    # 打补丁包时直接沿用仓库根那份。
    for doc in ("README.md", "README.en.md"):
        if not copy_first(stage / doc, ROOT / "release" / doc, REPO / doc):
            print(f"  ! 缺少 {doc}")
    # 更新日志随包发：客户装完能对着版本号看到这一版修了什么
    if copy_first(stage / "CHANGELOG.md", REPO / "CHANGELOG.md", ROOT / "CHANGELOG.md"):
        pass
    else:
        print("  ! 缺少 CHANGELOG.md")
    for doc in ("NOTICE.md", "LICENSE", "LICENSE.en", "LICENSE-COMMERCIAL.md",
                "LICENSE-COMMERCIAL.en.md", "THIRD-PARTY.md", "DATA-SOURCES.md"):
        src = REPO / doc
        if src.is_file():
            shutil.copy2(src, stage / doc)
    (stage / "VERSION").write_text(ver + "\n", encoding="utf-8", newline="\n")
    write_linux_requirements(stage)
    # 安装脚本里写死的是 python3，Windows 上仍走 launcher
    (stage / "platform" / "config" / "windows.yaml").unlink(missing_ok=True)

    total = sum(p.stat().st_size for p in stage.rglob("*") if p.is_file())
    n = sum(1 for p in stage.rglob("*") if p.is_file())
    print(f"[pack] {n} 个文件 / {total/1e6:.1f} MB")

    if args.skip_archive:
        return 0
    DIST.mkdir(exist_ok=True)
    zpath = DIST / f"{name}-all.zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in sorted(stage.rglob("*")):
            if not p.is_file():
                continue
            # 权限必须显式写进归档：Windows 上 chmod 是空操作，磁盘读回来恒为 0666，
            # 打出来的 Linux 包解压后 ./install.sh 直接 Permission denied。
            arc = Path(name) / p.relative_to(stage)
            zi = zipfile.ZipInfo(str(arc).replace("\\", "/"),
                                 date_time=time.localtime(p.stat().st_mtime)[:6])
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = _mode(p) << 16
            with open(p, "rb") as src, zf.open(zi, "w") as dst:
                shutil.copyfileobj(src, dst)
    tpath = DIST / f"{name}-all.tar.gz"
    with tarfile.open(tpath, "w:gz") as tf:
        # 同上：filter 里统一改写权限与属主，不依赖源文件系统
        tf.add(stage, arcname=name, filter=_tarinfo)
    print(f"[pack] {zpath.relative_to(REPO)}  {zpath.stat().st_size/1e6:.1f} MB")
    print(f"[pack] {tpath.relative_to(REPO)}  {tpath.stat().st_size/1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())

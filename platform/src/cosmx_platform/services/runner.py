"""Analysis runner: local subprocess or SSH remote execution.

All heavy analysis stays in the existing cosmx environment. This runner only
builds a command and captures its output, so the Web layer has zero scientific
dependencies.

Two execution modes share one interface:

* ``remote_mode: true`` — analysis runs on the Linux data host over SSH; the
  Web layer only builds the command line.
* ``remote_mode: false`` — analysis runs in a local subprocess, which is what a
  Windows install (see ``win/launcher.py``) uses.

The Windows path needs a few things the POSIX path got for free: no ``.sh``
wrapper, forward-slash command substitutions only where the target is POSIX,
UTF-8 pinned child stdio, and an explicit "script not found" message instead of
WinError 2.
"""
from __future__ import annotations

import os
import posixpath
import signal
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import paramiko

from cosmx_platform.config import Settings, analysis_config, get_settings
from cosmx_platform.services import cancel


NOT_IMPLEMENTED = 42
SCRIPT_MISSING = -2


@dataclass
class RunResult:
    ok: bool
    stdout: str
    stderr: str
    returncode: int

    @property
    def not_implemented(self) -> bool:
        """True when the remote script explicitly reports an unimplemented module."""
        return self.returncode == NOT_IMPLEMENTED or "NOT_IMPLEMENTED" in self.stdout

    @property
    def stopped(self) -> bool:
        """True when the user stopped the job while this command was running."""
        return self.returncode == -9 or "STOPPED_BY_USER" in (self.stderr or "")


class AnalysisRunner:
    """Execute one analysis command locally or on the remote server."""

    # Per-child BLAS/OpenMP thread ceiling. NumPy's bundled OpenBLAS is often
    # precompiled for <=24 threads; handing it OPENBLAS_NUM_THREADS=48 on a
    # 48-core host triggers "precompiled NUM_THREADS exceeded" and heap
    # corruption in large KMeans/Harmony. 8 threads is stable and sufficient
    # for the PCA/HVG/Harmony workloads while still scaling across parallel runs.
    BLAS_THREADS_MAX = 8

    def __init__(self, settings: Settings | None = None) -> None:
        self.s = settings or get_settings()
        self.analysis = analysis_config(self.s)
        self.remote = bool(self.analysis.get("remote_mode", False))

    def _script_path(self, script: str) -> str:
        """Resolve a script name to a full path in the compute host's layout.

        ``code_subdir`` may be a list: the mainline stages live in ``code/``
        while the standalone modules live in ``platform/remote_scripts/``.
        Remote runs keep the first entry because everything is copied into one
        ``code/`` directory by ``scripts/upload_script.py``.
        """
        root = str(self.analysis.get("code_root", "") or "").rstrip("/\\")
        subdirs = self.analysis.get("code_subdir", "code")
        subs = [subdirs] if isinstance(subdirs, str) else [str(x) for x in subdirs]
        subs = [s.strip("/\\") for s in subs if str(s).strip("/\\")] or ["code"]
        if not root:
            return script
        if self.remote:
            return posixpath.join(root, subs[0], script)
        for sub in subs:
            p = Path(root) / sub / script
            if p.exists():
                return str(p)
        return str(Path(root) / subs[0] / script)

    def build_command(self, script: str, args: list[str]) -> list[str]:
        """Build the full command including environment wrapper."""
        py = self.analysis.get("python", "python")
        wrapper = self.analysis.get("wrapper", "") or ""
        script_path = self._script_path(script)
        if wrapper:
            return [wrapper, script_path, *args]
        return [str(py), script_path, *args]

    def workdir(self) -> str:
        """Working directory for analysis subprocesses (always explicit).

        Scripts receive absolute paths, but a few older helpers still resolve
        ``config/sources.yaml`` relatively, so the cwd has to stay the platform
        root. Pinning it here means a run behaves the same whether uvicorn was
        started from the repo root, from ``platform/``, or by a service wrapper.
        """
        return str(self.s.home)

    def _thread_cap(self) -> int:
        """Per-child BLAS/OpenMP threads under the configured concurrency.

        Without this every stage of every parallel run spawns one thread per
        core, so N runs oversubscribe the CPU by N×. With default serial mode
        (limit=1) the cap stays at the full core count and behaviour is
        unchanged.
        """
        try:
            from cosmx_platform.config import max_parallel_runs
            limit = max(1, int(max_parallel_runs(self.s)))
        except Exception:  # noqa: BLE001 - fall back to the serial default
            limit = 1
        cores = max(1, (os.cpu_count() or 4) // limit)
        return min(int(self.BLAS_THREADS_MAX), cores)

    def _thread_env(self) -> dict[str, str]:
        n = str(self._thread_cap())
        return {
            "OMP_NUM_THREADS": n,
            "OPENBLAS_NUM_THREADS": n,
            "MKL_NUM_THREADS": n,
            "NUMEXPR_NUM_THREADS": n,
            "VECLIB_MAXIMUM_THREADS": n,
            "LOKY_MAX_CPU_COUNT": n,
            # numba 初始化时按 cpu_count 建 OpenMP 线程池，不认 OMP_NUM_THREADS；
            # 不显式限制会在多核机器上重设成 96 线程，连带 OpenBLAS 超预编译上限崩溃。
            "NUMBA_NUM_THREADS": n,
        }

    def run_local(self, cmd: list[str], timeout: int = 7200) -> RunResult:
        env = os.environ.copy()
        # 线程上限必须覆盖外部已存在的同名变量（否则 shell/父进程里的
        # OMP_NUM_THREADS=96 之类会让限流失效）。
        env.update(self._thread_env())
        # Windows 下子进程默认按 ANSI 代码页（简体中文系统为 GBK）写 stdout，
        # 而这里按 UTF-8 解码，中文日志会变成「质控后」->「�ʿغ」这类乱码。
        # 强制子进程走 UTF-8；POSIX 上接受这两个变量，无副作用。
        env.setdefault("PYTHONUTF8", "1")
        env.setdefault("PYTHONIOENCODING", "utf-8")
        env.setdefault("PYTHONUNBUFFERED", "1")
        # 装在 NFS 共享盘上时 HDF5 的默认文件锁会直接报错（Unable to lock file）。
        # 各分析脚本只零星设了这个变量（annotate / adjudicate / reader 等都没设），
        # 与其在每个脚本里补，不如在拉起子进程时统一给。
        env.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
        if self.s.ssh_password:
            env["COSMX_SSH_PASSWORD"] = self.s.ssh_password
        key = cancel.current_key()
        if key and cancel.is_cancelled(key):
            return RunResult(False, "", "STOPPED_BY_USER", -9)
        kwargs: dict = {}
        if os.name == "nt":
            kwargs["creationflags"] = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
        else:
            kwargs["start_new_session"] = True
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             text=True, cwd=self.workdir(), encoding="utf-8",
                             errors="replace", env=env, **kwargs)

        def _kill() -> None:
            if p.poll() is not None:
                return
            try:
                if os.name == "nt":
                    subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)],
                                   capture_output=True, timeout=8)
                else:
                    try:
                        os.killpg(os.getpgid(p.pid), signal.SIGTERM)
                    except Exception:
                        pass
                    time.sleep(0.2)
                    if p.poll() is None:
                        os.killpg(os.getpgid(p.pid), signal.SIGKILL)
            except Exception:  # noqa: BLE001
                try:
                    p.kill()
                except Exception:
                    pass

        handler = _kill
        if key:
            cancel.register(key, handler)
        t0 = time.monotonic()
        try:
            while True:
                if key and cancel.is_cancelled(key):
                    _kill()
                    try:
                        out, err = p.communicate(timeout=10)
                    except Exception:
                        out, err = "", ""
                    return RunResult(False, out or "", "STOPPED_BY_USER\n" + (err or ""), -9)
                try:
                    out, err = p.communicate(timeout=0.35)
                    if key and cancel.is_cancelled(key):
                        return RunResult(False, out or "", "STOPPED_BY_USER\n" + (err or ""), -9)
                    return RunResult(p.returncode == 0, out or "", err or "", p.returncode)
                except subprocess.TimeoutExpired:
                    if time.monotonic() - t0 > timeout:
                        _kill()
                        try:
                            out, err = p.communicate(timeout=10)
                        except Exception:
                            out, err = "", ""
                        return RunResult(False, out or "", (err or "") + "\n[TIMEOUT] 超过允许运行时间", 124)
        finally:
            if key:
                cancel.unregister(key, handler)

    def run_remote(self, cmd: list[str], timeout: int = 7200) -> RunResult:
        host = self.analysis.get("ssh_host")
        user = self.analysis.get("ssh_user")
        if not host or not user:
            return RunResult(False, "", "remote_mode=true but ssh_host/ssh_user missing", -1)
        password = os.environ.get("COSMX_SSH_PASSWORD") or self.s.ssh_password
        if not password:
            return RunResult(False, "", "COSMX_SSH_PASSWORD not set", -1)
        c = paramiko.SSHClient()
        c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
        c.connect(host, username=user, password=password, timeout=30,
                  look_for_keys=False, allow_agent=False)
        joined = " ".join(_shell_quote(x) for x in cmd)
        # SSH lands in the login home by default; move to the runs root so
        # relative writes from the scripts do not land in ~.
        root = str(self.analysis.get("remote_runs_root") or "").rstrip("/")
        if root:
            joined = f"cd {_shell_quote(root)} && {joined}"
        key = cancel.current_key()
        if key and cancel.is_cancelled(key):
            c.close()
            return RunResult(False, "", "STOPPED_BY_USER", -9)
        try:
            _, out, err = c.exec_command(joined, timeout=timeout)
            chan = out.channel
            handler = chan.close
            if key:
                cancel.register(key, handler)
            so_chunks: list[bytes] = []
            se_chunks: list[bytes] = []
            rc = -1
            stopped = False
            timed_out = False
            t0 = time.monotonic()
            try:
                # 轮询读取而不是阻塞 out.read()：否则 API 进程写下的 STOPPED
                # 状态（cancel.is_cancelled 的跨进程检查）要等命令结束才被看见。
                while True:
                    if key and cancel.is_cancelled(key):
                        stopped = True
                        try:
                            chan.close()
                        except Exception:  # noqa: BLE001
                            pass
                        break
                    if time.monotonic() - t0 > timeout:
                        timed_out = True
                        try:
                            chan.close()
                        except Exception:  # noqa: BLE001
                            pass
                        break
                    moved = False
                    while chan.recv_ready():
                        so_chunks.append(chan.recv(65536))
                        moved = True
                    while chan.recv_stderr_ready():
                        se_chunks.append(chan.recv_stderr(65536))
                        moved = True
                    if chan.exit_status_ready():
                        while chan.recv_ready():
                            so_chunks.append(chan.recv(65536))
                        while chan.recv_stderr_ready():
                            se_chunks.append(chan.recv_stderr(65536))
                        rc = chan.recv_exit_status()
                        break
                    if not moved:
                        time.sleep(0.2)
            except Exception:
                if not (key and cancel.is_cancelled(key)):
                    raise
                stopped = True
            finally:
                if key:
                    cancel.unregister(key, handler)
            so = b"".join(so_chunks).decode("utf-8", "replace")
            se = b"".join(se_chunks).decode("utf-8", "replace")
            if stopped or (key and cancel.is_cancelled(key)):
                return RunResult(False, so, "STOPPED_BY_USER\n" + se, -9)
            if timed_out:
                return RunResult(False, so, (se + "\n[TIMEOUT] 超过允许运行时间").strip(), 124)
            return RunResult(rc == 0, so, se, rc)
        finally:
            c.close()

    def execute(self, script: str, args: list[str], timeout: int = 7200) -> RunResult:
        cmd = self.build_command(script, args)
        if self.remote:
            # 远程子进程同样按并行数限制 BLAS/OpenMP 线程数（POSIX shell 的
            # 前置 VAR=val 形式）。
            env_prefix = [f"{k}={v}" for k, v in self._thread_env().items()]
            return self.run_remote([*env_prefix, *cmd], timeout)
        # 本地模式下 cmd=[python, 脚本, ...]；脚本路径错时报 WinError 2（系统
        # 找不到指定的文件），完全看不出是「脚本没找到」还是「python 没找到」。
        # 这里提前判一次，给出能直接改配置的提示。
        target = cmd[1] if len(cmd) > 1 else ""
        if target and not Path(target).exists():
            return RunResult(False, "",
                             "找不到分析脚本：" + target +
                             "\n请检查 config 里的 analysis.code_root / analysis.code_subdir",
                             SCRIPT_MISSING)
        return self.run_local(cmd, timeout)


def _shell_quote(s: str) -> str:
    """Quote a single argument for POSIX shell."""
    if not s or any(ch in s for ch in " \t\n\"'\\$`;&|<>*?[]"):
        return "'" + s.replace("'", "'\\''") + "'"
    return s

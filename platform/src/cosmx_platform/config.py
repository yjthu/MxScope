"""Layered configuration loader: base.yaml -> <profile>.yaml -> env vars."""
from __future__ import annotations

import os
import shutil
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml
from pydantic_settings import BaseSettings, SettingsConfigDict

from cosmx_platform.schemas.analysis import AnalysisConfig


class Settings(BaseSettings):
    """Process-level settings, overrideable via COSMX_ env variables."""

    model_config = SettingsConfigDict(env_prefix="COSMX_", env_file=".env", extra="ignore")

    home: Path = Path(__file__).resolve().parents[2]
    # 任务库（SQLite）所在目录。默认 <home>/runs，但装在 NFS 上时必须挪到本地盘：
    # SQLite 的锁在 NFSv3（无 lockd）上会直接卡死——进程不报错，API 一直不返回，
    # 现场表现就是 /api/v1/runs 超时、platform.db 停在 0 字节。
    state_dir: Path | None = None
    config_profile: str = "local"
    ssh_password: str = ""

    @property
    def config_dir(self) -> Path:
        return self.home / "config"


@lru_cache
def get_settings() -> Settings:
    return Settings()


def _deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    out = dict(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def load_raw_config(profile: str | None = None,
                    settings: Settings | None = None) -> dict[str, Any]:
    """Load and merge YAML layers.

    Args:
        profile: Optional profile name; defaults to Settings.config_profile.
        settings: Optional settings override (tests pass a stub with
            ``home``/``config_dir``).

    Returns:
        Merged configuration dictionary.

    Raises:
        FileNotFoundError: If base.yaml is missing.
    """
    s = settings or get_settings()
    profile = profile or getattr(s, "config_profile", "") or ""
    base_path = s.config_dir / "base.yaml"
    if not base_path.exists():
        raise FileNotFoundError(f"base config not found: {base_path}")
    data = yaml.safe_load(base_path.read_text(encoding="utf-8")) or {}
    prof_path = s.config_dir / f"{profile}.yaml"
    if profile and prof_path.exists():
        data = _deep_merge(data, yaml.safe_load(prof_path.read_text(encoding="utf-8")) or {})
    return data


def analysis_config(settings: Settings | None = None) -> dict[str, Any]:
    """The ``analysis`` section of the merged config (profile-aware).

    Every module used to read ``base.yaml`` directly, which silently ignored the
    active profile — so a ``windows.yaml`` that switches to local execution had
    no effect. All callers now go through here.
    """
    return dict((load_raw_config(settings=settings) or {}).get("analysis") or {})


def is_remote(settings: Settings | None = None) -> bool:
    """True when analysis runs on the Linux host over SSH."""
    return bool(analysis_config(settings).get("remote_mode", False))


def data_root_str(settings: Settings | None = None) -> str:
    """Directory holding the raw sample folders, in the *compute* host's view.

    Remote mode: ``remote_data_root`` (a POSIX path, passed to SSH commands).
    Local mode: ``local_data_root`` or ``<home>/data/raw`` (always absolute).
    """
    s = settings or get_settings()
    a = analysis_config(s)
    if a.get("remote_mode"):
        return str(a.get("remote_data_root") or "")
    return str(a.get("local_data_root") or (s.home / "data" / "raw"))


def runs_root_str(settings: Settings | None = None) -> str:
    """Root of run directories on the compute host (POSIX when remote)."""
    s = settings or get_settings()
    a = analysis_config(s)
    if a.get("remote_mode"):
        return str(a.get("remote_runs_root") or "")
    # 统一正斜杠：Windows 下也能直接拼进命令行，避免混用两种分隔符
    return local_runs_dir(s).as_posix()


# --- 界面可改的路径配置（config/ui.json） ----------------------------------
# 放在 config/ 下而不是 runs/ 下：输出目录一旦改到别处，配置文件不能跟着走丢。
UI_SETTINGS_FILENAME = "ui.json"


def ui_settings_path(settings: Settings | None = None) -> Path:
    s = settings or get_settings()
    # 测试里传进来的假 settings 可能只有 home，没有 config_dir
    base = getattr(s, "config_dir", None) or (Path(s.home) / "config")
    return Path(base) / UI_SETTINGS_FILENAME


def load_ui_settings(settings: Settings | None = None) -> dict[str, Any]:
    import json
    try:
        data = json.loads(ui_settings_path(settings).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def save_ui_settings(patch: dict[str, Any],
                     settings: Settings | None = None) -> dict[str, Any]:
    """Merge ``patch`` into config/ui.json and return the merged result."""
    import json
    s = settings or get_settings()
    cur = load_ui_settings(s)
    cur.update({k: v for k, v in patch.items() if v is not None})
    path = ui_settings_path(s)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cur, ensure_ascii=False, indent=1), encoding="utf-8")
    return cur


def max_parallel_runs(settings: Settings | None = None) -> int:
    """How many main analysis runs the worker may execute concurrently.

    Stored in ``config/ui.json`` as ``max_parallel_runs`` (1–8, default 1 so
    existing installs behave exactly as before). ``COSMX_MAX_PARALLEL`` env
    overrides the file for deployments that manage config externally.
    """
    s = settings or get_settings()
    raw = os.environ.get("COSMX_MAX_PARALLEL")
    if raw in (None, ""):
        raw = load_ui_settings(s).get("max_parallel_runs", 1)
    try:
        n = int(raw)
    except (TypeError, ValueError):
        n = 1
    return max(1, min(8, n))


def state_dir(settings: Settings | None = None) -> Path:
    """任务库与进程日志所在目录。

    输出目录（``local_runs_dir``）允许改到别的盘，但任务库必须留在原处，
    否则换个输出目录就"看不见"所有历史任务了。

    ``COSMX_STATE_DIR`` / ``Settings.state_dir`` 可把它指到别处——装在 NFS
    共享盘上时必填：SQLite 依赖 POSIX 文件锁，NFSv3 上会静默卡死（见
    ``Settings.state_dir`` 的注释）。
    """
    s = settings or get_settings()
    override = getattr(s, "state_dir", None)
    if override:
        return Path(override).expanduser()
    return s.home / "runs"


def local_runs_dir(settings: Settings | None = None) -> Path:
    """Where this process keeps its own copy of run artifacts (always local).

    优先级：界面保存的 ``local_runs_root`` > yaml 的 ``local_runs_root`` > ``<home>/runs``。
    """
    s = settings or get_settings()
    override = str(load_ui_settings(s).get("local_runs_root") or "").strip()
    if override:
        return Path(override).expanduser()
    try:
        a = analysis_config(s)
    except (FileNotFoundError, AttributeError):
        # 测试里的 stub settings 只有 home；没有配置文件就退回默认目录
        return Path(s.home) / "runs"
    if not a.get("remote_mode"):
        return Path(str(a.get("local_runs_root") or (s.home / "runs")))
    return s.home / "runs"


_RUN_MARKERS = ("p1", "qc", "cluster", "annot", "adjudicate", "stability",
                "evaluation", "spatial", "transfer", "integration")


def _looks_like_run(p: Path) -> bool:
    """这个目录里到底有没有任务产物（而不是只剩一个空壳）。

    模块产物目录是 ``<run>/modules/<模块>/<job>/``：扩展模块先 mkdir 再检查
    前置条件时，会在**新**输出根下留下一串空目录。只按「目录存在」择根的话，
    历史任务会被这个空壳「抢走」——h5ad 找不到、重跑也写到错误的位置。
    """
    if not p.is_dir():
        return False
    if any((p / m).is_dir() for m in _RUN_MARKERS):
        return True
    return any(p.glob("report_r*.html")) or any(p.glob("config_r*.json"))


_WINDOWS_RESERVED = {"CON", "PRN", "AUX", "NUL",
                     *(f"COM{i}" for i in range(1, 10)),
                     *(f"LPT{i}" for i in range(1, 10))}
_BAD_COMPONENT_CHARS = set('/\\:*?"<>|')


def safe_path_component(value: str, label: str = "名称") -> str:
    """Validate a user-supplied name used as one directory component.

    ``run_id`` and ``dataset_id`` become ``runs/<run_id>`` and
    ``<data_root>/<dataset_id>``; a name containing ``/``, ``..`` or reserved
    characters would escape those roots (or fail only later on Windows).
    Unicode letters/spaces are allowed (Chinese task names are common).
    """
    s = str(value or "").strip()
    if not s:
        raise ValueError(f"{label}不能为空")
    if len(s) > 120:
        raise ValueError(f"{label}过长（最多 120 个字符）")
    if s in (".", "..") or ".." in s:
        raise ValueError(f"{label}不能包含 ..：{s}")
    if any(ch in _BAD_COMPONENT_CHARS or ord(ch) < 32 for ch in s):
        raise ValueError(f"{label}不能包含路径分隔符或保留字符：{s}")
    if s.endswith(".") or s.endswith(" "):
        raise ValueError(f"{label}不能以点或空格结尾：{s}")
    if s.split(".")[0].upper() in _WINDOWS_RESERVED:
        raise ValueError(f"{label}是系统保留名：{s}")
    return s


def run_dir(run_id: str, settings: Settings | None = None) -> Path:
    """某个任务的产物目录。

    换过输出根之后，旧任务仍留在原根下；这里做一次回退，免得历史结果全部 404。
    回退顺序是「真正存着产物的那个根」优先，其次才是任何存在的目录——
    只看存在性会被空壳目录骗到（见 ``_looks_like_run``）。
    """
    s = settings or get_settings()
    run_id = safe_path_component(run_id, "任务名称")
    cands = [local_runs_dir(s) / run_id, state_dir(s) / run_id]
    for cand in cands:
        if _looks_like_run(cand):
            return cand
    for cand in cands:
        if cand.exists():
            return cand
    return cands[0]


def db_path(settings: Settings | None = None) -> Path:
    """SQLite task store. 固定在 <home>/runs，不随输出目录变化。"""
    return state_dir(settings) / "platform.db"


def seed_state_db(settings: Settings | None = None) -> bool:
    """状态目录被挪到本地盘时，把随包演示快照的任务库复制过去。

    Linux 装在 NFS 上时 gen_config 会把 COSMX_STATE_DIR 指到本地盘（SQLite
    锁），而演示快照的 platform.db 在 ``<home>/runs/`` 下：不复制的话 API 读到的
    是空库，界面上看不到随包附带的演示任务（0.3.36 服务器实测）。任务产物仍
    在 ``<home>/runs/<id>``（local_runs_dir），所以只搬库文件、不搬目录。
    目标库已存在时不动，避免覆盖用户自己的任务记录。
    """
    s = settings or get_settings()
    dst = db_path(s)
    src = Path(s.home) / "runs" / "platform.db"
    tmp = dst.with_name(f"{dst.name}.seed-{os.getpid()}.tmp")
    try:
        if dst.resolve() == src.resolve() or not src.is_file() or dst.exists():
            return False
        dst.parent.mkdir(parents=True, exist_ok=True)
        # 先写临时文件再原子替换：API 与 worker 会同时启动并各自调用一次，
        # 直接 copy2 到目标可能被对方读到半个库（或被 SQLite 先建成 0 字节文件）。
        shutil.copy2(src, tmp)
        for suf in ("-wal", "-shm"):
            side = src.with_name(src.name + suf)
            if side.is_file():
                shutil.copy2(side, tmp.with_name(tmp.name + suf))
        if dst.exists():
            return False
        os.replace(tmp, dst)
        for suf in ("-wal", "-shm"):
            s2 = tmp.with_name(tmp.name + suf)
            if s2.exists():
                os.replace(s2, dst.with_name(dst.name + suf))
        return True
    except OSError:
        return False
    finally:
        for suf in ("", "-wal", "-shm"):
            f = tmp.with_name(tmp.name + suf)
            if f.exists():
                try:
                    f.unlink()
                except OSError:
                    pass


def load_analysis_config(profile: str | None = None) -> AnalysisConfig:
    """Build a validated AnalysisConfig from YAML layers.

    The framework-specific keys (analysis/server/paths) are ignored by the
    schema, which only keeps the analysis parameters.
    """
    raw = load_raw_config(profile)
    allowed = set(AnalysisConfig.model_fields)
    data = {k: v for k, v in raw.items() if k in allowed}
    run_cfg = raw.get("run", {}) or {}
    if "confirm_mode" in run_cfg:
        data["confirm_mode"] = run_cfg["confirm_mode"]
    if isinstance(data.get("dataset_ids"), str):
        data["dataset_ids"] = [x for x in data["dataset_ids"].split(",") if x]
    return AnalysisConfig(**data)

"""FastAPI entry point for the CosMx analysis platform."""
from __future__ import annotations

import base64
import hashlib
import hmac
import json
import os
import re
import shutil
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import uvicorn
from fastapi import BackgroundTasks, FastAPI, HTTPException, Request, Response
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from cosmx_platform.config import (_deep_merge, data_root_str, db_path, get_settings,
                                   load_analysis_config, load_raw_config,
                                   run_dir, safe_path_component, seed_state_db, state_dir)
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.analysis import AnalysisConfig
from cosmx_platform.schemas.dialog import PatchBatch
from cosmx_platform.services.param_spec import normalize_config

app = FastAPI(title="CosMx Platform", version="1.0.0")
_STATIC_DIR = Path(__file__).resolve().parent / "static"
@app.middleware("http")
async def _static_revalidate(request: Request, call_next):
    """静态资源必须每次回源校验。

    没写 Cache-Control 时浏览器会按 Last-Modified 做「启发式缓存」，
    改了 i18n.js 用户还看到旧文案（英文界面里冒出中文按钮就是这么来的）。
    """
    resp = await call_next(request)
    if request.url.path.startswith("/static/"):
        resp.headers["Cache-Control"] = "no-cache"
    return resp


# ---- 云上部署：可选的口令门禁 + 只读演示模式 ------------------------------
# 本地单机不需要；部署到公网/内网共享时用环境变量开启，避免为了一个口令改代码。
#   COSMX_BASIC_AUTH="user:pass"   开启 HTTP Basic 认证（浏览器会弹登录框）
#   COSMX_READONLY=1               只读：挡住所有 POST/PUT/DELETE（演示实例用）
def _basic_auth() -> tuple[str, str]:
    raw = os.environ.get("COSMX_BASIC_AUTH", "").strip()
    if not raw or ":" not in raw:
        return "", ""
    user, _, pwd = raw.partition(":")
    return user.strip(), pwd


def _readonly() -> bool:
    return os.environ.get("COSMX_READONLY", "").strip().lower() in ("1", "true", "yes", "on")


def _ask_password() -> JSONResponse:
    return JSONResponse(
        {"detail": "需要登录：请输入部署时设置的用户名与口令"},
        status_code=401, headers={"WWW-Authenticate": 'Basic realm="MxScope"'},
    )


@app.middleware("http")
async def _access_gate(request: Request, call_next):
    """口令门禁 + 只读模式。两个开关都没开时完全透明（本地单机零影响）。"""
    user, pwd = _basic_auth()
    if user:
        header = request.headers.get("authorization", "")
        if not header.lower().startswith("basic "):
            return _ask_password()
        try:
            raw = base64.b64decode(header.split(" ", 1)[1]).decode("utf-8", "replace")
        except Exception:  # noqa: BLE001 - 解码失败按未授权处理
            return _ask_password()
        got_user, _, got_pwd = raw.partition(":")
        if not (hmac.compare_digest(got_user, user) and hmac.compare_digest(got_pwd, pwd)):
            return _ask_password()
    if _readonly() and request.method not in ("GET", "HEAD", "OPTIONS"):
        return JSONResponse(
            {"detail": "这是只读演示实例：可以浏览与下载，不能提交任务或修改数据"},
            status_code=403,
        )
    return await call_next(request)


app.mount("/static", StaticFiles(directory=_STATIC_DIR), name="static")
_settings = get_settings()
_repo: SqliteRepo | None = None


def get_repo() -> SqliteRepo:
    """Lazily build the task repository so tests can substitute their own."""
    global _repo
    if _repo is None:
        # NFS 安装时状态目录被改到本地盘：先把随包演示快照的任务库搬过去，
        # 否则 UI 看到的是空库（快照在 <home>/runs 下）。
        seed_state_db(_settings)
        _repo = SqliteRepo(db_path(_settings))
        # Migrate the legacy YAML registry once; after that SQLite is the
        # single source of truth for available samples.
        from cosmx_platform.services.ingest_catalog import seed_from_yaml
        seed_from_yaml(_repo, _settings)
    return _repo


def _require_run_dir(run_id: str) -> None:
    """确认任务产物目录存在。

    必须走 ``run_dir()``：它带「换过输出根之后旧任务仍在原根下」的回退。
    在这里写死 ``<home>/runs`` 会让改过输出目录的用户对**所有**历史任务
    都收到「run not found」——工作区文件、表格、产出、画图全部打不开。
    """
    if not run_dir(run_id, get_settings()).exists():
        raise HTTPException(404, "run not found")


def _archive_dir(base: Path, arcprefix: str) -> Path:
    """把目录打成临时 ZIP（调用方负责删）。

    大产物目录（含 h5ad / tif）不进包：这类文件动辄几个 GB，浏览器下载
    体验很差，而且原始数据本身就在磁盘上，没有重复打包的意义。
    JSON（汇总、参数快照、MANIFEST 等）是内部交换格式，同样不进任何网页下载包。
    """
    tmpdir = state_dir(_settings) / ".tmp"
    tmpdir.mkdir(parents=True, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(suffix=".zip", dir=tmpdir)
    os.close(fd)
    skip = {".h5ad", ".h5", ".tif", ".tiff", ".zarr"}
    with zipfile.ZipFile(tmp_path, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in sorted(base.rglob("*")):
            if not p.is_file() or p.name.endswith(".zip") or p.suffix in skip:
                continue
            if p.suffix.lower() == ".json":
                continue
            zf.write(p, f"{arcprefix}/{p.relative_to(base).as_posix()}")
    return Path(tmp_path)


class CreateRunRequest(BaseModel):
    run_id: str
    dataset_ids: list[str]
    config: dict[str, Any] | None = None
    profile: str | None = None
    n_cells: int = 0
    n_genes: int = 0


@app.get("/api/v1/health")
def health() -> dict[str, Any]:
    """Liveness probe + which compute backend is active (local / remote SSH)."""
    from cosmx_platform.config import analysis_config
    a = analysis_config(_settings)
    return {"status": "ok", "time": datetime.now(timezone.utc).isoformat(),
            "mode": "remote" if a.get("remote_mode") else "local",
            "python": str(a.get("python") or ""),
            "data_root": data_root_str(_settings),
            "auth": bool(_basic_auth()[0]), "readonly": _readonly(),
            # 只读演示实例的自定义提示（留空则前端用内置中英文案）。
            # 中英分开：部署方只写中文时，英文界面仍用内置英文案，不会中英混排。
            "notice": os.environ.get("COSMX_DEMO_NOTICE", "").strip(),
            "notice_en": os.environ.get("COSMX_DEMO_NOTICE_EN", "").strip()}


@app.get("/api/v1/license")
def license_info() -> dict[str, Any]:
    """授权 + 试用状态（页面顶栏与「申请授权」弹窗都读这个）。

    返回里除 license 本身，还有 ``trial``（首次启动计时）与 ``blocked``
    （试用到期且无有效授权时为 True，此时提交新分析会被拦下）。
    """
    from cosmx_platform.services.license import entitlement_status
    return entitlement_status()


@app.post("/api/v1/license")
def license_install(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """接收页面粘贴/上传的 license 并激活（先验签、验指纹、验有效期，再落盘）。"""
    from cosmx_platform.services.license import entitlement_status, save_license

    body = payload or {}
    text = body.get("license")
    if not text:
        raise HTTPException(400, "license 内容为空")
    saved = save_license(text)
    if not saved.get("saved"):
        raise HTTPException(400, {"code": "invalid_license", **saved})
    return entitlement_status()


def _require_entitlement() -> None:
    """试用到期且没有有效授权时，拦下「新建分析」这类要跑算力的接口。

    只拦提交，不拦查看：客户到期后仍能打开历史结果、导出报告，不会突然瘫痪。
    """
    from cosmx_platform.services.license import entitlement_status

    st = entitlement_status()
    if st.get("blocked"):
        raise HTTPException(402, {
            "code": "license_required",
            "message": "试用期已结束，请激活授权后继续提交分析。",
            "machine": st.get("machine"),
            "trial_days": (st.get("trial") or {}).get("days"),
        })


@app.get("/api/v1/system")
def system_info() -> dict[str, Any]:
    """Environment report for the Windows launcher /「系统信息」卡片。"""
    import platform
    import sys
    from cosmx_platform.config import (analysis_config, data_root_str,
                                       db_path, local_runs_dir)
    from cosmx_platform.services.runner import AnalysisRunner
    a = analysis_config(_settings)
    runner = AnalysisRunner(_settings)
    probe = runner.build_command("cosmx_reader.py", [])
    return {
        "os": platform.platform(),
        "python": sys.version.split()[0],
        "executable": sys.executable,
        "mode": "remote" if a.get("remote_mode") else "local",
        "analysis_python": str(a.get("python") or ""),
        "wrapper": str(a.get("wrapper") or ""),
        "code_root": str(a.get("code_root") or ""),
        "data_root": data_root_str(_settings),
        "runs_dir": str(local_runs_dir(_settings)),
        "db": str(db_path(_settings)),
        "sample_script": probe[1] if len(probe) > 1 else "",
        "sample_script_exists": bool(len(probe) > 1 and Path(probe[1]).exists()),
    }


@app.get("/api/v1/config")
def get_config(profile: str | None = None) -> dict[str, Any]:
    return load_raw_config(profile)


@app.get("/api/v1/config/schema")
def get_param_schema() -> dict[str, Any]:
    import yaml
    p = get_settings().config_dir / "param_schema.yaml"
    if not p.exists():
        raise HTTPException(404, "param schema not found")
    return yaml.safe_load(p.read_text(encoding="utf-8")) or {}


@app.get("/api/v1/datasets")
def list_datasets() -> list[dict[str, Any]]:
    from cosmx_platform.services.catalog import list_datasets as _list
    return _list()


@app.get("/api/v1/fs/dirs")
def list_dirs(path: str = "") -> dict[str, Any]:
    """列出本机目录下的子目录，供「扫描文件夹」挑路径（本地模式）。

    浏览器出于安全限制只会交出文件夹名、给不出绝对路径，所以目录浏览必须由
    服务端来做。远程模式下不接管：那种情况下路径在另一端，手填更直接。
    """
    from cosmx_platform.config import is_remote
    s = get_settings()
    if is_remote(s):
        raise HTTPException(400, "远程模式下请在输入框里直接填服务器路径")
    raw = path.strip().strip('"').strip("'")
    base = Path(raw).expanduser() if raw else Path(data_root_str(s))
    try:
        base = base.resolve()
    except OSError as exc:  # noqa: BLE001 - 盘符不存在等
        raise HTTPException(400, f"路径无效：{base}") from exc
    if not base.is_dir():
        raise HTTPException(404, f"目录不存在：{base}")
    dirs: list[dict[str, str]] = []
    try:
        with os.scandir(base) as it:
            for e in it:
                if e.name.startswith("."):
                    continue
                try:
                    if not e.is_dir():
                        continue
                except OSError:
                    continue
                dirs.append({"name": e.name, "path": str(Path(e.path))})
    except PermissionError as exc:
        raise HTTPException(403, f"没有读取权限：{base}") from exc
    dirs.sort(key=lambda d: d["name"].lower())
    parent = str(base.parent) if base.parent != base else ""
    return {"path": str(base), "parent": parent, "dirs": dirs,
            "is_data_root": str(base) == str(Path(data_root_str(s)).resolve())}


# ---------- CellTypist 自定义模型（本地登记，不参与自动下载） ----------
@app.get("/api/v1/celltypist/models")
def celltypist_models() -> dict[str, Any]:
    """已登记的本地模型。"""
    from cosmx_platform.services import celltypist_models as ct

    return {"models": ct.list_models(), "dir": str(ct.models_dir())}


@app.post("/api/v1/celltypist/models")
async def celltypist_upload(request: Request, name: str = "",
                            note: str = "") -> dict[str, Any]:
    """上传一个 .pkl 模型（裸字节流，边收边写盘）。

    只允许本地模式：远程模式下文件在计算主机上，应由那边放好再登记。
    """
    import tempfile

    from cosmx_platform.config import is_remote
    from cosmx_platform.services import celltypist_models as ct

    if is_remote(get_settings()):
        raise HTTPException(400, "远程模式下模型文件在计算主机上，"
                                 "请先放到服务器再登记。")
    limit = 512 * 1024 ** 2
    incoming = Path(tempfile.mkdtemp(prefix="ct_model_"))
    dest = incoming / (name or "model.pkl")
    written = 0
    try:
        with open(dest, "wb") as fh:
            async for chunk in request.stream():
                if not chunk:
                    continue
                written += len(chunk)
                if written > limit:
                    raise HTTPException(413, "模型文件超过 512 MB 上限")
                fh.write(chunk)
        if not written:
            raise HTTPException(400, "空文件：请选择 .pkl 模型")
        return ct.save_upload(dest, name or dest.name, note=note)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    finally:
        shutil.rmtree(incoming, ignore_errors=True)


@app.delete("/api/v1/celltypist/models/{model_id}")
def celltypist_delete(model_id: str) -> dict[str, Any]:
    from cosmx_platform.services import celltypist_models as ct

    try:
        return ct.delete_model(model_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc


@app.get("/api/v1/celltypist/models/{model_id}/overlap")
def celltypist_overlap(model_id: str, run_id: str = "") -> dict[str, Any]:
    """模型与某个任务 panel 的重叠率：跑之前先看能不能用。"""
    from cosmx_platform.services import celltypist_models as ct

    genes: list[str] = []
    if run_id:
        rec = get_repo().get_run(run_id)
        if not rec:
            raise HTTPException(404, "run not found")
        from cosmx_platform.services.objects import master_h5ad
        h5 = master_h5ad(run_dir(run_id, get_settings()))
        if h5.is_file():
            try:
                import anndata as ad

                genes = [str(g) for g in ad.read_h5ad(h5, backed="r").var_names]
            except Exception as exc:      # noqa: BLE001
                raise HTTPException(500, f"读取任务基因列表失败：{exc}") from exc
    try:
        out = ct.overlap(model_id, genes)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    out["run_id"] = run_id
    return out


# ---------- 蛋白分析（独立子系统，不复用 runs / revision） ----------
# 只读目录、后台线程算、产物落 runs_protein/；RNA 侧的接口与表都没动。
@app.get("/api/v1/protein/modules")
def protein_modules() -> dict[str, Any]:
    """蛋白扩展模块清单（前端据此渲染勾选项，新增模块不用改界面）。"""
    from cosmx_platform.services import protein_jobs

    out = []
    for mid, spec in protein_jobs.MODULES.items():
        # 声明的字段要**整份透传**（default_on / reads 这些前端和测试都要用），
        # 只挑几个键会让「默认勾选」这类属性静默丢失。
        item = {k: v for k, v in spec.items() if k != "script"}
        item["id"] = mid
        out.append(item)
    return {"modules": out, "builtin": list(protein_jobs.TASKS)}


@app.get("/api/v1/protein/samples")
def protein_samples(path: str = "", registry: int = 0) -> dict[str, Any]:
    """蛋白样本列表。三种取法，语义各不相同：

    * ``path`` 指定目录 → 扫这个目录，并把命中的样本**追加**进注册表，
      返回「本次扫描 + 已登记」的合集；
    * ``registry=1``（页面加载用）→ 只返回已登记的样本，不扫盘（百万细胞的
      metadata 数一遍要几十秒，页面一进来不该做这件事）；
    * 都不给 → 保持老行为：扫平台默认数据根，只返回本次结果，不写注册表。

    早先「扫描=替换整张表」，换个目录再扫，上一个样本就从界面消失（当前选用
    也被换掉），看起来像新样本把旧样本覆盖了。现在扫描是追加，注册表存在
    平台设置的 ``protein_samples`` 里，重启后仍在。
    """
    from cosmx_platform.services import protein_jobs

    def _merged(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        merged: dict[str, dict[str, Any]] = {}
        for r in rows:
            merged[protein_jobs._registry_key(str(r.get("path") or ""))] = r
        for r in protein_jobs.registry_rows():
            k = protein_jobs._registry_key(str(r.get("path") or ""))
            merged.setdefault(k, r)
        return list(merged.values())

    scanned: list[dict[str, Any]] = []
    split_warnings: list[dict[str, str]] = []
    if path:
        scanned = protein_jobs.scan_samples(path)
        # 多 FOV 样本的蛋白目录（带 FOVindexing.csv）扫描时自动拆分，与 RNA 一致
        if scanned:
            from cosmx_platform.services import protein_fov
            for r in list(scanned):
                if r.get("split_child"):
                    continue
                res = protein_fov.auto_split_if_needed(str(r.get("path") or ""))
                if res and not res.get("ok"):
                    split_warnings.append({
                        "path": str(r.get("path") or ""),
                        "error": str(res.get("error") or "")})
        if scanned:
            # 自动拆分可能追加了子样本路径：重新扫描目录以把它们也纳入本次列表
            fresh = protein_jobs.scan_samples(path)
            seen = {protein_jobs._registry_key(str(r.get("path") or "")) for r in scanned}
            for r in fresh:
                k = protein_jobs._registry_key(str(r.get("path") or ""))
                if k not in seen:
                    scanned.append(r)
                    seen.add(k)
            # 自动拆分后父行的 split_children 需要重算（首次 scan 时子样本还不存在）
            scanned = protein_jobs.enrich_samples(scanned)
            protein_jobs.register_samples(
                [str(r.get("path") or "") for r in scanned])
        rows = _merged(scanned)
    elif registry:
        rows = protein_jobs.registry_rows()
    else:
        rows = protein_jobs.scan_samples(None)
    return {"available": bool(rows), "samples": rows, "root": path or "",
            "max_protein_cols": protein_jobs._MAX_PROTEIN_COLS,
            "registered": len(protein_jobs.registry_rows()) if rows else 0,
            "scanned": len(scanned),
            **({"split_warnings": split_warnings} if split_warnings else {})}


@app.delete("/api/v1/protein/samples")
def protein_sample_remove(path: str) -> dict[str, Any]:
    """把一条蛋白样本从注册表里移除（只动列表，不删磁盘数据）。"""
    from cosmx_platform.services import protein_jobs

    if not path.strip():
        raise HTTPException(400, "path 不能为空")
    remaining = protein_jobs.unregister_sample(path)
    return {"removed": path, "remaining": len(remaining)}


class ProteinFovMapPreviewRequest(BaseModel):
    """蛋白导出：上传 FOV 样本信息表后的无副作用预览。"""

    path: str = ""
    sheet: str = ""


@app.post("/api/v1/protein/fov-map/preview")
def preview_protein_fov_map(req: ProteinFovMapPreviewRequest) -> dict[str, Any]:
    from cosmx_platform.services import protein_fov
    from cosmx_platform.services.fov_split import sheet_kind

    target = str(req.path or "").strip()
    if not target:
        raise HTTPException(400, "缺少目标蛋白样本路径 path")
    sheet = str(req.sheet or "")
    if not sheet.strip():
        raise HTTPException(400, "空 CSV")
    try:
        kind = sheet_kind(sheet)
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(400, f"无法解析 CSV：{exc}") from exc
    if kind != "fov_map":
        raise HTTPException(
            400, "这张表不是 FOV 样本映射表（需要 FOV 列与样本身份列）")
    try:
        out = protein_fov.preview_manual_mapping(target, sheet)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    return {"is_fov_map": True, **out}


class ProteinFovMapSplitRequest(BaseModel):
    """蛋白导出：确认拆分 FOV 样本信息表（创建子目录，暂不注册）。"""

    path: str = ""
    sheet: str = ""


@app.post("/api/v1/protein/fov-map/split")
def split_protein_fov_map(req: ProteinFovMapSplitRequest) -> dict[str, Any]:
    from cosmx_platform.services import protein_fov
    from cosmx_platform.services.fov_split import sheet_kind

    target = str(req.path or "").strip()
    if not target:
        raise HTTPException(400, "缺少目标蛋白样本路径 path")
    sheet = str(req.sheet or "")
    if not sheet.strip():
        raise HTTPException(400, "空 CSV")
    try:
        kind = sheet_kind(sheet)
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(400, f"无法解析 CSV：{exc}") from exc
    if kind != "fov_map":
        raise HTTPException(
            400, "这张表不是 FOV 样本映射表（需要 FOV 列与样本身份列）")
    try:
        return protein_fov.write_manual_mapping(target, sheet, register=False)
    except ValueError as exc:
        if getattr(exc, "code", "") == "no_fov_overlap":
            raise HTTPException(400, detail={
                "code": "no_fov_overlap",
                "message": str(exc),
                "uploaded_fovs": list(getattr(exc, "uploaded_fovs", []) or []),
                "data_fovs": list(getattr(exc, "data_fovs", []) or []),
            }) from exc
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/protein/fov-map/pending")
def pending_protein_fov_map(path: str = "") -> dict[str, Any]:
    from cosmx_platform.services import protein_fov

    target = str(path or "").strip()
    if not target:
        raise HTTPException(400, "缺少目标蛋白样本路径 path")
    try:
        return protein_fov.pending_split(target)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


class ProteinFovMapRegisterRequest(BaseModel):
    """蛋白导出：确认样本注册（把待确认的子样本加入蛋白样本注册表）。"""

    path: str = ""


@app.post("/api/v1/protein/fov-map/register")
def register_protein_fov_map(req: ProteinFovMapRegisterRequest) -> dict[str, Any]:
    from cosmx_platform.services import protein_fov

    target = str(req.path or "").strip()
    if not target:
        raise HTTPException(400, "缺少目标蛋白样本路径 path")
    try:
        return protein_fov.commit_pending_split(target)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/protein/upload")
async def protein_upload(request: Request, name: str = "",
                         overwrite: int = 0) -> dict[str, Any]:
    """上传蛋白导出的 ZIP 并解到数据根下（本地模式）。

    与数据集上传同一套「边收边写盘」的做法：蛋白包也有几百 MB，multipart 会
    先整体缓冲一次再拷一遍。
    """
    import tempfile

    from cosmx_platform.config import is_remote
    from cosmx_platform.services import protein_jobs

    if is_remote(get_settings()):
        raise HTTPException(
            400, "远程模式下蛋白数据在计算主机上，平台不接收本地压缩包；"
                 "请用「手动填路径」直接指向服务器目录。")
    limit = 8 * 1024 ** 3
    clen = int(request.headers.get("content-length") or 0)
    if clen and clen > limit:
        raise HTTPException(413, f"压缩包超过 {limit / 1024 ** 3:.0f} GB 上限")

    incoming = Path(tempfile.mkdtemp(prefix="protein_upload_"))
    zpath = incoming / "upload.zip"
    written = 0
    try:
        with open(zpath, "wb") as fh:
            async for chunk in request.stream():
                if not chunk:
                    continue
                written += len(chunk)
                if written > limit:
                    raise HTTPException(413, f"压缩包超过 {limit / 1024 ** 3:.0f} GB 上限")
                fh.write(chunk)
        if written == 0:
            raise HTTPException(400, "空文件：请选择 .zip 压缩包")
        info = protein_jobs.import_zip(zpath, name=name, overwrite=bool(overwrite))
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    finally:
        shutil.rmtree(incoming, ignore_errors=True)
        try:
            zpath.unlink(missing_ok=True)
        except OSError:
            pass
    # 多 FOV 样本的蛋白压缩包解出后同样自动拆分（与 RNA 上传 ZIP 一致）
    split = None
    try:
        from cosmx_platform.services import protein_fov
        split = protein_fov.auto_split_if_needed(str(info.get("path") or ""))
    except Exception as exc:  # noqa: BLE001 - upload succeeded; splitting is best-effort
        split = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
    if split:
        if split.get("ok") and split.get("created"):
            info = dict(info)
            info["split"] = {
                "created": list(split.get("created") or []),
                "n_samples": split.get("n_samples"),
                "n_fov_analyzed": split.get("n_fov_analyzed"),
                "note": split.get("note", ""),
            }
        elif not split.get("ok"):
            info = dict(info)
            info["split_warning"] = str(split.get("error") or "")
    return info


@app.get("/api/v1/protein/inspect")
def protein_inspect(path: str) -> dict[str, Any]:
    """检查一个目录能不能当蛋白样本用（手动填路径时即时反馈）。"""
    from cosmx_platform.services import protein_jobs

    if not path.strip():
        raise HTTPException(400, "path 不能为空")
    info = protein_jobs.looks_like_protein(Path(path))
    if info["reason"] != "ok":
        raise HTTPException(400, f"这个目录不是可用的蛋白导出：{info['reason']}")
    return info


@app.post("/api/v1/protein/jobs")
def protein_job_start(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """触发一次蛋白分析（qc 与/或 cluster），立即返回任务，前端轮询。"""
    _require_entitlement()
    from cosmx_platform.services import protein_jobs

    body = payload or {}
    try:
        return protein_jobs.start(str(body.get("sample") or ""),
                                  list(body.get("tasks") or []),
                                  dict(body.get("params") or {}))
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/protein/jobs")
def protein_jobs_list(limit: int = 20, scope: str = "all") -> list[dict[str, Any]]:
    """scope=main 只列主线（qc/cluster），module 只列扩展模块，all 全列。

    蛋白页与 RNA 一致：④ 是任务，⑤ 是执行记录，两个列表不能混在一起。
    """
    from cosmx_platform.services import protein_jobs

    if scope not in ("all", "main", "module"):
        raise HTTPException(400, f"scope 只能是 all/main/module，收到 {scope}")
    rows = protein_jobs.list_jobs(limit=limit, scope=scope)
    for j in rows:
        j["files"] = protein_jobs.job_files(j["job_id"])
    return rows


@app.get("/api/v1/protein/jobs/{job_id}")
def protein_job_get(job_id: str) -> dict[str, Any]:
    from cosmx_platform.services import protein_jobs

    job = protein_jobs.job_payload(job_id)
    if not job:
        raise HTTPException(404, "job not found")
    return job


@app.get("/api/v1/protein/jobs/{job_id}/cells")
def protein_job_cells(job_id: str, max_cells: int = 20000) -> dict[str, Any]:
    """逐细胞坐标 + 簇/谱系，供前端画交互散点（Plotly）。

    只回数组不回报表：3 万个点的 JSON 还塞得动，CSV 解析交给浏览器反而更慢。
    按谱系抽样而不是随机抽，保证小群体（T/B 细胞）不会在降采样里消失。
    """
    from cosmx_platform.services import protein_jobs

    job = protein_jobs.get_job(job_id)
    if not job:
        raise HTTPException(404, "job not found")
    p = Path(job["output_dir"]) / "cluster" / "protein_cells.csv"
    if not p.is_file():
        raise HTTPException(404, "该任务没有聚类结果")
    df = pd.read_csv(p)
    if max_cells and len(df) > max_cells:
        # 按 label 分层抽样：小谱系整群保留，大群按比例缩
        share = max_cells / len(df)
        parts = []
        for _lab, g in df.groupby("label", dropna=False):
            k = max(1, int(round(len(g) * share)))
            parts.append(g.sample(min(k, len(g)), random_state=0))
        df = pd.concat(parts).sort_index()

    def col(name: str) -> list:
        if name not in df.columns:
            return []
        s = df[name]
        return [None if pd.isna(v) else (round(float(v), 3)
                                        if isinstance(v, (int, float, np.floating))
                                        else str(v)) for v in s]

    return {
        "job_id": job_id,
        "n_total": int(len(pd.read_csv(p, usecols=["cell_key"]))),
        "n_shown": int(len(df)),
        "cell_key": col("cell_key"),
        "fov": col("fov"),
        "x": col("x_local"),
        "y": col("y_local"),
        "umap1": col("umap1"),
        "umap2": col("umap2"),
        "cluster": col("cluster"),
        "label": col("label"),
    }


@app.get("/api/v1/protein/jobs/{job_id}/package")
def protein_job_package(job_id: str) -> FileResponse:
    """整包下载：把一次任务的全部产物打成一个 ZIP。"""
    from cosmx_platform.services import protein_jobs

    try:
        z = protein_jobs.package(job_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    return FileResponse(z, media_type="application/zip",
                        filename=f"{job_id}_protein_results.zip")


@app.get("/api/v1/protein/jobs/{job_id}/purge-preview")
def protein_purge_preview(job_id: str) -> dict[str, Any]:
    """清除前的账目：多少文件、多大、能不能清。"""
    from cosmx_platform.services import protein_jobs

    try:
        return protein_jobs.purge_preview(job_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc


@app.post("/api/v1/protein/jobs/{job_id}/purge")
def protein_purge(job_id: str, payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """清除产物：默认移进 ``runs_protein/.trash``，``hard`` 才真删。"""
    from cosmx_platform.services import protein_jobs

    body = payload or {}
    if str(body.get("confirm") or "") != job_id:
        raise HTTPException(400, "需要回填任务 ID 才能清除")
    try:
        return protein_jobs.purge(job_id, hard=bool(body.get("hard")))
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.delete("/api/v1/protein/jobs/{job_id}")
def protein_forget(job_id: str) -> dict[str, Any]:
    """只从任务列表移除，磁盘产物保留（对应 RNA 的「删除任务记录」）。"""
    from cosmx_platform.services import protein_jobs

    try:
        return protein_jobs.forget(job_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/protein/jobs/clear")
def protein_clear_finished(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """隐藏已结束的记录（运行中的与产物都不动）；scope 可限定主线/模块。"""
    from cosmx_platform.services import protein_jobs

    scope = str((payload or {}).get("scope") or "all")
    if scope not in ("all", "main", "module"):
        raise HTTPException(400, f"scope 只能是 all/main/module，收到 {scope}")
    return protein_jobs.clear_finished(scope)


@app.get("/api/v1/protein/clear-preview")
def protein_clear_preview(scope: str = "all") -> dict[str, Any]:
    """隐藏前先报数：多少条会隐藏、多少条在跑、已经隐藏了多少。"""
    from cosmx_platform.services import protein_jobs

    if scope not in ("all", "main", "module"):
        raise HTTPException(400, f"scope 只能是 all/main/module，收到 {scope}")
    return protein_jobs.clear_preview(scope)


@app.get("/api/v1/protein/hidden-jobs")
def protein_hidden_jobs() -> dict[str, Any]:
    """被「隐藏已结束」藏起来的记录（前端据此显示「恢复」入口）。"""
    from cosmx_platform.services import protein_jobs

    ids = protein_jobs.hidden_list()
    return {"n": len(ids), "ids": ids}


@app.post("/api/v1/protein/hidden-jobs/restore")
def protein_restore_hidden() -> dict[str, Any]:
    """把隐藏的记录放回列表；产物从未被动过。"""
    from cosmx_platform.services import protein_jobs

    return protein_jobs.restore_hidden()


@app.get("/api/v1/protein/jobs/{job_id}/file/{task}/{name}")
def protein_job_file(job_id: str, task: str, name: str,
                     inline: int = 0) -> FileResponse:
    """下载/预览一个产物。

    ``inline=1`` 时用 ``Content-Disposition: inline``：PDF 才能在 iframe 里预览，
    否则浏览器一律按附件下载（页面里点 PDF 会「直接下载」）。
    """
    if name.lower().endswith(".json"):
        raise HTTPException(404, "file not found")
    from cosmx_platform.services import protein_jobs

    try:
        p = protein_jobs.file_path(job_id, task, name)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    return FileResponse(p, filename=name,
                        content_disposition_type="inline" if inline else "attachment")


@app.get("/api/v1/fs/files")
def list_files(path: str = "", ext: str = "") -> dict[str, Any]:
    """列出目录下的子目录与文件，供「选择 marker 文件 / .gmt」这类参数用。

    和 ``/fs/dirs`` 的区别是这里**也列文件**：浏览器给不出绝对路径，而这类参数
    要的是某个具体文件的完整路径。``ext`` 用逗号分隔限定扩展名（不带点）。
    """
    from cosmx_platform.config import is_remote
    s = get_settings()
    if is_remote(s):
        raise HTTPException(400, "远程模式下请在输入框里直接填服务器路径")
    raw = path.strip().strip('"').strip("'")
    base = Path(raw).expanduser() if raw else Path(data_root_str(s))
    try:
        base = base.resolve()
    except OSError as exc:  # noqa: BLE001
        raise HTTPException(400, f"路径无效：{base}") from exc
    if not base.is_dir():
        raise HTTPException(404, f"目录不存在：{base}")
    wanted = {("." + x.strip().lower().lstrip(".")) for x in ext.split(",") if x.strip()}
    dirs: list[dict[str, str]] = []
    files: list[dict[str, Any]] = []
    try:
        with os.scandir(base) as it:
            for e in it:
                if e.name.startswith("."):
                    continue
                try:
                    if e.is_dir():
                        dirs.append({"name": e.name, "path": str(Path(e.path))})
                        continue
                    if not e.is_file():
                        continue
                    suffix = Path(e.name).suffix.lower()
                    if wanted and suffix not in wanted:
                        continue
                    files.append({"name": e.name, "path": str(Path(e.path)),
                                  "size": e.stat().st_size})
                except OSError:
                    continue
    except PermissionError as exc:
        raise HTTPException(403, f"没有读取权限：{base}") from exc
    dirs.sort(key=lambda d: d["name"].lower())
    files.sort(key=lambda f: f["name"].lower())
    return {"path": str(base), "parent": str(base.parent) if base.parent != base else "",
            "dirs": dirs, "files": files, "ext": sorted(wanted)}


@app.post("/api/v1/datasets/scan")
def scan_datasets(payload: dict[str, Any]) -> dict[str, Any]:
    from cosmx_platform.services.ingest_catalog import scan_folder
    try:
        result = scan_folder(str(payload.get("path", "")))
    except (ValueError, RuntimeError) as exc:
        raise HTTPException(400, str(exc)) from exc
    rows = list(result.get("samples") or [])
    protein = [r for r in rows if str(r.get("kind") or "rna") == "protein"]
    if protein:
        # 蛋白导出不能当 RNA 样本：同目录不会有 exprMat 之外的 RNA 产物，硬登记
        # 只会在提交时得到「强度之和」这种没有意义的 counts。
        result["samples"] = [r for r in rows if r not in protein]
        result["protein"] = protein
        result["protein_hint"] = (
            f"{len(protein)} 个目录是蛋白导出，已跳过；请到「空间蛋白」页分析。")
    return result


@app.post("/api/v1/datasets/upload")
async def upload_dataset(request: Request, name: str = "", overwrite: int = 0,
                         root: str = "", auto_split: int = 1) -> dict[str, Any]:
    """上传一个数据集文件夹的压缩包（ZIP），解压后自动登记为样本。

    用裸字节流而不是 multipart：CosMx 数据集动辄几百 MB 到几 GB，
    multipart 会把整个请求先缓冲进内存/临时文件再多拷贝一次；这里边收边写盘。
    前端用 XHR 的 upload.onprogress 显示进度。
    """
    from cosmx_platform.config import is_remote
    from cosmx_platform.services.ingest_catalog import import_zip
    s = get_settings()
    if is_remote(s):
        raise HTTPException(
            400, "远程分析模式下数据在计算主机上，平台不接收本地压缩包。"
                 "请先把压缩包解压到服务器的数据目录，再用「扫描文件夹」登记；"
                 "或用「数据文件夹」直接填服务器上的路径。")

    limit = 16 * 1024 ** 3
    clen = int(request.headers.get("content-length") or 0)
    if clen and clen > limit:
        raise HTTPException(413, f"压缩包超过 {limit / 1024 ** 3:.0f} GB 上限")

    incoming = Path(tempfile.mkdtemp(prefix="cosmx_upload_"))
    zpath = incoming / "upload.zip"
    written = 0
    try:
        with open(zpath, "wb") as fh:
            async for chunk in request.stream():
                if not chunk:
                    continue
                written += len(chunk)
                if written > limit:
                    raise HTTPException(413, f"压缩包超过 {limit / 1024 ** 3:.0f} GB 上限")
                fh.write(chunk)
        if written == 0:
            raise HTTPException(400, "空文件：请选择 .zip 压缩包")
        result = import_zip(zpath, root=root, name=name, overwrite=bool(overwrite))
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    finally:
        shutil.rmtree(incoming, ignore_errors=True)

    # 解压成功后立即登记，用户回到样本表就能勾选，不必再点一次扫描
    try:
        get_repo().upsert_sample(result["sample"])
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(500, f"解压完成但样本登记失败：{str(exc)[:200]}") from exc
    split = None
    if auto_split and int(result["sample"].get("n_fov_samples") or 0) > 1:
        from cosmx_platform.services.fov_split import split_dataset
        try:
            split = split_dataset(result["sample"]["sample_id"])
        except ValueError as exc:
            split = {"error": str(exc)[:300]}
    return {"ok": True, "registered": True, "bytes": written, "split": split, **result}


class FovMapValidateRequest(BaseModel):
    """上传 FOV 样本信息表后的形式检查（仅检查表格本身，不访问数据）。"""

    sheet: str = ""


@app.post("/api/v1/datasets/fov-map/validate")
def validate_fov_map_api(req: FovMapValidateRequest) -> dict[str, Any]:
    """形式检查：列是否齐全、有无数据行、每行 FOV/样本是否填写、FOV 是否冲突。"""
    from cosmx_platform.services.fov_split import validate_fov_map

    return validate_fov_map(req.sheet)


class FovMapPreviewRequest(BaseModel):
    """上传 FOV 样本信息表后的确认前预览：只算交集与数量，不写文件/不注册。"""

    sheet: str = ""
    dataset_id: str = ""


@app.post("/api/v1/datasets/fov-map/preview")
def preview_fov_map(req: FovMapPreviewRequest) -> dict[str, Any]:
    """FOV 样本信息表导入前的预览（无副作用）。

    返回将注册的样本数、与数据有交集的 FOV 数及各自的样本/FOV 明细；
    调用方把数量展示给用户确认后才调用 ``/datasets/register``。非 FOV 映射
    的普通 metadata 样本表返回 ``is_fov_map=false``，调用方按原流程直接导入。
    """
    from cosmx_platform.services.fov_split import (preview_manual_mapping,
                                                    sheet_dataset_id, sheet_kind)

    sheet = str(req.sheet or "")
    if not sheet.strip():
        raise HTTPException(400, "空 CSV")
    try:
        kind = sheet_kind(sheet)
    except Exception as exc:  # noqa: BLE001 - malformed CSV -> readable 400
        raise HTTPException(400, f"无法解析 CSV：{exc}") from exc
    if kind != "fov_map":
        return {"is_fov_map": False}
    target = str(req.dataset_id or "").strip() or sheet_dataset_id(sheet)
    if not target:
        raise HTTPException(
            400,
            "导入的是 FOV 样本映射表：请先在样本表中只勾选一个目标数据集再导入，"
            "或在 CSV 中增加 dataset_id 列指明它属于哪个数据集")
    try:
        out = preview_manual_mapping(target, sheet)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    return {"is_fov_map": True, **out}


class FovMapSplitRequest(BaseModel):
    """确认拆分 FOV 样本信息表：写映射并创建子样本目录，暂不注册。"""

    sheet: str = ""
    dataset_id: str = ""


@app.post("/api/v1/datasets/fov-map/split")
def split_fov_map(req: FovMapSplitRequest) -> dict[str, Any]:
    """拆分 FOV 样本信息表（第一步，可重复调用）。

    只写映射并创建子样本目录，返回待注册的子样本清单；不会把子样本写入
    样本库。调用方展示拆分明细，用户点击「确认样本注册」后再调用
    ``/datasets/fov-map/register``。同一张表重复调用返回同一份待注册结果。
    """
    from cosmx_platform.services.fov_split import (sheet_dataset_id, sheet_kind,
                                                   write_manual_mapping)

    sheet = str(req.sheet or "")
    if not sheet.strip():
        raise HTTPException(400, "空 CSV")
    try:
        kind = sheet_kind(sheet)
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(400, f"无法解析 CSV：{exc}") from exc
    if kind != "fov_map":
        raise HTTPException(
            400, "这张表不是 FOV 样本映射表（需要 FOV 列与样本身份列）；普通样本表请用「导入 metadata」")
    target = str(req.dataset_id or "").strip() or sheet_dataset_id(sheet)
    if not target:
        raise HTTPException(
            400,
            "导入的是 FOV 样本映射表：请先在样本表中只勾选一个目标数据集再导入，"
            "或在 CSV 中增加 dataset_id 列指明它属于哪个数据集")
    try:
        return write_manual_mapping(target, sheet, register=False)
    except ValueError as exc:
        if getattr(exc, "code", "") == "no_fov_overlap":
            raise HTTPException(400, detail={
                "code": "no_fov_overlap",
                "message": str(exc),
                "uploaded_fovs": list(getattr(exc, "uploaded_fovs", []) or []),
                "data_fovs": list(getattr(exc, "data_fovs", []) or []),
            }) from exc
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/datasets/fov-map/pending")
def pending_fov_map(dataset_id: str = "") -> dict[str, Any]:
    """查看某个数据集待确认注册的 FOV 拆分结果（不写任何文件）。"""
    from cosmx_platform.services.fov_split import pending_split

    target = str(dataset_id or "").strip()
    if not target:
        raise HTTPException(400, "缺少 dataset_id（拆分目标数据集）")
    try:
        return pending_split(target)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


class FovMapRegisterRequest(BaseModel):
    """确认样本注册：把已拆分并待确认的子样本写入样本库。"""

    dataset_id: str = ""


@app.post("/api/v1/datasets/fov-map/register")
def register_fov_map(req: FovMapRegisterRequest) -> dict[str, Any]:
    from cosmx_platform.services.fov_split import commit_pending_split

    target = str(req.dataset_id or "").strip()
    if not target:
        raise HTTPException(400, "缺少 dataset_id（拆分目标数据集）")
    try:
        return commit_pending_split(target)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/datasets/sheet/parse")
async def parse_sheet_upload_api(request: Request, filename: str = "") -> dict[str, Any]:
    """解析浏览器上传的样本表文件（Excel .xlsx / CSV）为 CSV 文本。

    浏览器无法可靠解码 xlsx，这里由后端解析（标准库 zip+XML，不依赖
    openpyxl）并返回 CSV 文本、选中的工作表名、表头行号与列名。前端把
    返回文本放进可编辑文本框，随后再走 FOV 映射预览/普通 metadata 导入。
    """
    from cosmx_platform.services.sheet_parse import parse_sheet_upload

    limit = 20 * 1024 * 1024
    clen = int(request.headers.get("content-length") or 0)
    if clen and clen > limit:
        raise HTTPException(413, "样本表文件超过 20 MB 上限")
    data = await request.body()
    if not data:
        raise HTTPException(400, "上传文件为空")
    if len(data) > limit:
        raise HTTPException(413, "样本表文件超过 20 MB 上限")
    try:
        return parse_sheet_upload(filename, data)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/datasets/register")
def register_samples(payload: dict[str, Any]) -> dict[str, Any]:
    """Register scanned samples and/or sheet metadata into SQLite."""
    from cosmx_platform.services.ingest_catalog import parse_sample_sheet
    repo = get_repo()
    samples = list(payload.get("samples") or [])
    sheet = str(payload.get("sheet", ""))
    sheet_rows: list[dict[str, Any]] = []
    if sheet:
        from cosmx_platform.services.fov_split import (sheet_dataset_id, sheet_kind,
                                                       write_manual_mapping)
        if sheet_kind(sheet) == "fov_map":
            target = str(payload.get("dataset_id") or "").strip() or sheet_dataset_id(sheet)
            if not target:
                raise HTTPException(
                    400,
                    "导入的是 FOV 样本映射表：请先在样本表中只勾选一个目标数据集再导入，"
                    "或在 CSV 中增加 dataset_id 列指明它属于哪个数据集")
            try:
                mapped = write_manual_mapping(target, sheet)
            except ValueError as exc:
                if getattr(exc, "code", "") == "no_fov_overlap":
                    raise HTTPException(400, detail={
                        "code": "no_fov_overlap",
                        "message": str(exc),
                        "uploaded_fovs": list(getattr(exc, "uploaded_fovs", []) or []),
                        "data_fovs": list(getattr(exc, "data_fovs", []) or []),
                    }) from exc
                raise HTTPException(400, str(exc)) from exc
            return {"registered": 0, **mapped}
        try:
            sheet_rows = parse_sample_sheet(sheet)
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc
    merged: dict[str, dict[str, Any]] = {}
    for s in samples + sheet_rows:
        raw_sid = str(s.get("sample_id") or "").strip()
        if not raw_sid:
            continue
        try:
            sid = safe_path_component(raw_sid, "样本 ID")
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc
        merged.setdefault(sid, {}).update({k: v for k, v in s.items() if k != "sample_id"})
    from cosmx_platform.services import ingest_catalog as _ing
    skipped_protein: list[str] = []
    existing = {str(r.get("sample_id") or ""): r for r in repo.all_samples()}
    auto_split = bool(payload.get("auto_split"))
    auto_targets: list[str] = []
    for sid, data in merged.items():
        d = Path(str(data.get("data_root") or "")) / sid
        info: dict[str, Any] = {}
        # 目录找不到时再按数据根试一次：CSV 样本表只给 sample_id，没有 data_root，
        # 少了这一步「导入样本表」就永远拿不到 panel/物种/组织的自动识别结果。
        if not d.is_dir():
            alt = Path(data_root_str(get_settings())) / sid
            d = alt if alt.is_dir() else d
        if d.is_dir():
            try:
                info = _ing.describe_folder(d, str(d.parent))
            except Exception:      # noqa: BLE001 - 描述失败就按普通样本登记
                info = {}
            if str(info.get("kind") or "") == "protein":
                skipped_protein.append(sid)
                continue
            data.setdefault("data_root", str(d.parent))
            # A sample-sheet row carries metadata only; the file-presence flags
            # come from the folder itself. Without this every sheet-imported
            # sample looked like "missing exprMat/metadata/fov_positions" and
            # could never be submitted.
            for k in ("has_expr", "has_metadata", "has_positions"):
                if not data.get(k) and info.get(k) is not None:
                    data[k] = int(info.get(k) or 0)
        # 用户显式填过的字段一律保留；只在空着时才用扫描结果补上，
        # 否则「编辑样本里改成 6K」会被下一次重新登记悄悄改回自动推断值。
        for k in ("panel", "organism", "tissue", "kind", "n_analytes"):
            if not data.get(k) and info.get(k) not in (None, "", 0):
                data[k] = info[k]
        # 重新扫描时同理：上一次是人工填的（source=manual），而这次只是扫描结果，
        # 不能把人工判断盖掉——扫描只负责补空字段。
        old = existing.get(sid) or {}
        if str(data.get("source") or "scan") != "manual" \
                and str(old.get("source") or "") == "manual":
            for k in ("panel", "organism", "tissue"):
                if old.get(k):
                    data[k] = old[k]
            # 记录本身仍是「人工确认过」的：否则下一次扫描又会被当成可覆盖
            data["source"] = "manual"
        repo.upsert_sample({"sample_id": sid, **data})
        _nfov = int((info or {}).get("n_fov_samples") or data.get("n_fov_samples") or 0)
        if auto_split and _nfov > 1:
            auto_targets.append(sid)
    split_results: list[dict[str, Any]] = []
    if auto_split:
        from cosmx_platform.services.fov_split import split_dataset
        for sid in auto_targets:
            try:
                split_results.append(split_dataset(sid, repo=repo))
            except ValueError as exc:
                split_results.append({"parent": sid, "error": str(exc)[:300]})
    out = {"registered": len(merged) - len(skipped_protein),
           "sample_ids": sorted(set(merged) - set(skipped_protein))}
    if split_results:
        out["split"] = split_results
    if skipped_protein:
        out["skipped_protein"] = skipped_protein
        out["hint"] = ("这些目录是蛋白导出，未登记为 RNA 样本；"
                       "请到「空间蛋白」页分析。")
    return out


@app.post("/api/v1/runs/{run_id}/stop")
def stop_run(run_id: str) -> dict[str, Any]:
    """Request cancellation of a queued, running or reporting run.

    The UI turns the Delete button into Stop while a run is active.  The API
    marks the revision STOPPED immediately (so the list updates at once) and
    signals the worker process/thread; a late stage update cannot overwrite
    STOPPED (see ``SqliteRepo.update_status``).
    """
    repo = get_repo()
    rec = repo.get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    if rec.status not in ("QUEUED", "RUNNING", "REPORTING", "WAITING_APPROVAL"):
        raise HTTPException(409, f"任务当前状态为 {rec.status}，无需停止")
    from cosmx_platform.services import cancel
    key = f"{run_id}:{rec.revision}"
    cancel.request(key)
    repo.update_status(run_id, rec.revision, "STOPPED", "stopping",
                       message="用户请求停止任务")
    if rec.status in ("QUEUED", "WAITING_APPROVAL"):
        cancel.clear(key)
    return {"run_id": run_id, "revision": rec.revision, "status": "STOPPED"}


class QueueMoveRequest(BaseModel):
    """调整排队任务顺序：与相邻的一项交换（up=提前，down=延后）。"""

    direction: str = "up"


@app.post("/api/v1/runs/{run_id}/queue/move")
def move_queued_run(run_id: str, req: QueueMoveRequest) -> dict[str, Any]:
    """调整排队中任务的出队顺序（只影响尚未开始的排队任务）。"""
    repo = get_repo()
    rec = repo.get_run(run_id)
    if rec is None:
        raise HTTPException(404, "run not found")
    if rec.status != "QUEUED":
        raise HTTPException(409, f"任务状态为 {rec.status}，只有排队中的任务可以调整顺序")
    direction = (req.direction or "").strip().lower()
    if direction not in ("up", "down"):
        raise HTTPException(400, "direction 只能是 up 或 down")
    out = repo.move_queued(run_id, direction)
    if out.get("moved") is False and out.get("reason") == "not_queued":
        raise HTTPException(409, "任务已不在排队队列中")
    return out


@app.delete("/api/v1/runs/{run_id}")
def delete_run(run_id: str) -> dict[str, Any]:
    """Delete task records only; remote analysis data is never touched.

    排队中的任务尚未开跑，允许直接移除（worker 领取前会在库里再次确认
    QUEUED 状态，见 ``claim_queued``）；正在运行/报告/等待确认的任务必须
    先停止，不能把仍在执行的记录删掉。
    """
    repo = get_repo()
    with repo._connect() as c:
        rows = c.execute(
            "SELECT revision, status FROM runs WHERE run_id=?", (run_id,)
        ).fetchall()
    active = [r for r in rows
              if r["status"] in ("RUNNING", "REPORTING", "WAITING_APPROVAL")]
    if active:
        st = active[-1]["status"]
        raise HTTPException(409, f"任务正在运行（{st}），请先停止再删除")
    if any(r["status"] == "QUEUED" for r in rows):
        # 从队列移除时顺带把可能残留的 cancel 标记清掉（正常没有）
        for r in rows:
            if r["status"] == "QUEUED":
                from cosmx_platform.services import cancel
                cancel.clear(f"{run_id}:{r['revision']}")
    with repo._connect() as c:
        for t in ("runs", "events", "artifacts", "checkpoints", "run_datasets", "dialogs"):
            c.execute(f"DELETE FROM {t} WHERE run_id=?", (run_id,))
    return {"deleted": run_id, "note": "records only; server data preserved"}


# 清除：把任务目录里的分析产物整批删掉。和「删除任务」是两件事——
# 那个只删记录（磁盘文件留着，占地方也删不掉），这个只删文件（记录留着，
# 便于对照参数重跑）。体积可能到几十 GB，所以先给预览、再要求回填 run_id，
# 默认走平台回收站（runs/.trash/），确认无误后可以再选「彻底删除」。
_PURGE_KEEP = ("config_r", )  # 配置快照是参数出处，很小，默认留着


def _scan_run_files(base: Path, keep: set[str] | None = None
                    ) -> tuple[list[Path], dict[str, dict[str, Any]]]:
    """列出 run 目录下的文件，并按顶层子目录汇总体积。

    ``keep`` 里的根目录文件（配置快照）不算进「将被清除」的账：弹窗上的体积
    要和真正会消失的东西对得上，否则用户会觉得平台算错了。
    """
    keep = keep or set()
    files: list[Path] = []
    groups: dict[str, dict[str, Any]] = {}
    if not base.exists():
        return files, groups
    for p in base.rglob("*"):
        if not p.is_file():
            continue
        if p.parent == base and p.name in keep:
            continue
        files.append(p)
        rel = p.relative_to(base).as_posix()
        top = rel.split("/")[0] if "/" in rel else "(root)"
        g = groups.setdefault(top, {"name": top, "n_files": 0, "bytes": 0})
        g["n_files"] += 1
        g["bytes"] += p.stat().st_size
    return files, groups


@app.get("/api/v1/runs/{run_id}/purge-preview")
def purge_preview(run_id: str) -> dict[str, Any]:
    """清除前的账目：要删哪些目录、多少文件、多大、留什么。"""
    base = run_dir(run_id, get_settings()).resolve()
    keep = {p.name for p in base.iterdir() if p.is_file() and p.name.startswith(_PURGE_KEEP)} \
        if base.exists() else set()
    files, groups = _scan_run_files(base, keep)
    rec = get_repo().get_run(run_id)
    total = sum(g["bytes"] for g in groups.values())
    kept = sorted(keep)
    return {
        "run_id": run_id,
        "exists": base.exists(),
        "path": str(base),
        "n_files": len(files),
        "bytes": total,
        "groups": sorted(groups.values(), key=lambda g: -g["bytes"]),
        "n_module_jobs": len(get_repo().module_jobs(run_id=run_id, limit=500)),
        "status": rec.status if rec else "",
        "can_purge": bool(base.exists()) and (rec is None or rec.status not in
                                              ("RUNNING", "QUEUED", "REPORTING")),
        "keep": kept,
        "trash_dir": str((get_settings().home / "runs" / ".trash").resolve()),
    }


@app.post("/api/v1/runs/{run_id}/purge")
def purge_run(run_id: str, payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """删除任务目录下的分析产物（记录保留）。

    body: ``{"confirm": "<run_id>", "hard": false, "keep_config": true}``

    * ``hard=false``（默认）把整个目录内容搬进 ``runs/.trash/<run_id>__<时间>``，
      同盘 rename，瞬间完成且可恢复；
    * ``hard=true`` 逐个 unlink 再自底向上删空目录（中文路径下 send2trash 会
      返回 8.3 短路径的假报错，直接删更可控）。
    """
    body = payload or {}
    if str(body.get("confirm") or "") != run_id:
        raise HTTPException(400, "confirm 必须回填 run_id")
    rec = get_repo().get_run(run_id)
    if rec is not None and rec.status in ("RUNNING", "QUEUED", "REPORTING"):
        raise HTTPException(409, f"任务正在运行（{rec.status}），先停止再清除")
    base = run_dir(run_id, get_settings()).resolve()
    if not base.exists():
        raise HTTPException(404, "run 目录不存在")
    hard = bool(body.get("hard"))
    keep_config = bool(body.get("keep_config", True))
    keep = {p.name for p in base.iterdir() if p.is_file() and p.name.startswith(_PURGE_KEEP)} \
        if keep_config else set()

    removed = {"n_files": 0, "bytes": 0}
    trash: str | None = None
    if hard:
        for p in sorted(base.rglob("*"), key=lambda q: -len(q.parts)):
            try:
                if p.is_file():
                    if p.parent == base and p.name in keep:
                        continue
                    removed["bytes"] += p.stat().st_size
                    p.unlink()
                    removed["n_files"] += 1
                elif p.is_dir() and not any(p.iterdir()):
                    p.rmdir()
            except OSError:
                continue  # 被占用的文件跳过，不让整批回滚
    else:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%d-%H%M%S")
        dest = (get_settings().home / "runs" / ".trash" / f"{run_id}__{stamp}")
        dest.mkdir(parents=True, exist_ok=True)
        for entry in list(base.iterdir()):
            if entry.is_file() and entry.name in keep:
                continue
            target = dest / entry.name
            if target.exists():
                shutil.rmtree(target, ignore_errors=True) if target.is_dir() else target.unlink()
            shutil.move(str(entry), str(target))
            if target.is_dir():
                for p in target.rglob("*"):
                    if p.is_file():
                        removed["n_files"] += 1
                        removed["bytes"] += p.stat().st_size
            else:
                removed["n_files"] += 1
                removed["bytes"] += target.stat().st_size
        trash = str(dest)

    # 文件没了，指向它们的记录也得清掉；任务本身与事件日志保留（重跑时还要看参数）
    with get_repo()._connect() as c:
        c.execute("DELETE FROM module_jobs WHERE run_id=?", (run_id,))
        c.execute("DELETE FROM artifacts WHERE run_id=?", (run_id,))
    return {"run_id": run_id, "hard": hard, "trash": trash,
            "n_files": removed["n_files"], "bytes": removed["bytes"],
            "kept": sorted(keep), "note": "任务记录保留，可对照参数重跑"}


@app.post("/api/v1/datasets/{dataset_id}/split")
def split_dataset_endpoint(dataset_id: str) -> dict[str, Any]:
    """按 FOVindexing.csv 把一个含多份样本的目录拆成多个独立样本。"""
    from cosmx_platform.services.fov_split import split_dataset
    try:
        return split_dataset(dataset_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/datasets/{dataset_id}/split-preview")
def split_preview_endpoint(dataset_id: str) -> dict[str, Any]:
    from cosmx_platform.services.fov_split import split_preview
    try:
        return split_preview(dataset_id)
    except ValueError as exc:
        raise HTTPException(404 if "不存在" in str(exc) else 400, str(exc)) from exc


@app.get("/api/v1/datasets/{dataset_id}/delete-preview")
def preview_delete_dataset(dataset_id: str) -> dict[str, Any]:
    """删除前的实情：目录在不在、多大、被哪些任务用过、文件能不能一起删。

    样本目录可能是别人共享数据盘上的一级目录，也可能就是平台自己解压出来的。
    这两种情况的「删除」后果差很远，所以先把账摊开，让用户看清楚再决定。
    """
    from cosmx_platform.services.catalog import dataset_detail
    d = dataset_detail(dataset_id)
    if not d:
        raise HTTPException(404, "样本不存在或已删除")
    repo = get_repo()
    runs = repo.sample_run_ids(dataset_id)
    from cosmx_platform.services.fov_split import _children_by_parent
    kids = _children_by_parent(repo.all_samples()).get(dataset_id, [])
    # 体积按真实字节数算：detail 里的 size_mb 是留两位小数的展示值，
    # 拿它反推会让小样本算成 0 字节。扫描来的样本常有一层子目录
    # （xxx/SampleName/...），只看顶层会数出「0 个文件」。
    folder = Path(d.get("path") or "")
    files = [f for f in folder.rglob("*") if f.is_file()] if folder.is_dir() else []
    top = sorted(p.name for p in folder.iterdir()) if folder.is_dir() else []
    return {
        "sample_id": dataset_id,
        "path": d.get("path", ""),
        "on_disk": bool(d.get("on_disk")),
        "n_files": len(files),
        "bytes": sum(f.stat().st_size for f in files),
        "files": top[:10],
        "runs": runs,
        "n_runs": len(runs),
        "split_children": kids,
        "purge_files": _purge_target(dataset_id) is not None,
    }


_SAMPLE_TRASH = ".trash_samples"


def _purge_target(sample_id: str) -> Path | None:
    """样本目录可删时返回路径，否则 None。

    只认平台自己管得着的那种：``<数据根>/<sample_id>`` 的直接子目录。
    共享盘上随手扫进来的路径（或是指向别处的符号链接）一律不碰——那里面
    可能是用户唯一的原始数据，删了没法从任务记录里恢复。
    """
    s = get_settings()
    root = Path(data_root_str(s)).resolve()
    target = (root / sample_id).resolve()
    if target.parent != root or not target.is_dir():
        return None
    return target


def _drop_sample_dir(sample_id: str, hard: bool) -> dict[str, Any]:
    """移走（或彻底删掉）样本目录。默认进 ``<数据根>/.trash_samples``。"""
    target = _purge_target(sample_id)
    if target is None:
        raise HTTPException(400, "该样本目录不在平台数据根下，只能注销记录，不能删文件")
    root = target.parent
    files = [p for p in target.rglob("*") if p.is_file()]
    n_files, n_bytes = len(files), sum(p.stat().st_size for p in files)
    if hard:
        shutil.rmtree(target, ignore_errors=True)
        return {"purged": True, "hard": True, "n_files": n_files, "bytes": n_bytes}
    trash = root / _SAMPLE_TRASH
    trash.mkdir(parents=True, exist_ok=True)
    dest = trash / f"{sample_id}__{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')}"
    try:
        shutil.move(str(target), str(dest))
    except OSError as exc:  # noqa: BLE001 - 跨盘移动、占用等
        raise HTTPException(500, f"移动目录失败：{str(exc)[:200]}") from exc
    return {"purged": True, "hard": False, "trash": str(dest),
            "n_files": n_files, "bytes": n_bytes}


@app.delete("/api/v1/datasets/{dataset_id}")
def delete_dataset(dataset_id: str, purge_files: bool = False,
                   hard: bool = False, confirm: str = "") -> dict[str, Any]:
    """注销一个样本。

    默认只删注册表记录，磁盘上的数据一动不动（扫描来的原始数据可能不在
    平台管辖范围内）。``purge_files=true`` 才会连目录一起处理，且必须回填
    ``confirm=<sample_id>``；默认搬进 ``.trash_samples/``，``hard=true`` 才真删。
    """
    repo = get_repo()
    existed = dataset_id in {r["sample_id"] for r in repo.all_samples()}
    if not existed:
        raise HTTPException(404, "样本不存在或已删除")
    if purge_files and confirm != dataset_id:
        raise HTTPException(400, f"删除文件需要确认：confirm={dataset_id}")
    result: dict[str, Any] = {"deleted": dataset_id, "purged": False}
    from cosmx_platform.services.fov_split import _children_by_parent
    kids = _children_by_parent(repo.all_samples()).get(dataset_id, [])
    if purge_files:
        result.update(_drop_sample_dir(dataset_id, hard))
        for kid in kids:
            try:
                _drop_sample_dir(kid, hard)
            except HTTPException:
                pass
    repo.delete_sample(dataset_id)
    if kids:
        repo.delete_samples(kids)
        result["deleted_children"] = kids
    result["note"] = "仅注销记录，磁盘文件保留" if not purge_files else "记录与目录均已处理"
    return result


@app.post("/api/v1/datasets/delete")
def delete_datasets(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """批量注销。``confirm`` 必须等于待删 id 排序后逗号拼接的结果。

    单个 DELETE 不强制 confirm（页面上那一行点删除，本身已经是一次明确指向），
    批量必须强制：列表勾错一格，多删的就是别人的原始数据。
    """
    body = payload or {}
    ids = [str(x).strip() for x in (body.get("sample_ids") or []) if str(x).strip()]
    if not ids:
        raise HTTPException(400, "至少给一个样本 ID")
    expect = ",".join(sorted(ids))
    if str(body.get("confirm") or "") != expect:
        raise HTTPException(400, "需要确认：confirm 必须与所选样本 ID 完全一致")
    repo = get_repo()
    from cosmx_platform.services.fov_split import _children_by_parent
    all_rows = repo.all_samples()
    kids_map = _children_by_parent(all_rows)
    extra: list[str] = []
    for sid in ids:
        for kid in kids_map.get(sid, []):
            if kid not in ids and kid not in extra:
                extra.append(kid)
    all_ids = ids + extra
    runs = {sid: repo.sample_run_ids(sid) for sid in all_ids}
    n = repo.delete_samples(all_ids)
    return {"deleted": sorted(all_ids), "n": n,
            "deleted_children": sorted(extra),
            "referenced_by": {k: v for k, v in runs.items() if v},
            "note": "仅注销记录，磁盘文件保留"}


@app.get("/api/v1/samples/defaults")
def sample_defaults(dataset_ids: str = "") -> dict[str, Any]:
    """按所选样本给出默认参考：panel/物种/组织、QC 参考带与建议阈值、marker 表与参考图谱。

    表单只显示全局默认，新手看不出 1K 与 6K/WTx 的阈值差别、也看不到样本会匹配哪套
    marker 与参考图谱；该接口只读样本登记信息与已知参考带，不改任何已有任务。
    """
    from cosmx_platform.services.sample_defaults import suggest_defaults
    ids = [x.strip() for x in dataset_ids.split(",") if x.strip()]
    if not ids:
        raise HTTPException(400, "dataset_ids must not be empty")
    try:
        return suggest_defaults(ids, get_repo())
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/datasets/{dataset_id}")
def dataset_detail(dataset_id: str) -> dict[str, Any]:
    from cosmx_platform.services.catalog import dataset_detail as _detail
    d = _detail(dataset_id)
    if not d:
        raise HTTPException(404, "dataset not found")
    return d


@app.get("/api/v1/runs")
def list_runs(all_revisions: bool = False) -> list[dict[str, Any]]:
    """任务列表。``all_revisions=1`` 连历史版本一起给（列表里的「显示历史版本」）。"""
    return get_repo().all_runs(include_history=all_revisions)


@app.get("/api/v1/runs/{run_id}/chart/{name}")
def chart_data(run_id: str, name: str) -> dict[str, Any]:
    """Plotly-ready JSON for composition/stability/qc/markers/overview."""
    from cosmx_platform.services import chartdata
    fn = getattr(chartdata, name, None)
    if fn is None or name.startswith("_"):
        raise HTTPException(404, "unknown chart")
    return fn(run_id)


@app.get("/api/v1/runs/{run_id}/annotations/override")
def get_annotation_override(run_id: str) -> dict[str, Any]:
    """人工复核面板的数据：逐簇当前标签 + 已生效的覆盖 + 可选标签。"""
    from cosmx_platform.services import chartdata
    d = run_dir(run_id, get_settings()) / "annot"
    summary = chartdata._read_json(d / "annotation_summary.json")
    ov = chartdata._read_json(d / "annotations_override.json")
    labels = chartdata._candidate_labels(summary)
    return {
        "run_id": run_id,
        "clusters": chartdata.cluster_labels(d),
        "override": ov or {"labels": {}, "locked": []},
        "candidates": labels,
        "applied": summary.get("manual_override") or {},
        "file": str(d / "annotations_override.json"),
    }


@app.post("/api/v1/runs/{run_id}/annotations/override")
def save_annotation_override(run_id: str, payload: dict[str, Any] | None = None
                             ) -> dict[str, Any]:
    """保存人工复核结果到 ``annot/annotations_override.json``。

    只写文件，不自动重跑：注释阶段重跑时会自动带上它（见 stages 的 annotate 段）。
    这样「改标签」与「重算」是两个可审计的动作，不会一保存就把结论悄悄换掉。
    """
    body = payload or {}
    labels = {str(k): str(v) for k, v in (body.get("labels") or {}).items() if str(v).strip()}
    locked = [str(x) for x in (body.get("locked") or [])]
    d = run_dir(run_id, get_settings()) / "annot"
    if not d.is_dir():
        raise HTTPException(404, "这个任务还没有注释产物")
    target = d / "annotations_override.json"
    if not labels and not locked:
        target.unlink(missing_ok=True)
        return {"run_id": run_id, "saved": 0, "cleared": True,
                "note": "空复核已删除覆盖文件"}
    payload_out = {"version": 1, "labels": labels, "locked": locked,
                   "updated_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    target.write_text(json.dumps(payload_out, ensure_ascii=False, indent=2), encoding="utf-8")
    return {"run_id": run_id, "saved": len(labels), "locked": len(locked),
            "file": str(target), "note": "重跑注释阶段后生效"}


class RerunRequest(BaseModel):
    from_stage: str = "annotate"
    note: str = ""


class WorkspaceQuery(BaseModel):
    """对话工作区的一次表格查询。

    只允许命名算子（见 ``services/workspace.OPS``），不收任意代码：
    这个服务跑在用户本机，执行模型生成的 pandas 等于交出本地权限。
    """

    op: str
    table: str = ""
    column: str = ""
    cmp: str = "=="
    value: Any = None
    by: Any = None
    columns: list[str] | None = None
    aggs: dict[str, str] | None = None
    ascending: bool = False
    n: int = 10
    right: str = ""
    on: Any = None
    how: str = "inner"
    limit: int = 200
    save_as: str = ""


# 这几种状态说明 worker 正拿着这个 revision，改队列等于两边抢同一份产物
_RERUN_BUSY = ("QUEUED", "RUNNING", "REPORTING")


@app.post("/api/v1/runs/{run_id}/rerun")
def rerun_from_stage(run_id: str, req: RerunRequest) -> dict[str, Any]:
    """从指定阶段重跑同一 revision 的下游，用于「上游产物被人工改过」。

    当前唯一调用方是人工复核：改完簇标签后必须重跑 annotate → transfer →
    adjudicate → report，新标签才会进结论。这里不做任何标签相关的判断，
    只负责「从哪一步开始、会跑哪几步」——同一套接口也能用于换了 marker 面板
    或修了上游脚本后再算一遍。

    起点写在 ``current_stage`` 的 ``<stage>:rerun`` 后缀里（worker 解析），
    这样不需要新增列，也能在事件表里留下可审计的一行。
    """
    from cosmx_platform.services.stages import STAGE_LABELS, STAGE_ORDER

    repo = get_repo()
    rec = repo.get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    stage = (req.from_stage or "").strip()
    if stage not in STAGE_ORDER:
        raise HTTPException(
            422, f"未知阶段「{stage}」；可选：{', '.join(STAGE_ORDER)}")
    if stage == "report":
        # 报告是本机 Jinja 渲染，不需要重算任何上游；单独一条更便宜的路。
        raise HTTPException(422, "只重出报告请用 POST /runs/<id>/report")
    if rec.status == "WAITING_APPROVAL":
        # 停在确认点上也允许重跑：否则用户得先点「继续」把带旧标签的裁决算完，
        # 才能回头改——白白多跑一遍，还会留下一份自相矛盾的中间结论。
        # worker 此时并没有占着任务（它已经 return 了），作废这个确认点即可。
        repo.resolve_checkpoint(run_id, rec.revision, rec.current_stage)
    elif rec.status in _RERUN_BUSY:
        raise HTTPException(
            409, f"任务当前是 {rec.status}，worker 正在用它。等这一步跑完再重跑。")
    idx = STAGE_ORDER.index(stage)
    # 按该任务的配置过滤：整合模式没有 cluster，没开整合也没有 integration；
    # 列出来会让用户以为这些阶段会被重算。
    from cosmx_platform.services.stages import STAGES
    will_run = [n for n in STAGE_ORDER[idx:]
                if n != "report" and STAGES.get(n) and STAGES[n].enabled(rec.config)]
    note = (req.note or "").strip() or (
        f"从「{STAGE_LABELS[stage]}」阶段重跑：" +
        " → ".join(STAGE_LABELS[n] for n in will_run))
    repo.update_status(run_id, rec.revision, "QUEUED", stage + ":rerun", message=note[:500])
    return {"run_id": run_id, "revision": rec.revision, "status": "QUEUED",
            "from_stage": stage, "from_stage_label": STAGE_LABELS[stage],
            "stages": [{"name": n, "label": STAGE_LABELS[n]} for n in will_run],
            # 报告不在循环里跑，但一定会重出；明写出来免得用户以为报告没更新
            "note": "worker 会从该阶段开始重算，结束后自动重出报告"}


@app.get("/api/v1/runs/{run_id}/workspace/tables")
def workspace_tables(run_id: str) -> dict[str, Any]:
    """列出该任务下所有可分析的表格（含行数与列名）。

    对话里问「哪张表有我要的那列」时，只给文件名和大小是答不出来的。
    """
    from cosmx_platform.services import workspace

    _require_run_dir(run_id)
    return workspace.list_tables(run_id)


@app.get("/api/v1/runs/{run_id}/workspace/files")
def workspace_files(run_id: str) -> dict[str, Any]:
    """工作台文件预览：列出任务全部文件（含上级目录）。"""
    from cosmx_platform.services import workspace

    _require_run_dir(run_id)
    return workspace.list_files(run_id)


@app.get("/api/v1/runs/{run_id}/workspace/outputs")
def workspace_outputs(run_id: str) -> dict[str, Any]:
    """工作区里已有的产出（对话画的图、另存的表），界面用来做图墙。"""
    from cosmx_platform.services import workspace

    _require_run_dir(run_id)
    return workspace.list_outputs(run_id)


@app.post("/api/v1/runs/{run_id}/workspace/query")
def workspace_query(run_id: str, req: WorkspaceQuery) -> dict[str, Any]:
    """在工作区里对已有表格跑一个命名算子（filter/sort/top/groupby/…）。

    刻意不提供「执行任意代码」的口子：服务跑在用户本机，执行模型生成的
    pandas 等于把本地权限交出去。算子白名单覆盖了绝大多数真实提问。
    """
    from cosmx_platform.services import workspace

    _require_run_dir(run_id)
    body = req.model_dump()
    try:
        res = workspace.query(run_id, body)
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    if req.save_as:
        try:
            res["saved"] = workspace.save_csv(run_id, res.get("rows") or [], req.save_as)
        except (ValueError, OSError) as exc:
            res["save_error"] = str(exc)
    return res


class WorkspacePlot(BaseModel):
    """工作区出图参数：只换画法，不重算分析。"""

    table: str
    kind: str = "bar"
    x: str = ""
    y: str = ""
    value: str = ""
    color_by: str = ""
    color: str = ""
    top: int = 0
    sort: str = ""
    ascending: bool = False
    width: float = 0
    height: float = 0
    font_scale: float = 1.0
    title: str = ""
    xlabel: str = ""
    ylabel: str = ""
    stem: str = ""


@app.post("/api/v1/runs/{run_id}/workspace/plot")
def workspace_plot(run_id: str, req: WorkspacePlot) -> dict[str, Any]:
    """用同一份表格数据重画一张图（换排序/配色/字号/尺寸）。

    对现成图不满意时走这条路，而不是让生成模型去改像素：图上的每个数字
    都必须能从表里复算出来，否则就不是分析结论了。
    """
    from cosmx_platform.services import workspace_plots

    _require_run_dir(run_id)
    try:
        return workspace_plots.plot(run_id, req.model_dump())
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@app.get("/api/v1/runs/{run_id}/workspace/ops")
def workspace_ops() -> dict[str, str]:
    """算子清单与参数说明，给前端提示与模型选算子用。"""
    from cosmx_platform.services.workspace import OPS

    return OPS


@app.get("/api/v1/runs/{run_id}/files")
def list_run_files(run_id: str, detail: bool = False) -> list:
    """List synced artifact paths relative to the run directory.

    Args:
        run_id: Run identifier.
        detail: Return ``{name, size, kind}`` objects instead of plain paths,
            so the file panel can show sizes and group by stage.

    Returns:
        Sorted relative paths, or objects when ``detail`` is set.
    """
    # 必须走 run_dir()：输出根可以被用户改到别的盘（界面「输出目录」），
    # 写死 home/runs 会让「改了输出目录后所有任务的产物预览都是空」。
    base = run_dir(run_id, get_settings()).resolve()
    if not base.exists():
        return []
    # 扩展分析现在按 job 分目录（modules/<id>/<job_id>/）。历史 job 的图不该
    # 混进「结果文件」面板——同一模块跑三次会出现三份同名图，读的人分不清
    # 哪份是当前结论。只保留每个模块最新那次，其余到「执行记录」里看。
    # 迁移到分目录之前留下的平铺产物（modules/<id>/xxx.png）同理：它们已经被
    # 最新 job 目录里的同名文件取代，留着只会让人以为是两份不同的结果。
    latest: dict[str, str] = {}
    known: set[str] = set()
    try:
        from cosmx_platform.services.modules import latest_job_ids, list_jobs
        latest = latest_job_ids(run_id)
        known = {str(j["job_id"]) for j in list_jobs(run_id=run_id, limit=500).get("jobs", [])}
    except Exception:  # noqa: BLE001 - 查不到就不做过滤
        latest, known = {}, set()
    files = [p for p in sorted(base.rglob("*")) if p.is_file()]
    rels = [str(p.relative_to(base)).replace("\\", "/") for p in files]
    migrated = {r.split("/")[1] for r in rels
                if r.startswith("modules/") and r.count("/") > 2
                and r.split("/")[2] in known}
    rows = []
    for p, rel in zip(files, rels):
        parts = rel.split("/")
        # JSON 是平台内部交换格式（汇总/清单/参数快照）：不在网页结果文件里展示或下载
        if p.suffix.lower() == ".json":
            continue
        if parts[0] == "modules" and len(parts) == 3 and parts[1] in migrated:
            continue
        if (len(parts) > 3 and parts[2] in known
                and latest.get(parts[1]) and parts[2] != latest[parts[1]]):
            continue
        rows.append({"name": rel, "size": p.stat().st_size,
                     "kind": p.suffix.lstrip(".").lower()} if detail else rel)
    return rows


@app.get("/api/v1/artifact/{run_id}/{relpath:path}")
def artifact(run_id: str, relpath: str, download: bool = False):
    """Serve a synced run artifact (image/csv) for inline display.

    ``download=1`` 强制作为附件下载：中文文件名与 CSV 用这个，否则浏览器
    会把 CSV 当文本内联打开、把图片当页面显示。JSON 属内部文件，一律不提供。
    """
    base = run_dir(run_id, get_settings()).resolve()
    target = (base / relpath).resolve()
    if not str(target).startswith(str(base)) or not target.is_file():
        raise HTTPException(404, "artifact not found")
    if target.suffix.lower() == ".json":
        raise HTTPException(404, "artifact not found")
    if download:
        return FileResponse(target, filename=target.name)
    return FileResponse(target)


@app.get("/api/v1/internal/json/{run_id}/{relpath:path}")
def internal_run_json(run_id: str, relpath: str):
    """平台内部脚本（回归/自检）读取结构化产物；不对网页暴露。

    网页不再提供 JSON 的展示/下载（文件列表、artifact、各 ZIP 包均已过滤），
    只有需要读 manifest / summary / evaluation 的内部自动化走这个入口。
    """
    base = run_dir(run_id, get_settings()).resolve()
    target = (base / relpath).resolve()
    if (not str(target).startswith(str(base)) or not target.is_file()
            or target.suffix.lower() != ".json"):
        raise HTTPException(404, "artifact not found")
    return FileResponse(target, media_type="application/json")


@app.post("/api/v1/dialog/parse")
def parse_dialog(payload: dict[str, Any]) -> dict[str, Any]:
    from cosmx_platform.services.dialog import parse_prompt
    return parse_prompt(str(payload.get("text", "")),
                        list(payload.get("datasets") or []))


# ---- 独立分析模块（FOV / 基因 / 分割 / 注释代理）----

@app.get("/api/v1/modules")
def list_modules(run_id: str = "") -> list[dict[str, Any]]:
    """模块目录：声明 + 每个模块最近一次执行的概要。带 run_id 时附带「本任务有无原图」。"""
    from cosmx_platform.services import modules
    return modules.catalog(run_id)


@app.get("/api/v1/modules/fovs")
def list_fovs(run_id: str = "") -> dict[str, Any]:
    """某个任务可选的视野清单（「单视野细查」的候选项）。"""
    from cosmx_platform.services import modules
    return modules.list_fovs(run_id)


@app.post("/api/v1/modules/{module_id}/run")
def run_module(module_id: str, payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """触发一个模块；立即返回 job，前端轮询进度。"""
    _require_entitlement()
    from cosmx_platform.services import modules
    body = payload or {}
    run_id = str(body.get("run_id") or "")
    if not run_id:
        raise HTTPException(400, "run_id required")
    try:
        return modules.start(module_id, run_id, dict(body.get("params") or {}))
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/modules/jobs")
def list_module_jobs(run_id: str = "", module_id: str = "",
                     limit: int = 50) -> dict[str, Any]:
    """扩展分析执行历史。

    模块任务不进 ``runs`` 表（不产生 revision），原先只有「最近一次」能看见，
    刷新页面或切任务后历史就找不回来。这里直接查 ``module_jobs``，
    任务历史由此可追。
    """
    from cosmx_platform.services import modules
    return modules.list_jobs(run_id=run_id, module_id=module_id, limit=limit)


@app.get("/api/v1/modules/hidden-jobs")
def list_hidden_module_jobs() -> dict[str, Any]:
    """被「隐藏已结束」藏起来的执行记录。"""
    from cosmx_platform.services import modules

    ids = sorted(modules.hidden_job_ids())
    return {"n": len(ids), "ids": ids}


@app.post("/api/v1/modules/hidden-jobs/restore")
def restore_hidden_module_jobs() -> dict[str, Any]:
    """把隐藏的执行记录放回列表（产物一直在磁盘上）。"""
    from cosmx_platform.services import modules

    return modules.restore_hidden_jobs()


@app.get("/api/v1/modules/jobs/{job_id}")
def get_module_job(job_id: str) -> dict[str, Any]:
    from cosmx_platform.services import modules
    try:
        return modules.job_detail(job_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc


@app.post("/api/v1/modules/jobs/{job_id}/stop")
def stop_module_job(job_id: str) -> dict[str, Any]:
    """停止一个正在运行的扩展分析模块任务。"""
    from cosmx_platform.services import modules
    try:
        return modules.stop_job(job_id)
    except ValueError as exc:
        msg = str(exc)
        raise HTTPException(404 if "not found" in msg else 409, msg) from exc


@app.delete("/api/v1/modules/jobs/{job_id}")
def delete_module_job(job_id: str) -> dict[str, Any]:
    """删掉一条执行记录，连同它自己的产物目录。

    旧任务的产物平铺在模块目录里、与其它执行共用，那种情况只删记录（返回
    ``kept_files=true``），不会顺手毁掉当前模块的结果。
    """
    from cosmx_platform.services import modules
    try:
        return modules.delete_job(job_id)
    except ValueError as exc:
        msg = str(exc)
        raise HTTPException(404 if "not found" in msg else 409, msg) from exc


@app.post("/api/v1/modules/jobs/clear")
def clear_module_jobs(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """清空执行记录（按任务 / 模块筛选，至少给一个，避免误清全库）。"""
    from cosmx_platform.services import modules
    body = payload or {}
    run_id = str(body.get("run_id") or "")
    module_id = str(body.get("module_id") or "")
    if not body.get("confirm"):
        raise HTTPException(400, "需要确认（confirm）")
    try:
        return modules.clear_jobs(run_id=run_id, module_id=module_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/modules/jobs/{job_id}/file")
def module_file(job_id: str, name: str, download: bool = False):
    """模块产物（图/CSV）。只允许读取该 job 自己目录下的文件。

    JSON 属内部文件，一律不通过本接口提供（交互图用的表达矩阵走专用数据接口）。
    ``download=1`` 时带上 attachment 头：否则 CSV 会被浏览器当文本渲染，
    用户拿到的是「打开」而不是「保存」，批量取产物时很碍事。
    """
    from cosmx_platform.services import modules
    if name.lower().endswith(".json"):
        raise HTTPException(404, "file not found")
    job = modules.job_detail(job_id)  # 复用 404 逻辑
    # 用 job 自己的目录：历史任务的产物和最新一次不在同一个文件夹里
    base = modules.artifact_dir(job).resolve()
    target = (base / name).resolve()
    if not str(target).startswith(str(base)) or not target.is_file():
        raise HTTPException(404, "file not found")
    if download:
        return FileResponse(target, filename=target.name)
    return FileResponse(target)


@app.get("/api/v1/modules/jobs/{job_id}/gene_expression")
def module_gene_expression(job_id: str):
    """扩展模块交互图（基因表达散点/谱系热图）的渲染数据，仅供页面内部调用。

    这份数据以前是 ``gene_expression.json``，界面里可以直接点开原文件；
    JSON 属内部文件，现在只保留本数据接口，且不出现在任何文件列表/下载包里。
    """
    from cosmx_platform.services import modules
    job = modules.job_detail(job_id)
    base = modules.artifact_dir(job).resolve()
    target = (base / "gene_expression.json").resolve()
    if not str(target).startswith(str(base)) or not target.is_file():
        raise HTTPException(404, "expression data not found")
    return FileResponse(target, media_type="application/json")


@app.get("/api/v1/modules/jobs/{job_id}/package")
def module_package(job_id: str, background: BackgroundTasks):
    """把一个模块的可见产物打成一个 ZIP（图 + 表；内部 JSON 不打包）。"""
    from cosmx_platform.services import modules
    job = modules.job_detail(job_id)
    base = modules.artifact_dir(job).resolve()
    if not base.is_dir():
        raise HTTPException(404, "this module produced no files")
    label = f"{job['module_id']}_{job.get('created_at', '')}".replace(":", "").replace(" ", "_")
    tmp = _archive_dir(base, label)
    if not any(p.is_file() and p.suffix.lower() != ".json" and not p.name.endswith(".zip")
               for p in base.rglob("*")):
        tmp.unlink(missing_ok=True)
        raise HTTPException(404, "this module produced no downloadable files")
    background.add_task(lambda: tmp.unlink(missing_ok=True))
    return FileResponse(tmp, media_type="application/zip",
                        filename=f"{label}.zip")


# ---- 图像集：上传自己的 FOV 图像 / 列出服务器自带图像的数据集 ----

@app.get("/api/v1/images")
def list_image_sets() -> dict[str, Any]:
    from cosmx_platform.services import images
    return {"sets": images.list_sets()}


@app.get("/api/v1/images/probe")
def probe_image_dir(path: str = "") -> dict[str, Any]:
    """「图像来源」的即时预检：目录在不在、里面有没有 tif/png。"""
    from cosmx_platform.services import images
    try:
        return images.probe_dir(path)
    except Exception as exc:  # noqa: BLE001 - 探测失败不该拦住界面
        return {"path": path, "exists": False, "n_images": 0, "n_masks": 0,
                "error": f"{type(exc).__name__}: {str(exc)[:120]}"}


@app.get("/api/v1/images/sources")
def image_sources(force: bool = False, run_id: str = "") -> dict[str, Any]:
    """「分割结果可视化」的可选图像来源（服务器数据集 + 已同步的图像集）。

    带 ``run_id`` 时额外补「当前任务的数据目录」与它的同级目录——原图常常
    不在 csv 那一层，只按全局数据根扫描会让用户觉得「我的样本没被识别」。
    """
    from cosmx_platform.services import images
    try:
        return {"sources": images.list_sources(force=force, run_id=run_id)}
    except Exception as exc:  # noqa: BLE001 - 扫描失败不能拖垮页面
        return {"sources": [], "error": str(exc)[:200]}


@app.post("/api/v1/images")
def create_image_set(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    from cosmx_platform.services import images
    return images.create(str((payload or {}).get("name") or ""))


@app.post("/api/v1/images/{set_id}/upload")
async def upload_image(set_id: str, name: str, request: Request) -> dict[str, Any]:
    """裸字节上传（不依赖 multipart），前端按文件逐个调用。"""
    from cosmx_platform.services import images
    blob = await request.body()
    if not blob:
        raise HTTPException(400, "空文件")
    try:
        return images.add_file(set_id, name, blob)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/images/{set_id}/sync")
def sync_image_set(set_id: str) -> dict[str, Any]:
    from cosmx_platform.services import images
    try:
        return images.sync_remote(set_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(500, f"同步到服务器失败：{str(exc)[:200]}") from exc


@app.delete("/api/v1/images/{set_id}")
def delete_image_set(set_id: str) -> dict[str, Any]:
    from cosmx_platform.services import images
    try:
        images.delete(set_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    return {"ok": True}


@app.get("/api/v1/images/{set_id}/raw/{name}")
def image_raw(set_id: str, name: str):
    from cosmx_platform.services import images
    try:
        p = images.local_file(set_id, name)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    return FileResponse(p)


@app.get("/api/v1/capabilities")
def capabilities() -> dict[str, Any]:
    """What the dialog layer can do right now (model? tools?)."""
    from cosmx_platform.services import agent_tools
    from cosmx_platform.services.llm import get_llm_settings
    from cosmx_platform.config import local_runs_dir, runs_root_str
    llm = get_llm_settings()
    return {
        "engine": "llm" if llm.ready else "rules",
        "llm": {"ready": llm.ready, "model": llm.model,
                "provider": llm.provider_label if llm.ready else "",
                "provider_key": llm.provider_key if llm.ready else ""},
        # Where results land: runs_root/<run_id>. ``runs_root_local`` is the
        # path this process can actually open, which differs from the compute
        # host's path in remote mode.
        "runs_root": runs_root_str(),
        "runs_root_local": str(local_runs_dir()),
        "tools": [t["function"]["name"] for t in agent_tools.schemas()],
        "note": "" if llm.ready else
                "未配置大模型：对话使用规则解析 + 本地查询。在「模型设置」里填写接口地址、"
                "密钥与模型名后自动启用语义理解与工具调用。",
    }


def _dir_writable(p: Path) -> bool:
    """能否在该目录写文件（不存在则尝试创建）。

    只写不删：探针文件写成功即可证明可写；删除探针在受管沙箱、安全软件
    或某些共享盘上可能被拦截/接管，抛出的不一定是 OSError（可能直接让
    进程异常退出），不应把这类环境问题变成 API 崩溃。
    """
    try:
        p.mkdir(parents=True, exist_ok=True)
        (p / ".write_probe").write_text("ok", encoding="utf-8")
        return True
    except OSError:
        return False


@app.post("/api/v1/joint/preview")
def joint_preview(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """只做对齐诊断：配得上多少细胞、能不能按细胞配对、映射缺哪些类别。"""
    from cosmx_platform.services import joint

    body = payload or {}
    try:
        return joint.preview(str(body.get("protein_job_id") or ""),
                             str(body.get("run_id") or ""),
                             str(body.get("rna_dir") or ""),
                             int(body.get("max_cells") or 0))
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/joint/rna-sources")
def joint_rna_sources() -> dict[str, Any]:
    """联合分析数据源：可用任务（含表达矩阵）+ 不可用任务及原因。"""
    from cosmx_platform.services import joint

    return joint.rna_sources_report(get_repo())


@app.get("/api/v1/joint")
def joint_list(limit: int = 20) -> list[dict[str, Any]]:
    from cosmx_platform.services import joint

    return joint.list_jobs(limit=limit)


@app.post("/api/v1/joint")
def joint_start(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """建一次联合分析（只读已有 RNA/蛋白结果，不重跑任何流程）。"""
    _require_entitlement()
    from cosmx_platform.services import joint

    body = payload or {}
    try:
        return joint.start(str(body.get("protein_job_id") or ""),
                           str(body.get("run_id") or ""),
                           str(body.get("rna_dir") or ""),
                           body.get("label_map") or None,
                           int(body.get("min_cells") or 30),
                           str(body.get("label") or ""))
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(400, str(exc)) from exc


# 注意：带 {joint_id} 的路由必须放在 rna-sources / preview **之后**，
# 否则 "rna-sources" 会被当成 joint_id（实测返回 joint not found）。
@app.get("/api/v1/joint/{joint_id}")
def joint_get(joint_id: str) -> dict[str, Any]:
    from cosmx_platform.services import joint

    j = joint.get(joint_id)
    if not j:
        raise HTTPException(404, "joint not found")
    return j


@app.delete("/api/v1/joint/{joint_id}")
def joint_delete(joint_id: str) -> dict[str, Any]:
    from cosmx_platform.services import joint

    try:
        return joint.delete_job(joint_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc


@app.get("/api/v1/joint/{joint_id}/package")
def joint_package(joint_id: str) -> FileResponse:
    from cosmx_platform.services import joint

    try:
        p = joint.package(joint_id)
    except ValueError as exc:
        raise HTTPException(404, str(exc)) from exc
    return FileResponse(p, filename=p.name)


@app.get("/api/v1/joint/{joint_id}/file/{name}")
def joint_file(joint_id: str, name: str, inline: int = 0) -> FileResponse:
    """下载/预览一个联合产物；``inline=1`` 供页面内嵌预览（CSV 文本、PNG）。

    JSON 属内部文件，不通过本接口提供。
    """
    from cosmx_platform.services import joint

    if name.lower().endswith(".json"):
        raise HTTPException(404, "file not found")
    try:
        p = joint.file_path(joint_id, name)
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(404, str(exc)) from exc
    return FileResponse(p, filename=name,
                        content_disposition_type="inline" if inline else "attachment")


@app.get("/api/v1/settings/runtime")
def get_runtime_settings() -> dict[str, Any]:
    """并发与访问设置（运行设置弹窗）。"""
    from cosmx_platform.config import max_parallel_runs, ui_settings_path
    s = get_settings()
    raw_srv = (load_raw_config().get("server") or {})
    host = str(raw_srv.get("host") or "127.0.0.1")
    port = int(raw_srv.get("port") or 8765)
    return {
        "max_parallel_runs": max_parallel_runs(s),
        "max_parallel_limit": 8,
        "server_host": host,
        "server_port": port,
        "local_only": host in ("127.0.0.1", "localhost", "::1"),
        "config_file": str(ui_settings_path(s)),
    }


@app.put("/api/v1/settings/runtime")
def put_runtime_settings(payload: dict[str, Any]) -> dict[str, Any]:
    """保存并行任务数（1–8，立即对 worker 生效，无需重启）。"""
    from cosmx_platform.config import save_ui_settings
    if "max_parallel_runs" not in payload:
        raise HTTPException(400, "缺少 max_parallel_runs")
    try:
        n = int(payload.get("max_parallel_runs"))
    except (TypeError, ValueError) as exc:
        raise HTTPException(400, "max_parallel_runs 必须是 1–8 的整数") from exc
    if not 1 <= n <= 8:
        raise HTTPException(400, "max_parallel_runs 必须在 1–8 之间")
    save_ui_settings({"max_parallel_runs": n}, get_settings())
    return get_runtime_settings()


@app.get("/api/v1/settings/paths")
def get_path_settings() -> dict[str, Any]:
    """输出目录设置：当前值、默认值、任务库位置、是否可写。"""
    from cosmx_platform.config import (load_ui_settings, local_runs_dir,
                                       runs_root_str, state_dir,
                                       ui_settings_path)
    from cosmx_platform.services import joint as joint_mod
    from cosmx_platform.services import protein_jobs

    s = get_settings()
    cur = local_runs_dir(s)
    ui = load_ui_settings(s)
    prot_cur = protein_jobs.runs_root()
    return {
        "local_runs_root": str(cur),
        "default_runs_root": str(s.home / "runs"),
        "override": str(ui.get("local_runs_root") or ""),
        # 蛋白产物根同样可改：与 RNA 的输出目录是两个独立设置
        "protein_runs_root": str(prot_cur),
        "protein_default_runs_root": str(protein_jobs.default_runs_root()),
        "protein_override": str(ui.get("protein_runs_root") or ""),
        "joint_runs_root": str(joint_mod.runs_root()),
        "joint_default_runs_root": str(joint_mod.default_runs_root()),
        "joint_override": str(ui.get("joint_runs_root") or ""),
        "state_dir": str(state_dir(s)),
        "remote_runs_root": runs_root_str(s),
        "config_file": str(ui_settings_path(s)),
        "exists": cur.exists(),
        "writable": _dir_writable(cur),
    }


@app.put("/api/v1/settings/paths")
def put_path_settings(payload: dict[str, Any]) -> dict[str, Any]:
    """改输出目录。传空串 = 回到默认（``<platform>/runs``）。

    任务库固定放在 ``<platform>/runs/platform.db``，所以换目录不会丢历史任务；
    旧任务的产物仍留在原目录，读取时由 ``config.run_dir`` 自动回退。
    """
    from cosmx_platform.config import save_ui_settings
    patch: dict[str, Any] = {}
    # 两个根可以分开改：只传哪个就只改哪个
    for key, example in (("local_runs_root", "D:/MxScope/runs"),
                         ("protein_runs_root", "D:/MxScope/runs_protein"),
                         ("joint_runs_root", "D:/MxScope/runs_joint")):
        if key not in payload:
            continue
        raw = str(payload.get(key) or "").strip().strip('"').strip("'")
        if raw:
            try:
                p = Path(raw).expanduser()
                if not p.is_absolute():
                    raise HTTPException(400, f"请填绝对路径，例如 {example}")
                p = p.resolve()
            except (OSError, ValueError) as exc:
                raise HTTPException(400, f"路径无效：{raw}") from exc
            if not _dir_writable(p):
                raise HTTPException(400, f"目录不可写：{p}")
            raw = str(p)
        patch[key] = raw
    if not patch:
        raise HTTPException(400, "没有要改的目录")
    save_ui_settings(patch)
    return get_path_settings()


def _clean_llm_payload(payload: dict[str, Any]) -> dict[str, Any]:
    """Validate and normalise a settings submission from the web UI.

    An empty or missing ``api_key`` means "keep the stored key", so the UI never
    has to round-trip the secret; ``clear_key=True`` removes it explicitly.

    Raises:
        HTTPException: Invalid base_url / model / numeric range.
    """
    from cosmx_platform.services.llm import (PROVIDER_LABELS, get_llm_settings,
                                            infer_provider, load_saved)
    saved = load_saved()
    current = get_llm_settings()

    base_url = str(payload.get("base_url", saved.get("base_url") or current.base_url) or "").strip()
    if base_url:
        if not base_url.startswith(("http://", "https://")):
            raise HTTPException(400, "接口地址需以 http:// 或 https:// 开头")
        base_url = base_url.rstrip("/")
    model = str(payload.get("model", saved.get("model") or current.model) or "").strip()
    if not model:
        raise HTTPException(400, "请填写模型名称，例如 deepseek-chat")

    provider = str(payload.get("provider", saved.get("provider") or current.provider) or "").strip()
    if provider and provider not in PROVIDER_LABELS:
        # Unknown vendors are legitimate (self-hosted gateways); keep them but
        # do not let a typo silently change the request shape.
        provider = "custom"
    if not provider:
        provider = infer_provider(base_url)
    api_version = str(payload.get("api_version", saved.get("api_version")
                                 or current.api_version) or "").strip()

    api_key = payload.get("api_key")
    if payload.get("clear_key"):
        api_key = ""
    elif api_key is None or str(api_key).strip() == "":
        api_key = saved.get("api_key") or current.api_key
    else:
        api_key = str(api_key).strip()

    def _num(key: str, default: float, low: float, high: float, label: str) -> float:
        raw = payload.get(key, saved.get(key, default))
        try:
            val = float(raw)
        except (TypeError, ValueError):
            raise HTTPException(400, f"{label}需为数字") from None
        if not low <= val <= high:
            raise HTTPException(400, f"{label}需在 {low:g}–{high:g} 之间")
        return val

    return {
        "base_url": base_url,
        "api_key": api_key,
        "model": model,
        "provider": provider,
        "api_version": api_version,
        "temperature": _num("temperature", 0.2, 0.0, 2.0, "温度"),
        "timeout": _num("timeout", 60, 5, 300, "超时"),
    }


@app.get("/api/v1/llm/settings")
def get_llm_settings_api() -> dict[str, Any]:
    """Current model connection settings, with the key masked."""
    from cosmx_platform.services.llm import describe_settings
    return describe_settings()


@app.put("/api/v1/llm/settings")
def put_llm_settings(payload: dict[str, Any]) -> dict[str, Any]:
    """Save model settings to ``config/llm.json`` (takes effect immediately)."""
    from cosmx_platform.services.llm import describe_settings, save_saved
    clean = _clean_llm_payload(payload)
    save_saved(clean)
    return describe_settings()


@app.delete("/api/v1/llm/settings")
def delete_llm_settings() -> dict[str, Any]:
    """Forget the saved settings; environment variables become active again."""
    from cosmx_platform.services.llm import clear_saved, describe_settings
    removed = clear_saved()
    out = describe_settings()
    out["removed"] = removed
    return out


@app.post("/api/v1/llm/test")
def test_llm_settings(payload: dict[str, Any] | None = None) -> dict[str, Any]:
    """One-shot connectivity check.

    Body fields override the stored config, so the UI can test before saving.
    A failing endpoint is reported as ``ok=false`` rather than an HTTP error.
    """
    from cosmx_platform.services.llm import LLMSettings, test_connection
    body = payload or {}
    clean = _clean_llm_payload(body)
    if not clean["api_key"]:
        return {"ok": False, "error": "尚未填写 API Key", "model": clean["model"],
                "latency_ms": 0}
    return test_connection(LLMSettings(**clean))



@app.post("/api/v1/dialog/chat")
def dialog_chat(payload: dict[str, Any]) -> dict[str, Any]:
    """Model-backed conversation with tool calls, falling back to rules."""
    from cosmx_platform.services.dialog import chat
    history = payload.get("history") or []
    if not isinstance(history, list):
        history = []
    refs = payload.get("refs") or []
    if not isinstance(refs, list):
        refs = []
    return chat(str(payload.get("text", "")), history,
                str(payload.get("run_id") or ""), refs,
                str(payload.get("protein_job_id") or ""),
                str(payload.get("joint_id") or ""))


@app.post("/api/v1/runs")
def create_run(req: CreateRunRequest) -> dict[str, Any]:
    _require_entitlement()
    if not req.dataset_ids:
        raise HTTPException(400, "dataset_ids must not be empty")
    try:
        rid = safe_path_component(req.run_id, "任务名称")
        ds_ids = [safe_path_component(x, "样本 ID") for x in req.dataset_ids]
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    req.run_id, req.dataset_ids = rid, ds_ids
    _rows = {r["sample_id"]: r for r in get_repo().all_samples()}
    _containers = {str(r.get("parent_sample_id") or "") for r in _rows.values()
                   if str(r.get("parent_sample_id") or "")}
    try:
        from cosmx_platform.services.fov_split import has_pending_split
        _pending_parents = {sid for sid, r in _rows.items()
                            if not r.get("parent_sample_id")
                            and has_pending_split(sid, get_settings())}
    except Exception:  # noqa: BLE001 - 状态目录不可读时按原规则拦截
        _pending_parents = set()
    _blocked = [x for x in ds_ids if x in _containers or x in _pending_parents]
    if _blocked:
        if all(x in _pending_parents for x in _blocked):
            raise HTTPException(
                400,
                f"样本 {', '.join(_blocked)} 的 FOV 拆分结果尚未确认注册；"
                "请先在样本表中确认样本注册后再提交（或继续使用拆分后的子样本）")
        raise HTTPException(
            400,
            f"样本 {', '.join(_blocked)} 含多个 FOV 样本，已按 FOVindexing 拆分为独立样本；"
            "请改选拆分后的子样本（或先注销拆分结果再按整体分析）")
    # The workbench posts the parameter form as strings (e.g. stability grids
    # "50,90,130") and only the fields the form shows.  Normalize those values
    # and merge over the profile defaults, otherwise every submission fails
    # validation and every default not shown in the form (stability.rule,
    # adjudicate.method, ...) is silently lost.
    try:
        submitted = normalize_config(req.config or {})
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    if submitted.get("dataset_ids") and set(submitted["dataset_ids"]) != set(ds_ids):
        raise HTTPException(400, "config.dataset_ids conflicts with request.dataset_ids")
    raw = _deep_merge(load_analysis_config(req.profile).model_dump(mode="json"), submitted)
    # Inject request-level samples BEFORE validation: integration validation
    # needs dataset_ids, which usually live in the request rather than config.
    raw["dataset_ids"] = ds_ids
    integ = raw.get("integration") or {}
    if integ.get("enabled") and not integ.get("dataset_ids"):
        integ["dataset_ids"] = ds_ids
        raw["integration"] = integ
    try:
        cfg = AnalysisConfig(**raw)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    if cfg.integration.enabled:
        if len(cfg.integration.dataset_ids) < 2:
            raise HTTPException(400, "integration.enabled requires at least 2 samples")
        from cosmx_platform.services.samples import SampleInfo, validate_integration
        rows = {r["sample_id"]: r for r in get_repo().all_samples()}
        registry = {
            sid: SampleInfo(sample_id=sid, chip_id=str(r.get("chip_id") or ""),
                            tissue=str(r.get("tissue") or ""),
                            organism=str(r.get("organism") or ""))
            for sid, r in rows.items()
        }
        try:
            plan = validate_integration(cfg.integration.dataset_ids, cfg.integration,
                                        registry=registry or None)
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc
        if plan.get("warnings"):
            print(f"[integration] warnings: {plan['warnings']}", flush=True)
    scale = None
    if req.n_cells and req.n_genes:
        from cosmx_platform.services.scale import estimate
        est = estimate(req.n_cells, req.n_genes, cfg=cfg.resources)
        if est.action == "reject":
            raise HTTPException(400, est.message)
        scale = est.__dict__

    rec = get_repo().create_run(rid, ds_ids, cfg.model_dump(mode="json"))
    return {"run_id": rec.run_id, "revision": rec.revision, "status": rec.status,
            "scale": scale}


@app.get("/api/v1/runs/{run_id}")
def get_run(run_id: str) -> dict[str, Any]:
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    from cosmx_platform.services.stages import stage_states
    events = get_repo().events(rec.run_id, rec.revision)
    return {
        "run_id": rec.run_id, "revision": rec.revision,
        "parent_revision": rec.parent_revision, "dataset_ids": rec.dataset_ids,
        "status": rec.status, "current_stage": rec.current_stage,
        "created_at": rec.created_at, "updated_at": rec.updated_at,
        "error": rec.error,
        # 顶层字段方便前端直接读取；config 保留完整快照
        "confirm_mode": rec.config.confirm_mode,
        "purpose": rec.config.purpose.value,
        # 该 revision 实际要走的阶段（未启用的支线不出现），前端据此画流程条
        "stages": stage_states(rec.config, events, rec.status, rec.current_stage),
        "config": {"confirm_mode": rec.config.confirm_mode,
                   "purpose": rec.config.purpose.value},
        "events": events,
    }


@app.get("/api/v1/runs/{run_id}/params")
def get_params(run_id: str) -> dict[str, Any]:
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    return rec.config.model_dump(mode="json")


@app.get("/api/v1/runs/{run_id}/artifacts")
def list_artifacts(run_id: str) -> list[dict[str, Any]]:
    return get_repo().artifacts(run_id)


@app.post("/api/v1/runs/{run_id}/patch")
def apply_patch(run_id: str, batch: PatchBatch) -> dict[str, Any]:
    from cosmx_platform.services.patch import apply_patches
    try:
        new_rec = apply_patches(get_repo(), run_id, batch)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    return {"run_id": new_rec.run_id, "revision": new_rec.revision, "status": new_rec.status}


@app.post("/api/v1/runs/{run_id}/patch/preview")
def patch_preview(run_id: str, batch: PatchBatch) -> dict[str, Any]:
    """对话补丁的预览：会改什么、从哪一阶段重跑，不落库。

    和 ``/revise/preview`` 同一套返回字段，前端共用一个确认弹窗——用户在
    「点任务行修订」和「对话里确认改动」两条路上看到的信息必须一致。
    """
    from cosmx_platform.services.patch import preview_patches

    try:
        return preview_patches(get_repo(), run_id, batch)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


class ReviseRequest(BaseModel):
    """「修订」提交：参数面板的当前值 + 可选的重跑起点。"""

    config: dict[str, Any] = {}
    rerun_from: str = ""
    note: str = ""


@app.post("/api/v1/runs/{run_id}/revise/preview")
def revise_preview(run_id: str, req: ReviseRequest) -> dict[str, Any]:
    """提交前先算什么会变、从哪一步重跑。

    阶段映射由后端给：worker 读配置的方式只有一处，前端不该复制一份。
    """
    from cosmx_platform.services.revise import preview_revision

    try:
        return preview_revision(get_repo(), run_id, req.config)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/runs/{run_id}/revise")
def revise_run(run_id: str, req: ReviseRequest) -> dict[str, Any]:
    """创建只重跑受影响阶段的 revision（不改已有 revision 的产物与报告）。"""
    from cosmx_platform.services.revise import create_revision

    try:
        return create_revision(get_repo(), run_id, req.config,
                               rerun_from=req.rerun_from, note=req.note)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


class ApproveRequest(BaseModel):
    checkpoint: str = ""
    note: str = ""


@app.get("/api/v1/runs/{run_id}/checkpoint")
def get_checkpoint(run_id: str) -> dict[str, Any]:
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    for cp in ("after_qc", "after_integration", "after_cluster", "after_annotate"):
        row = get_repo().checkpoint(run_id, rec.revision, cp)
        if row and row["status"] == "WAITING":
            return {"run_id": run_id, "revision": rec.revision, "checkpoint": cp,
                    "artifacts": __import__("json").loads(row["artifacts"]),
                    "status": "WAITING"}
    return {"run_id": run_id, "revision": rec.revision, "checkpoint": None,
            "status": "NONE"}


@app.post("/api/v1/runs/{run_id}/approve")
def approve_checkpoint(run_id: str, req: ApproveRequest) -> dict[str, Any]:
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    if rec.status != "WAITING_APPROVAL":
        raise HTTPException(400, f"run is not waiting for approval: {rec.status}")
    current = rec.current_stage
    get_repo().resolve_checkpoint(run_id, rec.revision, current)
    get_repo().update_status(run_id, rec.revision, "QUEUED", current + ":approved")
    return {"run_id": run_id, "revision": rec.revision, "approved": current,
            "status": "QUEUED"}


@app.get("/api/v1/runs/{run_id}/archive")
def download_archive(run_id: str, background: BackgroundTasks):
    """Package the whole run directory into one ZIP.

    Contains the HTML report, all figures and tables, and every intermediate
    artifact synced from the compute host, so a run can be reproduced or
    archived offline. JSON snapshots are internal and are not exposed.
    """
    base = run_dir(run_id, get_settings()).resolve()
    if not base.is_dir():
        raise HTTPException(404, "run not found")
    rec = get_repo().get_run(run_id)
    rev = rec.revision if rec else 1

    tmp_path = _archive_dir(base, run_id)
    background.add_task(lambda: tmp_path.unlink(missing_ok=True))
    return FileResponse(tmp_path, media_type="application/zip",
                        filename=f"{run_id}_r{rev}.zip")


@app.get("/api/v1/reports/{run_id}", response_class=HTMLResponse)
def get_report(run_id: str, language: str = "", revision: int = 0) -> str:
    """返回报告 HTML。

    ``language`` 由界面按当前语言自动带上（不是给用户的开关）：切到英文界面时
    读 ``report_r<N>_en.html``，没有就退回中文版，不至于打不开。

    ``revision`` 为 0 表示当前（最新）revision；传旧 revision 号时只读磁盘上
    已存在的那份，不现场重渲染——旧版的阶段产物可能已被覆盖，用旧参数重渲染
    会得到「旧参数配新数据」的报告。
    """
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    base = run_dir(run_id, _settings)
    rev = revision or rec.revision
    lang = (language or "").strip().lower()
    zh_path = base / f"report_r{rev}.html"
    if not lang or lang == "zh":
        if zh_path.exists():
            return zh_path.read_text(encoding="utf-8")
        # 只有另一种语言版本时（报告语言跟随提交时的界面语言），直接给那一份：
        # 文件明明在磁盘上却回「报告未生成」，用户会以为任务坏了。
        for other in sorted(base.glob(f"report_r{rev}_*.html")):
            return other.read_text(encoding="utf-8")
        raise HTTPException(404, "report not ready")

    specific = base / f"report_r{rev}_{lang}.html"
    if specific.exists():
        return specific.read_text(encoding="utf-8")
    if rev != rec.revision:
        # 旧 revision 不现场生成，退回它已有的那份
        for other in sorted(base.glob(f"report_r{rev}*.html")):
            return other.read_text(encoding="utf-8")
        raise HTTPException(404, f"report r{rev} not found")

    # 缺这一语言的版本就现场生成：报告是普通超链接打开的，浏览器点一下
    # 就是个 GET；不该让前端先 await 一次再开新窗口——那次 await 会让浏览器
    # 判定为非用户触发，弹窗被拦，表现正好是「点了没反映」。
    try:
        from cosmx_platform.services.report import render_report

        render_report(rec, language=lang)
    except Exception as exc:  # noqa: BLE001 - 生成失败也要让用户看到已有那版
        print(f"[report] 现场生成 {lang} 版失败，退回中文：{exc}", flush=True)
        if zh_path.exists():
            return zh_path.read_text(encoding="utf-8")
        raise HTTPException(500, f"report rendering failed: {exc}") from exc
    if specific.exists():
        return specific.read_text(encoding="utf-8")
    if zh_path.exists():          # 兜底：生成没产出目标语言文件
        return zh_path.read_text(encoding="utf-8")
    raise HTTPException(404, "report not ready")


@app.post("/api/v1/runs/{run_id}/report")
def rerender_report(run_id: str, language: str = "") -> dict:
    """只重出报告，不重跑流水线。

    模板改过、扩展模块刚补跑完，或上次卡在 report 阶段时用这个。成功后若原本
    是「report 阶段失败」，顺手把状态改回 COMPLETED——否则修好了报告，界面上
    那条红字错误还在，看的人会以为这次分析没用。

    ``language=en`` 会给同一份任务另出一份英文版（``report_r<N>_en.html``），
    不改任务配置、也不覆盖中文版——同一批结果常常要中英两版。
    """
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    lang = (language or "").strip().lower()
    if lang and lang not in ("zh", "en"):
        raise HTTPException(422, "language 只支持 zh 或 en")
    try:
        from cosmx_platform.services.report import render_report
        path = render_report(rec, language=lang or None)
    except Exception as exc:  # noqa: BLE001 - 报告失败原因要原样回给界面
        raise HTTPException(500, f"report rendering failed: {exc}") from exc
    repo = get_repo()
    repo.add_artifact(rec.run_id, rec.revision, path.name, str(path), "report",
                      path.stat().st_size)
    repaired = rec.status == "FAILED" and (rec.error or "").startswith("report rendering failed")
    if repaired:
        repo.update_status(rec.run_id, rec.revision, "COMPLETED", "report")
    return {"ok": True, "file": path.name, "bytes": path.stat().st_size,
            "status": "COMPLETED" if repaired else rec.status, "repaired": repaired}


@app.get("/api/v1/reports/{run_id}/download")
def download_report(run_id: str, language: str = "") -> FileResponse:
    rec = get_repo().get_run(run_id)
    if not rec:
        raise HTTPException(404, "run not found")
    base = run_dir(run_id, _settings)
    lang = (language or "").strip().lower()
    cands = ([base / f"report_r{rec.revision}_{lang}.html"] if lang and lang != "zh"
             else []) + [base / f"report_r{rec.revision}.html"]
    # 再兜一层：报告语言跟随提交时的界面语言，可能只有另一种语言的那份
    cands += sorted(base.glob(f"report_r{rec.revision}_*.html"))
    for p in cands:
        if p.exists():
            suffix = "" if p.name.endswith(f"r{rec.revision}.html") else f"_{lang}"
            return FileResponse(p, filename=f"{run_id}_r{rec.revision}{suffix}.html")
    raise HTTPException(404, "report not ready")


@app.get("/", response_class=HTMLResponse)
def index(response: Response) -> str:
    # 页面是内联脚本，改了就要立刻生效：桌面端/浏览器缓存住旧 HTML 时，
    # 用户会看到「代码已经改了但界面还是旧的」。
    response.headers["Cache-Control"] = "no-store, must-revalidate"
    static = Path(__file__).resolve().parent / "static"
    html = (static / "app.html").read_text(encoding="utf-8")
    # i18n.js 带版本号：某些环境会无视 no-cache 继续用旧的词表，
    # 结果英文界面里冒出中文（新加的词条在旧文件里根本不存在）
    try:
        ver = int((static / "i18n.js").stat().st_mtime)
        html = html.replace("/static/i18n.js", f"/static/i18n.js?v={ver}")
    except OSError:
        pass
    # 激活/授权弹窗始终保留授权方联系方式（电话、邮箱）：演示实例同样需要
    # 让试用用户知道找谁申请 license；不再在只读模式下裁掉这块。
    return html


def run_server() -> None:
    cfg = load_raw_config().get("server", {})
    uvicorn.run(app, host=cfg.get("host", "127.0.0.1"),
                port=int(cfg.get("port", 8765)))

"""Dataset catalog backed by the SQLite sample registry."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from cosmx_platform.config import Settings, data_root_str, db_path, get_settings, is_remote
from cosmx_platform.repositories.sqlite_repo import SqliteRepo


def _files(p: Path) -> list[str]:
    if not p.exists():
        return []
    return sorted(f.name for f in p.iterdir() if f.is_file())


def _parse_fov_samples(raw: Any) -> list[dict[str, Any]]:
    if not raw:
        return []
    try:
        obj = json.loads(raw) if isinstance(raw, str) else raw
    except (ValueError, TypeError):
        return []
    if isinstance(obj, dict):
        obj = obj.get("samples") if "samples" in obj else [obj]
    return obj if isinstance(obj, list) else []


def list_datasets(settings: Settings | None = None) -> list[dict[str, Any]]:
    """List registered samples.

    The registry lives in SQLite and is populated by folder scans and sample
    sheets; sources.yaml is only a one-time legacy seed.
    """
    s = settings or get_settings()
    repo = SqliteRepo(db_path(s))
    remote = is_remote(s)
    default_root = data_root_str(s)
    out: list[dict[str, Any]] = []
    for r in repo.all_samples():
        root = r.get("data_root") or default_root
        sid = r["sample_id"]
        on_disk: bool | None = None
        if not remote:
            # 本地模式必须真的看一眼磁盘：注册表可能是从别的机器拷过来的，
            # 目录不在就等于「勾得上、跑不动」，要在列表里就说清楚。
            p = Path(root) / sid
            if not p.is_dir():
                alt = Path(default_root) / sid
                if alt.is_dir():
                    p, root = alt, default_root
            root = str(p.parent)
            on_disk = p.is_dir()
        has_expr = bool(r["has_expr"])
        has_meta = bool(r["has_metadata"])
        kind = str(r.get("kind") or "rna")
        missing = [name for name, ok in
                   (("exprMat", has_expr), ("metadata", has_meta),
                    ("fov_positions", bool(r["has_positions"]))) if not ok]
        if on_disk is False:
            missing.insert(0, "数据目录")
        if kind == "protein":
            # 蛋白导出不能当 RNA 样本用：塞进 RNA 流水线只会得到「强度之和当 counts」
            missing = ["蛋白导出（请到「空间蛋白」页分析）"]
        fov_subset = _parse_fov_samples(r.get("fov_subset"))
        display_name = sid
        if r.get("parent_sample_id") and fov_subset and isinstance(fov_subset[0], dict):
            display_name = str(fov_subset[0].get("display_name") or sid)
        out.append({
            "id": sid,
            "sample_id": sid,
            "display_name": display_name,
            "path": str(Path(root) / sid),
            # 目录在 + 凑齐表达矩阵、元数据和 FOV 坐标，才算真的能跑
            # （reader 阶段必须有 fov_positions；缺了它提交后必然在读取失败）
            "available": (kind != "protein") and has_expr and has_meta
                         and bool(r["has_positions"]) and on_disk is not False,
            "on_disk": on_disk,
            "missing": missing,
            "location": "remote" if remote else "local",
            "files": _files(Path(root) / sid) if not remote else [],
            "has_expr": bool(r["has_expr"]),
            "has_metadata": bool(r["has_metadata"]),
            "has_positions": bool(r["has_positions"]),
            "kind": kind,
            "n_analytes": int(r.get("n_analytes") or 0),
            "chip_id": r["chip_id"],
            "tissue": r["tissue"],
            "organism": r["organism"],
            "genotype": r.get("genotype", ""),
            "condition": r.get("condition", ""),
            "panel": r.get("panel", ""),
            "segmentation_mode": r["segmentation_mode"] or "provided",
            "segmentation_source": r.get("segmentation_source", ""),
            "source": r.get("source", "scan"),
            "note": r.get("note", ""),
            "n_cells": int(r.get("n_cells") or 0),
            "n_fov_samples": int(r.get("n_fov_samples") or 0),
            "fov_samples": _parse_fov_samples(r.get("fov_samples")),
            "parent_sample_id": str(r.get("parent_sample_id") or ""),
            "fov_subset": fov_subset,
            "is_split_child": bool(r.get("parent_sample_id")),
            "last_run_id": r.get("last_run_id", ""),
            "last_analyzed_at": r.get("last_analyzed_at", ""),
        })
    # 含多份 FOV 样本的原始目录若已拆分，列出子样本；前端据此把原目录标成
    # 「容器」并禁止它再当单样本提交（避免又把多个样本混成一个重复）。
    kids: dict[str, list[str]] = {}
    for d in out:
        pid = d.get("parent_sample_id") or ""
        if pid:
            kids.setdefault(pid, []).append(d["id"])
    for d in out:
        d["split_children"] = sorted(kids.get(d["id"], []))
        if d["split_children"]:
            d["split_multi_sample"] = True
    # 已完成拆分但尚未在界面上确认注册的父样本：标记出来避免被当成普通样本提交
    try:
        from cosmx_platform.services.fov_split import has_pending_split
        for d in out:
            d["pending_split"] = bool(
                not d.get("parent_sample_id") and has_pending_split(d["id"], s))
    except Exception:  # noqa: BLE001 - flag is advisory only
        for d in out:
            d["pending_split"] = False
    return out


def dataset_detail(dataset_id: str, settings: Settings | None = None) -> dict[str, Any] | None:
    """Return one dataset with file sizes for the UI."""
    for d in list_datasets(settings):
        if d["id"] != dataset_id:
            continue
        p = Path(d["path"])
        files = []
        if p.exists():
            for f in sorted(p.iterdir()):
                if f.is_file():
                    files.append({"name": f.name, "size_mb": round(f.stat().st_size / 1e6, 2)})
        d["file_details"] = files
        return d
    return None

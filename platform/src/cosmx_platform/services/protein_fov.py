"""FOV-sample splitting for protein exports (two-phase flow mirrored from RNA).

Protein exports from a multi-sample CosMx run can contain a ``FOVindexing.csv``
mapping each FOV to a sample (or the user can supply a mapping sheet).  The
filesystem splitting itself is shared with RNA (:mod:`fov_split` core); the
difference is only the registry: protein samples are path-based entries stored
in the UI settings rather than rows in the SQLite sample table.

This module adds:

* ``existing_children`` / ``has_pending_split`` for a path-based protein sample;
* the same two-phase manual mapping flow as RNA (preview -> confirm & split ->
  result dialog -> confirm sample registration);
* auto-splitting parents that carry a multi-sample ``FOVindexing.csv`` when a
  folder is scanned (matching RNA scan/register auto-split);
* duplicate-registration guards analogous to RNA.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import time
from pathlib import Path
from typing import Any

from cosmx_platform import config
from cosmx_platform.services import protein

MAPPING_FILE = "FOVindexing_manual.csv"
PENDING_DIRNAME = "pending_protein_fov_splits"


def _core():
    from cosmx_platform.services.fov_split import _core as _rna_core

    return _rna_core()


def _settings():
    return config.get_settings()


def _canon(path: str | Path) -> Path:
    return Path(path).expanduser().resolve()


def _pending_path(folder: Path) -> Path:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", folder.name)[:40] or "protein"
    digest = hashlib.sha1(str(_canon(folder)).encode("utf-8")).hexdigest()[:10]
    return config.state_dir(_settings()) / PENDING_DIRNAME / f"protein-{safe}-{digest}.json"


def has_pending_split(path: str | Path) -> bool:
    try:
        return _pending_path(Path(path)).is_file()
    except Exception:  # noqa: BLE001 - never break sample listing
        return False


def _read_pending(folder: Path) -> dict[str, Any] | None:
    p = _pending_path(folder)
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _write_pending(folder: Path, payload: dict[str, Any]) -> None:
    p = _pending_path(folder)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=1) + "\n",
                   encoding="utf-8")
    os.replace(tmp, p)


def _clear_pending(folder: Path) -> None:
    try:
        _pending_path(folder).unlink()
    except OSError:
        pass


def _sheet_digest(csv_text: str) -> str:
    return hashlib.sha256((csv_text or "").lstrip("\ufeff").encode("utf-8")).hexdigest()


def existing_children(path: str | Path) -> dict[str, str]:
    """{index sample key: child folder name} for children already split on disk."""
    folder = _canon(path)
    root = folder.parent
    out: dict[str, str] = {}
    if not root.is_dir():
        return out
    try:
        dirs = [d for d in root.iterdir() if d.is_dir()]
    except OSError:
        return out
    for d in dirs:
        man = protein.read_subset(d)
        if not man:
            continue
        raw_parent = str(man.get("parent_dir") or "").strip()
        if not raw_parent:
            continue
        try:
            pdir = _canon(raw_parent)
        except OSError:
            continue
        if pdir != folder:
            continue
        if str(man.get("parent_sample_id") or "") and \
                str(man.get("parent_sample_id")) != folder.name:
            continue
        key = str((man.get("sample") or {}).get("sample_id") or "").strip()
        if key:
            out[key] = d.name
    return out


def child_paths(path: str | Path) -> list[str]:
    folder = _canon(path)
    return [str(folder.parent / sid)
            for sid in sorted(existing_children(folder).values())]


def _fov_index_groups(folder: Path) -> list[dict[str, Any]]:
    return index_samples(folder)


def index_samples(path: str | Path) -> list[dict[str, Any]]:
    """Return the sample groups declared by FOVindexing.csv (lightweight)."""
    folder = _canon(path)
    try:
        core = _core()
        idx_path = core._find_file(folder, "FOVindexing.csv")
        if idx_path is None:
            return []
        idx = core.read_index(idx_path)
        groups = core.group_index(idx)
        out = []
        for g in groups.values():
            out.append({"sample_id": g.get("sample_id"),
                        "n_fov": int(g.get("n_fov") or 0),
                        "ffpe_id": g.get("ffpe_id", ""),
                        "sample_position": g.get("sample_position", ""),
                        "genotype": g.get("genotype", "")})
        return out
    except Exception:  # noqa: BLE001 - probe only
        return []


def needs_split(path: str | Path) -> bool:
    """True when the folder has an index proposing more than one FOV sample."""
    return len(_fov_index_groups(_canon(path))) > 1


def _registered_info() -> tuple[set[str], set[str]]:
    from cosmx_platform.services import protein_jobs

    keys: set[str] = set()
    top_names: set[str] = set()
    for p in protein_jobs.registry_paths():
        keys.add(protein_jobs._registry_key(p))
        pp = Path(p)
        try:
            if not protein.read_subset(pp):
                top_names.add(pp.name.lower())
        except OSError:
            pass
    return keys, top_names


def _child_name_conflicts(folder: Path, samples: list[dict[str, Any]]) -> list[str]:
    """Reject candidates that would duplicate an already-registered protein sample.

    Same rules as RNA:
    * a candidate child id that already belongs to a registered path;
    * a candidate display/short name equal to a registered top-level sample.

    Same-named children under *different* parents stay allowed; the shared
    splitter automatically parent-prefixes their folder ids (e.g. ``p2__A``).
    """
    from cosmx_platform.services import protein_jobs

    reg_keys, top_names = _registered_info()
    root = _canon(folder).parent
    out: set[str] = set()
    for x in samples:
        sid = str(x.get("sample_id") or "").strip()
        disp = str(x.get("display_name") or x.get("safe_name") or sid).strip()
        if sid:
            try:
                key = protein_jobs._registry_key(str(root / sid))
            except Exception:  # noqa: BLE001
                key = ""
            if key in reg_keys:
                out.add(disp or sid)
        if disp and disp.lower() in top_names:
            out.add(disp)
    return sorted(out)


def _require_protein_folder(folder: Path) -> dict[str, Any]:
    from cosmx_platform.services import protein_jobs

    if not folder.is_dir():
        raise ValueError(f"目录不存在：{folder}")
    if protein.read_subset(folder):
        raise ValueError("这个目录本身已是拆分后的单样本目录，不能再拆")
    info = protein_jobs.looks_like_protein(folder)
    if info.get("reason") != "ok":
        raise ValueError(f"目标目录不是可用的蛋白导出：{info.get('reason')}")
    return info


def _pending_response(folder: Path, pending: dict[str, Any],
                      suffix: str = "") -> dict[str, Any]:
    staged = dict(pending.get("result") or {})
    samples = []
    for x in staged.get("samples") or []:
        samples.append({
            "sample_id": x.get("sample_id"),
            "sample_key": x.get("sample_key", ""),
            "display_name": x.get("display_name") or x.get("sample_id"),
            "n_fov": x.get("n_fov"),
            "n_cells": x.get("n_cells", 0),
            "genotype": x.get("genotype", ""),
            "unassigned": bool(x.get("unassigned")),
        })
    note = str(staged.get("note") or "")
    return {
        "ok": True, "pending": True, "already_split": True, "mapping": True,
        "kind": "protein", "path": str(_canon(folder)), "parent": folder.name,
        "dataset_id": str(_canon(folder)), "mapping_file": MAPPING_FILE,
        "n_samples": len(samples), "samples": samples,
        "created": list(staged.get("created") or []),
        "skipped": list(staged.get("skipped") or []),
        "n_fov_analyzed": staged.get("n_fov_analyzed"),
        "note": note + suffix,
    }


def pending_split(path: str | Path) -> dict[str, Any]:
    folder = _canon(path)
    pending = _read_pending(folder)
    if not pending:
        raise ValueError("没有待确认注册的拆分结果：请先导入 FOV 样本信息表并确认拆分")
    return _pending_response(folder, pending)


def preview_manual_mapping(path: str | Path, csv_text: str) -> dict[str, Any]:
    folder = _canon(path)
    _require_protein_folder(folder)
    pending = _read_pending(folder)
    if pending:
        raise ValueError(
            "该蛋白样本已有待确认注册的 FOV 拆分结果：请先确认样本注册，再重新导入")
    existing = existing_children(folder)
    if existing:
        raise ValueError(
            f"该蛋白样本已拆分为子样本（{', '.join(sorted(existing.values()))}）并已注册，"
            "不能重复注册；如需更换 FOV 映射，请先移出这些子样本后再重新导入")
    out = _core().preview_mapping_text(folder, csv_text, folder.name)
    out = dict(out)
    if not out.get("ok"):
        # no overlap detail (passed through for the UI alert)
        out.update({"kind": "protein", "path": str(folder), "parent": folder.name,
                    "dataset_id": str(folder)})
        return out
    conflicts = _child_name_conflicts(folder, out.get("samples") or [])
    if conflicts:
        raise ValueError(
            f"以下样本名已注册，不能重复注册：{'、'.join(conflicts)}；"
            "不同父样本下的二级拆分子样本允许同名（会自动按父样本前缀区分），"
            "但已注册的顶层样本不能再重复注册。请先移出已注册样本，"
            "或修改 FOV 样本信息表中的样本名")
    out.update({"kind": "protein", "path": str(folder), "parent": folder.name,
                "dataset_id": str(folder), "mapping_file": MAPPING_FILE})
    return out


def _register_created(folder: Path, result: dict[str, Any]) -> list[str]:
    from cosmx_platform.services import protein_jobs

    created = [str(x) for x in (result.get("created") or [])]
    paths = [str(folder)] + [str(folder.parent / sid) for sid in created]
    protein_jobs.register_samples(paths)
    return created


def _overlap_error(msg: str) -> ValueError:
    err = ValueError(msg)
    err.code = "no_fov_overlap"
    up: list[str] = []
    data: list[str] = []
    m = re.search(r"上传表 FOV \[([^\]]*)\][^；]*；数据 FOV \[([^\]]*)\]", msg)
    if m:
        up = [x.strip() for x in m.group(1).split(",") if x.strip() and x.strip() != "…"]
        data = [x.strip() for x in m.group(2).split(",") if x.strip() and x.strip() != "…"]
    err.uploaded_fovs = up
    err.data_fovs = data
    return err


def write_manual_mapping(path: str | Path, csv_text: str, register: bool = False) -> dict[str, Any]:
    folder = _canon(path)
    _require_protein_folder(folder)
    digest = _sheet_digest(csv_text)
    pending = _read_pending(folder)
    if pending:
        if not register and pending.get("sheet") == digest:
            return _pending_response(
                folder, pending,
                "（拆分已完成，等待确认样本注册；取消不会注册任何样本）")
        raise ValueError(
            "该蛋白样本已有待确认注册的 FOV 拆分结果：请先在拆分明细中确认样本注册，"
            "再重新导入")
    existing = existing_children(folder)
    if existing:
        raise ValueError(
            f"该蛋白样本已拆分为子样本（{', '.join(sorted(existing.values()))}）并已注册，"
            "不能重复注册；如需更换 FOV 映射，请先移出这些子样本后再重新导入")
    # Validate + conflict check before touching any file or folder
    preview = preview_manual_mapping(folder, csv_text)
    if preview.get("ok") and not preview.get("will_split"):
        # Single sample covering all FOVs: just save the mapping file, no split
        _write_mapping_file(folder, csv_text)
        return {
            "ok": True, "mapping": True, "kind": "protein", "path": str(folder),
            "parent": folder.name, "dataset_id": str(folder),
            "mapping_file": MAPPING_FILE, "created": [], "skipped": [],
            "samples": [], "n_samples": 1,
            "note": "只识别到 1 个样本且覆盖数据全部 FOV，无需拆分；映射表已保存",
        }
    _write_mapping_file(folder, csv_text)
    try:
        result = _core().split_files(folder.name, folder, root=folder.parent,
                                     existing={}, min_coverage=0.0)
    except ValueError as exc:
        msg = str(exc)
        if "无需拆分" in msg:
            return {
                "ok": True, "mapping": True, "kind": "protein", "path": str(folder),
                "parent": folder.name, "dataset_id": str(folder),
                "mapping_file": MAPPING_FILE, "created": [], "skipped": [],
                "samples": [], "n_samples": 1, "note": msg,
            }
        try:
            (folder / MAPPING_FILE).unlink()
        except OSError:
            pass
        if "没有交集" in msg:
            raise _overlap_error(msg) from exc
        raise
    samples_out = [
        {"sample_id": x.get("sample_id"), "sample_key": x.get("sample_key", ""),
         "display_name": x.get("display_name") or x.get("sample_id"),
         "n_fov": x.get("n_fov"), "n_cells": x.get("n_cells", 0),
         "ffpe_id": x.get("ffpe_id", ""), "sample_position": x.get("sample_position", ""),
         "genotype": x.get("genotype", ""), "unassigned": bool(x.get("unassigned"))}
        for x in (result.get("samples") or [])
    ]
    if register:
        _register_created(folder, result)
        _clear_pending(folder)
        return {**result, "kind": "protein", "path": str(folder),
                "parent": folder.name, "dataset_id": str(folder),
                "mapping": True, "mapping_file": MAPPING_FILE,
                "samples": samples_out, "pending": False}
    pending_payload = {
        "parent": folder.name, "path": str(folder), "root": str(folder.parent),
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S", time.gmtime()),
        "sheet": digest,
        "result": {
            k: result.get(k) for k in
            ("samples", "created", "skipped", "n_fov_analyzed", "n_samples",
             "manual_mapping", "note")
        },
    }
    _write_pending(folder, pending_payload)
    return {
        "ok": True, "pending": True, "mapping": True, "kind": "protein",
        "path": str(folder), "parent": folder.name, "dataset_id": str(folder),
        "mapping_file": MAPPING_FILE,
        "created": list(result.get("created") or []),
        "skipped": list(result.get("skipped") or []),
        "samples": samples_out,
        "n_fov_analyzed": result.get("n_fov_analyzed"),
        "n_samples": result.get("n_samples"),
        "note": result.get("note") or "",
        "already_split": bool(result.get("skipped")),
    }


def _write_mapping_file(folder: Path, csv_text: str) -> None:
    text = (csv_text or "").lstrip("\ufeff")
    if not text.endswith("\n"):
        text += "\n"
    try:
        (folder / MAPPING_FILE).write_bytes(text.encode("utf-8"))
    except OSError as exc:
        raise ValueError(f"无法写入 FOV 映射文件：{exc}") from exc


def commit_pending_split(path: str | Path) -> dict[str, Any]:
    folder = _canon(path)
    pending = _read_pending(folder)
    if not pending:
        raise ValueError("没有待确认注册的拆分结果：请先导入 FOV 样本信息表并确认拆分")
    result = pending.get("result") or {}
    samples = list(result.get("samples") or [])
    if not samples:
        _clear_pending(folder)
        raise ValueError("待确认的拆分结果为空：请重新导入 FOV 样本信息表")
    from cosmx_platform.services import protein_jobs

    # Already registered? Report it rather than duplicating registry work.
    reg_keys, _tops = _registered_info()
    root = folder.parent
    created = [str(x) for x in (result.get("created") or [])]
    if created and all(protein_jobs._registry_key(str(root / sid)) in reg_keys
                       for sid in created):
        _clear_pending(folder)
        raise ValueError(
            f"该蛋白样本的子样本已注册（{', '.join(created)}），无需重复注册")
    conflicts = _child_name_conflicts(folder, samples)
    if conflicts:
        raise ValueError(
            f"以下样本名已注册，不能重复注册：{'、'.join(conflicts)}；"
            "请先移出已注册样本，或修改 FOV 样本信息表后重新拆分")
    registered = _register_created(folder, result)
    _clear_pending(folder)
    return {
        "ok": True, "kind": "protein", "path": str(folder), "parent": folder.name,
        "dataset_id": str(folder),
        "registered": len(registered), "children": registered,
        "child_paths": [str(root / sid) for sid in registered],
        "samples": [
            {"sample_id": x.get("sample_id"), "display_name": x.get("display_name"),
             "n_fov": x.get("n_fov"), "n_cells": x.get("n_cells", 0)}
            for x in samples
        ],
        "n_fov_analyzed": result.get("n_fov_analyzed"),
        "note": f"已注册 {len(registered)} 个蛋白子样本",
    }


def auto_split_if_needed(path: str | Path) -> dict[str, Any] | None:
    """Auto-split a scanned protein folder with a multi-sample FOVindexing.csv.

    Mirrors RNA's scan/register auto-split.  Returns the split result when new
    child directories were created+registered, else ``None``.  Errors are
    returned as ``{"ok": False, "error": ...}`` so scanning never aborts.
    """
    folder = _canon(path)
    try:
        if not folder.is_dir() or protein.read_subset(folder):
            return None
        if _read_pending(folder) or existing_children(folder):
            return None
        groups = _fov_index_groups(folder)
        if len(groups) < 2:
            return None
        info = _require_protein_folder(folder)
        if info.get("reason") != "ok":
            return None
        pv = _core().preview_files(folder, existing={})
        if int(pv.get("n_samples") or 0) < 2:
            return None
        # Reject display/name collisions with registered top-level samples before
        # creating child folders.  preview_files only exposes group keys; map
        # each through the shared naming rule.
        groups_meta = []
        for x in (pv.get("samples") or []):
            if x.get("unassigned"):
                continue
            groups_meta.append({"sample_id": x.get("sample_id") or "",
                                "display_name": x.get("sample_id") or ""})
        conflicts = _child_name_conflicts(folder, groups_meta)
        if conflicts:
            return {"ok": False, "path": str(folder),
                    "error": f"以下样本名已注册，不能重复注册：{'、'.join(conflicts)}"}
        result = _core().split_files(folder.name, folder, root=folder.parent,
                                     existing={}, min_coverage=0.0)
        if not result.get("created"):
            return None
        _register_created(folder, result)
        return {**result, "kind": "protein", "path": str(folder),
                "parent": folder.name, "units": "fov"}
    except ValueError as exc:
        msg = str(exc)
        if "无需拆分" in msg or "只识别到" in msg:
            return None
        return {"ok": False, "path": str(folder), "error": msg}
    except Exception as exc:  # noqa: BLE001 - scanning must not fail
        return {"ok": False, "path": str(folder),
                "error": f"{type(exc).__name__}: {exc}"}

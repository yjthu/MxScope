#!/usr/bin/env python3
"""Split a multi-sample CosMx export into per-FOV-sample derived folders.

Standalone (standard library only) so it runs both on the analysis server and,
through the platform service, on a local data root.  The platform registers the
returned samples in its SQLite registry; this script only touches files.

Layout created per sample under the parent folder's directory:

    <parent>__<sample key>/
        <metadata_file>          rows filtered to this sample's FOVs
        <fov_positions_file>     rows filtered
        FOVindexing.csv          rows filtered
        _fov_subset.json         FOV list + pointer to the parent exprMat

The expression matrix is never copied: readers resolve it through the manifest
and filter rows by the FOV subset.

CLI:
    python fov_split_remote.py --dir <folder> [--root <dir>] [--parent-id id]
        [--existing '{"key":"child_id"}'] [--min-coverage 0.9] [--preview]
Prints one JSON object on stdout.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

SPLIT_MANIFEST = "_fov_subset.json"


# ---------------------------------------------------------------- file helpers
def _is_manual_index(path: Path) -> bool:
    """用户上传的 FOV 样本信息表（FOVindexing_manual*.csv）优先于厂商索引。"""
    return path.name.lower().startswith("fovindexing_manual")


def _restrict_groups_to_data(groups: dict[str, dict[str, Any]], idx: dict[str, Any],
                              meta_fovs: set[str]) -> dict[str, dict[str, Any]]:
    """上传的 FOV 样本表：每个样本只保留与数据（metadata）有交集的 FOV。

    - 上传了但数据里没有的 FOV：忽略（不写进子样本索引/manifest/计数）；
    - 数据里有但上传表没提的 FOV：不生成 unassigned 样本、不参与分析；
    - 过滤后没有任何交集的样本整个丢弃。
    """
    fov_col = idx.get("fov_col")
    out: dict[str, dict[str, Any]] = {}
    for key, g in groups.items():
        keep = [f for f in g["fovs"] if f in meta_fovs]
        if not keep:
            continue
        keep_set = set(keep)
        rows = [r for r in (g.get("_rows") or [])
                if clean_fov(r.get(fov_col)) in keep_set]
        g = {**g, "fovs": keep, "_rows": rows, "n_fov": len(keep)}
        out[key] = g
    return out


def _find_file(folder: Path, token: str) -> Path | None:
    if not folder.is_dir():
        return None
    low = token.lower()
    csvs = [p for p in sorted(folder.iterdir()) if p.is_file()
            and (p.name.lower().endswith(".csv") or p.name.lower().endswith(".csv.gz"))]
    if low == "fovindexing.csv":
        # 平台导入的手工映射优先于厂商自带的 FOVindexing.csv
        manual = [p for p in csvs if p.name.lower().startswith("fovindexing_manual")]
        if manual:
            return manual[0]
        same = [p for p in csvs if p.name.lower().startswith("fovindexing")]
        return same[0] if same else None
    for p in csvs:
        if low in p.name.lower():
            return p
    return None


def _csv_files(folder: Path) -> list[Path]:
    if not folder.is_dir():
        return []
    return [p for p in sorted(folder.iterdir()) if p.is_file()
            and (p.name.lower().endswith(".csv") or p.name.lower().endswith(".csv.gz"))]


def _find_expr_file(folder: Path) -> Path | None:
    """Locate the expression matrix for both RNA and protein exports.

    RNA exports use ``*_exprMat_file.csv``; protein exports use either
    ``*_proteinExpr_file.csv`` or the same ``exprMat`` naming.  The platform
    only needs to build a manifest pointer, so accepting both tokens keeps one
    splitter for RNA and protein.
    """
    files = _csv_files(folder)
    for token in ("exprmat_file.csv", "proteinexpr"):
        for p in files:
            name = p.name.lower()
            if token in name and "metadata" not in name and "fov_positions" not in name:
                return p
    return None


def _find_meta_file(folder: Path) -> Path | None:
    p = _find_file(folder, "metadata_file.csv")
    if p is not None:
        return p
    for q in _csv_files(folder):
        name = q.name.lower()
        if "metadata" in name or "cellstats" in name:
            return q
    return None


def _open_text(p: Path):
    if p.name.lower().endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8-sig", errors="replace", newline="")
    return open(p, "rt", encoding="utf-8-sig", errors="replace", newline="")


def _open_out(p: Path):
    if p.name.lower().endswith(".gz"):
        return gzip.open(p, "wt", encoding="utf-8", newline="")
    return open(p, "wt", encoding="utf-8", newline="")


def _clean(v: Any) -> str:
    if v is None:
        return ""
    s = str(v).strip()
    if s.lower() in ("nan", "none", "na", "n/a", "null"):
        return ""
    if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
        s = s[:-2]
    return s


def clean_fov(v: Any) -> str:
    return _clean(v)


def _norm_header(s: Any) -> str:
    """Normalize a CSV header for matching: case, spaces, underscores, hyphens ignored."""
    return re.sub(r"[\s_\-]+", "", str(s).strip().lstrip("\ufeff")).lower()


def _header_map(header: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for c in header:
        k = str(c).strip().lstrip("\ufeff")
        out[k] = k
        out.setdefault(_norm_header(k), k)
    return out


FOV_COL_ALIASES = (
    "fov", "fov_id", "fov id", "fovid", "fov_number", "fov number",
    "fov_index", "fov index", "fovindex", "field_of_view", "field of view",
    "field_of_view_id", "fieldofview", "fieldofviewid",
    "fov编号", "fov 编号", "视野", "视野编号", "视野id", "视野 id",
    "fov索引", "fov索引号",
)
SAMPLE_NAME_COL_ALIASES = (
    "sample_id", "sampleid", "sample id", "sample", "sample_name", "sample name",
    "samplename", "subject", "subject_id", "subject id", "subjectid",
    "donor", "donor_id", "donor id", "donorid",
    "样本id", "样本 id", "样本编号", "样本", "样本名", "样本名称",
    "样品", "样品id", "样品编号", "样品名称",
)


def _find_col(fmap: dict[str, str], names: Iterable[str]) -> str | None:
    for n in names:
        k = _norm_header(n)
        if k in fmap:
            return fmap[k]
    return None


# ---------------------------------------------------------------- index model
def read_index_text(text: str) -> dict[str, Any]:
    """Parse an FOV index/mapping CSV held in memory (preview before writing)."""
    text = (text or "").lstrip("\ufeff")
    first = next((ln for ln in text.splitlines() if ln.strip()), "")
    # Same delimiter rule as the platform sheet parser: comma, else semicolon, else tab.
    delim = "," if "," in first else (";" if ";" in first else ("\t" if "\t" in first else ","))
    rdr = csv.DictReader(io.StringIO(text), delimiter=delim)
    header = [str(c).strip().lstrip("\ufeff") for c in (rdr.fieldnames or [])]
    rows = []
    for r in rdr:
        rows.append({str(k).strip().lstrip("\ufeff"): v for k, v in r.items()
                     if k is not None})
    fmap = _header_map(header)
    return {
        "header": header,
        "rows": rows,
        "fov_col": _find_col(fmap, FOV_COL_ALIASES),
        "pos_col": _find_col(fmap, ["Sample position", "sample_position",
                                    "Sample_Position", "position", "Position",
                                    "样本位置", "样本位点", "位置"]),
        "ffpe_col": _find_col(fmap, ["FFPE ID", "FFPE_ID", "FFPE",
                                     "Patient ID", "patient_id", "patient", "Patient",
                                     "FFPE编号", "FFPE 编号", "患者编号"]),
        "geno_col": _find_col(fmap, ["Genotype", "genotype", "Condition",
                                     "condition", "Group", "group",
                                     "基因型", "分组", "实验分组"]),
        "sample_col": _find_col(fmap, SAMPLE_NAME_COL_ALIASES),
    }


def read_index(path: Path) -> dict[str, Any]:
    with _open_text(path) as fh:
        return read_index_text(fh.read())


def group_index(idx: dict[str, Any]) -> dict[str, dict[str, Any]]:
    fov_col = idx.get("fov_col")
    if not fov_col:
        return {}
    if not any(idx.get(k) for k in ("pos_col", "ffpe_col", "geno_col", "sample_col")):
        return {}
    groups: dict[str, dict[str, Any]] = {}
    for r in idx["rows"]:
        fov = clean_fov(r.get(fov_col))
        if not fov:
            continue
        pos = _clean(r.get(idx["pos_col"])) if idx.get("pos_col") else ""
        ffpe = _clean(r.get(idx["ffpe_col"])) if idx.get("ffpe_col") else ""
        geno = _clean(r.get(idx["geno_col"])) if idx.get("geno_col") else ""
        explicit = _clean(r.get(idx["sample_col"])) if idx.get("sample_col") else ""
        if explicit:
            sid = explicit
        else:
            parts = [x for x in (ffpe, pos) if x]
            if parts:
                sid = ":".join(parts)
            elif geno:
                sid = geno
            else:
                continue
        g = groups.setdefault(sid, {
            "sample_id": sid, "ffpe_id": ffpe, "sample_position": pos,
            "genotype": geno, "fovs": [], "_rows": [], "named": bool(explicit),
        })
        if explicit:
            g["named"] = True
        if fov not in g["fovs"]:
            g["fovs"].append(fov)
            g["_rows"].append(r)
    for g in groups.values():
        g["n_fov"] = len(g["fovs"])
    return groups


def _norm_fov_series(series):
    import pandas as pd  # local import: preview only; split uses csv for memory

    return (series.astype(str).str.strip()
            .str.replace(r"\.0$", "", regex=True))


def _scan_metadata_fovs(meta_p: Path, index_fovs: set[str]) -> dict[str, Any]:
    """Read metadata FOV column once; return FOV set, unassigned count and coverage stats."""
    try:
        import pandas as pd

        fovs: set[str] = set()
        unassigned_cells = 0
        for ch in pd.read_csv(meta_p, chunksize=200_000, low_memory=False,
                              usecols=lambda c: c.strip().lstrip("\ufeff").lower() == "fov"):
            if ch.shape[1] == 0:
                continue
            vals = _norm_fov_series(ch.iloc[:, 0])
            fovs.update(vals.unique().tolist())
            unassigned_cells += int((~vals.isin(index_fovs)).sum())
    except Exception:  # noqa: BLE001 - unreadable metadata -> unknown coverage
        return {"known": False, "fovs": set(), "stats": {
            "n_fov_metadata": 0, "n_fov_indexed": len(index_fovs),
            "n_fov_unassigned": 0, "n_cells_unassigned": 0,
            "coverage": 1.0, "coverage_known": False}}
    if not fovs:
        return {"known": False, "fovs": set(), "stats": {
            "n_fov_metadata": 0, "n_fov_indexed": len(index_fovs),
            "n_fov_unassigned": 0, "n_cells_unassigned": 0,
            "coverage": 1.0, "coverage_known": False}}
    unassigned = fovs - index_fovs
    cov = len(fovs & index_fovs) / len(fovs)
    return {"known": True, "fovs": fovs, "stats": {
        "n_fov_metadata": len(fovs), "n_fov_indexed": len(fovs & index_fovs),
        "n_fov_unassigned": len(unassigned),
        "n_cells_unassigned": int(unassigned_cells),
        "coverage": round(float(cov), 4), "coverage_known": True}}


def _coverage_stats(meta_p: Path, index_fovs: set[str]) -> dict[str, Any]:
    return _scan_metadata_fovs(meta_p, index_fovs)["stats"]


def _fov_sort_key(f: str):
    s = str(f)
    try:
        return (0, float(s), s)
    except ValueError:
        return (1, 0.0, s)


def _fov_values(fovs: Iterable[str], limit: int = 80) -> list[str]:
    arr = sorted({str(x) for x in fovs if str(x) != ""}, key=_fov_sort_key)
    return arr[:limit]


def _fov_list_text(fovs: Iterable[str], limit: int = 40) -> str:
    arr = sorted({str(x) for x in fovs if str(x) != ""}, key=_fov_sort_key)
    shown = ", ".join(arr[:limit])
    if len(arr) > limit:
        shown += ", …"
    return shown


def _no_overlap_message(uploaded_fovs: Iterable[str], meta_fovs: Iterable[str]) -> str:
    up_set = {str(x) for x in uploaded_fovs if str(x) != ""}
    data_set = {str(x) for x in meta_fovs if str(x) != ""}
    up = _fov_list_text(up_set)
    dt = _fov_list_text(data_set)
    return (
        "上传的 FOV 样本信息表与数据中的 FOV 没有交集："
        f"上传表 FOV [{up}]（共 {len(up_set)} 个）；"
        f"数据 FOV [{dt}]（共 {len(data_set)} 个）。"
        "请检查 FOV 列取值是否与数据 metadata 的 FOV 编号一致"
    )


_WIN_RESERVED = {"CON", "PRN", "AUX", "NUL"} | {
    f"COM{i}" for i in range(1, 10)} | {f"LPT{i}" for i in range(1, 10)}


def _safe_key(key: str) -> str:
    """Turn a sample name into a safe folder/ID component.

    Keeps Unicode letters/digits (incl. CJK), ``_``, ``-`` and ``.``; every
    other character (``+``, parentheses, brackets, spaces, path separators,
    punctuation, ...) becomes ``-``; runs collapse and edges are trimmed.
    """
    s = str(key or "").strip()
    s = re.sub(r"[^\w.\-]+", "-", s, flags=re.UNICODE)
    s = re.sub(r"-{2,}", "-", s)
    s = s.replace("..", "-")
    s = s.strip("-._")
    if not s:
        s = "sample"
    if s.upper() in _WIN_RESERVED:
        s += "-sample"
    return s[:40]


def _derived_id(parent: str, key: str, taken: set[str]) -> str:
    base = f"{parent}__{_safe_key(key)}"
    if len(base) > 110:
        base = base[:95] + "__" + hashlib.sha1(key.encode("utf-8")).hexdigest()[:8]
    cand = base
    i = 2
    while cand in taken or len(cand) > 118:
        cand = f"{base[:110]}-{i}"
        i += 1
    return cand


_GENERIC_NAMES = {"sample", "unassigned", "unknown", "na", "n/a", "none"}


def _child_id(parent: str, key: str, g: dict[str, Any], taken: set[str]) -> str:
    """Name a child sample from the user's sample name when it is meaningful.

    A mapping column such as ``sample_id`` / ``sample`` gives real sample names,
    so the child takes that name (sanitised for a folder).  Without a meaningful
    name (e.g. only FFPE ID + Sample position, or Genotype) the previous
    ``<parent>__<key>`` rule is kept.  Conflicts fall back to the namespaced rule.
    """
    if g.get("named") and not g.get("_unassigned"):
        safe = _safe_key(key)
        low = safe.lower()
        if (safe and low not in _GENERIC_NAMES and len(safe) <= 110
                and not any(x.lower() == low for x in taken)):
            return safe
    return _derived_id(parent, key, taken)


def _child_display(key: str, g: dict[str, Any], sid: str, used: set[str]) -> str:
    """User-visible short name for a child sample.

    Named samples keep their sanitised source name even when the internal
    storage id had to be parent-prefixed to avoid clashing with another folder
    or another parent's child (same short name under different parents is
    allowed).  Unnamed groups and duplicate short names inside one split fall
    back to the unique internal id.
    """
    disp = sid
    if g.get("named") and not g.get("_unassigned"):
        safe = _safe_key(key)
        low = safe.lower()
        if (safe and low not in _GENERIC_NAMES and len(safe) <= 110
                and low not in used):
            disp = safe
    used.add(disp.lower())
    return disp


def _single_fov_summary(g: dict[str, Any]) -> dict[str, Any]:
    return {"n_samples": 1, "available": True, "n_fov": g["n_fov"],
            "samples": [{"sample_id": g["sample_id"], "ffpe_id": g["ffpe_id"],
                         "sample_position": g["sample_position"],
                         "genotype": g["genotype"], "n_fov": g["n_fov"]}]}


def _filter_csv_multi(src: Path, out_paths: dict[str, Path],
                      fov_to_group: dict[str, str],
                      fov_col_names=("fov",)) -> dict[str, int]:
    """Stream ``src`` once; write each row to the output of its FOV's group."""
    counts = {gid: 0 for gid in out_paths}
    handles = {gid: _open_out(p) for gid, p in out_paths.items()}
    writers = {gid: csv.writer(h) for gid, h in handles.items()}
    try:
        with _open_text(src) as fh:
            rdr = csv.reader(fh)
            try:
                header = next(rdr)
            except StopIteration:
                return counts
            fmap = _header_map([h for h in header])
            fov_col = _find_col(fmap, fov_col_names)
            if fov_col is None:
                for gid in out_paths:
                    writers[gid].writerow(header)
                return counts
            fi = header.index(fov_col)
            for gid in out_paths:
                writers[gid].writerow(header)
            for row in rdr:
                if not row or fi >= len(row):
                    continue
                gid = fov_to_group.get(clean_fov(row[fi]))
                if gid is not None:
                    writers[gid].writerow(row)
                    counts[gid] += 1
    finally:
        for h in handles.values():
            h.close()
    return counts


def _write_index_multi(header: list[str], groups: dict[str, dict[str, Any]],
                       out_paths: dict[str, Path]) -> None:
    for gid, p in out_paths.items():
        g = groups[gid]
        with _open_out(p) as fh:
            w = csv.writer(fh)
            if g.get("_unassigned"):
                w.writerow(["FOV", "sample_id"])
                for fov in g["fovs"]:
                    w.writerow([fov, "unassigned"])
                continue
            w.writerow(header)
            for r in g["_rows"]:
                w.writerow([r.get(c, "") for c in header])


# ---------------------------------------------------------------- public API
def _load_index_and_groups(folder: Path) -> tuple[Path, dict[str, Any], dict[str, dict[str, Any]]]:
    if (folder / SPLIT_MANIFEST).is_file():
        raise ValueError("这个目录本身已是拆分后的单样本目录，不能再拆")
    idx_path = _find_file(folder, "FOVindexing.csv")
    if idx_path is None:
        raise ValueError("目录里没有 FOVindexing.csv 或手工 FOV 映射，无法知道每个 FOV 属于哪个样本")
    idx = read_index(idx_path)
    if not idx.get("fov_col"):
        raise ValueError("FOVindexing.csv 没有 FOV 列")
    groups = group_index(idx)
    return idx_path, idx, groups


def preview_files(folder: Path, existing: dict[str, str] | None = None) -> dict[str, Any]:
    folder = Path(folder)
    existing = existing or {}
    idx_path = _find_file(folder, "FOVindexing.csv")
    if idx_path is None:
        return {"ok": True, "sample_id": folder.name, "path": str(folder), "n_samples": 0,
                "samples": [], "already_split": bool(existing),
                "note": "目录中没有 FOVindexing.csv"}
    idx = read_index(idx_path)
    groups = group_index(idx) if idx.get("fov_col") else {}
    meta_p = _find_file(folder, "metadata_file.csv")
    index_fovs = {f for g in groups.values() for f in g["fovs"]}
    scan = _scan_metadata_fovs(meta_p, index_fovs) if meta_p is not None else {
        "known": False, "fovs": set(), "stats": {}}
    meta_fovs = scan.get("fovs") or set()
    manual = _is_manual_index(idx_path)
    if meta_fovs:
        if manual:
            groups = _restrict_groups_to_data(groups, idx, meta_fovs)
        else:
            groups = {k: g for k, g in groups.items() if set(g["fovs"]) & meta_fovs}
    cov = scan.get("stats") or {}
    unassigned = ([] if manual
                  else (sorted(meta_fovs - index_fovs) if scan.get("known") else []))
    samples = [{"sample_id": g["sample_id"], "ffpe_id": g["ffpe_id"],
                "sample_position": g["sample_position"],
                "genotype": g["genotype"], "n_fov": g["n_fov"]}
               for g in groups.values()]
    if unassigned:
        samples.append({"sample_id": "unassigned", "ffpe_id": "",
                        "sample_position": "", "genotype": "",
                        "n_fov": len(unassigned), "unassigned": True})
    return {
        "ok": True,
        "sample_id": folder.name,
        "path": str(folder),
        "n_samples": len(samples),
        "already_split": bool(existing),
        "children": sorted(existing.values()),
        "samples": samples,
        "manual_mapping": manual,
        **cov,
    }


def preview_mapping_text(folder: Path, text: str, sample_id: str = "") -> dict[str, Any]:
    """Preview an uploaded FOV sample sheet against the data without writing anything.

    Returns sample/FOV counts of the overlap so the UI can ask the user to confirm
    before any mapping file is saved or child samples are registered.
    """
    folder = Path(folder)
    if (folder / SPLIT_MANIFEST).is_file():
        raise ValueError("这个目录本身已是拆分后的单样本目录，不能再拆")
    idx = read_index_text(text)
    if not idx.get("fov_col"):
        raise ValueError("FOV 映射表缺少 FOV 列")
    groups = group_index(idx)
    if not groups:
        raise ValueError("FOV 映射表没有可识别的样本来源")
    expr_p = _find_expr_file(folder)
    meta_p = _find_meta_file(folder)
    if expr_p is None:
        raise ValueError("原目录缺少表达矩阵文件（exprMat / proteinExpr），无法建立表达矩阵引用")
    if meta_p is None:
        raise ValueError("原目录缺少 metadata_file，无法按样本过滤细胞")
    index_fovs = {f for g in groups.values() for f in g["fovs"]}
    uploaded = set(index_fovs)
    scan = _scan_metadata_fovs(meta_p, index_fovs)
    meta_fovs = scan.get("fovs") or set()
    cov = scan.get("stats") or {}
    if meta_fovs:
        groups = _restrict_groups_to_data(groups, idx, meta_fovs)
    if not groups:
        return {
            "ok": False, "code": "no_fov_overlap",
            "message": _no_overlap_message(uploaded, meta_fovs),
            "uploaded_fovs": _fov_values(uploaded),
            "data_fovs": _fov_values(meta_fovs),
            "n_fov_uploaded": len(uploaded), "n_fov_data": len(meta_fovs),
        }
    # Predict the exact child sample IDs that split_files() will create, using
    # the same naming/sanitising/collision order (sample names are auto-cleaned:
    # '+', brackets, spaces etc -> '-'; collisions get the parent prefix).
    parent_id = str(sample_id or "").strip() or folder.name
    root = folder.parent
    taken: set[str] = set()
    try:
        if root.is_dir():
            taken = {p.name for p in root.iterdir() if p.is_dir()}
    except OSError:
        pass
    samples = []
    name_changes = []
    used_display: set[str] = set()
    for key, g in groups.items():
        cleaned = _safe_key(key)
        target = _child_id(parent_id, key, g, taken)
        taken.add(target)
        sanitized = cleaned != key
        if target != key:
            name_changes.append({"original": key, "registered": target,
                                 "sanitized": sanitized})
        samples.append({
            "sample_id": target, "source_name": key,
            "safe_name": cleaned, "sanitized": sanitized,
            "display_name": _child_display(key, g, target, used_display),
            "n_fov": int(g.get("n_fov") or len(g["fovs"])),
            "ffpe_id": g.get("ffpe_id", ""),
            "sample_position": g.get("sample_position", ""),
            "genotype": g.get("genotype", ""),
        })
    analyzed = sum(int(s["n_fov"]) for s in samples)
    analyzed_fovs = {f for g in groups.values() for f in g["fovs"]}
    will_split = (len(groups) >= 2
                  or (bool(meta_fovs) and len(groups) == 1
                      and set(analyzed_fovs) != set(meta_fovs)))
    id_cols = [c for c in (idx.get("sample_col"), idx.get("ffpe_col"),
                           idx.get("pos_col"), idx.get("geno_col")) if c]
    return {
        "ok": True,
        "n_samples": len(samples),
        "n_fov_analyzed": analyzed,
        "n_fov_uploaded": len(uploaded),
        "n_fov_data": len(meta_fovs),
        "n_fov_uploaded_not_in_data": len(uploaded - meta_fovs) if meta_fovs else 0,
        "n_fov_data_not_in_sheet": int(cov.get("n_fov_unassigned") or 0) if meta_fovs else 0,
        "n_cells_data_not_in_sheet": int(cov.get("n_cells_unassigned") or 0) if meta_fovs else 0,
        "samples": samples,
        "name_changes": name_changes,
        "fov_column": idx.get("fov_col") or "",
        "sample_column": idx.get("sample_col") or "",
        "identity_columns": id_cols,
        "will_split": will_split,
        "coverage": cov.get("coverage"),
        "coverage_known": bool(cov.get("coverage_known")),
        "uploaded_fovs": _fov_values(uploaded),
        "data_fovs": _fov_values(meta_fovs),
    }


def split_files(sample_id: str, folder: Path, root: Path | None = None,
                existing: dict[str, str] | None = None,
                min_coverage: float = 0.0) -> dict[str, Any]:
    """Create derived folders for each distinct FOV sample source.

    Clearly labelled FOVs are split per sample. FOVs whose source is not given
    by the index are grouped into one extra ``unassigned`` sample (instead of
    discarding them or blocking the split on a coverage threshold).  A folder
    with only one resulting group is not split.
    """
    folder = Path(folder)
    existing = existing or {}
    if not folder.is_dir():
        raise ValueError(f"数据目录不存在：{folder}")
    root = Path(root) if root is not None else folder.parent
    idx_path, idx, groups = _load_index_and_groups(folder)
    expr_p = _find_expr_file(folder)
    meta_p = _find_meta_file(folder)
    pos_p = _find_file(folder, "fov_positions_file.csv")
    if expr_p is None:
        raise ValueError("原目录缺少表达矩阵文件（exprMat / proteinExpr），无法建立表达矩阵引用")
    if meta_p is None:
        raise ValueError("原目录缺少 metadata_file，无法按样本过滤细胞")

    index_fovs = {f for g in groups.values() for f in g["fovs"]}
    scan = _scan_metadata_fovs(meta_p, index_fovs)
    meta_fovs = scan.get("fovs") or set()
    cov = scan.get("stats") or {}
    manual = _is_manual_index(idx_path)
    uploaded_fovs = {f for g in groups.values() for f in g["fovs"]}
    if meta_fovs:
        if manual:
            groups = _restrict_groups_to_data(groups, idx, meta_fovs)
        else:
            groups = {k: g for k, g in groups.items() if set(g["fovs"]) & meta_fovs}
    unassigned = ([] if manual
                  else (sorted(meta_fovs - index_fovs) if scan.get("known") else []))
    if manual and not groups:
        raise ValueError(_no_overlap_message(uploaded_fovs, meta_fovs))
    if unassigned:
        groups["unassigned"] = {
            "sample_id": "unassigned", "ffpe_id": "", "sample_position": "",
            "genotype": "", "fovs": unassigned, "_rows": [], "_unassigned": True,
            "named": False, "n_fov": len(unassigned),
        }
    if len(groups) < 2:
        # 上传表只有一个样本：若它覆盖数据里全部 FOV，父目录本身就是要的结果，
        # 无需拆分；若只覆盖一部分（与数据有 overlap 的真子集），仍要建子样本，
        # 否则勾选父目录分析会把数据里其余 FOV 也一起算进去。
        manual_subset = (manual and meta_fovs and len(groups) == 1
                         and set(next(iter(groups.values()))["fovs"]) != set(meta_fovs))
        if not manual_subset:
            raise ValueError(f"只识别到 {len(groups)} 个样本来源，无需拆分")

    taken = set(existing.values()) | {p.name for p in root.iterdir() if p.is_dir()}
    fov_to_new: dict[str, str] = {}
    created: list[str] = []
    skipped: list[str] = []
    meta_paths: dict[str, Path] = {}
    pos_paths: dict[str, Path] = {}
    idx_paths: dict[str, Path] = {}
    key_to_gid: dict[str, str] = {}
    gid_to_key: dict[str, str] = {}
    for key, g in groups.items():
        if key in existing:
            sid = existing[key]
            skipped.append(sid)
        else:
            sid = _child_id(sample_id, key, g, taken)
            taken.add(sid)
            d = root / sid
            d.mkdir(parents=True, exist_ok=False)
            created.append(sid)
            meta_paths[sid] = d / meta_p.name
            if pos_p is not None:
                pos_paths[sid] = d / pos_p.name
            idx_paths[sid] = d / idx_path.name
        key_to_gid[key] = sid
        gid_to_key[sid] = key
        for fov in g["fovs"]:
            fov_to_new[fov] = sid

    meta_counts: dict[str, int] = {}
    if created:
        meta_counts = _filter_csv_multi(meta_p, meta_paths, fov_to_new)
        if pos_p is not None:
            _filter_csv_multi(pos_p, pos_paths, fov_to_new, fov_col_names=("FOV", "fov"))
        _write_index_multi(idx["header"], {sid: groups[gid_to_key[sid]] for sid in created},
                           idx_paths)
        now = datetime.now(timezone.utc).isoformat()
        for sid in created:
            key = gid_to_key[sid]
            g = groups[key]
            d = root / sid
            manifest = {
                "version": 1,
                "parent_sample_id": sample_id,
                "parent_dir": str(folder),
                "exprmat_file": expr_p.name,
                "fovs": g["fovs"],
                "sample": {"sample_id": key, "ffpe_id": g["ffpe_id"],
                           "sample_position": g["sample_position"],
                           "genotype": g["genotype"], "n_fov": g["n_fov"],
                           **({"unassigned": True} if g.get("_unassigned") else {})},
                "created_at": now,
            }
            (d / SPLIT_MANIFEST).write_text(
                json.dumps(manifest, ensure_ascii=False, indent=1), encoding="utf-8")
            for extra in folder.iterdir():
                if extra.is_file() and extra.suffix.lower() in (".txt", ".md"):
                    try:
                        (d / extra.name).write_bytes(extra.read_bytes())
                    except OSError:
                        pass

    samples_out = []
    used_display: set[str] = set()
    for key, g in groups.items():
        sid = key_to_gid[key]
        samples_out.append({
            "sample_id": sid, "sample_key": key,
            "display_name": _child_display(key, g, sid, used_display),
            "n_fov": g["n_fov"],
            "n_cells": int(meta_counts.get(sid, 0)) if sid in created else 0,
            "ffpe_id": g["ffpe_id"], "sample_position": g["sample_position"],
            "genotype": g["genotype"], "is_new": sid in created,
            "unassigned": bool(g.get("_unassigned")),
        })
    n_fov_analyzed = sum(int(g["n_fov"]) for g in groups.values())
    if manual:
        note = (f"已按上传的 FOV 样本表拆分为 {len(groups)} 个样本，"
                f"仅分析数据中有交集的 {n_fov_analyzed} 个 FOV")
        n_data_not_in_sheet = int(cov.get("n_fov_unassigned") or 0)
        if n_data_not_in_sheet:
            note += f"（数据中另有 {n_data_not_in_sheet} 个 FOV 不在上传表内，已忽略）"
        if int(cov.get("n_cells_unassigned") or 0):
            note += f"，对应 {int(cov.get('n_cells_unassigned') or 0)} 个细胞不参与分析"
    else:
        note = f"已按 FOV 来源拆分为 {len(groups)} 个样本"
        if unassigned:
            note += f"（其中 unassigned 为未标注来源的 {len(unassigned)} 个 FOV）"
    note += "；表达矩阵未复制，拆分目录通过 _fov_subset.json 引用原 exprMat 并按 FOV 过滤细胞。"
    return {
        "ok": True,
        "parent": sample_id,
        "n_samples": len(groups),
        "created": created,
        "skipped": skipped,
        "samples": samples_out,
        "manual_mapping": manual,
        "n_fov_analyzed": n_fov_analyzed,
        **cov,
        "note": note,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--root", default="")
    ap.add_argument("--parent-id", default="")
    ap.add_argument("--existing", default="")
    ap.add_argument("--min-coverage", type=float, default=0.0)
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--mapping-file", default="")
    args = ap.parse_args(argv)
    folder = Path(args.dir).expanduser()
    try:
        existing = json.loads(args.existing) if args.existing else {}
        if not isinstance(existing, dict):
            raise ValueError("existing must be a JSON object")
    except ValueError as exc:
        print(json.dumps({"ok": False, "error": f"existing 参数无效：{exc}"},
                         ensure_ascii=False))
        return 2
    try:
        if args.preview:
            if args.mapping_file:
                out = preview_mapping_text(
                    folder, Path(args.mapping_file).read_text(encoding="utf-8-sig"),
                    sample_id=args.parent_id or folder.name)
            else:
                out = preview_files(folder, existing)
        else:
            parent_id = args.parent_id or folder.name
            root = Path(args.root).expanduser() if args.root else folder.parent
            out = split_files(parent_id, folder, root=root, existing=existing,
                              min_coverage=float(args.min_coverage))
    except ValueError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        return 3
    except Exception as exc:  # noqa: BLE001
        print(json.dumps({"ok": False, "error": f"{type(exc).__name__}: {exc}"},
                         ensure_ascii=False))
        return 4
    print(json.dumps(out, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

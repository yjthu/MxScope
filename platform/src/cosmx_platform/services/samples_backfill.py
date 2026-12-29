"""Write analysis facts back into the sample registry.

The sample registry stays a register of *samples*, not of runs: a finished run
never inserts a row. It only refreshes the fields the analysis actually
observed (cell counts, panel, organism, coordinate availability) so the data
page reflects what is really in each folder instead of scan-time guesses.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from cosmx_platform.config import get_settings
from cosmx_platform.config import run_dir as run_dir_path
from cosmx_platform.repositories.sqlite_repo import SqliteRepo


def _json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


def infer_panel(n_genes: int) -> str:
    """Map a detected gene count onto the known CosMx panel sizes."""
    if n_genes >= 18000:
        return "WTA"
    if n_genes >= 5000:
        return "6K"
    if n_genes >= 900:
        return "1K"
    return f"custom({n_genes})" if n_genes else ""


def backfill_samples(repo: SqliteRepo, rec, settings=None) -> int:
    """Refresh registry metadata for the samples used by one finished run.

    Returns the number of sample rows updated. Missing artifacts are tolerated:
    a partially failed run must not corrupt the registry.
    """
    s = settings or get_settings()
    run_dir = run_dir_path(rec.run_id, s)
    qc = _json(run_dir / "p1" / "qc_summary.json")
    prov = _json(run_dir / "p1" / "provenance.json")
    annot = _json(run_dir / "annot" / "annotation_summary.json")
    if not qc and not prov:
        return 0

    n_cells = qc.get("n_cells_kept") or (prov.get("qc") or {}).get("n_cells_kept") or 0
    n_genes = qc.get("n_genes") or 0
    panel = infer_panel(int(n_genes)) if n_genes else ""
    organism = str(annot.get("organism") or "")
    spatial_ok = int(qc.get("spatial_coords") or 0) > 0

    # 主样本跑的是整条主线（p1/qc 产物只属于它）；其他样本的可用细胞数只能
    # 来自整合模块的逐样本统计，不能把主样本的数直接套过去。
    integ = _json(run_dir / "integration" / "integration_summary.json")
    per_sample = (integ.get("per_sample") or {}) if integ.get("status") == "ok" else {}
    primary = rec.dataset_ids[0] if rec.dataset_ids else ""

    rows = {r["sample_id"]: r for r in repo.all_samples()}
    now = datetime.now(timezone.utc).isoformat()
    updated = 0
    for sid in rec.dataset_ids:
        row = rows.get(sid)
        if row is None:
            continue
        stat = per_sample.get(sid) or {}
        cells = int(stat.get("n_cells_kept") or 0)
        if sid == primary and n_cells:
            # 主样本走的是主线，p1 的 qc 才是它的口径；整合模块可能用
            # 更宽/更严的阈值，直接采信会让样本库与报告的数字对不上。
            cells = int(n_cells)
        data: dict[str, Any] = {
            "sample_id": sid,
            "has_expr": 1,
            "has_metadata": 1,
            "last_run_id": rec.run_id,
            "last_analyzed_at": now,
        }
        if cells:
            data["n_cells"] = cells
        if spatial_ok and sid == primary:
            # 空间坐标目前只验证过主样本；其他样本留空表示「未知」而非「无」
            data["has_positions"] = 1
        if panel and not row.get("panel"):
            data["panel"] = panel
        if organism and organism not in ("auto", "unknown") and not row.get("organism"):
            data["organism"] = organism
        if not row.get("source"):
            data["source"] = "analysis"
        repo.upsert_sample(data)
        updated += 1
    return updated

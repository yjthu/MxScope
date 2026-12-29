"""Resource-aware admission for queued analysis runs.

``max_parallel_runs`` is a user ceiling, not a promise that the host can
survive that many CosMx runs at once: two 190k-cell 6K runs on a 64 GB box
would swap or trigger the OOM killer. This module estimates each run's peak
memory (from registry cell counts, the vendor exprMat size, or the panel
fallback), then admits queued runs only while the summed estimate fits inside
a share of total and currently available memory, and inside the CPU budget.
Runs that do not fit stay ``QUEUED`` in FIFO order.

Estimates are deliberately conservative; ``worker`` still lets a single run
start on an idle machine even when the estimate exceeds the budget so a
conservative number can never deadlock the queue.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

GB = 1024 ** 3

# Peak memory assumptions (GB). 0.22 MB/cell at 6K matches the README guidance
# (50k cells -> ~12 GB, 190k cells -> ~43 GB) and already includes working
# copies used by PCA/neighbours/clustering.
BASE_GB = 1.5
CELL_GB = 0.00022
# Compressed exprMat (csv.gz) expands roughly 90x when loaded with working
# copies for a 6K panel; calibrated from the same 50k/190k reference points.
MATRIX_FACTOR = 90.0
# Fractions of host memory we allow platform runs to plan against. The rest is
# left for the OS, page cache, API/worker processes and peak jitter.
MEM_FRACTION = 0.75
AVAIL_FRACTION = 0.85
MIN_BUDGET_GB = 2.0


@dataclass(frozen=True)
class Demand:
    """Estimated peak footprint of one run."""

    mem_gb: float
    cpu_slots: int
    cells: int = 0
    source: str = "fallback"
    detail: str = ""


def _panel_factor(panel: str) -> float:
    """Relative memory factor against the 6K panel."""
    p = (panel or "").strip().lower()
    if not p:
        return 1.0
    if "wta" in p or "whole" in p or "18k" in p or "transcriptome" in p:
        return 3.0
    if "6k" in p or "6000" in p:
        return 1.0
    if "1k" in p or "1000" in p:
        return 0.3
    if "plex" in p:
        return 0.2
    m = re.search(r"(\d{3,6})", p)
    if m:
        return max(0.15, min(3.0, int(m.group(1)) / 6000))
    return 1.0


def _panel_default_gb(panel: str) -> float:
    """Conservative fallback when neither cells nor the matrix can be read.

    This is the main path in ``remote_mode`` (the vendor files live on the SSH
    host and are not visible locally), so it errs on the high side: a 6K default
    of 36 GB allows only one such task on 64 GB and two on 128 GB.
    """
    p = (panel or "").strip().lower()
    if not p:
        return 20.0
    if "wta" in p or "whole" in p or "18k" in p or "transcriptome" in p:
        return 48.0
    if "6k" in p or "6000" in p:
        return 36.0
    if "1k" in p or "1000" in p:
        return 8.0
    if "plex" in p:
        return 6.0
    m = re.search(r"(\d{3,6})", p)
    if m:
        genes = int(m.group(1))
        return max(4.0, min(48.0, 2.0 + genes * 0.005))
    return 20.0


def _expr_file(folder: Path) -> Path | None:
    """Find the vendor expression matrix for a local sample directory."""
    try:
        if not folder.is_dir():
            return None
        for p in sorted(folder.iterdir()):
            if not p.is_file():
                continue
            low = p.name.lower()
            if (("exprmat" in low or "proteinexpr" in low)
                    and (low.endswith(".csv") or low.endswith(".csv.gz"))):
                return p
        man = folder / "_fov_subset.json"
        if man.is_file():
            try:
                data = json.loads(man.read_text(encoding="utf-8")) or {}
            except (OSError, ValueError):
                data = {}
            pdir = Path(str(data.get("parent_dir") or ""))
            fname = str(data.get("exprmat_file") or "")
            if fname and (pdir / fname).is_file():
                return pdir / fname
            if pdir.is_dir():
                for p in sorted(pdir.iterdir()):
                    if not p.is_file():
                        continue
                    low = p.name.lower()
                    if (("exprmat" in low or "proteinexpr" in low)
                            and (low.endswith(".csv") or low.endswith(".csv.gz"))):
                        return p
    except OSError:
        return None
    return None


def _sample_cells(row: dict[str, Any]) -> int:
    """Registry cell count, falling back to the split manifest for FOV children."""
    try:
        n = int(row.get("n_cells") or 0)
    except (TypeError, ValueError):
        n = 0
    if n > 0:
        return n
    raw = row.get("fov_subset")
    if raw:
        try:
            n = int((json.loads(str(raw)) or {}).get("n_cells") or 0)
        except (TypeError, ValueError):
            n = 0
    return max(0, n)


def estimate_run_demand(rec: Any, samples_by_id: dict[str, dict[str, Any]]) -> Demand:
    """Estimate peak memory and CPU slots for one queued run."""
    ids = [str(x) for x in (getattr(rec, "dataset_ids", None) or []) if str(x)]
    rows = [(sid, samples_by_id.get(sid) or {"sample_id": sid}) for sid in ids]
    if not rows:
        rows = [("", {})]

    mem_gb = BASE_GB
    cells_total = 0
    sources: list[str] = []
    details: list[str] = []
    seen_expr: set[str] = set()
    for sid, row in rows:
        panel = str(row.get("panel") or "")
        factor = _panel_factor(panel)
        cells = _sample_cells(row)
        if cells > 0:
            cells_total += cells
            mem_gb += cells * CELL_GB * factor
            if "cells" not in sources:
                sources.append("cells")
            details.append(f"{sid or '?'} {cells:,} cells {panel or 'panel?'}".strip())
            continue
        root = str(row.get("data_root") or "")
        expr_p = _expr_file(Path(root) / sid) if (root and sid) else None
        if expr_p is not None:
            try:
                key = str(expr_p.resolve())
            except OSError:
                key = str(expr_p)
            if key in seen_expr:
                # 多个 FOV 子样本共用同一份父目录 exprMat：只估算一次
                details.append(f"{sid or '?'} shared exprMat")
                continue
            seen_expr.add(key)
            try:
                size_gb = expr_p.stat().st_size / GB
            except OSError:
                size_gb = 0.0
            if size_gb > 0:
                mem_gb += 2.0 + size_gb * MATRIX_FACTOR
                if "matrix" not in sources:
                    sources.append("matrix")
                details.append(f"{sid or '?'} exprMat {size_gb:.2f} GB")
                continue
        mem_gb += _panel_default_gb(panel)
        if "panel" not in sources:
            sources.append("panel")
        details.append(f"{sid or '?'} panel fallback {panel or 'unknown'}")

    mem_gb = round(max(2.0, min(128.0, mem_gb)), 1)
    cpu_slots = 2 if mem_gb >= 8.0 else 1
    return Demand(
        mem_gb=mem_gb,
        cpu_slots=cpu_slots,
        cells=cells_total,
        source="+".join(sources) if sources else "fallback",
        detail="; ".join(details)[:300],
    )


def can_start(demand: Demand, active: dict[str, Demand],
              hw: Any, max_parallel: int) -> tuple[bool, str]:
    """Whether one more run fits beside the active runs.

    Args:
        demand: Estimate for the candidate run.
        active: Estimates of currently executing runs keyed by run id.
        hw: ``resources.Hardware`` snapshot from the current poll.
        max_parallel: User-configured ``max_parallel_runs`` ceiling (1–8).

    Returns:
        ``(ok, reason)``; when ``ok`` is False, ``reason`` is a short
        human-readable explanation for the worker log.
    """
    if len(active) >= max(1, int(max_parallel)):
        return False, f"已达到并行上限 {max_parallel}"
    total = max(1.0, float(getattr(hw, "total_mem_gb", 8.0) or 8.0))
    avail = max(0.0, float(getattr(hw, "available_mem_gb", 0.0) or 0.0))
    cores = max(1, int(getattr(hw, "cpu_count", 1) or 1))
    used_mem = sum(float(d.mem_gb) for d in active.values())
    used_cpu = sum(int(d.cpu_slots) for d in active.values())
    budget = max(MIN_BUDGET_GB, total * MEM_FRACTION)
    if used_mem + demand.mem_gb > budget:
        return False, (
            f"内存预算不足：需约 {demand.mem_gb:.0f} GB，已预留 {used_mem:.0f} GB，"
            f"总预算 {budget:.0f} GB（总内存 {total:.0f} GB）")
    if demand.mem_gb > max(1.0, avail * AVAIL_FRACTION):
        return False, (
            f"当前空闲内存不足：需约 {demand.mem_gb:.0f} GB，"
            f"空闲 {avail:.0f} GB")
    if used_cpu + demand.cpu_slots > cores:
        return False, (
            f"CPU 槽位不足：需 {demand.cpu_slots}，已用 {used_cpu}，共 {cores} 核")
    return True, ""


def hardware() -> Any:
    """Snapshot host memory/CPU, degrading to a conservative 8 GB host."""
    try:
        from cosmx_platform.services.resources import detect
        return detect()
    except Exception:  # noqa: BLE001 - scheduling must never break the worker
        from types import SimpleNamespace
        return SimpleNamespace(total_mem_gb=8.0, available_mem_gb=6.0, cpu_count=2)

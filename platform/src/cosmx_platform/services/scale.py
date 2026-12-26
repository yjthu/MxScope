"""Scale estimation and guards for large samples / large panels.

Dense float32 memory is cells x genes x 4 bytes. CosMx data is sparse, so the
real footprint is roughly density x that. We estimate both and refuse runs that
would exceed the configured ceiling without downsampling.
"""
from __future__ import annotations

from dataclasses import dataclass

from cosmx_platform.schemas.analysis import ResourceConfig

BYTES_F32 = 4


@dataclass
class ScaleEstimate:
    cells: int
    genes: int
    dense_gb: float
    sparse_gb: float
    exceeds_limit: bool
    action: str
    message: str


def _resolve_limit(cfg: ResourceConfig, genes: int, density: float) -> tuple[int, str]:
    """Resolve the cell ceiling: explicit value, or auto-detected from memory."""
    if cfg.max_cells_full > 0:
        return cfg.max_cells_full, "configured"
    from cosmx_platform.services.resources import detect, safe_max_cells
    hw = detect()
    limit = safe_max_cells(hw, genes=genes, density=density)
    return limit, f"auto({hw.profile}, {hw.available_mem_gb}GB avail)"


def estimate(cells: int, genes: int, density: float = 0.05,
             cfg: ResourceConfig | None = None) -> ScaleEstimate:
    """Estimate memory footprint and decide whether downsampling is required.

    Args:
        cells: Number of cells.
        genes: Number of genes in the panel.
        density: Fraction of non-zero entries; CosMx is usually under 0.1.
        cfg: Resource configuration; defaults are used when omitted.

    Returns:
        A ScaleEstimate with the recommended action.
    """
    cfg = cfg or ResourceConfig()
    limit, source = _resolve_limit(cfg, genes, density)
    dense_gb = cells * genes * BYTES_F32 / 1e9
    sparse_gb = dense_gb * max(min(density, 1.0), 0.0) * 1.6  # CSR index overhead

    if cells <= limit:
        return ScaleEstimate(cells, genes, round(dense_gb, 2), round(sparse_gb, 2),
                             False, "full",
                             f"{cells:,} cells x {genes:,} genes; dense {dense_gb:.1f} GB, "
                             f"sparse {sparse_gb:.1f} GB; run on full data")

    if not cfg.downsample_if_over:
        return ScaleEstimate(cells, genes, round(dense_gb, 2), round(sparse_gb, 2),
                             True, "reject",
                             f"{cells:,} cells exceeds limit {limit:,} ({source}) "
                             f"and downsampling is disabled")

    target = limit
    return ScaleEstimate(cells, genes, round(dense_gb, 2), round(sparse_gb, 2),
                         True, "downsample",
                         f"{cells:,} cells exceeds limit; stratified downsample to {target:,} "
                         f"for clustering/UMAP, composition still uses full counts")

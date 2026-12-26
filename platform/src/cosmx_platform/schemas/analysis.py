"""Analysis configuration schemas.

All stage parameters are validated here so that a dialog patch can never push
an invalid value into the execution layer.
"""
from __future__ import annotations

from enum import Enum
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field, field_validator, model_validator


class Purpose(str, Enum):
    COMPOSITION = "composition"
    DIFFERENTIAL = "differential"


class OutputFormat(str, Enum):
    HTML = "html"
    HTML_ZIP = "html+zip"


class IntegrationConfig(BaseModel):
    """Multi-sample integration settings.

    Integration is opt-in and must name the samples explicitly. This prevents
    silently merging samples the user did not intend to compare.
    """

    enabled: bool = False
    dataset_ids: list[str] = Field(default_factory=list)
    method: str = "harmony"
    batch_key: str = "chip_id"
    sample_key: str = "sample_id"
    cross_chip_only: bool = True
    reference_sample: str = ""
    sample_weights: dict[str, float] = Field(default_factory=dict)
    harmony_theta: float = Field(default=2.0, gt=0)
    max_cells_per_sample: int = Field(default=100000, gt=0)
    allow_cross_platform: bool = False
    # 逐样本 QC 与联合聚类参数：必须显式声明，否则 Pydantic 会在校验时丢掉
    # 这些键，脚本只能用自己的默认值（平台改阈值将静默失效）
    resolution: float = Field(default=0.8, gt=0)
    n_pcs: int = Field(default=30, gt=0)
    min_counts: int = Field(default=100, ge=0)
    min_genes: int = Field(default=20, ge=0)
    max_pct_ctrl: float = Field(default=5.0, ge=0)
    n_hvg: int = Field(default=2000, gt=0, description="高变基因数，受面板基因总数上限约束")

    @model_validator(mode="after")
    def _check_samples(self) -> "IntegrationConfig":
        if self.enabled and len(self.dataset_ids) < 2:
            raise ValueError("integration.enabled requires at least 2 dataset_ids")
        return self


class SegmentationConfig(BaseModel):
    """Optional segmentation stage.

    Default mode is 'provided': cells are already segmented in source data,
    so the pipeline starts at QC and no re-segmentation is performed.
    """

    mode: str = "provided"
    model: str = "cyto3"
    diameter_um: float = Field(default=20.0, gt=0)
    flow_threshold: float = Field(default=0.4, ge=0)
    cellprob_threshold: float = 0.0
    min_area_um2: float = Field(default=50.0, gt=0)
    max_area_um2: float = Field(default=1500.0, gt=0)
    compare_with_provided: bool = True

    @field_validator("mode")
    @classmethod
    def _mode(cls, v: str) -> str:
        if v not in ("provided", "verify", "rerun"):
            raise ValueError("segmentation.mode must be provided/verify/rerun")
        return v

    @model_validator(mode="after")
    def _area_order(self) -> "SegmentationConfig":
        if self.min_area_um2 >= self.max_area_um2:
            raise ValueError("min_area_um2 must be < max_area_um2")
        return self


class ResourceConfig(BaseModel):
    """Scale guards, so a large panel cannot silently exhaust memory."""

    max_cells_full: int = Field(default=0, ge=0, description="0 = auto-detect from memory")
    downsample_if_over: bool = True
    auto_tune: bool = True
    read_chunk_rows: int = Field(default=200_000, gt=0)
    sparse_threshold: float = Field(default=0.3, gt=0, le=1)
    umap_max_cells: int = Field(default=300_000, gt=0)
    figure_dpi: int = Field(default=140, ge=72, le=300)
    cache_h5ad: bool = True


class AnalysisConfig(BaseModel):
    """Top-level configuration for one analysis run."""

    purpose: Purpose = Purpose.COMPOSITION
    confirm_mode: str = "interactive"
    dataset_ids: list[str] = Field(default_factory=list, description="Samples to analyze")

    @field_validator("confirm_mode")
    @classmethod
    def _confirm_mode(cls, v: str) -> str:
        if v not in ("interactive", "auto"):
            raise ValueError("confirm_mode must be interactive or auto")
        return v
    random_seed: int = Field(default=0, ge=0)
    output_format: OutputFormat = OutputFormat.HTML
    language: str = "zh"
    theme: str = "light"

    ingest: dict[str, Any] = Field(default_factory=dict)
    reader: dict[str, Any] = Field(default_factory=dict)
    integration: IntegrationConfig = Field(default_factory=IntegrationConfig)
    segmentation: SegmentationConfig = Field(default_factory=SegmentationConfig)
    resources: ResourceConfig = Field(default_factory=ResourceConfig)
    qc: dict[str, Any] = Field(default_factory=dict)
    cluster: dict[str, Any] = Field(default_factory=dict)
    annotate: dict[str, Any] = Field(default_factory=dict)
    transfer: dict[str, Any] = Field(default_factory=dict)
    adjudicate: dict[str, Any] = Field(default_factory=dict)
    stability: dict[str, Any] = Field(default_factory=dict)
    evaluate: dict[str, Any] = Field(default_factory=dict)
    spatial_neighborhood: dict[str, Any] = Field(default_factory=dict)
    report: dict[str, Any] = Field(default_factory=dict)

    @field_validator("language")
    @classmethod
    def _language(cls, v: str) -> str:
        if v not in ("zh", "en"):
            raise ValueError("language must be zh or en")
        return v

    @model_validator(mode="after")
    def _check_grids(self) -> "AnalysisConfig":
        st = self.stability
        if not st.get("enabled", True):
            return self
        # min_counts_grid / resolution_grid 留空 = 按工作点派生（stages.stability_grids）：
        # 网格必须以报告实际使用的参数为中心（v2）。n_pcs_grid 没有派生规则，仍不允许空值。
        if "n_pcs_grid" in st and not st["n_pcs_grid"]:
            raise ValueError("stability.n_pcs_grid must not be empty when enabled")
        for key in ("min_counts_grid", "resolution_grid"):
            v = st.get(key)
            if v is not None and not isinstance(v, list):
                raise ValueError(f"stability.{key} must be a list")
        return self


class StageResult(BaseModel):
    """Result of a single pipeline stage."""

    stage: str
    status: str
    started_at: str | None = None
    finished_at: str | None = None
    duration_sec: float | None = None
    artifacts: list[str] = Field(default_factory=list)
    message: str = ""
    params_snapshot: dict[str, Any] = Field(default_factory=dict)


class Artifact(BaseModel):
    """A file produced by a stage."""

    name: str
    path: str
    kind: str
    size_bytes: int = 0
    sha256: str = ""


class RunRecord(BaseModel):
    """A run revision persisted in SQLite."""

    run_id: str
    revision: int
    parent_revision: int | None = None
    dataset_ids: list[str] = Field(default_factory=list)
    config: AnalysisConfig
    status: str
    current_stage: str = ""
    created_at: str
    updated_at: str
    error: str = ""

"""Sample registry and integration batch validation.

The key rule: correct by chip_id (technical batch), preserve sample_id
(biological unit). Treating each sample as a batch destroys real biology when
several samples come from the same chip.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from cosmx_platform.config import get_settings
from cosmx_platform.schemas.analysis import IntegrationConfig


@dataclass
class SampleInfo:
    sample_id: str
    chip_id: str
    tissue: str = ""
    organism: str = ""
    segmentation_mode: str = "provided"
    segmentation_source: str = ""

    @classmethod
    def from_dict(cls, key: str, d: dict[str, Any]) -> "SampleInfo":
        seg = d.get("segmentation") or {}
        return cls(
            sample_id=str(d.get("sample_id", key)),
            chip_id=str(d.get("chip_id", "")),
            tissue=str(d.get("tissue", "")),
            organism=str(d.get("organism", "")),
            segmentation_mode=str(seg.get("mode", "provided")),
            segmentation_source=str(seg.get("source", "")),
        )


def load_samples(path: Path | None = None) -> dict[str, SampleInfo]:
    """Read config/sources.yaml into a registry keyed by dataset id."""
    p = path or get_settings().config_dir / "sources.yaml"
    if not p.exists():
        return {}
    raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    return {k: SampleInfo.from_dict(k, v) for k, v in (raw.get("samples") or {}).items()}


def validate_integration(ids: list[str], cfg: IntegrationConfig,
                         registry: dict[str, SampleInfo] | None = None) -> dict[str, Any]:
    """Validate a multi-sample integration request.

    Args:
        ids: Dataset IDs to integrate.
        cfg: Integration configuration.
        registry: Optional preloaded sample registry.

    Returns:
        A plan with chip groups and warnings.

    Raises:
        ValueError: If the request is invalid.
    """
    if not cfg.enabled:
        return {"enabled": False}
    if len(ids) < 2:
        raise ValueError("integration requires at least 2 dataset_ids")
    reg = registry if registry is not None else load_samples()
    # The UI offers "chip_id" (technical batch) and "sample" (biological unit);
    # the legacy script accepts "chip"/"chip_id"/"sample". Treat them as one.
    by_sample = str(cfg.batch_key) in ("sample", "sample_id")
    infos: list[SampleInfo] = []
    for i in ids:
        if i not in reg:
            if not by_sample:
                raise ValueError(f"sample '{i}' missing from sources.yaml; declare chip_id")
            infos.append(SampleInfo(sample_id=i, chip_id=i))
        else:
            infos.append(reg[i])

    # Cross-species integration is never valid.
    organisms = {x.organism for x in infos if x.organism}
    if len(organisms) > 1:
        raise ValueError(f"cross-species integration not supported: {sorted(organisms)}")

    # chip_id is the technical batch used for correction.
    chips = [x.chip_id for x in infos]
    batch = [x.sample_id for x in infos] if by_sample else chips
    unique_chips = sorted(set(chips))
    warnings: list[str] = []
    if not by_sample and cfg.cross_chip_only and len(unique_chips) == 1:
        # The legacy script silently falls back to sample when every sample sits
        # on one chip, so say it out loud instead of claiming chip correction.
        warnings.append("所选样本同属一个芯片，按芯片校正没有可校正的批次；实际会退回按样本校正")
    tissues = {x.tissue for x in infos if x.tissue}
    if len(unique_chips) == 1 and len(tissues) > 1:
        warnings.append("same chip but different tissues: reduce correction strength to avoid "
                        "removing biological differences")

    groups: dict[str, list[str]] = {}
    for chip, info in zip(batch, infos):
        groups.setdefault(str(chip), []).append(info.sample_id)
    return {"enabled": True, "batch_key": cfg.batch_key, "sample_key": cfg.sample_key,
            "chip_groups": groups, "n_chips": len(unique_chips),
            "warnings": warnings, "samples": [x.__dict__ for x in infos]}

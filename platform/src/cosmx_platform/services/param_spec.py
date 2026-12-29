"""Validation of dialog ``set_param`` patches.

Why this module exists: a language model can invent parameter paths
(``transfer.reference_model`` instead of ``transfer.model``) or propose
out-of-range values (``qc.min_counts = -5``).  Before v1.0.0 the dialog tool
only checked that the path was *safe* (no ``..``, no leading slash) and the
patch engine wrote any nested key, so an invented key was silently stored,
ignored by the scripts, and reported as "accepted".  The same validator is now
used both when a patch is registered (``agent_tools.tool_propose_change``) and
when it is applied (``services.patch._build``), so a patch that bypasses the
dialog tool cannot smuggle an unknown parameter or an invalid value into a
revision either.

The allowed paths are the keys of ``config/base.yaml`` (plus the fields of
``IntegrationConfig``/``SegmentationConfig``/``ResourceConfig``), which is the
same configuration surface the parameter panel edits.
"""
from __future__ import annotations

import copy
import difflib
from typing import Any

# ---------------------------------------------------------------- schema
# rule kinds:
#   int(min, max) / pos_int / num(min, max) / pos_num / bool / str /
#   nonempty_str / enum(set) / list / numlist / dict / num_or_numlist /
#   str_or_bool / any
TOP: dict[str, tuple] = {
    "purpose": ("enum", {"composition", "differential"}),
    "confirm_mode": ("enum", {"interactive", "auto"}),
    "language": ("enum", {"zh", "en"}),
    "theme": ("str",),
    "output_format": ("enum", {"html", "html+zip"}),
    "random_seed": ("int", 0, None),
}

SECTION_KEYS: dict[str, dict[str, tuple]] = {
    "qc": {
        "mode": ("enum", {"auto", "fixed"}),
        "min_counts": ("int", 0, None),
        "min_genes": ("int", 0, None),
        "max_pct_ctrl": ("num", 0, 100),
        # 计数阈值在脚本里是 argparse int；用 num 会被转成 110.0，CLI 直接报错
        "low_threshold": ("int", 0, None),
        "neg_frac_cut": ("num", 0, 1),
        "area_frac_cut": ("num", 0, 1),
        "amb_frac_cut": ("num", 0, 1),
        "min_platform_samples": ("int", 0, None),
        "exclude_fovs": ("list",),
    },
    "cluster": {
        "normalization_target": ("pos_num",),
        "n_hvg": ("int", 0, None),
        "n_pcs": ("pos_int",),
        "n_neighbors": ("pos_int",),
        "resolution": ("pos_num",),
        "leiden_flavor": ("str",),
        "n_iterations": ("pos_int",),
    },
    "annotate": {
        "organism": ("str",),
        "tissue": ("str",),
        "frozen_types": ("list",),
        "marker_set": ("str",),
        "markers": ("str",),
        "markers_mode": ("enum", {"merge", "replace"}),
        "expect_lineages": ("list",),
        # 近邻数 k 在脚本里是 int（0 = 关闭），与 param_schema 的 type: int 一致
        "spatial_smooth": ("int", 0, None),
        "smooth_min_share": ("num", 0, 1),
        "min_marker_expr": ("num", 0, None),
        "min_markers": ("int", 0, None),
        "min_margin": ("num", 0, None),
        "margin_sweep": ("str",),
        "single_subtype_z": ("num", 0, None),
        "min_marker_detect": ("num", 0, 1),
        "min_contrast": ("num", 0, None),
        "state_markers": ("list",),
    },
    "transfer": {
        "enabled": ("bool",),
        "model": ("nonempty_str",),
        "multi_model": ("str_or_bool",),
        "max_models": ("int", 0, None),
        "on_no_match": ("enum", {"skip", "compartment"}),
        "model_by_tissue": ("dict",),
        "model_by_organism": ("dict",),
    },
    "adjudicate": {
        "method": ("enum", {"dual", "marker_only"}),
        "strong_margin": ("num", 0, None),
        "min_margin": ("num", 0, None),
        "min_transfer_share": ("num", 0, 1),
        "type_whitelist": ("list",),
    },
    "stability": {
        "enabled": ("bool",),
        "rule": ("enum", {"v1", "v2"}),
        "min_counts_grid": ("numlist",),
        "resolution_grid": ("numlist",),
        "n_pcs_grid": ("numlist",),
        "low_cut_pp": ("num", 0, None),
        "high_cut_pp": ("num", 0, None),
        "max_cells": ("int", 0, None),
    },
    "evaluate": {
        "coverage_block_below": ("num", 0, 1),
        "platform": ("str",),
        "baselines_file": ("str",),
        "min_baseline_samples": ("int", 0, None),
    },
    "spatial_neighborhood": {
        "enabled": ("bool",),
        "radius_um": ("num_or_numlist",),
        "min_cells_per_fov": ("pos_int",),
        "n_perm": ("int", 0, None),
        "spatial_weight": ("str",),
        "niche_method": ("str",),
        "sample_key": ("str",),
        "confidence_filter": ("str",),
    },
    "integration": {
        "enabled": ("bool",),
        "dataset_ids": ("list",),
        "method": ("enum", {"harmony", "combat", "pca"}),
        "batch_key": ("str",),
        "sample_key": ("str",),
        "cross_chip_only": ("bool",),
        "reference_sample": ("str",),
        "sample_weights": ("dict",),
        "harmony_theta": ("pos_num",),
        "max_cells_per_sample": ("pos_int",),
        "allow_cross_platform": ("bool",),
        "resolution": ("pos_num",),
        "n_pcs": ("pos_int",),
        "min_counts": ("int", 0, None),
        "min_genes": ("int", 0, None),
        "max_pct_ctrl": ("num", 0, 100),
        "n_hvg": ("int", 0, None),
    },
    "segmentation": {
        "mode": ("enum", {"provided", "verify", "rerun"}),
        "model": ("str",),
        "diameter_um": ("pos_num",),
        "flow_threshold": ("num", 0, 1),
        "cellprob_threshold": ("num", None, None),
        "min_area_um2": ("pos_num",),
        "max_area_um2": ("pos_num",),
        "compare_with_provided": ("bool",),
    },
    "reader": {
        "strict_coords": ("bool",),
        "auto_convention": ("bool",),
        "coverage_warn_below": ("num", 0, 1),
        "chunk_rows": ("pos_int",),
    },
    "report": {
        "language": ("enum", {"zh", "en"}),
        "theme": ("str",),
        "sections": ("list",),
        "figures": ("list",),
        "embed_images": ("bool",),
        "pdf": ("bool",),
    },
    "resources": {
        "max_cells_full": ("int", 0, None),
        "downsample_if_over": ("bool",),
        "auto_tune": ("bool",),
        "read_chunk_rows": ("pos_int",),
        "sparse_threshold": ("num", 0, 1),
        "umap_max_cells": ("pos_int",),
        "figure_dpi": ("int", 72, 300),
        "cache_h5ad": ("bool",),
    },
    "ingest": {
        "source_type": ("str",),
        "record_id": ("str",),
        "file_patterns": ("list",),
        "expected_total_bytes": ("int", 0, None),
        "organism": ("str",),
        "tissue": ("str",),
    },
}

ALL_PATHS = sorted(list(TOP) + [f"{s}.{k}" for s, keys in SECTION_KEYS.items() for k in keys])
_COMMON = ["cluster.resolution", "qc.min_counts", "cluster.n_hvg", "transfer.model",
           "annotate.min_margin", "spatial_neighborhood.radius_um"]


def _is_number(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _as_int(path: str, v: Any) -> int:
    if isinstance(v, bool):
        raise ValueError(f"{path} 需要整数，收到布尔值")
    if isinstance(v, int):
        return v
    if isinstance(v, float) and v.is_integer():
        return int(v)
    if isinstance(v, str):
        s = v.strip()
        try:
            return int(s)
        except ValueError:
            pass
        try:
            f = float(s)
            if f.is_integer():
                return int(f)
        except ValueError:
            pass
    raise ValueError(f"{path} 需要整数，收到 {v!r}")


def _as_num(path: str, v: Any) -> float:
    if isinstance(v, bool):
        raise ValueError(f"{path} 需要数值，收到布尔值")
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, str):
        try:
            return float(v.strip())
        except ValueError:
            pass
    raise ValueError(f"{path} 需要数值，收到 {v!r}")


def _num_or_int(path: str, v: Any) -> int | float:
    """Number from a grid/radius list: keep integers when the value is integral.

    Stability grids are compared and joined as strings (``min_counts_grid``
    becomes ``--min-counts 50,100,130``), so a form string ``"50"`` must stay
    ``50`` instead of turning into ``50.0``.
    """
    x = _as_num(path, v)
    return int(x) if x.is_integer() else x


def _check_range(path: str, x: float, lo, hi) -> None:
    if lo is not None and x < lo:
        raise ValueError(f"{path} 不能小于 {lo}（收到 {x:g}）")
    if hi is not None and x > hi:
        raise ValueError(f"{path} 不能大于 {hi}（收到 {x:g}）")


def _coerce(path: str, value: Any, rule: tuple) -> Any:
    kind = rule[0]
    if kind == "any":
        if value is None:
            raise ValueError(f"{path} 不能为空")
        return value
    if kind in ("int", "pos_int"):
        x = _as_int(path, value)
        if kind == "pos_int":
            if x < 1:
                raise ValueError(f"{path} 必须是正整数（收到 {x}）")
        else:
            _check_range(path, x, rule[1], rule[2])
        return x
    if kind in ("num", "pos_num"):
        x = _as_num(path, value)
        if kind == "pos_num":
            if x <= 0:
                raise ValueError(f"{path} 必须大于 0（收到 {x:g}）")
        else:
            _check_range(path, x, rule[1], rule[2])
        return x
    if kind == "bool":
        if isinstance(value, bool):
            return value
        if isinstance(value, (int, float)) and value in (0, 1):
            return bool(value)
        if isinstance(value, str) and value.strip().lower() in ("true", "false", "1", "0", "yes", "no"):
            return value.strip().lower() in ("true", "1", "yes")
        raise ValueError(f"{path} 需要布尔值（true/false），收到 {value!r}")
    if kind == "enum":
        allowed = rule[1]
        v = str(value).strip()
        if v in allowed:
            return v
        if v.lower() in {str(a).lower() for a in allowed}:
            return next(a for a in allowed if str(a).lower() == v.lower())
        raise ValueError(f"{path} 只能是 {'/'.join(sorted(map(str, allowed)))}，收到 {value!r}")
    if kind == "str":
        if not isinstance(value, str):
            raise ValueError(f"{path} 需要字符串，收到 {value!r}")
        return value
    if kind == "nonempty_str":
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{path} 需要非空字符串，收到 {value!r}")
        return value.strip()
    if kind == "str_or_bool":
        if isinstance(value, bool) or isinstance(value, str):
            return value
        raise ValueError(f"{path} 需要字符串或布尔值，收到 {value!r}")
    if kind == "list":
        if isinstance(value, (list, tuple)):
            return list(value)
        if isinstance(value, str):
            return [x.strip() for x in value.split(",") if x.strip()]
        raise ValueError(f"{path} 需要列表，收到 {value!r}")
    if kind == "numlist":
        if isinstance(value, (list, tuple)):
            return [_num_or_int(path, x) for x in value]
        if isinstance(value, str):
            if not value.strip():
                return []
            return [_num_or_int(path, x) for x in value.split(",") if x.strip()]
        raise ValueError(f"{path} 需要数值列表（如 [50, 100, 130]），收到 {value!r}")
    if kind == "dict":
        if not isinstance(value, dict):
            raise ValueError(f"{path} 需要对象/字典，收到 {value!r}")
        return value
    if kind == "num_or_numlist":
        if isinstance(value, (list, tuple)):
            vals = [_num_or_int(path, x) for x in value]
            if any(x <= 0 for x in vals):
                raise ValueError(f"{path} 的半径必须大于 0")
            return vals
        if isinstance(value, str) and "," in value:
            vals = [_num_or_int(path, x) for x in value.split(",") if x.strip()]
            if any(x <= 0 for x in vals):
                raise ValueError(f"{path} 的半径必须大于 0")
            return vals
        x = _num_or_int(path, value)
        if x <= 0:
            raise ValueError(f"{path} 的半径必须大于 0（收到 {x:g}）")
        return x
    raise ValueError(f"{path} 的校验规则未知：{kind}")


def _unknown(path: str, hint_key: str | None = None) -> ValueError:
    pool = [p for p in ALL_PATHS if hint_key and p.startswith(hint_key + ".")] if hint_key else ALL_PATHS
    close = difflib.get_close_matches(path, pool or ALL_PATHS, n=3, cutoff=0.45)
    examples = ", ".join(close) if close else ", ".join(_COMMON)
    return ValueError(f"未知参数路径：{path}（不存在这个配置键）；可用参数示例：{examples}")


def validate_param(path: str, value: Any) -> Any:
    """Validate a ``set_param`` path/value pair and return the normalized value.

    Raises:
        ValueError: unknown path (with nearest valid suggestions) or invalid
            type/range.
    """
    p = str(path or "").strip()
    if not p:
        raise ValueError("set_param 必须给 path")
    if ".." in p or p.startswith("/"):
        raise ValueError("unsafe parameter path")
    if "." in p:
        section, key = p.split(".", 1)
        if "." in key:
            raise ValueError(f"参数路径只支持两级（段.键）：{p}")
        rules = SECTION_KEYS.get(section)
        if rules is None:
            raise _unknown(p)
        if key not in rules:
            raise _unknown(p, section)
        return _coerce(p, value, rules[key])
    if p not in TOP:
        raise _unknown(p)
    return _coerce(p, value, TOP[p])


def normalize_config(cfg: dict[str, Any]) -> dict[str, Any]:
    """Coerce a submitted form config into typed values.

    The web form renders every multi-value parameter (stability grids, sample
    lists, ``spatial_neighborhood.radius_um`` ...) as a comma-separated text
    input, so the JSON posted to ``/runs`` contains strings such as
    ``"50,90,130"``.  ``AnalysisConfig`` requires ``min_counts_grid`` and
    ``resolution_grid`` to be lists, which used to make every submission from
    the workbench fail with "stability.min_counts_grid must be a list".  This
    function applies the same path/type rules as dialog patches to a whole
    configuration before validation.

    Blank strings (and ``None``) are treated as "not set" and removed, so the
    caller can merge the submitted form over the base defaults: a cleared
    optional field falls back to the default instead of failing validation.
    Unknown keys are left untouched (they are ignored by the schema anyway).
    """
    out = copy.deepcopy(cfg or {})
    for key in list(out):
        if key not in TOP:
            continue
        v = out[key]
        rule = TOP[key]
        if v is None:
            out.pop(key, None)
            continue
        # A plain text field may legitimately be an empty string; drop blanks
        # only where the schema would reject them or where blank means unset.
        if rule[0] == "str" and isinstance(v, str):
            continue
        if isinstance(v, str) and not v.strip():
            out.pop(key, None)
            continue
        out[key] = _coerce(key, v, rule)
    for section, rules in SECTION_KEYS.items():
        sec = out.get(section)
        if not isinstance(sec, dict):
            continue
        for key in list(sec):
            if key not in rules:
                continue
            v = sec[key]
            rule = rules[key]
            if v is None:
                sec.pop(key, None)
                continue
            if rule[0] == "str" and isinstance(v, str):
                continue
            if isinstance(v, str) and not v.strip():
                sec.pop(key, None)
                continue
            sec[key] = _coerce(f"{section}.{key}", v, rule)
    return out

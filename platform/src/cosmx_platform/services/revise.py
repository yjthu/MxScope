"""Revise an existing run.

A revision is a new run bound to the same ``run_id``: it inherits every
artifact already on disk and re-executes only the stages affected by the
configuration change. This is what the UI's「修订」button submits.

Why not just re-run everything: on a CosMx sample the read/cluster steps take
tens of minutes, and the artifacts of untouched stages are still valid. The
only thing a config change invalidates is the *downstream* of the stage that
reads that config section — so the revision starts there.
"""
from __future__ import annotations

import copy
from typing import Any

from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.analysis import AnalysisConfig, RunRecord
from cosmx_platform.services.param_spec import normalize_config
from cosmx_platform.services.stages import STAGE_LABELS, STAGE_ORDER

# 配置段 → 读取它的最早阶段。
# 一个段变了，从这一阶段起（含）都要重算；更早的产物仍可用。
# 未登记的段按 ingest 处理：宁可多跑，也不要拿旧产物配新参数。
SECTION_STAGE: dict[str, str] = {
    "dataset_ids": "ingest",
    "ingest": "ingest",
    "reader": "reader",
    "segmentation": "segmentation",
    "qc": "qc",
    "cluster": "cluster",
    "annotate": "annotate",
    "transfer": "transfer",
    "adjudicate": "adjudicate",
    "integration": "integration",
    "stability": "stability",
    "evaluate": "evaluate",
    "spatial_neighborhood": "spatial_neighborhood",
    # 下面这些不影响分析本身，只决定报告怎么写
    "purpose": "evaluate",
    "report": "report",
    "confirm_mode": "report",
    "language": "report",
    "output_format": "report",
    "theme": "report",
    # 计算资源（线程/内存）只影响怎么跑，不影响跑出什么；按 report 处理，
    # 免得改个线程数就从 ingest 重来一遍。
    "resources": "report",
    # 随机种子只写进报告，不影响任何计算：以前映射到 ingest，改一个
    # 不参与计算的字段会让整条流水线从数据接入重跑一遍。
    "random_seed": "report",
}


def _diff(old: Any, new: Any, path: str = "") -> list[dict[str, Any]]:
    """Flatten the difference between two config dicts into dotted paths."""
    out: list[dict[str, Any]] = []
    if isinstance(old, dict) and isinstance(new, dict):
        for key in sorted(set(old) | set(new)):
            sub = f"{path}.{key}" if path else key
            if key not in old:
                out.append({"path": sub, "old": None, "new": new[key]})
            elif key not in new:
                out.append({"path": sub, "old": old[key], "new": None})
            else:
                out.extend(_diff(old[key], new[key], sub))
    elif old != new:
        out.append({"path": path, "old": old, "new": new})
    return out


def diff_config(old: dict[str, Any], new: dict[str, Any]) -> list[dict[str, Any]]:
    """字段级差异，只保留真正变了的值。

    ``confirm_mode``/``language`` 这类每次提交都会带上的字段，如果值没变就
    不应出现在差异里——否则「什么都没改」也会被算成一次变更。
    """
    changes = _diff(old, new)
    # 浮点存储精度：0.8 vs 0.8000000000000001 不该算改动
    clean: list[dict[str, Any]] = []
    for c in changes:
        old_v, new_v = c["old"], c["new"]
        if isinstance(old_v, float) and isinstance(new_v, float):
            if abs(old_v - new_v) < 1e-9:
                continue
        clean.append(c)
    return clean


def infer_anchor(changes: list[dict[str, Any]],
                 integrated: bool = False) -> str:
    """最早受影响的阶段。没有任何变更时退化为 report（只重出报告）。

    ``integrated=True``（配置里开了整合）时 cluster 阶段不存在：聚类参数改了
    也没有独立聚类可重跑，等价于从 integration 起重算联合分群。
    """
    if not changes:
        return "report"
    best = len(STAGE_ORDER)
    for c in changes:
        top = str(c["path"]).split(".")[0]
        stage = SECTION_STAGE.get(top, "ingest")
        if integrated and stage == "cluster":
            stage = "integration"
        best = min(best, STAGE_ORDER.index(stage))
    return STAGE_ORDER[best]


def plan_from(anchor: str, cfg: AnalysisConfig | None = None) -> dict[str, Any]:
    """从 anchor 起的执行计划：要跑什么、复用磁盘上的什么。

    传了 ``cfg`` 就按实际启用情况过滤：整合模式下 cluster 不存在、没开整合时
    integration 不存在——计划里列出不存在的阶段，用户会以为它们被跳过了。
    """
    if anchor not in STAGE_ORDER:
        raise ValueError(f"未知阶段：{anchor}")

    _MUTEX = {"cluster", "integration", "spatial_neighborhood", "stability"}

    def _active(name: str) -> bool:
        # 只过滤「互斥/默认不跑」的那几个；segmentation=provided 这类只是没启用
        # 分段步骤，产物沿用原样，仍算被继承的上游阶段
        if name == "report" or cfg is None or name not in _MUTEX:
            return True
        from cosmx_platform.services.stages import STAGES
        return STAGES[name].enabled(cfg)

    i = STAGE_ORDER.index(anchor)
    return {
        "rerun_from": anchor,
        "rerun_from_label": STAGE_LABELS.get(anchor, anchor),
        "stages": [n for n in STAGE_ORDER[i:] if _active(n)],
        "reused": [n for n in STAGE_ORDER[:i] if _active(n)],
    }


def merge_config(base: dict[str, Any], patch: dict[str, Any]) -> dict[str, Any]:
    """把表单里出现的字段覆盖到旧配置上，未出现的字段原样保留。

    「修订」只改用户动过的项；直接拿表单值当完整配置会把 ``annotate.markers``、
    ``adjudicate.method`` 这类没暴露在参数面板上的设置悄悄清成默认值。
    """
    out = copy.deepcopy(base)
    for key, value in (patch or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = merge_config(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def _current(repo: SqliteRepo, run_id: str) -> RunRecord:
    rec = repo.get_run(run_id)
    if not rec:
        raise ValueError("run not found")
    if rec.status in ("RUNNING", "QUEUED", "REPORTING"):
        raise ValueError("任务正在运行或排队，等它结束再修订")
    return rec


def preview_revision(repo: SqliteRepo, run_id: str,
                     form_cfg: dict[str, Any]) -> dict[str, Any]:
    """算「如果现在提交，会改什么、从哪一步开始跑」。

    放在后端算而不是前端：阶段映射必须和 worker 实际读配置的方式一致，
    两边各写一套迟早会对不上。
    """
    rec = _current(repo, run_id)
    base = rec.config.model_dump(mode="json")
    merged = merge_config(base, normalize_config(form_cfg or {}))
    changes = diff_config(base, merged)
    _integrated = bool((merged.get("integration") or {}).get("enabled"))
    anchor = infer_anchor(changes, integrated=_integrated)
    plan = plan_from(anchor, AnalysisConfig(**merged))
    return {
        "run_id": run_id,
        "from_revision": rec.revision,
        "new_revision": rec.revision + 1,
        "changes": changes,
        "n_changes": len(changes),
        **plan,
    }


def create_revision(repo: SqliteRepo, run_id: str, form_cfg: dict[str, Any],
                    rerun_from: str = "", note: str = "") -> dict[str, Any]:
    """创建一个只重跑受影响阶段的 revision。

    Args:
        repo: Task repository.
        run_id: Existing run to revise.
        form_cfg: Partial config from the parameter form (merged onto the
            current revision's snapshot).
        rerun_from: Optional override of the inferred anchor.
        note: Audit note stored in the event log.

    Returns:
        ``{run_id, revision, rerun_from, stages}``.

    Raises:
        ValueError: If the run is busy or the stage name is invalid.
    """
    rec = _current(repo, run_id)
    base = rec.config.model_dump(mode="json")
    # The form submits comma-separated strings for grid/list parameters; normalize
    # them before diffing so unchanged grids are not reported as changes and the
    # merged configuration validates.
    merged = merge_config(base, normalize_config(form_cfg or {}))
    changes = diff_config(base, merged)
    _integrated = bool((merged.get("integration") or {}).get("enabled"))
    anchor = ((rerun_from or "").strip()
              or infer_anchor(changes, integrated=_integrated))
    # 整合模式下没有 cluster 阶段：前端若传了 cluster 起点，改从 integration 起
    if _integrated and anchor == "cluster":
        anchor = "integration"
    if anchor not in STAGE_ORDER:
        raise ValueError(
            f"重跑起点不合法：{anchor}。可用阶段：{'/'.join(STAGE_ORDER)}")

    cfg = AnalysisConfig(**merged)
    new = repo.create_run(
        run_id, cfg.dataset_ids or list(rec.dataset_ids),
        cfg.model_dump(mode="json"))
    _plan = plan_from(anchor, cfg)
    idx = STAGE_ORDER.index(anchor)
    if idx > 0:
        # worker 用「上一阶段:approved」判断从哪一步续跑。必须取**实际会跑**的
        # 上一个阶段：整合前移后 STAGE_ORDER 里 cluster 的前一个是 integration，
        # 但没开整合时 integration 根本不跑，写它会让 worker 从错误的位置续跑。
        prev = (_plan["reused"][-1] if _plan["reused"] else STAGE_ORDER[0])
        repo.update_status(
            run_id, new.revision, "QUEUED", f"{prev}:approved",
            message=note or f"修订：从 {anchor} 阶段重跑，"
                            f"复用 {len(_plan['reused'])} 个上游阶段产物")
    record = {
        "run_id": run_id,
        "revision": new.revision,
        "from_revision": rec.revision,
        "rerun_from": anchor,
        "rerun_from_label": STAGE_LABELS.get(anchor, anchor),
        "stages": _plan["stages"],
        "reused": _plan["reused"],
        "changes": changes,
    }
    repo.record_dialog(
        run_id, new.revision, note or f"revise from {anchor}",
        [{"intent": "revise", "rerun_from": anchor, "changes": changes}],
        True, "applied")
    return record

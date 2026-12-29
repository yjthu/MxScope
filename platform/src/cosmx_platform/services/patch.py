"""Dialog patch engine.

A patch creates a new revision. It never mutates an existing run, so every
result remains reproducible from its own params snapshot.
"""
from __future__ import annotations

import copy
from typing import Any

from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.analysis import RunRecord
from cosmx_platform.schemas.dialog import IntentType, PatchBatch


def _set_path(data: dict[str, Any], path: str, value: Any) -> None:
    parts = path.split(".")
    cur = data
    for p in parts[:-1]:
        if p not in cur or not isinstance(cur[p], dict):
            cur[p] = {}
        cur = cur[p]
    cur[parts[-1]] = value


def _build(current: RunRecord,
           batch: PatchBatch) -> tuple[dict[str, Any], str]:
    """应用补丁后的完整配置，以及用户显式指定的重跑起点。

    抽成纯函数是为了让「预览」和「真正应用」共用同一段合并逻辑——两处各写
    一遍迟早会出现「弹窗说改 A、实际改了 B」。

    Returns:
        ``(config_dict, rerun_anchor)``；``rerun_anchor`` 为空表示由调用方推断。
    """
    data = copy.deepcopy(current.config.model_dump(mode="json"))
    rerun_anchor = ""
    from cosmx_platform.services.param_spec import validate_param
    for p in batch.patches:
        if p.intent == IntentType.SET_PARAM:
            if not p.path:
                raise ValueError("set_param requires path")
            # 应用端也要校验：补丁可以绕过对话工具直接走 API。未知名或非法取值
            # 若被写进 qc/transfer 这类自由字典，会被脚本静默忽略或直接生效。
            value = validate_param(p.path, p.value)
            _set_path(data, p.path, value)
        elif p.intent == IntentType.SET_PURPOSE:
            if p.value not in ("composition", "differential"):
                raise ValueError("purpose must be composition or differential")
            data["purpose"] = p.value
        elif p.intent == IntentType.RERUN_FROM:
            # 应用端再校验一次：补丁也可能直接走 API 进来，不经过对话工具。
            from cosmx_platform.services.stages import STAGE_ORDER

            anchor = str(p.value)
            if anchor not in STAGE_ORDER:
                raise ValueError(
                    f"重跑起点不合法：{anchor}。可用阶段：{'/'.join(STAGE_ORDER)}")
            rerun_anchor = anchor
        elif p.intent == IntentType.ADD_FIGURE:
            figs = data.setdefault("report", {}).setdefault("figures", [])
            if p.value not in figs:
                figs.append(p.value)
        elif p.intent == IntentType.SET_PANEL:
            data.setdefault("annotate", {})["marker_set"] = p.value
        elif p.intent == IntentType.EXCLUDE_FOVS:
            qc = data.setdefault("qc", {})
            qc["exclude_fovs"] = sorted(set(qc.get("exclude_fovs", [])) | {p.value})
        elif p.intent == IntentType.EXPORT:
            if p.value not in ("html", "html+zip"):
                raise ValueError("export must be html or html+zip; "
                                 "to only regenerate the report use rerun_from=report")
            data["output_format"] = p.value
        elif p.intent == IntentType.TOGGLE_SPATIAL:
            data.setdefault("spatial_neighborhood", {})["enabled"] = bool(p.value)
        elif p.intent == IntentType.SET_SAMPLES:
            ids = p.value if isinstance(p.value, list) else str(p.value).split(",")
            ids = [x.strip() for x in ids if str(x).strip()]
            if len(ids) < 2:
                raise ValueError("at least 2 samples required")
            data["dataset_ids"] = ids
            data.setdefault("integration", {})["dataset_ids"] = ids
        elif p.intent == IntentType.TOGGLE_INTEGRATION:
            data.setdefault("integration", {})["enabled"] = bool(p.value)
            if data["integration"]["enabled"] and len(data.get("dataset_ids", [])) < 2:
                raise ValueError("integration requires at least 2 dataset_ids")
        elif p.intent == IntentType.SET_INTEGRATION_METHOD:
            # 只允许远程 cosmx_integration.py 真实实现的方法；bbknn/scvi
            # 在该脚本里没有分支，放行只会得到一次失败的任务。
            if p.value not in ("harmony", "combat", "pca"):
                raise ValueError("integration method must be harmony/combat/pca")
            data.setdefault("integration", {})["method"] = p.value
        elif p.intent == IntentType.SET_SEGMENTATION_MODE:
            # rerun 需要原始图像，本数据源没有，脚本会直接返回 IMAGE_REQUIRED
            if p.value not in ("provided", "verify"):
                raise ValueError("segmentation mode must be provided or verify")
            data.setdefault("segmentation", {})["mode"] = p.value
        elif p.intent == IntentType.SET_CONFIRM_MODE:
            if p.value not in ("interactive", "auto"):
                raise ValueError("confirm_mode must be interactive or auto")
            data["confirm_mode"] = p.value
    return data, rerun_anchor


def preview_patches(repo: SqliteRepo, run_id: str,
                    batch: PatchBatch) -> dict[str, Any]:
    """算「这批补丁会改什么、从哪一阶段重跑」，不落库。

    和 ``revise.preview_revision`` 返回同一套字段，前端可以用同一个弹窗渲染：
    无论是「修订」还是「对话里确认改动」，用户看到的信息结构应当一致。
    """
    from cosmx_platform.services.revise import (
        diff_config, infer_anchor, plan_from)

    current = repo.get_run(run_id)
    if not current:
        raise ValueError("run not found")
    if current.status in ("RUNNING", "QUEUED", "REPORTING"):
        raise ValueError("cannot patch a running or queued run")

    base = current.config.model_dump(mode="json")
    data, explicit = _build(current, batch)
    changes = diff_config(base, data)
    anchor = explicit or infer_anchor(changes)
    return {
        "run_id": run_id,
        "from_revision": current.revision,
        "new_revision": current.revision + 1,
        "changes": changes,
        "n_changes": len(changes),
        "explicit_anchor": bool(explicit),
        **plan_from(anchor),
    }


def apply_patches(repo: SqliteRepo, run_id: str, batch: PatchBatch) -> RunRecord:
    """Validate and apply a patch batch, returning the new run revision.

    Args:
        repo: Task repository.
        run_id: Target run identifier.
        batch: Patches to apply atomically.

    Returns:
        The newly created RunRecord.

    Raises:
        ValueError: If the run does not exist or a patch is invalid.
    """
    current = repo.get_run(run_id)
    if not current:
        raise ValueError("run not found")
    if current.status in ("RUNNING", "QUEUED"):
        raise ValueError("cannot patch a running or queued run")

    data, rerun_anchor = _build(current, batch)
    from cosmx_platform.schemas.analysis import AnalysisConfig
    cfg = AnalysisConfig(**data)
    new = repo.create_run(run_id, cfg.dataset_ids or current.dataset_ids,
                          cfg.model_dump(mode="json"))
    # 对话没指定起点时按「哪一段配置变了」推断，与「修订」按钮同一套规则：
    # 加一张图就该只重出报告，而不是把读取和聚类再跑一遍。
    from cosmx_platform.services.revise import diff_config, infer_anchor
    if not rerun_anchor:
        rerun_anchor = infer_anchor(
            diff_config(current.config.model_dump(mode="json"), data))
    if rerun_anchor:
        # The worker resumes at the stage after the last "*:approved" marker.
        # Mark the predecessor of the requested anchor so execution restarts
        # exactly at that stage (ingest restarts from the very beginning).
        from cosmx_platform.services.stages import STAGE_ORDER
        if rerun_anchor in STAGE_ORDER and STAGE_ORDER.index(rerun_anchor) > 0:
            prev = STAGE_ORDER[STAGE_ORDER.index(rerun_anchor) - 1]
            repo.update_status(run_id, new.revision, "QUEUED", prev + ":approved")
    repo.record_dialog(run_id, new.revision, batch.note or "dialog patch",
                       [p.model_dump() for p in batch.patches], True, "applied")
    return new

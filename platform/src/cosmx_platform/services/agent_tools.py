"""Tool registry exposed to the dialog model.

These are the platform's own capabilities, described in the JSON-Schema shape
that OpenAI-compatible ``tools`` expects. Every tool is read-only except
``propose_change``, which does not execute anything: it only records a
validated IntentPatch for the user to confirm. That keeps the model on a short
leash — it can look and suggest, never mutate a run on its own.

An MCP client can be added later as one more entry in ``TOOLS`` without
touching the dialog layer: same name/args/execute contract.
"""
from __future__ import annotations

import json
from typing import Any, Callable

from cosmx_platform.config import db_path, get_settings
from cosmx_platform.config import run_dir
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.dialog import IntentPatch


def _settings():
    return get_settings()


def _repo():
    s = _settings()
    return SqliteRepo(db_path(s)), s


def _json(data: Any, limit: int = 3000) -> str:
    """Compact JSON for the model, shrunk so one tool cannot flood context.

    直接按字符 cutoff 会把 JSON 截成非法串（``json.loads`` 在调用方会炸），
    所以超长时改成「结构化收缩」：先截长字符串、再截长列表、再少留几个键，
    直到装得下——保证返回的永远是能解析的 JSON。
    """
    text = json.dumps(data, ensure_ascii=False, default=str)
    if len(text) <= limit:
        return text

    def cut(o: Any, keep: int, depth: int = 0) -> Any:
        if depth > 4:
            return "…"
        if isinstance(o, str):
            return o if len(o) <= keep else o[:keep] + "…"
        if isinstance(o, list):
            return [cut(v, keep, depth + 1) for v in o[:12]]
        if isinstance(o, dict):
            return {k: cut(v, keep, depth + 1)
                    for k, v in list(o.items())[:24]}
        return o

    for keep in (500, 260, 160, 100, 60, 30):
        t = json.dumps(cut(data, keep), ensure_ascii=False, default=str)
        if len(t) <= limit:
            return t
    return json.dumps({"truncated": True, "note": "结果过大，请缩小查询范围"},
                      ensure_ascii=False)


def tool_list_samples() -> str:
    """Registered samples with the facts the dialog needs to pick one."""
    repo, _ = _repo()
    rows = [{"sample_id": r.get("sample_id"), "chip_id": r.get("chip_id"),
             "tissue": r.get("tissue"), "panel": r.get("panel"),
             "n_cells": r.get("n_cells"), "has_positions": r.get("has_positions"),
             "last_run_id": r.get("last_run_id")}
            for r in repo.all_samples()]
    return _json({"n": len(rows), "samples": rows})


def tool_list_datasets() -> str:
    """Datasets that can actually be analysed (files present)."""
    from cosmx_platform.services.catalog import list_datasets
    rows = list_datasets()
    keep = [{"id": d.get("id"), "chip_id": d.get("chip_id"),
             "tissue": d.get("tissue"), "panel": d.get("panel"),
             "has_expr": d.get("has_expr"), "has_positions": d.get("has_positions"),
             "n_cells": d.get("n_cells")}
            for d in rows]
    return _json({"n": len(keep), "datasets": keep})


def tool_run_status(run_id: str) -> str:
    """Status of one run: stage, revision, error tail and current key params."""
    repo, _ = _repo()
    rec = repo.get_run(run_id)
    if rec is None:
        return _json({"error": f"任务 {run_id} 不存在"})
    cfg = rec.config.model_dump(mode="json")
    params = {
        "qc.min_counts": (cfg.get("qc") or {}).get("min_counts"),
        "qc.min_genes": (cfg.get("qc") or {}).get("min_genes"),
        "qc.max_pct_ctrl": (cfg.get("qc") or {}).get("max_pct_ctrl"),
        "cluster.resolution": (cfg.get("cluster") or {}).get("resolution"),
        "cluster.n_hvg": (cfg.get("cluster") or {}).get("n_hvg"),
        "cluster.n_pcs": (cfg.get("cluster") or {}).get("n_pcs"),
        "annotate.min_margin": (cfg.get("annotate") or {}).get("min_margin"),
        "transfer.enabled": (cfg.get("transfer") or {}).get("enabled"),
        "transfer.model": (cfg.get("transfer") or {}).get("model"),
        "integration.method": (cfg.get("integration") or {}).get("method"),
        "spatial_neighborhood.enabled": (cfg.get("spatial_neighborhood") or {}).get("enabled"),
        "stability.enabled": (cfg.get("stability") or {}).get("enabled"),
    }
    return _json({"run_id": run_id, "revision": rec.revision,
                  "status": rec.status, "current_stage": rec.current_stage,
                  "purpose": rec.config.purpose.value,
                  "confirm_mode": rec.config.confirm_mode,
                  "dataset_ids": rec.dataset_ids,
                  "params": params,
                  "error": (rec.error or "")[-600:]})


def tool_run_metrics(run_id: str) -> str:
    """Key numbers from the stage summaries of one run."""
    _, s = _settings(), _settings()
    root = run_dir(run_id, s)
    if not root.exists():
        return _json({"error": f"任务目录不存在：{run_id}"})

    def _load(rel: str) -> dict[str, Any]:
        p = root / rel
        if not p.exists():
            return {}
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            return d if isinstance(d, dict) else {}
        except (OSError, json.JSONDecodeError):
            return {}

    qc = _load("p1/qc_summary.json")
    annot = _load("annot/annotation_summary.json")
    integ = _load("integration/integration_summary.json")
    spat = _load("spatial/spatial_summary.json")
    ev = _load("evaluation/evaluation.json")
    out: dict[str, Any] = {"run_id": run_id}
    if qc:
        out["qc"] = {"raw": qc.get("n_cells_raw"), "kept": qc.get("n_cells_kept"),
                     "median_counts": qc.get("median_counts_raw"),
                     "median_pct_ctrl": qc.get("median_pct_ctrl"),
                     "thresholds": qc.get("thresholds")}
    if annot:
        out["annotation"] = {"n_cells": annot.get("n_cells"),
                             "counts": annot.get("counts"),
                             "not_assayable": annot.get("not_assayable_types")}
    if integ and integ.get("status") == "ok":
        out["integration"] = {"method": integ.get("method"),
                              "n_cells": integ.get("n_cells"),
                              "n_clusters": integ.get("n_clusters"),
                              "asw_before": integ.get("batch_asw_before"),
                              "asw_after": integ.get("batch_asw_after"),
                              "mixing_entropy": integ.get("mixing_entropy")}
    if spat and spat.get("status") == "ok":
        out["spatial"] = {"n_cells": spat.get("n_cells"), "n_fov": spat.get("n_fov_used"),
                          "radius_um": spat.get("radius_um"),
                          "n_lineages": spat.get("n_lineages"),
                          "top_enriched": (spat.get("top_enriched") or [])[:3]}
    if ev:
        out["diagnosis"] = {"verdict": ev.get("overall_verdict"),
                            "reasons": ev.get("reasons")}
    return _json(out, limit=4000)


def _stability_v2_view(container: dict[str, Any]) -> dict[str, Any] | None:
    """从一份评估 JSON 里摘出稳定性 v2 的字段；没有就返回 None。"""
    sv2 = container.get("stability_v2")
    if not isinstance(sv2, dict) or not sv2:
        return None
    return {
        "rule": sv2.get("rule") or container.get("stability_rule"),
        "verdict": container.get("overall_verdict"),
        "level": sv2.get("level"),
        "operating_point": sv2.get("operating_point"),
        "events": sv2.get("events"),
        "band_max": sv2.get("band_max"),
    }


def tool_run_diagnosis(run_id: str) -> str:
    """Diagnostic verdict, gates, reasons and (when available) stability v2 results."""
    _, s = _settings(), _settings()
    root = run_dir(run_id, s)
    p = root / "evaluation" / "evaluation.json"
    if not p.exists():
        return _json({"error": f"{run_id} 还没有诊断结果"})
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return _json({"error": "诊断结果无法读取"})
    payload: dict[str, Any] = {
        "verdict": d.get("overall_verdict"),
        "reasons": d.get("reasons"),
        "gates": [{"gate": g.get("gate"), "level": g.get("level"),
                   "detail": g.get("detail")} for g in (d.get("gates") or [])],
        "thresholds": d.get("thresholds"),
    }
    # 稳定性 v2 有两个落点：正常流程（evaluator --stability-rule v2）直接写在
    # evaluation/evaluation.json 的 stability_v2 里；历史独立重评放在
    # evaluation_stability_v2/evaluation.json。先读主评估，缺了再回退，
    # 否则正常跑出来的任务会被误判为「没有 v2 结果」。
    sv = _stability_v2_view(d)
    if sv is None:
        p2 = root / "evaluation_stability_v2" / "evaluation.json"
        if p2.exists():
            try:
                sv = _stability_v2_view(json.loads(p2.read_text(encoding="utf-8")))
            except (OSError, json.JSONDecodeError):
                sv = None
    if sv:
        payload["stability_v2"] = sv
    return _json(payload, limit=4500)


def tool_propose_change(ctx: dict[str, Any], intent: str, path: str = "",
                        value: Any = None, reason: str = "") -> str:
    """Record a validated parameter change. Never applies it by itself."""
    # 在登记阶段就拦掉「看起来登记成功、确认时却必失败」的补丁。
    # 之前模型把「只重出报告」记成 export + value=null，用户点确认才被告知不合法。
    from cosmx_platform.schemas.dialog import IntentType
    from cosmx_platform.services.stages import STAGE_ORDER

    from cosmx_platform.services.param_spec import validate_param

    hint = ""
    if intent == IntentType.RERUN_FROM.value:
        if value not in STAGE_ORDER:
            hint = f"rerun_from 的 value 必须是阶段名：{'/'.join(STAGE_ORDER)}"
        elif str(value) == "ingest":
            hint = ""       # 从头重跑合法
    elif intent == IntentType.EXPORT.value and value not in ("html", "html+zip"):
        hint = "export 的 value 只能是 html 或 html+zip；只重出报告请用 rerun_from，value=report"
    elif intent == IntentType.SET_PARAM.value:
        if not path or value is None:
            hint = "set_param 必须给 path 和非空 value"
        else:
            # 登记阶段就校验真实参数路径与取值：模型会凭空写 transfer.reference_model
            # 或 qc.min_counts=-5；不在这里拦住，补丁会"登记成功"后被脚本静默忽略，
            # 或把非法阈值写进新 revision。
            try:
                value = validate_param(path, value)
            except ValueError as exc:
                return _json({"accepted": False, "error": str(exc),
                              "hint": "请在可用参数路径里重选；不确定当前值时先调用 run_status"})
    elif intent == IntentType.SET_PURPOSE.value and value not in ("composition", "differential"):
        hint = "set_purpose 的 value 只能是 composition 或 differential"
    elif intent == IntentType.SET_CONFIRM_MODE.value and value not in ("interactive", "auto"):
        hint = "set_confirm_mode 的 value 只能是 interactive（逐步确认）或 auto（全自动）"
    elif intent == IntentType.SET_INTEGRATION_METHOD.value and value not in ("harmony", "combat", "pca"):
        hint = "set_integration_method 的 value 只能是 harmony / combat / pca"
    elif intent == IntentType.SET_SEGMENTATION_MODE.value and value not in ("provided", "verify"):
        hint = "set_segmentation_mode 的 value 只能是 provided 或 verify"
    elif intent in (IntentType.TOGGLE_SPATIAL.value, IntentType.TOGGLE_INTEGRATION.value):
        if not isinstance(value, bool):
            if isinstance(value, str) and value.strip().lower() in ("true", "false", "1", "0"):
                value = value.strip().lower() in ("true", "1")
            else:
                hint = f"{intent} 的 value 必须是布尔值 true/false"
    elif intent == IntentType.SET_SAMPLES.value:
        ids = value if isinstance(value, list) else (
            [x.strip() for x in str(value or "").split(",") if x.strip()])
        if len(ids) < 2:
            hint = "set_samples 至少需要 2 个样本 id（列表或逗号分隔字符串）"
        else:
            value = ids
    elif intent == IntentType.SET_PANEL.value and (not isinstance(value, str) or not value.strip()):
        hint = "set_panel 的 value 必须是非空的 marker 集名称"
    if hint:
        return _json({"accepted": False, "error": "参数不合法", "hint": hint})

    try:
        patch = IntentPatch(intent=intent, path=path, value=value, reason=reason)
    except ValueError as exc:
        return _json({"accepted": False, "error": str(exc),
                      "hint": "intent 必须是白名单枚举，path 不能包含 .. 或以 / 开头"})
    ctx.setdefault("patches", []).append(patch.model_dump(mode="json"))
    return _json({"accepted": True,
                  "note": "已登记为待确认改动，用户确认后才会生成新 revision"})


def tool_module_results(run_id: str) -> str:
    """扩展分析模块在这一个任务上的运行情况与关键数字。

    标准流程的指标走 run_metrics；这里补的是「右侧那几个扩展模块」（FOV 拼接校验、
    低深度定位、单视野细查、分割可视化、基因表达、空间生态位）——它们的产物是
    runs/<run>/modules/<module>/ 下的一堆图与 summary，不读这里模型就答不了。
    """
    from cosmx_platform.services import modules as modservice

    repo, _ = _repo()
    jobs = repo.module_jobs(run_id=run_id, limit=200)
    latest: dict[str, dict[str, Any]] = {}
    for j in jobs:
        latest.setdefault(j["module_id"], j)

    out: list[dict[str, Any]] = []
    for mid, spec in modservice.MODULES.items():
        j = latest.get(mid)
        if not j:
            out.append({"module": mid, "label": spec["label"], "status": "未运行"})
            continue
        item: dict[str, Any] = {"module": mid, "label": spec["label"],
                                "category": spec["category"],
                                "status": j["status"],
                                "params": j.get("params") or {},
                                "updated_at": j.get("updated_at")}
        try:
            detail = modservice.job_detail(j["job_id"]) or {}
        except Exception:  # noqa: BLE001 - 打不开产物目录也要能回答「跑没跑过」
            detail = {}
        files = [str(f.get("name")) for f in (detail.get("files") or [])]
        item["n_files"] = len(files)
        item["figures"] = [f for f in files
                           if f.lower().endswith((".png", ".pdf"))][:6]
        if detail.get("summary"):
            item["summary"] = detail["summary"]
        if j["status"] not in ("DONE",):
            item["error"] = (j.get("error") or "")[:300]
        out.append(item)
    return _json({"run_id": run_id, "modules": out}, limit=5000)


def tool_module_detail(run_id: str, module_id: str) -> str:
    """单个模块的完整 summary + 产物清单 + 前几行表格，用于回答具体数值问题。"""
    from cosmx_platform.services import modules as modservice

    repo, _ = _repo()
    jobs = repo.module_jobs(module_id=module_id, run_id=run_id, limit=1)
    if not jobs:
        return _json({"error": f"{run_id} 没有跑过模块 {module_id}"})
    j = jobs[0]
    detail = modservice.job_detail(j["job_id"]) or {}
    files = [{"name": f.get("name"), "bytes": f.get("size")}
             for f in (detail.get("files") or [])]
    payload: dict[str, Any] = {
        "run_id": run_id, "module": module_id, "status": j["status"],
        "params": j.get("params") or {}, "error": (j.get("error") or "")[:400],
        "summary": detail.get("summary"), "files": files[:20],
    }
    # 附 1–2 个 CSV 的头几行：生态位组成、FOV 排名这类问题靠 summary 答不全
    from pathlib import Path

    heads = []
    for f in (detail.get("files") or []):
        name = str(f.get("name") or "")
        if not name.lower().endswith(".csv"):
            continue
        p = Path(str(j.get("output_dir") or "")) / name
        try:
            with p.open("r", encoding="utf-8", errors="replace") as fh:
                rows = [next(fh, "").rstrip("\n") for _ in range(5)]
        except OSError:
            continue
        heads.append({"file": name, "head": [r for r in rows if r]})
        if len(heads) >= 2:
            break
    if heads:
        payload["csv_head"] = heads
    return _json(payload, limit=4500)


def tool_list_tables(run_id: str, limit: int = 40) -> str:
    """列出该任务下所有可分析的表格（相对路径 + 行数 + 所属模块）。

    「哪张表里有这个指标」「逐基因结果在哪」这类问题，靠 summary 答不了，
    必须先知道磁盘上有哪些表。

    这里刻意不返回每张表的完整列名：任务下常有几十张表，全带上就会被
    ``_json`` 的结构化收缩砍成前 12 条——模型于是断言「没有那张表」。
    宁可少给字段，也不能少给表；需要列名时用 read_table。
    """
    from cosmx_platform.services import workspace

    data = workspace.list_tables(run_id)
    tables = data.get("tables") or []
    rows = [{"rel": t["rel"], "n_rows": t.get("n_rows"), "group": t["group"],
             "n_cols": len(t.get("columns") or [])} for t in tables]
    total = len(rows)
    cap = max(1, min(int(limit), 60))
    # 自己算长度，避免把「装不下」交给 _json 去砍列表（那会静默少表）
    for take in (cap, 24, 12):
        payload: dict[str, Any] = {"run_id": run_id, "n_total": total,
                                   "tables": rows[:take]}
        if take < total:
            payload["note"] = (f"共 {total} 张表，这里只列前 {take} 张；"
                               "可按 group（模块名）或行列数缩小范围后重问")
        text = json.dumps(payload, ensure_ascii=False, default=str)
        if len(text) <= 6000:
            return text
    return json.dumps({"run_id": run_id, "n_total": total,
                       "note": "表太多，只给数量；请指定模块名再查"},
                      ensure_ascii=False)


def tool_read_table(run_id: str, table: str, offset: int = 0, limit: int = 20,
                    columns: list[str] | None = None) -> str:
    """读取一张表：列名/类型/缺失数 + 分页的若干行。

    只返回有限行：把几万行丢进上下文既超预算也读不出结论，
    真要看分布应该用 query_table 的 groupby / describe。
    """
    from cosmx_platform.services import workspace

    return _json(workspace.read_table(run_id, table, offset=offset,
                                      limit=limit, columns=columns), limit=4500)


def tool_list_outputs(run_id: str) -> str:
    """列出工作区已产出的图与表。

    没有这个工具时，问「有没有图可以看」模型只能凭对话记忆回答——它会说
    「本次对话我还没出过图」，可磁盘上明明有六张。产物是落盘的，跟对话轮次无关。
    """
    from cosmx_platform.services import workspace

    got = workspace.list_outputs(run_id)
    rows = [{"rel": o["rel"], "kind": o["kind"], "size_kb": round(o["size"] / 1024)}
            for o in got["outputs"]]
    return _json({"run_id": run_id, "n_figures": got["n_figures"], "outputs": rows},
                 limit=4000)


def tool_query_table(run_id: str, op: str, table: str = "", **kw: Any) -> str:
    """对表跑一个命名算子（filter/sort/top/groupby/value_counts/describe/join）。

    故意不收任意代码：这个服务在用户本机跑，执行模型生成的 pandas 等于
    交出本地权限。算子覆盖了筛选、分组汇总、排序取前 N、计数与两表关联。
    """
    from cosmx_platform.services import workspace

    req = {"op": op, "table": table, **kw}
    try:
        return _json(workspace.query(run_id, req), limit=4500)
    except ValueError as exc:
        return _json({"error": str(exc), "ops": workspace.OPS})


def tool_plot_table(run_id: str, table: str, kind: str = "bar", x: str = "",
                    y: str = "", **kw: Any) -> str:
    """用同一份表格数据重画一张图。

    用户嫌「图太挤 / 字太小 / 只想看前 10 条 / 想换成横向条形」时走这里，
    不是去修图：图上的每个数值都要能从表里复算，否则就不是分析结论。
    """
    from cosmx_platform.services import workspace_plots

    try:
        return _json(workspace_plots.plot(run_id, {"table": table, "kind": kind,
                                                  "x": x, "y": y, **kw}), limit=2500)
    except ValueError as exc:
        return _json({"error": str(exc), "kinds": workspace_plots.KINDS})


# ---- 蛋白子系统（独立于 RNA 任务：按样本 + 每次执行一个 job） ----
# 模型的常见误区是把 summary 里的英文 kpi key 直接读出来，所以这里给一份
# 字段 → 中文含义的对照，让回答用「视野数 190」而不是「n_fov_used 190」。
_PROT_FIELD_LABELS = {
    "n_cells": "细胞数", "n_fov": "视野数", "n_fov_used": "参与计算的视野数",
    "n_fov_total": "导出里的视野总数", "n_analytes": "抗体数",
    "n_usable": "有信号的抗体", "n_marginal": "边缘抗体",
    "n_below_background": "不高于背景的抗体", "n_flagged_fov": "异常视野数",
    "n_flagged": "被点名的抗体数", "n_clusters": "聚类簇数",
    "n_labelled_clusters": "有名字的簇", "unassigned_frac": "未定类细胞占比",
    "n_pairs": "统计到的抗体对数", "n_informative": "有分辨力的抗体数",
    "n_antibodies_used": "参与统计的抗体数", "n_significant": "显著项数",
    "n_lineages": "谱系数", "n_tests": "检验总数",
    "immune_oe": "免疫排斥 observed/expected", "immune_oe_z": "排斥 z 值",
    "immune_oe_p": "排斥 p 值",
    "epithelial_immune_neighbour_frac": "上皮邻域中免疫细胞占比",
    "chi2_p": "总体卡方 p 值", "score_cut": "状态判定分阈值",
}


def tool_list_protein_jobs(sample: str = "", limit: int = 12) -> str:
    """列出蛋白分析任务（按样本组织，每次执行一条），可按样本名过滤。"""
    from cosmx_platform.services import protein_jobs

    rows = protein_jobs.list_jobs(limit=max(1, min(int(limit or 12), 40)))
    if sample:
        rows = [r for r in rows if (r.get("sample") or "") == sample]
    out = [{"job_id": r["job_id"], "sample": r.get("sample", ""),
            "modules": [protein_jobs.MODULES.get(t, {}).get("label", t)
                        for t in (r.get("tasks") or [])],
            "status": r.get("status"), "created_at": r.get("created_at", ""),
            "label": r.get("label", "")} for r in rows]
    return _json({"n": len(out), "jobs": out})


def tool_protein_job_summary(job_id: str) -> str:
    """读某次蛋白执行的汇总：各任务的指标、结论与注意事项。"""
    from cosmx_platform.services import protein_jobs

    job = protein_jobs.job_payload(job_id)
    if not job:
        return _json({"error": f"蛋白任务 {job_id} 不存在"})
    results: dict[str, Any] = {}
    for task, sm in (job.get("summary") or {}).items():
        if not isinstance(sm, dict):
            continue
        if sm.get("error"):
            results[task] = {"error": sm["error"]}
            continue
        flat = {k: v for k, v in sm.items()
                if isinstance(v, (int, float, str)) and k not in ("method", "files")}
        results[task] = {
            "指标": flat,
            "方法": sm.get("method", ""),
            "结论": sm.get("top_shift") or sm.get("top_type")
                    or sm.get("top_state") or sm.get("top_enrichment") or "",
            "注意": sm.get("caveat", ""),
        }
    return _json({"job_id": job_id, "sample": job.get("sample", ""),
                  "modules": job.get("tasks") or [], "status": job.get("status"),
                  "params": job.get("params") or {},
                  "字段含义": _PROT_FIELD_LABELS,
                  "results": results}, limit=6000)


def tool_protein_job_files(job_id: str) -> str:
    """列出某次蛋白执行产出的文件（图 / 表 / 汇总），含所属模块。"""
    from cosmx_platform.services import protein_jobs

    files = protein_jobs.job_files(job_id)
    if not files:
        return _json({"error": f"任务 {job_id} 没有产物或不存在"})
    rows = [{"module": task, "name": name}
            for task, names in files.items() for name in names]
    return _json({"job_id": job_id, "n_files": len(rows), "files": rows}, limit=4000)


def tool_read_protein_table(job_id: str, name: str, task: str = "",
                            offset: int = 0, limit: int = 20) -> str:
    """读取蛋白任务的一张 CSV（列名 + 若干行）。task 留空时自动找所属模块。"""
    from cosmx_platform.services import protein_jobs

    job = protein_jobs.get_job(job_id)
    if not job:
        return _json({"error": f"蛋白任务 {job_id} 不存在"})
    tasks = [task] if task else list(job.get("tasks") or [])
    for t in tasks:
        try:
            p = protein_jobs.file_path(job_id, t, name)
        except ValueError:
            continue
        if not p.is_file():
            continue
        import pandas as pd
        try:
            df = pd.read_csv(p)
        except Exception as exc:      # noqa: BLE001 - 读不了就如实回
            return _json({"error": f"读取失败：{exc}"})
        head = int(offset or 0)
        rows = df.iloc[head:head + max(1, min(int(limit or 20), 60))]
        return _json({"job_id": job_id, "module": t, "file": name,
                      "n_rows": int(len(df)), "columns": list(df.columns),
                      "rows": rows.to_dict("records")}, limit=6000)
    return _json({"error": f"在 {job_id} 的产物里找不到 {name}",
                  "available": protein_jobs.job_files(job_id)})


def tool_list_joint_runs(limit: int = 10) -> str:
    """列出已有的 RNA × 蛋白联合分析（配对/近似、匹配细胞数、ARI）。"""
    from cosmx_platform.services import joint

    rows = joint.list_jobs(limit=max(1, min(int(limit or 10), 40)))
    out = [{"joint_id": r["joint_id"], "status": r.get("status"),
            "mode": (r.get("summary") or {}).get("mode"),
            "n_matched": (r.get("summary") or {}).get("n_matched"),
            "ari": (r.get("summary") or {}).get("ari"),
            "created_at": r.get("created_at", "")} for r in rows]
    return _json({"n": len(out), "runs": out})


def tool_joint_summary(joint_id: str) -> str:
    """读一次联合分析的汇总：模式、匹配率、ARI/NMI、一致性分档、结论与注意。"""
    from cosmx_platform.services import joint

    j = joint.get(joint_id)
    if not j:
        return _json({"error": f"联合分析 {joint_id} 不存在"})
    s = j.get("summary") or {}
    keep = {k: s.get(k) for k in ("mode", "n_matched", "coverage", "ari", "nmi",
                                  "concordance", "approx_pseudobulk",
                                  "top_detection_gap", "note", "caveat",
                                  "unmapped_protein_labels",
                                  "unmapped_rna_labels") if s.get(k) is not None}
    # 一定要把产物文件名交出去：否则模型只能猜表名（group_mean / markers…），
    # 猜不中就会回答「表不存在」，用户看到的是「能读却不读」。
    keep["files"] = s.get("files") or ["joint_summary.json"]
    return _json({"joint_id": joint_id, "status": j.get("status"), **keep}, limit=5000)


def tool_read_joint_table(joint_id: str, name: str, limit: int = 20) -> str:
    """读取联合分析的一张 CSV（pairs / confusion / composition / detection）。"""
    from cosmx_platform.services import joint

    try:
        p = joint.file_path(joint_id, name)
    except (ValueError, FileNotFoundError):
        return _json({"error": f"找不到 {name}"})
    import pandas as pd
    df = pd.read_csv(p)
    return _json({"joint_id": joint_id, "file": name, "n_rows": int(len(df)),
                  "columns": list(df.columns),
                  "rows": df.head(max(1, min(int(limit or 20), 60))).to_dict("records")},
                 limit=6000)


TOOLS: dict[str, dict[str, Any]] = {
    "list_samples": {
        "fn": tool_list_samples,
        "schema": {"type": "function", "function": {
            "name": "list_samples",
            "description": "列出样本库中已注册的样本及其细胞数、panel、是否有坐标",
            "parameters": {"type": "object", "properties": {}}}}},
    "list_protein_jobs": {
        "fn": tool_list_protein_jobs,
        "schema": {"type": "function", "function": {"name": "list_protein_jobs", "description": "列出蛋白分析任务（按样本组织，每次执行一条），可按样本名过滤", "parameters": {"type": "object", "properties": {"sample": {"type": "string", "description": "样本名，可留空"}, "limit": {"type": "integer", "description": "最多几条，默认 12"}}}}},
    },
    "protein_job_summary": {
        "fn": tool_protein_job_summary,
        "schema": {"type": "function", "function": {"name": "protein_job_summary", "description": "读取一次蛋白执行的汇总指标、结论与注意事项（回答数值问题先用它）", "parameters": {"type": "object", "properties": {"job_id": {"type": "string", "description": "蛋白任务 id"}}, "required": ["job_id"]}}},
    },
    "protein_job_files": {
        "fn": tool_protein_job_files,
        "schema": {"type": "function", "function": {"name": "protein_job_files", "description": "列出一次蛋白执行产出的文件（图 / 表 / 汇总）", "parameters": {"type": "object", "properties": {"job_id": {"type": "string"}}, "required": ["job_id"]}}},
    },
    "read_protein_table": {
        "fn": tool_read_protein_table,
        "schema": {"type": "function", "function": {"name": "read_protein_table", "description": "读取蛋白任务的一张 CSV 产物（列名 + 若干行），用于回答分型构成、富集等明细问题", "parameters": {"type": "object", "properties": {"job_id": {"type": "string"}, "name": {"type": "string", "description": "文件名，如 protein_clusters.csv"}, "task": {"type": "string", "description": "模块 id，留空自动查找"}, "offset": {"type": "integer"}, "limit": {"type": "integer"}}, "required": ["job_id", "name"]}}},
    },
    "list_joint_runs": {
        "fn": tool_list_joint_runs,
        "schema": {"type": "function", "function": {"name": "list_joint_runs", "description": "列出已有的 RNA × 蛋白联合分析", "parameters": {"type": "object", "properties": {"limit": {"type": "integer"}}}}},
    },
    "joint_summary": {
        "fn": tool_joint_summary,
        "schema": {"type": "function", "function": {"name": "joint_summary", "description": "读取一次联合分析的汇总与结论（回答联合分析问题先用它）", "parameters": {"type": "object", "properties": {"joint_id": {"type": "string"}}, "required": ["joint_id"]}}},
    },
    "read_joint_table": {
        "fn": tool_read_joint_table,
        "schema": {"type": "function", "function": {"name": "read_joint_table", "description": "读取联合分析的 CSV（pairs/confusion/composition/detection）", "parameters": {"type": "object", "properties": {"joint_id": {"type": "string"}, "name": {"type": "string"}, "limit": {"type": "integer"}}, "required": ["joint_id", "name"]}}},
    },
    "list_datasets": {
        "fn": tool_list_datasets,
        "schema": {"type": "function", "function": {
            "name": "list_datasets",
            "description": "列出当前可以提交分析的数据集（文件齐全的样本）",
            "parameters": {"type": "object", "properties": {}}}}},
    "run_status": {
        "fn": tool_run_status,
        "schema": {"type": "function", "function": {
            "name": "run_status",
            "description": "查询某个任务的状态、当前阶段、错误信息与当前关键参数（params 字段）",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "run_metrics": {
        "fn": tool_run_metrics,
        "schema": {"type": "function", "function": {
            "name": "run_metrics",
            "description": "读取某个任务的质控、注释、整合、空间与诊断关键指标",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "run_diagnosis": {
        "fn": tool_run_diagnosis,
        "schema": {"type": "function", "function": {
            "name": "run_diagnosis",
            "description": "读取某个任务的总体判定、质量闸门与原因列表；若该任务有稳定性 v2 结果（主评估 evaluation.json 或独立重评 evaluation_stability_v2），同时返回 stability_v2（level、events、band_max）",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "module_results": {
        "fn": tool_module_results,
        "schema": {"type": "function", "function": {
            "name": "module_results",
            "description": "列出该任务上所有扩展分析模块（FOV 校验、低深度、单视野细查、"
                           "分割可视化、基因表达、生态位、差异表达、样本间差异、"
                           "通路富集、注释标定等）各自的运行状态、参数、关键数字与图件数量。"
                           "没跑过的模块状态是「未运行」，不等于该功能不存在",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "module_detail": {
        "fn": tool_module_detail,
        "schema": {"type": "function", "function": {
            "name": "module_detail",
            "description": "读取某个扩展模块的完整结果：summary 全部字段、产物清单、"
                           "以及表格前几行（用于回答具体数值或排名问题）",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"},
                "module_id": {"type": "string",
                              "description": "模块 id，取自 module_results 返回的 module 字段"}},
                "required": ["run_id", "module_id"]}}}},
    "list_tables": {
        "fn": tool_list_tables,
        "schema": {"type": "function", "function": {
            "name": "list_tables",
            "description": "列出某个任务下所有可分析的 CSV/TSV 表格：相对路径、行数、"
                           "列名、属于主分析还是哪个扩展模块",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "read_table": {
        "fn": tool_read_table,
        "schema": {"type": "function", "function": {
            "name": "read_table",
            "description": "读取一张表：列名/类型/缺失数 + 分页行。表很大时只取前若干行，"
                           "要看分布请用 query_table 的 describe 或 groupby",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"},
                "table": {"type": "string",
                          "description": "表格相对路径，来自 list_tables，如 "
                                         "modules/de_between/<job>/de_between.csv"},
                "offset": {"type": "integer", "description": "从第几行开始，默认 0"},
                "limit": {"type": "integer", "description": "读多少行，默认 20"},
                "columns": {"type": "array", "items": {"type": "string"},
                            "description": "只取这些列（可选）"}},
                "required": ["run_id", "table"]}}}},
    "list_outputs": {
        "fn": tool_list_outputs,
        "schema": {"type": "function", "function": {
            "name": "list_outputs",
            "description": "列出工作区里已经画好的图与另存的表（workspace/ 下的产物）。"
                           "用户问「有没有图可以看」「刚才那张图」时先调这个——"
                           "产物是落盘的，与当前对话是否聊过无关",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"}},
                "required": ["run_id"]}}}},
    "query_table": {
        "fn": tool_query_table,
        "schema": {"type": "function", "function": {
            "name": "query_table",
            "description": "对表跑一个命名算子并拿到结果：filter 筛选、sort 排序、"
                           "top 取前 N、groupby 分组汇总、value_counts 计数、"
                           "describe 数值统计、join 两表关联。不支持任意代码，"
                           "需要别的算法时先把表 reduce 到小范围再用 read_table",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"},
                "op": {"type": "string",
                       "enum": ["filter", "sort", "top", "groupby",
                                "value_counts", "describe", "join"]},
                "table": {"type": "string", "description": "表格相对路径，来自 list_tables"},
                "column": {"type": "string", "description": "filter/value_counts 用的列名"},
                "cmp": {"type": "string",
                        "enum": ["==", "!=", ">", ">=", "<", "<=",
                                 "contains", "in", "notna", "isna"],
                        "description": "filter 的比较方式"},
                "value": {"description": "filter 的比较值；in 可给数组或逗号分隔字符串"},
                "by": {"description": "sort/top 的排序列，或 groupby 的分组列（可为数组）"},
                "aggs": {"type": "object",
                         "description": "groupby 的聚合，如 {\"logFC\": \"mean\"}；"
                                        "可用 sum/mean/median/min/max/count/nunique"},
                "ascending": {"type": "boolean", "description": "升序？默认降序"},
                "n": {"type": "integer", "description": "top 取几行，默认 10"},
                "right": {"type": "string", "description": "join 的另一张表相对路径"},
                "on": {"description": "join 的关联列（可为数组）"},
                "how": {"type": "string", "enum": ["inner", "left", "right", "outer"]},
                "limit": {"type": "integer", "description": "结果最多返回几行，默认 200"}},
                "required": ["run_id", "op"]}}}},
    "plot_table": {
        "fn": tool_plot_table,
        "schema": {"type": "function", "function": {
            "name": "plot_table",
            "description": "用同一份表格数据重画一张图，落盘到 workspace/。用于"
                           "「这张图太挤/字太小/只想看前 10 条/想换成横向条形」——"
                           "重画而不是修图，图上数值仍可从表里复算",
            "parameters": {"type": "object", "properties": {
                "run_id": {"type": "string", "description": "任务 id"},
                "table": {"type": "string", "description": "表格相对路径，来自 list_tables"},
                "kind": {"type": "string",
                         "enum": ["bar", "barh", "scatter", "line", "box", "heatmap"],
                         "description": "图型，默认 bar"},
                "x": {"type": "string", "description": "分类列（heatmap 里作列）"},
                "y": {"type": "string", "description": "数值列（heatmap 里作行）"},
                "value": {"type": "string", "description": "heatmap 的色值列"},
                "color_by": {"type": "string",
                             "description": "bar/barh 按此列正负分色；scatter 按此列分色分组"},
                "top": {"type": "integer", "description": "只画前 N 条"},
                "sort": {"type": "string", "enum": ["", "x", "y"], "description": "按哪列排序"},
                "ascending": {"type": "boolean", "description": "升序？默认降序"},
                "width": {"type": "number", "description": "图宽（英寸）"},
                "height": {"type": "number", "description": "图高（英寸）"},
                "font_scale": {"type": "number", "description": "字号倍数，1.3 就是放大 30%"},
                "title": {"type": "string", "description": "标题"},
                "stem": {"type": "string", "description": "输出文件名（不含扩展名）"}},
                "required": ["run_id", "table", "x", "y"]}}}},
    "propose_change": {
        "fn": tool_propose_change,
        "schema": {"type": "function", "function": {
            "name": "propose_change",
            "description": "登记一项参数调整建议（不会立即执行）。intent 取值："
                           "set_param/set_purpose/set_samples/toggle_integration/"
                           "toggle_spatial/set_integration_method/set_confirm_mode/"
                           "rerun_from/export。rerun_from 的 value 必须是阶段名；"
                           "只重出报告用 rerun_from value=report，export 只用于 html/html+zip。",
            "parameters": {"type": "object", "properties": {
                "intent": {"type": "string", "description": "改动类型"},
                "path": {"type": "string",
                         "description": "参数路径，如 qc.min_counts、cluster.resolution"},
                "value": {"description": "新值；数字/布尔/数组均可"},
                "reason": {"type": "string", "description": "改动理由，给用户看"}},
                "required": ["intent"]}}}},
}

# 工具名 -> 是否需要注入 ctx（只有 propose_change 需要）
_NEEDS_CTX = {"propose_change"}


def schemas() -> list[dict[str, Any]]:
    """Tool definitions in the shape the chat API expects."""
    return [t["schema"] for t in TOOLS.values()]


def execute(name: str, args: dict[str, Any], ctx: dict[str, Any]) -> str:
    """Run one tool by name and return its JSON string.

    Unknown tool names return an error payload rather than raising, so a model
    hallucination cannot break the conversation loop.
    """
    tool: dict[str, Any] | None = TOOLS.get(name)
    if tool is None:
        return _json({"error": f"未知工具 {name}"})
    fn: Callable[..., str] = tool["fn"]
    try:
        if name in _NEEDS_CTX:
            return fn(ctx, **args)
        return fn(**args)
    except TypeError as exc:
        return _json({"error": f"参数不匹配：{exc}"})
    except Exception as exc:  # noqa: BLE001 - tool failures must not kill the turn
        return _json({"error": f"{type(exc).__name__}: {exc}"})

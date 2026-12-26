"""Pipeline stages.

Each stage maps an AnalysisConfig section to CLI arguments of an existing
analysis script. Stages are intentionally thin: no scientific code is
duplicated here.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

from cosmx_platform.schemas.analysis import AnalysisConfig
from cosmx_platform.services.runner import AnalysisRunner

# Mainline runs automatically for every analysis. Optional branches only run
# when explicitly enabled and never block the mainline if unavailable.
MAINLINE_STAGES = [
    "ingest", "reader", "qc", "cluster", "annotate",
    "transfer", "adjudicate", "stability", "evaluate", "report",
]
OPTIONAL_STAGES = [
    "segmentation", "integration", "spatial_neighborhood",
]
# 顺序即语义：整合在聚类之前。开了整合，联合对象就是后面所有阶段的主对象
# （worker 会把 ctx["h5ad"] 切到 adata_integrated.h5ad），cluster 阶段随之停用；
# 不开整合则维持单样本流程，integration 与 cluster 互斥。
STAGE_ORDER = [
    "ingest", "reader", "segmentation", "qc", "integration", "cluster", "annotate",
    "transfer", "adjudicate", "stability", "evaluate",
    "spatial_neighborhood", "report",
]

STAGE_LABELS = {
    "ingest": "接入", "reader": "读取", "segmentation": "分割", "qc": "质控",
    "cluster": "聚类", "annotate": "注释", "transfer": "参考转移",
    "adjudicate": "裁决", "integration": "整合", "stability": "稳定性",
    "evaluate": "判定", "spatial_neighborhood": "空间邻域", "report": "报告",
}


def _join(v: Any) -> str:
    """Render a list/scalar as the comma string legacy scripts expect."""
    if isinstance(v, (list, tuple)):
        return ",".join(str(x) for x in v)
    return "" if v is None else str(v)


def stability_grids(cfg: Any, st: dict) -> dict[str, str]:
    """稳定性网格：未显式配置时以工作点为中心派生。

    v2 判据要求推断轴围绕报告实际使用的 resolution、QC 轴围绕实际 min_counts，
    否则稳健性检验答的不是「这份结论稳不稳」（旧版网格不含工作点）。
    """
    mc = (cfg.qc or {}).get("min_counts")
    res = (cfg.cluster or {}).get("resolution")
    mg = list(st.get("min_counts_grid") or [])
    if not mg and mc:
        mg = [f"{mc * 0.5:g}", f"{mc:g}", f"{mc * 1.3:g}"]
    rg = list(st.get("resolution_grid") or [])
    if not rg and res:
        rg = [f"{round(res * 2 / 3, 1):g}", f"{res:g}", f"{round(res * 4 / 3, 1):g}"]
    return {"min_counts": _join(mg), "resolutions": _join(rg)}


def _fmt_arg(v: Any) -> str:
    """Format a scalar CLI value, keeping integral floats integer-like.

    ``110.0`` passed to an ``argparse`` option typed ``int`` is rejected with
    "invalid int value"; scripts that want floats accept the bare ``110`` just
    as well, so print whole numbers without the trailing ``.0``.
    """
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v)


def _flags(d: dict[str, Any]) -> list[str]:
    """Convert a config dict to CLI flags, skipping false/None/empty."""
    out: list[str] = []
    for k, v in d.items():
        if v is None or v is False or v == "" or v == []:
            continue
        key = "--" + k.replace("_", "-")
        if isinstance(v, bool):
            out.append(key)
        elif isinstance(v, (list, tuple)):
            out.extend([key, ",".join(_fmt_arg(x) for x in v)])
        else:
            out.extend([key, _fmt_arg(v)])
    return out


class Stage:
    """One pipeline stage."""

    def __init__(self, name: str, script: str, config_key: str,
                 extra_args: list[str] | None = None) -> None:
        self.name = name
        self.script = script
        self.config_key = config_key
        self.extra_args = extra_args or []
        self.optional = name in OPTIONAL_STAGES

    @staticmethod
    def _section(cfg: AnalysisConfig, key: str) -> dict:
        section = getattr(cfg, key, {}) or {}
        if hasattr(section, "model_dump"):
            section = section.model_dump(mode="json")
        return section

    def enabled(self, cfg: AnalysisConfig) -> bool:
        section = self._section(cfg, self.config_key)
        if self.name == "stability":
            if not bool(section.get("enabled", True)):
                return False
            # 整合模式下网格要按样本数×9 组重跑联合聚类，耗时是单样本的数倍，
            # 默认不跑；需要时把 stability.in_integrated 打开。
            if bool(self._section(cfg, "integration").get("enabled", False)):
                return bool(section.get("in_integrated", False))
            return True
        if self.name == "transfer":
            # adjudicate.method=marker_only 时参考转移没有任何用处：跑了也不会
            # 进裁决，只是多花一次模型下载/推理的时间，还可能在离线机器上失败。
            if str((cfg.adjudicate or {}).get("method") or "") == "marker_only":
                return False
            # Species compatibility is decided by the worker, which knows the
            # organism annotate actually detected.
            return bool(section.get("enabled", True))
        if self.name == "integration":
            return bool(section.get("enabled", False))
        if self.name == "cluster":
            # 整合模式没有「逐样本聚类」这一步：联合 Leiden 就是聚类结果
            return not bool(self._section(cfg, "integration").get("enabled", False))
        if self.name == "spatial_neighborhood":
            # 联合对象上也能做：脚本按 (样本, FOV) 分组建边，样本之间不建边。
            # 早先禁用是因为只按 fov 分组会把两个样本的同号 FOV 叠在一起算邻居。
            return bool(section.get("enabled", False))
        if self.name == "segmentation":
            # Only 'verify' and 'rerun' need a stage; 'provided' starts at QC.
            return bool(section.get("mode", "provided") in ("verify", "rerun"))
        return True

    def args(self, cfg: AnalysisConfig, ctx: dict[str, str]) -> list[str]:
        """Build CLI args: context paths first, then whitelisted config params.

        Context arguments (--dir/--out/--in) are always injected because the
        legacy scripts cannot run without them, independent of user config.
        """
        section = self._section(cfg, self.config_key)
        context_args: list[str] = []
        script = self.script
        if script in ("cosmx_reader.py", "cosmx_fov_qc.py", "cosmx_p1_pipeline.py",
                      "cosmx_stability_grid.py", "cosmx_evaluator.py",
                      "_remote_cosmx_ingest.py"):
            if ctx.get("dataset_path"):
                # 输入可以是厂商目录，也可以是一份 canonical h5ad（多平台入口）。
                # 支持的阶段自己认 --h5ad；其余阶段仍走 --dir，早失败好过静默读错。
                _p = str(ctx["dataset_path"])
                if _p.lower().endswith(".h5ad") and script in (
                        "cosmx_fov_qc.py", "cosmx_p1_pipeline.py",
                        "_remote_cosmx_ingest.py"):
                    context_args += ["--h5ad", _p]
                else:
                    context_args += ["--dir", _p]
            # 整合模式下稳定性要评估的是**联合对象**：判定结论来自联合聚类，
            # 拿主样本目录重跑网格等于答另一道题。联合对象按样本分层抽样，
            # 否则 9 组网格会把一次判定拖到半小时以上。
            if (script == "cosmx_stability_grid.py" and ctx.get("h5ad")
                    and bool(self._section(cfg, "integration").get("enabled", False))):
                context_args = ["--h5ad", str(ctx["h5ad"])]
        if script == "cosmx_reader.py" and not cfg.reader.get("strict_coords", True):
            # 脚本只有反向开关：默认严格，--no-strict 才放宽。
            context_args += ["--no-strict"]
        if script in ("cosmx_fov_qc.py", "cosmx_p1_pipeline.py",
                      "cosmx_stability_grid.py", "cosmx_evaluator.py"):
            key = {"cosmx_fov_qc.py": "qc", "cosmx_p1_pipeline.py": "p1",
                   "cosmx_stability_grid.py": "stability",
                   "cosmx_evaluator.py": "evaluation"}[script]
            # 整合模式要逐样本做质控：worker 传 qc_out 覆盖输出目录
            out_dir = ctx.get("qc_out") if script == "cosmx_fov_qc.py" else ""
            if ctx.get("run_dir"):
                context_args += ["--out", out_dir or f"{ctx['run_dir']}/{key}"]
        if script == "_remote_cosmx_segmentation.py" and ctx.get("h5ad"):
            context_args += ["--p1", ctx["h5ad"]]
        if script == "cosmx_spatial_neighborhood.py":
            if ctx.get("h5ad"):
                context_args += ["--p1", ctx["h5ad"]]
            if ctx.get("run_dir"):
                context_args += ["--labels",
                                 f"{ctx['run_dir']}/adjudicate/adjudication.csv",
                                 "--out", f"{ctx['run_dir']}/spatial"]
        if script == "cosmx_annotate.py":
            if ctx.get("h5ad"):
                context_args += ["--in", ctx["h5ad"]]
            if ctx.get("run_dir"):
                context_args += ["--out", f"{ctx['run_dir']}/annot"]
            if cfg.annotate.get("frozen_types"):
                context_args += ["--types", ",".join(cfg.annotate["frozen_types"])]
            # 组织决定「用哪套组织特异 marker + 要不要做亚型细分」，缺了这两项
            # 脚本只能退回通用内联表，线上就和平台其它地方的口径不一致。
            # 配置里留空时用样本注册表的 tissue（用户按次覆盖，样本登记是默认）。
            tissue = str(cfg.annotate.get("tissue") or ctx.get("tissue") or "")
            if tissue:
                context_args += ["--tissue", tissue]
            # organism=auto 时不传：脚本按 panel 基因符号大小写自己判，
            # 比注册表字段可信（注册表是人填的）。
            org = str(cfg.annotate.get("organism") or "").lower()
            if org in ("human", "mouse"):
                context_args += ["--species", org]
            # 人工复核：run 目录里有 annotations_override.json 就自动带上，
            # 重跑注释时把人工改过的簇标签回填（不用用户再记一个参数）。
            if ctx.get("run_dir"):
                ov = Path(ctx["run_dir"]) / "annot" / "annotations_override.json"
                if ov.is_file():
                    context_args += ["--override", str(ov)]
        if script == "cosmx_labeltransfer.py":
            if ctx.get("h5ad"):
                context_args += ["--p1", ctx["h5ad"]]
            if ctx.get("run_dir"):
                context_args += ["--out", f"{ctx['run_dir']}/transfer"]
                # 簇级最终 marker 标签以注释章落盘的 cluster_scores.csv 为准：
                # h5ad 是 p1，只带逐细胞初步标签
                if ctx.get("remote"):
                    # 远程 run_dir 是 POSIX 路径，本地 Path.is_file 永远查不到；
                    # 注释阶段刚成功，cluster_scores.csv 必然在远端，直接传。
                    context_args += ["--labels",
                                     f"{ctx['run_dir']}/annot/cluster_scores.csv"]
                else:
                    _scores = Path(ctx["run_dir"]) / "annot" / "cluster_scores.csv"
                    if _scores.is_file():
                        context_args += ["--labels", str(_scores)]
        if script == "cosmx_adjudicate.py" and ctx.get("run_dir"):
            context_args += ["--out", f"{ctx['run_dir']}/adjudicate"]
            if ctx.get("annot_dir"):
                context_args += ["--marker", f"{ctx['annot_dir']}/cluster_scores.csv"]
            # 配置为「只用 marker」时显式告诉脚本：最终标签就是 marker 标签，
            # 不传转移表。加 --marker-only 是为了让 summary 能记下 mode，
            # 报告才能把「配置跳过」和「图谱没跑成」分开讲。
            marker_only = str((cfg.adjudicate or {}).get("method") or "") == "marker_only"
            # 用户关闭参考转移时，裁决阶段仍要跑（决定最终簇标签与构成），
            # 但应明确按「仅 marker」模式执行，不能在报告里继续记成「双方法裁决」。
            transfer_disabled = not bool((cfg.transfer or {}).get("enabled", True))
            if marker_only or transfer_disabled:
                context_args += ["--marker-only"]
            # transfer_ok 是字符串 "0"/"1"：非空字符串都是真值，直接 if 判断
            # 会把「参考转移没跑成」也传一个不存在的表给裁决脚本，必崩。
            elif str(ctx.get("transfer_ok") or "") == "1" and ctx.get("transfer_dir"):
                context_args += ["--transfer",
                                 f"{ctx['transfer_dir']}/labeltransfer_by_cluster.csv"]
            # 与注释阶段相同的谱系白名单：两块必须一致，否则裁决会把注释
            # 阶段排除的谱系重新引入
            frozen = cfg.adjudicate.get("type_whitelist") or cfg.annotate.get("frozen_types")
            if frozen:
                context_args += ["--types", ",".join(frozen)]
        if script == "cosmx_evaluator.py":
            # 稳定性：本次计划里没有 stability 阶段时，仍要看盘上有没有旧结果。
            # 只看计划会得出「本次未运行」，而实际结果是好的——重跑评审时（从
            # annotate 起跑）就会把「稳」说成「没测」。
            _st_csv = str(ctx.get("stability_csv") or "")
            if not _st_csv and ctx.get("run_dir"):
                _cand = Path(ctx["run_dir"]) / "stability" / "stability_long.csv"
                if _cand.is_file():
                    _st_csv = str(_cand)
            ctx["_stability_csv_used"] = _st_csv
            if _st_csv:
                context_args += ["--stability", _st_csv]
            # 深度/负对照的闸门要和质控章同一口径：把质控摘要一起传过去，
            # 否则评估按主样本原始细胞算、质控章按质控后加权算，两个数字对不上。
            if ctx.get("run_dir"):
                if ctx.get("remote"):
                    # 远程模式下本地查不到远端文件：按是否已切联合对象选口径
                    rel = ("integration/qc_summary.json"
                           if str(ctx.get("integrated") or "") == "1"
                           else "p1/qc_summary.json")
                    context_args += ["--qc-summary", f"{ctx['run_dir']}/{rel}"]
                else:
                    for rel in ("p1/qc_summary.json", "integration/qc_summary.json"):
                        qs = Path(ctx["run_dir"]) / rel
                        if qs.is_file():
                            context_args += ["--qc-summary", str(qs)]
                            break
            context_args += ["--purpose", cfg.purpose.value]
            # 样本数：单样本任务缺 FOVindexing 不该把判定压成「有保留」
            _ids = [x for x in str(ctx.get("dataset_ids") or "").split(",") if x.strip()]
            if _ids:
                context_args += ["--n-samples", str(len(_ids))]
        if script == "cosmx_integration.py":
            if ctx.get("data_root"):
                context_args += ["--data-root", ctx["data_root"]]
            if ctx.get("run_dir"):
                context_args += ["--out", f"{ctx['run_dir']}/integration"]
            ids = (cfg.integration.dataset_ids or cfg.dataset_ids)
            if ids:
                context_args += ["--dataset-ids", ",".join(ids)]
            if ctx.get("chip_map"):
                context_args += ["--chip-map", ctx["chip_map"]]
            if ctx.get("sample_groups"):
                context_args += ["--sample-groups", ctx["sample_groups"]]
            # 样本可以登记在不同根目录：只给 data-root 时脚本按 root/id 拼，
            # 跨盘就会找不到。把 sid=绝对路径 一并发过去。
            if ctx.get("sample_dirs"):
                context_args += ["--sample-dirs", ctx["sample_dirs"]]
        if script == "_remote_cosmx_ingest.py":
            if ctx.get("dataset_id"):
                context_args += ["--dataset-id", ctx["dataset_id"]]
            # 接入契约写进 run 目录，sync 就能拉回本地给报告用
            if ctx.get("run_dir"):
                _mout = (f"{ctx['run_dir']}/ingest/manifest.json" if ctx.get("remote")
                         else str(Path(ctx["run_dir"]) / "ingest" / "manifest.json"))
                context_args += ["--manifest-out", _mout]
        if self.name == "transfer":
            # section 对 dict 型配置是同一对象，不复制就会把解析出的模型名写回
            # cfg.transfer["model"]，第二次调用时被当成用户显式指定。
            section = dict(section)
            # 自定义 CellTypist 模型优先：用户明确指定了本地 .pkl，就完全绕过
            # 图谱解析（否则官方图谱会把用户的模型覆盖掉，也可能一次都下不下来）。
            local = str(section.pop("local_model", "") or "").strip()
            if local:
                from cosmx_platform.services import celltypist_models
                try:
                    local = str(celltypist_models.model_path(local))
                except ValueError:
                    pass          # 传的已经是绝对路径时直接用
                section["model"] = local
            else:
                # 图谱选择统一交给 atlases 解析器：worker 先算好放进 ctx["atlas"]，
                # 这里只取结果；直接调用（测试/单跑）时自己解析一遍。两处各写
                # 一套映射正是历史上「肾样本用了结直肠癌图谱」的成因。
                from cosmx_platform.services import atlases
                atlas = ctx.get("atlas") or atlases.resolve_for_config(
                    section, ctx.get("tissue", ""), ctx.get("organism", ""))
                # worker 已按物种过滤过；直接调用（测试/单跑）这条路径也要过滤，
                # 否则人鼠混排的模型列表会一起传给脚本，跨物种那张必报零重叠。
                models = atlases.filter_compatible(
                    list(atlas.get("models")
                         or ([atlas["model"]] if atlas.get("model") else [])),
                    ctx.get("organism", "") or atlas.get("species", ""))
                # 只覆盖免疫区室的图谱（Immune_All_*）不该给上皮/间质簇投票：
                # 会把 T 细胞标签硬塞给上皮簇。让脚本只在免疫谱系簇上采信它们。
                comp = [m for m in (atlas.get("compartment_only") or [])
                        if m in models]
                # 官方清单之外、但本机已装的模型要传**绝对路径**：CellTypist 按名字
                # 解析时只认自己的清册，会把这类模型判成「No models match」。
                # 脚本对「是文件就按文件加载」，所以这里换路径即可。
                # 远程模式例外：那是分析服务器上的路径，传本地 Windows 绝对路径
                # 会被当模型名解析而报 "No models match"（实测 k14_full_srv2 把
                # C://Users//user//.celltypist//... 传给服务器直接失败）→ 只传文件名。
                if ctx.get("remote"):
                    models = [str(m).replace("\\", "/").rsplit("/", 1)[-1] for m in models]
                else:
                    models = [atlases.model_ref(m) for m in models]
                section["model"] = ",".join(models)
                if comp:
                    section["compartment_only"] = ",".join(comp)

        if self.name == "integration":
            section = dict(section)
            ids = section.get("dataset_ids") or cfg.dataset_ids
            section["dataset_ids"] = ids
        if self.name == "cluster":
            # 聚类脚本自带过滤阈值，必须与平台 QC 闸门保持一致，否则用户
            # 改的 min_counts 只在 QC 报告里生效、实际聚类仍用旧阈值
            section = dict(section)
            for k in ("min_counts", "min_genes", "max_pct_ctrl"):
                if (cfg.qc or {}).get(k) is not None:
                    section.setdefault(k, cfg.qc[k])
            # 质控模式（auto/fixed）也要下传：auto 让浅测序样本在固定阈值
            # 一个细胞都留不下时按分布自适应，而不是直接抛 sklearn 的栈
            mode = str((cfg.qc or {}).get("mode") or "").strip()
            if mode:
                section["qc_mode"] = mode
        if self.name == "stability":
            # 平台用 *_grid 表达梯度，旧脚本用复数参数接收逗号串
            st = dict(section)
            _ann = cfg.annotate or {}
            _g = stability_grids(cfg, st)
            section = {
                "min_counts": _g["min_counts"],
                "resolutions": _g["resolutions"],
                "n_pcs": _join(st.get("n_pcs_grid")),
                "min_margin": cfg.annotate.get("min_margin", 0.25),
                # 整合模式下网格读联合对象，抽样上限由这里下发（几千分之一的影响）
                "max_cells": st.get("max_cells", 40000),
                # 与 cluster 阶段同一 HVG 口径（大 panel 只对 n_hvg 个基因降维）
                "n_hvg": (cfg.cluster or {}).get("n_hvg", 2000),
            }
            # 谱系口径必须跟注释阶段一致：同一张组织/物种 marker 表；
            # 否则脑组织网格会拿通用八类去比，漏掉 Astrocyte/Neuron 等。
            tissue = str(_ann.get("tissue") or (ctx or {}).get("tissue") or "")
            if tissue:
                section["tissue"] = tissue
            org = str(_ann.get("organism") or "").lower()
            if org in ("human", "mouse"):
                section["species"] = org
            if _ann.get("frozen_types"):
                section["types"] = ",".join(_ann["frozen_types"])
        if self.name == "evaluate":
            # 判定阶段复用稳定性网格与标注阈值，保证两边判定口径一致
            st = cfg.stability or {}
            ev = dict(section)
            _g = stability_grids(cfg, st)
            section = {
                "grid_min_counts": _g["min_counts"],
                "grid_resolutions": _g["resolutions"],
                "grid_n_pcs": _join(st.get("n_pcs_grid")),
                "platform": ev.get("platform", ""),
                "low_cut": st.get("low_cut_pp"),
                "high_cut": st.get("high_cut_pp"),
                "min_counts": (cfg.qc or {}).get("min_counts"),
                # v2 判据需要工作点（resolution）与判据版本
                "resolution": (cfg.cluster or {}).get("resolution"),
                "stability_rule": st.get("rule", "v2"),
            }
            # 基线文件只在给出绝对路径时下传：相对路径在计算主机上不存在，
            # 留空让脚本使用自带的 code/platform_baselines.json。
            # 远程路径以 "/" 开头但在 Windows 上不是绝对路径，两种都要认。
            baselines = str(ev.get("baselines_file") or "")
            if baselines and (baselines.startswith("/") or Path(baselines).is_absolute()):
                section["baselines"] = baselines
            section = {k: v for k, v in section.items() if v not in (None, "")}
            # 稳定性阶段没跑时，评估器不能自己偷偷起一遍网格（整合模式下那
            # 意味着每样本 ×9 组重跑联合聚类）。显式告诉它「本次没有」。
            if not STAGES["stability"].enabled(cfg) and not ctx.get("_stability_csv_used"):
                section["no_stability"] = True
        section = {k: v for k, v in section.items()
                   if k not in ("enabled", "exclude_fovs")}

        # Legacy scripts accept only a subset of platform parameters.
        # Forward the whitelisted subset to avoid CLI failures.
        import yaml
        from cosmx_platform.config import get_settings
        whitelist_path = get_settings().config_dir / "script_args.yaml"
        if whitelist_path.exists():
            specs = yaml.safe_load(whitelist_path.read_text(encoding="utf-8")) or {}
            if self.script in specs:
                # 脚本已登记：即使白名单为空也严格过滤，避免把平台配置
                # （如 strict_coords）透传给不认识它的旧脚本
                spec = specs[self.script] or {}
                allowed = set(spec.get("flags", [])) | set(spec.get("values", []))
                section = {k: v for k, v in section.items() if k in allowed}
        return context_args + _flags(section) + self.extra_args
    def execute(self, cfg: AnalysisConfig, runner: AnalysisRunner,
                ctx: dict[str, str], timeout: int = 7200):
        if not self.enabled(cfg):
            from cosmx_platform.services.runner import RunResult
            return RunResult(True, "stage disabled", "", 0)
        return runner.execute(self.script, self.args(cfg, ctx), timeout)


STAGES: dict[str, Stage] = {
    "ingest": Stage("ingest", "_remote_cosmx_ingest.py", "ingest"),
    "reader": Stage("reader", "cosmx_reader.py", "reader"),
    "segmentation": Stage("segmentation", "_remote_cosmx_segmentation.py", "segmentation"),
    "integration": Stage("integration", "cosmx_integration.py", "integration"),
    "qc": Stage("qc", "cosmx_fov_qc.py", "qc"),
    "cluster": Stage("cluster", "cosmx_p1_pipeline.py", "cluster"),
    "annotate": Stage("annotate", "cosmx_annotate.py", "annotate"),
    "transfer": Stage("transfer", "cosmx_labeltransfer.py", "transfer"),
    "adjudicate": Stage("adjudicate", "cosmx_adjudicate.py", "adjudicate"),
    "stability": Stage("stability", "cosmx_stability_grid.py", "stability"),
    "evaluate": Stage("evaluate", "cosmx_evaluator.py", "evaluate"),
    "spatial_neighborhood": Stage("spatial_neighborhood", "cosmx_spatial_neighborhood.py",
                                  "spatial_neighborhood"),
}
# report is rendered locally by the platform (Jinja2), not via AnalysisRunner.


def plan_stages(cfg: AnalysisConfig) -> list[str]:
    """Stages this particular run will actually attempt, in execution order.

    Optional branches disappear from the list when disabled, so the UI flow bar
    shows what the selected run does instead of a fixed 13-step skeleton.
    ``transfer``/``stability`` stay in the list once enabled because the worker
    may still skip them at runtime (incompatible reference model, etc.).
    """
    plan: list[str] = []
    for name in STAGE_ORDER:
        if name == "report":
            plan.append(name)  # 本地渲染，不在 STAGES 里
            continue
        stage = STAGES[name]
        if name == "segmentation":
            if str(getattr(cfg.segmentation, "mode", "provided")) not in ("verify", "rerun"):
                continue
        elif name in ("integration", "cluster", "spatial_neighborhood",
                      "transfer", "stability"):
            # cluster 在整合模式下停用：不列出来，流程条才和实际执行一致
            if not stage.enabled(cfg):
                continue
        plan.append(name)
    return plan


def stage_states(cfg: AnalysisConfig, events: list[dict[str, Any]],
                 status: str, current_stage: str) -> list[dict[str, str]]:
    """Per-stage state for the flow bar of one run revision.

    Args:
        cfg: Run configuration (decides which branches exist).
        events: Rows from the repo's ``events`` table, oldest first.
        status: Run status (COMPLETED / FAILED / RUNNING / ...).
        current_stage: The run's current stage, possibly suffixed with
            ``:skipped`` / ``:present`` / ``:approved``.

    Returns:
        ``[{"name", "label", "state"}]`` where state is one of
        done / current / pending / skipped / failed.
    """
    done: set[str] = set()
    skipped: set[str] = set()
    failed: set[str] = set()
    # 修订/补丁续跑会在创建 revision 时先写一条「上一阶段:approved」，表示
    # 从下一阶段开始执行。它之前的所有阶段在本 revision 里没有自己的事件，
    # 产物是继承来的——必须和「真的重跑过」区分开，否则用户看到一条几乎全灰
    # 的流水线，会以为平台把步骤跳过了。
    reuse_before: int | None = None
    for ev in events:
        raw = str(ev.get("stage") or "")
        base, _, suffix = raw.partition(":")
        if base not in STAGES:
            continue
        ev_status = str(ev.get("status") or "")
        if suffix in ("skipped",):
            skipped.add(base)
        elif suffix == "approved":
            # 续跑标记（确认点写成 after_qc，这里进不来）
            i = STAGE_ORDER.index(base) + 1
            reuse_before = i if reuse_before is None else min(reuse_before, i)
        elif suffix in ("present",):
            done.add(base)
        elif ev_status == "FAILED":
            failed.add(base)
        elif ev_status in ("RUNNING", "WAITING_APPROVAL", "QUEUED"):
            # 同一 revision 内的续跑/重试（如 cluster:rerun）已重新开始：之前那次
            # 失败尝试不再代表当前状态，否则「失败后重跑成功、任务 COMPLETED」的
            # 流水线仍会永远标红（演示任务 breast_wtx_full_srv5 实测：聚类/注释都红）。
            failed.discard(base)
            continue  # started but not finished
        else:
            done.add(base)

    cur = str(current_stage or "").partition(":")[0]
    # 确认点写成 after_qc / after_integration，对应到刚跑完的那个阶段
    if cur.startswith("after_"):
        cur = cur[len("after_"):]
    out: list[dict[str, str]] = []
    for name in plan_stages(cfg):
        if name in failed:
            state = "failed"
        elif name in skipped:
            state = "skipped"  # 被跳过的支线即使整任务完成也要如实标灰
        elif reuse_before is not None and STAGE_ORDER.index(name) < reuse_before:
            state = "reused"   # 产物来自上一个 revision，本 revision 没重跑
        elif status == "COMPLETED":
            state = "done"
        elif name in done:
            state = "done"
        elif name == cur:
            state = "current"
        else:
            state = "pending"
        out.append({"name": name, "label": STAGE_LABELS[name], "state": state})
    return out

"""Report rendering: standard-analysis narrative with base64-embedded figures.

The report is organised by the analysis flow (QC -> clustering -> annotation
-> optional transfer/stability). Diagnostic verdicts live in a dedicated final
section and never mix into the upstream result narrative.
"""
from __future__ import annotations

import base64
import csv
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from jinja2 import Environment, FileSystemLoader, select_autoescape

from cosmx_platform.config import get_settings
from cosmx_platform.config import run_dir as run_dir_path
from cosmx_platform.schemas.analysis import RunRecord

FIG_MAP = {
    "qc_dist": r"qc_distributions\.png$",
    "fov_qc": r"(^|/)fov_qc\.png$",
    "neg_map": r"negative_control_map\.png$",
    "umap_clusters": r"umap_overview\.png$",
    "umap_annotation": r"umap_annotation\.png$",
    "marker_dotplot": r"marker_dotplot\.png$",
    "transfer_bars": r"labeltransfer_bars\.png$",
    "transfer_models": r"labeltransfer_models\.png$",
    "umap_subtype": r"umap_subtype\.png$",
    "subtype_dotplot": r"subtype_dotplot\.png$",
    "stability_grid": r"stability_grid\.png$",
    "integration_umap": r"umap_integration\.png$",
    "spatial_enrichment": r"spatial_enrichment\.png$",
    "spatial_map": r"spatial_map\.png$",
}


def _verdict_class(v: str) -> str:
    return {"REPORTABLE": "b-ok", "WITH_CAVEATS": "b-warn"}.get(v, "b-bad")


def _fmt_num(v: Any, nd: int = 1) -> str:
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return "—"


# 结果文件说明：报告里给读者一份「下载包里各文件是干什么的」索引，
# 不必逐个打开 CSV 猜用途。按具体文件名优先、目录兜底匹配。
ARTIFACT_DOCS: list[tuple[str, str]] = [
    ("report_r", "完整分析报告（本文件）"),
    ("p1/qc_distributions.png", "质控分布图：counts / genes / 负对照"),
    ("p1/umap_overview.png", "UMAP 总览：Leiden 簇与初步类型"),
    ("qc/fov_qc.csv", "逐 FOV 质控指标（低深度比例、中位 counts、负对照）"),
    ("annot/cluster_scores.csv", "簇 × 谱系的 marker 打分矩阵"),
    ("annot/cluster_top_markers.csv", "每簇的 top marker 基因"),
    ("annot/marker_dotplot.png", "Marker DotPlot"),
    ("annot/umap_annotation.png", "UMAP 最终注释与判别边距"),
    ("transfer/labeltransfer_by_cluster.csv", "参考转移的逐簇标签与置信度"),
    ("adjudicate/adjudication.csv", "逐簇裁决明细：marker 与参考标签、最终谱系、置信层级"),
    ("adjudicate/final_composition.csv", "最终谱系构成（细胞数与占比）"),
    ("integration/cluster_by_sample_pct.csv", "整合后各簇的样本构成（%）"),
    ("integration/composition_by_sample.csv", "各样本内部的谱系构成"),
    ("integration/umap_integration.png", "整合后 UMAP（按样本 / 按簇）"),
    ("spatial/spatial_enrichment.csv", "谱系对的邻域富集（log2 观测/期望、z 值）"),
    ("spatial/spatial_homophily.csv", "同型聚集：同类邻居边数与期望"),
    ("spatial/spatial_moran.csv", "谱系指示变量的 Moran 空间自相关"),
    ("spatial/neighborhood_by_cluster.csv", "每个簇的邻域构成"),
    ("spatial/spatial_map.png", "代表性 FOV 的谱系空间分布"),
    ("stability/stability_long.csv", "稳定性网格原始结果（参数点 × 谱系占比）"),
    ("stability/stability_summary.csv", "稳定性汇总：中位、极差、判定"),
    ("stability/stability_grid.png", "稳定性热图"),
    ("evaluation/evaluation.md", "诊断判定的可读版本"),
    # 扩展模块按 job 分目录，筛选时用 modules/<id>/ 前缀就能命中最新一次的产物
    ("modules/diff_expr/", "差异表达：de_genes.csv（逐基因统计）、de_interface.csv（界面 vs 内部）与火山图/热图/界面/空间四张图"),
    ("modules/segment_mosaiik/", "MOSAIK 重分割：seg_cells.csv（逐细胞几何）、边界叠加与质量图"),
    ("modules/de_between/", "样本间差异（pseudobulk）：de_between.csv（逐基因 q/logFC）、de_between_samples.csv（各样本 PCPM）与热图/散点图"),
    ("modules/ora_enrich/", "通路富集（ORA）：ora_results.csv（每条基因集的命中数与 q 值）、条形图与命中矩阵（属于探索性结果，不进结论章节）"),
    ("modules/lr_comm/", "细胞通讯：配体-受体打分、网络图与家族堆叠图"),
    ("modules/spatial_gene/", "空间可变基因：Moran's I 排名与空间图"),
    ("modules/annot_calib/", "注释阈值标定：calib_margin.csv / calib_marker_expr.csv（逐阈值曲线）与两张标定图"),
]


def _cross_pairs(rows: list[dict[str, str]], limit: int = 8) -> list[dict[str, str]]:
    """Cross-lineage pairs only, strongest first.

    「谁挨着谁」问的是异型关系；把同型对混进来会让表格看起来全是
    Epithelial–Epithelial，真正的异型互作被挤掉。
    """
    picked: list[tuple[float, dict[str, str]]] = []
    skip = {"Unresolved", "Unassigned", "Unknown", "nan", ""}
    for r in rows:
        a, b = (r.get("lineage_a") or "").strip(), (r.get("lineage_b") or "").strip()
        if not a or not b or a == b or a in skip or b in skip:
            continue
        try:
            z = abs(float(r.get("z") or 0))
        except (TypeError, ValueError):
            continue
        picked.append((z, r))
    picked.sort(key=lambda t: -t[0])
    return [dict(r) for _, r in picked[:limit]]


def _artifact_index(run_dir: Path, revision: int) -> list[dict[str, str]]:
    """List documented artifacts that actually exist in this run directory."""
    # 「结果文件」表只列随结果包（ZIP）实际交付的文件：配置/索引类 JSON、
    # 掩膜 TIF、h5ad 与压缩包都不进 ZIP（见 main._archive_dir 的 skip），
    # 把它们写进「ZIP 中的主要文件」会和实际下载内容对不上。
    skip_ext = {".json", ".tif", ".tiff", ".h5", ".h5ad", ".zarr", ".zip"}
    present: dict[str, Path] = {}
    for p in run_dir.rglob("*"):
        if p.is_file() and p.suffix.lower() not in skip_ext:
            present[p.relative_to(run_dir).as_posix()] = p
    out: list[dict[str, str]] = []
    used: set[str] = set()
    for key, desc in ARTIFACT_DOCS:
        hit = next((rel for rel in sorted(present)
                    if rel.startswith(key) or key in rel), None)
        if not hit or hit in used:
            continue
        used.add(hit)
        n = present[hit].stat().st_size
        size = f"{n} B" if n < 1024 else (
            f"{n / 1024:.0f} KB" if n < 1024 * 1024 else f"{n / 1048576:.1f} MB")
        out.append({"name": hit, "desc": desc, "size": size})
    rest = len(present) - len(used)
    if rest > 0:
        out.append({"name": f"其余 {rest} 个文件", "desc": "中间产物（逐细胞表、簇明细等）",
                    "size": "—"})
    return out


def _integrated_first(run_dir: Path) -> bool:
    """整合是否发生在聚类之前（决定报告用哪套流程措辞）。

    判断逻辑收敛在 ``services.objects.integration_mode``：只看 integration_summary
    的 enabled/status 会把「事后整合」的老任务也当成新流程，报告就会给它安上
    「没有逐样本聚类」的错误描述。
    """
    from cosmx_platform.services.objects import integration_mode

    return integration_mode(run_dir) == "first"




def _neg_view(nc: dict[str, Any]) -> dict[str, Any]:
    """负对照诊断的展示视图：把「连片 / 零散 / 全片」翻成人话，并给出后果一句话。"""
    if not nc:
        return {}
    pat = str(nc.get("pattern") or "none")
    qc = nc.get("qc") or {}
    label = {"global": "全片信噪比不足", "contiguous": "区域性（连成一块）",
             "scattered": "零散分布", "none": "未超阈值"}.get(pat, pat)
    consequence = str(nc.get("consequence") or "")
    if qc and pat == "global":
        overall = float(qc.get("overall_retention") or 0)
        consequence = f"质控后全片保留 {overall * 100:.1f}%"
        if overall < 0.10:
            consequence += "，可用细胞过少，本样本的定量与空间结论都应降级、建议重做或补样本"
    elif qc and pat in ("contiguous", "scattered"):
        share = float(qc.get("flagged_kept_share") or 0)
        consequence = (f"该区域质控后中位保留 {float(qc.get('flagged_retention') or 0) * 100:.1f}%，"
                       f"仅贡献 {share * 100:.1f}% 的有效细胞"
                       + ("；空间类分析在该区域存在空洞" if share < 0.10 else
                          "；其背景偏高会影响该区域的定量与空间解释"))
    out = dict(nc)
    out.pop("flagged_fovs", None)
    out.update({"pattern_label": label, "consequence": consequence,
                "has_qc": bool(qc), "qc_note": str(qc.get("note") or "")})
    return out


def _marker_cover_line(annotation: dict[str, Any]) -> str:
    """一句话说清「本 panel 覆盖了多少 marker、哪类因此判不出来」。

    「不可判定」有两种来源：panel 里没有这些 marker，或表达低于可检出水平。
    报告里给具体数字，读者才不至于把它读成「样本里没有这类细胞」。
    """
    cov = (annotation or {}).get("marker_coverage") or {}
    if not cov:
        return ""
    judged, excluded, short = [], [], []
    for ct, v in cov.items():
        if str(v.get("excluded") or ""):
            excluded.append(ct)
            continue
        req, present, usable = (int(v.get("requested") or 0), int(v.get("present") or 0),
                                int(v.get("usable") or 0))
        judged.append(f"{ct} {usable}/{req}")
        if usable < 2:
            why = []
            if present < 2:
                why.append(f"panel 内只有 {present} 个")
            else:
                why.append(f"panel 内 {present} 个，仅 {usable} 个达可检出水平")
            miss = list(v.get("missing") or [])
            if miss:
                why.append(f"另缺 {'、'.join(miss[:3])}")
            short.append(f"{ct}（{'；'.join(why)}）")
    bits = []
    if judged:
        bits.append("参与判定的谱系可用 marker：" + "、".join(judged))
    if short:
        bits.append("因此判不出来的：" + "；".join(short))
    if excluded:
        bits.append("按冻结白名单排除（不是数据问题）：" + "、".join(excluded))
    return "；".join(bits) + "。" if bits else ""


def _population_view(pop: dict[str, Any]) -> dict[str, Any]:
    """评估口径里的人话化：只显示 qc summary 的相对位置，不要带本机绝对路径。"""
    if not pop:
        return {}
    out = dict(pop)
    raw = str(pop.get("qc_summary") or "").replace("\\", "/")
    if raw:
        parts = [x for x in raw.split("/") if x]
        out["qc_summary_rel"] = "/".join(parts[-2:]) if len(parts) >= 2 else parts[-1]
    return out


def _load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (json.JSONDecodeError, OSError):
        return {}


def _first_json(*paths: Path) -> dict[str, Any]:
    """取第一个存在的 JSON。整合模式下 qc_summary/provenance 由 integration 写。"""
    for p in paths:
        if p.is_file():
            data = _load_json(p)
            if data:
                return data
    return {}


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    try:
        with path.open(encoding="utf-8") as fh:
            return list(csv.DictReader(fh))
    except (csv.Error, OSError):
        return []


def _cluster_conf_rows(run_dir: Path) -> list[dict[str, Any]]:
    """每簇的「最高分 / 次高分 / 边距」：回答「为什么这簇是未定类」。

    只给 label 与 margin，读者看到 Unresolved 只能猜；把两类分数摆出来，
    就能区分「两类都低（panel 没判别信息）」与「两类接近（信号像是混合）」——
    这两种情况的处置完全不同。
    """
    fixed = {"leiden", "label", "margin", "n_cells", "manual_override"}
    out: list[dict[str, Any]] = []
    for r in _read_csv(run_dir / "annot" / "cluster_scores.csv"):
        scores: dict[str, float] = {}
        for k, v in r.items():
            if k in fixed or v in ("", None):
                continue
            try:
                scores[k] = float(v)
            except (TypeError, ValueError):
                continue
        if not scores:
            continue
        top = sorted(scores.items(), key=lambda kv: -kv[1])
        s1 = top[0][1]
        s2 = top[1][1] if len(top) > 1 else None
        try:
            n = int(float(r.get("n_cells") or 0))
        except (TypeError, ValueError):
            n = 0
        out.append({
            "leiden": str(r.get("leiden") or ""),
            "label": str(r.get("label") or ""),
            "n": n,
            "top1": top[0][0], "s1": round(s1, 2),
            "top2": (top[1][0] if len(top) > 1 else ""),
            "s2": (round(s2, 2) if s2 is not None else None),
            # 边距直接用表里的值：summary 里的 cluster_margins 与它同源，
            # 但重算一遍能保证与展示的 s1/s2 自洽
            "margin": round(s1 - s2, 2) if s2 is not None else None,
            "override": bool(str(r.get("manual_override") or "0").strip() not in
                             ("", "0", "0.0")),
        })
    return out


def _calib_is_stale(calib: dict, rows: list[dict[str, Any]],
                    min_margin: float) -> bool:
    """标定产物是不是「本 revision 的」。

    三个指纹都要对得上：最小簇边距、当前阈值、已解析簇数。只比后两个不够——
    实测碰到过阈值相同、簇数也恰好相同，但边距分布完全不同的旧产物（那次的
    最小边距是 0.373，本 revision 是 0.01）。
    """
    mins = [r["margin"] for r in rows if r["margin"] is not None]
    if not mins:
        return True
    n_res = len([r for r in rows if r["label"] != "Unresolved"])
    try:
        return not (
            abs(float(calib.get("min_margin_observed")) - min(mins)) <= 0.02
            and abs(float(calib.get("current_min_margin")) - float(min_margin)) < 1e-6
            and int(calib.get("n_clusters_resolved")) == n_res)
    except (TypeError, ValueError):
        return True


def _unresolved_note(rows: list[dict[str, Any]], min_margin: float) -> str:
    """未定类簇的一句话成因（两类都低 vs 两类接近）。"""
    un = [r for r in rows if r["label"] == "Unresolved" and not r["override"]]
    if not un:
        return ""
    n_cells = sum(r["n"] for r in un)
    # 「两类都低」按 s1 判断：判不出任何谱系的簇，最高分也上不去
    low = [r for r in un if r["s1"] is not None and r["s1"] < 0.5]
    close = [r for r in un if r not in low]
    bits = [f"{len(un)} 个簇判为未定类（{n_cells:,} 个细胞）"]
    if low:
        bits.append(f"其中 {len(low)} 个簇连最高分都不足 0.5——本 panel 对这些细胞"
                    f"没有判别信息，不是样本里没有对应类型；换聚类参数也不会变好，"
                    f"可扩充 marker 表（annotate.markers）或改用覆盖该类型 marker 的面板")
    if close:
        strong = [r for r in close if (r.get("s1") or 0) >= 1.0 and (r.get("s2") or 0) >= 1.0]
        mild = [r for r in close if r not in strong]
        if strong:
            ids = "、".join(f"簇 {r['leiden']}（{r['top1']} {r['s1']:.2f} vs {r['top2']} {r['s2']:.2f}）"
                            for r in strong[:3])
            bits.append(f"其中 {len(strong)} 个簇两类得分都很强却几乎并列（{ids}）——"
                        f"同一簇里像是混合了两个谱系，常见于聚类分辨率偏低或双细胞；"
                        f"建议提高 cluster.resolution 重跑后复查，或到注释阶段人工复核该簇")
        if mild:
            bits.append(f"另 {len(mild)} 个簇最高分与次高分只差 {min_margin} 以内而得分不高——"
                        f"表达信号弱、两类都未成形，按「宁可留空」的规则不硬分；"
                        f"同样建议人工复核，必要时提高分辨率或放宽 min_margin 复查")
    return "；".join(bits) + "。"


def _collect_figures(run_dir: Path) -> dict[str, dict[str, str]]:
    """Embed intermediate PNGs under the stage they belong to."""
    figs: dict[str, dict[str, str]] = {}
    for p in sorted(run_dir.rglob("*.png")):
        key = next((k for k, pattern in FIG_MAP.items()
                    if re.search(pattern, p.as_posix())), None)
        if not key or key in figs:
            continue
        try:
            b64 = base64.b64encode(p.read_bytes()).decode("ascii")
        except OSError:
            continue
        figs[key] = {"title": p.stem.replace("_", " "), "data": b64}
    return figs


def _marker_lines(annotation: dict[str, Any]) -> list[dict[str, str]]:
    detail = annotation.get("marker_detail") or {}
    counts = annotation.get("counts") or {}
    out = []
    for lineage, info in detail.items():
        usable = (info or {}).get("usable") or []
        out.append({"lineage": str(lineage), "n": str(counts.get(lineage, "—")),
                    "markers": ", ".join(str(x) for x in usable[:10]) or "—"})
    return sorted(out, key=lambda x: -int(x["n"]) if str(x["n"]).isdigit() else 0)


SOFTWARE_LABELS = {
    "scanpy": "Scanpy", "anndata": "AnnData", "numpy": "NumPy",
    "pandas": "Pandas", "scipy": "SciPy", "scikit-learn": "scikit-learn",
    "sklearn": "scikit-learn", "umap-learn": "UMAP-learn", "umap": "UMAP",
    "leidenalg": "leidenalg", "igraph": "python-igraph",
    "harmonypy": "Harmony (harmonypy)", "celltypist": "CellTypist",
    "matplotlib": "Matplotlib", "statsmodels": "statsmodels",
    "h5py": "h5py", "squidpy": "Squidpy",
}
# 只展示参与数据分析/统计建模的软件；Web 框架、模板引擎与运行时不属于
# 影响结果解读的软件版本，放在报告里只会稀释信息。
ANALYSIS_PACKAGES = tuple(SOFTWARE_LABELS)


def _software_versions(run_dir: Path) -> list[dict[str, str]]:
    """Bioinformatics software versions actually used by this run.

    Provenance only records what the P1 stage used; integration and spatial
    modules record their own package versions, so the whole run directory is
    scanned and merged before filtering out framework/runtime packages.
    """
    versions = dict(_first_json(run_dir / "p1" / "provenance.json",
                                run_dir / "integration" / "provenance.json")
                    .get("versions") or {})
    for p in sorted(run_dir.rglob("*.json")):
        if p.name == "provenance.json":
            continue
        extra = (_load_json(p) or {}).get("versions") or {}
        if isinstance(extra, dict):
            for k, v in extra.items():
                versions.setdefault(k, v)
    out = [{"name": SOFTWARE_LABELS.get(k, k), "version": str(v)}
           for k, v in versions.items() if k in ANALYSIS_PACKAGES]
    return out


def _override_ctx(ov: dict) -> dict:
    """把人工复核压成模板好用的形状。

    summary 里是 ``{cluster: {from, to, locked}}``；Jinja 里 ``.items`` 会撞上
    dict 的 items 方法，所以这里先摊平成列表，模板只负责渲染。
    """
    changes = [{"cluster": str(k), "from": (v or {}).get("from", ""),
                "to": (v or {}).get("to", ""), "locked": bool((v or {}).get("locked"))}
               for k, v in (ov.get("items") or {}).items()]
    return {"n_overridden": int(ov.get("n_overridden") or len(changes)),
            "source": ov.get("source", ""), "changes": changes}


def _latest_module(run_dir: Path, module_id: str,
                   summary_name: str) -> dict[str, Any]:
    """扩展模块最近一次成功的结果（summary + 图 + 表）。

    直接扫 ``modules/<id>/<job_id>/`` 而不是查 ``module_jobs``：报告要能在
    库里没有记录的老任务上照样出图（产物在、记录被清过的情况真实存在）。
    按 summary 的落盘时间取最新，失败的任务不会有 summary，天然被跳过。
    """
    base = run_dir / "modules" / module_id
    if not base.is_dir():
        return {}
    cands = [p for p in base.glob(f"*/{summary_name}") if p.is_file()]
    if not cands:
        return {}
    path = max(cands, key=lambda p: p.stat().st_mtime)
    summary = _load_json(path)
    if not summary:
        return {}
    job_dir = path.parent
    figs: dict[str, dict[str, str]] = {}
    for png in sorted(job_dir.glob("*.png")):
        try:
            figs[png.stem] = {
                "title": png.stem.replace("_", " "),
                "data": base64.b64encode(png.read_bytes()).decode("ascii")}
        except OSError:
            continue
    return {"summary": summary, "figures": figs, "job_dir": job_dir.name,
            # 产物时间：引用模块结论时必须能说清「这是什么时候跑的」，
            # 否则会把上一版数据的建议当成这一次的
            "generated_at": __import__("datetime").datetime.fromtimestamp(
                path.stat().st_mtime, __import__("datetime").timezone.utc
            ).strftime("%Y-%m-%d %H:%M UTC"),
            "tables": {p.stem: _read_csv(p) for p in job_dir.glob("*.csv")}}


def _takeaways(de: dict[str, Any], seg: dict[str, Any], *,
               qc: dict, annotation: dict, composition: list[dict],
               verdict: str, transfer_usable: bool,
               spatial_s: dict, stability: list[dict]) -> list[dict[str, str]]:
    """报告开头的「一眼看完」：5–6 条能直接引用的结论。

    这里只放**有数可查**的句子（比例、阈值、是否可用），不放形容词：
    读者把这一段贴进周报也不会失真。
    """
    out: list[dict[str, str]] = []
    try:
        kept, raw = int(qc.get("n_cells_kept") or 0), int(qc.get("n_cells_raw") or 0)
        if raw:
            out.append({"k": "质控保留", "v": f"{kept:,} / {raw:,}",
                        "note": f"{kept / raw * 100:.1f}% 细胞通过阈值",
                        "tone": "ok" if kept / raw >= 0.9 else "warn"})
    except (TypeError, ValueError):
        pass
    if composition:
        named = sum(int(r.get("n") or 0) for r in composition
                    if str(r.get("lineage")) not in
                    ("Unresolved", "Unassigned", "Unknown"))
        total = sum(int(r.get("n") or 0) for r in composition) or 1
        top = max(composition, key=lambda r: int(r.get("n") or 0))
        out.append({"k": "谱系可判读", "v": f"{named / total * 100:.1f}%",
                    "note": f"最多为 {top.get('lineage')}（{top.get('pct')}%）",
                    "tone": "ok" if named / total >= 0.7 else "warn"})
    if annotation:
        thr = annotation.get("thresholds") or {}
        if thr.get("min_margin") is not None:
            out.append({"k": "未定类判据", "v": f"margin < {thr['min_margin']}",
                        "note": f"参考转移{'可作证据' if transfer_usable else '仅作方向提示'}",
                        "tone": "ok" if transfer_usable else "muted"})
    if stability:
        unstable = [s for s in stability if str(s.get("verdict")).upper()
                    in ("UNSTABLE", "SENSITIVE", "NOT_ASSAYABLE")]
        out.append({"k": "稳定性", "v": f"{len(stability) - len(unstable)}/{len(stability)} 稳健",
                    "note": "、".join(str(s.get("lineage")) for s in unstable[:3]) or "无敏感谱系",
                    "tone": "ok" if not unstable else "warn"})
    if spatial_s:
        hom = (spatial_s.get("homophily_top") or [{}])[0]
        _enr = spatial_s.get("top_enriched") or []
        # 与「未定类」的配对不算空间关系：未定类在空间上通常接近随机，
        # 与任何聚集型谱系都会呈正/负富集，属基线效应（正文也这么说）。
        _sig = [r for r in _enr
                if abs(float(r.get("z") or 0)) >= 2
                and str(r.get("lineage_a")) != str(r.get("lineage_b"))
                and "Unresolved" not in (str(r.get("lineage_a")),
                                         str(r.get("lineage_b")))]
        _note = (f"{spatial_s.get('n_edges', '—'):,} 条邻居边（半径 "
                 f"{spatial_s.get('radius_um', '—')} µm）")
        if spatial_s.get("status") == "insufficient":
            # 只有一类谱系时，「最聚集 X」会被读成组织结论；这里改成说清限制
            _note += f"；只有 {spatial_s.get('n_lineages')} 类谱系可比，异型关系无从判断"
        elif _sig:
            _r = _sig[0]
            _note += (f"；最强相邻 {_r.get('lineage_a')}–{_r.get('lineage_b')}"
                      f" z={_r.get('z')}")
        elif hom.get("lineage"):
            _note += f"；最聚集 {hom.get('lineage')} {hom.get('ratio')}×"
        out.append({"k": "空间邻域",
                    "v": f"{spatial_s.get('n_lineages', '—')} 类谱系",
                    "note": _note,
                    "tone": "muted" if spatial_s.get("status") == "insufficient"
                            else "ok"})
    if de:
        # 群 vs 其余（第 4 章，注释证据）与 界面 vs 内部（第 7 章，扩展分析）
        # 是两件事，卡片里分开写，避免读者把界面差异当成注释依据。
        up = de.get("n_sig_up") or 0
        down = de.get("n_sig_down") or 0
        note = "群 vs 其余"
        if de.get("n_interface_pairs"):
            note += f"；界面比较 {de['n_interface_pairs']} 对"
            if de.get("n_interface_sig"):
                note += f"、差异 {de['n_interface_sig']} 个"
        out.append({"k": "Marker 证据", "v": f"{up}↑ / {down}↓", "note": note,
                    "tone": "ok" if (up or down) else "muted"})
    if seg:
        cmp = seg.get("compare") or {}
        if cmp:
            out.append({"k": "重分割一致性", "v": f"IoU {cmp.get('median_iou', '—')}",
                        "note": f"{seg.get('n_cells', '—')} 个细胞 vs 官方 "
                                f"{cmp.get('n_ref', '—')}；后端 {seg.get('backend', '—')}",
                        "tone": "ok" if float(cmp.get("median_iou") or 0) >= 0.5 else "warn"})
    out.append({"k": "总体判定",
                "v": {"REPORTABLE": "可报告", "WITH_CAVEATS": "有保留",
                      "NOT_REPORTABLE": "不可报告"}.get(str(verdict), str(verdict)),
                "note": "所有质量闸门通过" if verdict == "REPORTABLE" else "存在需人工确认的闸门",
                "tone": "ok" if verdict == "REPORTABLE" else "warn"})
    return out


def _partial_en_banner(left: int, total: int) -> str:
    """英文版没翻全时卷首的说明。

    为什么必须提示：未配置大模型时磁盘缓存只覆盖历史出现过的句子，本任务特有
    的段落（带样本名与数字）全部落空，报告会成为「半中半英」。以前这种文件
    照样写成 ``report_r<N>_en.html``，读者无从判断哪一句是漏译。

    为什么只写英文：这份文件就是英文版，中文读者看中文版即可；而「英文版残留
    中文」的自检按汉字计数，提示里带中文会让它一直报红。
    """
    return (
        '<div class="note"><strong>This English edition is incomplete.</strong> '
        f'{left} of {total} text blocks could not be translated: no translation '
        'model is configured on this instance, so those blocks keep the original '
        'Chinese. Figures, tables and every number are unaffected. Configure a '
        'translation model and regenerate for a complete English edition.</div>')


def _qc_official_band(qc: dict[str, Any] | None,
                      n_genes: Any = None) -> dict[str, Any] | None:
    """官方 CosMx 教程的 QC 分档参考 vs 本次阈值与删除率（给第 2 章展示）。

    新任务由 ``cosmx_p1_pipeline`` 直接把 panel_class / official_qc_band /
    removal_share 等字段写进 ``qc_summary.json``；老任务没有这些字段，这里按
    同一套分档（按 panel 基因数：1K 20–50、6K 50–100、WTx 100–200）从 qc 里
    已有的数值补算。只用于展示口径，不改任何阈值。
    """
    if not qc or not isinstance(qc, dict):
        return None
    thr = qc.get("thresholds") or {}
    try:
        mc = float(thr.get("min_counts"))
    except (TypeError, ValueError):
        return None
    band = qc.get("official_qc_band")
    if isinstance(band, (list, tuple)) and len(band) == 2:
        try:
            lo, hi = float(band[0]), float(band[1])
        except (TypeError, ValueError):
            return None
        in_band = qc.get("threshold_in_official_band")
        within_cap = qc.get("removal_within_official_cap")
        removal = qc.get("removal_share")
    else:
        try:
            ng = int(qc.get("n_genes") or n_genes)
        except (TypeError, ValueError):
            return None
        lo, hi = ((20.0, 50.0) if ng <= 1500 else
                  (50.0, 100.0) if ng <= 10000 else (100.0, 200.0))
        in_band = None
        within_cap = None
        removal = None
        try:
            raw, kept = float(qc.get("n_cells_raw")), float(qc.get("n_cells_kept"))
        except (TypeError, ValueError):
            raw = kept = 0.0
        if raw > 0 and kept >= 0:
            removal = 1.0 - kept / raw
    if in_band is None:
        in_band = lo <= mc <= hi
    try:
        removal_f = float(removal)
    except (TypeError, ValueError):
        return None
    if within_cap is None:
        within_cap = removal_f <= 0.10
    pct = removal_f * 100.0
    return {
        "min_counts": int(mc) if mc.is_integer() else round(mc, 1),
        # 很低的删除率用两位小数，避免 0.08% 被写成 0.1%
        "removal_pct": f"{pct:.2f}" if pct < 1 else f"{pct:.1f}",
        "in_band": bool(in_band),
        "within_cap": bool(within_cap),
    }


def render_report(rec: RunRecord, language: str | None = None) -> Path:
    """Render one run revision to a self-contained HTML file.

    Args:
        rec: Run record with status REPORTING or COMPLETED.
        language: Override the run's configured language (``zh`` / ``en``).
            Passing ``en`` on a Chinese run writes a separate
            ``report_r<N>_en.html`` instead of overwriting the Chinese one, so
            one run can carry both versions.

    Returns:
        Path to the generated HTML file.
    """
    lang = str(language or rec.config.language or "zh").lower()
    if not lang.startswith("en"):
        lang = "zh"
    s = get_settings()
    tpl_dir = Path(__file__).resolve().parents[1] / "templates"
    env = Environment(loader=FileSystemLoader(tpl_dir),
                      # 模板文件是 *.html.j2，select_autoescape 默认只认 html/htm/xml，
                      # 不显式补 j2 会导致整个报告不转义：诊断原因里的「< 100」
                      # 会被浏览器当成标签，句子后半截直接消失。
                      autoescape=select_autoescape(["html", "htm", "xml", "j2"]))
    # Unresolved 在表里单独说明，避免读者误以为它是一个真实细胞类型
    env.filters["lineage"] = lambda v: "未定类" if str(v) in (
        "Unresolved", "Unassigned", "Unknown", "nan", "") else v
    # 判定枚举统一显示中文，避免同一表里出现 UNSTABLE / unstable 混排
    env.filters["verdict_label"] = lambda v: {
        "ROBUST": "稳健", "SENSITIVE": "敏感", "UNSTABLE": "不稳定",
        "NOT_ASSAYABLE": "不可评估"}.get(str(v).upper(), str(v))
    env.filters["level_label"] = lambda v: {
        "PASS": "通过", "WARN": "警告", "BLOCK": "阻断",
        "UNKNOWN": "未知"}.get(str(v).upper(), str(v))
    # 总体判定是报告里最先被读到的一句话，不能只留英文枚举。
    # 中文在前、原码在后（原码与 evaluation.json、接口返回一致，便于对账）。
    env.filters["verdict_badge"] = lambda v: {
        "REPORTABLE": "可报告", "WITH_CAVEATS": "有保留",
        "NOT_REPORTABLE": "不可报告"}.get(str(v).upper(), str(v))
    # 闸门原因形如 "SAMPLE_COVERAGE: 未找到 FOVindexing.csv"：把枚举码摘出来
    # 单独成标签，正文只留人话。码本身要保留——它与 evaluation.json 逐条对应。
    env.filters["reason_code"] = lambda v: (
        str(v).split(":", 1)[0] if ":" in str(v) and
        str(v).split(":", 1)[0].replace("_", "").isalnum() and
        str(v).split(":", 1)[0].isupper() else "")
    env.filters["reason_text"] = lambda v: (
        str(v).split(":", 1)[1].strip() if
        str(v).split(":", 1)[0].replace("_", "").isalnum() and
        ":" in str(v) and str(v).split(":", 1)[0].isupper() else str(v))
    tpl = env.get_template("report.html.j2")

    run_dir = run_dir_path(rec.run_id, s)
    # The evaluator writes into runs/<id>/evaluation/; accept both layouts.
    # 两处都有时取较新的一份，避免补跑后仍读到旧的判定结论。
    _eval_cands = [p for p in (run_dir / "evaluation" / "evaluation.json",
                               run_dir / f"evaluation_r{rec.revision}.json") if p.exists()]
    evaluation = _load_json(max(_eval_cands, key=lambda p: p.stat().st_mtime)) \
        if _eval_cands else {}
    qc = _first_json(run_dir / "p1" / "qc_summary.json",
                     run_dir / "integration" / "qc_summary.json")
    fov = _load_json(run_dir / "qc" / "fov_qc_summary.json")
    annotation = _load_json(run_dir / "annot" / "annotation_summary.json")
    transfer = _load_json(run_dir / "transfer" / "labeltransfer_summary.json")
    if transfer.get("model"):
        # 老产物把模型绝对路径写进 model（C:\Users\...\.celltypist\...），
        # 报告里直接展示等于把开发机的目录结构给读者看。只显示文件名，
        # 原值留在 model_raw 里；新脚本已直接写 basename。
        _raw_model = str(transfer["model"])
        transfer["model_raw"] = _raw_model
        # 用字符串切分而不是 Path().name：报告可能在 Linux 上读一份 Windows
        # 产物，Path 只认本机分隔符，会把整条 `C:\...\x.pkl` 当成一个文件名。
        transfer["model"] = ", ".join(
            x.strip().replace("\\", "/").rsplit("/", 1)[-1]
            for x in _raw_model.split(",") if x.strip())
    # 图谱选择单独落盘（新任务由 worker 写）；旧任务没有这个文件时按
    # summary 里的模型名现算匹配等级，报告里照样能说清「这图谱配不配」。
    atlas = _load_json(run_dir / "transfer" / "atlas_choice.json") or None
    if atlas is None and transfer:
        try:
            from cosmx_platform.services import atlases
            from cosmx_platform.services.samples import load_samples
            _reg = load_samples()
            _smp = None
            for _sid in (rec.dataset_ids or []):
                if _sid in _reg:
                    _smp = _reg[_sid]
                    break
            atlas = atlases.resolve(
                tissue=getattr(_smp, "tissue", "") if _smp else "",
                organism=(getattr(_smp, "organism", "") if _smp else "")
                or str(transfer.get("panel_species") or ""),
                explicit=str(transfer.get("model") or ""))
        except Exception:  # noqa: BLE001 - 说明性信息，取不到就不显示
            atlas = None
    stab_meta = _load_json(run_dir / "stability" / "stability_meta.json")
    integration_s = _load_json(run_dir / "integration" / "integration_summary.json")
    # 同平台参考核对（scripts/ref_check.py 产出）：只用于粗谱系交叉核对，
    # 不参与裁决。这里补上模板要用的极值，免得在 Jinja 里算。
    # 接入契约（ingest 阶段写、sync 拉回）：这个目录来自哪个平台、panel 多大
    from cosmx_platform.services import intake as intake_mod

    _man = intake_mod.load(run_dir)
    intake_v = intake_mod.view(_man)
    # 本 panel 在这份组织上的分辨率上界：数字与名单都来自 manifest，
    # 平台只取用不重算，避免与注释阶段的口径分叉。
    resolution_v = intake_mod.resolution(
        _man,
        str((annotation or {}).get("tissue")
            or (rec.config.annotate or {}).get("tissue") or ""),
        str((annotation or {}).get("species") or "human"))
    # panel 档位 × 本任务分布的阈值匹配（只看比值，不给固定推荐值）
    from cosmx_platform.services import panel_profile as panel_profile_mod

    _pf = panel_profile_mod.assess(
        (intake_v or {}).get("n_genes"),
        (qc or {}).get("median_counts_raw"),
        (qc or {}).get("median_genes_raw"),
        ((qc or {}).get("thresholds") or {}).get("min_counts"),
        ((qc or {}).get("thresholds") or {}).get("min_genes"))
    refcheck = _load_json(run_dir / "reference_check.json")
    # 生成式后验（scripts/posterior_typing.py）：实验性，只按簇看，不参与裁决
    post_typing = _load_json(run_dir / "posterior_typing.json")
    lineage_conf: dict[str, Any] = {}
    if refcheck:
        _gaps = [float(c.get("gap") or 0) for c in (refcheck.get("clusters") or [])]
        refcheck["gap_min"] = round(min(_gaps), 3) if _gaps else 0
        refcheck["gap_max"] = round(max(_gaps), 3) if _gaps else 0
    spatial_s = _load_json(run_dir / "spatial" / "spatial_summary.json")
    integration_matrix = _read_csv(run_dir / "integration" / "cluster_by_sample_pct.csv")
    spatial_pairs = _read_csv(run_dir / "spatial" / "spatial_enrichment.csv")
    spatial_hom = _read_csv(run_dir / "spatial" / "spatial_homophily.csv")
    spatial_moran = _read_csv(run_dir / "spatial" / "spatial_moran.csv")

    composition = [
        {"lineage": r.get("final", "—"), "n": r.get("n", "—"),
         "pct": r.get("pct", "—")}
        for r in _read_csv(run_dir / "adjudicate" / "final_composition.csv")
    ]
    if not composition:
        composition = [
            {"lineage": r.get("lineage", "—"), "n": "—", "pct": r.get("median", "—")}
            for r in _read_csv(run_dir / "stability" / "stability_summary.csv")
        ]
    # 稳定性结论以 evaluator 的输出为准：它带 median<1% 判「不可评估」的规则，
    # 与诊断章节用的是同一份判定；直接读 stability_summary.csv 会出现
    # 同一谱系在第 8 章写 sensitive、第 9 章写 NOT_ASSAYABLE 的矛盾。
    stability = [
        {"lineage": r.get("lineage", "—"),
         "median": _fmt_num(r.get("median"), 1),
         "min": _fmt_num(r.get("min"), 1),
         "max": _fmt_num(r.get("max"), 1),
         "range": _fmt_num(r.get("range"), 1),
         "verdict": r.get("verdict", "—")}
        for r in (evaluation.get("stability") or [])
    ] or [
        {"lineage": r.get("lineage", "—"), "median": r.get("median", "—"),
         "min": r.get("min", "—"), "max": r.get("max", "—"),
         "range": r.get("range", "—"), "verdict": r.get("verdict", "—")}
        for r in _read_csv(run_dir / "stability" / "stability_summary.csv")
    ]

    # 细胞数在各章口径不同（原始 / QC / 注释 / 已定谱系），概览里给一条漏斗，
    # 否则读者会以为注释章与质控章的细胞数互相打架。
    n_annot = int(annotation.get("n_cells") or 0)
    n_named = sum(int(r.get("n") or 0) for r in composition
                  if str(r.get("lineage")) not in ("Unresolved", "Unassigned", "Unknown"))
    cell_flow = [{"label": "原始细胞", "n": qc.get("n_cells_raw") or "—", "note": "读取到的全部细胞"}]
    if qc.get("n_cells_kept"):
        cell_flow.append({"label": "质控保留", "n": qc["n_cells_kept"],
                          "note": f"min_counts={qc.get('thresholds', {}).get('min_counts', '—')}"
                                  f"、max_pct_ctrl={qc.get('thresholds', {}).get('max_pct_ctrl', '—')}%"})
    if n_annot and n_annot != int(qc.get("n_cells_kept") or 0):
        cell_flow.append({"label": "参与注释", "n": n_annot,
                          "note": "进入注释与裁决的细胞"})
    if n_named:
        cell_flow.append({"label": "已定谱系", "n": n_named,
                          "note": "裁决后给出明确谱系，进入构成统计"})

    artifacts = _artifact_index(run_dir, rec.revision)

    # 参考转移是否具备裁决力：模型与 panel 的基因重叠太少、或簇级 marker
    # 标签缺失时，转移结果与 marker 的「不一致」是无意义的比较，必须标出来，
    # 否则报告会显示成「两种方法全部冲突」。
    _by = transfer.get("by_cluster") or []
    _labeled = sum(1 for b in _by
                   if str(b.get("marker_label") or "").strip()
                   not in ("", "Unassigned", "None", "nan"))
    # 覆盖率要按 panel 算：判「参考能不能用」看的是 panel 里有多少基因被参考覆盖。
    # 早先用 n_overlap / n_model_features，1k panel 对上 1 万基因的图谱永远只有
    # 7.8%，读者会读成「panel 太小 / 参考不匹配」，而实际是 panel 的 80.9% 都被覆盖。
    # 老摘要没有 n_panel_genes 时才退回模型覆盖率，文案会说明是哪一种口径。
    _n_panel = float(transfer.get("n_panel_genes") or 0)
    _n_ov = float(transfer.get("n_overlap") or 0)
    _n_model = float(transfer.get("n_model_features") or 0)
    _coverage = (_n_ov / _n_panel) if _n_panel else 0.0
    _model_cov = (_n_ov / _n_model) if _n_model else 0.0
    _conf = float(transfer.get("median_cell_confidence") or 0)
    # 图谱与组织根本不匹配时，就算置信度侥幸过线也不能当裁决证据：
    # 结直肠癌图谱投影到肾样本，30% 的 share 只说明「这些基因在肠上皮里
    # 高表达」，不说明这批细胞是肠上皮。
    _atlas_ok = bool((atlas or {}).get("evidence_ok", True))
    # 覆盖率判据看「共有基因的绝对数量」：≥500 个共有基因就够做粗谱系核对。
    # 只按「占 panel 比例」会把 6K panel 的 1879 个共有基因（比 1K 全 panel
    # 还多）判成「覆盖 29.9% 不可用」——那一步把 6K 的转移挡在门外，而它的
    # 簇级一致率 61.5%、引入后与厂商标签一致率从 73% 升到 88.9%。
    # 比例口径只留给基因数很少的小 panel（≥50% 也算可用）。
    _cov_ok = (_n_ov >= 500) or ((_coverage >= 0.5) if _n_panel else (_model_cov >= 0.2))
    transfer_usable = bool(_labeled) and _conf >= 0.2 and _cov_ok and _atlas_ok
    transfer_note = ""
    if transfer and not transfer_usable:
        bits = []
        # 图谱压根不存在 / 加载失败时，后面那些「重叠多少、置信度多低」都是
        # 没有意义的数字（全是 0，还会把「0/0 重叠」当成诊断结论）。这种情况
        # 只说真正的原因，不再堆数字。
        skipped = str(transfer.get("skipped_reason") or "").strip()
        if skipped:
            bits.append(skipped)
        else:
            if not _atlas_ok and atlas:
                bits.append(str(atlas.get("reason") or "参考图谱与样本组织不匹配"))
            if not _cov_ok:
                if _n_panel:
                    bits.append(f"参考模型与本 panel 只有 {_n_ov:.0f} 个共有基因"
                                f"（占 panel {_n_panel:.0f} 个的 {_coverage * 100:.1f}%），"
                                f"不足 500 个")
                else:
                    bits.append(f"参考模型的 {_n_model:.0f} 个基因里只有 {_n_ov:.0f} "
                                f"个在本 panel 内（{_model_cov * 100:.1f}%）")
            if _conf < 0.2:
                bits.append(f"细胞中位置信度仅 {_conf:.3f}")
            if not _labeled:
                bits.append("转移结果里没有任何簇拿到参考标签")
        transfer_note = "；".join(bits)

    verdict = evaluation.get("overall_verdict", "WITH_CAVEATS")
    # 注释覆盖面与亚型：报告里必须解释「为什么有些谱系一个都没有」「为什么
    # 没有细分到亚型」，否则读者会把 panel 的可测性限制当成生物学结论。
    _sub_rows = _read_csv(run_dir / "annot" / "subtype_counts.csv")
    subtype_counts: list[dict[str, Any]] = []
    n_unspecified = 0
    for r in _sub_rows:
        try:
            n = int(float(r.get("n_cells") or 0))
        except ValueError:
            n = 0
        name = str(r.get("celltype_subtype") or "")
        if not name or not n:
            continue
        flag = r.get("is_subtype")
        real = (str(flag) in ("1", "True", "true") if flag not in (None, "")
                else not (name == "Unresolved" or name.endswith("_unspecified")
                          or name.startswith("Unresolved_")))
        if real:
            subtype_counts.append({"subtype": name,
                                   "parent": r.get("parent", ""), "n": n})
        else:
            n_unspecified += n
    subtype_counts.sort(key=lambda d: -d["n"])
    _sub = annotation.get("subtype") or {}
    _cov = _sub.get("coverage") or {}
    _parents = _cov.get("parents") or {}
    sub_measurable = [f"{p}/{k}" for p, subs in _parents.items()
                      for k, v in subs.items() if v.get("measurable")]
    sub_gaps = [k for p, subs in _parents.items()
                for k, v in subs.items() if not v.get("measurable")]
    # 人工复核是否真的落到了最终结论上。改名只在注释阶段生效（写回
    # cluster_scores.csv 的 label 列，裁决再把它当 marker_label 用）；如果裁决
    # 阶段又按别的证据改回去，报告里必须看得见——否则就是「改了像没改」，
    # 而读者只会看到构成表和人工复核表对不上。
    _ov = annotation.get("manual_override") or {}
    _ov_items = _ov.get("items") or {}
    _adj_final = {}
    for _r in _read_csv(run_dir / "adjudicate" / "adjudication.csv"):
        _cid = str(_r.get("leiden") or _r.get("cluster") or "").strip()
        if _cid:
            _adj_final[_cid] = str(_r.get("final") or "").strip()
    ov_lost = []
    for _cid, _item in _ov_items.items():
        _want = str((_item or {}).get("to") or "").strip()
        _got = _adj_final.get(str(_cid).strip())
        if _got is not None and _want and _got != _want:
            ov_lost.append({"cluster": str(_cid), "want": _want, "final": _got})
    review = {
        "n_overridden": int(_ov.get("n_overridden") or len(_ov_items)),
        "n_locked": len(_ov.get("locked") or []),
        "n_lost": len(ov_lost),
        "lost": ov_lost,
    }

    annot_extra = {
        "species": annotation.get("species", ""),
        "tissue": annotation.get("tissue", ""),        "detectability": annotation.get("detectability") or {},
        "thresholds": annotation.get("thresholds") or {},
        "assayable": annotation.get("assayable_types") or {},
        "not_assayable": annotation.get("not_assayable_types") or {},
        "subtype_counts": subtype_counts,
        "n_unspecified": n_unspecified,
        "subtype_measurable": len(sub_measurable),
        "subtype_total": len(sub_measurable) + len(sub_gaps),
        "subtype_gaps": sub_gaps,
        # 只有一种亚型可测的父谱系：用单侧阈值判的，命中/未命中都要能对账
        "single_subtype": [{"parent": p, "subtype": v.get("subtype") or "",
                            "n_assigned": len(v.get("assigned") or []),
                            "n_clusters": len(v.get("z_by_cluster") or {})}
                           for p, v in sorted(
                               (_sub.get("single_candidate") or {}).items())],
        # 组织级父谱系 / 人工复核 / 空间平滑：都要在报告里留痕，否则读者无法
        # 区分「算法判的」「人改的」和「为了出图平滑过的」
        "tissue_lineages": annotation.get("tissue_lineages") or [],
        "override": _override_ctx(annotation.get("manual_override") or {}),
        # 人工复核的回执：改了几个簇、锁定几个、有没有落到最终结论
        "review": review,
        "smoothing": annotation.get("spatial_smoothing") or {},
        # 自定义 marker 表：报告里必须说清哪些类型的判定依据是用户给的
        "custom_markers": annotation.get("custom_markers") or {},
    }
    # 裁决方法：marker_only 表示用户主动跳过了参考转移（不是图谱跑挂），
    # 两者的写法完全不同，报告不能混在一起讲
    _adj_sum = _load_json(run_dir / "adjudicate" / "adjudication_summary.json") or {}
    adj_s = {
        "mode": str(_adj_sum.get("mode") or
                    ("marker_only" if _adj_sum.get("marker_only") else "dual")),
        "marker_only": bool(_adj_sum.get("marker_only")
                            or str(_adj_sum.get("mode") or "") == "marker_only"),
        # 参考转移未产出/未参与时，adjudicate 仍会写出 marker 结论；报告不能
        # 因为 transfer 章存在就把它说成「两法合并」。
        "transfer_used": bool(_adj_sum.get("transfer_used", bool(transfer))),
    }
    # 三层证据合并成「谱系可信度」：marker 裁决 + 同平台相关核对 + 生成模型后验。
    # 三种方法证据强度不同，按规则判 supported/conflict/mixed，不做多数投票。
    if adj_s:
        from cosmx_platform.services.lineage import combine, coarse as _coarse

        _adj_rows = _read_csv(run_dir / "adjudicate" / "adjudication.csv")
        _ref = {str(c.get("leiden")): c for c in (refcheck.get("clusters") or [])}
        _post = {str(c.get("leiden")): c for c in (post_typing.get("clusters") or [])}
        _rows, _counts = [], {"supported": 0, "conflict": 0, "mixed": 0,
                              "unassigned": 0, "unverified": 0}
        for r in _adj_rows:
            k = str(r.get("leiden") or "")
            mk = str(r.get("final") or "")
            refs = []
            if _ref.get(k):
                refs.append(str(_ref[k].get("coarse") or _coarse(_ref[k].get("top"))))
            if _post.get(k):
                refs.append(str(_post[k].get("coarse") or _coarse(_post[k].get("top"))))
            st = combine(mk, refs)
            _counts[st] = _counts.get(st, 0) + 1
            if st != "supported":
                _rows.append({"leiden": k, "n": int(float(r.get("n") or 0)),
                              "marker": mk or "—",
                              "ref": refs[0] if refs else "—",
                              "post": refs[1] if len(refs) > 1 else "—",
                              "status": st})
        _order = {"conflict": 0, "mixed": 1, "unassigned": 2, "unverified": 3}
        _rows.sort(key=lambda r: (_order.get(r["status"], 9), -r["n"]))
        lineage_conf = {"counts": _counts, "rows": _rows,
                        "n_clusters": len(_adj_rows),
                        "n_methods": int(bool(_ref)) + int(bool(_post))}

    # 扩展分析模块的产物：只有真的跑过才有内容，没跑就整章不出现
    de_mod = _latest_module(run_dir, "diff_expr", "de_summary.json")
    seg_mod = _latest_module(run_dir, "segment_mosaiik", "seg_summary.json")
    calib_mod = _latest_module(run_dir, "annot_calib", "calib_summary.json")
    deb_mod = _latest_module(run_dir, "de_between", "de_summary.json")
    de_s = de_mod.get("summary") or {}
    seg_s = seg_mod.get("summary") or {}
    calib_s = dict(calib_mod.get("summary") or {})
    deb_s = deb_mod.get("summary") or {}
    # 簇级打分表只读一次：模板既要逐簇列分数，也要一句话成因
    _cconf = _cluster_conf_rows(run_dir)
    _min_margin = float((annotation.get("thresholds") or {}).get("min_margin") or 0.25)
    if calib_s:
        # 标定产物可能在**别的 revision** 上跑过（实测演示任务里那份是 2026-12-06
        # 的，簇边距与现在完全不同）。带上产物时间；阈值或已解析簇数对不上就标
        # 陈旧，报告里明说「不要当作本 revision 的结论」。
        calib_s["generated_at"] = calib_mod.get("generated_at")
        calib_s["stale"] = _calib_is_stale(calib_s, _cconf, _min_margin)
    _msweep = dict(annotation.get("margin_sweep") or {})
    if _msweep:
        # 把 {类型: {阈值: 占比}} 摊平成「一行一个阈值」，模板才能直接渲染成表；
        # 未定类排在最后：它是「没判出来」的量，不是一种细胞类型。
        _types = [t for t in (_msweep.get("pct_by_type") or {})
                  if t != "Unresolved"] + ["Unresolved"]
        _pct = _msweep.get("pct_by_type") or {}
        _msweep["types"] = _types
        _msweep["table"] = [
            {"margin": r.get("min_margin"),
             "pct": [float((_pct.get(t) or {}).get(f"{float(r.get('min_margin')):g}") or 0.0)
                     for t in _types]}
            for r in (_msweep.get("rows") or [])]
    cconf_note = _unresolved_note(_cconf, _min_margin)
    takeaways = _takeaways(de_s, seg_s, qc=qc, annotation=annotation,
                           composition=composition, verdict=verdict,
                           transfer_usable=transfer_usable,
                           spatial_s=spatial_s, stability=stability)

    html = tpl.render(
        run_id=rec.run_id, revision=rec.revision,
        # 报告是给人看的：ISO 带微秒的时间戳（2026-12-04T14:33:19.154420+00:00）
        # 只在机器间传才有意义，读者只需要知道「哪天几点」
        generated_at=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        year=datetime.now(timezone.utc).year,
        language=lang,
        purpose=rec.config.purpose.value,
        confirm_mode=rec.config.confirm_mode,
        random_seed=rec.config.random_seed,
        dataset_ids=rec.dataset_ids,
        n_cells=qc.get("n_cells_kept", evaluation.get("n_cells", "—")),
        n_cells_raw=qc.get("n_cells_raw", "—"),
        n_fov=fov.get("n_fov", evaluation.get("n_fov", "—")),
        qc=qc, fov=fov, annotation=annotation,
        cluster_labels=annotation.get("cluster_labels") or {},
        cluster_margins=annotation.get("cluster_margins") or {},
        cluster_conf=_cconf,
        unresolved_note=cconf_note,
        margin_sweep=_msweep,
        marker_lines=_marker_lines(annotation),
        composition=composition, stability=stability, stab_meta=stab_meta,
        stab_v2=evaluation.get("stability_v2") or {},
        cell_flow=cell_flow, artifacts=artifacts,
        integration_s=integration_s, integration_matrix=integration_matrix,
        refcheck=refcheck, post_typing=post_typing, lineage_conf=lineage_conf,
        intake=intake_v,
        resolution=resolution_v,
        panel_profile=_pf,
        qc_band=_qc_official_band(qc, _pf.get("n_genes")),
        marker_cover=_marker_cover_line(annotation),
        # 第 7 章只在「阈值与 panel 明显不匹配」时提一句；正常情况留给第 2 章讲
        panel_hint=_pf.get("warn") or "", 
        spatial_s=spatial_s, spatial_pairs=spatial_pairs,
        spatial_hom=spatial_hom, spatial_moran=spatial_moran,
        spatial_cross=_cross_pairs(spatial_pairs),
        transfer=transfer, figures=_collect_figures(run_dir),
        transfer_usable=transfer_usable, transfer_note=transfer_note,
        atlas=atlas, annot_extra=annot_extra, adj=adj_s,
        verdict=verdict, verdict_class=_verdict_class(verdict),
        population=_population_view(evaluation.get("population") or {}),
        neg=_neg_view(evaluation.get("negative_control") or {}),
        reasons=evaluation.get("reasons") or [],
        gates=evaluation.get("gates") or [],
        eval_thresholds=evaluation.get("thresholds") or {},
        integration=rec.config.integration.model_dump(),
        integrated=bool(_integrated_first(run_dir)),
        integrated_late=bool((integration_s or {}).get("enabled")
                             and (integration_s or {}).get("status") == "ok"
                             and not _integrated_first(run_dir)),
        spatial=rec.config.spatial_neighborhood,
        segmentation=rec.config.segmentation.model_dump(),
        cluster_cfg=rec.config.cluster or {},
        software=_software_versions(run_dir),
        takeaways=takeaways,
        de=de_s, de_figs=(de_mod.get("figures") or {}),
        de_tables=(de_mod.get("tables") or {}),
        de_job=de_mod.get("job_dir", ""),
        seg=seg_s, seg_figs=(seg_mod.get("figures") or {}),
        seg_job=seg_mod.get("job_dir", ""),
        deb=deb_s, deb_figs=(deb_mod.get("figures") or {}),
        deb_job=deb_mod.get("job_dir", ""),
        calib=calib_s, calib_figs=(calib_mod.get("figures") or {}),
        calib_job=calib_mod.get("job_dir", ""),
    )
    out = run_dir / (f"report_r{rec.revision}.html" if lang == "zh"
                     else f"report_r{rec.revision}_{lang}.html")
    out.parent.mkdir(parents=True, exist_ok=True)

    # 目录在渲染后才生成：章节是条件渲染的（没有参考转移就没有那一章），
    # 先渲染再从 HTML 里抓 h2，目录与正文就不可能对不上。
    # 正文卷首那份两列目录给打印用（侧栏在打印时隐藏），左侧常驻目录给屏幕用。
    items = re.findall(r'<h2 id="(s\d+)">(\d+)\. ([^<]+)</h2>', html)
    toc = "".join(
        f'<a href="#{anchor}"><span class="n">{num}</span>{title}</a>'
        for anchor, num, title in items)
    side = "".join(
        f'<a href="#{anchor}"><span class="n">{num}</span><span>{title}</span></a>'
        for anchor, num, title in items)
    html = html.replace("<!--TOC-->", toc).replace("<!--TOCSIDE-->", side)

    # 语言在配置里选 en 时出英文报告。翻译放在目录替换之后：目录项也是文本节点，
    # 一起翻才不会出现「侧栏中文、正文英文」。译文有磁盘缓存，同一句永远同一个译法。
    if lang != "zh":
        from cosmx_platform.services.report_i18n import translate_html

        cov: dict[str, int] = {}
        html = translate_html(html, coverage=cov)
        # 未配置大模型时缓存只覆盖历史句子，本任务特有的段落（带样本名与数字）
        # 全部落空 → 报告变成「半中半英」。以前这种文件照样写成 _en.html，
        # 读者以为整份都翻了；现在在卷首明说，并把未译条数报出来。
        if cov.get("zh_left"):
            banner = _partial_en_banner(int(cov["zh_left"]),
                                        int(cov.get("targets") or 0))
            html = re.sub(r"(<body[^>]*>)", lambda m: m.group(1) + banner,
                          html, count=1)

    out.write_text(html, encoding="utf-8")

    # Full config snapshot is delivered as a separate file in the result ZIP,
    # not inlined into the report (readers only need the key-parameter table).
    snapshot = {
        "run_id": rec.run_id,
        "revision": rec.revision,
        "dataset_ids": rec.dataset_ids,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "config": rec.config.model_dump(mode="json"),
    }
    (run_dir / f"config_r{rec.revision}.json").write_text(
        json.dumps(snapshot, ensure_ascii=False, indent=2), encoding="utf-8")
    return out

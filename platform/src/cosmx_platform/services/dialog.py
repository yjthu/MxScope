"""Natural-language intent parser for the dialog panel.

Rule-based by design: deterministic, testable, and no API key required. An
external LLM can later replace this module without touching the API contract.
"""
from __future__ import annotations

import json
import re
from typing import Any

from cosmx_platform.schemas.dialog import IntentType

STAGE_HINTS = {
    "qc": ["质控", "过滤", "低深度", "counts"],
    "cluster": ["聚类", "分辨率", "resolution", "umap"],
    "annotate": ["注释", "marker", "类型", "谱系"],
    "integration": ["整合", "合并", "批次", "harmony", "scvi"],
    "spatial_neighborhood": ["空间邻域", "邻域", "空间"],
    "segmentation": ["分割", "cellpose", "重分割"],
}


def parse_prompt(text: str, datasets: list[str] | None = None) -> dict[str, Any]:
    """Translate a Chinese/English prompt into validated intent patches.

    Args:
        text: User message.
        datasets: Currently available dataset ids, used to resolve names.

    Returns:
        Dict with patches, a human-readable summary, and the matched stage.
    """
    low = text.lower()
    patches: list[dict[str, Any]] = []
    hints: list[str] = []

    # Integration on/off (put before the sample rule: "关闭整合" must not be
    # mistaken for a sample-selection request).
    if re.search(r"(关掉|关闭|取消|不用|不启用|禁用|停止|去掉).{0,8}整合|整合.{0,4}(关掉|关闭|取消|不用|禁用)", text):
        patches.append({"intent": IntentType.TOGGLE_INTEGRATION.value, "value": False})
        hints.append("关闭多样本整合")
    elif re.search(r"(开启|启用|打开|使用|加上).{0,6}整合", text):
        patches.append({"intent": IntentType.TOGGLE_INTEGRATION.value, "value": True})
        hints.append("开启多样本整合")

    # Purpose
    if "分组" in text or "差异" in low or "differential" in low:
        patches.append({"intent": IntentType.SET_PURPOSE.value, "value": "differential"})
        hints.append("切换为分组比较")
    elif "构成" in text or "composition" in low:
        patches.append({"intent": IntentType.SET_PURPOSE.value, "value": "composition"})
        hints.append("切换为构成描述")

    # Samples
    m = re.search(r"(?:整合|合并|只用|只分析|选择)\s*([\w\-_,，和、\s]+?)(?:[,，。;；]|$)", text)
    integration_off = any(p["intent"] == IntentType.TOGGLE_INTEGRATION.value and not p["value"]
                          for p in patches)
    if m and datasets and not integration_off:
        ids = [x.strip() for x in re.split(r"[,，和、\s]+", m.group(1)) if x.strip()]
        ids = [i for i in ids if i in datasets]
        if len(ids) >= 2:
            patches.append({"intent": IntentType.SET_SAMPLES.value, "value": ids})
            patches.append({"intent": IntentType.TOGGLE_INTEGRATION.value, "value": True})
            hints.append(f"整合 {', '.join(ids)}")
        elif ids:
            patches.append({"intent": IntentType.SET_SAMPLES.value, "value": ids * 2})
            hints.append(f"选择样本 {ids[0]}")

    # Integration method
    for method in ("harmony", "bbknn", "scvi"):
        if method in low:
            patches.append({"intent": IntentType.SET_INTEGRATION_METHOD.value, "value": method})
            hints.append(f"整合方法 {method}")
            break

    # Confirm mode
    if "全自动" in text or "自动跑" in text or "不用确认" in text:
        patches.append({"intent": IntentType.SET_CONFIRM_MODE.value, "value": "auto"})
        hints.append("切换为全自动")
    elif "交互" in text or "每步确认" in text:
        patches.append({"intent": IntentType.SET_CONFIRM_MODE.value, "value": "interactive"})
        hints.append("切换为交互确认")

    # Optional branches
    if any(k in text for k in ("空间邻域", "邻域分析", "空间分析")):
        spatial_off = bool(re.search(r"(关掉|关闭|取消|不用|不启用|禁用).{0,8}(空间邻域|邻域分析|空间分析)", text))
        patches.append({"intent": IntentType.TOGGLE_SPATIAL.value, "value": not spatial_off})
        hints.append(("关闭" if spatial_off else "开启") + "空间邻域（邻域富集 / 同型聚集 / Moran's I）")
    if any(k in text for k in ("重新分割", "重分割", "cellpose")):
        patches.append({"intent": IntentType.SET_SEGMENTATION_MODE.value, "value": "rerun"})
        hints.append("重新分割（支线模块未实现）")
    elif "验证分割" in text:
        patches.append({"intent": IntentType.SET_SEGMENTATION_MODE.value, "value": "verify"})
        hints.append("验证已有分割")

    # Numeric parameters
    m = re.search(r"(?:分辨率|resolution)[^0-9]*([0-9.]+)", low)
    if m:
        patches.append({"intent": IntentType.SET_PARAM.value,
                        "path": "cluster.resolution", "value": float(m.group(1))})
        hints.append(f"聚类分辨率 {m.group(1)}")
    m = re.search(r"(?:最小counts|min_counts)[^0-9]*(\d+)", low)
    if m:
        patches.append({"intent": IntentType.SET_PARAM.value,
                        "path": "qc.min_counts", "value": int(m.group(1))})
        hints.append(f"最小 counts {m.group(1)}")

    # Re-run anchor and export format
    m = re.search(r"(?:从|重新跑|重跑|回到)\s*(质控|qc|整合|integration|聚类|cluster|注释|annotate)", low)
    if m:
        anchor = {"质控": "qc", "qc": "qc", "整合": "integration", "integration": "integration",
                  "聚类": "cluster", "cluster": "cluster", "注释": "annotate", "annotate": "annotate"}[m.group(1)]
        patches.append({"intent": IntentType.RERUN_FROM.value, "value": anchor})
        hints.append(f"从 {anchor} 阶段重跑")
    if "zip" in low or "打包" in text:
        patches.append({"intent": IntentType.EXPORT.value, "value": "html+zip"})
        hints.append("报告按 HTML+ZIP 打包")

    matched = next((s for s, keys in STAGE_HINTS.items()
                    if any(k in low for k in keys)), "")
    if not patches:
        return {"patches": [], "stage": matched,
                "summary": "未识别到可执行的参数调整。可尝试：「改成全自动」「只整合 s1 和 s3」"
                           "「分辨率调到 1.0」「最小counts 100」「关闭整合」「开启空间邻域」「从质控重跑」。"}
    return {"patches": patches, "summary": "已识别 " + str(len(patches)) + " 项调整：" + "；".join(hints),
            "stage": matched}


# --------------------------------------------------------------------------
# LLM-backed conversation (optional)
# --------------------------------------------------------------------------

SYSTEM_PROMPT = """你是 CosMx 空间转录组分析平台的助手。用户会用自然语言询问数据、任务状态、结果含义，或要求调整分析参数。

规则：
1. 数字必须来自工具返回，不要凭印象编造；工具查不到就直接说查不到。
2. 需要修改流程或参数时调用 propose_change 登记建议，不要声称已经改好——改动要用户确认后才会生成新 revision。
   - 用户要求「重跑 / 从某阶段重跑」时，intent=rerun_from，value 必须是阶段名
     （ingest/reader/segmentation/qc/cluster/annotate/transfer/adjudicate/integration/stability/evaluate/spatial_neighborhood/report）。
   - 用户只要「重新生成报告」时，intent=rerun_from，value=report；**不要用 export**。
   - export 仅用于输出格式：value=html 或 html+zip。
   - set_param 的 path 必须是真实配置键（如 cluster.resolution、qc.min_counts、cluster.n_hvg、transfer.model、annotate.min_margin）；不确定当前值时先调 run_status 看 params 字段，不要把"提高"登记成比当前值更低的数。未知名或越界取值会被 propose_change 拒绝，按返回的提示改正后再登记。
   - 只有 propose_change 返回 accepted=true 才算登记成功；被拒绝或根本没调用工具时，绝不能回复"已登记"。
3. 回答语言跟随用户：用户用中文提问就用中文，用英文提问就用英文（英文界面发来的问题可能已是英文）。先给结论，再给依据，控制在 6 句话以内；不要复述工具返回的原始 JSON。
4. 用户没说清是哪个任务时，先调 list_samples 或询问，不要猜。

两类结果分别查：
- 标准流程（质控/聚类/注释/整合/空间邻域/诊断）用 run_status、run_metrics、run_diagnosis；run_status 给出当前关键参数（params 字段：分辨率、min_counts、n_hvg、参考模型等）；run_diagnosis 在存在 v2 稳定性评估时返回 stability_v2 字段（level / events / band_max），问稳定性 v2 先看它，不要拿旧 stability/ 表的极差顶替；
- 扩展分析模块（FOV 校验、低深度视野、分割可视化、基因表达、细胞通讯、空间生态位、空间可变基因、注释标定、技术体检、差异表达、MOSAIK 重分割、样本间差异、通路富集等）用 module_results 看整体、module_detail 看单个模块的具体数值。
  问「扩展分析」「模块结果」「生态位分了几种」「分割图怎么看」时，先调 module_results；要具体数字或排名再调 module_detail。
  模块没跑过或状态不是 DONE 时，直接说明状态，不要拿标准流程的数字顶替。

工作区（对表格提问、重画图）：
- 用户问「有没有图可以看」「刚才那张图在哪」「预览工作台」时，先调 **list_outputs**：
  产物是落盘的，和本次对话聊没聊过无关，不能凭记忆回答「我还没出过图」。
- 「这张图能不能改」「字太小」「只想看前 10 条」「换成横向」这类要求用 plot_table：
  table 直接沿用上一次结果里的路径，或先 list_tables 找，**不要先 read_table 再出图**，
  那会白白多花一轮。
- 出图参数一次给全：kind / x / y / top / sort / width / height / font_scale / title。
- 同一个问题不要重复调同一个工具；已经拿到结果就直接回答。

可关注的参数路径：qc.min_counts、qc.min_genes、qc.max_pct_ctrl、cluster.resolution、cluster.n_pcs、annotate.min_margin、integration.method、spatial_neighborhood.radius_um。"""

# 一轮 = 一次模型响应（可能含多个工具调用）。改一张图通常要
# 「找到表 → 出图 → 按反馈再画」三步，4 轮经常卡在最后一步；
# 给到 8 轮，够用且不会让一次提问无限烧钱。
MAX_TOOL_ROUNDS = 8


_REL_RE = re.compile(r"^(?:workspace|modules|p1|qc|annot|transfer|adjudicate|"
                     r"integration|spatial|stability|evaluation|de)/.+\.[A-Za-z0-9]{2,5}$")


def _collect_files(tool_result: str, limit: int = 8) -> list[str]:
    """从工具返回的 JSON 里挑出任务内的文件路径（产物的 rel 字段）。

    目的是让前端的「产物」一栏在模型忘了提文件名时也能出现——图上有没有、
    叫什么名字，不该取决于模型这次有没有顺口写道。
    """
    try:
        data = json.loads(tool_result)
    except (TypeError, ValueError):
        return []
    found: list[str] = []

    def walk(node: Any, depth: int = 0) -> None:
        if depth > 4 or len(found) >= limit:
            return
        if isinstance(node, dict):
            rel = node.get("rel")
            if isinstance(rel, str) and _REL_RE.match(rel) and rel not in found:
                found.append(rel)
            for v in node.values():
                walk(v, depth + 1)
        elif isinstance(node, list):
            for v in node[:40]:
                walk(v, depth + 1)

    walk(data)
    return found[:limit]


# 阶段 → 产物子目录。用于「引用某个阶段」时列出那一步的文件，
# 让模型能回答「注释阶段产出了什么」而不是只看到任务名。
STAGE_DIRS = {
    "ingest": "", "reader": "", "segmentation": "segmentation", "qc": "qc",
    "cluster": "p1", "annotate": "annot", "transfer": "transfer",
    "adjudicate": "adjudicate", "integration": "integration",
    "stability": "stability", "evaluate": "evaluation",
    "spatial_neighborhood": "spatial", "report": "",
}
STAGE_LABELS_ZH = {
    "ingest": "接入", "reader": "读取", "segmentation": "分割", "qc": "质控",
    "cluster": "聚类", "annotate": "注释", "transfer": "参考转移",
    "adjudicate": "裁决", "integration": "整合", "stability": "稳定性",
    "evaluate": "判定", "spatial_neighborhood": "空间邻域", "report": "报告",
}


def _stage_files(root, run_id: str, stage: str, limit: int = 14) -> list[str]:
    """某个阶段在某个任务下的产物文件名（按磁盘实际情况，不看数据库）。"""
    try:
        base = (root / run_id).resolve()
    except Exception:  # noqa: BLE001
        return []
    if not base.is_dir():
        return []
    if stage == "report":
        return sorted(p.name for p in base.glob("report_r*.html"))[:limit]
    sub = STAGE_DIRS.get(stage, "")
    d = base / sub if sub else base
    if not d.is_dir():
        return []
    out = []
    for p in sorted(d.rglob("*")):
        if p.is_file():
            out.append(str(p.relative_to(base)).replace("\\", "/"))
        if len(out) >= limit:
            break
    return out


def _refs_block(run_id: str, refs: list[dict[str, Any]] | None) -> str:
    """把用户在右侧看板里勾选引用内容整理成一段上下文。

    图片只给名字（模型读不到像素），文本类文件附带开头若干行，参数给 key=value，
    这样「这张图的轴是什么意思」「这个 CSV 里哪一列是低深度」才有据可依。
    「阶段」引用给出该步骤的产物清单，模型可以接着用 read_table 去看具体表格。
    """
    if not refs:
        return ""
    from cosmx_platform.config import local_runs_dir

    lines = ["用户本轮明确引用了下列内容，回答时请针对它们，不要泛泛而谈："]
    root = None
    if run_id:
        try:
            root = (local_runs_dir() / run_id).resolve()
        except Exception:  # noqa: BLE001 - 路径异常不该让对话失败
            root = None
    for r in refs[:8]:
        kind = str(r.get("kind") or "")
        path = str(r.get("path") or "")
        if not path:
            continue
        if kind == "joint_file":
            # 形如 ``<joint_id>:<name>``：联合产物是扁平文件（pairs/confusion/…）
            jid, _, name = path.partition(":")
            lines.append(f"- 联合分析 {jid} 的产物文件：{name}")
            try:
                from cosmx_platform.services import joint as _jm
                fp = _jm.file_path(jid, name)
                if fp.suffix.lower() in (".csv", ".tsv"):
                    head = fp.read_text(encoding="utf-8", errors="replace").splitlines()[:6]
                    lines.append("  开头几行：")
                    lines.extend("    " + h[:300] for h in head)
                    lines.append("  （完整数据用 read_joint_table 读，不要凭这几行下结论）")
                elif fp.suffix.lower() == ".json":
                    raw = fp.read_text(encoding="utf-8", errors="replace")[:1200]
                    lines.append("  摘要（截断）：")
                    lines.extend("    " + x for x in raw.splitlines()[:20])
            except Exception as exc:      # noqa: BLE001 - 引用失效不该中断对话
                lines.append(f"  （读取失败：{exc}）")
            continue
        if kind == "protein_file":
            # 形如 ``<job_id>:<task>/<name>``：蛋白按样本组织，引用必须带上 job
            job_id, _, rel = path.partition(":")
            task, _, name = rel.partition("/")
            lines.append(f"- 蛋白任务 {job_id} 的产物文件：{rel}")
            try:
                from cosmx_platform.services import protein_jobs as _pj
                fp = _pj.file_path(job_id, task, name)
                if fp.suffix.lower() in (".csv", ".tsv"):
                    head = fp.read_text(encoding="utf-8", errors="replace").splitlines()[:6]
                    lines.append("  开头几行：")
                    lines.extend("    " + h[:300] for h in head)
                    lines.append("  （完整数据用 read_protein_table 读，不要凭这几行下结论）")
                else:
                    lines.append("  （图片/PDF：模型看不到像素，只能依据文件名与同模块汇总说明）")
            except Exception as exc:      # noqa: BLE001 - 引用失效不该中断对话
                lines.append(f"  （读取失败：{exc}）")
            continue
        if kind == "stage":
            sid, _, stage = path.partition(":")
            label = STAGE_LABELS_ZH.get(stage, stage)
            lines.append(f"- 阶段：{sid or run_id} 的「{label}」({stage})")
            files = _stage_files(local_runs_dir(), sid or run_id, stage)
            if files:
                lines.append("  该阶段的产物文件：")
                lines.extend("    " + f for f in files)
                lines.append("  需要具体数值时用 read_table / query_table 读这些文件。")
            else:
                lines.append("  该阶段在本任务下还没有产物文件（可能未运行或已清除）。")
            continue
        label = {"run": "任务", "image": "图片", "file": "文件",
                 "param": "参数"}.get(kind, "引用")
        lines.append(f"- {label}：{path}")
        if kind != "file" or root is None:
            continue
        try:
            p = (root / path).resolve()
            if not str(p).startswith(str(root)) or not p.is_file():
                continue
            if p.suffix.lower() not in {".csv", ".tsv", ".txt", ".md", ".json",
                                        ".yaml", ".yml"}:
                continue
            if p.stat().st_size > 2_000_000:
                continue
            head = p.read_text(encoding="utf-8", errors="ignore")[:1200]
            lines.append("  内容片段（前若干行）：")
            lines.extend("    " + x for x in head.splitlines()[:20])
        except Exception:  # noqa: BLE001 - 读不到就只给文件名
            continue
    return "\n".join(lines)


def chat(text: str, history: list[dict[str, str]] | None = None,
         run_id: str = "", refs: list[dict[str, Any]] | None = None,
         protein_job_id: str = "", joint_id: str = "") -> dict[str, Any]:
    """Answer a user message with tool use, falling back to the rule parser.

    Args:
        text: User message.
        history: Prior turns as ``{"role": "user"|"assistant", "content": str}``.
        run_id: Currently opened run, passed to the model as context.

    Returns:
        Dict with reply text, collected patches, engine label and tool trace.
        When the model is not configured or the call fails, ``engine`` is
        ``"rules"`` and ``patches`` come from the deterministic parser.
    """
    from cosmx_platform.services import agent_tools, llm

    settings = llm.get_llm_settings()
    if not settings.ready:
        return _offline_answer(text, run_id or joint_id or protein_job_id,
                              "未配置大模型，当前为规则解析；在「智能体对话 → 模型设置」里填写"
                              "接口地址、密钥与模型名（或用 COSMX_LLM_* 环境变量）后自动启用语义理解。")

    ctx: dict[str, Any] = {"patches": []}
    messages: list[dict[str, Any]] = [{"role": "system", "content": SYSTEM_PROMPT}]
    if run_id:
        messages.append({"role": "system", "content": f"当前打开的任务：{run_id}"})
    if protein_job_id:
        # 蛋白是独立子系统：按样本组织、每次执行一个 job；不告诉模型这一点，
        # 它会拿 run_* 工具去查蛋白 id，然后回答「任务不存在」。
        try:
            from cosmx_platform.services import protein_jobs as _pj
            _j = _pj.get_job(protein_job_id) or {}
            _mods = "、".join(_pj.MODULES.get(t, {}).get("label", t)
                             for t in (_j.get("tasks") or [])) or "未知模块"
            _ctx = (f"当前打开的蛋白任务：{protein_job_id}"
                    f"（样本 {_j.get('sample', '')}，模块 {_mods}，状态 {_j.get('status', '')}）。"
                    "蛋白分析与 RNA 任务是两套独立体系：蛋白按样本组织、每次执行一个 job，"
                    "相关问题请用 list_protein_jobs / protein_job_summary / "
                    "protein_job_files / read_protein_table 这几个工具，"
                    "不要用 run_* 工具去查蛋白 id。")
        except Exception:      # noqa: BLE001 - 上下文缺失不该让对话失败
            _ctx = f"当前打开的蛋白任务：{protein_job_id}"
        messages.append({"role": "system", "content": _ctx})
    if joint_id:
        # 联合分析是第三套上下文：既不是 run 也不是蛋白 job。
        # 不把「哪些结论只在配对模式成立」讲清楚，模型会把近似的组均值
        # 当成细胞级结论，甚至去编 ARI。
        try:
            from cosmx_platform.services import joint as _jm
            _j = _jm.get(joint_id) or {}
            _s = _j.get("summary") or {}
            _mode = {"paired": "按细胞配对", "approximate": "近似比较",
                     "incompatible": "不可联合"}.get(str(_s.get("mode")), "")
            _ctx = (f"当前打开的联合分析：{joint_id}"
                    f"（模式 {_s.get('mode', '')} {_mode}，"
                    f"蛋白任务 {_s.get('protein_job', '')}，"
                    f"RNA {_s.get('rna_source', '')}，"
                    f"匹配 {_s.get('n_matched', 0)} 个细胞，"
                    f"覆盖率 {_s.get('coverage') or 0:.0%}）。"
                    "这是 RNA × 蛋白一致性核对，不是整合分析：只回答「对不对得上」，"
                    "不判断谁对谁错。"
                    "相关问题请用 list_joint_runs / joint_summary / read_joint_table，"
                    "不要用 run_* 或 protein_* 工具去查 joint id。"
                    "口径：只有 paired 模式才有 ARI/NMI、混淆矩阵、marker 检出率对照；"
                    "approximate 模式只有谱系构成对比与按类型的组均值核验，"
                    "不能给出任何细胞级数字；incompatible 表示两份数据配不上，不能分析。"
                    "如果有 ari，它是 RNA 细胞类型与蛋白谱系的一致性（映射后），"
                    "范围 -1 到 1，0 表示与随机相当。")
        except Exception:      # noqa: BLE001 - 上下文缺失不该让对话失败
            _ctx = f"当前打开的联合分析：{joint_id}"
        messages.append({"role": "system", "content": _ctx})
    refs_text = _refs_block(run_id, refs)
    if refs_text:
        messages.append({"role": "system", "content": refs_text})
    for h in (history or [])[-8:]:
        role = h.get("role")
        if role in ("user", "assistant") and h.get("content"):
            messages.append({"role": role, "content": str(h["content"])[:2000]})
    messages.append({"role": "user", "content": text})

    used: list[str] = []
    files: list[str] = []       # 工具产出/提到的任务内相对路径，前端渲染成可点预览
    try:
        for _ in range(MAX_TOOL_ROUNDS):
            resp = llm.chat(messages, tools=agent_tools.schemas())
            calls = llm.tool_calls(resp)
            if not calls:
                reply = llm.message_text(resp).strip()
                return {"reply": reply or "（模型没有返回内容）",
                        "patches": ctx["patches"], "engine": "llm",
                        "model": settings.model, "provider": settings.provider_label,
                        "tools_used": used, "files": files}
            raw_msg = (resp.get("choices") or [{}])[0].get("message") or {}
            messages.append({"role": "assistant",
                             "content": raw_msg.get("content") or "",
                             "tool_calls": raw_msg.get("tool_calls") or []})
            for c in calls:
                used.append(c["name"])
                out = agent_tools.execute(c["name"], c["args"], ctx)
                for rel in _collect_files(out):
                    if rel not in files:
                        files.append(rel)
                messages.append({"role": "tool", "tool_call_id": c["id"],
                                 "name": c["name"], "content": out})
    except llm.LLMError as exc:
        return _offline_answer(text, run_id,
                              f"大模型调用失败（{exc}），已回退本地规则与查询。",
                              tools_used=used)

    # 用完轮次时最容易发生的冤枉事：图其实已经画好了，只是模型没来得及总结，
    # 用户却只看到一句「到上限了」。这里去掉工具再问一次，让它把已有结果交代清楚。
    try:
        final = llm.chat(messages + [{
            "role": "user",
            "content": "请直接根据上面已获得的工具结果回答问题，不要再调用工具。"
                       "如果还有没做完的步骤，说明已经完成了什么、还差什么。"}])
        reply = llm.message_text(final).strip()
    except llm.LLMError:
        reply = ""
    if not reply:
        reply = "工具调用次数已达上限，请把问题拆小一些再问。"
    return {"reply": reply, "patches": ctx["patches"], "engine": "llm",
            "model": settings.model, "provider": settings.provider_label,
            "tools_used": used, "files": files, "stopped_by": "tool_round_limit"}


def answer_faq(text: str, run_id: str = "") -> dict[str, Any] | None:
    """Answer common factual questions from local artifacts, no model needed.

    This is the offline fallback for questions the rule parser cannot turn into
    a patch (it only understands configuration changes). It reads the same
    numbers the report shows, so an install without an API key is still usable
    for "how many cells passed QC" style questions.

    Args:
        text: User message.
        run_id: Run to read metrics from; ignored for registry questions.

    Returns:
        Dict with a one-line answer, or None when the question is not covered.
    """
    from cosmx_platform.services import agent_tools
    wants_count = any(k in text for k in ("细胞", "cells")) and any(
        k in text for k in ("多少", "几个", "数量", "保留", "通过", "过滤"))

    if run_id and any(k in text for k in ("判定", "能不能用", "可用", "结论", "报告质量")):
        d = json.loads(agent_tools.tool_run_diagnosis(run_id))
        if "error" in d:
            return {"reply": d["error"], "patches": [], "engine": "local"}
        reasons = "；".join(d.get("reasons") or []) or "无"
        return {"reply": f"总体判定 {d.get('verdict')}。原因：{reasons}",
                "patches": [], "engine": "local", "tools_used": ["run_diagnosis"]}

    if wants_count and run_id:
        d = json.loads(agent_tools.tool_run_metrics(run_id))
        qc = d.get("qc") or {}
        if not qc:
            return {"reply": f"{run_id} 还没有质控结果。", "patches": [], "engine": "local"}
        kept, raw = qc.get("kept"), qc.get("raw")
        pct = f"（{kept / raw * 100:.1f}%）" if kept and raw else ""
        return {"reply": f"质控保留 {kept:,} / 原始 {raw:,} 个细胞{pct}，"
                         f"中位 counts {qc.get('median_counts')}、"
                         f"中位负对照占比 {qc.get('median_pct_ctrl'):.1f}%。"
                         if isinstance(qc.get("median_pct_ctrl"), (int, float))
                         else f"质控保留 {kept:,} / 原始 {raw:,} 个细胞{pct}。",
                "patches": [], "engine": "local", "tools_used": ["run_metrics"]}

    if any(k in text for k in ("有哪些样本", "样本列表", "列一下样本", "注册了哪些")):
        d = json.loads(agent_tools.tool_list_samples())
        names = [f"{s['sample_id']}（{s.get('n_cells') or 0} 细胞）"
                 for s in d.get("samples") or []]
        return {"reply": f"共 {d.get('n')} 个样本：" + "、".join(names),
                "patches": [], "engine": "local", "tools_used": ["list_samples"]}

    if run_id and "整合" in text and any(k in text for k in ("怎么样", "效果", "如何", "批次")):
        d = json.loads(agent_tools.tool_run_metrics(run_id))
        it = d.get("integration")
        if not it:
            return {"reply": f"{run_id} 没有整合结果。", "patches": [], "engine": "local"}
        return {"reply": f"整合方法 {it.get('method')}，{it.get('n_cells')} 个细胞、"
                         f"{it.get('n_clusters')} 个联合簇；batch ASW "
                         f"{it.get('asw_before')} → {it.get('asw_after')}，"
                         f"混合熵 {it.get('mixing_entropy')}（1 表示样本完全混合）。",
                "patches": [], "engine": "local", "tools_used": ["run_metrics"]}

    if run_id and "空间" in text and any(k in text for k in ("怎么样", "结果", "如何", "富集")):
        d = json.loads(agent_tools.tool_run_metrics(run_id))
        sp = d.get("spatial")
        if not sp:
            return {"reply": f"{run_id} 没有空间邻域结果。", "patches": [], "engine": "local"}
        tops = "、".join(f"{t.get('lineage_a')}–{t.get('lineage_b')}(z={t.get('z')})"
                         for t in sp.get("top_enriched") or [])
        return {"reply": f"半径 {sp.get('radius_um')} µm，{sp.get('n_cells'):,} 个细胞 / "
                         f"{sp.get('n_fov')} 个 FOV，{sp.get('n_lineages')} 类谱系。"
                         f"最强富集：{tops}",
                "patches": [], "engine": "local", "tools_used": ["run_metrics"]}
    # ---- 扩展分析模块：没有大模型时也要能问出「跑没跑、结果是什么」
    _MOD_HINTS = (
        ("niche", ("生态位", "微环境", "分区")),
        ("seg_view", ("分割", "标签图", "轮廓", "过分割")),
        ("lowdepth", ("低深度", "深度分布")),
        ("fov_stitch", ("拼接", "视野校验", "FOV 校验")),
        ("fov_detail", ("单视野", "单个视野", "某个视野")),
        ("gene_expr", ("基因表达", "表达分布", "阳性率")),
    )
    if run_id:
        mid = next((m for m, keys in _MOD_HINTS if any(k in text for k in keys)), None)
        if mid or any(k in text for k in ("扩展分析", "扩展模块", "模块结果")):
            d = json.loads(agent_tools.tool_module_detail(run_id, mid)
                           if mid else agent_tools.tool_module_results(run_id))
            if mid:
                label = {"niche": "空间生态位分区", "seg_view": "分割结果可视化",
                         "lowdepth": "低深度视野定位", "fov_stitch": "FOV 拼接校验",
                         "fov_detail": "单视野细查", "gene_expr": "基因表达分布"}[mid]
                if d.get("error") and d.get("status") != "DONE":
                    return {"reply": f"{run_id} 上「{label}」当前状态 {d.get('status')}："
                                     f"{str(d.get('error'))[:160]}",
                            "patches": [], "engine": "local",
                            "tools_used": ["module_detail"]}
                s = d.get("summary") or {}
                bits: list[str] = []
                for k, lab in (("k_niche", "分区数"), ("silhouette", "轮廓系数"),
                               ("n_cells_used", "参与细胞"), ("n_objects", "分割对象"),
                               ("n_fov", "FOV 数"), ("n_cells", "细胞数"),
                               ("median_counts", "中位 counts")):
                    if isinstance(s.get(k), (int, float)):
                        bits.append(f"{lab} {s[k]}")
                if mid == "niche" and s.get("niches"):
                    tops = "、".join(f"{n.get('niche')} {n.get('name')}"
                                    f"（{n.get('n'):,}）" for n in s["niches"][:5])
                    bits.append("分区：" + tops)
                n_fig = len([f for f in (d.get("files") or [])
                             if str(f.get("name", "")).lower().endswith(".png")])
                return {"reply": f"「{label}」已跑完，{n_fig} 张图；" + "，".join(bits)
                                 + "。图在右侧模块卡片的「查看结果」里。",
                        "patches": [], "engine": "local",
                        "tools_used": ["module_detail"]}
            mods = d.get("modules") or []
            done = [m for m in mods if m.get("status") == "DONE"]
            todo = [m["label"] for m in mods if m.get("status") != "DONE"]
            return {"reply": f"6 个扩展模块中 {len(done)} 个已出结果，"
                             f"{len(todo)} 个未完成（{'、'.join(todo) or '无'}）。",
                    "patches": [], "engine": "local",
                    "tools_used": ["module_results"]}
    return None


def _offline_answer(text: str, run_id: str, hint: str,
                    tools_used: list[str] | None = None) -> dict[str, Any]:
    """规则 + 本地查询的回答：先试事实问答，再退回参数调整解析。"""
    faq = answer_faq(text, run_id)
    if faq:
        faq["hint"] = hint
        return faq
    parsed = parse_prompt(text)
    return {"reply": parsed["summary"], "patches": parsed["patches"],
            "engine": "rules", "model": "", "tools_used": tools_used or [],
            "hint": hint}

"""独立分析模块（扩展分析）。

主线的 13 个阶段回答「这份数据整体能得出什么结论」；有些问题不需要重跑整条
主线，只针对一个侧面：FOV 拼接与坐标对不对、下机数据可不可信、分割方式换了
结论变不变、某个基因到底表达在哪些细胞里。这些做成可单独触发的模块：

* 只读已有任务的产物（不产生新的 revision，不改配置）
* 每个模块一次执行记一条 ``module_jobs``，产物落在 ``<run>/modules/<id>/<job_id>/``
  （按 job 分目录：重跑不会再覆盖上一次的图，「历史」里点开的就是那一次的产物）
* 需要原图的模块（分割对比）在数据缺图时直接标记 UNAVAILABLE，而不是报失败

模块契约刻意保持数据化：脚本、参数、依赖都在 ``MODULES`` 里声明，前端只读
这份声明渲染卡片，新增模块不需要改前端。
"""
from __future__ import annotations

import json
import os
import threading
import uuid
from pathlib import Path
from typing import Any

from cosmx_platform.config import db_path, get_settings
from cosmx_platform.config import run_dir
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import cancel
from cosmx_platform.services.runner import AnalysisRunner

# 模块声明的参数：type 决定前端控件，默认值即「什么都不改也能跑」。
MODULES: dict[str, dict[str, Any]] = {
    "fov_stitch": {
        "label": "FOV 拼接校验",
        "category": "FOV",
        "desc": "逐视野核对局部坐标到全局坐标是否只差一个平移（Y 轴镜像），检查 FOV 中心间距、"
                "空视野与细胞数离群，并画出拼接总览图。只用原始数据的坐标列。",
        "needs": "data",
        "script": "fov_check.py",
        "params": [
            {"key": "max_points", "label": "绘图点数上限", "type": "int", "default": 60000,
             "help": "散点抽稀阈值，越小越快"},
            {"key": "z_flag", "label": "细胞数离群 z 阈值", "type": "float", "default": 2.0,
             "help": "细胞数低于均值超过该 z 值（标准差倍数）的视野，标为低细胞数"},
        ],
        "summary": "fov_summary.json",
        "timeout": 1800,
    },
    "lowdepth": {
        "label": "低深度视野定位",
        "category": "FOV",
        "desc": "用每细胞 nCount_RNA 的低分位阈值找出低深度细胞，再按 FOV 统计占比，"
                "区分「整片视野测序差」与「少数细胞质量差」，并在空间图标出位置。",
        "needs": "data",
        "script": "lowdepth_check.py",
        "params": [
            {"key": "pct", "label": "低深度分位点", "type": "float", "default": 5.0,
             "help": "默认 P5；调大则判为低深度的细胞更多"},
        ],
        "summary": "depth_summary.json",
        "timeout": 1200,
    },
    "fov_detail": {
        "label": "单视野细查",
        "category": "FOV",
        "desc": "把口径从全片降到单个视野：给一个 FOV 号，给出它的细胞数、深度分布、"
                "低深度占比、背景与面积，并算出它在全部视野里排第几。"
                "视野号留空时自动挑低深度占比最高的几个，不知道看哪一片时也能直接跑。",
        "needs": "data",
        "script": "fov_detail.py",
        "params": [
            {"key": "fov", "label": "视野号", "type": "fov", "default": "",
             "help": "从下拉选一个已有视野；留空=自动挑最可疑的几个"},
            {"key": "top", "label": "自动挑选个数", "type": "int", "default": 5,
             "help": "视野号留空时生效，默认 5 个"},
        ],
        "summary": "fov_detail.json",
        "timeout": 1200,
    },
    "seg_view": {
        "label": "分割结果可视化",
        "category": "分割",
        "desc": "把原图与分割标签叠在一起看：绿色轮廓画在细胞上，随机着色看分割块，"
                "再挑几个最可疑的细胞局部放大（过分割/粘连最容易在这里露出来）。"
                "来源是数据目录里带 CellLabels 的数据集，在「图像来源」里直接选。",
        "needs": "any",
        "script": "img_seg_view.py",
        "params": [
            {"key": "source", "label": "图像来源", "type": "imageset", "default": "",
             "skip_flag": True,
             "help": "留空=用当前任务的数据目录；也可选数据目录里的其它数据集"},
            {"key": "channels", "label": "RGB 通道", "type": "text", "default": "0,1,2",
             "help": "多通道 tif 取哪三个通道合成彩色，默认第 0/1/2 通道"},
            {"key": "max_size", "label": "输出图最长边(px)", "type": "int", "default": 1500,
             "help": "越大越清晰、文件越大；默认 1500"},
        ],
        "summary": "seg_summary.json",
        "timeout": 2400,
    },
    "gene_expr": {
        "label": "基因表达分布",
        "category": "基因",
        "desc": "选一个或多个基因，画出它们在 UMAP 与空间坐标上的表达分布，"
                "并给出各谱系的平均表达与阳性率。",
        "needs": "run",
        "script": "gene_export.py",
        "params": [
            {"key": "genes", "label": "基因（逗号分隔）", "type": "text", "default": "",
             "help": "留空则取表达方差最大的 6 个基因"},
            {"key": "max_cells", "label": "散点最多细胞数", "type": "int", "default": 6000,
             "help": "抽稀以保证前端流畅，统计仍用全部细胞"},
        ],
        "summary": "gene_summary.json",
        "timeout": 1200,
    },
    "lr_comm": {
        "label": "细胞通讯（配体-受体）",
        "category": "空间",
        "desc": "用配体-受体配对找「谁在和谁说话」：内置 44 对常见轴（趋化因子、细胞因子、"
                "生长因子、基质、免疫检查点），按发送谱系×接收谱系打分并做标签置换检验。"
                "出图四张：排名条形、强度矩阵、通讯网络图（圆形布局，箭头=方向、线宽=强度、"
                "点大小=该谱系总强度）、家族堆叠图（每条边靠哪几类轴撑着）。"
                "和邻域富集互补——那个看物理邻近，这个看分子层面的通讯可能。",
        "needs": "run",
        "script": "lr_comm.py",
        "params": [
            {"key": "perms", "label": "置换次数", "type": "int", "default": 200,
             "help": "越多 p 值分辨率越高（下限 1/(n+1)），200 次约十秒"},
            {"key": "min_pct", "label": "最低检出率(%)", "type": "float", "default": 5.0,
             "help": "配体/受体在该谱系至少多少比例的细胞里检出，低于此不参与检验"},
            {"key": "top", "label": "排名图条目数", "type": "int", "default": 20,
             "help": "条形图列出多少对互作"},
        ],
        "summary": "lr_summary.json",
        "timeout": 1800,
    },
    "annot_calib": {
        "label": "注释阈值标定",
        # 诊断性质，不是注释流水线的一环：CosMx panel 只有 1000 基因，闸门松紧直接
        # 决定「能判出几类」，所以它回答的是「这次注释有没有可能成立」。
        "category": "诊断",
        "desc": "诊断问题而不是补充注释：把注释阶段的经验阈值摊开，看它们在本样本上"
                "到底有没有起作用。min_margin 扫描簇间分数的自然空档，min_marker_expr "
                "扫描 marker 闸门（每个阈值下还剩几类判得出来）。小 panel 上闸门往往才是"
                "决定「能判几类」的那一个，这类结论直接影响注释章节该怎么读。"
                "秒级完成，不重跑聚类。",
        "needs": "run",
        "script": "annot_calib.py",
        "params": [
            {"key": "current", "label": "当前阈值 min_margin", "type": "float",
             "default": 0.25, "help": "与注释阶段一致，图上画竖线对照"},
            {"key": "grid_max", "label": "扫描上限", "type": "float", "default": 0.8,
             "help": "留空按实际 margin 上界自动扩展"},
            {"key": "marker_step", "label": "marker 阈值步长", "type": "float", "default": 0.05,
             "help": "min_marker_expr 的扫描步长；越小台阶越细，图也越慢"},
        ],
        "summary": "calib_summary.json",
        "timeout": 300,
    },
    "spatial_qm": {
        "label": "技术指标体检",
        "category": "质控",
        "desc": "按 SpatialQM（Nat Biotechnol 2025）的口径给数据打一张体检单：灵敏度 TPC/TPA、"
                "特异性 FDR、动态范围、复杂度，以及用互斥标志基因算的 MECR（分割质量）。"
                "每项都标注是否落在已发表的 CosMx 参考区间内。",
        "needs": "run",
        "script": "spatial_qm.py",
        "params": [
            {"key": "px_um", "label": "像素边长(µm)", "type": "text", "default": "0.12028",
             "help": "CosMx 图像 0.12028 µm/px；只有 TPA 用到，换平台时改这里"},
        ],
        "summary": "qm_summary.json",
        "timeout": 900,
    },
    "spatial_gene": {
        "label": "空间可变基因",
        "category": "空间",
        "desc": "不预设基因：把全部基因按空间自相关（Moran's I）排序，看哪些在组织里"
                "成片分布、哪些是均匀散开的。排在前面的基因可直接拿去做「基因表达分布」。",
        "needs": "run",
        "script": "spatial_genes.py",
        "params": [
            {"key": "k", "label": "空间邻接数", "type": "int", "default": 6,
             "help": "每个细胞连几个最近邻；太小噪声大，太大会把远处的细胞也算成邻居"},
            {"key": "min_cells", "label": "最少检出细胞数", "type": "int", "default": 30,
             "help": "检出细胞太少的基因统计不稳，默认剔除"},
            {"key": "top", "label": "排名图基因数", "type": "int", "default": 20,
             "help": "条形图列出前多少个基因"},
        ],
        "summary": "svg_summary.json",
        "timeout": 1200,
    },
    "niche": {
        "label": "空间生态位分区",
        "category": "空间",
        "desc": "把每个细胞的邻居组成（各谱系占比）聚类成几种微环境：回答「这片组织分成几种生态位、"
                "每种由什么细胞撑起来」。和主线的邻域富集互补——那里看两两细胞是否相邻，"
                "这里看整体分区，并给出每种生态位在切片上的位置。",
        "needs": "run",
        "script": "niche_map.py",
        "params": [
            {"key": "k_niche", "label": "分区数", "type": "int", "default": 5,
             "help": "分成几种微环境；4–8 通常最好读，过多会把同一结构切碎"},
            {"key": "n_neighbors", "label": "邻域细胞数", "type": "int", "default": 30,
             "help": "每个细胞取多少个最近邻算组成（含自身）；越大越平滑"},
        ],
        "summary": "niche_summary.json",
        "timeout": 1800,
    },
    "diff_expr": {
        "label": "差异表达（Marker 证据 + 界面）",
        "category": "差异",
        "desc": "一次跑两套差异，它们回答的问题和归属不同："
                "① 群 vs 其余——每个细胞类型和其他全部细胞比，回答「这群细胞的特征基因是什么」，"
                "这是注释判定的证据，写进报告第 4 章（标准流程内容；单样本内细胞不独立，"
                "q 值只用于排序）；"
                "② 界面 vs 内部——把同一群细胞按邻域组成拆成「贴着别人长的」和「被同类包住的」再比，"
                "回答「长在哪里改变了它的表达」，属假设驱动的扩展分析，单独成第 7 章。"
                "附带 top 差异基因的 Moran's I，用来看哪些差异真有空间格局。",
        "needs": "run",
        "script": "diff_expr.py",
        "params": [
            {"key": "focus", "label": "焦点细胞类型", "type": "text", "default": "",
             "help": "逗号分隔；留空按细胞数自动取前几个。可用 /modules/groups 查当前任务的类型"},
            {"key": "n_focus", "label": "自动挑选组数", "type": "int", "default": 4,
             "help": "焦点留空时生效，默认 4 组"},
            {"key": "k", "label": "邻域邻居数", "type": "int", "default": 8,
             "help": "判断「界面/内部」用的 kNN 数；越大越平滑，界面细胞会更多"},
            {"key": "min_pct", "label": "最低检出率(%)", "type": "float", "default": 10.0,
             "help": "两组里至少一组达到该检出率才参与检验，过滤全零基因"},
            {"key": "lfc", "label": "logFC 阈值", "type": "float", "default": 0.5,
             "help": "log1p 尺度上的均值差；只影响「显著」的判定与图上的颜色"},
            {"key": "interface_share", "label": "界面判定占比", "type": "float",
             "default": 0.5, "help": "邻域里目标类型占比 ≥ 该值算界面；内部固定为 ≤0.2"},
            {"key": "top", "label": "图表条目数", "type": "int", "default": 20,
             "help": "界面条形图与导出表每组的条目上限"},
        ],
        "summary": "de_summary.json",
        "timeout": 1800,
    },
    "segment_mosaiik": {
        "label": "MOSAIK 重分割",
        "category": "分割",
        "desc": "按 MOSAIK（King's College London，arXiv:2505.11384）的重分割思路，从原始形态学图像"
                "重新切一遍细胞：自动认核通道 → 分割 → 按面积/实心度/长宽比去伪影 → 与官方 CellLabels "
                "逐细胞比 IoU。装了 Cellpose 就走 Cellpose（MOSAIK 上游用的就是它），没装则用核检测+扩张，"
                "并在结果里写明用的是哪条路。",
        "needs": "any",
        "script": "segment_mosaiik.py",
        "params": [
            {"key": "source", "label": "图像来源", "type": "imageset", "default": "",
             "skip_flag": True, "help": "留空=用当前任务的数据目录；也可选数据目录里的其它数据集"},
            {"key": "backend", "label": "分割后端", "type": "select", "default": "auto",
             "options": [{"value": "auto", "label": "自动（有 Cellpose 就用）"},
                         {"value": "watershed", "label": "核检测 + 扩张"},
                         {"value": "cellpose", "label": "强制 Cellpose"}],
             "help": "auto 最稳：装了 Cellpose 用它，否则退回分水岭核扩张"},
            {"key": "fov", "label": "视野", "type": "text", "default": "",
             "help": "如 F001；留空跑第一个 FOV。一次只切一个视野，速度可控"},
            {"key": "min_distance", "label": "核最小间距(px)", "type": "int", "default": 4,
             "help": "越小越容易过分割；CosMx 核半径约 12 px 时 4 最接近官方细胞数"},
            {"key": "dilate", "label": "核外扩张(px)", "type": "int", "default": 16,
             "help": "把核长成细胞体的距离；0=只要核"},
            {"key": "min_area", "label": "最小面积(px²)", "type": "int", "default": 40,
             "help": "小于该面积的碎片直接丢弃"},
        ],
        "summary": "seg_summary.json",
        "timeout": 3600,
    },

    "de_between": {
        "label": "样本间差异（pseudobulk）",
        "category": "差异",
        "desc": "前两套差异都在一个样本内部比细胞，细胞数再多也只等于一个样本的重复；"
                "要做有推断意义的组间比较，统计单位必须是样本。这个模块把每个样本里"
                "同一细胞类型的 counts 求和成 pseudobulk，再在样本层面比较——n 是样本数，"
                "不是细胞数。每个样本取其最新一次任务产物；分组取自样本表的「实验分组」，"
                "所以至少要两个不同分组的样本。"
                "样本数不够时它不会编 p 值，而是直接算给你看「这组数据在 BH 校正下"
                "本来就不可能出显著结果，每组大约需要几个样本」。",
        "needs": "any",
        "script": "de_between.py",
        "params": [
            {"key": "runs", "label": "参与比较的样本", "type": "runset", "default": "",
             "skip_flag": True,
             "help": "勾选样本（每个样本取其最新一次任务产物）；同一份数据跑过多次只会出现在"
                     "一行里——同一样本比两次恒为 0。分组取该样本的「实验分组」"},
            {"key": "min_cells", "label": "每样本最少细胞", "type": "int", "default": 20,
             "help": "某样本里该类型少于这个细胞数就不参与，避免几个细胞撑起一个假差异"},
            {"key": "min_pct", "label": "最低检出率(%)", "type": "float", "default": 10.0,
             "help": "任一侧平均检出率低于此值的基因不参与检验"},
            {"key": "lfc", "label": "logFC 阈值", "type": "float", "default": 1.0,
             "help": "log CPM 尺度上的均值差；比细胞级分析的 0.5 严，因为样本级噪声更大"},
            {"key": "top", "label": "图表条目数", "type": "int", "default": 10,
             "help": "热图与散点每侧列出前多少个基因"},
            {"key": "key", "label": "分组字段", "type": "text", "default": "",
             "help": "留空自动用 celltype；各样本的类型标签必须已统一，否则比的是标签差异"},
        ],
        "summary": "de_summary.json",
        "timeout": 3600,
    },

    "ora_enrich": {
        "label": "通路富集（ORA）",
        "category": "差异",
        "desc": "把一份差异基因列表对应到功能类别上。输入可以是「样本间差异」的显著基因"
                "（自动取最近一次结果），也可以直接填自己的候选列表。"
                "关键口径：背景严格限定为本次 panel 内测到的基因——1K panel 只有 1000 个"
                "基因，拿全基因组做背景会算出一堆假显著；同理，某条通路在 panel 里只有三五"
                "个基因时，命中也不算富集，这类通路标为「覆盖不足」、不报 p 值。"
                "内置基因集是精简参考集，正式分析建议提供 MSigDB/KEGG 导出的 GMT。",
        "needs": "run",
        "script": "ora_enrich.py",
        "params": [
            {"key": "genes", "label": "自定义基因列表", "type": "text", "default": "",
             "skip_flag": True,
             "help": "逗号分隔；留空则自动取最近一次「样本间差异」的差异基因"},
            {"key": "direction", "label": "差异方向", "type": "select", "default": "both",
             "options": [{"value": "both", "label": "上调 + 下调"},
                         {"value": "up", "label": "只上调"},
                         {"value": "down", "label": "只下调"}],
             "help": "只在自动取差异基因时生效"},
            {"key": "q", "label": "FDR 阈值", "type": "float", "default": 0.05,
             "help": "差异基因的显著性门槛；没有基因过线时会退回效应量最大的 top 并标注"},
            {"key": "lfc", "label": "logFC 阈值", "type": "float", "default": 1.0,
             "help": "log CPM 尺度上的均值差门槛"},
            {"key": "top", "label": "最多取几个基因", "type": "int", "default": 200,
             "help": "按 |logFC| 排序截断，避免把整个 panel 都堆进去"},
            {"key": "gmt", "label": "自定义 GMT", "type": "text", "default": "",
             "help": "留空用内置精简参考集；填 MSigDB/KEGG 导出的 .gmt 路径"},
            {"key": "min_overlap", "label": "最少命中数", "type": "int", "default": 3,
             "help": "命中基因少的通路不报 p 值——两三个基因算出的富集没有解释力"},
            {"key": "min_cover", "label": "panel 内最少基因", "type": "int", "default": 0,
             "help": "通路在本 panel 内少于该基因数视为覆盖不足，不报 p 值；"
                     "0 = 按 panel 自适应（≥5000 基因用 5，1K 这类小 panel 用 3）"},
        ],
        "summary": "ora_summary.json",
        "timeout": 1800,
    },
}

CATEGORY_ORDER = ["诊断", "质控", "基因", "差异", "空间", "FOV", "分割"]

# 进程启动时间：用于把上一个进程遗留的 QUEUED/RUNNING 标记为中断，
# 否则界面会一直显示「排队中」。
_PROCESS_START = __import__("datetime").datetime.now(
    __import__("datetime").timezone.utc).isoformat()
_SWEPT = False


def _sweep_stale() -> None:
    global _SWEPT
    if _SWEPT:
        return
    _SWEPT = True
    try:
        repo = _repo()
        for j in repo.module_jobs(limit=200):
            if j["status"] in ("QUEUED", "RUNNING") and str(j["updated_at"]) < _PROCESS_START:
                repo.update_module_job(j["job_id"], status="INTERRUPTED",
                                       error="执行进程已重启，本次运行未完成，请重新运行。")
    except Exception:  # noqa: BLE001 - 清理失败不影响主流程
        pass



def _repo() -> SqliteRepo:
    s = get_settings()
    return SqliteRepo(db_path())


def catalog(run_id: str = "") -> list[dict[str, Any]]:
    """模块声明 + 该模块最近一次执行（前端据此显示状态与结果入口）。

    带 ``run_id`` 时额外回报该任务数据目录里有没有原图：分割模块的「图像来源」
    留空默认就用这个目录，若那里没有图，必须让界面提前说清楚，
    否则用户会拿别的数据集跑出结果、还以为是自己样本的分割。
    """
    _sweep_stale()
    repo = _repo()
    # 带 run_id 时只看这个任务的执行记录。原先取全库最近 200 条，
    # 多任务并存时会把**别的任务**的模块结果挂到当前任务上：卡片显示「已完成」，
    # 点进去却是另一个样本的图。
    jobs = repo.module_jobs(run_id=run_id or None, limit=200) if run_id \
        else repo.module_jobs(limit=200)
    latest: dict[str, dict[str, Any]] = {}
    last_done: dict[str, dict[str, Any]] = {}
    for j in jobs:
        latest.setdefault(j["module_id"], j)
        if j["status"] in ("DONE", "UNAVAILABLE"):
            last_done.setdefault(j["module_id"], j)
    own: dict[str, Any] = {}
    if run_id:
        rec = repo.get_run(run_id)
        if rec is not None:
            try:
                _c = _ctx(rec)
                _dp = str(_c.get("dataset_path") or "")
                own = {"dataset_path": _dp,
                       "own_images": bool(_dp) and _dir_has_images(_dp, _c)}
            except Exception:  # noqa: BLE001 - 探测失败不该让整个目录接口挂掉
                own = {}
    out = []
    for mid, spec in MODULES.items():
        item = {k: spec[k] for k in ("label", "category", "desc", "needs", "params")}
        item.update(own)
        item["id"] = mid
        item["last_job"] = latest.get(mid)
        item["last_done"] = last_done.get(mid)
        out.append(item)
    out.sort(key=lambda x: (CATEGORY_ORDER.index(x["category"])
                            if x["category"] in CATEGORY_ORDER else 99, x["label"]))
    return out


def _ctx(rec) -> dict[str, str]:
    """复用 worker 的路径映射（本地/远程同一套规则）。"""
    from cosmx_platform.workers.worker import build_context
    from cosmx_platform.services.objects import master_h5ad, master_h5ad_remote
    from cosmx_platform.services.stages import STAGE_ORDER
    ctx = build_context(rec)
    if ctx.get("remote"):
        # 远程 run_dir 是 POSIX：本地 Path 拼接会变反斜杠传给远端脚本。
        # 主对象是否联合矩阵：整合开启且 integration 之后已有阶段执行（成功
        # 才会继续）→ 用联合对象；否则 p1。
        integrated = False
        cfg_integ = getattr(rec.config, "integration", None)
        try:
            _ien = bool(cfg_integ.get("enabled") if isinstance(cfg_integ, dict)
                        else getattr(cfg_integ, "enabled", False))
            if _ien:
                after = set(STAGE_ORDER[STAGE_ORDER.index("integration") + 1:])
                evs = _repo().events(rec.run_id, rec.revision) or []
                integrated = any(str(e.get("stage")) in after for e in evs)
        except Exception:  # noqa: BLE001 - 事件读不到就退回 p1
            integrated = False
        ctx["h5ad"] = master_h5ad_remote(ctx["run_dir"], integrated)
    else:
        # 整合模式下主对象是联合矩阵；扩展模块要跟着报告里的簇号走
        ctx["h5ad"] = str(master_h5ad(ctx["run_dir"]))
    ctx["adj"] = f"{ctx['run_dir']}/adjudicate/adjudication.csv"
    return ctx


def _flags(params: dict[str, Any], spec: dict[str, Any]) -> list[str]:
    """只转发模块声明过的参数，避免前端乱传把脚本打挂。"""
    out: list[str] = []
    for p in spec["params"]:
        key = p["key"]
        if p.get("skip_flag"):
            continue  # 该参数已在 _build_args 里换成别的开关名
        if key not in params:
            continue
        v = params[key]
        if v is None or v == "" or v == []:
            continue
        out += ["--" + key.replace("_", "-"), str(v)]
    return out


def _between_samples(params: dict[str, Any]) -> list[tuple[str, str]]:
    """把「勾选的样本」翻译成 ``[(h5ad, 分组), …]``。

    分组不是从任务配置里取的，而是取该任务所用样本在样本表里的「实验分组」——
    分组是实验设计的一部分，属于样本而不是属于某一次分析；同一样本重跑多少次
    都属于同一组。缺分组时直接报错并说清去哪补，而不是默默把所有样本当成一组。

    参数名叫 ``runs`` 是因为历史原因（界面按任务产物定位 h5ad），但它的语义是
    **样本**：同一样本的两次任务不该被当成两个重复样本。
    """
    ids = [x.strip() for x in str(params.get("runs") or "").split(",") if x.strip()]
    if len(ids) < 2:
        raise ValueError("样本间差异至少需要 2 个样本（每个样本的 pseudobulk 才算一个重复）")
    repo = _repo()
    smp = {r["sample_id"]: r for r in repo.all_samples()}
    out: list[tuple[str, str]] = []
    nocond: list[str] = []
    seen: list[str] = []
    for rid in ids:
        rec = repo.get_run(rid)
        if rec is None:
            raise ValueError(f"任务不存在：{rid}")
        sid = rec.dataset_ids[0] if rec.dataset_ids else ""
        cond = str((smp.get(sid) or {}).get("condition") or "").strip()
        if not cond:
            nocond.append(f"{rid}（样本 {sid or '未登记'}）")
            continue
        seen.append(sid or rid)
        from cosmx_platform.services.objects import master_h5ad
        out.append((str(master_h5ad(_ctx(rec)["run_dir"])), cond))
    if nocond:
        raise ValueError(
            "这些任务所属样本还没填「实验分组」，无法分组比较：" + "、".join(nocond)
            + "。请到「数据」页编辑样本，填上「实验分组」（如 control / treated）。")
    if len(set(seen)) < 2:
        # 同一份数据的两次任务：分组相同、表达相同，比出来只会是一排 0
        raise ValueError(
            f"选中的任务都来自同一个样本（{seen[0] if seen else '—'}）。"
            "样本间比较的统计单位是样本，同一份数据比两次恒为 0；"
            "请再选一个别的样本。")
    if len({c for _p, c in out}) < 2:
        raise ValueError(
            "选中的样本都属于同一个分组，样本间比较至少要两个不同分组："
            + "、".join(sorted({c for _p, c in out})))
    return out


def _latest_between_csv(run_dir: str) -> str:
    """最近一次样本间差异的逐基因表（给富集模块当默认输入）。

    刻意按落盘时间取最新、而不是查 job 记录：产物在、记录被清过的情况真实存在，
    而富集要的就是能读的表。
    """
    if not run_dir:
        return ""
    base = Path(run_dir) / "modules" / "de_between"
    if not base.is_dir():
        return ""
    cands = sorted((p for p in base.glob("*/de_between.csv") if p.is_file()),
                   key=lambda p: p.stat().st_mtime)
    return str(cands[-1]) if cands else ""


def _check_image_dir(source: str, ctx: dict[str, str]) -> None:
    """图像目录的显式校验：不存在 / 没图 都要在提交时就说明白。

    以前目录不存在时 `_dir_has_images` 会「放行、交给脚本报错」，用户看到的
    是脚本的一长串 FileNotFoundError；现在手填路径的场景多了，先把路径本身查一遍。
    """
    if not source:
        raise ValueError("请先在「图像来源」里选一个目录，或粘贴图像目录的绝对路径。")
    if not ctx.get("remote"):
        from pathlib import Path as _P

        q = _P(source)
        if not q.is_dir():
            raise ValueError("图像目录不存在：%s" % source)


def _build_args(module_id: str, spec: dict[str, Any], ctx: dict[str, str],
                params: dict[str, Any], out_dir: str) -> list[str]:
    if module_id == "seg_view":
        source = str(params.get("source") or "").strip() or ctx.get("dataset_path", "")
        _check_image_dir(source, ctx)
        if not _dir_has_images(source, ctx):
            raise ValueError(
                "图像来源里没有 tif/tiff/png 图像（当前目录：%s）。"
                "请在「图像来源」里选一个带原图的数据集，或直接把图像目录的绝对路径"
                "粘进「图像来源」输入框再跑。" % source)
        base = ["--dir", source, "--out", out_dir]
    elif module_id == "segment_mosaiik":
        # 和 seg_view 同一套「图像来源」口径：留空就用当前任务的数据目录
        source = str(params.get("source") or "").strip() or ctx.get("dataset_path", "")
        _check_image_dir(source, ctx)
        if not _dir_has_images(source, ctx):
            raise ValueError(
                "图像来源里没有 tif/tiff 图像（当前目录：%s）。重分割必须有原始形态学图像，"
                "请在「图像来源」里选一个带原图的数据集，或直接粘贴图像目录的绝对路径。" % source)
        base = ["--dir", source, "--out", out_dir]
    elif module_id in ("fov_stitch", "qc_audit", "lowdepth", "fov_detail"):
        base = ["--dir", ctx.get("dataset_path", ""), "--out", out_dir]
    elif module_id == "fov_depth":
        base = ["--dir", ctx.get("dataset_path", ""), "--p1", ctx.get("h5ad", ""),
                "--out", out_dir]
    elif module_id == "annot_calib":
        # 只读注释阶段的簇表与 summary：标定不需要表达矩阵，也不需要重跑。
        # summary 里带着逐 marker 的均值/检出率，min_marker_expr 才能一起标定。
        base = ["--scores", f"{ctx.get('run_dir', '')}/annot/cluster_scores.csv",
                "--summary", f"{ctx.get('run_dir', '')}/annot/annotation_summary.json",
                "--out", out_dir]
    elif module_id in ("gene_expr", "niche", "spatial_gene", "spatial_qm", "lr_comm",
                       "diff_expr"):
        base = ["--h5ad", ctx.get("h5ad", ""), "--out", out_dir,
                "--adj", ctx.get("adj", "")]
    elif module_id == "de_between":
        base = ["--out", out_dir]
        for path, cond in _between_samples(params):
            base += ["--sample", f"{path}::{cond}"]
    elif module_id == "mixed_lineage":
        base = ["--h5ad", ctx.get("h5ad", ""), "--out", out_dir]
    elif module_id == "ora_enrich":
        # 输入二选一：自带列表优先，否则回落到最近一次样本间差异的逐基因表。
        # 两者都没有时立刻报错——让脚本去报「读不到文件」对用户没有帮助。
        base = ["--h5ad", ctx.get("h5ad", ""), "--out", out_dir]
        genes = str(params.get("genes") or "").strip()
        if genes:
            base += ["--genes", genes]
        else:
            de_csv = _latest_between_csv(ctx.get("run_dir", ""))
            if not de_csv:
                raise ValueError(
                    "没有可富集的输入：先跑一次「样本间差异（pseudobulk）」拿到差异基因，"
                    "或在「自定义基因列表」里直接填基因（逗号分隔）。")
            base += ["--de", de_csv]
    else:
        base = ["--out", out_dir]
    return base + _flags(params, spec)


_IMG_EXT = (".tif", ".tiff", ".png", ".jpg", ".jpeg", ".bmp")


def _walk_limited(base: "Path", max_depth: int = 4):
    """限深度遍历：CosMx 原始数据常见 ``<dataset>/Run*/CellLabels/*.tif``。"""
    import os

    root_depth = len(base.parts)
    for cur, dirs, files in os.walk(base):
        if len(Path(cur).parts) - root_depth >= max_depth:
            dirs[:] = []
        yield Path(cur), dirs, files


def _find_image_file(base: "Path") -> bool:
    if not base.exists():
        return False
    for _cur, _dirs, files in _walk_limited(base):
        if any(Path(f).suffix.lower() in _IMG_EXT for f in files):
            return True
    return False


def _find_mask_dir(base: "Path") -> bool:
    if not base.exists():
        return False
    for cur, dirs, _files in _walk_limited(base):
        if cur.name in ("CellLabels", "Morphology2D", "morphology", "CellLabels_2D"):
            return True
        if any(d in ("CellLabels", "Morphology2D", "morphology", "CellLabels_2D")
               for d in dirs):
            return True
    return False


def _has_images(ctx: dict[str, str]) -> bool:
    """分割对比需要原始图像；缺失时直接判不可用，而不是让脚本报错。

    远程模式下必须真去服务器看一眼：本地没有数据目录是常态，不能据此放行。
    """
    base = str(ctx.get("dataset_path") or "").rstrip("/")
    if not base:
        return False
    dirs = ("CellLabels", "Morphology2D", "morphology", "CellLabels_2D")
    if ctx.get("remote"):
        try:
            runner = AnalysisRunner()
            probe = " ".join(f"-o -name {d}" for d in dirs)[3:]
            res = runner.run_remote([
                "bash", "-lc",
                f"find '{base}' -maxdepth 4 \\( {probe} \\) -print -quit 2>/dev/null"])
            return bool((res.stdout or "").strip())
        except Exception:  # noqa: BLE001 - 探测失败时交由脚本自己报错
            return True
    from pathlib import Path
    q = Path(base)
    if not q.exists():
        return True
    return _find_mask_dir(q)


def _dir_has_images(path: str, ctx: dict[str, str]) -> bool:
    """目录里有没有可看的图像（tif/png/jpg）。远程模式必须真去服务器看。"""
    base = str(path or "").rstrip("/")
    if not base:
        return False
    if ctx.get("remote"):
        try:
            runner = AnalysisRunner()
            res = runner.run_remote([
                "bash", "-lc",
                f"find '{base}' -maxdepth 4 -type f "
                f"| grep -icE '\\.(tif|tiff|png|jpg|jpeg|bmp)$'",
            ])
            return int((res.stdout or "0").strip() or 0) > 0
        except Exception:  # noqa: BLE001 - 探测失败时交给脚本自己报错
            return True
    from pathlib import Path as _P

    q = _P(base)
    if not q.exists():
        return True
    return _find_image_file(q)


def _has_run_outputs(ctx: dict[str, str]) -> bool:
    """依赖任务产物的模块：确认主样本 h5ad 已经生成。

    任务停在 after_qc 之前时还没有 p1 h5ad，此时直接说清楚，而不是让脚本
    抛一长串 FileNotFoundError。
    """
    p = str(ctx.get("h5ad") or "")
    if not p:
        return False
    if ctx.get("remote"):
        try:
            runner = AnalysisRunner()
            res = runner.run_remote(["bash", "-lc", f"test -f '{p}' && echo yes"])
            return "yes" in (res.stdout or "")
        except Exception:  # noqa: BLE001
            return True
    from pathlib import Path
    return Path(p).exists()


def start(module_id: str, run_id: str, params: dict[str, Any] | None = None) -> dict[str, Any]:
    """登记并异步执行一个模块任务。"""
    if module_id not in MODULES:
        raise ValueError(f"unknown module: {module_id}")
    spec = MODULES[module_id]
    repo = _repo()
    rec = repo.get_run(run_id)
    if rec is None:
        raise ValueError("run not found")
    ctx = _ctx(rec)
    s = get_settings()
    job_id = uuid.uuid4().hex[:12]
    # 按 job 分目录：模块重跑会覆盖同名产物，共用目录时历史记录会互相覆盖
    out_dir = f"{ctx['run_dir']}/modules/{module_id}/{job_id}"
    # 目录等「前置条件都过了」再建：先 mkdir 再检查会在输出根下留下空壳目录，
    # 让 run_dir() 误以为历史任务就落在那里（见 config._looks_like_run）。
    job = repo.create_module_job(job_id, module_id, run_id,
                                 rec.dataset_ids[0] if rec.dataset_ids else "",
                                 params or {}, out_dir)
    if module_id == "seg_view":
        src = str((params or {}).get("source") or "").strip() or ctx.get("dataset_path", "")
        if not _dir_has_images(src, ctx):
            repo.update_module_job(
                job_id, status="UNAVAILABLE",
                error="这个目录里没有形态学图像（tif/png/jpg）。"
                      "请在「图像来源」里选一个带 CellLabels 的数据集，"
                      "或把图像目录的绝对路径粘进输入框。")
            return repo.get_module_job(job_id) or job
    if spec["needs"] == "run" and not _has_run_outputs(ctx):
        repo.update_module_job(
            job_id, status="UNAVAILABLE",
            error="该任务还没有主样本 h5ad（需要任务至少跑到聚类/注释阶段）。"
                  "也可以换一个已完成的任务再运行此模块。")
        return repo.get_module_job(job_id) or job
    if module_id == "ora_enrich" and not str((params or {}).get("genes") or "").strip():
        # 前置条件缺失不是「跑失败了」：卡片上应显示一句可执行的话，而不是红色错误
        if not _latest_between_csv(ctx.get("run_dir", "")):
            repo.update_module_job(
                job_id, status="UNAVAILABLE",
                error="还没有可富集的基因：先跑一次「样本间差异（pseudobulk）」拿到差异"
                      "基因，或在「基因列表」里直接填基因（逗号分隔）。")
            return repo.get_module_job(job_id) or job
    def _thread_entry() -> None:
        key = f"module:{job_id}"
        token = cancel.CURRENT_JOB.set(key)
        try:
            _execute(job_id, module_id, ctx, params or {})
        finally:
            cancel.clear(key)
            cancel.CURRENT_JOB.reset(token)

    t = threading.Thread(target=_thread_entry, daemon=True)
    t.start()
    return repo.get_module_job(job_id) or job


def _execute(job_id: str, module_id: str, ctx: dict[str, str],
             params: dict[str, Any]) -> None:
    repo = _repo()
    spec = MODULES[module_id]
    job = repo.get_module_job(job_id)
    if not job:
        return
    out_dir = job.get("output_dir") or ""
    # 目录在这里（真正开跑前）才建：start() 里提前 mkdir 会在输出根下留空壳
    if out_dir and not ctx.get("remote"):
        try:
            Path(out_dir).mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
    try:
        args = _build_args(module_id, spec, ctx, params, out_dir)
    except ValueError as exc:
        # 参数拼不出来（比如样本没填分组）时要把原因说给用户，而不是让线程静默死掉
        repo.update_module_job(job_id, status="FAILED", error=str(exc)[:1500])
        return
    repo.update_module_job(job_id, status="RUNNING")
    key = f"module:{job_id}"
    if cancel.is_cancelled(key):
        repo.update_module_job(job_id, status="STOPPED", error="用户停止任务")
        return
    try:
        runner = AnalysisRunner()
        res = runner.execute(spec["script"], args, timeout=int(spec.get("timeout", 1800)))
    except Exception as exc:  # noqa: BLE001 - 模块失败不能影响服务
        if cancel.is_cancelled(key):
            repo.update_module_job(job_id, status="STOPPED", error="用户停止任务")
        else:
            repo.update_module_job(job_id, status="FAILED",
                                   error=f"{type(exc).__name__}: {exc}"[:1500])
        return
    if cancel.is_cancelled(key) or getattr(res, "stopped", False):
        repo.update_module_job(job_id, status="STOPPED", error="用户停止任务")
        return
    if not res.ok:
        detail = ((res.stderr or "") + (res.stdout or ""))[-1500:]
        repo.update_module_job(job_id, status="FAILED", error=detail)
        return
    # 产物同步回本地，前端只读本地文件
    if ctx.get("remote"):
        try:
            from cosmx_platform.services.sync import sync_run
            sync_run(job["run_id"])
        except Exception as exc:  # noqa: BLE001
            print(f"[modules] sync failed: {exc}", flush=True)
    if cancel.is_cancelled(f"module:{job_id}"):
        repo.update_module_job(job_id, status="STOPPED", error="用户停止任务")
        return
    summary_path = _local_out(job["run_id"], module_id, job_id) / spec.get("summary", "")
    summary: dict[str, Any] = {}
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except ValueError:
            summary = {}
    repo.update_module_job(job_id, status="DONE", summary=summary, error="")
    _prune_stale(summary_path.parent, summary, keep_extra=spec.get("summary", ""))
    _refresh_report(job["run_id"])


def _refresh_report(run_id: str) -> None:
    """模块补跑完成后，已有报告要跟着重出（失败不影响模块结果）。

    以前模块产物只在模块页可见，报告仍是模块跑之前的旧版本——实测 D4 单样本
    `d4_mc3_P1` 补跑 de_between 后，report_r1.html 里仍没有「样本间差异」章。
    只在盘上已有 report_r*.html 时刷；没有报告的任务（还在主线/失败）不生成。
    """
    try:
        base = run_dir(run_id, get_settings())
        if not any(base.glob("report_r*.html")):
            return
        rec = _repo().get_run(run_id)
        if rec is None:
            return
        from cosmx_platform.services.report import render_report
        render_report(rec)
    except Exception as exc:  # noqa: BLE001 - 模块成功不因重出报告失败而回滚
        print(f"[modules] report refresh failed: {exc}", flush=True)


def _prune_stale(out: Path, summary: dict[str, Any],
                 keep_extra: str = "") -> None:
    """删掉本次运行没有产出的旧文件。

    模块固定写到 ``<run>/modules/<id>/``，换参数重跑时旧产物会留在目录里
    （最典型的是换了视野号之后的 ``fov_zoom_<旧视野>.png``）。同步是从远程往
    本地拷、不会删，所以这里按脚本自己报的 ``files`` 清单反向清理一次，
    免得界面上把上次的图当成本次结果。只在清单非空且确实存在时才动。
    """
    names = summary.get("files")
    if not isinstance(names, list) or not names:
        return
    keep = {str(n) for n in names}
    if keep_extra:
        # 脚本是「先收集 files 清单、后写 summary」，清单里天然不含自己那份
        # summary.json；不显式保留的话刚写完就被当成旧产物删掉（低深度模块
        # 的 depth_summary.json 就这么丢过）。
        keep.add(keep_extra)
    if not all((out / n).exists() for n in keep):
        return
    # 同名不同格式（.png 与 .pdf 是同一张图的两版）要一起留，否则清理会把
    # 脚本刚写出的矢量 PDF 当作旧产物删掉。
    stems = {Path(n).stem for n in keep}
    for p in out.iterdir():
        if not p.is_file() or p.name in keep:
            continue
        if p.stem in stems:
            continue
        try:
            p.unlink()
        except OSError:
            pass


def _local_out(run_id: str, module_id: str, job_id: str = "") -> Path:
    """模块产物在本地磁盘的目录。

    新任务按 job 分目录（``<run>/modules/<id>/<job_id>/``）：模块重跑会覆盖
    同名文件，共用目录时「查看历史结果」点开看到的是**最新那次**的图，
    等于在骗人。旧任务没有 job 子目录，退回上一层（产物直接放在模块目录里）。
    """
    base = run_dir(run_id, get_settings()) / "modules" / module_id
    if job_id:
        d = base / job_id
        if d.is_dir():
            return d
    return base


def artifact_dir(job: dict[str, Any]) -> Path:
    """某个 job 自己的产物目录（job_detail 与文件下载共用同一套判定）。"""
    return _local_out(str(job.get("run_id") or ""), str(job.get("module_id") or ""),
                      str(job.get("job_id") or ""))


def latest_job_ids(run_id: str) -> dict[str, str]:
    """该任务下每个模块最新一次执行的 job_id。

    结果文件列表靠它把历史 job 的产物挡在外面——否则同一个模块跑三次，
    面板里会出现三份同名图，分不清哪份是当前结论。
    """
    out: dict[str, str] = {}
    try:
        for j in _repo().module_jobs(run_id=run_id, limit=500):
            out.setdefault(str(j["module_id"]), str(j["job_id"]))
    except Exception:  # noqa: BLE001 - 拿不到就不做过滤，不影响列表本身
        return {}
    return out


def _hidden_path():
    from cosmx_platform.config import state_dir
    return state_dir() / "hidden_module_jobs.json"


def hidden_job_ids() -> set[str]:
    """被「隐藏已结束」藏起来的执行记录（可恢复，产物不动）。

    RNA 侧原来只有「清空」——记录连同产物目录一起删，错了没法回头；
    蛋白的模块记录是可恢复的隐藏，两边统一到这个更安全的做法。
    """
    import json as _json
    p = _hidden_path()
    if not p.is_file():
        return set()
    try:
        data = _json.loads(p.read_text(encoding="utf-8"))
    except Exception:      # noqa: BLE001 - 坏文件当空
        return set()
    return {str(x) for x in (data or [])}


def _save_hidden(ids: set[str]) -> None:
    import json as _json
    p = _hidden_path()
    try:
        p.write_text(_json.dumps(sorted(ids), ensure_ascii=False, indent=2),
                     encoding="utf-8")
    except OSError:
        pass


def restore_hidden_jobs() -> dict[str, Any]:
    ids = hidden_job_ids()
    if ids:
        _save_hidden(set())
    return {"restored": len(ids)}


def list_jobs(run_id: str = "", module_id: str = "", limit: int = 50) -> dict[str, Any]:
    """模块执行历史（任务历史里「扩展分析」那一栏的数据源）。"""
    _sweep_stale()
    rows = _repo().module_jobs(module_id=module_id or None,
                               run_id=run_id or None,
                               limit=max(1, min(int(limit or 50), 500)))
    hid = hidden_job_ids()
    jobs = []
    for j in rows:
        if j["job_id"] in hid:
            continue
        try:
            summ = json.loads(j.get("summary") or "{}")
        except (TypeError, ValueError):
            summ = {}
        jobs.append({
            "job_id": j["job_id"], "module_id": j["module_id"],
            "run_id": j["run_id"], "dataset_id": j.get("dataset_id", ""),
            "status": j["status"], "params": j.get("params") or {},
            "created_at": j.get("created_at", ""), "updated_at": j.get("updated_at", ""),
            # 只回摘要里的标题行，不回整份 summary：清单接口要轻
            "headline": str(summ.get("headline") or summ.get("title") or ""),
            "n_files": len(summ.get("files") or []) if isinstance(summ.get("files"), list) else 0,
            "error": str(j.get("error") or "")[:300],
        })
    return {"jobs": jobs, "n": len(jobs)}


def _rm_tree(d: Path) -> int:
    """删除目录树，返回删掉的文件数（先删文件再自底向上删空目录）。"""
    n = 0
    for p in sorted(d.rglob("*"), key=lambda q: -len(q.parts)):
        try:
            if p.is_file():
                p.unlink()
                n += 1
            elif p.is_dir() and not any(p.iterdir()):
                p.rmdir()
        except OSError:
            continue  # 单个文件被占用不影响其余
    try:
        d.rmdir()
    except OSError:
        pass
    return n


def _own_dir(job: dict[str, Any]) -> Path | None:
    """这个 job **专属**的产物目录；没有则 None。

    旧任务的产物直接平铺在 ``modules/<id>/`` 里，和同模块其它 job 共用——
    那种情况绝不能删，否则会顺手毁掉当前模块的结果。判定标准就是目录名
    是否等于 job_id。
    """
    base = run_dir(str(job.get("run_id") or ""), get_settings()) / "modules" / str(
        job.get("module_id") or "")
    d = base / str(job.get("job_id") or "")
    return d if d.is_dir() else None


def stop_job(job_id: str) -> dict[str, Any]:
    """请求停止一个正在排队/运行的扩展分析任务。"""
    repo = _repo()
    job = repo.get_module_job(job_id)
    if not job:
        raise ValueError("job not found")
    st = str(job.get("status"))
    if st not in ("QUEUED", "RUNNING"):
        raise ValueError(f"任务当前状态为 {st}，无法停止")
    cancel.request(f"module:{job_id}")
    repo.update_module_job(job_id, status="STOPPED", error="用户停止任务")
    return repo.get_module_job(job_id) or job


def delete_job(job_id: str) -> dict[str, Any]:
    """删掉一条执行记录（连带它自己的产物目录）。"""
    repo = _repo()
    job = repo.get_module_job(job_id)
    if not job:
        raise ValueError("job not found")
    if str(job.get("status")) in ("QUEUED", "RUNNING"):
        raise ValueError("任务还在运行，等它结束再删除")
    d = _own_dir(job)
    n = _rm_tree(d) if d is not None else 0
    with repo._connect() as c:
        c.execute("DELETE FROM module_jobs WHERE job_id=?", (job_id,))
    return {"deleted": job_id, "n_files": n,
            "kept_files": d is None,
            "note": "旧任务的产物与同模块其它执行共用目录，只删记录" if d is None else ""}


def clear_jobs(run_id: str = "", module_id: str = "") -> dict[str, Any]:
    """隐藏已结束的执行记录（按任务/模块筛选）；产物一个都不删，可恢复。

    要删产物请用单行的 :func:`delete_job`——批量删文件是不可逆的，
    而「记录没了就找不回那次执行的参数」，所以批量只做隐藏。
    """
    if not run_id and not module_id:
        raise ValueError("至少指定 run_id 或 module_id，避免一次隐藏全部记录")
    rows = _repo().module_jobs(module_id=module_id or None,
                               run_id=run_id or None, limit=500)
    hid = hidden_job_ids()
    hidden, skipped = 0, 0
    for j in rows:
        if str(j.get("status")) in ("QUEUED", "RUNNING"):
            skipped += 1  # 还在跑的留着
            continue
        hid.add(str(j["job_id"]))
        hidden += 1
    if hidden:
        _save_hidden(hid)
    return {"hidden": hidden, "skipped": skipped,
            "run_id": run_id, "module_id": module_id}


def list_fovs(run_id: str) -> dict[str, Any]:
    """该任务有哪些视野可选（给「单视野细查」的下拉用）。

    读的是已同步回来的 ``qc/fov_qc.csv``：每个视野一行，含细胞数与低深度占比，
    正好就是「该选哪个视野」需要的信息。任务还没跑到质控阶段时返回空列表，
    前端会退化成手填视野号。
    """
    out: dict[str, Any] = {"run_id": run_id, "fovs": [], "source": ""}
    if not run_id:
        return out
    p = run_dir(run_id, get_settings()) / "qc" / "fov_qc.csv"
    if not p.exists():
        return out
    import csv
    rows: list[dict[str, Any]] = []
    with p.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                rows.append({
                    "fov": int(float(r["fov"])),
                    "n_cells": int(float(r.get("n_cells") or 0)),
                    "low_frac": round(float(r.get("low_frac") or 0) * 100, 1),
                    "counts_med": round(float(r.get("med_counts") or 0), 1),
                })
            except (KeyError, TypeError, ValueError):
                continue
    out["fovs"] = sorted(rows, key=lambda x: x["fov"])
    out["source"] = "qc/fov_qc.csv"
    return out


def job_detail(job_id: str) -> dict[str, Any]:
    """任务状态 + 产物清单 + 摘要，前端一个请求渲染完。"""
    _sweep_stale()
    repo = _repo()
    job = repo.get_module_job(job_id)
    if not job:
        raise ValueError("job not found")
    files: list[dict[str, Any]] = []
    out = artifact_dir(job)
    if out.exists():
        for p in sorted(out.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(out).as_posix()
            # JSON 属内部文件：界面不列、不下载；只有交互图要用的表达矩阵
            # 保留在任务明细里（前端隐藏），并走专用数据接口读取
            if p.suffix.lower() == ".json" and rel != "gene_expression.json":
                continue
            url = (f"/api/v1/modules/jobs/{job_id}/gene_expression"
                   if rel == "gene_expression.json"
                   else f"/api/v1/modules/jobs/{job_id}/file?name={rel}")
            item = {
                "name": rel,
                "size": p.stat().st_size,
                "kind": p.suffix.lstrip(".").lower(),
                "url": url,
            }
            # 带上像素宽高：前端靠宽高比决定这张图是否该独占一行
            # （六联图、带状图塞进 280px 的格子里字全糊成一团）
            if item["kind"] in ("png", "jpg", "jpeg"):
                try:
                    from PIL import Image
                    with Image.open(p) as im:
                        item["w"], item["h"] = int(im.width), int(im.height)
                except Exception:  # noqa: BLE001 - 读不出尺寸不影响下载
                    pass
            files.append(item)
    job["files"] = files
    if isinstance(job.get("summary"), str):
        try:
            job["summary"] = json.loads(job["summary"] or "{}")
        except ValueError:
            job["summary"] = {}
    return job

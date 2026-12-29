# -*- coding: utf-8 -*-
"""端到端回归：提交一次真实任务 → 轮询 → 逐项核对产物与报告。

为什么要有它：0.3.23 那次真跑一次，才抓到「本地模式数据已就位时不写接入契约、
报告第 2 章两段永远是空的」这种只在真实执行路径上才出现的缺陷。重渲报告用的是
**已有产物**，天然绕过了「新任务会不会产出这些产物」这一层。这个脚本让每版都能
在几分钟内自证一遍，而不是靠人记得去跑。

设计上的两条约束：

1. **不写任何内网信息**。地址、账号、数据名一律从命令行或环境变量来，脚本本身
   可以随包发布（默认值只有本地 127.0.0.1:8000）。
2. **只走 HTTP**。状态、产物 JSON、中英文报告都能从接口取（``/api/v1/runs/<id>``、
   ``/api/v1/internal/json/<id>/<relpath>``（内部 JSON）、``/api/v1/reports/<id>``），所以脚本不需要
   SSH，也不需要知道远端 run 目录长什么样。

用法::

    # 单样本最小回归
    python scripts/regress_e2e.py --base-url http://10.0.0.9:8900 \\
        --datasets kidney_tumor14 --tissue kidney --no-stability

    # 多样本：整合 + 空间 + 稳定性全开（覆盖「联合对象上跑空间邻域」这条路径）
    python scripts/regress_e2e.py --base-url http://10.0.0.9:8900 \\
        --datasets kidney_tumor6,kidney_tumor14 --tissue kidney --integration

退出码 0 表示全部通过；1 表示有项目不通过（明细见输出末尾的汇总表）。
"""
from __future__ import annotations

import argparse
import base64
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

# 提交时只保留 AnalysisConfig 的字段：``GET /api/v1/config`` 返回的是 yaml 结构
# （还带 run / analysis / server 段），整份 POST 回去时 ``run`` 段会被忽略，
# 于是 ``confirm_mode`` 不生效、任务停在等待确认——0.3.23 就这么卡过一次。
CONFIG_FIELDS = (
    "purpose", "confirm_mode", "dataset_ids", "random_seed", "output_format",
    "language", "theme", "ingest", "reader", "integration", "segmentation",
    "resources", "qc", "cluster", "annotate", "transfer", "adjudicate",
    "stability", "evaluate", "spatial_neighborhood", "report",
)
# yaml 顶层 run 段里要搬进扁平结构的字段
RUN_FIELDS = ("purpose", "confirm_mode", "random_seed", "output_format",
              "language", "theme")
TERMINAL = ("COMPLETED", "FAILED", "INTERRUPTED")


class Client:
    def __init__(self, base: str, user: str = "", password: str = "") -> None:
        self.base = base.rstrip("/")
        self.auth = (base64.b64encode(f"{user}:{password}".encode()).decode()
                     if user else "")

    def raw(self, path: str, data: dict | None = None,
            timeout: int = 180, method: str = "") -> bytes:
        req = urllib.request.Request(
            self.base + path,
            data=json.dumps(data).encode() if data is not None else None,
            headers={"Content-Type": "application/json"},
            method=method or ("POST" if data is not None else "GET"))
        if self.auth:
            req.add_header("Authorization", f"Basic {self.auth}")
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as exc:  # 把服务端原因带出来，别只说 500
            body = exc.read().decode("utf-8", "replace")[:400]
            raise RuntimeError(f"{path} → HTTP {exc.code}: {body}") from exc

    def json(self, path: str, data: dict | None = None,
             timeout: int = 180) -> Any:
        return json.loads(self.raw(path, data, timeout).decode("utf-8", "replace"))

    def text(self, path: str, timeout: int = 180) -> str:
        return self.raw(path, timeout=timeout).decode("utf-8", "replace")

    def artifact_json(self, run_id: str, relpath: str) -> dict | None:
        """读内部结构化产物（仅本回归脚本使用）；不存在时当成「没有」。"""
        try:
            return self.json(f"/api/v1/internal/json/{run_id}/{relpath}")
        except RuntimeError:
            return None

    def first_json(self, run_id: str, *relpaths: str) -> tuple[dict, str]:
        """按顺序找第一个存在的产物。

        同一个含义在不同模式下落在不同文件：单样本的计数分布写在
        ``integration/qc_summary.json``（质控阶段只产 FOV 级的
        ``qc/fov_qc_summary.json``），老的远程产物又可能在 ``qc/qc_summary.json``。
        写死一个路径会在换模式时假失败。
        """
        for rel in relpaths:
            data = self.artifact_json(run_id, rel)
            if data:
                return data, rel
        return {}, ""


def build_config(raw: dict, args: argparse.Namespace) -> dict:
    cfg = {k: v for k, v in raw.items() if k in CONFIG_FIELDS}
    for k in RUN_FIELDS:
        if k in (raw.get("run") or {}):
            cfg[k] = raw["run"][k]
    cfg["confirm_mode"] = "auto"          # 回归不能卡在人工确认
    cfg["dataset_ids"] = list(args.dataset_list)

    ann = dict(cfg.get("annotate") or {})
    if args.tissue:
        ann["tissue"] = args.tissue
    if args.species:
        ann["organism"] = args.species
    cfg["annotate"] = ann

    integ = dict(cfg.get("integration") or {})
    integ["enabled"] = bool(args.integration)
    if args.integration:
        integ["dataset_ids"] = list(args.dataset_list)
    cfg["integration"] = integ

    cfg["spatial_neighborhood"] = dict(
        cfg.get("spatial_neighborhood") or {}, enabled=bool(args.spatial))
    stab = dict(cfg.get("stability") or {}, enabled=bool(args.stability))
    if args.integration and args.stability:
        # 整合模式下稳定性默认关闭（网格要按样本数×9 组重跑联合聚类），
        # 不显式打开的话「稳定性=开」只是配置上写着开、实际被跳过。
        stab["in_integrated"] = True
    # counts 是整数档位：转成 float 会写出 "70.0"，而计算脚本对 min_counts 做
    # int(x) —— 现场就是被这一处拖崩过一次（报错在脚本里，看不出是调用方给错）。
    if args.stability_counts:
        stab["min_counts_grid"] = [int(float(x)) for x in
                                   args.stability_counts.split(",") if x.strip()]
    if args.stability_resolutions:
        stab["resolution_grid"] = [float(x) for x in
                                   args.stability_resolutions.split(",") if x.strip()]
    cfg["stability"] = stab
    return cfg


def poll(cli: Client, run_id: str, timeout: int) -> dict:
    t0 = time.time()
    last = ""
    while time.time() - t0 < timeout:
        d = cli.json(f"/api/v1/runs/{run_id}")
        stages = d.get("stages") or []
        done = [s for s in stages if s.get("state") == "done"]
        cur = [s["name"] for s in stages if s.get("state") == "current"]
        line = f"{int(time.time() - t0):4d}s {d.get('status')} {len(done)}/{len(stages)}"
        if cur:
            line += f" · {cur[0]}"
        if line != last:
            print(line, flush=True)
            last = line
        if d.get("status") in TERMINAL:
            print(f"终态 {d.get('status')}（{int(time.time() - t0)} 秒）", flush=True)
            return d
        time.sleep(15)
    raise RuntimeError(f"超过 {timeout} 秒仍未结束：{run_id}")


def check_report(cli: Client, run_id: str, want_en: bool,
                 llm_ready: bool = True) -> list[dict]:
    """报告里该有的段落：缺一段就是产物没进报告，不是文案问题。"""
    rows: list[dict] = []
    try:
        zh = cli.text(f"/api/v1/reports/{run_id}")
    except RuntimeError as exc:
        # 任务失败时报告根本不会生成；这本身就是要报出来的结论，不该让整个
        # 回归脚本抛栈（否则前面的产物核对结果全部丢掉）
        return [{"item": "中文报告可打开", "ok": False, "detail": str(exc)[:200]}]
    # 这几条是 0.3.17–0.3.24 加的能力，缺任何一条都说明报告层与脚本层没接上
    for kw in ("数据接入", "panel 与阈值是否匹配", "注释阈值敏感度",
               "未定类的原因"):
        rows.append({"item": f"报告含「{kw}」", "ok": kw in zh,
                     "detail": "" if kw in zh else "未出现"})
    if not want_en:
        return rows
    en = cli.text(f"/api/v1/reports/{run_id}?language=en")
    rows.append({"item": "英文报告可打开", "ok": len(en) > 1000,
                 "detail": f"{len(en)} 字节"})
    left = [n for n in _text_nodes(en) if _has_zh(n)]
    if llm_ready:
        rows.append({"item": "英文报告无残留中文", "ok": not left,
                     "detail": f"{len(left)} 处，例：{left[:2]}" if left else ""})
    else:
        # 本实例没配大模型：缓存只覆盖历史句子，本任务特有的段落必然漏译。
        # 这时唯一的硬指标是「报告自己说清楚了」——卷首有未翻全的提示。
        marked = "This English edition is incomplete" in en
        rows.append({"item": "英文版如实标注未翻全（本实例无大模型）",
                     "ok": marked or not left,
                     "detail": f"残留中文 {len(left)} 处，"
                               + ("卷首有提示" if marked else "且卷首没有提示")})
    return rows


def _text_nodes(html: str) -> list[str]:
    import re

    body = re.sub(r"<(style|script)\b.*?</\1>", "", html, flags=re.S | re.I)
    # 与 report_i18n 同一条正则：文本里的裸 '>' 合法，'<' 才是标签起点
    return [n.strip() for n in re.findall(r">([^<]+)<", body)]


def _has_zh(text: str) -> bool:
    import re

    return bool(re.search(r"[\u4e00-\u9fff]", text))


def check(run: dict, cli: Client, args: argparse.Namespace) -> list[dict]:
    rid = run["run_id"]
    rows: list[dict] = []

    stages = run.get("stages") or []
    bad = [s["name"] for s in stages
           if s.get("state") not in ("done", "skipped", "reused", "pending")]
    rows.append({"item": "全部阶段成功", "ok": not bad,
                 "detail": f"异常：{bad}" if bad else
                           f"{len([s for s in stages if s.get('state') == 'done'])} 个完成"})
    fail = [e for e in (run.get("events") or [])
            if str(e.get("status")) == "FAILED"]
    for ev in fail:
        why = (ev.get("message") or ev.get("error") or "").strip()
        rows.append({"item": f"阶段「{ev.get('stage')}」无错误",
                     "ok": False,
                     "detail": (why[-400:] or "（事件里没有留下原因）")})

    # 接入契约：报告第 2 章的两段都读它，缺了就是「报告少两节」
    man = cli.artifact_json(rid, "ingest/manifest.json") or {}
    rows.append({"item": "接入契约存在", "ok": bool(man.get("vendor")),
                 "detail": f"vendor={man.get('vendor')} "
                           f"panel={(man.get('panel') or {}).get('n_genes')}"})
    rows.append({"item": "契约含覆盖矩阵", "ok": bool(man.get("coverage")),
                 "detail": "human/mouse 两份" if man.get("coverage") else "缺 coverage"})

    qc, qc_path = cli.first_json(rid, "p1/qc_summary.json",
                                 "integration/qc_summary.json",
                                 "qc/qc_summary.json")
    rows.append({"item": "质控产物完整",
                 "ok": bool(qc.get("n_cells_kept") and qc.get("thresholds")),
                 "detail": f"{qc_path}：保留 {qc.get('n_cells_kept')}/"
                           f"{qc.get('n_cells_raw')}，"
                           f"中位 counts {qc.get('median_counts_raw')}"})

    ann, ann_path = cli.first_json(rid, "annot/annotation_summary.json")
    rows.append({"item": "注释含阈值敏感度", "ok": bool(ann.get("margin_sweep")),
                 "detail": f"阈值 {((ann.get('margin_sweep') or {}).get('margins'))}"
                           if ann.get("margin_sweep") else "缺 margin_sweep"})

    if args.integration:
        # 整合是另一条主路径：逐样本聚类被取消，注释/稳定性/空间都改读联合对象。
        # 只验产物「在不在」不够——批量 ASW 没下降说明校正根本没起作用。
        ig, ig_path = cli.first_json(rid, "integration/integration_summary.json")
        before = ig.get("batch_asw_before")
        after = ig.get("batch_asw_after")
        rows.append({"item": "整合产物存在",
                     "ok": bool(ig.get("n_cells")),
                     "detail": f"{ig_path}：{ig.get('n_cells')} 细胞，"
                               f"方法 {ig.get('method')}，"
                               f"{ig.get('n_clusters')} 个簇"})
        rows.append({"item": "批次校正生效",
                     "ok": (before is None or after is None or float(after) < float(before)),
                     "detail": f"batch ASW {before} → {after}，"
                               f"混合熵 {ig.get('mixing_entropy')}"})

    if args.spatial:
        sp = cli.artifact_json(rid, "spatial/spatial_summary.json") or {}
        rows.append({"item": "空间邻域产物存在", "ok": bool(sp.get("n_edges")),
                     "detail": f"status={sp.get('status')} "
                               f"分组={sp.get('n_groups')} 边={sp.get('n_edges')}"})
        if args.integration and len(args.dataset_list) > 1:
            # 这条是 0.3.19 的核心：多样本必须按「样本 + FOV」分组，边数按样本分开
            rows.append({"item": "多样本按样本建图",
                         "ok": int(sp.get("n_samples") or 0) > 1
                               and len(sp.get("edges_by_sample") or {}) > 1,
                         "detail": f"样本 {sp.get('n_samples')}，"
                                   f"各样本边数 {sp.get('edges_by_sample')}"})
        zh = cli.text(f"/api/v1/reports/{rid}")
        # 流程内真的跑过 → 不该出现「事后补跑」标记；出现说明 config 与产物对不上
        rows.append({"item": "报告未误标事后补跑", "ok": "事后补跑" not in zh,
                     "detail": "出现了「事后补跑」标记" if "事后补跑" in zh else ""})
        if args.integration and len(args.dataset_list) > 1:
            rows.append({"item": "报告含各样本边数", "ok": "各样本边数" in zh,
                         "detail": "" if "各样本边数" in zh else "未出现"})

    if args.stability:
        st = cli.artifact_json(rid, "evaluation/evaluation.json") or {}
        rows.append({"item": "评估含稳定性", "ok": bool(st.get("stability")),
                     "detail": "有 stability 段" if st.get("stability")
                               else "缺 stability 段"})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description="端到端回归（HTTP 提交 → 轮询 → 核对）")
    ap.add_argument("--base-url", default="http://127.0.0.1:8000",
                    help="被测实例地址（可写实例，不能是只读演示站）")
    ap.add_argument("--user", default="", help="有 Basic 认证时给用户名")
    ap.add_argument("--password", default="", help="有 Basic 认证时给密码")
    ap.add_argument("--datasets", required=True,
                    help="样本 id，多个用逗号分隔（如 a,b）；多样本时自动建议开整合")
    ap.add_argument("--tissue", default="", help="组织（报告与亚型判定要用）")
    ap.add_argument("--species", default="human", choices=("human", "mouse"))
    ap.add_argument("--integration", action="store_true",
                    help="开启多样本整合（会跳过逐样本聚类）")
    ap.add_argument("--no-spatial", dest="spatial", action="store_false",
                    help="关闭空间邻域（默认跟随配置，通常已是开启）")
    ap.add_argument("--no-stability", dest="stability", action="store_false",
                    help="关闭稳定性网格（省 5–8 分钟；只看链路时用）")
    ap.add_argument("--no-english", dest="english", action="store_false",
                    help="不生成/不核对英文报告")
    ap.add_argument("--timeout", type=int, default=3600, help="轮询超时（秒）")
    ap.add_argument("--stability-counts", default="",
                    help="稳定性网格的 counts 档位，如 \"90\"（默认沿用配置的三档）")
    ap.add_argument("--stability-resolutions", default="",
                    help="稳定性网格的分辨率档位，如 \"0.8\"（默认沿用配置的三档）")
    ap.add_argument("--run-id", default="", help="自定义 run id（默认 regress_<时分秒>）")
    ap.add_argument("--reuse", action="store_true",
                    help="不提交新任务，直接核对已存在的 --run-id（改了核对项后复验用）")
    ap.add_argument("--purge", action="store_true", help="跑完删掉这个任务")
    ap.add_argument("--json-out", default="", help="把核对结果写成 JSON")
    ap.set_defaults(spatial=True, stability=True, english=True)
    args = ap.parse_args()
    args.dataset_list = [s.strip() for s in args.datasets.split(",") if s.strip()]
    if len(args.dataset_list) > 1 and not args.integration:
        print("[提示] 给了多个样本但没开 --integration：会逐样本各自聚类，"
              "空间邻域也只按单样本建图", flush=True)

    cli = Client(args.base_url, args.user, args.password)
    health = cli.json("/api/v1/health")
    if health.get("readonly"):
        print("这个实例是只读的，提交不了任务；换一个可写实例再跑", file=sys.stderr)
        return 2
    print(f"目标 {args.base_url} · python={health.get('python')} "
          f"· 样本 {args.dataset_list}", flush=True)

    cfg = build_config(cli.json("/api/v1/config"), args)
    rid = args.run_id or time.strftime("regress_%H%M%S")
    # 配置回执：回归失败时最常见的两个原因就是「整合没开」和「空间被关」
    print(f"配置：整合={cfg['integration']['enabled']} "
          f"空间={cfg['spatial_neighborhood']['enabled']} "
          f"稳定性={cfg['stability']['enabled']} "
          f"组织={cfg['annotate'].get('tissue')}", flush=True)
    if not args.reuse:
        cli.json("/api/v1/runs", {"run_id": rid, "dataset_ids": args.dataset_list,
                                  "config": cfg})
        print(f"已提交 {rid}", flush=True)
    else:
        print(f"复用已有任务 {rid}（不提交）", flush=True)

    run = poll(cli, rid, args.timeout)
    rows = check(run, cli, args)
    # 有没有大模型决定英文报告能不能翻全：没有时只能核对「报告如实标注了未翻全」
    try:
        llm_ready = bool((cli.json("/api/v1/capabilities").get("llm")
                          or {}).get("ready"))
    except RuntimeError:
        llm_ready = True
    rows += check_report(cli, rid, args.english, llm_ready)

    print("\n=== 核对结果 ===")
    for r in rows:
        mark = "OK  " if r["ok"] else "FAIL"
        print(f"  [{mark}] {r['item']}" + (f"  — {r['detail']}" if r["detail"] else ""))
    bad = [r for r in rows if not r["ok"]]
    print(f"\n{len(rows) - len(bad)}/{len(rows)} 项通过"
          + ("" if not bad else f"，{len(bad)} 项不通过"), flush=True)

    if args.json_out:
        Path(args.json_out).write_text(
            json.dumps({"run_id": rid, "status": run.get("status"),
                        "checks": rows}, ensure_ascii=False, indent=2),
            encoding="utf-8")
    if args.purge:
        try:
            # 删除走 DELETE（服务端把 run 目录移进 .trash，不是真删）
            cli.raw(f"/api/v1/runs/{rid}", timeout=120, method="DELETE")
            print(f"已删除 {rid}")
        except RuntimeError as exc:
            print(f"[warn] 删除失败：{exc}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())

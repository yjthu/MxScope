#!/usr/bin/env python3
"""全功能验收：一条命令把平台的主要能力跑一遍，产出可读的验收报告。

与 ``verify_protein.py`` / ``verify_joint.py`` 的分工：那两个是「失败路径优先」
的专项核对，这个脚本是**体检单**——按用户实际会走的顺序，对着一套干净数据
（默认 ``audit_rna``）验证：

* 环境与配置：健康、运行模式、参数 schema 的中英覆盖、模块目录；
* RNA 主流程：13 阶段产物、10 张图表数据、报告（中/英）、结果包 ZIP、样本库回写；
* 扩展模块：FOV 拼接、低深度、基因表达、注释标定四个模块各跑一次；
* 蛋白：扫目录 → 提交 qc+cluster → 产物与 ZIP → 分割核查模块；
* 联合分析：对齐诊断 → 提交 → 结果表 → 打包；
* 对话：问指标（走工具/本地回退）、提改动（规则或模型给出 patch）。

用法::

    COSMX_CONFIG_PROFILE=windows .venv/Scripts/python.exe scripts/verify_all.py \
        --run-id audit_rna

产物：``verification/verify_all_<时间戳>.md`` 与同名 ``.json``。
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# 端口可改：安装包实例跑在 8777 之类的端口上时，脚本不能写死 8765，
# 否则会去测另一个实例（数据、venv 全都对不上）。
BASE = os.environ.get("COSMX_API_BASE", "http://127.0.0.1:8765/api/v1").rstrip("/")
ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "verification"
def _demo_protein_sample() -> str:
    """蛋白演示样本的位置：安装包里是 <root>/data/protein_demo，开发目录里是
    <repo>/data_local/protein_demo。写死开发机路径的话，装到别人机器上这一步必挂。"""
    env = os.environ.get("COSMX_PROTEIN_SAMPLE")
    if env and Path(env).is_dir():
        return env
    for cand in (ROOT.parent / "data" / "protein_demo",
                 ROOT / "data" / "protein_demo",
                 ROOT / "data" / "raw" / "protein_demo"):
        if cand.is_dir():
            return str(cand)
    return ""


PROTEIN_SAMPLE = _demo_protein_sample()

rows: list[dict] = []
section = ""
t_section = 0.0


def call(path: str, method: str = "GET", body: dict | None = None,
         timeout: int = 300, raw: bool = False):
    data = None if body is None else json.dumps(body).encode("utf-8")
    req = urllib.request.Request(BASE + path, data=data, method=method,
                                 headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            payload = r.read()
            if raw:
                return r.status, payload, dict(r.headers)
            try:
                return r.status, json.loads(payload.decode("utf-8") or "null")
            except Exception:  # noqa: BLE001 - 非 JSON 也当成功返回
                return r.status, {"_text": payload[:200].decode("utf-8", "replace")}
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read().decode("utf-8"))
        except Exception:  # noqa: BLE001
            return e.code, {}
    except Exception as e:  # noqa: BLE001 - 连接失败要记成 FAIL 而不是崩掉
        return 0, {"_error": f"{type(e).__name__}: {e}"}


def begin(name: str) -> None:
    global section, t_section
    if section:
        print(f"  ── {section}: {sum(1 for r in rows if r['section']==section and r['ok'])}"
              f"/{sum(1 for r in rows if r['section']==section)} 通过"
              f"（{time.time()-t_section:.1f}s）")
    section = name
    t_section = time.time()
    print(f"\n[{name}]")


def ck(name: str, ok: bool, detail: str = "") -> bool:
    rows.append({"section": section, "name": name, "ok": bool(ok),
                 "detail": str(detail)[:300]})
    print(("  ✓ " if ok else "  ✗ ") + name + (f"  · {detail}" if detail and not ok else ""))
    return bool(ok)


def wait_job(path: str, done=("DONE", "FAILED", "UNAVAILABLE"), timeout: int = 900,
             interval: float = 3.0) -> tuple[dict, float]:
    t0 = time.time()
    job: dict = {}
    while time.time() - t0 < timeout:
        st, job = call(path)
        if st == 200 and str(job.get("status") or "") in done:
            return job, time.time() - t0
        time.sleep(interval)
    return job, time.time() - t0


def verify_env() -> None:
    begin("环境与配置")
    st, h = call("/health")
    ck("服务健康", st == 200 and h.get("status") == "ok", f"HTTP {st}")

    st, sysinfo = call("/system")
    mode = str(sysinfo.get("mode") or "")
    ck("运行模式可读", st == 200 and mode in ("local", "remote"), f"mode={mode}")

    st, schema = call("/config/schema")
    n_params = n_missing_en = 0
    if st == 200 and isinstance(schema, dict):
        for sec, body in schema.items():
            for p in (body or {}).get("params") or []:
                n_params += 1
                if str(p.get("label") or "").strip() and not str(p.get("label_en") or "").strip():
                    n_missing_en += 1
                if str(p.get("help") or "").strip() and not str(p.get("help_en") or "").strip():
                    n_missing_en += 1
    ck("参数 schema 可读", st == 200 and n_params >= 40, f"{n_params} 个参数")
    ck("参数中英文齐全", n_missing_en == 0, f"{n_missing_en} 处缺英文")

    st, mods = call("/modules")
    n_mods = len(mods) if isinstance(mods, list) else 0
    ck("扩展模块目录", st == 200 and n_mods >= 10, f"{n_mods} 个模块")


def verify_rna(run_id: str) -> None:
    begin(f"RNA 主流程（{run_id}）")
    st, runs = call("/runs")
    rec = next((r for r in runs if r.get("run_id") == run_id), None) if st == 200 else None
    if not ck("任务存在", bool(rec), f"HTTP {st}"):
        return
    ck("任务状态 COMPLETED", rec.get("status") == "COMPLETED", str(rec.get("status")))

    st, files = call(f"/runs/{run_id}/files")
    ck("产物清单可读", st == 200 and isinstance(files, list) and len(files) >= 20,
       f"{len(files) if isinstance(files, list) else 0} 个文件")
    need = ["p1/", "qc/", "annot/", "adjudicate/", "report_r"]
    flat = " ".join(files or [])
    ck("关键阶段产物齐全", all(k in flat for k in need),
       "缺：" + ",".join(k for k in need if k not in flat))

    charts = ["composition", "stability", "fov_qc", "marker_scores", "transfer",
              "adjudication", "integration", "integration_matrix", "spatial",
              "annotation_extra"]
    # 单样本任务没有整合阶段，那两张图本来就该是空的：不是缺陷，
    # 记成「按设计跳过」，否则每次装完跑验收都会挂两条红
    single_sample = len(rec.get("dataset_ids") or []) < 2
    skip_charts = {"integration", "integration_matrix"} if single_sample else set()
    empty = []
    for name in charts:
        if name in skip_charts:
            continue
        st, data = call(f"/runs/{run_id}/chart/{name}")
        # 图表数据是「按图各自组织」的 JSON：饼图给 labels/values，折线给
        # series，热图给 matrix…… 只要解析出非空结构就算可用，不假定统一 schema
        ok = st == 200 and isinstance(data, dict) and len(data) > 0 and \
            any(bool(v) for v in data.values())
        if not ok:
            empty.append(name)
    ck(f"{len(charts)-len(skip_charts)} 张图表数据可渲染", not empty, "空：" + ",".join(empty))
    if skip_charts:
        ck("单样本跳过整合图表（按设计）", True, "integration / integration_matrix")

    st, html, _ = call(f"/reports/{run_id}", raw=True)
    text = html.decode("utf-8", "replace") if isinstance(html, (bytes, bytearray)) else ""
    n_h2 = text.count("<h2")
    ck("报告 HTML 可打开", st == 200 and len(text) > 50_000,
       f"{len(text)//1024} KB / {n_h2} 章")
    ck("报告章节完整", n_h2 >= 10, f"{n_h2} 章")

    for lang in ("zh", "en"):
        st, data, hdrs = call(f"/reports/{run_id}/download?language={lang}", raw=True)
        ck(f"报告下载（{lang}）", st == 200 and len(data) > 10_000,
           f"HTTP {st} / {len(data)//1024 if isinstance(data, bytes) else 0} KB")

    st, data, _ = call(f"/runs/{run_id}/archive", raw=True, timeout=600)
    ck("结果包 ZIP", st == 200 and len(data) > 100_000,
       f"HTTP {st} / {len(data)//1024 if isinstance(data, bytes) else 0} KB")

    st, ds = call("/datasets")
    hit = next((d for d in ds if d.get("last_run_id") == run_id), None) if st == 200 else None
    ck("样本库回写细胞数", bool(hit and hit.get("n_cells")),
       f"{hit.get('id') if hit else '—'} n_cells={hit.get('n_cells') if hit else '—'}")


def verify_modules(run_id: str) -> None:
    begin("扩展模块（4 个）")
    st, mods = call("/modules")
    ids = {m.get("id") for m in (mods or []) if isinstance(m, dict)} if st == 200 else set()
    for mid in ("fov_stitch", "lowdepth", "gene_expr", "annot_calib"):
        if mid not in ids:
            ck(f"{mid} 在目录里", False, "未注册")
            continue
        st, job = call(f"/modules/{mid}/run", "POST", {"run_id": run_id, "params": {}})
        if st != 200:
            ck(f"{mid} 已提交", False, f"HTTP {st} {job}")
            continue
        jid = str(job.get("job_id") or "")
        done, dur = wait_job(f"/modules/jobs/{jid}", timeout=600)
        files = done.get("files") or []
        n = sum(len(v) for v in files) if isinstance(files, dict) else len(files)
        ck(f"{mid} 跑完并出产物", done.get("status") == "DONE" and n > 0,
           f"{done.get('status')} · {n} 个文件 · {dur:.0f}s")


def verify_protein() -> None:
    begin("空间蛋白")
    q = urllib.parse.quote(PROTEIN_SAMPLE)
    st, s = call(f"/protein/samples?path={q}")
    usable = (s.get("samples") or []) if st == 200 else []
    if not ck("能扫到蛋白导出", bool(usable), f"HTTP {st}"):
        return
    label = "audit-" + time.strftime("%m%d-%H%M")
    st, job = call("/protein/jobs", "POST",
                   {"sample": usable[0]["path"], "tasks": ["qc", "cluster"],
                    "params": {"label": label}})
    if not ck("主流程任务已提交", st == 200 and job.get("job_id"), f"HTTP {st}"):
        return
    jid = job["job_id"]
    done, dur = wait_job(f"/protein/jobs/{jid}", timeout=1800)
    st2, full = call(f"/protein/jobs/{jid}")
    files = full.get("files") or {}
    n = sum(len(v) for v in files.values())
    ck("qc + cluster 跑完", done.get("status") == "DONE", f"{done.get('status')} · {dur/60:.1f}min")
    ck("主流程产物齐全", all(k in files for k in ("qc", "cluster")) and n > 5, f"{n} 个文件")

    st3, data, _ = call(f"/protein/jobs/{jid}/package", raw=True, timeout=600)
    ck("蛋白结果包 ZIP", st3 == 200 and len(data) > 100_000, f"{len(data)//1024} KB")

    st4, mjob = call("/protein/jobs", "POST",
                     {"sample": usable[0]["path"], "tasks": ["seg_qc"],
                      "params": {"label": label + "-seg"}})
    if st4 == 200 and mjob.get("job_id"):
        mdone, mdur = wait_job(f"/protein/jobs/{mjob['job_id']}", timeout=900)
        # 内部 JSON（seg_summary.json）按设计不提供下载；汇总已经并入任务
        # 详情的 summary.seg_qc，核对双语字段直接读这里。
        st5, mfull = call(f"/protein/jobs/{mjob['job_id']}")
        ssum = ((mfull.get("summary") or {}).get("seg_qc") or {}) if st5 == 200 else {}
        ck("分割核查跑完", mdone.get("status") == "DONE", f"{mdone.get('status')} · {mdur:.0f}s")
        ck("分割核查双语齐全", bool(ssum.get("caveat_en")) and
           all("why_en" in f for f in (ssum.get("flagged") or [])[:1]),
           "why_en / caveat_en")
    else:
        ck("分割核查已提交", False, f"HTTP {st4}")


def verify_joint(run_id: str) -> None:
    begin("RNA × 蛋白联合分析")
    st, jobs = call("/protein/jobs?limit=50&scope=main")
    done_jobs = [j for j in (jobs or []) if j.get("status") == "DONE" and str(j.get("label", "")).startswith("audit")]
    if not ck("有可用的蛋白任务", bool(done_jobs), f"{len(done_jobs)} 条"):
        return
    pid = done_jobs[0]["job_id"]

    st, pv = call("/joint/preview", "POST", {"run_id": run_id, "protein_job_id": pid})
    mode = str(pv.get("mode") or "") if st == 200 else ""
    ck("对齐诊断可算", st == 200 and mode in ("paired", "approximate", "incompatible"),
       f"mode={mode} matched={pv.get('n_matched')}")

    st, job = call("/joint", "POST", {"run_id": run_id, "protein_job_id": pid,
                                      "label": "audit-" + time.strftime("%H%M")})
    if not ck("联合分析已提交", st == 200 and job.get("joint_id"), f"HTTP {st} {job}"):
        return
    jid = job["joint_id"]
    done, dur = wait_job(f"/joint/{jid}", timeout=600, done=("DONE", "FAILED"))
    ok = done.get("status") == "DONE"
    ck("联合分析跑完", ok, f"{done.get('status')} · {dur:.0f}s")
    # 产物清单在 summary.files 里（顶层只有任务字段）；近似模式本来就只出
    # composition + pseudo_pairs 两张表，不能拿成对模式的表数去要求它
    summary = done.get("summary") or {}
    files = summary.get("files") or done.get("files") or []
    mode2 = str(summary.get("mode") or mode)
    need_tables = 2 if mode2 == "approximate" else 3
    ck(f"联合结果表齐全（{mode2}）", ok and len(files) >= need_tables,
       f"{len(files)} 个产物：{', '.join(files)}")
    ck("近似模式有说明", mode2 != "approximate" or bool(summary.get("note")),
       "note 缺失" if mode2 == "approximate" and not summary.get("note") else "")

    st2, data, _ = call(f"/joint/{jid}/package", raw=True, timeout=300)
    is_zip = isinstance(data, (bytes, bytearray)) and data[:2] == b"PK"
    names: list[str] = []
    if is_zip:
        import io
        import zipfile
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as zf:
                names = [i.filename for i in zf.infolist() if i.file_size > 0]
        except zipfile.BadZipFile:
            is_zip = False
    # 近似模式只产 2 张表，压缩后可能不到 1 KB：按「包能解开且含齐全的非空表」
    # 判断，不再用固定字节数下限。
    ck("联合结果包 ZIP", st2 == 200 and is_zip and len(names) >= need_tables,
       f"{len(data)} 字节 · {names}")


def verify_dialog(run_id: str) -> None:
    begin("智能体对话")
    st, r = call("/dialog/chat", "POST",
                 {"text": "这个任务质控保留了多少细胞", "run_id": run_id, "history": []})
    reply = str(r.get("reply") or "")
    ck("问指标有答复", st == 200 and len(reply) > 5, f"{reply[:60]}…")
    ck("答复走了工具/本地查询", bool(r.get("tools_used")) or r.get("engine") == "local",
       f"engine={r.get('engine')} tools={r.get('tools_used')}")

    st, p = call("/dialog/chat", "POST",
                 {"text": "把聚类分辨率改成 1.2", "run_id": run_id, "history": []})
    patches = p.get("patches") or []
    ck("改参数能给出待确认项", bool(patches), f"{len(patches)} 条")


def write_report(run_id: str) -> Path:
    OUT_DIR.mkdir(exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    md_path = OUT_DIR / f"verify_all_{stamp}.md"
    json_path = OUT_DIR / f"verify_all_{stamp}.json"
    total = len(rows)
    passed = sum(1 for r in rows if r["ok"])
    sections = []
    for r in rows:
        if r["section"] not in sections:
            sections.append(r["section"])

    lines = [f"# 全功能验收报告 · {time.strftime('%Y-%m-%d %H:%M')}", "",
             f"- 任务：`{run_id}`", f"- 结果：**{passed}/{total} 通过**", ""]
    for sec in sections:
        items = [r for r in rows if r["section"] == sec]
        ok = sum(1 for r in items if r["ok"])
        lines.append(f"## {sec}（{ok}/{len(items)}）")
        lines.append("")
        lines.append("| 检查项 | 结果 | 说明 |")
        lines.append("|---|---|---|")
        for it in items:
            mark = "✅" if it["ok"] else "❌"
            detail = it["detail"].replace("|", "\\|")
            lines.append(f"| {it['name']} | {mark} | {detail} |")
        lines.append("")
    md_path.write_text("\n".join(lines), encoding="utf-8")
    json_path.write_text(json.dumps({"run_id": run_id, "passed": passed, "total": total,
                                     "rows": rows}, ensure_ascii=False, indent=2),
                         encoding="utf-8")
    return md_path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", default="audit_rna")
    ap.add_argument("--skip", default="", help="逗号分隔：rna,modules,protein,joint,dialog")
    ap.add_argument("--base", default="", help="API 根地址，如 http://127.0.0.1:8777/api/v1")
    args = ap.parse_args()
    if args.base:
        global BASE
        BASE = args.base.rstrip("/")
    skip = {s.strip() for s in args.skip.split(",") if s.strip()}

    t0 = time.time()
    verify_env()
    if "rna" not in skip:
        verify_rna(args.run_id)
    if "modules" not in skip:
        verify_modules(args.run_id)
    if "protein" not in skip:
        verify_protein()
    if "joint" not in skip:
        verify_joint(args.run_id)
    if "dialog" not in skip:
        verify_dialog(args.run_id)

    if section:
        pass
    total = len(rows)
    passed = sum(1 for r in rows if r["ok"])
    print(f"\n===== {passed}/{total} 通过 · {time.time()-t0:.0f}s =====")
    for r in rows:
        if not r["ok"]:
            print(f"  FAIL [{r['section']}] {r['name']}: {r['detail']}")
    path = write_report(args.run_id)
    print("报告：", path.relative_to(ROOT))
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())

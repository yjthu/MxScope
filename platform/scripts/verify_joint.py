"""RNA × 蛋白联合分析的接口级核验（失败路径优先）。

用法（服务需已在 8765 跑着）::

    COSMX_JOINT_RNA_DIR=/path/to/rna_export python scripts/verify_joint.py

``COSMX_JOINT_RNA_DIR`` 指向与蛋白同一样本的 RNA 导出目录；``COSMX_JOINT_PROTEIN_JOB``
可指定一个已完成的蛋白分型任务 id（默认取第一个 DONE 的）。不设 RNA 目录时脚本会停在提示上。
``COSMX_API_BASE`` 可改接口根地址。
"""
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = os.environ.get("COSMX_API_BASE", "http://127.0.0.1:8765/api/v1").rstrip("/")
SYN = os.environ.get("COSMX_JOINT_RNA_DIR", "")
PROTEIN_JOB = os.environ.get("COSMX_JOINT_PROTEIN_JOB", "")
RUN_ID = os.environ.get("COSMX_JOINT_RUN_ID", "")
results = []


def call(path, method="GET", body=None):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(BASE + path, data=data, method=method,
                                 headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            raw = r.read()
            try:
                return r.status, json.loads(raw.decode("utf-8") or "null")
            except Exception:
                return r.status, {"_bytes": len(raw)}
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read().decode("utf-8"))
        except Exception:
            return e.code, {}


def check(name, cond, detail=""):
    results.append((bool(cond), name, detail))


st, r = call("/joint/rna-sources")
check("RNA 任务清单可用", st == 200 and isinstance(r.get("runs"), list), str(st))

st, r = call("/joint/preview", "POST", {"protein_job_id": "", "run_id": RUN_ID})
check("缺蛋白任务被拒", st == 400, str(st))

if not PROTEIN_JOB:
    sys.exit("请先设 COSMX_JOINT_PROTEIN_JOB 为一个已完成的蛋白分型任务 id")

st, r = call("/joint/preview", "POST", {"protein_job_id": "nope", "run_id": RUN_ID})
check("不存在的蛋白任务被拒", st == 400, str(st))

st, r = call("/joint/preview", "POST",
             {"protein_job_id": PROTEIN_JOB, "rna_dir": str(SYN)})
check("配对目录判定为 paired",
      st == 200 and r.get("mode") == "paired" and (r.get("n_matched") or 0) > 1000,
      f'{r.get("mode")} {r.get("n_matched")}')

if RUN_ID:
    st, r = call("/joint/preview", "POST",
                 {"protein_job_id": PROTEIN_JOB, "run_id": RUN_ID})
    check("不同样本降级为近似",
          st == 200 and r.get("mode") == "approximate" and r.get("collision_hint"),
          r.get("mode", ""))

st, r = call("/joint/preview", "POST",
             {"protein_job_id": PROTEIN_JOB, "rna_dir": "/nope/missing"})
check("无效目录被拒", st == 400, str(st))

st, r = call("/joint", "POST", {"protein_job_id": PROTEIN_JOB})
check("建任务缺 RNA 被拒", st == 400, str(st))

st, r = call("/joint", "POST",
             {"protein_job_id": PROTEIN_JOB, "rna_dir": str(SYN)})
jid = r.get("joint_id") if st == 200 else ""
check("建任务成功", bool(jid), str(st))
if jid:
    for _ in range(60):
        st, cur = call("/joint/" + jid)
        if cur.get("status") in ("DONE", "FAILED"):
            break
        time.sleep(1)
    check("任务完成", cur.get("status") == "DONE", cur.get("status", ""))
    s = cur.get("summary") or {}
    check("配对结果含 ARI / 一致性",
          s.get("mode") == "paired" and s.get("ari") is not None
          and (s.get("concordance") or {}).get("n_pairs"),
          f'ari={s.get("ari")}')
    check("未映射类别已列出", isinstance(s.get("unmapped_rna_labels"), list),
          str(s.get("unmapped_rna_labels"))[:60])
    st, r2 = call(f"/joint/{jid}/package")
    check("打包下载可用", st == 200 and r2.get("_bytes", 0) > 1000, str(r2))
    st, r3 = call(f"/joint/{jid}/file/joint_summary.json")
    check("汇总 JSON 可读", st == 200 and r3.get("mode") == "paired", str(st))
    st, r4 = call(f"/joint/{jid}/file/..%2F..%2Fjob.json")
    check("拒绝路径穿越", st in (400, 404), str(st))

    # 智能体：带 joint_id 提问要走通（无大模型时自动回退本地作答，也不该 500）
    st, rr = call("/dialog/chat", "POST",
                  {"text": "这次联合分析的模式是什么", "joint_id": jid, "history": []})
    check("对话接受 joint 上下文", st == 200 and bool(rr.get("reply")), str(st))
    st, rr = call("/dialog/chat", "POST",
                  {"text": "结果怎么样", "joint_id": "not-a-joint", "history": []})
    check("未知 joint id 不崩", st == 200, str(st))

bad = [x for x in results if not x[0]]
for ok, name, detail in results:
    print(("PASS " if ok else "FAIL ") + name + ((" · " + detail) if detail and not ok else ""))
print(f"\n{len(results)-len(bad)}/{len(results)} passed")
sys.exit(1 if bad else 0)

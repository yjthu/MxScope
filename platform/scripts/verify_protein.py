"""蛋白子系统的接口级核验（失败路径优先）。

用法（服务需已在 8765 跑着）::

    COSMX_PROTEIN_SAMPLE=/path/to/protein_sample python scripts/verify_protein.py

``COSMX_PROTEIN_SAMPLE`` 指向一个 64-plex 蛋白导出目录，不设则跳过依赖样本的用例；
``COSMX_API_BASE`` 可改接口根地址（默认 http://127.0.0.1:8765/api/v1）。

覆盖：输入校验、非法任务类型、同任务对比、非法 FOV、参数越界、指向非分型任务、
路径穿越、打包、隐藏/恢复、单行移出不会被复活、模块失败不显示 DONE、主线/模块分组。
"""
import json, os, subprocess, sys, tempfile, time, urllib.error, urllib.parse, urllib.request

BASE = os.environ.get("COSMX_API_BASE", "http://127.0.0.1:8765/api/v1").rstrip("/")
SAMPLE = os.environ.get("COSMX_PROTEIN_SAMPLE", "")
results = []
# 失败路径测试会真的建任务并落成 FAILED：跑完必须自己收拾，
# 否则每跑一次，用户的「Run history」就多几条红色记录，看着像功能坏了。
CREATED: list[str] = []

def call(path, method="GET", body=None, timeout=60):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(BASE + path, data=data, method=method,
                                 headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read()
            try:
                return r.status, json.loads(raw.decode("utf-8") or "null")
            except (UnicodeDecodeError, json.JSONDecodeError):
                return r.status, {"_bytes": len(raw)}     # 打包是二进制 ZIP
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read().decode("utf-8"))
        except Exception:
            return e.code, {}

def check(name, cond, detail=""):
    results.append((bool(cond), name, detail))

def wait(job_id, limit=180):
    t0 = time.time()
    while time.time() - t0 < limit:
        st, j = call(f"/protein/jobs/{job_id}")
        if j.get("status") in ("DONE", "FAILED"):
            return j
        time.sleep(2)
    return {"status": "TIMEOUT", "error": ""}

# 1. 输入校验
if not SAMPLE:
    sys.exit("请先设 COSMX_PROTEIN_SAMPLE 指向一个 64-plex 蛋白导出目录")
st, r = call("/protein/inspect?path=" + urllib.parse.quote(SAMPLE))
check("inspect 可用目录", st == 200 and r.get("n_analytes", 0) > 0, str(st))
# 反向用例：一个确实存在、但不含蛋白导出的空目录
_not_protein = tempfile.mkdtemp(prefix="not_protein_")
st, r = call("/protein/inspect?path=" + urllib.parse.quote(_not_protein))
check("拒绝非蛋白导出", st == 400, str(st))
st, r = call("/protein/inspect?path=" + urllib.parse.quote("/nope/missing"))
check("拒绝不存在目录", st == 400, str(st))

# 2. 非法任务类型
st, r = call("/protein/jobs", "POST", {"sample": SAMPLE, "tasks": ["nope"], "params": {}})
check("拒绝未知任务类型", st == 400, str(st))

# 3. 同任务对比 → 明确失败（不是静默跑出全 0）
st, r = call("/protein/jobs", "POST", {"sample": SAMPLE, "tasks": ["compare"],
                                       "params": {"job_a": "099dd4e5ddc2", "job_b": "099dd4e5ddc2"}})
if st == 200:
    CREATED.append(r["job_id"])
    j = wait(r["job_id"]); ok = j["status"] == "FAILED" and "两个不同的任务" in (j.get("error") or "")
    check("同任务对比被拒", ok, f'{j["status"]}: {(j.get("error") or "")[:80]}')
else:
    check("同任务对比被拒", False, str(st))

# 4. 指定不存在的 FOV → 明确报错
st, r = call("/protein/jobs", "POST", {"sample": SAMPLE, "tasks": ["fov_types"],
                                       "params": {"k": 3, "min_cells": 40, "max_fov": 50, "fovs": "999999"}})
if st == 200:
    CREATED.append(r["job_id"])
j = wait(r["job_id"]) if st == 200 else {}
check("不存在的 FOV 被拒", j.get("status") == "FAILED" and "找不到" in (j.get("error") or ""),
      (j.get("error") or "")[:80])

# 5. min_cells 过大 → 明确报错
st, r = call("/protein/jobs", "POST", {"sample": SAMPLE, "tasks": ["fov_types"],
                                       "params": {"k": 3, "min_cells": 99999, "max_fov": 50}})
if st == 200:
    CREATED.append(r["job_id"])
j = wait(r["job_id"]) if st == 200 else {}
check("min_cells 过大被拒", j.get("status") == "FAILED" and "视野" in (j.get("error") or ""),
      (j.get("error") or "")[:80])

# 6. 状态打分指向非分型任务 → 明确报错
st, r = call("/protein/jobs", "POST", {"sample": SAMPLE, "tasks": ["state_score"],
                                       "params": {"job_id": "3bc190f7ccd4"}})
if st == 200:
    CREATED.append(r["job_id"])
j = wait(r["job_id"]) if st == 200 else {}
check("非分型任务被拒", j.get("status") == "FAILED" and "分型" in (j.get("error") or ""),
      (j.get("error") or "")[:80])

# 7. 产物路径穿越
st, r = call("/protein/jobs/099dd4e5ddc2/file/cluster/..%2F..%2Fjob.json")
check("拒绝路径穿越", st in (400, 404), str(st))

# 8. 打包
st, r = call("/protein/jobs/099dd4e5ddc2/package")
check("打包接口可用", st == 200 and r.get("_bytes", 0) > 10000, str(r))

# 9. 隐藏 → 恢复
st, rows0 = call("/protein/jobs?limit=500")
ids_before = {j["job_id"] for j in rows0}
st, r = call("/protein/clear-preview")
n_before = r.get("n_finished", 0)
st, r = call("/protein/jobs/clear", "POST")
hid = r.get("n", 0)
st, r = call("/protein/hidden-jobs")
alive = r.get("n", 0)
st, r = call("/protein/hidden-jobs/restore", "POST")
st2, rows2 = call("/protein/jobs?limit=500")
ids_after = {j["job_id"] for j in rows2}
check("隐藏后可恢复", hid > 0 and alive > 0 and r.get("restored") == alive
      and ids_after == ids_before,
      f"hide={hid} hidden={alive} restored={r.get('restored')} "
      f"lost={sorted(ids_before - ids_after)[:4]}")

# 9b. 单行「移出」的记录不该被「恢复已隐藏」复活
st, rows_a = call("/protein/jobs?limit=500")
victim = next((j["job_id"] for j in rows_a if j["status"] in ("DONE", "FAILED")), None)
if victim:
    call(f"/protein/jobs/{victim}", "DELETE")
    call("/protein/jobs/clear", "POST", {"scope": "all"})
    call("/protein/hidden-jobs/restore", "POST")
    st, rows_b = call("/protein/jobs?limit=500")
    check("移出后不会被恢复复活", victim not in {j["job_id"] for j in rows_b}, victim)
else:
    check("移出后不会被恢复复活", False, "没有可测的任务")

# 9c. 状态：脚本报错的模块任务必须是 FAILED，不能因为写了 error summary 就算 DONE
st, rows_c = call("/protein/jobs?limit=500&scope=module")
bad_done = [j["job_id"] for j in rows_c if j["status"] == "DONE" and j.get("error")]
check("失败模块不会显示 DONE", not bad_done, str(bad_done[:3]))

# 9d. 主线/模块分组
st, m = call("/protein/jobs?limit=500&scope=main")
st, mo = call("/protein/jobs?limit=500&scope=module")
check("主线与模块分开列", all(set(j["tasks"]) & {"qc", "cluster"} for j in m)
      and all(set(j["tasks"]) & {"seg_qc", "cooccur", "niche", "ab_stability",
                                 "state_score", "lineage_ab", "fov_types",
                                 "compare"} for j in mo),
      f"main={len(m)} module={len(mo)}")

# 10. 任务列表与分页数据量
st, rows = call("/protein/jobs?limit=500")
check("任务列表可列出全量", st == 200 and len(rows) >= 5, f"{len(rows)} rows")

# 清理本次失败路径测试建的任务（产物进回收站，记录移出列表）
cleaned = 0
for jid in CREATED:
    try:
        call(f"/protein/jobs/{jid}/purge", "POST", {"confirm": jid, "hard": False})
    except Exception:      # noqa: BLE001 - 没产物也能继续
        pass
    try:
        call(f"/protein/jobs/{jid}", "DELETE")
        cleaned += 1
    except Exception:      # noqa: BLE001
        pass
if CREATED:
    print(f"清理失败路径测试产生的 {cleaned}/{len(CREATED)} 条任务记录")

bad = [x for x in results if not x[0]]
for ok, name, detail in results:
    print(("PASS " if ok else "FAIL ") + name + ((" · " + detail) if (detail and not ok) else ""))
print(f"\n{len(results)-len(bad)}/{len(results)} passed")
sys.exit(1 if bad else 0)

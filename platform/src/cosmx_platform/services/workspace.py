"""对话工作区：对任务已有的表格做只读分析。

为什么不直接执行模型生成的 pandas 代码：这个服务跑在用户自己的机器上，
``exec`` 一段模型生成的代码等于把本地权限交出去——一次提示注入就能读文件、
发网络请求。这里只暴露一组**命名算子**（筛选 / 排序 / 取前 N / 分组汇总 /
计数 / 描述统计 / 两表关联），真实的分析需求绝大多数落在这几类里。

设计约束：

* 只读：所有算子都不会改动原表；需要留存结果时显式 ``save_csv`` 到
  ``<run>/workspace/`` 下，和主分析产物分开。
* 只认 ``.csv`` / ``.tsv``：能安全解析、用户也能直接用 Excel 打开。
* 路径必须落在该任务目录内（``_safe`` 统一做校验），避免 ../ 逃逸。
* 单次返回有行数上限：表格动辄几万行，全丢进对话只会把上下文撑爆。
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

# 单次返回的行数上限。超过就截断并在 note 里说清，而不是悄悄少给。
MAX_ROWS = 2000
# 读取上限：几十 MB 的 CSV 还能接受，再大说明该先聚合而不是整表读进内存。
MAX_BYTES = 200 * 1024 * 1024

_SUFFIX = {".csv", ".tsv"}
_SAFE_REL = re.compile(r"^[^<>:\"|?*\x00]+$")

# 算子白名单。值是该算子允许的排序方向/聚合函数，供文档与校验共用。
AGGS = ("sum", "mean", "median", "min", "max", "count", "nunique")
CMPS = ("==", "!=", ">", ">=", "<", "<=", "contains", "in", "notna", "isna")


def run_root(run_id: str) -> Path:
    """任务产物根目录（与 /files 接口同一口径）。

    统一走 ``config.run_dir()``：用户把输出根改到别的盘之后，历史任务仍在原根
    下，写死 ``<home>/runs`` 会让工作区对所有旧任务报「run not found」。
    """
    from cosmx_platform.config import get_settings, run_dir

    return run_dir(run_id, get_settings()).resolve()


def _safe(run_id: str, rel: str) -> Path:
    """把相对路径解析到任务目录内的真实文件，越界一律拒绝。"""
    raw = str(rel or "").strip().replace("\\", "/")
    if not raw:
        raise ValueError("需要给出表格路径（相对任务目录，如 modules/de_between/<job>/de_between.csv）")
    if raw.startswith("/") or ".." in raw.split("/"):
        raise ValueError(f"非法路径：{rel}")
    if not _SAFE_REL.match(raw):
        raise ValueError(f"路径含非法字符：{rel}")
    root = run_root(run_id)
    p = (root / raw).resolve()
    if root != p and root not in p.parents:
        raise ValueError(f"路径越出任务目录：{rel}")
    if not p.exists() or not p.is_file():
        raise ValueError(f"表格不存在：{rel}")
    if p.suffix.lower() not in _SUFFIX:
        raise ValueError(f"只支持 .csv/.tsv：{rel}")
    if p.stat().st_size > MAX_BYTES:
        raise ValueError(
            f"文件太大（{p.stat().st_size / 1048576:.0f} MB）。先做一次聚合"
            "（groupby / filter）再看结果，不要整表读入。")
    return p


def _read(p: Path) -> pd.DataFrame:
    sep = "\t" if p.suffix.lower() == ".tsv" else ","
    try:
        return pd.read_csv(p, sep=sep)
    except UnicodeDecodeError:
        return pd.read_csv(p, sep=sep, encoding="gbk")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _row_dicts(df: pd.DataFrame) -> list[dict[str, Any]]:
    """转成可直接 JSON 序列化的行（NaN/inf → None，numpy 标量 → Python）。

    ``json.dumps`` 遇到 NaN 会写出裸 ``NaN``，前端 ``JSON.parse`` 直接报错，
    所以这里必须逐个清洗，不能指望序列化库。
    """
    import math

    import numpy as np

    out: list[dict[str, Any]] = []
    for rec in df.to_dict(orient="records"):
        clean: dict[str, Any] = {}
        for k, v in rec.items():
            key = str(k)
            if v is None:
                clean[key] = None
            elif isinstance(v, (np.integer,)):
                clean[key] = int(v)
            elif isinstance(v, (np.floating, float)):
                fv = float(v)
                clean[key] = None if (math.isnan(fv) or math.isinf(fv)) else fv
            elif isinstance(v, (np.bool_,)):
                clean[key] = bool(v)
            elif isinstance(v, (list, dict, tuple)):
                clean[key] = v
            else:
                try:
                    clean[key] = None if pd.isna(v) else v
                except (TypeError, ValueError):
                    clean[key] = v
        out.append(clean)
    return out


def list_files(run_id: str) -> dict[str, Any]:
    """列出任务下可预览文件，带上级目录与大小（工作台「文件预览」左栏）。

    ``list_tables`` 只列 csv/tsv 用于对话分析；工作台给「这个任务产出了哪些
    给人看的文件」——图、PDF、CSV 与上游产物。JSON 属内部交换格式，不列。
    """
    root = run_root(run_id)
    if not root.exists():
        return {"files": [], "root": str(root)}
    rows: list[dict[str, Any]] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix.lower() == ".json":
            continue
        rel = p.relative_to(root).as_posix()
        parts = rel.split("/")
        rows.append({
            "rel": rel, "name": p.name,
            "dir": "/".join(parts[:-1]) or ".",   # 上级目录，根目录下的文件显示 .
            "group": parts[0], "kind": p.suffix.lstrip(".").lower() or "file",
            "size": p.stat().st_size,
        })
    rows.sort(key=lambda r: (r["dir"], r["name"]))
    return {"files": rows, "root": str(root)}


def list_outputs(run_id: str) -> dict[str, Any]:
    """只列 ``<run>/workspace/`` 里新生成的产物。

    工作台分两页：文件预览看任务全部文件，本轮产物只看对话/工作台刚生成的结果，
    两个视图不重复——否则 72 张主分析图会把「新结果」淹掉。
    """
    root = run_root(run_id)
    base = root / "workspace"
    if not base.is_dir():
        return {"outputs": [], "n_figures": 0, "dir": "workspace"}
    figs = {"png", "jpg", "jpeg", "svg", "webp"}
    rows: list[dict[str, Any]] = []
    for p in sorted(base.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        kind = p.suffix.lstrip(".").lower()
        st = p.stat()
        rows.append({
            "rel": rel, "name": p.name, "kind": kind,
            "size": st.st_size, "mtime": int(st.st_mtime),
            "group": "workspace",
        })
    rows.sort(key=lambda r: -r["mtime"])
    return {"outputs": rows,
            "n_figures": sum(1 for r in rows if r["kind"] in figs),
            "dir": "workspace"}

def list_tables(run_id: str) -> dict[str, Any]:
    """列出该任务下所有可分析的表格，带行数与所属模块。

    行数要真读一遍表头：对话里最常问的是「哪张表有我要的那列」，
    只给文件名和大小是答不出来的。
    """
    root = run_root(run_id)
    if not root.exists():
        return {"tables": [], "root": str(root)}
    rows: list[dict[str, Any]] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.suffix.lower() not in _SUFFIX:
            continue
        if "workspace" in p.relative_to(root).parts[:1]:
            continue  # 工作区自己产出的表不重复列出
        rel = p.relative_to(root).as_posix()
        item: dict[str, Any] = {
            "rel": rel, "name": p.name, "size": p.stat().st_size,
            "group": _group_of(rel),
        }
        try:
            df = _read(p)
            item["n_rows"] = int(len(df))
            item["columns"] = [str(c) for c in df.columns][:40]
        except Exception:  # noqa: BLE001 - 个别坏文件不该拖垮整个列表
            item["n_rows"] = None
        rows.append(item)
    rows.sort(key=lambda r: (r["group"] != "主分析", -(r.get("n_rows") or 0)))
    return {"tables": rows, "root": str(root)}


def _group_of(rel: str) -> str:
    parts = rel.split("/")
    if parts[0] == "modules" and len(parts) >= 2:
        return f"模块 · {parts[1]}"
    return "主分析"


def read_table(run_id: str, rel: str, offset: int = 0, limit: int = 50,
               columns: list[str] | None = None) -> dict[str, Any]:
    """分页读取一张表；``limit=0`` 时只返回列信息（当 schema 用）。"""
    p = _safe(run_id, rel)
    df = _read(p)
    has_cols = columns is None or not columns or all(c in df.columns for c in columns)
    # 列信息优先给：即使调用方要的列名写错，也要能看回真实列名
    schema = [{
        "name": str(c),
        "dtype": str(df[c].dtype),
        "n_missing": int(df[c].isna().sum()),
        "example": (None if df[c].dropna().empty else str(df[c].dropna().iloc[0])[:60]),
    } for c in df.columns]
    out: dict[str, Any] = {"rel": rel, "n_rows": int(len(df)),
                           "n_cols": int(df.shape[1]), "columns": schema}
    if not has_cols:
        out["error"] = "这些列不存在：" + "、".join(c for c in (columns or []) if c not in df.columns)
        return out
    lim = max(0, min(int(limit), MAX_ROWS))
    if lim == 0:
        return out
    sub = df if not columns else df[list(columns)]
    part = sub.iloc[max(0, int(offset)): max(0, int(offset)) + lim]
    out["rows"] = _row_dicts(part)
    out["offset"] = int(offset)
    out["returned"] = int(len(part))
    if len(sub) > int(offset) + lim:
        out["note"] = (f"只返回第 {int(offset) + 1}–{int(offset) + lim} 行（共 {len(sub)} 行）。"
                       "需要更多就调 offset，或先用 groupby/top 把范围缩小。")
    return out


def _pick_column(df: pd.DataFrame, name: str) -> str:
    if name in df.columns:
        return name
    # 大小写/空格不一致是手工表的常态，先尝试宽容匹配再说「列不存在」
    low = {str(c).strip().lower(): str(c) for c in df.columns}
    hit = low.get(str(name).strip().lower())
    if hit is None:
        raise ValueError(f"列不存在：{name}。可用列：" + "、".join(map(str, df.columns))[:200])
    return hit


def _coerce(series: pd.Series, value: Any) -> Any:
    """把用户给的字面量转成该列的类型，避免 '20' > 20 这种静默错配。"""
    if value is None:
        return None
    if pd.api.types.is_numeric_dtype(series):
        try:
            return float(value)
        except (TypeError, ValueError):
            return value
    return value


def _apply_filter(df: pd.DataFrame, spec: dict[str, Any]) -> pd.DataFrame:
    col = _pick_column(df, str(spec.get("column") or ""))
    cmp_ = str(spec.get("cmp") or "==")
    if cmp_ not in CMPS:
        raise ValueError(f"不支持的比较方式：{cmp_}（可用：{', '.join(CMPS)}）")
    s = df[col]
    if cmp_ == "isna":
        return df[s.isna()]
    if cmp_ == "notna":
        return df[s.notna()]
    val = spec.get("value")
    if cmp_ == "contains":
        return df[s.astype(str).str.contains(str(val), case=False, na=False, regex=False)]
    if cmp_ == "in":
        vals = val if isinstance(val, (list, tuple)) else [v.strip() for v in str(val).split(",") if v.strip()]
        return df[s.isin(vals)]
    v = _coerce(s, val)
    ops = {"==": s == v, "!=": s != v, ">": s > v, ">=": s >= v,
           "<": s < v, "<=": s <= v}
    return df[ops[cmp_]]


def query(run_id: str, req: dict[str, Any]) -> dict[str, Any]:
    """执行一个白名单算子，返回统一结构的结果。

    ``req`` = ``{op, table, ...参数}``；算子见 :data:`OPS` 的说明。
    """
    op = str(req.get("op") or "").strip()
    rel = str(req.get("table") or req.get("rel") or "").strip()
    if op == "read":
        # 原样分页预览：不排序、不聚合。界面「选一张表看看」走这条，
        # 免得为了看一眼前 40 行去编一个假的 top 算子。
        got = read_table(rel=rel, run_id=run_id,
                         offset=int(req.get("offset") or 0),
                         limit=int(req.get("limit") or 40),
                         columns=req.get("columns") or None)
        return {"op": "read", "table": rel, "n_in": got.get("n_rows", 0),
                "n_out": len(got.get("rows") or []), "truncated":
                bool(got.get("note")), "columns": [c["name"] for c in got["columns"]],
                "schema": got["columns"], "rows": got.get("rows") or [],
                "note": got.get("note", ""), **({"error": got["error"]} if got.get("error") else {})}

    p = _safe(run_id, rel)
    df = _read(p)
    n_in = int(len(df))
    note = ""

    if op == "filter":
        out = _apply_filter(df, req)
    elif op == "sort":
        by = _pick_column(df, str(req.get("by") or ""))
        out = df.sort_values(by, ascending=bool(req.get("ascending", False)),
                             kind="mergesort")
    elif op == "top":
        by = _pick_column(df, str(req.get("by") or ""))
        n = max(1, min(int(req.get("n") or 10), MAX_ROWS))
        out = df.sort_values(by, ascending=bool(req.get("ascending", False)),
                             kind="mergesort").head(n)
    elif op == "groupby":
        by = [ _pick_column(df, b) for b in (req.get("by") if isinstance(req.get("by"), list) else [req.get("by")]) if b ]
        if not by:
            raise ValueError("groupby 需要 by（分组列，可给数组）")
        aggs_in = req.get("aggs") or {}
        if isinstance(aggs_in, str):
            aggs_in = {aggs_in: "count"}
        if not aggs_in:
            out = df.groupby(by, dropna=False).size().reset_index(name="count")
        else:
            agg_map: dict[str, list[str]] = {}
            for col, fn in aggs_in.items():
                if str(fn) not in AGGS:
                    raise ValueError(f"不支持的聚合：{fn}（可用：{', '.join(AGGS)}）")
                agg_map[_pick_column(df, str(col))] = [str(fn)]
            out = df.groupby(by, dropna=False).agg(agg_map)
            out.columns = [f"{c}_{fn}" for c, fn in out.columns]
            out = out.reset_index()
        # 分组结果默认按「最有信息量」的顺序给：数值列降序，方便直接读 top
        num = [c for c in out.columns if c not in by and pd.api.types.is_numeric_dtype(out[c])]
        if num:
            out = out.sort_values(num[0], ascending=False, kind="mergesort")
    elif op == "value_counts":
        col = _pick_column(df, str(req.get("column") or ""))
        vc = df[col].value_counts(dropna=False)
        out = vc.rename_axis(col).reset_index(name="count")
    elif op == "describe":
        cols = req.get("columns")
        sub = df[[ _pick_column(df, c) for c in cols ]] if cols else df.select_dtypes("number")
        if sub.shape[1] == 0:
            raise ValueError("这张表没有数值列可做描述统计；用 value_counts 看分类列。")
        out = sub.describe().T.reset_index().rename(columns={"index": "column"})
    elif op == "join":
        right_rel = str(req.get("right") or "").strip()
        right = _read(_safe(run_id, right_rel))
        on = [_pick_column(df, c) for c in (req.get("on") if isinstance(req.get("on"), list) else [req.get("on")]) if c]
        if not on:
            raise ValueError("join 需要 on（关联列，可给数组）")
        how = str(req.get("how") or "inner")
        if how not in ("inner", "left", "right", "outer"):
            raise ValueError(f"不支持的连接方式：{how}")
        right_on = [_pick_column(right, c) for c in on]
        out = df.merge(right, left_on=on, right_on=right_on, how=how, suffixes=("", "_右"))
        note = f"与 {right_rel} 按 {'/'.join(on)} 做 {how} join。"
    else:
        raise ValueError(
            f"不支持的算子：{op or '(空)'}。可用：filter / sort / top / groupby / "
            "value_counts / describe / join")

    lim = int(req.get("limit") or MAX_ROWS)
    lim = max(1, min(lim, MAX_ROWS))
    truncated = len(out) > lim
    if truncated:
        out = out.head(lim)
        note = (note + f"结果共 {len(out)} 行以上，只返回前 {lim} 行。").strip()
    return {
        "op": op, "table": rel, "n_in": n_in, "n_out": int(len(out)),
        "truncated": truncated, "columns": [str(c) for c in out.columns],
        "rows": _row_dicts(out), "note": note,
    }


def save_csv(run_id: str, rows: list[dict[str, Any]], name: str) -> dict[str, str]:
    """把一次查询结果落盘到 ``<run>/workspace/``，供前端下载或后续引用。"""
    root = run_root(run_id) / "workspace"
    root.mkdir(parents=True, exist_ok=True)
    stem = re.sub(r"[^\w\u4e00-\u9fff.-]+", "_", str(name or "result")).strip("._") or "result"
    p = root / f"{stem}.csv"
    pd.DataFrame(rows or []).to_csv(p, index=False, encoding="utf-8-sig")
    return {"rel": p.relative_to(run_root(run_id)).as_posix(), "name": p.name}


OPS = {
    "read": "原样分页预览：offset / limit（不排序、不聚合）",
    "filter": "按列筛选：column / cmp(==,!=,>,>=,<,<=,contains,in,isna,notna) / value",
    "sort": "按列排序：by / ascending",
    "top": "取前 N 行：by / n / ascending",
    "groupby": "分组汇总：by(列或列数组) / aggs({列: sum|mean|median|min|max|count|nunique})",
    "value_counts": "某列取值计数：column",
    "describe": "数值列描述统计：columns(可选)",
    "join": "两表关联：right(另一张表的相对路径) / on(关联列) / how(inner|left|right|outer)",
}

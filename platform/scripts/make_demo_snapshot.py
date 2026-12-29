"""把本机的演示任务打成「云上演示快照」。

云上演示实例是只读的，访客看的是**已经算好的结果**：任务列表、报告、扩展模块、
蛋白与联合分析。这台机器上的产物带有 h5ad/tif 这类大二进制（几十 GB 级别），
对「浏览」没有用处，打快照时剔掉，体积能压到几十 MB。

产出结构（与 ``platform/`` 下的运行目录一一对应）::

    <out>/
      runs/platform.db           任务库（已 checkpoint，WAL 合并）
      runs/<run_id>/…            报告、图、表、模块产物（无 .h5ad/.tif）
      runs_protein/<样本>/<job>/  蛋白任务产物
      runs_joint/<job>/           联合分析产物
      SNAPSHOT.json              版本、时间、包含的任务与体积

两件容易漏的事，这里一并处理：

* **本机绝对路径**：任务库、job.json、provenance.json 里都记着 ``E:\\…`` 这类路径，
  快照是要发给别人看的，落盘前统一替换成容器内的 ``/app``。
* **失败与中断记录**：调参过程留下的 FAILED / INTERRUPTED 行会在演示页上显示成红条，
  而且常带着当时的临时目录，一并清掉，只留每种模块最近一次成功。

用法::

    python platform/scripts/make_demo_snapshot.py --out dist/demo-snapshot
    python platform/scripts/make_demo_snapshot.py --runs audit_rna \\
        --protein-samples protein_demo --joint-ids 8d824d3b86c3
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import sqlite3
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

PLATFORM = Path(__file__).resolve().parents[1]
REPO = PLATFORM.parent
SKIP_SUFFIX = {".h5ad", ".h5", ".tif", ".tiff", ".zarr"}
SKIP_DIRS = {"__pycache__", ".trash"}
# 快照里的文本要写成容器内路径，不能带开发机的盘符
CONTAINER_ROOT = "/app"


def path_replacements() -> list[tuple[str, str]]:
    """开发机路径 → 容器路径。三种写法都要覆盖（Windows、正斜杠、JSON 转义）。"""
    raw = str(REPO)
    pairs = [
        (raw.replace("\\", "\\\\"), CONTAINER_ROOT),   # JSON 里的 E:////单细胞智能体
        (raw, CONTAINER_ROOT),                        # 普通文本 E://单细胞智能体
        (REPO.as_posix(), CONTAINER_ROOT),            # E:/单细胞智能体
    ]
    # 数据根在容器里挂到 /app/data，不是 /app/data_local。
    pairs.append((f"{CONTAINER_ROOT}/data_local", f"{CONTAINER_ROOT}/data"))
    pairs.append((f"{CONTAINER_ROOT}\\data_local", f"{CONTAINER_ROOT}/data"))
    # 基准运行（_internal/bench/...）在演示布局里没有 _internal 层：映射到对应位置
    pairs += [
        (f"{CONTAINER_ROOT}/_internal/bench/runs", f"{CONTAINER_ROOT}/runs"),
        (f"{CONTAINER_ROOT}/_internal/bench/data", f"{CONTAINER_ROOT}/data"),
        (f"{CONTAINER_ROOT}/_internal/bench/state", CONTAINER_ROOT),
        (f"{CONTAINER_ROOT}/_internal/bench", CONTAINER_ROOT),
        (f"{CONTAINER_ROOT}/_internal/_winbuild", CONTAINER_ROOT),
    ]
    # Windows 路径替换后留在后面的 \_internal\bench 段：JSON 转义里是双反斜杠、
    # 普通文本里是单反斜杠，两种都要收敛到演示布局（否则会显示成 /app\_internal\...）
    bs = chr(92)
    b2 = bs * 2
    for sep in (b2, bs):
        pairs += [
            (f"{sep}_internal{sep}bench{sep}runs", "/runs"),
            (f"{sep}_internal{sep}bench{sep}data", "/data"),
            (f"{sep}_internal{sep}bench{sep}state", ""),
            (f"{sep}_internal{sep}bench", ""),
            (f"{sep}_internal{sep}_winbuild", ""),
        ]
    # 远程分析服务器路径由 sanitize() 用通用正则清理（不写死用户名/路径）
    # 注意：不要再把 /app\ 一律换成 /app/。JSON 里的路径是 E:////proj////runs
    # （双反斜杠），换成 /app/\runs 会让 \r 变成回车，把文件写坏。
    return pairs


_APP_PATH = re.compile(r"/app(?:[^\s\"'<>|,;:)}\]]*)")
_SERVER_RAW = re.compile(r"/data/[A-Za-z0-9_.-]+/Project/workbuddy/cosmx/data/raw")
_SERVER_ROOT = re.compile(r"/data/[A-Za-z0-9_.-]+/Project/workbuddy/cosmx")
_SERVER_WORK = re.compile(r"/data/[A-Za-z0-9_.-]+/Project/workbuddy")


def _normalize_app_path(m: re.Match[str]) -> str:
    """把 /app 路径 token 里残留的 Windows 反斜杠统一成正斜杠（显示用）。"""
    s_ = m.group(0)
    return s_.replace("\\\\", "/").replace("\\", "/")


def sanitize(text: str, pairs: list[tuple[str, str]] | None = None) -> str:
    for a, b in pairs or path_replacements():
        text = text.replace(a, b)
    # 远程分析服务器上的路径：不写死具体用户名/目录（内网路径不进仓库），
    # 按结构匹配 /data/<user>/Project/workbuddy/...，路径与 traceback 都收成容器路径。
    text = _SERVER_RAW.sub(f"{CONTAINER_ROOT}/data/raw", text)
    text = _SERVER_ROOT.sub(CONTAINER_ROOT, text)
    text = _SERVER_WORK.sub(CONTAINER_ROOT, text)
    # 只规范化 /app 开头的路径 token；base64/其它文本没有反斜杠，不受影响
    return _APP_PATH.sub(_normalize_app_path, text)


TEXT_SUFFIX = {".json", ".csv", ".txt", ".html", ".md", ".yaml", ".yml", ".log"}


def copy_tree(src: Path, dst: Path, keep_binary: bool,
              drop_dup_pdf: bool = True,
              pairs: list[tuple[str, str]] | None = None) -> dict:
    """递归复制，统计跳过的二进制，顺手把文本里的本机路径换掉。

    ``drop_dup_pdf``：同名 .png 存在时跳过 .pdf。模块产物两种格式各存一份，
    PDF 体积是 PNG 的 1.5 倍且浏览器预览用的是 PNG，演示用不着。
    """
    stat = {"files": 0, "bytes": 0, "skipped_binary": 0, "skipped_bytes": 0,
            "skipped_pdf": 0, "sanitized": 0}
    pairs = pairs if pairs is not None else path_replacements()
    if not src.is_dir():
        return stat
    for p in sorted(src.rglob("*")):
        rel = p.relative_to(src)
        if any(part in SKIP_DIRS for part in rel.parts):
            continue
        if p.is_dir():
            continue
        size = p.stat().st_size
        if not keep_binary and p.suffix.lower() in SKIP_SUFFIX:
            stat["skipped_binary"] += 1
            stat["skipped_bytes"] += size
            continue
        if (drop_dup_pdf and p.suffix.lower() == ".pdf"
                and p.with_suffix(".png").is_file()):
            stat["skipped_pdf"] += 1
            stat["skipped_bytes"] += size
            continue
        out = dst / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        if p.suffix.lower() in TEXT_SUFFIX and size < 40_000_000:
            try:
                text = p.read_text(encoding="utf-8")
            except (UnicodeDecodeError, OSError):
                shutil.copy2(p, out)
            else:
                fixed = sanitize(text, pairs)
                out.write_text(fixed, encoding="utf-8")
                if fixed != text:
                    stat["sanitized"] += 1
        else:
            shutil.copy2(p, out)
        stat["files"] += 1
        stat["bytes"] += out.stat().st_size
    return stat


def snapshot_db(src: Path, dst: Path) -> int:
    """用 sqlite 的 backup 接口导出，顺带把 WAL 合进去（直接拷文件会丢最新写入）。"""
    dst.parent.mkdir(parents=True, exist_ok=True)
    src_conn = sqlite3.connect(str(src))
    out_conn = sqlite3.connect(str(dst))
    with out_conn:
        src_conn.backup(out_conn)
    out_conn.execute("VACUUM")
    out_conn.close()
    src_conn.close()
    return dst.stat().st_size


def _text_columns(conn: sqlite3.Connection, table: str) -> list[str]:
    return [r[1] for r in conn.execute(f"PRAGMA table_info({table})")
            if "TEXT" in (r[2] or "").upper() or (r[2] or "").upper() == ""]


def clean_db(db: Path, pairs: list[tuple[str, str]],
             drop_failed: bool = True,
             keep_runs: set[str] | None = None) -> dict:
    """改写任务库里的本机路径，并清掉调参留下的失败/中断记录。

    演示页会把每条 module_jobs 都渲染成一行；留着 FAILED / INTERRUPTED 就是
    几条红条，错误信息里还写着当时的临时目录，发给别人看不合适。
    """
    info = {"sanitized_cols": 0, "dropped_jobs": 0, "dropped_runs": 0}
    conn = sqlite3.connect(str(db))
    try:
        with conn:
            tables = [r[0] for r in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")]
            for t in tables:
                for col in _text_columns(conn, t):
                    for a, b in pairs:
                        cur = conn.execute(
                            f'UPDATE "{t}" SET "{col}" = REPLACE("{col}", ?, ?) '
                            f'WHERE "{col}" LIKE ?', (a, b, f"%{a}%"))
                        if cur.rowcount:
                            info["sanitized_cols"] += 1
            # 只保留 --runs 指定的任务：目录会被剔掉，行留着就成了「有行无文件」的
            # 坏任务，点开报告 404。
            if keep_runs is not None:
                for t in ("runs", "run_datasets", "events", "artifacts",
                          "checkpoints", "dialogs", "module_jobs"):
                    try:
                        cur = conn.execute(
                            f'DELETE FROM "{t}" WHERE run_id NOT IN '
                            f'({",".join("?" * len(keep_runs))})', tuple(keep_runs))
                        info["dropped_runs"] += cur.rowcount
                    except sqlite3.Error:
                        continue
            if drop_failed:
                cur = conn.execute(
                    "DELETE FROM module_jobs WHERE status != 'DONE'")
                info["dropped_jobs"] += cur.rowcount
                # 同一模块只留最近一次成功，其余是调试时反复重跑的
                cur = conn.execute(
                    "DELETE FROM module_jobs WHERE rowid NOT IN ("
                    "  SELECT rowid FROM ("
                    "    SELECT rowid, ROW_NUMBER() OVER ("
                    "      PARTITION BY run_id, module_id ORDER BY created_at DESC"
                    "    ) AS rn FROM module_jobs"
                    "  ) WHERE rn = 1)")
                info["dropped_jobs"] += cur.rowcount
        conn.execute("VACUUM")
    finally:
        conn.close()
    return info


def merge_runs_from_db(db_path: Path, src_db: Path,
                       keep_runs: list[str]) -> dict:
    """把另一个平台库中选定 run 的全部记录并入快照库（已存在的 run 跳过）。"""
    info: dict = {"source": str(src_db), "merged_runs": [], "skipped_runs": []}
    if not src_db.is_file() or not keep_runs:
        return info
    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute("ATTACH DATABASE ? AS src", (str(src_db),))
        main_tables = {r[0] for r in conn.execute(
            "SELECT name FROM main.sqlite_master WHERE type='table'")}
        src_tables = {r[0] for r in conn.execute(
            "SELECT name FROM src.sqlite_master WHERE type='table'")}
        if "runs" not in src_tables or "runs" not in main_tables:
            return info
        for rid in keep_runs:
            if conn.execute("SELECT 1 FROM main.runs WHERE run_id=? LIMIT 1",
                            (rid,)).fetchone():
                info["skipped_runs"].append(rid)
                continue
            if not conn.execute("SELECT 1 FROM src.runs WHERE run_id=? LIMIT 1",
                                (rid,)).fetchone():
                continue
            try:
                conn.execute("BEGIN")
                for t in sorted(main_tables & src_tables):
                    mcols = [r[1] for r in conn.execute(f'PRAGMA main.table_info("{t}")')]
                    scols = [r[1] for r in conn.execute(f'PRAGMA src.table_info("{t}")')]
                    if "run_id" not in mcols or "run_id" not in scols:
                        continue
                    # 自增主键不搬：让目标库按自己的序列重新分配，避免与主库已有行撞号
                    common = [c for c in mcols if c in scols and c != "id"]
                    if not common:
                        continue
                    cols = ", ".join(f'"{c}"' for c in common)
                    conn.execute(
                        f'INSERT OR IGNORE INTO main."{t}" ({cols}) '
                        f'SELECT {cols} FROM src."{t}" WHERE run_id=?', (rid,))
                conn.commit()
            except Exception:
                conn.rollback()
                raise
            info["merged_runs"].append(rid)
        conn.execute("DETACH DATABASE src")
    finally:
        conn.close()
    return info


def write_english_reports(out_runs: Path, require: bool = True) -> dict:
    """为快照里每份中文报告生成离线英文版 report_rN_en.html。

    用随包预翻译种子（不联网/不调模型），数值逐字保持；有报告残留中文时
    默认让构建失败（严谨发布），不悄悄留下中英混排报告。
    """
    src_dir = str(PLATFORM / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from cosmx_platform.services import report_i18n as ri

    made: list[str] = []
    missing: list[dict] = []
    for run_dir in sorted(out_runs.iterdir()):
        if not run_dir.is_dir() or run_dir.name.startswith("."):
            continue
        for zh in sorted(run_dir.glob("report_r*.html")):
            if zh.name.endswith("_en.html"):
                continue
            en_path = zh.with_name(zh.stem + "_en.html")
            html = zh.read_text(encoding="utf-8")
            cov: dict = {}
            out = ri.translate_html(html, cache={}, coverage=cov)
            left = int(cov.get("zh_left") or 0)
            if left:
                missing.append({"run": run_dir.name, "file": zh.name,
                                "zh_left": left, "targets": cov.get("targets")})
                continue
            en_path.write_text(out, encoding="utf-8")
            made.append(f"{run_dir.name}/{en_path.name}")
    if missing and require:
        raise SystemExit(f"英文报告仍有未译中文（检查种子/模板）：{missing}")
    return {"made": made, "missing": missing}


def _move_aside(path: Path) -> Path:
    """旧快照挪走而不是删——批量删除守卫会在一次删超过 50 个文件时直接 SystemExit。"""
    if not path.exists():
        return path
    trash = REPO / "_internal" / ".trash"
    trash.mkdir(parents=True, exist_ok=True)
    target = trash / f"{path.name}-{time.strftime('%Y%m%d-%H%M%S')}"
    shutil.move(str(path), str(target))
    return target


def main() -> int:
    ap = argparse.ArgumentParser(description="生成云上演示用的只读快照")
    ap.add_argument("--out", default=str(REPO / "dist" / "demo-snapshot"))
    ap.add_argument("--runs", default="", help="只保留这些任务（逗号分隔）；留空=全部")
    ap.add_argument("--extra-run-roots", default="",
                    help="额外任务目录根（逗号分隔），--runs 里不在 platform/runs 的任务从这里取")
    ap.add_argument("--extra-dbs", default="",
                    help="额外平台库（逗号分隔），把 --runs 的数据库记录并入快照库")
    ap.add_argument("--protein-samples", default="",
                    help="只保留这些蛋白样本目录（逗号分隔）；留空=全部")
    ap.add_argument("--joint-ids", default="",
                    help="只保留这些联合任务 id（逗号分隔）；留空=全部")
    ap.add_argument("--keep-binary", action="store_true",
                    help="保留 h5ad/tif（体积大，一般不需要）")
    ap.add_argument("--no-protein", action="store_true")
    ap.add_argument("--no-joint", action="store_true")
    ap.add_argument("--no-english-reports", action="store_true",
                    help="不给中文报告生成离线英文版")
    ap.add_argument("--allow-untranslated-en", action="store_true",
                    help="英文报告有残留中文时不中止（默认中止）")
    ap.add_argument("--keep-failed", action="store_true",
                    help="保留失败/中断的模块执行记录（默认清掉）")
    ap.add_argument("--no-sanitize", action="store_true",
                    help="不替换本机路径（只在本机试用时用）")
    args = ap.parse_args()

    out = Path(args.out).resolve()
    pairs = [] if args.no_sanitize else path_replacements()
    if out.exists():
        moved = _move_aside(out)
        print(f"旧快照已挪到 {moved}")
    out.mkdir(parents=True)

    runs_src = PLATFORM / "runs"
    runs_dst = out / "runs"
    runs_dst.mkdir(parents=True)
    want = [r.strip() for r in args.runs.split(",") if r.strip()]

    extra_map: dict[str, Path] = {}
    for raw_root in args.extra_run_roots.split(","):
        raw_root = raw_root.strip()
        if not raw_root:
            continue
        root = Path(raw_root)
        if not root.is_dir():
            print(f"  ! 额外任务根不存在：{root}")
            continue
        for d in sorted(root.iterdir()):
            if d.is_dir() and not d.name.startswith(".") and d.name not in extra_map:
                extra_map[d.name] = d

    included: dict[str, dict] = {}
    if want:
        run_names = list(dict.fromkeys(want))
    else:
        run_names = sorted(d.name for d in runs_src.iterdir()
                          if d.is_dir() and not d.name.startswith("."))
    for name in run_names:
        src = runs_src / name
        if not src.is_dir():
            src = extra_map.get(name)
        if src is None or not src.is_dir():
            raise SystemExit(
                f"找不到任务目录：{name}（检查 --runs 与 --extra-run-roots）")
        included[name] = copy_tree(src, runs_dst / name, args.keep_binary,
                                   pairs=pairs)
        st = included[name]
        print(f"  + runs/{name}: {st['files']} 文件 "
              f"{st['bytes']/1e6:.1f} MB"
              f"（跳过二进制 {st['skipped_binary']} 个、"
              f"重复 PDF {st['skipped_pdf']} 个、改写路径 {st['sanitized']} 个）")

    db_src = runs_src / "platform.db"
    db_dst = runs_dst / "platform.db"
    db_cleaned = {"sanitized_cols": 0, "dropped_jobs": 0, "dropped_runs": 0}
    if db_src.is_file():
        size = snapshot_db(db_src, db_dst)
        print(f"  + runs/platform.db: {size/1e6:.1f} MB")
    extra_stats: list[dict] = []
    for raw_db in args.extra_dbs.split(","):
        raw_db = raw_db.strip()
        if not raw_db:
            continue
        er = merge_runs_from_db(db_dst, Path(raw_db), list(included.keys()))
        extra_stats.append(er)
        print(f"  + 合并库 {raw_db}: 并入 {er['merged_runs']}，"
              f"已存在跳过 {er['skipped_runs']}")
    if db_dst.is_file() and (not args.no_sanitize or not args.keep_failed
                             or bool(args.runs.strip())):
        db_cleaned = clean_db(db_dst, pairs,
                              keep_runs=set(included.keys()),
                              drop_failed=not args.keep_failed)
        print(f"  + runs/platform.db 清理：失败/重复执行记录 "
              f"{db_cleaned['dropped_jobs']} 条、不在保留清单的任务 "
              f"{db_cleaned.get('dropped_runs', 0)} 条")

    protein_keep = [s_.strip() for s_ in args.protein_samples.split(",") if s_.strip()]
    joint_keep = [j.strip() for j in args.joint_ids.split(",") if j.strip()]
    for name, skip in (("runs_protein", args.no_protein),
                       ("runs_joint", args.no_joint)):
        if skip:
            continue
        src = PLATFORM / name
        if not src.is_dir():
            continue
        keep = protein_keep if name == "runs_protein" else joint_keep
        total = {"files": 0, "bytes": 0, "sanitized": 0}
        for d in sorted(src.iterdir()):
            if not d.is_dir() or d.name.startswith("."):
                continue
            if keep and d.name not in keep:
                continue
            if name == "runs_protein" and keep:
                for job in sorted(d.iterdir()):
                    if not job.is_dir() or job.name.startswith("."):
                        continue
                    st = copy_tree(job, out / name / d.name / job.name,
                                   args.keep_binary, pairs=pairs)
                    for k in total:
                        total[k] += st[k]
                    print(f"  + {name}/{d.name}/{job.name}: {st['files']} 文件 "
                          f"{st['bytes']/1e6:.1f} MB")
                continue
            st = copy_tree(d, out / name / d.name, args.keep_binary, pairs=pairs)
            for k in total:
                total[k] += st[k]
            print(f"  + {name}/{d.name}: {st['files']} 文件 "
                  f"{st['bytes']/1e6:.1f} MB")
        if total["files"]:
            print(f"  = {name}: 合计 {total['files']} 文件 "
                  f"{total['bytes']/1e6:.1f} MB，改写路径 {total['sanitized']} 个")

    en_info = {"made": [], "missing": []}
    if not args.no_english_reports:
        en_info = write_english_reports(runs_dst,
                                        require=not args.allow_untranslated_en)
        print(f"  + 英文报告：{len(en_info['made'])} 份"
              + (f"；缺译 {len(en_info['missing'])}" if en_info['missing'] else ""))

    total = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    meta = {
        "created_at": datetime.now(timezone.utc).isoformat(),
        "version": (REPO / "VERSION").read_text(encoding="utf-8").strip()
        if (REPO / "VERSION").exists() else "",
        "runs": sorted(included),
        "protein_samples": protein_keep,
        "joint_ids": joint_keep,
        "english_reports": en_info,
        "extra_db_merges": [
            {"db": Path(e["source"]).name, "merged_runs": e["merged_runs"],
             "skipped_runs": e["skipped_runs"]} for e in extra_stats
        ],
        "keep_binary": bool(args.keep_binary),
        "files": sum(1 for p in out.rglob("*") if p.is_file()),
        "bytes": total,
        "sanitized": not args.no_sanitize,
        "dropped_module_jobs": db_cleaned["dropped_jobs"],
        "note": "只读演示用；含 6K/WTx/D4 基准运行、真实 WTx 10-FOV RNA+蛋白配对联合分析；"
                "h5ad/tif 已剔除，扩展模块如需重跑请改用完整数据",
    }
    (out / "SNAPSHOT.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2),
                                       encoding="utf-8")
    print(f"\n完成：{out}  {meta['files']} 文件 / {total/1e6:.1f} MB  "
          f"{int(time.time())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

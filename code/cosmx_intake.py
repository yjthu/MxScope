#!/usr/bin/env python3
"""Intake contract: what kind of dataset is this directory, and can we run on it?

This module is deliberately vendor-aware but analysis-agnostic. It answers three
questions before any expensive stage runs:

  1. which platform exported this directory (CosMx / Xenium / Atera / generic h5ad),
  2. does it carry the pieces the pipeline needs (matrix, cell table, coordinates),
  3. what would have to be mapped onto the canonical h5ad layout.

The canonical layout the rest of the pipeline assumes:

  X                cells x genes, raw counts (controls excluded)
  obs["fov"]       field of view / ROI id, string
  obs["n_ctrl"]    negative-control counts per cell
  obsm["spatial"]  x, y in micrometres
  var_names        gene symbols, unique

Usage:
  python cosmx_intake.py --dir <dataset dir> [--json out.json]
  python cosmx_intake.py --h5ad <file.h5ad>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# 厂商标志文件。按「必要件 / 加分件」分开：缺必要件直接不能跑，
# 缺加分件只是少一项能力（例如没有多边形就不做分割复核）。
COSMX_CORE = ("exprMat_file", "metadata_file", "fov_positions_file")
COSMX_EXTRA = ("-polygons", "tx_file", "CellLabels", "FOVindexing",
               "-experiment", "-panel")
# 矩阵二选一：新版本给 zarr，老版本给 h5，缺一个不算缺失
XENIUM_MATRIX = ("cell_feature_matrix.h5", "cell_feature_matrix.zarr.zip")
XENIUM_EXTRA = ("cells.parquet", "cell_boundaries", "nucleus_boundaries",
                "transcripts.parquet", "experiment.xenium")

CANONICAL_OBS = ("fov",)
CANONICAL_OBSM = ("spatial",)


def _files(root: Path) -> list[Path]:
    if root.is_file():
        return [root]
    return sorted(p for p in root.iterdir() if p.is_file())


def _find(names: list[str], token: str) -> str | None:
    for n in names:
        if token in n and not n.endswith(".md5"):
            return n
    return None


def _split_panel(header: list[str], n_id: int) -> dict:
    """基因列 vs 负对照列：1207 列里有 207 个负对照探针，不能都算成基因。

    与 cosmx_reader.is_control 保持同一套前缀，避免两处口径打架。
    """
    import re

    prefixes = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")
    lows = tuple(p.lower() for p in prefixes)
    cols = header[n_id:]
    ctrl = [c for c in cols if str(c).lower().startswith(lows)]
    genes = [c for c in cols if c not in set(ctrl)]
    lo = " ".join(genes).lower()
    chem = ""
    m = re.search(r"(\d+)k[-_ ]?plex", lo)
    if m:
        chem = f"{m.group(1)}k-plex"
    return {"n_genes": len(genes), "n_controls": len(ctrl),
            "chemistry": chem or f"{len(genes)}-plex",
            # 基因清单只给调用方算覆盖矩阵用（panel_coverage），
            # 写 manifest 前要 pop 掉：18k 基因的清单会把契约文件撑到几百 KB。
            "genes": genes}


def _count_csv_columns(path: Path) -> tuple[int, int]:
    """Return (n_columns, n_id_columns) without reading the whole matrix.

    CosMx expression tables start with a few identifier columns (fov, cell_ID, ...)
    followed by one column per gene. Only the header is parsed, so this stays fast
    even on gzipped 100k-cell files.
    """
    import csv
    import gzip

    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = next(csv.reader(fh), [])
    low = [h.strip().lower() for h in header]
    ids = sum(1 for h in low if h in ("fov", "cell_id", "cell", "cellid"))
    return len(header), ids, header


def _count_fovs(path: Path) -> int | None:
    try:
        import pandas as pd

        d = pd.read_csv(path, usecols=lambda c: str(c).lower() in ("fov", "fov_id"))
    except Exception:  # noqa: BLE001 - 只是统计用，失败就不给数字
        return None
    if d.shape[1] == 0:
        return None
    return int(d.iloc[:, 0].astype(str).nunique())


def _read_split_manifest(root: Path) -> dict | None:
    """拆分样本目录的 ``_fov_subset.json``（父目录引用 + FOV 子集）。"""
    if not root.is_dir():
        return None
    p = root / "_fov_subset.json"
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _resolve_split_expr(root: Path, man: dict | None) -> Path | None:
    """拆分样本没有 exprMat：按清单指向的父目录解析完整表达矩阵。"""
    if not man:
        return None
    parent = Path(str(man.get("parent_dir") or ""))
    name = str(man.get("exprmat_file") or "")
    if name and (parent / name).is_file():
        return parent / name
    if parent.is_dir():
        try:
            cands = [q for q in sorted(parent.iterdir()) if q.is_file()
                     and ("exprmat" in q.name.lower() or "proteinexpr" in q.name.lower())
                     and q.name.lower().endswith((".csv", ".csv.gz"))]
        except OSError:
            cands = []
        if cands:
            return cands[0]
    return None


def _detect_cosmx(root: Path, names: list[str], checks: list[dict],
                  with_genes: bool = False, expr_path: Path | None = None) -> dict:
    files = {k: _find(names, k) for k in COSMX_CORE}
    if expr_path is not None:
        # 拆分样本：表达矩阵留在父目录，按 _fov_subset.json 找到后视为齐全，
        # manifest 记录真实引用的父矩阵路径，不再误判为「三件套不全 / 不可运行」。
        files["exprMat_file"] = str(expr_path)
    extra = {k: _find(names, k) for k in COSMX_EXTRA}
    missing = [k for k, v in files.items() if not v]
    for k, v in files.items():
        checks.append({"item": f"CosMx {k}", "ok": bool(v), "detail": v or "缺失"})
    panel: dict = {}
    if files["exprMat_file"]:
        try:
            _expr_p = expr_path if expr_path is not None else (root / files["exprMat_file"])
            n_col, n_id, header = _count_csv_columns(_expr_p)
            panel = {"n_columns": n_col, "n_id_columns": n_id,
                     **_split_panel(header, n_id)}
            checks.append({"item": "表达矩阵表头", "ok": n_col > n_id,
                           "detail": f"{n_col} 列（ID {n_id} + 基因 {panel['n_genes']}"
                                     f" + 负对照 {panel['n_controls']}）"})
        except Exception as exc:  # noqa: BLE001
            checks.append({"item": "表达矩阵表头", "ok": False, "detail": str(exc)[:80]})
    if panel and not with_genes:
        panel.pop("genes", None)
    n_fov = None
    if files["fov_positions_file"]:
        n_fov = _count_fovs(root / files["fov_positions_file"])
        checks.append({"item": "FOV 位置表", "ok": bool(n_fov),
                       "detail": f"{n_fov} 个 FOV" if n_fov else "读不出 FOV"})
    has_poly = bool(extra.get("-polygons") or extra.get("CellLabels"))
    return {
        "vendor": "cosmx",
        "vendor_label": "CosMx SMI",
        "files": {**files, **{f"extra:{k}": v for k, v in extra.items()}},
        "panel": panel,
        "spatial": {"n_fov": n_fov, "coordinate_unit": "um" if n_fov else "",
                    "has_cell_boundaries": has_poly},
        "blocking": [f"缺少 {m}" for m in missing],
        "mapping": {
            "X": "(exprMat 的基因列，去掉 ID 列)",
            "obs.fov": "exprMat / metadata 的 fov 列",
            "obs.n_ctrl": "(若有 NegPrb 探针列，求和)",
            "obsm.spatial": "(metadata 的 CenterX/Y_global_px × um_per_px)",
        },
    }


def _detect_xenium(root: Path, names: list[str], checks: list[dict]) -> dict:
    core = {k: _find(names, k) for k in XENIUM_MATRIX}
    extra = {k: _find(names, k) for k in XENIUM_EXTRA}
    missing = [] if any(core.values()) else ["cell_feature_matrix（h5 或 zarr）"]
    checks.append({"item": "Xenium 表达矩阵",
                   "ok": any(core.values()),
                   "detail": next((v for v in core.values() if v), "缺失")})
    has_bound = bool(extra.get("cell_boundaries") or extra.get("nucleus_boundaries"))
    checks.append({"item": "细胞边界", "ok": has_bound,
                   "detail": extra.get("cell_boundaries") or "缺失（不影响聚类，影响分割核查）"})
    return {
        "vendor": "xenium",
        "vendor_label": "10x Xenium",
        "files": {**core, **{f"extra:{k}": v for k, v in extra.items()}},
        "panel": {},
        "spatial": {"n_fov": None, "coordinate_unit": "um",
                    "has_cell_boundaries": has_bound},
        "blocking": [f"缺少 {m}" for m in missing],
        "mapping": {
            "X": "cell_feature_matrix 的 counts（cell x gene）",
            "obs.fov": "cells.parquet 的 region_id（多 ROI 时一个 ROI 一个 fov）",
            "obs.n_ctrl": "negative control probes / blank codes 求和",
            "obsm.spatial": "cells.parquet 的 x_centroid / y_centroid（µm）",
        },
        "notes": ["Xenium 的 ROI 各自有局部坐标，多个 ROI 必须先转成同一全局坐标系，"
                  "否则空间邻域会把不同 ROI 的细胞当成邻居"],
    }


def _detect_h5ad(root: Path, names: list[str], checks: list[dict]) -> dict:
    hit = next((n for n in names if n.endswith(".h5ad")), None)
    checks.append({"item": "h5ad 文件", "ok": bool(hit), "detail": hit or "缺失"})
    return {
        "vendor": "h5ad",
        "vendor_label": "AnnData（已规范化或第三方导出）",
        "files": {"h5ad": hit},
        "panel": {}, "spatial": {"n_fov": None, "coordinate_unit": "um"},
        "blocking": [] if hit else ["缺少 h5ad"],
        "mapping": {"X": "adata.X", "obs.fov": "adata.obs['fov']",
                    "obsm.spatial": "adata.obsm['spatial']（µm）",
                    "obs.n_ctrl": "adata.obs['n_ctrl']"},
    }


def detect(root: Path, with_panel_genes: bool = False) -> dict:
    """Identify the exporter by file evidence, not by directory name.

    ``with_panel_genes`` 只给「算覆盖矩阵」的调用方用（ingest / 预检）：
    返回的 panel 里多一个 ``genes`` 清单，调用方算完必须自己 pop 掉，
    别把它写进 manifest。
    """
    checks: list[dict] = []
    if root.is_file() and root.suffix == ".h5ad":
        info = _detect_h5ad(root.parent, [root.name], checks)
    else:
        names = [p.name for p in _files(root)]
        low = [n.lower() for n in names]
        # 两边都小写再比：文件名是 exprMat_file，token 里带大写 M，直接比会漏一件、
        # 把完整的 CosMx 目录误判成「三件套不全」。
        has_cosmx = sum(1 for t in COSMX_CORE
                        if any(t.lower() in n for n in low))
        has_xenium = any(any(t.lower() in n for n in low) for t in XENIUM_MATRIX)
        has_h5ad = any(n.endswith(".h5ad") for n in low)
        # 平台按 FOV 拆分出的子样本目录不带 exprMat（清单引用父目录完整矩阵）：
        # 解析到父矩阵后按完整 CosMx 目录处理，manifest 不再报 cosmx_partial /
        # runnable=false 误导排查。
        split_man = _read_split_manifest(root) if isinstance(root, Path) else None
        expr_override = _resolve_split_expr(root, split_man) if split_man else None
        if expr_override is not None:
            names = list(names) + [expr_override.name]
            low = [n.lower() for n in names]
            has_cosmx = sum(1 for t in COSMX_CORE if any(t.lower() in n for n in low))
        # CosMx 判定看「三件套命中几件」：命中 2 件以上就按 CosMx 处理并列出缺的那件，
        # 只有 1 件时更像误放的文件，交给 h5ad / unknown 分支。
        if has_cosmx >= 2 or (expr_override is not None and has_cosmx >= 1):
            info = _detect_cosmx(root, names, checks, with_genes=with_panel_genes,
                                 expr_path=expr_override)
            if has_cosmx < 3 and expr_override is None:
                info["vendor"] = "cosmx_partial"
                info["vendor_label"] = "CosMx SMI（三件套不全）"
            elif split_man is not None and expr_override is not None:
                info["split_subset"] = {
                    "parent_sample_id": str(split_man.get("parent_sample_id") or ""),
                    "parent_dir": str(split_man.get("parent_dir") or ""),
                    "exprmat_file": str(split_man.get("exprmat_file") or ""),
                    "exprmat_path": str(expr_override),
                    "fovs": list(split_man.get("fovs") or []),
                    "sample": split_man.get("sample") or {},
                }
        elif has_xenium:
            info = _detect_xenium(root, names, checks)
        elif has_h5ad:
            info = _detect_h5ad(root, names, checks)
        else:
            info = {"vendor": "unknown", "vendor_label": "未识别的目录",
                    "files": {}, "panel": {}, "spatial": {},
                    "blocking": ["未找到任何已知平台的标志文件"],
                    "mapping": {}}
            checks.append({"item": "文件清单", "ok": False,
                           "detail": "、".join(names[:6]) or "空目录"})
    info["path"] = str(root)
    info["checks"] = checks
    info.setdefault("blocking", [])
    info["runnable"] = not info["blocking"]
    return info


def validate_canonical(path: str | Path) -> dict:
    """Check an h5ad against the canonical layout the pipeline expects."""
    out: dict = {"path": str(path), "checks": [], "blocking": []}
    try:
        import anndata as ad
        import numpy as np
    except ImportError as exc:  # pragma: no cover - 依赖缺失时给出明确原因
        out["blocking"].append(f"缺少依赖：{exc}")
        out["runnable"] = False          # 早期失败也要给结论，不能留 None
        return out
    try:
        a = ad.read_h5ad(str(path), backed="r")
    except Exception as exc:  # noqa: BLE001
        out["blocking"].append(f"读不出 h5ad：{exc}")
        out["runnable"] = False
        return out

    def chk(item: str, ok: bool, ok_detail: str, why: str) -> None:
        # detail 要同时说清「通过时长什么样」和「没通过意味着什么」，
        # 只给失败文案会让通过的检查看起来像报错。
        out["checks"].append({"item": item, "ok": bool(ok),
                              "detail": ok_detail if ok else why})
        if not ok:
            out["blocking"].append(item)

    has_fov = all(c in a.obs for c in CANONICAL_OBS)
    chk("obs['fov']", has_fov,
        f"{a.obs['fov'].nunique()} 组" if has_fov else "",
        "缺少 FOV 分组，空间邻域会退化成一整组")
    has_xy = all(k in a.obsm for k in CANONICAL_OBSM)
    chk("obsm['spatial']", has_xy,
        "二维坐标" if has_xy else "",
        "缺少 µm 坐标，空间分析无法进行")
    dup = a.var_names.duplicated().sum() if a.n_vars else 0
    try:
        from cosmx_reader import is_control as _is_control
    except Exception:  # noqa: BLE001 - 同目录模块缺失时退回同一套前缀
        _CP = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")

        def _is_control(name):
            return str(name).lower().startswith(tuple(p.lower() for p in _CP))
    ctrl_cols = [str(v) for v in a.var_names if _is_control(v)]
    out["control_probes"] = {"n_in_var_names": len(ctrl_cols),
                             "genes": ctrl_cols[:20]}
    chk("负对照探针", True,
        (f"var_names 含 {len(ctrl_cols)} 个负对照探针，分析入口会自动从 X 剥离"
         "并累加到 obs.n_ctrl" if ctrl_cols else "var_names 不含负对照探针"),
        "")
    chk("var_names 唯一", dup == 0, f"{a.n_vars} 个基因", f"重复基因名 {int(dup)} 个")
    out["shape"] = [int(a.n_obs), int(a.n_vars)]
    if "spatial" in a.obsm:
        try:
            xy = np.asarray(a.obsm["spatial"])[:200]
            span = float(np.nanmax(xy) - np.nanmin(xy)) if xy.size else 0.0
            chk("坐标量级像 µm", span > 5 or a.n_obs < 10,
                f"前 200 个细胞跨度 {span:.1f} µm",
                f"坐标跨度只有 {span:.1f}，像是像素坐标或未换算")
        except Exception as exc:  # noqa: BLE001
            chk("坐标量级像 µm", False, "", str(exc)[:60])
    out["runnable"] = not out["blocking"]
    # 覆盖矩阵：h5ad 入口（多平台）同样要先讲清「这份基因能判到什么分辨率」。
    # 物种未知，人鼠各算一份，与 ingest 阶段写进 manifest 的结构一致。
    try:
        import panel_coverage as pc

        out["coverage"] = {"human": pc.matrix(a.var_names, "human"),
                           "mouse": pc.matrix(a.var_names, "mouse")}
    except Exception as exc:  # noqa: BLE001 - 覆盖矩阵算不出来不该挡住校验
        out["coverage_note"] = f"覆盖矩阵跳过：{exc}"
    if getattr(a, "file", None) is not None:
        a.file.close()
    return out


def describe_h5ad(path: str | Path) -> dict:
    """canonical h5ad 的接入契约：与目录探测同一套字段，报告才能一样读。

    为什么 h5ad 也要写契约：`--h5ad` 入口跳过「拷厂商目录」，但报告第 2 章
    「数据接入」与「分辨率上界」两段都读 manifest，缺了就只剩质控数字，
    读者判断不了这份数据是 1K 还是 WTX 面板、能判到什么分辨率。
    """
    val = validate_canonical(path)
    out: dict = {
        "vendor": "h5ad",
        "vendor_label": "AnnData（canonical h5ad）",
        "files": {"h5ad": Path(path).name},
        "panel": {},
        "spatial": {"n_fov": None, "coordinate_unit": "um" if val.get("runnable") else "",
                    "has_cell_boundaries": False},
        "blocking": val.get("blocking") or [],
        "mapping": {
            "X": "adata.X（已剔除负对照探针的 counts）",
            "obs.fov": "adata.obs['fov']",
            "obs.n_ctrl": "adata.obs['n_ctrl']（若有）",
            "obsm.spatial": "adata.obsm['spatial']（µm）",
        },
        "path": str(path),
        "checks": val.get("checks") or [],
        "runnable": val.get("runnable"),
        "shape": val.get("shape"),
        "coverage": val.get("coverage") or {},
        "notes": ["输入已是规范 AnnData：跳过厂商目录接入与读取，"
                  "面板大小与负对照探针数只能从 h5ad 本身读出"],
    }
    if val.get("coverage_note"):
        out["coverage_note"] = val["coverage_note"]
    _ctrl_n = int(((val.get("control_probes") or {}).get("n_in_var_names")) or 0)
    out["control_probes"] = dict(val.get("control_probes") or {})
    if _ctrl_n:
        if isinstance(out.get("shape"), list) and len(out["shape"]) == 2:
            out["shape"] = [out["shape"][0], max(0, int(out["shape"][1]) - _ctrl_n)]
        out["notes"].append(
            f"var_names 含 {_ctrl_n} 个负对照探针列，分析入口读取时会自动从 X 剥离"
            "并把计数累加到 obs.n_ctrl")
    try:
        import anndata as ad

        a = ad.read_h5ad(str(path), backed="r")
        try:
            if a.n_vars:
                out["panel"] = {"n_genes": int(a.n_vars) - _ctrl_n,
                                "n_controls": (_ctrl_n or None),
                                "chemistry": f"{int(a.n_vars) - _ctrl_n}-plex"}
            if "fov" in a.obs:
                out["spatial"]["n_fov"] = int(a.obs["fov"].nunique())
        finally:
            if getattr(a, "file", None) is not None:
                a.file.close()
    except Exception as exc:  # noqa: BLE001 - 契约字段缺了不该让整步失败
        out["notes"].append(f"补充 panel/FOV 失败：{exc}")
    return out


def summarize(info: dict) -> str:
    lines = [f"{info.get('vendor_label')}  ({info.get('path')})",
             f"  可运行：{'是' if info.get('runnable') else '否'}"
             + ("" if info.get("runnable") else "  — " + "；".join(info["blocking"]))]
    panel = info.get("panel") or {}
    if panel.get("n_genes"):
        lines.append(f"  panel：{panel['n_genes']} 个基因列")
    sp = info.get("spatial") or {}
    if sp.get("n_fov"):
        lines.append(f"  FOV：{sp['n_fov']} 个；坐标单位 {sp.get('coordinate_unit') or '未知'}")
    if sp.get("has_cell_boundaries") is not None:
        lines.append(f"  细胞边界：{'有' if sp['has_cell_boundaries'] else '无'}")
    for c in info.get("checks", []):
        lines.append(f"  [{'ok' if c['ok'] else '!!'}] {c['item']}：{c['detail']}")
    for n in info.get("notes") or []:
        lines.append(f"  注：{n}")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="")
    ap.add_argument("--h5ad", default="")
    ap.add_argument("--json", default="", help="把结果写到这个文件")
    ap.add_argument("--coverage", action="store_true",
                    help="连 panel 覆盖矩阵一起写（读表头算，几千分之一秒；"
                         "平台在「数据已就位」时用它补写接入契约）")
    args = ap.parse_args()
    if args.h5ad:
        info = validate_canonical(args.h5ad)
        print(json.dumps(info, ensure_ascii=False, indent=2) if args.json else
              "\n".join(f"[{'ok' if c['ok'] else '!!'}] {c['item']}：{c['detail']}"
                        for c in info["checks"])
              + f"\n可运行：{'是' if info['runnable'] else '否'}")
    else:
        if not args.dir:
            raise SystemExit("需要 --dir 或 --h5ad")
        root = Path(args.dir)
        if not root.exists():
            raise SystemExit(f"目录不存在：{root}")
        info = detect(root, with_panel_genes=bool(args.coverage))
        if args.coverage:
            genes = (info.get("panel") or {}).pop("genes", None) or []
            if genes:
                try:
                    import panel_coverage as pc

                    info["coverage"] = {sp: pc.matrix(genes, sp)
                                        for sp in ("human", "mouse")}
                except Exception as exc:  # noqa: BLE001 - 覆盖矩阵算不出不该挡住契约
                    info["coverage_note"] = f"覆盖矩阵跳过：{exc}"
        print(summarize(info) if not args.json else json.dumps(info, ensure_ascii=False, indent=2))
        if args.json:
            _out = Path(args.json)
            _out.parent.mkdir(parents=True, exist_ok=True)   # run 目录的 ingest/ 可能还不存在
            _out.write_text(json.dumps(info, ensure_ascii=False, indent=2),
                            encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())

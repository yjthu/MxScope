#!/usr/bin/env python3
"""Panel × 组织：这份基因面板到底能判到什么分辨率？

为什么要在「接入阶段」就算这个数：
  CosMx 1K panel 上肾脏亚型（TAL / DCT / 集合管）的 marker 一个都没测，
  用户跑完看到「都是 Epithelial、没有亚型」，第一反应是算法不行。
  实际是**基因没测**——这是数据的上限，跟算法无关。把上限提前写清楚，
  既不让人误解结论，也不让人把不可判的组织当成「标本没信号」。

口径与注释阶段完全一致（同一个 ``tissue_markers`` 表、同一条 ``≥2 个 marker``
规则），差别只有一处：这里只问「基因在不在 panel 里」，不问「表达是否可检出」。
所以本模块给的是**上界**——真实可判数只会更小，不会更大。报告里按上界写，
并在注释章用真实的 marker_check 收口。

用法：
  python panel_coverage.py --panel genes.txt [--tissue kidney] [--json out.json]
  python panel_coverage.py --dir data/raw/kidney_tumor6 --tissue kidney
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import tissue_markers as tm

MIN_MARKERS = 2          # 与 cosmx_annotate 的「每亚型至少 2 个可用 marker」对齐


def _index(genes) -> dict[str, str]:
    """小写名 → panel 里的真实写法。一次建表，供全矩阵复用。

    不直接调 ``resolve_genes`` 是因为它每次调用都重建这张表：算 13 个组织
    的覆盖要调上百次，18k 基因的 WTA 上会白烧十几秒。
    """
    idx: dict[str, str] = {}
    for g in genes:
        s = str(g).strip()
        if s:
            idx.setdefault(s.lower(), s)
    return idx


def _match(wanted: list[str], idx: dict[str, str]) -> tuple[list[str], list[str]]:
    present, missing = [], []
    for g in wanted:
        hit = idx.get(str(g).strip().lower())
        (present if hit else missing).append(hit or str(g))
    return present, missing


def lineages(genes, species: str = "human", tissue: str = "") -> dict[str, dict]:
    """粗谱系在不在 panel 里（按物种改名规则展开后再匹配）。"""
    idx = _index(genes)
    out: dict[str, dict] = {}
    for name, gs in tm.lineages_for(species, tissue).items():
        present, missing = _match(gs, idx)
        out[name] = {"n_markers": len(gs), "n_present": len(present),
                     "present": present, "missing": missing,
                     "measurable": len(present) >= MIN_MARKERS}
    return out


def subtypes(genes, tissue: str, species: str = "human") -> dict[str, dict]:
    """某组织的亚型覆盖（父谱系不过滤：预检阶段还不知道哪些谱系判得出来）。"""
    idx = _index(genes)
    out: dict[str, dict] = {}
    for parent, subs in tm.panel_for(tissue, species, lineages=None).items():
        rows: dict[str, dict] = {}
        for name, gs in subs.items():
            present, missing = _match(gs, idx)
            rows[name] = {"parent": parent, "n_markers": len(gs),
                          "n_present": len(present),
                          "present": present, "missing": missing,
                          "measurable": len(present) >= MIN_MARKERS}
        if rows:
            out[parent] = rows
    return out


def matrix(genes, species: str = "human", tissues: list[str] | None = None) -> dict:
    """全组织矩阵：一次算完，写进 manifest 供任何任务复用。"""
    tks = tissues or list(tm.TISSUE_PANELS)
    lin = lineages(genes, species)
    sub = {}
    for tk in tks:
        subs = subtypes(genes, tk, species)
        flat = {name: row for rows in subs.values() for name, row in rows.items()}
        sub[tk] = {
            "tissue": tk,
            "n_subtypes": len(flat),
            "n_measurable": sum(1 for r in flat.values() if r["measurable"]),
            "parents": subs,
        }
    return {"species": species, "n_panel_genes": len(_index(genes)),
            "lineages": lin, "tissues": sub}


def one_line(cov: dict, tissue: str = "") -> str:
    """中文一句话（报告/预检/日志共用）。没有该组织时返回空串。"""
    if not cov:
        return ""
    tk = tm.canon_tissue(tissue) if tissue else ""
    lin = cov.get("lineages") or {}
    n_lin = len(lin)
    n_lin_ok = sum(1 for v in lin.values() if v.get("measurable"))
    bits = []
    if n_lin:
        bits.append(f"粗谱系可判 {n_lin_ok}/{n_lin}")
    if tk:
        node = (cov.get("tissues") or {}).get(tk) or {}
        if node:
            names = [n for parent in (node.get("parents") or {}).values()
                     for n, r in parent.items() if r.get("measurable")]
            bits.append(f"{tk} 亚型可判 {len(names)}/{node.get('n_subtypes')}"
                        + (f"（{'、'.join(names)}）" if names else "（一个都不判）"))
        else:
            bits.append(f"{tk} 没有内置亚型面板")
    elif str(tissue or "").strip():
        # 组织不在别名表里：不能默默只剩「粗谱系」，读者会以为亚型也没问题
        bits.append(f"{str(tissue).strip()} 没有内置亚型面板（不在组织表里）")
    return "；".join(bits)


def read_panel_genes(path: str | Path) -> list[str]:
    """从表达矩阵表头读基因列（CosMx 的 exprMat，或一行一个基因的清单）。"""
    p = Path(path)
    if p.suffix == ".txt":
        return [x.strip() for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]
    import csv
    import gzip

    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
        header = [h.strip() for h in next(csv.reader(fh), [])]
    # 去掉 ID 列与负对照探针，口径同 cosmx_intake._split_panel
    from cosmx_intake import _split_panel

    n_id = sum(1 for h in header if h.lower() in ("fov", "cell_id", "cell", "cellid"))
    cols = header[n_id:]
    ctrl = {c for c in cols if any(str(c).startswith(p) for p in
                                   ("Negative", "NegPrb", "SystemControl",
                                    "SysCtrl", "FalseCode"))}
    return [c for c in cols if c not in ctrl]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", default="", help="表达矩阵表头（exprMat csv.gz）或基因清单 txt")
    ap.add_argument("--dir", default="", help="数据集目录（自动找 exprMat）")
    ap.add_argument("--tissue", default="")
    ap.add_argument("--species", default="human", choices=["human", "mouse"])
    ap.add_argument("--json", default="")
    args = ap.parse_args()

    if args.dir:
        names = sorted(p.name for p in Path(args.dir).iterdir() if p.is_file())
        hit = next((n for n in names if "exprMat" in n), "")
        if not hit:
            raise SystemExit(f"{args.dir} 里没有 exprMat 文件")
        genes = read_panel_genes(Path(args.dir) / hit)
    elif args.panel:
        genes = read_panel_genes(args.panel)
    else:
        raise SystemExit("需要 --panel 或 --dir")
    if not genes:
        raise SystemExit("基因列表为空")

    cov = matrix(genes, args.species)
    if args.json:
        Path(args.json).write_text(json.dumps(cov, ensure_ascii=False, indent=2),
                                   encoding="utf-8")
    print(f"panel {len(genes)} 个基因（{args.species}）")
    print("  " + one_line(cov, args.tissue or ""))
    for tk, node in cov["tissues"].items():
        flag = "ok " if node["n_measurable"] else " --"
        print(f"  [{flag}] {tk:<16} {node['n_measurable']}/{node['n_subtypes']} 亚型")
    return 0


if __name__ == "__main__":
    sys.exit(main())

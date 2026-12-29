"""Folder scanning and sample-sheet import for the data page.

The data root is user-supplied, not hard-coded. Scanning happens remotely when
the analysis backend is remote, so a Windows host can browse a Linux data server.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

import paramiko

from cosmx_platform.config import (Settings, analysis_config, data_root_str,
                                   get_settings)
from cosmx_platform.repositories.sqlite_repo import SqliteRepo

REQUIRED = ("exprmat", "metadata", "fov_positions")
# 与 code/cosmx_p1_pipeline.py 的 CONTROL_PREFIX 保持一致：这些列的 counts
# 是背景噪声，不该算进 panel 的基因数。
CONTROL_PREFIX = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")
SHEET_ALIASES = {
    "sample_id": ("sample_id", "folder", "folder_name", "sample", "dataset", "id"),
    "chip_id": ("chip_id", "chip", "run", "run_id", "slide", "batch"),
    "tissue": ("tissue", "organ"),
    "organism": ("organism", "species"),
    "genotype": ("genotype",),
    # 分组单独一列：pseudobulk 差异分析只认它。过去 group/condition 被并进
    # genotype，等于把实验设计混进了基因型，样本间比较时无从取值。
    "condition": ("condition", "group", "treatment", "arm", "status"),
    "segmentation_mode": ("segmentation_mode", "segmentation"),
    "segmentation_source": ("segmentation_source", "seg_source"),
    "note": ("note", "notes", "description"),
}


def _remote_config(s: Settings) -> dict[str, Any]:
    return analysis_config(s)


# 目录名里出现这些词就能定物种；没有线索时再看基因符号大小写
_ORGANISM_HINTS: dict[str, tuple[str, ...]] = {
    "mouse": ("mouse", "mice", "murine", "mm10", "mus_", "_mm"),
    "human": ("human", "homo", "grch38", "hg38", "hs_", "_hs"),
}

_TISSUE_HINTS: tuple[tuple[str, str], ...] = (
    ("kidney", "kidney"), ("gastric", "stomach"), ("stomach", "stomach"),
    ("colon", "colon"), ("intestin", "intestine"), ("duoden", "duodenum"),
    ("lung", "lung"), ("liver", "liver"), ("breast", "breast"),
    ("brain", "brain"), ("prostate", "prostate"), ("pancrea", "pancreas"),
    ("skin", "skin"), ("ovarian", "ovary"), ("ovary", "ovary"),
    ("lymph", "lymph node"), ("spleen", "spleen"), ("heart", "heart"),
    ("muscle", "muscle"), ("tonsil", "tonsil"), ("esophag", "esophagus"),
    ("thyroid", "thyroid"), ("cervi", "cervix"), ("bladder", "bladder"),
    ("retina", "retina"), ("bone", "bone"),
)


def _split_header(line: str) -> list[str]:
    """Split a CSV header, dropping the trailing newline and any quoting."""
    return [c.strip().strip('"').strip("'") for c in line.rstrip("\r\n").split(",")]


def _upper_ratio(names: list[str]) -> float | None:
    """Share of gene symbols that are entirely upper-case.

    CosMx exports human panels in HGNC upper case (``ACTB``) and mouse panels in
    title case (``Actb``), so this separates the two without trusting folder
    names. Returns None when there are too few usable symbols to decide.
    """
    letters = [n for n in names if n and n.replace("_", "").isalpha()]
    if len(letters) < 50:
        return None
    return sum(1 for n in letters if n == n.upper()) / len(letters)


def infer_organism(name: str, upper_ratio: float | None = None) -> str:
    """Guess 'human'/'mouse' from the folder name, else from gene-symbol case."""
    low = (name or "").lower()
    for org, keys in _ORGANISM_HINTS.items():
        if any(k in low for k in keys):
            return org
    if upper_ratio is not None:
        if upper_ratio >= 0.8:
            return "human"
        if upper_ratio <= 0.2:
            return "mouse"
    return ""


def infer_tissue(name: str) -> str:
    """Guess an organ name from the folder name; empty when nothing matches."""
    low = (name or "").lower()
    for key, organ in _TISSUE_HINTS:
        if key in low:
            return organ
    return ""


_PANEL_COLS = ("panel", "panel_name", "assay_panel")


def _probe_panel_hint(d: Path, files: list[str]) -> str:
    """从 metadata 里取厂商写的 Panel 名称（最权威的 panel 来源）。

    CosMx 的 metadata_file.csv 有一列 ``Panel``，写法如
    ``(1.0) Human RNA Universal Cell Characterization; ...``。按基因列数推断
    只能分出 1K/6K/WTA，而「6K 只导出了 1K 子集」这类情况只有厂商字段分得清。
    """
    cand = next((f for f in files
                 if "metadata" in f.lower()
                 and (f.lower().endswith(".csv") or f.lower().endswith(".gz"))), None)
    if not cand:
        return ""
    try:
        lf = cand.lower()
        op = gzip.open if lf.endswith(".gz") else open
        with op(d / cand, "rt", errors="replace") as h:
            header = _split_header(h.readline())
            body = _split_header(h.readline())
        if not body:
            return ""
        idx = next((i for i, c in enumerate(header)
                    if c.strip().lower() in _PANEL_COLS), -1)
        return str(body[idx]).strip() if 0 <= idx < len(body) else ""
    except Exception:  # noqa: BLE001 - 读不了就当没有
        return ""


def describe_folder(d: Path, root: str, source: str = "scan") -> dict[str, Any]:
    """把一个样本目录描述成一条样本记录（扫描与 ZIP 导入共用）。

    抽出来是为了让「刚上传解压出来的目录」和「早就扫到的目录」走完全相同的
    判定：文件齐不齐、panel 多大、人还是鼠、什么组织。
    """
    files = sorted(f.name for f in d.iterdir() if f.is_file()) if d.is_dir() else []
    # 平台按 FOV 拆出的样本目录：表达矩阵不复制，清单里记着原目录与文件名。
    split_man: dict[str, Any] = {}
    manifest_p = d / "_fov_subset.json"
    if manifest_p.is_file():
        try:
            split_man = json.loads(manifest_p.read_text(encoding="utf-8")) or {}
        except (OSError, ValueError):
            split_man = {}
    expr_path: Path | None = None
    for f in files:
        lf = f.lower()
        # 蛋白导出叫 ``*_proteinExpr_file.csv``（没有 "mat"），只认 "exprmat"
        # 会把蛋白目录算成 0 个基因，进而当成 RNA 样本登记进流水线
        if ("exprmat" in lf or "proteinexpr" in lf) and (
                lf.endswith(".gz") or lf.endswith(".csv")):
            expr_path = d / f
            break
    if expr_path is None and split_man:
        pdir = Path(str(split_man.get("parent_dir") or ""))
        pname = str(split_man.get("exprmat_file") or "")
        if pname and (pdir / pname).is_file():
            expr_path = pdir / pname
        elif pdir.is_dir():
            cand = next((x for x in sorted(pdir.iterdir())
                         if x.is_file() and "exprmat" in x.name.lower()
                         and x.name.lower().endswith((".csv", ".csv.gz"))), None)
            expr_path = cand
    n_genes, n_analytes, upper = 0, 0, None
    if expr_path is not None:
        n_genes, n_analytes, upper = _probe_expr_header(expr_path)
    hint = _probe_panel_hint(d, files) if d.is_dir() else ""
    fs = _fov_sample_probe(d) if d.is_dir() else {"n_samples": 0, "samples": []}
    rec = record_from_listing(d.name, files, n_genes, upper, root, source,
                              panel_hint=hint, n_analytes=n_analytes,
                              fov_samples=fs)
    if split_man:
        rec["has_expr"] = 1
        rec["n_fov_samples"] = 1
        rec["parent_sample_id"] = str(split_man.get("parent_sample_id") or "")
        smp = split_man.get("sample") or {}
        if smp:
            rec["fov_subset"] = json.dumps({
                "sample_id": smp.get("sample_id", ""),
                "ffpe_id": smp.get("ffpe_id", ""),
                "sample_position": smp.get("sample_position", ""),
                "genotype": smp.get("genotype", ""),
                "n_fov": smp.get("n_fov", len(split_man.get("fovs") or [])),
            }, ensure_ascii=False)
        if source != "manual":
            rec["source"] = "split"
    return rec


def _fov_sample_probe(folder: Path | None) -> dict[str, Any]:
    """读取 FOVindexing.csv，汇总这份数据里有几个 FOV 样本及其各有多少 FOV。

    CosMx 的一个导出目录可以包含多块 FFPE 切片/多个 Sample position，厂商用
    FOVindexing.csv 把每个 FOV 指向所属样本。这里只做轻量汇总存进样本库，
    完整的逐 FOV 字段由分析管线写入 obs/fov_qc.csv。
    """
    empty = {"n_samples": 0, "samples": [], "n_fov": 0, "available": False}
    if folder is None:
        return empty
    cands = [p for p in sorted(folder.iterdir())
             if p.is_file() and p.name.lower().startswith("fovindexing")
             and p.name.lower().endswith((".csv", ".csv.gz"))]
    cand = next((p for p in cands if "manual" in p.name.lower()), cands[0] if cands else None)
    if cand is None:
        return empty
    try:
        import csv as _csv
        op = gzip.open if cand.name.lower().endswith(".gz") else open
        with op(cand, "rt", encoding="utf-8-sig", errors="replace", newline="") as fh:
            rdr = _csv.DictReader(fh)
            if not rdr.fieldnames:
                return empty
            fmap = {str(c).strip().lstrip("\ufeff").lower(): str(c).strip().lstrip("\ufeff")
                    for c in rdr.fieldnames}
            fov_c = next((fmap[k] for k in fmap if k in ("fov",)), None)
            if not fov_c:
                return empty
            pos_c = next((fmap[k] for k in fmap if k in
                          ("sample position", "sample_position", "position")), None)
            ffpe_c = next((fmap[k] for k in fmap if k in
                           ("ffpe id", "ffpe_id", "ffpe", "patient id", "patient_id", "patient")), None)
            geno_c = next((fmap[k] for k in fmap if k in
                           ("genotype", "condition", "group")), None)
            sample_c = next((fmap[k] for k in fmap if k in
                             ("sample_id", "sample", "sampleid", "sample_name",
                              "sample name", "subject", "subject_id", "donor",
                              "donor_id")), None)
            if not any((pos_c, ffpe_c, geno_c, sample_c)):
                return empty
            groups: dict[str, dict[str, Any]] = {}
            n_fov = 0
            for row in rdr:
                fov = str(row.get(fov_c) or "").strip()
                if not fov:
                    continue
                n_fov += 1
                pos = str(row.get(pos_c) or "").strip() if pos_c else ""
                ffpe = str(row.get(ffpe_c) or "").strip() if ffpe_c else ""
                geno = str(row.get(geno_c) or "").strip() if geno_c else ""
                explicit = str(row.get(sample_c) or "").strip() if sample_c else ""
                if explicit:
                    sid = explicit
                else:
                    parts = [x for x in (ffpe, pos) if x]
                    if parts:
                        sid = ":".join(parts)
                    elif geno:
                        sid = geno
                    else:
                        continue
                g = groups.setdefault(sid, {"sample_id": sid, "ffpe_id": ffpe,
                                            "sample_position": pos, "genotype": geno,
                                            "n_fov": 0})
                g["n_fov"] += 1
            if not groups:
                return empty
            return {"n_samples": len(groups), "samples": list(groups.values()),
                    "n_fov": n_fov, "available": True}
    except Exception:  # noqa: BLE001 - 索引损坏时不影响样本登记，只当未识别
        return empty


def record_from_listing(sample_id: str, files: list[str], n_genes: int,
                        upper: float | None, root: str,
                        source: str = "scan",
                        panel_hint: str = "",
                        n_analytes: int | None = None,
                        fov_samples: dict[str, Any] | None = None) -> dict[str, Any]:
    """由「文件清单 + 基因数」生成样本记录。远程扫描拿不到本地路径，
    只能靠清单，所以判定逻辑必须放在这一层而不是目录对象里。"""
    low = [str(f).lower() for f in files]
    flags = {k: any(k in f for f in low) for k in REQUIRED}
    # 蛋白 panel 最多几十列（64 抗体 + 同型 + 通道），而 CosMx 最小的 RNA panel
    # 也是 1000 基因。列数是区分「RNA 导出」与「蛋白导出」最稳的判据。
    is_protein = 0 < int(n_genes) <= 300
    # n_analytes 沿用「总列数 − 3 个键列」的老口径（只用来判断是不是蛋白，
    # 蛋白页自己用 classify_markers 算精确值）；n_genes 才是剔除对照后的基因数，
    # 用来推断 panel。
    n_an = int(n_genes) if n_analytes is None else int(n_analytes)
    rec: dict[str, Any] = {
        "sample_id": sample_id,
        "data_root": root,
        "kind": "protein" if is_protein else "rna",
        "n_analytes": n_an if is_protein else 0,
        "panel": infer_panel(int(n_genes), panel_hint),
        "has_expr": int(flags["exprmat"]),
        "has_metadata": int(flags["metadata"]),
        "has_positions": int(flags["fov_positions"]),
        "source": source,
        "chip_id": "",
        "genotype": "",
        # 扫描推不出实验分组（目录名里没有可靠的依据），只能由样本表或手工填
        "condition": "",
        "segmentation_mode": "",
        "segmentation_source": "",
        "note": "",
        "n_fov_samples": int((fov_samples or {}).get("n_samples") or 0),
        "fov_samples": json.dumps((fov_samples or {}), ensure_ascii=False)
                       if fov_samples and fov_samples.get("available") else "",
    }
    # 只在推断出结果时才写，避免用空值覆盖用户手工填写的元数据
    org = infer_organism(sample_id, upper)
    if org:
        rec["organism"] = org
    tissue = infer_tissue(sample_id)
    if tissue:
        rec["tissue"] = tissue
    rec["_files"] = files
    rec["_n_genes"] = int(n_genes)
    return rec


# ---- ZIP 上传 ---------------------------------------------------------------
# 解压上限：单个数据集目录通常是几百 MB 到几 GB；放太宽会把磁盘打满，
# 放太紧又拦掉正常的大 panel。做成常量方便日后调整。
ZIP_MAX_ENTRIES = 200_000
ZIP_MAX_UNCOMPRESSED = 80 * 1024 ** 3

# 打包工具顺手塞进去的垃圾，不该算进数据集
_ZIP_JUNK = ("__MACOSX", ".DS_Store", "Thumbs.db", ".git/")


def _zip_members(zf: zipfile.ZipFile) -> list[tuple[zipfile.ZipInfo, PurePosixPath]]:
    """挑出可用条目并做 zip-slip 校验。

    ZIP 里的路径是不可信输入：``../../`` 或绝对路径能让解压写到数据目录
    之外。这里逐个检查，宁可整包拒绝也不做「部分解压」。
    """
    out: list[tuple[zipfile.ZipInfo, PurePosixPath]] = []
    total = 0
    for info in zf.infolist():
        raw = info.filename.replace("\\", "/")
        if not raw or raw.endswith("/"):
            continue
        if any(j in raw for j in _ZIP_JUNK):
            continue
        p = PurePosixPath(raw)
        if p.is_absolute() or ".." in p.parts:
            raise ValueError(f"压缩包内含非法路径：{info.filename}")
        if ":" in p.parts[0]:  # Windows 盘符
            raise ValueError(f"压缩包内含绝对盘符路径：{info.filename}")
        total += max(0, int(info.file_size))
        if total > ZIP_MAX_UNCOMPRESSED:
            raise ValueError(
                f"解压后体积超过上限（{ZIP_MAX_UNCOMPRESSED / 1024 ** 3:.0f} GB），"
                "请只打包单个数据集的必要文件")
        out.append((info, p))
        if len(out) > ZIP_MAX_ENTRIES:
            raise ValueError("压缩包内文件数过多，请只打包单个数据集")
    if not out:
        raise ValueError("压缩包里没有可用的文件")
    return out


def import_zip(zip_path: Path, root: str = "", name: str = "",
               overwrite: bool = False) -> dict[str, Any]:
    """把数据集压缩包解到数据根目录下，并返回一条可直接注册的样本记录。

    解压规则：
      * 只认一层样本目录——压缩包里若只有一个顶层目录，就以它为准（这是
        「右键压缩文件夹」的默认结果）；文件散在根层时用 ``name`` 建目录。
      * 目标目录已存在时默认报错，除非显式 ``overwrite``，避免把已有数据集
        半覆盖成一堆混合文件。
    """
    if not zip_path.is_file():
        raise ValueError(f"压缩包不存在：{zip_path}")
    s = get_settings()
    root_path = Path(root).expanduser().resolve() if root else Path(data_root_str(s))
    root_path.mkdir(parents=True, exist_ok=True)

    try:
        zf = zipfile.ZipFile(zip_path)
    except zipfile.BadZipFile as exc:
        raise ValueError("不是有效的 ZIP 文件（损坏或用了 .rar/.7z 格式）") from exc

    def _sample_file(name: str) -> bool:
        low = name.lower()
        if any(h in low for h in ("exprmat", "proteinexpr", "fov_positions")):
            return True
        return "metadata" in low and (low.endswith(".csv") or low.endswith(".csv.gz"))

    with zf:
        members = _zip_members(zf)
        if any("proteinexpr" in p.name.lower() for _, p in members):
            raise ValueError(
                "压缩包里是空间蛋白导出（proteinExpr），不能作为 RNA 样本导入；"
                "请到「空间蛋白」页分析。")
        # 样本文件所在的那个目录就是根前缀。多包一层（project/run/flatFiles/sample）
        # 时自动去掉外层目录；同层的 README 等其它文件不会混进样本目录。
        roots = {tuple(p.parts[:-1]) for _, p in members if _sample_file(p.name)}
        if not roots:
            raise ValueError(
                "压缩包里没有 exprMat / metadata_file / fov_positions 文件；"
                "请确认压缩的是单个样本目录")
        if len(roots) > 1:
            shown = sorted("/".join(r) or "（根目录）" for r in roots)[:4]
            raise ValueError(
                "压缩包里发现多个样本目录：" + "、".join(shown) +
                "；请每个压缩包只放一个样本（或只压缩一个样本目录）")
        root_parts = next(iter(roots))
        mapping = []
        for info, p in members:
            parts = p.parts
            if tuple(parts[:len(root_parts)]) != root_parts or len(parts) <= len(root_parts):
                continue
            mapping.append((info, Path(*parts[len(root_parts):])))
        if not mapping:
            raise ValueError("压缩包里的样本目录没有可用文件")
        strip = "/".join(root_parts)
        default_name = root_parts[-1] if root_parts else zip_path.stem
        sample_name = name or default_name

    sample_name = _safe_dirname(sample_name)
    dest = root_path / sample_name
    if dest.exists() and any(dest.iterdir()) and not overwrite:
        raise ValueError(f"数据目录已存在：{dest}。换个名字或勾选「覆盖同名目录」")
    dest.mkdir(parents=True, exist_ok=True)

    n_files = 0
    with zipfile.ZipFile(zip_path) as zf:
        for info, rel in mapping:
            target = dest / rel
            # 再核一次最终落点，防止造出 target 之外的路径
            if dest != target and dest not in target.parents:
                raise ValueError(f"非法解压路径：{info.filename}")
            target.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(info) as src, open(target, "wb") as dst:
                while True:
                    chunk = src.read(1024 * 1024)
                    if not chunk:
                        break
                    dst.write(chunk)
            n_files += 1

    rec = describe_folder(dest, str(root_path), source="upload")
    files = rec.pop("_files", [])
    n_genes = rec.pop("_n_genes", 0)
    return {"sample": rec, "path": str(dest), "n_files": n_files,
            "n_genes": n_genes, "files": files[:200],
            "stripped_top": strip}


def _safe_dirname(name: str) -> str:
    """把用户/文件名来的样本目录名限制成安全字符，避免路径穿越与非法名。"""
    base = (name or "").strip().replace("\\", "/").split("/")[-1]
    base = "".join(ch for ch in base
                   if ch.isalnum() or ch in ("-", "_", ".", " "))
    base = base.strip(" ._")
    if not base:
        raise ValueError("无法从文件名推断数据集名称，请显式指定 name")
    return base[:80]


def _looks_like_sample(files: list[str]) -> bool:
    """判断一个目录是不是 CosMx 样本目录。

    只看「文件名里有 metadata 这个词」会被 TileDB 的 ``__fragment_metadata.tdb``
    骗到——一个 run 目录下动辄几百个 ``__fragments/`` 子目录，扫出来就是几百个
    假样本。所以要求：要么有 exprMat/proteinExpr 的表达矩阵（真样本一定有），
    要么 metadata_file 与 fov_positions_file 同时存在。
    """
    low = [str(f).lower() for f in files]

    def _csv(f: str) -> bool:
        return f.endswith(".csv") or f.endswith(".csv.gz") or f.endswith(".gz")

    has_expr = any(("exprmat" in f or "proteinexpr" in f) and _csv(f) for f in low)
    has_meta = any("metadata_file" in f and _csv(f) for f in low)
    has_pos = any("fov_positions" in f for f in low)
    return has_expr or (has_meta and has_pos)


# 这些目录里放的是二进制存储/版本库，不是样本；进去只会白扫
_PRUNE_DIRS = ("tiledb", "__fragments", "__macosx", "node_modules", ".git")


def _prune(name: str) -> bool:
    low = name.lower()
    return low.startswith(".") or low.startswith("__") or any(
        k in low for k in _PRUNE_DIRS)


def _unique_sample_id(name: str, parent_name: str, seen: dict[str, int]) -> str:
    """同名样本目录散在不同父目录下时，用「父目录__名字」消歧。

    CosMx 的导出结构常是 ``<run>/flatFiles/<sample>/``：不同 run 下的样本
    目录可能同名。直接拿目录名当 sample_id 会让后一个覆盖前一个。
    """
    sid = name or "sample"
    if sid in seen:
        seen[sid] += 1
        sid = f"{parent_name}__{name}"
    else:
        seen[sid] = 1
    return sid


def _probe_expr_header(path: Path) -> tuple[int, int, float | None]:
    """读 exprMat 表头，返回（基因数, 总列数-3, 大写基因占比）。

    * 基因数用于推断 panel，必须剔除负对照/系统对照探针（Negative*/NegPrb*/
      SystemControl*），否则 1K panel 会被算成 1206 个基因；
    * 第二个返回值保留「总列数 − 3 个键列」的老口径，供蛋白判定沿用，
      免得同一份导出在 RNA 页与蛋白页得到两个不同的 analytes 数。
    读不了就返回 (0, 0, None)。
    """
    lf = path.name.lower()
    try:
        op = gzip.open if lf.endswith(".gz") else open
        with op(path, "rt", errors="replace") as h:
            cols = _split_header(h.readline())
    except Exception:  # noqa: BLE001 - 读不了就当没读到
        return 0, 0, None
    gene_cols = [c for c in cols if not any(
        c.startswith(p) for p in CONTROL_PREFIX)]
    # id 列数按实际表头数：不同版本导出是 2 列（fov, cell_ID）或 3 列
    # （fov, cell_ID, cell），写死 -3 会让基因数少 1。
    id_names = {"fov", "cell_id", "cellid", "cell", "cell_name", "cellname"}
    n_id = 0
    for c in gene_cols:
        if c.strip().lower() in id_names:
            n_id += 1
        else:
            break
    genes = gene_cols[n_id:]
    return max(0, len(genes)), max(0, len(cols) - 3), _upper_ratio(genes)


def _discover_local(root: Path, max_depth: int = 6) -> list[dict[str, Any]]:
    """递归找出 root 下的所有样本目录（含子目录、多级嵌套）。

    CosMx 的原始导出通常不是「数据根/样本」两层，而是
    ``<项目>/<run 名>/flatFiles/<样本>/`` 这种三四层结构。只扫一层目录时
    用户看到的永远是「扫描到 0 个样本」，所以这里逐层下钻，遇到一个
    看起来像样本的目录就停下（不再把它的子目录当新样本扫一遍）。
    """
    out: list[dict[str, Any]] = []
    seen: dict[str, int] = {}
    stack: list[tuple[Path, int]] = [(root, 0)]
    while stack:
        cur, depth = stack.pop()
        try:
            entries = sorted(cur.iterdir())
        except OSError:
            continue
        files = [e.name for e in entries if e.is_file()]
        if files and _looks_like_sample(files):
            out.append({
                "sample_id": _unique_sample_id(cur.name, cur.parent.name, seen),
                "dir": str(cur), "parent": str(cur.parent), "files": files,
            })
            continue
        if depth >= max_depth:
            continue
        dirs = [e for e in entries if e.is_dir() and not _prune(e.name)]
        for d in reversed(dirs):
            stack.append((d, depth + 1))
    out.sort(key=lambda r: r["dir"].lower())
    return out


def scan_folder(path: str, settings: Settings | None = None) -> dict[str, Any]:
    """Scan a data root for sample folders, including nested subdirectories.

    Args:
        path: Absolute path to the data root.
        settings: Optional settings.

    Returns:
        Dict with the scanned root and discovered sample records.

    Raises:
        RuntimeError: If remote credentials are missing.
    """
    s = settings or get_settings()
    a = _remote_config(s)
    # Explorer 的「复制为路径」会带双引号；粘贴进来也应当能扫描。
    path = str(path or "").strip().strip('"').strip("'")
    if not path:
        raise ValueError("path is required")

    if a.get("remote_mode"):
        pwd = __import__("os").environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
        if not pwd:
            raise RuntimeError("COSMX_SSH_PASSWORD not set")
        # 与本地分支同一规则：逐层下钻，命中的样本目录不再继续往里走。
        scan_py = """import os, json, sys, gzip, csv
root = sys.argv[1]
REQ = ('exprmat', 'metadata', 'fov_positions')
out, seen = [], {}
def uniq(name, parent, seen):
    sid = name or 'sample'
    if sid in seen:
        seen[sid] += 1
        sid = parent + '__' + name
    else:
        seen[sid] = 1
    return sid
for cur, dirs, files in os.walk(root):
    dirs[:] = sorted(d for d in dirs
                     if not (d.startswith('.') or d.startswith('__')
                             or 'tiledb' in d.lower() or 'node_modules' in d.lower()))
    rel = os.path.relpath(cur, root)
    depth = 0 if rel == '.' else rel.count(os.sep) + 1
    low = [f.lower() for f in files]
    has_expr = any('exprmat' in f or 'proteinexpr' in f for f in low)
    has_meta = any('metadata_file' in f for f in low)
    has_pos = any('fov_positions' in f for f in low)
    if has_expr or (has_meta and has_pos):
        if '_fov_subset.json' in files:
            dirs[:] = []
            continue
        rec = {'sample_id': uniq(os.path.basename(cur),
                                 os.path.basename(os.path.dirname(cur)), seen),
               'dir': cur, 'parent': os.path.dirname(cur),
               'files': sorted(files), 'n_genes': 0, 'upper_ratio': None}
        for f in sorted(files):
            lf = f.lower()
            if 'exprmat' in lf and (lf.endswith('.gz') or lf.endswith('.csv')):
                try:
                    op = gzip.open if lf.endswith('.gz') else open
                    with op(os.path.join(cur, f), 'rt', errors='replace') as h:
                        cols = [c.strip().strip('"').strip("'")
                                for c in h.readline().rstrip('\\r\\n').split(',')]
                        keep = [c for c in cols if not any(
                            c.startswith(p) for p in
                            ('Negative', 'NegPrb', 'SystemControl', 'SysCtrl', 'FalseCode'))]
                        n_id = 0
                        for c in keep:
                            if c.lower() in ('fov', 'cell_id', 'cellid', 'cell', 'cell_name'):
                                n_id += 1
                            else:
                                break
                        genes = keep[n_id:]
                        rec['n_genes'] = len(genes)
                        rec['n_analytes'] = max(0, len(cols) - 3)
                        names = [n for n in genes if n and n.replace('_', '').isalpha()]
                        if len(names) >= 50:
                            rec['upper_ratio'] = sum(1 for n in names if n == n.upper()) / len(names)
                except Exception:
                    pass
                break
        fovcands = [f for f in sorted(files) if 'fovindexing' in f.lower()
                    and (f.lower().endswith('.csv') or f.lower().endswith('.csv.gz'))]
        fovf = next((f for f in fovcands if 'manual' in f.lower()), fovcands[0] if fovcands else None)
        if fovf:
            try:
                op = gzip.open if fovf.lower().endswith('.gz') else open
                with op(os.path.join(cur, fovf), 'rt', encoding='utf-8-sig', errors='replace', newline='') as fh:
                    rdr = csv.DictReader(fh)
                    if rdr.fieldnames:
                        fmap = {str(c).strip().lstrip('\ufeff').lower(): str(c).strip().lstrip('\ufeff') for c in rdr.fieldnames}
                        fovc = next((fmap[k] for k in fmap if k == 'fov'), None)
                        posc = next((fmap[k] for k in fmap if k in ('sample position', 'sample_position', 'position')), None)
                        ffpec = next((fmap[k] for k in fmap if k in ('ffpe id','ffpe_id','ffpe','patient id','patient_id','patient')), None)
                        genoc = next((fmap[k] for k in fmap if k in ('genotype','condition','group')), None)
                        samplec = next((fmap[k] for k in fmap if k in ('sample_id','sample','sampleid','sample_name','sample name','subject','subject_id','donor','donor_id')), None)
                        if fovc and (posc or ffpec or genoc or samplec):
                            groups, nf = {}, 0
                            for row in rdr:
                                fov = str(row.get(fovc) or '').strip()
                                if not fov:
                                    continue
                                nf += 1
                                pos = str(row.get(posc) or '').strip() if posc else ''
                                ffpe = str(row.get(ffpec) or '').strip() if ffpec else ''
                                geno = str(row.get(genoc) or '').strip() if genoc else ''
                                explicit = str(row.get(samplec) or '').strip() if samplec else ''
                                if explicit:
                                    sid = explicit
                                else:
                                    parts = [x for x in (ffpe, pos) if x]
                                    if parts:
                                        sid = ':'.join(parts)
                                    elif geno:
                                        sid = geno
                                    else:
                                        continue
                                g = groups.setdefault(sid, {'sample_id': sid, 'ffpe_id': ffpe,
                                                            'sample_position': pos, 'genotype': geno, 'n_fov': 0})
                                g['n_fov'] += 1
                            if groups:
                                rec['fov_probe'] = {'n_samples': len(groups),
                                                    'samples': list(groups.values()),
                                                    'n_fov': nf, 'available': True}
            except Exception:
                pass
        out.append(rec)
        dirs[:] = []          # 样本目录不再下钻
    elif depth >= 6:
        dirs[:] = []
print(json.dumps(out))
"""
        import base64
        encoded = base64.b64encode(scan_py.encode("utf-8")).decode("ascii")
        cmd = (a.get("python", "python3") +
               " -c \"import base64;exec(base64.b64decode('" + encoded + "'))\" " +
               json.dumps(path))
        c = paramiko.SSHClient()
        c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
        c.connect(a.get("ssh_host"), username=a.get("ssh_user"), password=pwd,
                  timeout=30, look_for_keys=False, allow_agent=False)
        try:
            _, out, err = c.exec_command(cmd, timeout=120)
            raw = out.read().decode("utf-8", "replace")
            if not raw.strip():
                raise RuntimeError(err.read().decode("utf-8", "replace")[:500] or "empty scan")
            discovered = json.loads(raw.strip().splitlines()[-1])
        finally:
            c.close()
        samples = [record_from_listing(str(d.get("sample_id") or ""),
                                       d.get("files") or [],
                                       int(d.get("n_genes") or 0),
                                       d.get("upper_ratio"),
                                       str(d.get("parent") or path),
                                       n_analytes=d.get("n_analytes"),
                                       fov_samples=d.get("fov_probe"))
                   for d in discovered]
        return {"root": path, "n_found": len(samples), "samples": samples}

    root = Path(path)
    if not root.is_dir():
        raise ValueError(f"directory not found: {path}")
    discovered = _discover_local(root)
    samples = [describe_folder(Path(d["dir"]), d["parent"]) for d in discovered]
    return {"root": path, "n_found": len(samples), "samples": samples}


def infer_panel(n_genes: int, hint: str = "") -> str:
    """Infer the panel name, preferring the vendor's own metadata field.

    Args:
        n_genes: Number of gene columns found in the exprMat header.
        hint: Free text from the metadata ``Panel`` column, when present.

    CosMx panels are commonly 1K, 6K or whole-transcriptome (WTA). A hint from
    the vendor metadata is more trustworthy than a column count (a 6K panel can
    be exported with only the detected subset), so it wins when it names a
    known panel; unknown text falls back to counting genes.
    """
    low = (hint or "").lower()
    if low:
        if "whole transcriptome" in low or "wta" in low:
            return "WTA"
        if "6k" in low or "6000" in low:
            return "6K"
        if ("1k" in low or "1000" in low
                or "universal cell characterization" in low):
            return "1K"
        if "plex" in low:
            return "100-plex"
    if n_genes >= 18000:
        return "WTA"
    if n_genes >= 5000:
        return "6K"
    if n_genes >= 900:
        return "1K"
    return f"custom({n_genes})" if n_genes else ""


def parse_sample_sheet(text: str) -> list[dict[str, Any]]:
    """Parse a CSV sample sheet into normalized metadata rows.

    Column names are matched case-insensitively against SHEET_ALIASES. The
    sample id column is required; everything else is optional.

    Args:
        text: CSV content.

    Returns:
        List of normalized sample dicts.

    Raises:
        ValueError: If no recognizable sample id column exists.
    """
    # Excel 导出的 UTF-8 样本表（含中文 tissue/organism）常带 BOM，不去掉会让
    # 第一列名变成 "\ufeffsample_id" 而报「缺少 sample_id 列」。
    text = (text or "").lstrip("\ufeff")
    first = next((ln for ln in text.splitlines() if ln.strip()), "")
    delim = ","
    if "," not in first:
        if ";" in first:
            delim = ";"
        elif "\t" in first:
            delim = "\t"
    reader = csv.DictReader(io.StringIO(text), delimiter=delim)
    if not reader.fieldnames:
        raise ValueError("empty sample sheet")
    cols = {c.strip().lstrip("\ufeff").lower(): c for c in reader.fieldnames}
    id_col = next((cols[a] for a in SHEET_ALIASES["sample_id"] if a in cols), None)
    if not id_col:
        raise ValueError("sample sheet must contain a sample_id/folder column")

    out = []
    for row in reader:
        rec: dict[str, Any] = {"sample_id": str(row[id_col]).strip()}
        if not rec["sample_id"]:
            continue
        for field, aliases in SHEET_ALIASES.items():
            if field == "sample_id":
                continue
            src = next((cols[a] for a in aliases if a in cols), None)
            if src:
                rec[field] = str(row[src] or "").strip()
        out.append(rec)
    return out


def seed_from_yaml(repo: SqliteRepo, settings: Settings | None = None) -> int:
    """One-time import of the legacy sources.yaml registry into SQLite."""
    s = settings or get_settings()
    from cosmx_platform.services.samples import load_samples
    reg = load_samples(s.config_dir / "sources.yaml")
    if not reg or repo.all_samples():
        return 0
    for k, v in reg.items():
        repo.upsert_sample({
            "sample_id": k, "chip_id": v.chip_id, "tissue": v.tissue,
            "organism": v.organism, "segmentation_mode": v.segmentation_mode,
            "segmentation_source": v.segmentation_source, "source": "legacy",
        })
    return len(reg)


def _sync_sources_yaml(repo, settings: Settings | None = None) -> None:
    """Mirror SQLite registry to sources.yaml for remote analysis scripts.

    The Web layer owns SQLite, but analysis scripts run on a remote host where
    only the shared code/config directory is visible. This one-way export keeps
    chip/sample metadata available to those scripts.
    """
    s = settings or get_settings()
    rows = repo.all_samples()
    if not rows:
        return
    samples = {}
    for r in rows:
        d = {"sample_id": r["sample_id"], "chip_id": r["chip_id"],
             "tissue": r["tissue"], "organism": r["organism"],
             "genotype": r.get("genotype", "")}
        if r.get("condition"):
            d["condition"] = r["condition"]
        if r.get("panel"):
            d["panel"] = r["panel"]
        if r.get("segmentation_mode"):
            d["segmentation"] = {"mode": r["segmentation_mode"],
                                 "source": r.get("segmentation_source", "")}
        samples[r["sample_id"]] = d
    out = s.config_dir / "sources.yaml"
    lines = ["# AUTO-SYNCED from SQLite sample registry. Edit via the UI.", "samples:"]
    for k, v in samples.items():
        lines.append(f"  {k}:")
        for a, b in v.items():
            lines.append(f"    {a}: {json.dumps(b, ensure_ascii=False)}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")

"""Parse uploaded sample tables (Excel .xlsx or text CSV) into normalized CSV.

The browser cannot reliably decode ``.xlsx``; this module turns the first
relevant worksheet into UTF-8 CSV text (standard library only, so it works in
the trimmed release runtime without openpyxl/pandas).

* Column order is irrelevant: headers are matched by name aliases.
* Leading title/blank rows are skipped when a likely header row is found
  (a row containing a FOV/视野 column and/or a sample-identity column).
* When a workbook has several sheets, the sheet whose header looks most like a
  FOV sample table is used (falling back to the first non-empty sheet).
"""
from __future__ import annotations

import csv
import io
import posixpath
import zipfile
import xml.etree.ElementTree as ET
from typing import Any

MAX_ROWS = 200_000


def _local(tag: str) -> str:
    return str(tag).rsplit("}", 1)[-1]


def _text_of(el: ET.Element) -> str:
    return "".join(t.text or "" for t in el.iter() if _local(t.tag) == "t")


def _col_index(ref: str) -> int:
    """Convert an Excel cell reference (e.g. ``AB12``) to a 0-based column."""
    n = 0
    for ch in str(ref or ""):
        if ch.isalpha():
            n = n * 26 + (ord(ch.upper()) - 64)
        else:
            break
    return max(0, n - 1)


def _fmt_number(raw: str) -> str:
    try:
        f = float(raw)
    except (TypeError, ValueError):
        return str(raw or "")
    if f.is_integer() and abs(f) < 1e15:
        return str(int(f))
    return format(f, ".15g")


def _read_sheet(zf: zipfile.ZipFile, target: str, shared: list[str]) -> list[list[str]]:
    raw = zf.read(target)
    root = ET.fromstring(raw)
    rows: list[list[str]] = []
    for row in root.iter():
        if _local(row.tag) != "row":
            continue
        cells: dict[int, str] = {}
        nxt = 0
        for c in row:
            if _local(c.tag) != "c":
                continue
            ref = c.attrib.get("r", "")
            idx = _col_index(ref) if ref else nxt
            nxt = idx + 1
            typ = c.attrib.get("t", "")
            val_raw = ""
            inline = ""
            for ch in c:
                lt = _local(ch.tag)
                if lt == "v":
                    val_raw = ch.text or ""
                elif lt == "is":
                    inline = _text_of(ch)
            if typ == "s":
                try:
                    val = shared[int(val_raw)]
                except (ValueError, IndexError):
                    val = ""
            elif typ == "inlineStr":
                val = inline
            elif typ == "b":
                val = "TRUE" if val_raw == "1" else ("FALSE" if val_raw == "0" else "")
            elif typ in ("str", "e"):
                val = val_raw
            else:
                val = _fmt_number(val_raw) if val_raw != "" else ""
            cells[idx] = str(val).strip()
        if any(str(v).strip() for v in cells.values()):
            width = max(cells) + 1
            rows.append([cells.get(i, "") for i in range(width)])
            if len(rows) > MAX_ROWS:
                raise ValueError(f"表格行数超过 {MAX_ROWS} 行上限，请拆分后上传")
    # trim trailing empty cells per row for a compact CSV
    out: list[list[str]] = []
    for r in rows:
        while r and r[-1] == "":
            r.pop()
        if r:
            out.append(r)
    return out


def _parse_xlsx_sheets(data: bytes) -> list[tuple[str, list[list[str]]]]:
    try:
        zf = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile as exc:
        raise ValueError("不是有效的 .xlsx Excel 文件（无法解压）；请确认格式或另存为 .xlsx/.csv") from exc
    with zf:
        names = set(zf.namelist())
        if "xl/workbook.xml" not in names:
            raise ValueError("Excel 文件缺少 xl/workbook.xml，不是有效的 .xlsx")
        shared: list[str] = []
        if "xl/sharedStrings.xml" in names:
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            shared = [_text_of(si) for si in sroot if _local(si.tag) == "si"]
        rel_map: dict[str, str] = {}
        rels_name = "xl/_rels/workbook.xml.rels"
        if rels_name in names:
            rroot = ET.fromstring(zf.read(rels_name))
            for rel in rroot:
                if _local(rel.tag) == "Relationship":
                    rel_map[rel.attrib.get("Id", "")] = rel.attrib.get("Target", "")
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        sheets: list[tuple[str, str]] = []
        for sh in wb.iter():
            if _local(sh.tag) != "sheet":
                continue
            name = sh.attrib.get("name", "Sheet")
            rid = ""
            for k, v in sh.attrib.items():
                if _local(k) == "id":
                    rid = v
                    break
            target = rel_map.get(rid, "")
            if not target:
                continue
            target = target.replace("\\", "/").lstrip("/")
            if not target.startswith("xl/"):
                target = posixpath.normpath(posixpath.join("xl", target))
            if target not in names:
                continue
            sheets.append((name, target))
        if not sheets:
            raise ValueError("Excel 中没有可读取的工作表")
        out: list[tuple[str, list[list[str]]]] = []
        for name, target in sheets:
            out.append((name, _read_sheet(zf, target, shared)))
        return out


def _header_score(row: list[str]) -> tuple[int, bool, bool]:
    from cosmx_platform.services.fov_split import (FOV_COL_ALIASES,
                                                    IDENTITY_COL_ALIASES,
                                                    _norm_header)
    vals = [_norm_header(x) for x in row if str(x).strip()]
    has_fov = any(x in FOV_COL_ALIASES for x in vals)
    has_id = any(x in IDENTITY_COL_ALIASES for x in vals)
    if not (has_fov or has_id):
        return 0, False, False
    score = (4 if (has_fov and has_id) else (2 if has_fov else 1))
    # more recognizable header cells -> more likely the real header row
    score += sum(1 for x in vals if x in FOV_COL_ALIASES or x in IDENTITY_COL_ALIASES)
    return score, has_fov, has_id


def _find_header(rows: list[list[str]]) -> tuple[int, int]:
    """Return (header_row_index, score); fall back to the first non-empty row."""
    best_i, best_score = 0, -1
    for i, r in enumerate(rows[:30]):
        if not any(str(x).strip() for x in r):
            continue
        sc, _fov, _id = _header_score(r)
        if sc > best_score:
            best_i, best_score = i, sc
        if best_score >= 6:
            break
    return best_i, max(best_score, 0)


def _rows_to_csv(rows: list[list[str]]) -> str:
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    for r in rows:
        w.writerow([str(x) if x is not None else "" for x in r])
    return buf.getvalue()


def _parse_xlsx(data: bytes) -> dict[str, Any]:
    sheets = _parse_xlsx_sheets(data)
    best: tuple[str, list[list[str]], int, int, list[str]] | None = None
    for name, rows in sheets:
        if not rows:
            continue
        hi, score = _find_header(rows)
        candidate = (name, rows, hi, score, [])
        if best is None:
            best = candidate
            continue
        # prefer more recognizable header, then more data rows
        if (score, len(rows)) > (best[3], len(best[1])):
            best = candidate
    if best is None:
        raise ValueError("Excel 里没有非空工作表")
    name, rows, hi, _score, _ = best
    header = rows[hi]
    body = [r for r in rows[hi + 1:] if any(str(x).strip() for x in r)]
    out_rows = [header] + body
    return {
        "ok": True,
        "format": "xlsx",
        "sheet": name,
        "sheets": [n for n, r in sheets if any(r)],
        "header_row": hi + 1,
        "n_rows": len(body),
        "n_cols": max((len(r) for r in out_rows), default=0),
        "columns": [c for c in header if str(c).strip()],
        "csv": _rows_to_csv(out_rows),
    }


def _decode_text(data: bytes) -> str:
    if data[:3] == b"\xef\xbb\xbf":
        return data[3:].decode("utf-8", "replace")
    for enc in ("utf-8", "gb18030"):
        try:
            return data.decode(enc)
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", "replace")


def _parse_text(data: bytes) -> dict[str, Any]:
    text = _decode_text(data).replace("\r\n", "\n").replace("\r", "\n")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        raise ValueError("文件内容为空")
    first = next(ln for ln in lines if ln.strip())
    delim = "," if "," in first else ("\t" if "\t" in first else (";" if ";" in first else ","))
    rows = [r for r in csv.reader(io.StringIO(text), delimiter=delim) if any(str(x).strip() for x in r)]
    if not rows:
        raise ValueError("文件内容为空")
    hi, _score = _find_header(rows)
    header = rows[hi]
    body = rows[hi + 1:]
    return {
        "ok": True,
        "format": "text",
        "sheet": "",
        "sheets": [],
        "header_row": hi + 1,
        "n_rows": len(body),
        "n_cols": max((len(r) for r in rows), default=0),
        "columns": [c for c in header if str(c).strip()],
        "csv": _rows_to_csv([header] + body),
    }


def parse_sheet_upload(filename: str, data: bytes) -> dict[str, Any]:
    """Parse an uploaded table file into UTF-8 CSV text.

    Supports ``.xlsx`` / ``.xlsm`` (zip-based Excel) and plain-text CSV/TSV.
    Legacy binary ``.xls`` is rejected with actionable guidance.
    """
    name = str(filename or "").lower()
    ext = name.rsplit(".", 1)[-1] if "." in name else ""
    if not data:
        raise ValueError("上传文件为空")
    if data[:8] == b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1" or ext == "xls":
        raise ValueError("检测到旧版 .xls 二进制 Excel：请在 Excel/WPS 中另存为 .xlsx 或 CSV 后再上传")
    if ext in ("xlsx", "xlsm") or (data[:2] == b"PK" and ext not in ("csv", "tsv", "txt")):
        return _parse_xlsx(data)
    if ext in ("csv", "tsv", "txt", ""):
        return _parse_text(data)
    raise ValueError(f"不支持的文件类型 .{ext}：请上传 .xlsx 或 .csv 样本表")

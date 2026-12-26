"""Excel / text sample sheet parsing (stdlib xlsx reader) and header aliases."""
from __future__ import annotations

import io
import zipfile
from xml.sax.saxutils import escape

import pytest
from fastapi.testclient import TestClient

from cosmx_platform.main import app
from cosmx_platform.services import fov_split
from cosmx_platform.services.sheet_parse import parse_sheet_upload


def _col(i: int) -> str:
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def make_xlsx(sheets: list[tuple[str, list[list[str]]]]) -> bytes:
    """Build a minimal .xlsx (inline strings) without openpyxl."""
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        sheet_tags = []
        rels = []
        for i, (name, rows) in enumerate(sheets, 1):
            sheet_tags.append(f'<sheet name="{escape(name)}" sheetId="{i}" r:id="rId{i}"/>')
            rels.append(
                f'<Relationship Id="rId{i}" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
                f'Target="worksheets/sheet{i}.xml"/>')
            row_xml = []
            for r_i, row in enumerate(rows, 1):
                cells = []
                for c_i, val in enumerate(row):
                    if val is None or str(val) == "":
                        continue
                    ref = f"{_col(c_i)}{r_i}"
                    cells.append(
                        f'<c r="{ref}" t="inlineStr"><is><t>{escape(str(val))}</t></is></c>')
                if cells:
                    row_xml.append(f'<row r="{r_i}">{"".join(cells)}</row>')
            z.writestr(f"xl/worksheets/sheet{i}.xml",
                       f'<worksheet xmlns="{ns}"><sheetData>{"".join(row_xml)}</sheetData></worksheet>')
        z.writestr("xl/workbook.xml",
                   f'<workbook xmlns="{ns}" xmlns:r="{rel}"><sheets>{"".join(sheet_tags)}</sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels",
                   f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">{"".join(rels)}</Relationships>')
        z.writestr("[Content_Types].xml", "<Types/>")
    return buf.getvalue()


def test_parse_xlsx_picks_fov_sheet_and_header_row():
    data = make_xlsx([
        ("说明", [["这是一个说明页", ""], ["备注", "任意"]]),
        ("FOV表", [
            ["样本导出信息", "", ""],
            ["Tissue", "Sample Name", "FOV"],
            ["colon", "Tumor+A (1)", "1"],
            ["colon", "Tumor+A (1)", "2"],
            ["colon", "Tumor B/2", "3"],
        ]),
    ])
    out = parse_sheet_upload("任意名字.xlsx", data)
    assert out["ok"] is True and out["format"] == "xlsx"
    assert out["sheet"] == "FOV表" and out["header_row"] == 2
    assert out["n_rows"] == 3
    assert out["columns"] == ["Tissue", "Sample Name", "FOV"]
    assert out["csv"].splitlines()[0] == "Tissue,Sample Name,FOV"
    assert out["csv"].splitlines()[1] == "colon,Tumor+A (1),1"
    # 解析出的 CSV 与 Excel 无关，直接走同一套 FOV 映射识别（列顺序任意）
    assert fov_split.sheet_kind(out["csv"]) == "fov_map"


def test_parse_xlsx_number_cells_and_blank_sheet():
    data = make_xlsx([("Sheet1", [["FOV", "sample_id"], [1, "A"], [2, "A"]])])
    out = parse_sheet_upload("t.xlsx", data)
    assert out["csv"].splitlines() == ["FOV,sample_id", "1,A", "2,A"]


def test_parse_sheet_upload_rejects_legacy_xls():
    with pytest.raises(ValueError, match="旧版 .xls"):
        parse_sheet_upload("legacy.xls", b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1" + b"0" * 100)
    with pytest.raises(ValueError, match="不支持"):
        parse_sheet_upload("x.pdf", b"%PDF-1.4")


def test_parse_sheet_upload_api_returns_editable_csv():
    data = make_xlsx([("FOV", [["FOV", "样本名称"], [1, "A+B (1)"], [2, "A+B (1)"]])])
    c = TestClient(app)
    r = c.post("/api/v1/datasets/sheet/parse?filename=" + "fov.xlsx", content=data,
               headers={"Content-Type": "application/octet-stream"})
    assert r.status_code == 200, r.text
    out = r.json()
    assert out["ok"] is True and out["sheet"] == "FOV"
    assert out["csv"].splitlines()[0] == "FOV,样本名称"
    assert fov_split.sheet_kind(out["csv"]) == "fov_map"
    # 旧版 xls 通过接口返回可读 400
    r2 = c.post("/api/v1/datasets/sheet/parse?filename=old.xls",
                content=b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1" + b"0" * 50,
                headers={"Content-Type": "application/octet-stream"})
    assert r2.status_code == 400 and "旧版 .xls" in r2.text


def test_reordered_and_chinese_headers_are_detected_independently():
    text = "tissue,视野编号,试验名称,样本名称\ncolon,1,HET,甲+A（1）\ncolon,2,HET,甲+A（1）\n"
    assert fov_split.sheet_kind(text) == "fov_map"
    # 只有 FOV 列没有身份列：不是 FOV 映射
    assert fov_split.sheet_kind("tissue,视野编号\ncolon,1\n") == "sample_sheet"

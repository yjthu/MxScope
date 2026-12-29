"""Frontend FOV-sheet detection and parent checkbox select-all logic (run with node)."""
from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

HTML = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
        / "static" / "app.html").read_text(encoding="utf-8")
NODE = shutil.which("node")


def _extract_function(name: str) -> str:
    """Extract a top-level JS function body from app.html (brace-balanced)."""
    start = HTML.index(f"function {name}(")
    i = HTML.index("{", start)
    depth = 0
    for j in range(i, len(HTML)):
        if HTML[j] == "{":
            depth += 1
        elif HTML[j] == "}":
            depth -= 1
            if depth == 0:
                return HTML[start:j + 1]
    raise AssertionError(f"unterminated function {name}")


def _run_js(code: str) -> str:
    if not NODE:
        pytest.skip("node not installed")
    p = subprocess.run([NODE, "-e", code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p.stdout.strip()


def test_sheet_looks_like_fov_map_handles_real_headers():
    code = (
        _extract_function("_normSheetHeader") + "\n"
        + _extract_function("sheetLooksLikeFovMap") + "\n"
        + "const cases=["
        + json.dumps("FOV,Sample ID\n1,A\n2,B\n") + ","
        + json.dumps("FOV,Sample_ID\n1,A\n") + ","
        + json.dumps("fov;donor\n1,A\n") + ","
        + json.dumps("视野,样本名称\n1,样本A\n") + ","
        + json.dumps("FOV\tSample Position\tFFPE ID\tGenotype\n1\t1\tP1\tHET\n") + ","
        + json.dumps("\ufeffFOV,sample\n1,A\n") + ","
        + json.dumps("sample_id,tissue,condition\ns1,colon,ctrl\n") + ","
        + json.dumps("FOV\n1\n2\n")
        + "];console.log(JSON.stringify(cases.map(sheetLooksLikeFovMap)));"
    )
    assert _run_js(code) == "[true,true,true,true,true,true,false,false]"


def test_parent_checkbox_toggle_children_logic():
    # Minimal stubs for the DOM/global state used by toggleChildren().
    stub = """
let datasets=[], selected=new Set(), splitExpanded=new Set(), reviseFrom=false;
let loads=0;
function loadDatasets(){ loads++; }
const T=(zh,en)=>zh||en;
const toast=(m)=>console.log('TOAST:'+m);
function toggle(id){ console.log('toggle:'+id); }
"""
    code = (
        stub
        + _extract_function("toggleChildren") + "\n"
        + """
datasets=[
 {id:'p1', split_children:['a','b'], available:true},
 {id:'a', parent_sample_id:'p1', available:true},
 {id:'b', parent_sample_id:'p1', available:true},
 {id:'p2', split_children:['c'], available:true},
 {id:'c', parent_sample_id:'p2', available:true},
];
toggleChildren('p1');
console.log('after1:'+JSON.stringify([...selected].sort())+':'+splitExpanded.has('p1'));
toggleChildren('p1');
console.log('after2:'+JSON.stringify([...selected].sort()));
selected.add('a');
toggleChildren('p1');   // partial -> select all
console.log('after3:'+JSON.stringify([...selected].sort())+':'+loads);
selected.delete('c');
toggleChildren('p2');
console.log('after4:'+JSON.stringify([...selected].sort()));
"""
    )
    out = _run_js(code).splitlines()
    assert out[0] == 'after1:["a","b"]:true'
    assert out[1] == 'after2:[]'
    assert out[2] == 'after3:["a","b"]:3'
    assert out[3] == 'after4:["a","b","c"]'
    # frontend wiring present
    assert "toggleChildren('${d.id}')" in HTML
    assert 'data-ind="' in HTML and "indeterminate=true" in HTML


def test_upload_triggers_format_check_before_split():
    """上传 FOV 表后立即调用形式检查接口；不符合要求禁用确认拆分。"""
    assert "/datasets/fov-map/validate" in HTML
    assert 'id="sheetCheckMsg"' in HTML and 'id="protFovCheck"' in HTML
    # 文件载入完成后立即检查（RNA 与蛋白两条路径）
    assert "runSheetCheck({alert:true})" in HTML
    assert "runProtFovCheck({alert:true})" in HTML
    # 无效格式时按钮禁用，并且 importSheet/protFovImport 会拦截
    assert "btn.disabled=bad" in HTML
    assert "if(!chk||!chk.ok)" in HTML
    assert "_showSheetFormatAlert" in HTML
    assert "请重新上传" in HTML


def test_sheet_name_looks_fov_only_for_fov_like_names():
    stub = "let sheetFileName='';\nconst T=(zh,en)=>zh||en;\n"
    code = (
        stub
        + _extract_function("_sheetNameLooksFov") + "\n"
        + """
const cases=['fov_map.csv','FOVindexing_manual.csv','视野样本表.xlsx','样本信息表.csv','metadata.csv','samples.csv','sample_info.xlsx'];
console.log(JSON.stringify(cases.map(n=>{sheetFileName=n;return _sheetNameLooksFov();})));
"""
    )
    assert _run_js(code) == "[true,true,true,true,false,false,false]"


def test_upload_triggers_format_check_before_split():
    """上传 FOV 表后立即调用形式检查接口；不符合要求禁用确认拆分。"""
    assert "/datasets/fov-map/validate" in HTML
    assert 'id="sheetCheckMsg"' in HTML and 'id="protFovCheck"' in HTML
    # 文件载入完成后立即检查（RNA 与蛋白两条路径）
    assert "runSheetCheck({alert:true})" in HTML
    assert "runProtFovCheck({alert:true})" in HTML
    # 无效格式时按钮禁用，并且 importSheet/protFovImport 会拦截
    assert "btn.disabled=bad" in HTML
    assert "if(!chk||!chk.ok)" in HTML
    assert "_showSheetFormatAlert" in HTML
    assert "请重新上传" in HTML


def test_sheet_name_looks_fov_only_for_fov_like_names():
    stub = "let sheetFileName='';\nconst T=(zh,en)=>zh||en;\n"
    code = (
        stub
        + _extract_function("_sheetNameLooksFov") + "\n"
        + """
const cases=['fov_map.csv','FOVindexing_manual.csv','视野样本表.xlsx','样本信息表.csv','metadata.csv','samples.csv','sample_info.xlsx'];
console.log(JSON.stringify(cases.map(n=>{sheetFileName=n;return _sheetNameLooksFov();})));
"""
    )
    assert _run_js(code) == "[true,true,true,true,false,false,false]"

"""单页前端的静态体检：重复定义、死引用、词典重复。

`app.html` 是一个几千行的内联脚本 + 一大张词表，改起来全靠手，最容易出三类
不易察觉的问题：

* 同一个函数被贴了两份——后一份生效，前一份成了没人知道的死代码（改错那份
  会「改了没反应」）；
* `$('xxx')` / `getElementById('xxx')` 指到一个早就不存在的元素——取值恒为
  null，所在功能静默失败（蛋白上传的进度提示就是这么丢的）；
* `i18n.js` 里同一个中文 key 出现两次——对象字面量后者覆盖前者，翻译悄悄回退。

三类都是「不报错、但不工作」，只能靠静态检查兜住。
"""
from __future__ import annotations

import json
import re

import pytest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
APP_HTML = ROOT / "src" / "cosmx_platform" / "static" / "app.html"
I18N = ROOT / "src" / "cosmx_platform" / "static" / "i18n.js"

# 运行时才创建的元素：名字里有变量，静态查不到属正常
DYNAMIC_ID_PREFIXES = (
    "modState-", "modDesc-", "modMore-", "modRun-", "modRes-", "modPlot_",
    "jobHist-", "protMod-", "dlg", "rsHint-",
    # card.id = 'ctModelCard'，元素是运行时插进去的
    "ctModelCard",
)


def _inline_js() -> str:
    html = APP_HTML.read_text(encoding="utf-8")
    m = re.search(r"<script(?![^>]*\bsrc=)[^>]*>(.*?)</script>", html, re.S)
    assert m, "app.html 里找不到内联脚本"
    return m.group(1)


def test_no_duplicate_function_definitions() -> None:
    """同名 function 只能有一处：重复贴代码时后一份会静默生效。"""
    js = _inline_js()
    names = re.findall(r"\bfunction\s+([A-Za-z_$][\w$]*)\s*\(", js)
    dup = sorted(n for n, c in Counter(names).items() if c > 1)
    assert not dup, f"app.html 里有重复定义的函数：{dup}"


def test_dollar_references_resolve_to_an_element() -> None:
    """`$('id')` 指向的元素必须真的存在，否则功能会静默失效。"""
    html = APP_HTML.read_text(encoding="utf-8")
    ids = set(re.findall(r'\bid="([A-Za-z0-9_:.\-]+)"', html))
    refs = set(re.findall(r"\$\(\s*'([A-Za-z0-9_:.\-]+)'\s*\)", html))
    refs |= set(re.findall(r"getElementById\(\s*'([A-Za-z0-9_:.\-]+)'", html))
    dangling = sorted(
        r for r in refs
        if r not in ids and not any(r.startswith(p) for p in DYNAMIC_ID_PREFIXES)
    )
    assert not dangling, (
        "app.html 里引用了页面上不存在的元素 id（取值恒为 null）："
        f"{dangling}"
    )


def test_i18n_has_no_duplicate_keys() -> None:
    """词表是对象字面量：同一个 key 写两次，后者会覆盖前者，翻译悄悄回退。"""
    text = I18N.read_text(encoding="utf-8")
    body = text.split("window.I18N_EN", 1)[1]
    body = body.split("window.I18N_RULES", 1)[0]
    keys: list[str] = []
    for raw in re.findall(r'^\s*"((?:[^"\\]|\\.)*)"\s*:', body, re.M):
        try:
            keys.append(json.loads('"' + raw + '"'))
        except json.JSONDecodeError:
            keys.append(raw)
    dup = sorted(k for k, c in Counter(keys).items() if c > 1)
    assert not dup, f"i18n.js 里有重复 key（后者覆盖前者）：{[d[:40] for d in dup]}"


def test_scroll_spy_covers_every_work_section() -> None:
    """左侧菜单的滚动联动必须覆盖全部工作台段落。

    菜单高亮靠 ``SPY_SECTIONS`` 反推（滚动到哪段就亮哪项），而段落清单在
    ``WORK_SECTIONS`` 里单独维护。以后加一段只改其中一处，就会出现「滚到了
    这一段、菜单却亮着上一段」——不报错，但看着像没切过去。这里把两份清单
    对齐，顺便确认绑定函数在启动时被调用。
    """
    html = APP_HTML.read_text(encoding="utf-8")
    work = re.search(r"const WORK_SECTIONS=\{([^}]*)\}", html)
    spy = re.search(r"const SPY_SECTIONS=\[([\s\S]*?)\];", html)
    assert work and spy, "WORK_SECTIONS / SPY_SECTIONS 没找到，说明结构被改过了"

    work_keys = re.findall(r"(\w+):'fold\w+'", work.group(1))
    spy_keys = re.findall(r"\['(\w+)','fold\w+'\]", spy.group(1))
    assert work_keys == spy_keys, (
        "滚动联动的段落清单与工作台段落不一致："
        f"WORK_SECTIONS={work_keys} vs SPY_SECTIONS={spy_keys}"
    )
    assert "bindScrollSpy();" in html, "启动时没调用 bindScrollSpy()，滚动联动不会生效"
    # 点菜单后的平滑滚动期间要锁住 spy，否则高亮会先跳到中途的段落再回来
    assert "_spyLockUntil=Date.now()+" in html, "showView 里没有给 spy 加锁"


def test_inline_js_parses() -> None:
    """内联脚本必须能过 JS 语法检查。

    0.1.5 踩过一次：模板字符串里写了 ``'Empty = this run\\\\'s folder'``——
    JS 里 ``\\\\'`` 是「反斜杠 + 字符串结尾」，后面半句成了野代码，整个脚本
    解析失败。结果是**接口全部 200、页面永远停在「连接中」**，静态 id/函数检查
    一个都发现不了。这里直接用 node 做一次真解析。
    """
    import shutil
    import subprocess

    node = shutil.which("node")
    if not node:
        pytest.skip("本机没有 node，跳过 JS 语法检查")
    html = APP_HTML.read_text(encoding="utf-8")
    blocks = re.findall(r"<script(?:\s[^>]*)?>(.*?)</script>", html, re.S)
    assert blocks, "没有找到内联脚本"
    tmp_dir = ROOT / "tests" / "_jscheck"
    tmp_dir.mkdir(exist_ok=True)
    try:
        for i, body in enumerate(blocks):
            f = tmp_dir / f"block{i}.js"
            f.write_text(body, encoding="utf-8")
            r = subprocess.run([node, "--check", str(f)], capture_output=True, text=True)
            assert r.returncode == 0, f"第 {i} 个脚本块语法错误：\n{r.stderr[:800]}"
            f.unlink()
    finally:
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


def test_ui_chinese_needs_english() -> None:
    """HTML 里的中文必须能翻成英文，否则英文界面会冒出半句中文。

    这条靠 `scripts/check_ui_i18n.py` 判：翻译表里没有 key、又不是硬编码
    双语（class="zh" + class="en" 配对）的中文文本，一律算缺口。
    """
    import importlib.util

    sp = importlib.util.spec_from_file_location(
        "_ui_i18n", ROOT / "scripts" / "check_ui_i18n.py")
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    r = mod.findings()
    assert r["pair_missing"] == [], f"class=zh 缺英文配对: {r['pair_missing']}"
    assert r["gaps"] == [], (
        "以下中文没有英文对照（加进 i18n.js 的 I18N_EN，或写成 zh/en 双语节点）：\n"
        + "\n".join(r["gaps"][:20]))

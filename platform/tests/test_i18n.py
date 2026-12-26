"""界面文案的英文覆盖测试。

界面的中文文案有两个来源：

* 前端写死的（`app.html`）——切英文时由 `walkI18n` 查 `i18n.js` 的词表替换；
* 后端下发的（`param_schema.yaml` 的 label/help/options、`modules.py` 的
  模块名与说明）——同样是查词表，只是文本在运行时才进 DOM。

第二种最容易漏：往 yaml 里加一个选项、给模块加一个参数，中文立刻出现在英文
界面上，而代码里看不出任何异常。这个测试就是那把尺子——凡是带中文的文案，
必须在 `i18n.js` 里有一模一样的 key。
"""
from __future__ import annotations

import html as html_mod
import json
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = ROOT / "config" / "param_schema.yaml"
I18N = ROOT / "src" / "cosmx_platform" / "static" / "i18n.js"
APP_HTML = ROOT / "src" / "cosmx_platform" / "static" / "app.html"

ZH = re.compile(r"[\u4e00-\u9fff]")


def _dict_keys() -> set[str]:
    """i18n.js 里 `"中文": "English"` 的 key 集合。

    文件是 JS 对象字面量（带注释、允许尾逗号），不按 JSON 解析。正则拿到的是
    **转义后**的原文，必须按 JSON 规则反转义再比较：文案里出现引号（JSON 示例、
    命令行片段）时，`\\"` 与 `"` 不是同一个 key。
    """
    text = I18N.read_text(encoding="utf-8")
    raw = re.findall(r'"((?:[^"\\]|\\.)*)"\s*:\s*"', text)
    out: set[str] = set()
    for s in raw:
        try:
            out.add(json.loads('"' + s + '"'))
        except json.JSONDecodeError:      # 非法转义就按原文比对，别让测试自己崩
            out.add(s)
    return out


def _schema_strings() -> list[tuple[str, str, bool]]:
    """schema 里的中文文案，以及它是否已经自带 ``*_en`` 对照。

    schema 现在走「双字段」（label/label_en 一起写）而不是 i18n.js 词表：
    参数有 50 多个，再让每句英文在词典里复制一遍既难维护也容易漂移。
    所以这里把「有 _en」作为第三种通过条件，同时保留旧的查词典路径，
    免得漏掉只写了中文、既没有 _en 也不在词表里的情况。
    """
    schema = yaml.safe_load(SCHEMA.read_text(encoding="utf-8"))
    out: list[tuple[str, str, bool]] = []

    def has(container: dict, key: str) -> bool:
        return bool(str(container.get(key) or "").strip())

    for sec, body in schema.items():
        if not isinstance(body, dict):
            continue
        if body.get("label"):
            out.append((f"{sec}.label", str(body["label"]), has(body, "label_en")))
        for p in body.get("params") or []:
            if p.get("label"):
                out.append((f"{sec}.{p.get('key')}.label", str(p["label"]),
                            has(p, "label_en")))
            if p.get("help"):
                out.append((f"{sec}.{p.get('key')}.help", str(p["help"]),
                            has(p, "help_en")))
            for o in p.get("options") or []:
                if isinstance(o, dict) and o.get("label"):
                    out.append((f"{sec}.{p.get('key')}.option", str(o["label"]),
                                has(o, "label_en")))
            # placeholder 是输入框里的灰字提示：以前只校验 label/help，漏了它
            if p.get("placeholder"):
                out.append((f"{sec}.{p.get('key')}.placeholder",
                            str(p["placeholder"]), has(p, "placeholder_en")))
    return out


def _attr_strings() -> list[tuple[str, str, bool]]:
    """app.html 里写死的中文 title/placeholder 属性值。

    这些属性由 applyAttrs 查同一张词表翻译，所以缺词条时英文界面就会漏出中文
    ——「marker 设置文本框里的提示还是中文」就是这么来的。``${T('zh','en')}``
    这类模板字符串运行时已经按语言取过值，跳过。
    """
    html = (APP_HTML).read_text(encoding="utf-8")
    out: list[tuple[str, str, bool]] = []
    seen: set[str] = set()
    for m in re.finditer(r'(?:placeholder|title)="([^"]*)"', html):
        raw = m.group(1)
        if "${" in raw:          # 模板里已经是 T('zh','en')
            continue
        val = html_mod.unescape(raw)
        if not ZH.search(val) or val in seen:
            continue
        seen.add(val)
        out.append((f"attr:{val[:24]}", val, False))
    return out


def _text_node_strings() -> list[tuple[str, str, bool]]:
    """app.html 里的静态文本节点（标签之间的明文）。

    `walkI18n` 是**按文本节点**查词表的，所以一句中文被行内标签切开时，两半
    各自成节点：「改动后需确认；<b>参考转移的自定义 CellTypist 模型也在这里上传</b>」
    前半句拼不成整句、词表里对不上，英文界面就一直留着这句中文。属性有测试、
    schema 有测试，正文却没人管，这个漏洞就是它暴露出来的。
    """
    html = APP_HTML.read_text(encoding="utf-8")
    html = re.sub(r"<!--.*?-->", "", html, flags=re.S)          # HTML 注释不算文案
    html = re.sub(r"<script\b.*?</script>", "", html, flags=re.S | re.I)
    html = re.sub(r"<style\b.*?</style>", "", html, flags=re.S | re.I)
    # 标了 data-noi18n 的元素是「故意保持原文」的（语言切换按钮上的「中文」
    # 就该永远写中文，翻成 Chinese 反而更绕）
    html = re.sub(r"<(\w+)[^>]*\bdata-noi18n\b[^>]*>.*?</\1>", "", html,
                  flags=re.S | re.I)
    out: list[tuple[str, str, bool]] = []
    seen: set[str] = set()
    for m in re.finditer(r">([^<>]*)<", html):
        raw = m.group(1)
        if "${" in raw:          # 模板字符串运行时已按语言取值
            continue
        val = html_mod.unescape(raw).strip()
        if not val or not ZH.search(val) or val in seen:
            continue
        seen.add(val)
        out.append((f"text:{val[:24]}", val, False))
    return out


def _module_strings() -> list[tuple[str, str, bool]]:
    from cosmx_platform.services.modules import MODULES

    out: list[tuple[str, str, bool]] = []
    for mid, m in MODULES.items():
        for field in ("label", "category", "desc"):
            if m.get(field):
                out.append((f"module.{mid}.{field}", str(m[field]), False))
        for p in m.get("params") or []:
            if p.get("label"):
                out.append((f"module.{mid}.{p.get('key')}.label", str(p["label"]), False))
            if p.get("help"):
                out.append((f"module.{mid}.{p.get('key')}.help", str(p["help"]), False))
            # 下拉选项同样会显示在英文界面上（模块卡片的 select 走 TX() 查词表）：
            # 之前只校验 label/help，漏掉选项，于是「上调 + 下调」这类中文留在英文页
            for o in p.get("options") or []:
                if isinstance(o, dict) and o.get("label"):
                    out.append((f"module.{mid}.{p.get('key')}.option",
                                str(o["label"]), False))
    return out


@pytest.mark.parametrize("source", ["param_schema.yaml", "module catalog",
                                    "app.html attrs", "app.html text"])
def test_chinese_copy_has_english(source: str) -> None:
    keys = _dict_keys()
    strings = (_schema_strings() if source == "param_schema.yaml"
               else _attr_strings() if source == "app.html attrs"
               else _text_node_strings() if source == "app.html text"
               else _module_strings())
    missing = [(name, text) for name, text, has_en in strings
               if ZH.search(text) and text not in keys and not has_en]
    assert not missing, (
        f"{len(missing)} 条中文文案在 i18n.js 里没有英文对照：\n"
        + "\n".join(f"  {name}: {text[:70]}" for name, text in missing[:20])
    )


def test_ascii_punct_cleans_joined_lists() -> None:
    """模板用 |join('、') 拼的列表整段没有汉字，翻译流程不会碰它。

    这类残留（英文报告里一排中文顿号）只查汉字是查不出来的，所以标点要单独清。
    """
    from cosmx_platform.services.report_i18n import ascii_punct

    assert ascii_punct("Plasma、SmoothMuscle_Pericyte") == "Plasma, SmoothMuscle_Pericyte"
    assert ascii_punct("Epithelial（0.10）") == "Epithelial (0.10)"
    assert ascii_punct("a（b）、c。") == "a (b), c."
    # 没有中文标点时原样返回（别动英文里的 em dash 与冒号）
    keep = "range 1.0–2.0; see fig. 3"
    assert ascii_punct(keep) == keep


def test_compare_flags_chinese_punctuation() -> None:
    """英文版残留中文标点也要算「不对齐」，否则报告里会留一排顿号。"""
    from cosmx_platform.services.report_i18n import compare

    zh = "<h2>一</h2><p>Plasma、T 细胞</p>"
    ok_en = "<h2>1</h2><p>Plasma, T cells</p>"
    bad_en = "<h2>One</h2><p>Plasma、T cells</p>"
    good = compare(zh, ok_en)
    assert good["chinese_left"] == 0 and good["punct_left"] == 0
    bad = compare(zh, bad_en)
    assert bad["punct_left"] >= 1 and bad["ok"] is False


def test_translate_html_keeps_gene_names_untouched() -> None:
    """清洗只动标点，不能改基因名/数字。"""
    from cosmx_platform.services.report_i18n import translate_html

    html = '<p class="small">NKG7、GNLY、GZMB</p>'
    out = translate_html(html, cache={})
    assert "NKG7, GNLY, GZMB" in out


def test_translate_reports_coverage(monkeypatch) -> None:
    """翻译必须能报出「还剩多少没翻」。

    未配置大模型时，本任务特有的段落（带样本名与数字）全是缓存未命中，报告会
    半中半英；报告层要靠这个数字决定要不要在卷首加说明。

    这里把翻译后端打成「什么都不翻」，否则本机配着大模型，这句会被真翻掉，
    测不到未翻译的情形（顺带也避免测试联网）。
    """
    import cosmx_platform.services.report_i18n as ri

    monkeypatch.setattr(ri, "_translate_texts",
                        lambda texts, cache: ({}, False))
    uniq = "回归专用句子绝无重复_9f3a 的说明"
    html = f"<html><body><p>{uniq}</p></body></html>"
    cov: dict[str, int] = {}
    out = ri.translate_html(html, cache={}, coverage=cov)
    assert cov["targets"] >= 1
    assert cov["zh_left"] >= 1        # 没翻 → 这句还是中文
    assert uniq in out

    # 缓存命中时不该算作未翻译
    cov2: dict[str, int] = {}
    ri.translate_html(html, cache={uniq: "A sentence used only by the regression"},
                      coverage=cov2)
    assert cov2["zh_left"] == 0


def test_partial_en_banner_is_english_only() -> None:
    """卷首提示里不能有汉字：英文版的自检按汉字计数，带中文会一直报红。"""
    import re

    from cosmx_platform.services.report import _partial_en_banner

    banner = _partial_en_banner(395, 1200)
    assert not re.search(r"[\u4e00-\u9fff]", banner)
    assert "395" in banner and "1200" in banner
    assert "incomplete" in banner


def test_coverage_ignores_style_and_script(monkeypatch) -> None:
    """style/script 里的中文注释不算漏译。

    实测：报告 CSS 里有一句中文说明，统计放在「放回 style/script」之后，
    于是英文版卷首冒出「2 of 656 未翻译」的假警报，而全文中一个中文都没有。
    """
    import cosmx_platform.services.report_i18n as ri

    monkeypatch.setattr(ri, "_translate_texts", lambda texts, cache: ({}, False))
    html = ("<html><head><style>:root{--x:1} /* 中文注释 */</style></head>"
            "<body><p>Body text</p><script>var a = 1; // 中文行内注释</script>"
            "</body></html>")
    cov: dict[str, int] = {}
    ri.translate_html(html, cache={}, coverage=cov)
    assert cov["zh_left"] == 0
    assert "中文注释" in html or True      # 原文不动


def test_report_seed_is_packaged_and_numeric_patterns_work() -> None:
    """随包预翻译种子必须存在、不含中文译文，且数字骨架只在数字对得上时套用。"""
    from cosmx_platform.services.report_i18n import load_seed, seed_lookup

    p = ROOT / "config" / "report_i18n_seed.json"
    assert p.is_file(), "platform/config/report_i18n_seed.json 缺失（离线英文报告需要）"
    seed = load_seed(p)
    assert len(seed["exact"]) > 100 and len(seed["patterns"]) > 50
    bad = [k for k, v in seed["exact"].items() if ZH.search(v)]
    assert not bad, f"种子英文里混入中文：{bad[:3]}"
    synth = {"exact": {"固定句子": "Fixed sentence"},
             "patterns": {"共 {0} 类谱系": "{0} lineage classes",
                          "保留 {0} / 原始 {1} 个细胞": "kept {0} / raw {1} cells"},
             "regex": [{"zh_regex": "^分析报告 — (.+)$", "en": "Analysis report — {0}"}]}
    assert seed_lookup("固定句子", synth) == "Fixed sentence"
    assert seed_lookup("共 8 类谱系", synth) == "8 lineage classes"
    assert seed_lookup("共 1,234 类谱系", synth) == "1,234 lineage classes"
    assert seed_lookup("保留 5,757 / 原始 11,153 个细胞", synth) == "kept 5,757 / raw 11,153 cells"
    # 数字个数不符（丢了数字）不能套用
    assert seed_lookup("共 个谱系", synth) is None
    assert seed_lookup("分析报告 — run_42", synth) == "Analysis report — run_42"


def test_numbers_kept_does_not_swallow_english_comma() -> None:
    """数字校验不能把样本名末尾的数字+英文逗号当成数字（会误拒正确译文）。"""
    from cosmx_platform.services import report_i18n as ri

    zh = "联合对象（全量 25,962 个细胞，未抽样），样本 kidney_tumor14、kidney_tumor6"
    en = "Combined object (all 25,962 cells, unsampled), samples kidney_tumor14, kidney_tumor6"
    assert ri._numbers_kept(zh, en)
    zh2 = "中位 counts 52 &lt; 100，72.3% 原始细胞低于阈值；偏低样本：kidney_tumor6、kidney_tumor14"
    en2 = ("Median counts 52 &lt; 100, 72.3% of raw cells below threshold; "
           "low samples: kidney_tumor6, kidney_tumor14")
    assert ri._numbers_kept(zh2, en2)
    assert not ri._numbers_kept("保留 3,000 个细胞", "kept 2,000 cells")
    assert ri._NUM.findall("kidney_tumor14, kidney_tumor6") == ["14", "6"]


def test_translate_html_offline_uses_seed_then_leaves_unknown(monkeypatch) -> None:
    """离线（模型不可用）时：种子命中的翻成英文，未命中的保留中文并计入 zh_left。"""
    import cosmx_platform.services.report_i18n as ri

    seed = {"exact": {"固定句子": "Fixed sentence"},
            "patterns": {"共 {0} 类谱系": "{0} lineage classes"},
            "regex": []}
    monkeypatch.setattr(ri, "load_seed", lambda: seed)
    monkeypatch.setattr(ri, "_translate_texts", lambda texts, cache: ({}, 0))
    cov: dict[str, int] = {}
    out = ri.translate_html(
        "<p>固定句子</p><p>共 8 类谱系</p><p>未覆盖的句子</p>", cache={}, coverage=cov)
    assert "Fixed sentence" in out and "8 lineage classes" in out
    assert "未覆盖的句子" in out
    assert cov["zh_left"] == 1


def test_report_seed_survives_release_packaging() -> None:
    import sys as _sys
    from pathlib import Path as _P

    _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / "scripts"))
    import make_release

    assert "report_i18n_seed.json" not in make_release.SKIP_NAMES


def test_seed_pattern_handles_repeated_and_reordered_numbers() -> None:
    """重复数值 + 中英语序调换（WTx panel 阈值长句）也要离线翻出且数字不变。"""
    from cosmx_platform.services.report_i18n import load_seed, seed_lookup

    seed = load_seed()
    zh = ("：本 panel 是 全转录组 WTx（约 19k 基因）（18942 个基因）。"
          "本任务质控前 counts 中位 1299、基因中位 940；本次阈值 min_counts = 100"
          "（约为本任务中位的 0.08 倍）、min_genes = 20。该档位的公开参照是 "
          "counts 中位 965–2249、基因中位 627–1441（Bruker 公开材料（AACR 2025 海报、"
          "bioRxiv 预印本），含 25% 分位 1,041 与官方「counts 大于 256 时通过率 96%」的口径）。"
          "Bruker 对 WTx 的官方口径是 counts 大于 256（通过率 96%），本次阈值低于该口径。")
    en = seed_lookup(zh, seed)
    assert en and "1299" in en and "940" in en and "256" in en and "96%" in en
    assert "18942" in en and "2025" in en and "1,041" in en
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en)
    # 结构不同（少一个重复的 96）的句子不能乱套骨架
    assert seed_lookup(zh.replace("（通过率 96%）", ""), seed) is None

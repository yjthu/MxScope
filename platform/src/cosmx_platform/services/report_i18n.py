"""报告英文化：按整句翻译，结果落盘缓存。

为什么不做逐词替换

报告里大量中文嵌在 Jinja 表达式中间（``共 {{ n }} 条``、``{{ ns.n }}. 概览``），
渲染后句子被数字切开。逐词替换只能命中碎片，英文语序会乱，还会出现
「Overview 3 条，see chapter」这种半中半英。

为什么必须缓存

报告要可复现：同一份中文必须永远译成同一份英文。若每次都重新请求模型，
重出报告会悄悄改掉措辞，读者无从判断「这段话变了」到底是因为数据变了还是
因为翻译变了。缓存以中文原文为键落在 ``config/report_i18n_cache.json``，
可以人工改——觉得某句译得不好，直接改缓存里的值即可，不必碰模板。

失败时的行为

模型没配置、网络不通、返回格式不对：保留中文原文并打印提示，不阻断出报告。
一份中文报告总比一份生成失败的报告有用。
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

# 一次请求翻译多少句。报告里句子长短差很大（标签 10 字、说明 200 字），
# 批次给太大时模型输出会被 max_tokens 截断 → 整批 JSON 解析失败 → 这批全丢。
CHUNK = 12

ZH = re.compile(r"[\u4e00-\u9fff]")
# 文本节点：> 与 < 之间。
# 只用 [^<] 而不是 [^<>]：HTML 里文本中的 `>` 合法但不转义也常见（模板写成
# 「>1 表示…」），按 [^<>] 匹配会在 `>` 处断开 → 整句不进翻译队列，英文版
# 就留下一句中文（实测负对照那一段就是这么漏的）。`<` 才是标签的起点。
TEXT_NODE = re.compile(r">([^<]+)<")
# 需要一起翻译的属性（不含 class/style 这类机器值）
ATTRS = ("title", "alt", "aria-label")

_SYSTEM = (
    "You are a precise scientific translator working on reports for CosMx spatial "
    "transcriptomics analysis. Translate each Chinese string into natural, concise "
    "technical English.\n"
    "Rules:\n"
    "1. Preserve every number, percentage, unit, gene symbol, sample id, tool name and "
    "file path exactly as given; do not add or drop digits.\n"
    "2. Keep the author's caution intact: hedges like 'do not read this as' or "
    "'cannot be used as inference' must remain hedges, not become assertions.\n"
    "3. Do not translate content inside backticks or <code> tags.\n"
    "4. Keep each string about as long as the original.\n"
    "5. Reply with a JSON object mapping the input key to the translation, nothing else."
)


def _cache_path() -> Path:
    from cosmx_platform.config import get_settings

    return get_settings().config_dir / "report_i18n_cache.json"


def load_cache() -> dict[str, str]:
    p = _cache_path()
    if not p.exists():
        return {}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        return {str(k): str(v) for k, v in data.items() if isinstance(v, str)}
    except (OSError, ValueError):
        return {}


def save_cache(cache: dict[str, str]) -> None:
    p = _cache_path()
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(cache, ensure_ascii=False, indent=1, sort_keys=True),
                     encoding="utf-8")
    except OSError:
        pass


SEED_NAME = "report_i18n_seed.json"
# 数值 token：千分位只接受规范的 `,ddd` 分组，不能把英文句子里的
# 「kidney_tumor14, ...」误吞成 "14,"（会导致数字校验误拒正确译文）。
_NUM = re.compile(r"\d+(?:,\d{3})*(?:\.\d+)?")


def _seed_path() -> Path:
    from cosmx_platform.config import get_settings

    return get_settings().config_dir / SEED_NAME


def load_seed(path: Path | None = None) -> dict[str, Any]:
    """随包分发的预翻译种子（离线英文报告用）。文件不存在时返回空结构与旧行为一致。"""
    p = path or _seed_path()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            return {"exact": {}, "patterns": {}, "regex": []}
        return {
            "exact": dict(data.get("exact") or {}),
            "patterns": dict(data.get("patterns") or {}),
            "regex": list(data.get("regex") or []),
        }
    except (OSError, ValueError):
        return {"exact": {}, "patterns": {}, "regex": []}


_AREA_RE = re.compile(r"^(Area/counts 异常 FOV 占比 )([\d.]+)%（中位 ([\d.]+)，最高 ([\d.]+)）$")
_AMB_RE = re.compile(r"^(双谱系歧义异常 FOV 占比 )([\d.]+)%（中位 ([\d.]+)，最高 ([\d.]+)）$")


def _special_translate(text: str) -> str | None:
    """几条由结构化数据拼接、数字极多而难以用通用模式翻译的长句：按结构翻译。"""
    m = _AREA_RE.match(text)
    if m:
        return (f"Area/counts ratio abnormal in {m.group(2)}% of FOVs "
                f"(median {m.group(3)}, max {m.group(4)})")
    m = _AMB_RE.match(text)
    if m:
        return (f"Two-lineage marker ambiguity abnormal in {m.group(2)}% of FOVs "
                f"(median {m.group(3)}, max {m.group(4)})")
    if "参与判定的谱系可用 marker：" not in text:
        return None
    lead = ""
    body = text
    if body.startswith("："):
        lead, body = ": ", body[1:]
    body = body.rstrip("。;； ")
    out_parts: list[str] = []
    # 按分句切：各分句以已知前缀开头
    seg_marker = "参与判定的谱系可用 marker："
    seg_short = "因此判不出来的："
    seg_excl = "按冻结白名单排除（不是数据问题）："
    work = body
    if work.startswith(seg_marker):
        rest = work[len(seg_marker):]
        nxt = min([i for i in (rest.find("；" + seg_short), rest.find("；" + seg_excl)) if i >= 0] or [len(rest)])
        items = rest[:nxt].split("、")
        out_parts.append("Markers usable for adjudication: " + ", ".join(items))
        work = rest[nxt:].lstrip("；")
    if work.startswith(seg_short):
        rest = work[len(seg_short):]
        nxt = rest.find("；" + seg_excl)
        if nxt >= 0:
            head, work = rest[:nxt], rest[nxt + 1:]
        else:
            head, work = rest, ""
        def _split_top(t: str) -> list[str]:
            out, buf, depth = [], [], 0
            for ch in t:
                if ch in "（(": depth += 1
                elif ch in "）)": depth = max(0, depth - 1)
                if ch == "；" and depth == 0:
                    out.append("".join(buf)); buf = []
                    continue
                buf.append(ch)
            if buf: out.append("".join(buf))
            return out
        short_out = []
        for ent in _split_top(head):
            # 形如 Name（panel 内 5 个，仅 1 个达可检出水平；另缺 CD79B、BANK1）
            mm = re.match(r"^(.+?)（(.+)）$", ent)
            if not mm:
                short_out.append(ent)
                continue
            name, why = mm.group(1), mm.group(2)
            bits = []
            for w in why.split("；"):
                mw = re.match(r"^panel 内只有 (\d+) 个$", w)
                if mw:
                    bits.append(f"only {mw.group(1)} on the panel"); continue
                mw = re.match(r"^panel 内 (\d+) 个，仅 (\d+) 个达可检出水平$", w)
                if mw:
                    bits.append(f"{mw.group(1)} on the panel, only {mw.group(2)} detectable"); continue
                mw = re.match(r"^另缺 (.+)$", w)
                if mw:
                    bits.append("also missing " + mw.group(1).replace("、", ", ")); continue
                bits.append(w)
            short_out.append(f"{name} ({'; '.join(bits)})")
        out_parts.append("therefore unresolved: " + "; ".join(short_out))
    if work.startswith(seg_excl) or (not work and seg_excl in body):
        pass
    if work.startswith("按冻结白名单排除（不是数据问题）："):
        rest = work[len(seg_excl):]
        out_parts.append("Excluded by the frozen whitelist (not a data issue): "
                         + rest.replace("、", ", "))
    elif work:
        out_parts.append(work)
    return lead + "; ".join(out_parts) + ("." if out_parts else "")


def seed_lookup(text: str, seed: dict[str, Any]) -> str | None:
    """先查静态整句，再查「数字骨架」：把数值按顺序换成 {0},{1}… 后匹配。

    数字只按顺序回填，且回填后必须通过 ``_numbers_kept``（数字一个不能少/不能改写
    数字），否则返回 None 交由在线翻译或保留中文——宁可漏译不可错译数值。
    """
    if not seed or not text:
        return None
    en = (seed.get("exact") or {}).get(text)
    if isinstance(en, str) and en and not ZH.search(en):
        return en
    # 相同数值共用一个占位符（按首次出现编号）：句子里重复出现同一个数
    # （如 96% / 256 counts 各出现两次）或英文顺序与中文不同时也能正确匹配；
    # 回填时同一个数值必须仍相同，结构（各数值出现位置）不符则骨架键对不上、不会误套。
    index: dict[str, int] = {}

    def _ph(m: re.Match[str]) -> str:
        v = m.group(0)
        if v not in index:
            index[v] = len(index)
        return "{%d}" % index[v]
    skel = _NUM.sub(_ph, text)
    en_pat = (seed.get("patterns") or {}).get(skel) if index else None
    if isinstance(en_pat, str) and en_pat:
        out = en_pat
        for v, i in index.items():
            out = out.replace("{%d}" % i, v)
        if not re.search(r"\{\d+\}", out) and not ZH.search(out) \
                and _numbers_kept(text, out):
            return out
    for rule in seed.get("regex") or []:
        try:
            m = re.match(str(rule.get("zh_regex") or ""), text)
        except re.error:
            continue
        if not m:
            continue
        out = str(rule.get("en") or "")
        for i, g in enumerate(m.groups()):
            out = out.replace("{%d}" % i, g or "")
        if out and not ZH.search(out):
            return out
    out = _special_translate(text)
    if out and not ZH.search(out):
        return out
    return None


def _numbers_kept(zh: str, en: str) -> bool:
    """数字不能丢也不能改：报告里的数值是结论本身。"""
    a = sorted(_NUM.findall(zh))
    b = sorted(_NUM.findall(en))
    if not a:
        return True
    return all(x in b for x in a)


def _ask_llm(items: list[str]) -> dict[str, str]:
    """一次请求翻一批，返回 {中文: 英文}。失败返回空字典，由调用方决定怎么办。"""
    from cosmx_platform.services.llm import LLMError, chat, message_text

    payload = {str(i + 1): s for i, s in enumerate(items)}
    msgs = [
        {"role": "system", "content": _SYSTEM},
        {"role": "user", "content": json.dumps(payload, ensure_ascii=False)},
    ]
    # 输出长度大致跟着输入走；给太少会截断成非法 JSON，整批白跑
    budget = max(1500, min(8000, 140 * len(items) + sum(len(s) for s in items)))
    try:
        resp = chat(msgs, max_tokens=budget)
        text = (message_text(resp) or "").strip()
    except LLMError as exc:
        print(f"[report-i18n] 翻译失败，保留中文：{exc}", flush=True)
        return {}
    if not text:
        return {}
    # 模型有时会包一层 ```json
    text = re.sub(r"^```(?:json)?|```$", "", text, flags=re.M).strip()
    try:
        got = json.loads(text)
    except ValueError:
        print(f"[report-i18n] 模型返回的不是完整 JSON（{len(text)} 字符），本批重试",
              flush=True)
        return {}
    out: dict[str, str] = {}
    for k, v in (got or {}).items():
        try:
            idx = int(str(k)) - 1
        except ValueError:
            continue
        if 0 <= idx < len(items) and isinstance(v, str) and v.strip():
            out[items[idx]] = v.strip()
    return out


def _ask_one(text: str) -> dict[str, str]:
    """单条时改要纯文本：长句子塞进 JSON 字符串里很容易被转义/截断搞坏。"""
    from cosmx_platform.services.llm import LLMError, chat, message_text

    msgs = [
        {"role": "system", "content": _SYSTEM.replace(
            "Reply with a JSON object mapping the input key to the translation, nothing else.",
            "Reply with the English translation only, no JSON, no quotes, no commentary.")},
        {"role": "user", "content": text},
    ]
    try:
        resp = chat(msgs, max_tokens=max(1200, min(4000, 4 * len(text) + 400)))
        out = (message_text(resp) or "").strip()
    except LLMError:
        return {}
    out = re.sub(r"^```(?:json|text)?|```$", "", out, flags=re.M).strip()
    if not out or ZH.search(out):
        return {}
    return {text: out}


def _ask_split(items: list[str], depth: int = 0) -> dict[str, str]:
    """整批失败就二分重试：一句长句子撑爆预算，不该连带整批一起丢。"""
    if len(items) == 1:
        return _ask_one(items[0])
    got = _ask_llm(items)
    if got or depth >= 5:
        return got
    mid = len(items) // 2
    merged = _ask_split(items[:mid], depth + 1)
    merged.update(_ask_split(items[mid:], depth + 1))
    return merged


def _translate_texts(texts: list[str], cache: dict[str, str]) -> tuple[dict[str, str], int]:
    """把一批中文翻译好（先查缓存），返回 ({中文: 英文}, 本次真正请求的条数)。"""
    todo = [t for t in dict.fromkeys(texts) if t not in cache]
    asked = len(todo)
    for i in range(0, len(todo), CHUNK):
        batch = todo[i:i + CHUNK]
        got = _ask_split(batch)
        for zh, en in got.items():
            if _numbers_kept(zh, en):
                cache[zh] = en
            else:
                print(f"[report-i18n] 译文数字与原文不符，保留中文：{zh[:40]}", flush=True)
        # 每批落盘：中途失败时已经翻好的部分不必重来
        if got:
            save_cache(cache)
    return cache, asked


def translate_html(html: str, cache: dict[str, str] | None = None,
                   coverage: dict[str, int] | None = None) -> str:
    """把渲染好的中文报告转成英文；译不到的句子保留中文。

    只处理文本节点与 title/alt/aria-label，不碰标签、属性名与 style/script。

    传入 ``coverage`` 时把覆盖率写进去（``targets`` 待译条数、``zh_left`` 仍为
    中文的文本节点数）。未配置大模型时磁盘缓存只覆盖历史出现过的句子，本任务
    特有的段落（带样本名、数字的）全部落空——报告会因此变成「半中半英」，
    调用方需要据此给读者一句说明，而不是让人以为整份都翻了。
    """
    cache = load_cache() if cache is None else cache
    seed = load_seed()
    # style / script 里没有中文，但先挖掉可以少走一遍正则，也避免误改 JS 字符串
    guards: list[str] = []

    def _guard(m: re.Match[str]) -> str:
        guards.append(m.group(0))
        return f"\x00GUARD{len(guards) - 1}\x00"

    masked = re.sub(r"<(style|script)\b.*?</\1>", _guard, html, flags=re.S)

    nodes = TEXT_NODE.findall(masked)
    attr_hits: list[str] = []
    for a in ATTRS:
        attr_hits += re.findall(rf'{a}="([^"<>]+)"', masked)
    # 缓存键统一用 strip 后的文本：渲染出来的节点常带缩进/换行，
    # 若写入用原文、查询用 strip，所有带空格的节点都会静默漏译
    targets = [n.strip() for n in nodes if ZH.search(n)]
    targets += [a.strip() for a in attr_hits if ZH.search(a)]
    targets = [t for t in targets if t]

    # 没有中文节点也要往下走：整段只有基因名的列表（NKG7、GNLY）没有汉字，
    # 但它的顿号仍要清成英文逗号。早退会漏掉这一类。
    out = masked
    resolved: dict[str, str] = {}
    if targets:
        need_llm: list[str] = []
        for t in targets:
            if t in cache:
                continue
            hit = seed_lookup(t, seed)
            if hit:
                resolved[t] = hit
            else:
                need_llm.append(t)
        if need_llm:
            _, asked = _translate_texts(need_llm, cache)
            if asked:
                save_cache(cache)

        def _sub_node(m: re.Match[str]) -> str:
            raw = m.group(1)
            key = raw.strip()
            en = cache.get(key) or resolved.get(key)
            if not en:
                return m.group(0)
            # 保留原缩进/换行，避免把排版打乱
            left = raw[: len(raw) - len(raw.lstrip())]
            right = raw[len(raw.rstrip()):]
            return f">{left}{ascii_punct(en)}{right}<"

        out = TEXT_NODE.sub(_sub_node, masked)

        def _sub_attr(m: re.Match[str], _a: str = "") -> str:
            key = m.group(1)
            en = cache.get(key) or resolved.get(key)
            return f'{_a}="{ascii_punct(en)}"' if en else m.group(0)

        for a in ATTRS:
            out = re.sub(rf'{a}="([^"<>]+)"',
                         lambda m, _a=a: _sub_attr(m, _a), out)

    # 纯符号节点：基因名/类型名用 `|join('、')` 拼出来时整段没有汉字，
    # 翻译流程不会碰它（没有中文可翻），中文顿号就留在了英文报告里。
    # 这里只清「不含汉字」的节点，含汉字的交给上面的翻译。
    def _punct_only(m: re.Match[str]) -> str:
        raw = m.group(1)
        if ZH.search(raw) or not any(p in raw for p in _PUNCT):
            return m.group(0)
        left = raw[: len(raw) - len(raw.lstrip())]
        right = raw[len(raw.rstrip()):]
        return f">{left}{ascii_punct(raw.strip())}{right}<"

    out = TEXT_NODE.sub(_punct_only, out)

    # 中文不排空格，英文要。两类紧贴都在这里补：
    #   1) 「<strong>X</strong>（Y）」→「</strong>(Y)」：后括号紧贴粗体；
    #   2) 「</strong>This panel」→ 句末标点或字母紧贴标签。
    out = re.sub(r"</(strong|em|b|i|code)>([(\[A-Za-z0-9])",
                 lambda m: f"</{m.group(1)}> {m.group(2)}", out)
    out = re.sub(r"(?<=[A-Za-z0-9)\.])(<(?:strong|em|b|i|code)>)", r" \1", out)
    # 标点紧接标签也要留空格：中文「…UTC；<strong>它与…」译成 `UTC;<strong>it…`
    # 后，去掉标签就成了「UTC;it」，读起来像拼错。
    out = re.sub(r"([,;:])(<(?:strong|em|b|i|code)>)", r"\1 \2", out)

    # 统计必须在**放回 style/script 之前**做：这两块里常有中文注释（CSS 的说明、
    # JS 的中文提示），它们本来就不该翻译；放回后再数会把它们当成漏译，
    # 卷首就会冒出「2 of 656 未翻译」这种假警报（实测演示任务正是这样）。
    if coverage is not None:
        coverage["targets"] = len(targets)
        coverage["zh_left"] = sum(1 for n in TEXT_NODE.findall(out) if ZH.search(n))

    for i, block in enumerate(guards):
        out = out.replace(f"\x00GUARD{i}\x00", block)
    return out


# 中文标点 → 英文标点。译文里常见的残留：模板用 `|join('、')` 拼出来的顿号、
# 全角括号包住的数值、句末的全角句号。这些不是「翻错」，是翻译器只翻正文、
# 不动拼接符——但它们留在英文报告里格外扎眼，统一在输出前清掉。
_PUNCT = {
    "、": ", ", "，": ", ", "；": "; ", "：": ": ", "。": ". ",
    "（": " (", "）": ") ", "「": "“", "」": "”", "——": "—",
}


def ascii_punct(text: str) -> str:
    """把译文里的中文标点换成英文写法，并收掉替换产生的多余空格。"""
    if not text:
        return text
    # 不能只看「有没有中文标点」就短路：机翻出来的英文句子可能一个中文标点都没有，
    # 却仍然缺空格（"UTC;it does not match"），那条规则就永远走不到。
    out = text
    for zh, en in _PUNCT.items():
        out = out.replace(zh, en)
    # "）" 后面常直接接中文（"…（0.10）和…"），换成 ") " 会多一个空格；
    # 只有紧邻标点/结尾时才收掉，避免把 "cell (1) and" 挤成 "cell (1)and"
    out = re.sub(r"\s+([,.;:])", r"\1", out)
    # 机翻常在英文标点后漏空格（"UTC;it does not match"）。只补「标点后紧跟字母」
    # 这一种，数字（1,000）与协议（http://）都不会命中。
    out = re.sub(r"([,;:])(?=[A-Za-z])", r"\1 ", out)
    out = re.sub(r"\(\s+", "(", out)
    out = re.sub(r"\s{2,}", " ", out)
    # 句末「）」→ ") " 会留下尾空格；模板那边的缩进/换行是另存的，rstrip 不会丢排版
    return out.rstrip()


def structure(html: str) -> dict[str, int]:
    """报告的骨架计数：章节、小节、图、表、小字说明。

    机翻只替换文本节点，不应该改变结构。中文版与英文版的结构计数必须相等，
    否则说明某一版是旧模板渲染的（缺新增章节），而不是翻译问题——这两种
    情况在读者眼里都是「英文版少了几节」，但处置完全不同。
    """
    return {
        "h2": len(re.findall(r"<h2", html)),
        "h3": len(re.findall(r"<h3", html)),
        "img": html.count('<img src="data:image'),
        "table": len(re.findall(r"<table", html)),
        "small": html.count('class="small"'),
        "figure": len(re.findall(r"<figure", html)),
    }


def compare(zh_html: str, en_html: str) -> dict[str, Any]:
    """中英文版的结构差异 + 英文版残留的中文与中文标点。空 diffs 表示对齐。"""
    a, b = structure(zh_html), structure(en_html)
    diffs = {k: [a[k], b[k]] for k in a if a[k] != b[k]}
    st = stats(en_html)
    return {"zh": a, "en": b, "diffs": diffs,
            "chinese_left": st["chinese_nodes"],
            "punct_left": st["punct_nodes"],
            "ok": not diffs and st["chinese_nodes"] == 0 and st["punct_nodes"] == 0}


def stats(html: str) -> dict[str, Any]:
    """还剩多少中文、多少中文标点（给测试与自检用）。

    中文标点单独算一路：基因名/类型名是 `|join('、')` 拼出来的，整段没有汉字，
    翻译流程根本不会碰它——只查汉字会漏掉「英文报告里一排中文顿号」。
    """
    body = re.sub(r"<(style|script)\b.*?</\1>", "", html, flags=re.S)
    left = [n.strip() for n in TEXT_NODE.findall(body) if ZH.search(n)]
    punct = [n.strip() for n in TEXT_NODE.findall(body)
             if not ZH.search(n) and any(p in n for p in _PUNCT)]
    return {"chinese_nodes": len(left), "examples": left[:5],
            "punct_nodes": len(punct), "punct_examples": punct[:5]}

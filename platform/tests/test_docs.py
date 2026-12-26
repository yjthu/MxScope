# -*- coding: utf-8 -*-
"""随包文档的一致性：上手指南不能落后于软件。

为什么值得一条测试：指南是客户拿到软件后**唯一会读的东西**，而它最容易被忘掉。
0.3.17–0.3.24 之间的改动几乎都改变了读者要做的判断（空间邻域改为默认开启、
报告新增「panel 与阈值是否匹配」「未定类的原因」「事后补跑」标记），但指南一直
停在 2026-12-11 的版本，客户按指南操作会对不上界面与报告。

这类问题不会报错，只能靠静态检查兜住：底部的构建号必须等于 ``VERSION``，
且几条「读者必须知道」的事实在正文里要有交代。
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
GUIDE = ROOT / "platform" / "快速上手指南.md"


@pytest.fixture(scope="module")
def guide_text() -> str:
    return GUIDE.read_text(encoding="utf-8")


def test_guide_build_number_matches_version(guide_text: str) -> None:
    """底部写的构建号必须是当前版本，否则说明改完功能没回头改指南。"""
    version = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
    assert f"构建 {version}" in guide_text, (
        f"指南底部应写「构建 {version}」。改了版本号就把这一行一起更新，"
        "并重跑 _internal/build_quickguide.py 生成 PDF/DOCX")


@pytest.mark.parametrize("phrase, why", [
    ("空间邻域", "它自 0.3.20 起默认开启，读者需要知道不用自己去找开关"),
    ("panel 与阈值是否匹配", "报告第 2 章新增的段落，读者看到要能对上"),
    ("未定类", "1K panel 上很常见，指南必须解释它不等于分析失败"),
    ("事后补跑", "章节标题旁的标记，不解释会被当成本次结论"),
])
def test_guide_explains_user_facing_changes(guide_text: str, phrase: str,
                                            why: str) -> None:
    assert phrase in guide_text, f"指南缺少「{phrase}」的说明：{why}"


def test_guide_generated_files_are_newer_than_source() -> None:
    """PDF/DOCX 是从 md 生成的；md 改完忘了重新生成，客户拿到的是旧版指南。"""
    md = GUIDE.stat().st_mtime
    for name in ("快速上手指南.pdf", "快速上手指南.docx"):
        p = GUIDE.parent / name
        if not p.is_file():
            pytest.skip(f"{name} 未生成（只在打包机上有）")
        assert p.stat().st_mtime >= md - 2, (
            f"{name} 比源文件旧：改完 md 要重跑 _internal/build_quickguide.py")


GUIDE_EN = ROOT / "platform" / "Quick_Start_Guide_en.md"


@pytest.fixture(scope="module")
def guide_en_text() -> str:
    return GUIDE_EN.read_text(encoding="utf-8")


def test_english_guide_build_number_matches_version(guide_en_text: str) -> None:
    version = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
    assert f"build {version}" in guide_en_text, (
        "the English guide footer should state the current build number")


@pytest.mark.parametrize("phrase, why", [
    ("spatial neighbourhood", "on by default since 0.3.20; readers must not hunt for a switch"),
    ("Whether the panel and thresholds match", "chapter 2 section added for user interpretation"),
    ("Unassigned", "common on 1K panels; the guide must explain it is not a failure"),
    ("Post-hoc rerun", "chapter marker that would otherwise be read as part of this run"),
])
def test_english_guide_covers_user_facing_changes(guide_en_text: str, phrase: str,
                                                   why: str) -> None:
    assert phrase in guide_en_text, f"English guide lacks {phrase!r}: {why}"


def test_english_guide_is_english_and_in_sync() -> None:
    """English guide has no Chinese characters and its generated files are fresh."""
    text = GUIDE_EN.read_text(encoding="utf-8")
    assert not re.search(r"[\u4e00-\u9fff]", text), "English guide contains Chinese characters"
    # The English guide ships English-interface screenshots, not the Chinese UI captures.
    for img in ("images/ui_overview_en.png", "images/ui_runs_en.png", "images/ui_results_en.png"):
        assert img in text, f"English guide should use {img}"
        assert (ROOT / "platform" / img).is_file(), f"missing screenshot {img}"
    assert "images/ui_overview.png" not in text
    md = GUIDE_EN.stat().st_mtime
    for name in ("Quick_Start_Guide_en.pdf", "Quick_Start_Guide_en.docx"):
        p = GUIDE_EN.parent / name
        if not p.is_file():
            pytest.skip(f"{name} not generated on this machine")
        assert p.stat().st_mtime >= md - 2, f"{name} is older than its markdown source"


def test_readmes_have_quick_start_and_link_both_guides() -> None:
    """GitHub shows README.md first: keep it English; Chinese lives in README.zh-CN.md."""
    en = (ROOT / "README.md").read_text(encoding="utf-8")
    zh = (ROOT / "README.zh-CN.md").read_text(encoding="utf-8")
    assert "Quick Start" in zh and "快速上手指南" in zh and "README.md" in zh
    assert "Quick Start" in en and "README.zh-CN.md" in en
    assert "platform/Quick_Start_Guide_en.pdf" in zh and "platform/Quick_Start_Guide_en.pdf" in en
    assert "快速上手指南.pdf" in zh
    assert not re.search(r"[\u4e00-\u9fff]", en), "README.md (default) should be free of Chinese text"


def test_changelog_records_public_releases_only() -> None:
    """CHANGELOG starts at 1.0.0; pre-release beta history stays internal and is not linked from README."""
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert re.search(r"^## 1\.0\.0", text, flags=re.M)
    assert not re.search(r"^## 0\.", text, flags=re.M), "pre-1.0 beta entries must not stay in CHANGELOG"
    for name in ("README.md", "README.zh-CN.md"):
        t = (ROOT / name).read_text(encoding="utf-8")
        assert "CHANGELOG" not in t, f"{name} should not link the changelog"


def test_public_docs_and_metadata_carry_no_pre_1_0_versions() -> None:
    """No leftover 0.x.y version strings in public docs / package metadata."""
    docs = ["README.md", "README.zh-CN.md", "DATA-SOURCES.md", "THIRD-PARTY.md",
            "LICENSE-COMMERCIAL.md", "LICENSE-COMMERCIAL.en.md", "platform/README.md"]
    for name in docs:
        t = (ROOT / name).read_text(encoding="utf-8")
        bad = re.findall(r"(?<![\d.])0\.[1-9]\.\d+(?![\d])", t)
        assert not bad, f"{name} still mentions pre-1.0 version(s): {bad[:3]}"
    py = (ROOT / "platform" / "pyproject.toml").read_text(encoding="utf-8")
    assert 'version = "1.0.0"' in py
    main_py = (ROOT / "platform" / "src" / "cosmx_platform" / "main.py").read_text(encoding="utf-8")
    assert 'version="1.0.0"' in main_py

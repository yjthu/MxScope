"""签发工具的核心逻辑（GUI 之外的部分）。

GUI 本身要有显示器才能用，但「解析客户申请信息 → 签名出 license」这段是纯函数，
必须能在 CI 里验：解析错字段、签错机器、天数算错，客户拿到手就激活不了。
"""
from __future__ import annotations

import importlib.util
import json
from datetime import date
from pathlib import Path

import pytest

from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

from cosmx_platform.services.license import license_status

ROOT = Path(__file__).resolve().parents[1]


def _tool_path() -> Path:
    for cand in (ROOT / "tools" / "license_maker.py",
                 ROOT.parent / "_internal" / "license_tools" / "license_maker.py"):
        if cand.is_file():
            return cand
    return ROOT / "tools" / "license_maker.py"


TOOL = _tool_path()

# 签发工具只给授权方，不随安装包分发；客户机器上跑测试时整组跳过
pytestmark = pytest.mark.skipif(
    not TOOL.is_file(), reason="签发工具不随安装包分发（仅授权方本地有）")


def _load_tool():
    spec = importlib.util.spec_from_file_location("license_maker", TOOL)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def _keys(tmp_path: Path) -> tuple[bytes, Path]:
    key = Ed25519PrivateKey.generate()
    priv = key.private_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PrivateFormat.PKCS8,
        encryption_algorithm=serialization.NoEncryption())
    pub = tmp_path / "pub.pem"
    pub.write_bytes(key.public_key().public_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PublicFormat.SubjectPublicKeyInfo))
    return priv, pub


REQUEST = """MxScope License Request
org：清华大学生命科学学院
edition: commercial
machine: e2e379a233263cf36baf0646e40f585f
date: 2026-12-06
version: MxScope
"""


def test_parse_request_handles_full_width_colon() -> None:
    info = _load_tool().parse_request(REQUEST)
    assert info["org"] == "清华大学生命科学学院"      # 客户从中文输入法打的全角冒号
    assert info["edition"] == "commercial"
    assert info["machine"] == "e2e379a233263cf36baf0646e40f585f"


def test_build_license_matches_verifier(tmp_path: Path) -> None:
    priv, pub = _keys(tmp_path)
    tool = _load_tool()
    doc = tool.build_license(priv, "清华大学生命科学学院", "commercial",
                             "e2e379a233263cf36baf0646e40f585f", 90, "PO-001")
    path = tmp_path / "license.json"
    path.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    st = license_status(path, pub, fingerprint="e2e379a233263cf36baf0646e40f585f")
    assert st["valid"] and st["edition"] == "commercial"
    assert st["expires"] == (date.today().replace(year=date.today().year) +
                             __import__("datetime").timedelta(days=90)).isoformat()
    assert doc["notes"] == "PO-001"


def test_build_license_any_is_floating(tmp_path: Path) -> None:
    priv, pub = _keys(tmp_path)
    tool = _load_tool()
    doc = tool.build_license(priv, "某大学", "academic", "ANY", 365)
    assert doc["machine"] == "any"
    path = tmp_path / "license.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    st = license_status(path, pub, fingerprint="f" * 32)
    assert st["valid"] and st["floating"] is True

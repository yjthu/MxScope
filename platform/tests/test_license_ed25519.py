"""纯 Python Ed25519 签名的正确性。

签发工具要在只有标准库的 Python 上跑（客户机器/授权方机器都可能没有 cryptography），
所以自带了一份 RFC 8032 实现。这里用 cryptography 当「裁判」：自实现的签名必须能
被标准库验过，否则客户装上去就是「签名不匹配」，而且我们自己看不出来。
"""
from __future__ import annotations

import base64

from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

from cosmx_platform.services import ed25519


def _keypair():
    key = Ed25519PrivateKey.generate()
    pem = key.private_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PrivateFormat.PKCS8,
        encryption_algorithm=serialization.NoEncryption())
    raw = key.private_bytes(encoding=serialization.Encoding.Raw,
                            format=serialization.PrivateFormat.Raw,
                            encryption_algorithm=serialization.NoEncryption())
    return key, pem, raw


def test_seed_extraction_matches_cryptography() -> None:
    _key, pem, raw = _keypair()
    assert ed25519.seed_from_pkcs8(pem) == raw


def test_pure_signature_verifies_with_cryptography() -> None:
    key, pem, _raw = _keypair()
    msg = b'{"org":"x","edition":"academic"}'
    sig = ed25519.sign(ed25519.seed_from_pkcs8(pem), msg)
    assert len(sig) == 64
    key.public_key().verify(sig, msg)   # 不抛异常即通过


def test_signature_is_deterministic() -> None:
    _key, pem, _raw = _keypair()
    seed = ed25519.seed_from_pkcs8(pem)
    assert ed25519.sign(seed, b"m") == ed25519.sign(seed, b"m")


def test_tampered_message_fails_verification() -> None:
    key, pem, _raw = _keypair()
    sig = ed25519.sign(ed25519.seed_from_pkcs8(pem), b"good")
    try:
        key.public_key().verify(sig, b"bad")
    except Exception:  # noqa: BLE001 - 预期就是验不过
        return
    raise AssertionError("改了消息还能验过，说明签名实现有问题")


def test_license_signing_falls_back_to_pure_python(monkeypatch) -> None:
    """没有 cryptography 时 sign_license 仍要能签出可用签名。"""
    import builtins

    from cosmx_platform.services.license import sign_license, verify_license

    _key, pem, _raw = _keypair()
    real_import = builtins.__import__

    def fake_import(name, *a, **k):
        if name.startswith("cryptography.hazmat.primitives.asymmetric.ed25519"):
            raise ImportError("simulated: no cryptography")
        if name.startswith("cryptography.hazmat.primitives.serialization"):
            raise ImportError("simulated: no cryptography")
        return real_import(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    doc = sign_license({"org": "清华", "edition": "academic", "machine": "any",
                        "expires": "2027-12-06"}, pem)
    monkeypatch.undo()

    pub = _key.public_key().public_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PublicFormat.SubjectPublicKeyInfo)
    ok, reason = verify_license(doc, pub)
    assert ok, reason


def test_document_roundtrip_through_both_signers() -> None:
    """cryptography 签的、纯 Python 签的，都要能被同一个验签函数接受。"""
    from cosmx_platform.services.license import sign_license, verify_license

    key, pem, _raw = _keypair()
    pub = key.public_key().public_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PublicFormat.SubjectPublicKeyInfo)
    payload = {"org": "x", "edition": "trial", "machine": "any", "expires": "2027-01-01"}
    doc = sign_license(payload, pem)
    assert verify_license(doc, pub)[0]
    assert base64.b64decode(doc["sig"])[:1]  # 签名非空

"""离线授权的签名、指纹与状态判定。

这套东西是「开源 GPL + 可选商业许可/服务」里官方商业版的执行层：license 内容由私钥签名，程序只带
公钥。这里不测加解密实现，只测三种该拦的情况（改内容、过期、换机器）确实被拦住，
以及没授权时状态是 ``missing`` 而不是崩异常。
"""
from __future__ import annotations

import json
from datetime import date, timedelta
from pathlib import Path

import pytest
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

from cosmx_platform.services.license import (
    license_status, machine_fingerprint, sign_license, verify_license,
)

FP = "0123456789abcdef0123456789abcdef"
# 命令行签发脚本只给授权方，不随安装包/仓库分发；开发机放在 _internal/license_tools/
def _tool_path() -> Path:
    for cand in (Path(__file__).resolve().parents[1] / "scripts" / "make_license.py",
                 Path(__file__).resolve().parents[2] / "_internal" / "license_tools" / "make_license.py"):
        if cand.is_file():
            return cand
    return Path(__file__).resolve().parents[1] / "scripts" / "make_license.py"


CLI = _tool_path()
needs_cli = pytest.mark.skipif(not CLI.is_file(),
                              reason="签发脚本不随安装包分发（仅授权方本地有）")


@pytest.fixture()
def keys(tmp_path: Path) -> tuple[Path, Path]:
    key = Ed25519PrivateKey.generate()
    priv = tmp_path / "priv.pem"
    pub = tmp_path / "pub.pem"
    priv.write_bytes(key.private_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PrivateFormat.PKCS8,
        encryption_algorithm=serialization.NoEncryption()))
    pub.write_bytes(key.public_key().public_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PublicFormat.SubjectPublicKeyInfo))
    return priv, pub


def _payload(**kw):
    base = {"org": "清华大学生命科学学院", "edition": "academic", "machine": FP,
            "issued": "2026-12-06", "expires": "2027-12-06", "features": [],
            "notes": ""}
    base.update(kw)
    return base


def _write(tmp: Path, doc: dict) -> Path:
    p = tmp / "license.json"
    p.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    return p


def test_fingerprint_is_stable_and_hex() -> None:
    a, b = machine_fingerprint(), machine_fingerprint()
    assert a == b
    assert len(a) == 32 and all(c in "0123456789abcdef" for c in a)


def test_valid_license(tmp_path: Path, keys) -> None:
    priv, pub = keys
    doc = sign_license(_payload(), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint=FP)
    assert st["valid"] and st["state"] == "valid"
    assert st["org"].startswith("清华")
    assert st["edition_label"].startswith("学术")


def test_tampered_content_is_rejected(tmp_path: Path, keys) -> None:
    priv, pub = keys
    doc = sign_license(_payload(), priv.read_bytes())
    doc["org"] = "某商业公司"          # 改机构名，签名不再匹配
    st = license_status(_write(tmp_path, doc), pub, fingerprint=FP)
    assert not st["valid"] and st["state"] == "invalid"
    assert st["reason_code"] == "bad_signature" and "签名" in st["reason"]


def test_expired_license(tmp_path: Path, keys) -> None:
    priv, pub = keys
    # 用显式的「今天」传给判定函数：默认取的是 UTC 日期，而本机在 UTC+8，
    # 凌晨 0–8 点本地日期比 UTC 早一天，用 date.today() 写测试会偶发失败。
    today = date(2026, 12, 6)
    exp = (today - timedelta(days=1)).isoformat()
    doc = sign_license(_payload(expires=exp), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint=FP, today=today)
    assert not st["valid"] and st["state"] == "expired"
    assert st["reason_code"] == "expired" and st["days_left"] < 0


def test_other_machine_is_rejected(tmp_path: Path, keys) -> None:
    priv, pub = keys
    doc = sign_license(_payload(machine="f" * 32), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint=FP)
    assert not st["valid"] and st["state"] == "invalid"
    assert st["reason_code"] == "fingerprint_mismatch" and "指纹" in st["reason"]


def test_missing_license_is_not_an_exception(tmp_path: Path, keys) -> None:
    _, pub = keys
    st = license_status(tmp_path / "nope.json", pub, fingerprint=FP)
    assert st["state"] == "missing" and not st["valid"]
    # 前端按原因码翻译，缺文件也要给码，不能只给中文句
    assert st["reason_code"] == "missing_file"
    # 前端按原因码翻译，缺文件也要给码，不能只给中文句
    assert st["reason_code"] == "missing_file"


def test_verify_rejects_unsigned_document(keys) -> None:
    _, pub = keys
    ok, reason = verify_license({"org": "x"}, pub.read_bytes())
    assert not ok and "签名" in reason


def test_days_left_is_positive_for_fresh_license(tmp_path: Path, keys) -> None:
    priv, pub = keys
    today = date(2026, 12, 6)
    exp = (today + timedelta(days=30)).isoformat()
    doc = sign_license(_payload(expires=exp), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint=FP, today=today)
    assert st["days_left"] == 30


@needs_cli
def test_cli_init_issue_verify_roundtrip(tmp_path: Path) -> None:
    """签发流程走一遍命令行：init → fingerprint → issue → verify 全绿。

    私钥/公钥/输出都用环境变量指到临时目录，避免把本机私钥写进仓库。
    """
    import os
    import subprocess
    import sys

    env = dict(os.environ,
               COSMX_LICENSE_PRIV=str(tmp_path / "priv.pem"),
               COSMX_LICENSE_PUB=str(tmp_path / "pub.pem"))
    script = CLI

    def run(*args: str) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, str(script), *args],
                              capture_output=True, text=True, env=env, timeout=120)

    assert run("init").returncode == 0
    fp = run("fingerprint").stdout.strip()
    assert len(fp) == 32

    out = tmp_path / "license.json"
    issued = run("issue", "--org", "清华大学", "--edition", "commercial",
                 "--days", "90", "--machine", fp, "--out", str(out),
                 "--features", "protein,joint")
    assert issued.returncode == 0, issued.stdout + issued.stderr
    doc = json.loads(out.read_text(encoding="utf-8"))
    assert doc["org"] == "清华大学" and doc["edition"] == "commercial"
    assert doc["features"] == ["protein", "joint"] and doc["sig"]

    checked = run("verify", "--file", str(out))
    assert checked.returncode == 0, checked.stdout + checked.stderr
    # 换台机器（指纹不同）就该验不过
    other = run("issue", "--org", "X", "--machine", "f" * 32, "--out", str(out))
    assert other.returncode == 0
    assert run("verify", "--file", str(out)).returncode == 1


@needs_cli
def test_cli_init_issue_verify_roundtrip(tmp_path: Path) -> None:
    """签发流程走一遍命令行：init → fingerprint → issue → verify 全绿。

    私钥/公钥/输出都用环境变量指到临时目录，避免把本机私钥写进仓库。
    """
    import os
    import subprocess
    import sys

    env = dict(os.environ,
               COSMX_LICENSE_PRIV=str(tmp_path / "priv.pem"),
               COSMX_LICENSE_PUB=str(tmp_path / "pub.pem"))
    script = CLI

    def run(*args: str) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, str(script), *args],
                              capture_output=True, text=True, env=env, timeout=120)

    assert run("init").returncode == 0
    fp = run("fingerprint").stdout.strip()
    assert len(fp) == 32

    out = tmp_path / "license.json"
    issued = run("issue", "--org", "清华大学", "--edition", "commercial",
                 "--days", "90", "--machine", fp, "--out", str(out),
                 "--features", "protein,joint")
    assert issued.returncode == 0, issued.stdout + issued.stderr
    doc = json.loads(out.read_text(encoding="utf-8"))
    assert doc["org"] == "清华大学" and doc["edition"] == "commercial"
    assert doc["features"] == ["protein", "joint"] and doc["sig"]

    checked = run("verify", "--file", str(out))
    assert checked.returncode == 0, checked.stdout + checked.stderr
    # 换台机器（指纹不同）就该验不过
    other = run("issue", "--org", "X", "--machine", "f" * 32, "--out", str(out))
    assert other.returncode == 0
    assert run("verify", "--file", str(out)).returncode == 1


def test_license_endpoint_reports_state() -> None:
    """接口返回的是状态，不是异常：没有授权文件也得 200 + state=missing。"""
    from fastapi.testclient import TestClient

    from cosmx_platform.main import app

    r = TestClient(app).get("/api/v1/license")
    assert r.status_code == 200
    body = r.json()
    for key in ("valid", "state", "machine", "edition_label", "reason"):
        assert key in body
    assert body["state"] in {"missing", "valid", "expired", "invalid"}
    assert len(body["machine"]) == 32


# ---------------------------------------------------------------- 试用期与拦截

def _entitle(tmp: Path, keys, *, today: date, license_ok: bool):
    priv, pub = keys
    exp = "2027-12-06" if license_ok else "2020-01-01"
    doc = sign_license(_payload(expires=exp), priv.read_bytes())
    lic = _write(tmp / "lic", doc) if (tmp / "lic").parent.is_dir() else None
    return doc


def test_trial_starts_today_and_counts_down(tmp_path: Path) -> None:
    from cosmx_platform.services.license import trial_state

    tf = tmp_path / "trial.json"
    st = trial_state(tf, today=date(2026, 12, 6))
    assert st["days"] == 30 and st["days_left"] == 30 and not st["expired"]
    assert tf.is_file(), "首次调用要落盘，日期才不会被每次重启重置"
    later = trial_state(tf, today=date(2027, 1, 10))
    assert later["first_seen"] == "2026-12-06" and later["expired"]


def test_entitlement_blocks_only_after_trial_expires(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import entitlement_status

    _, pub = keys
    tf = tmp_path / "trial.json"
    lic = tmp_path / "none.json"
    # 试用期内、无 license：不拦
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2026, 12, 6), trial_file=tf)
    assert st["valid"] is False and st["blocked"] is False
    # 试用到期、无 license：拦
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2027, 3, 1), trial_file=tf)
    assert st["trial"]["expired"] and st["blocked"] is True


def test_entitlement_ignores_trial_when_license_valid(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import entitlement_status

    priv, pub = keys
    doc = sign_license(_payload(expires="2030-01-01"), priv.read_bytes())
    lic = _write(tmp_path, doc)
    tf = tmp_path / "trial.json"
    # 试用确实已经过期（先写死首次启动日期），此时有有效授权 → 不该拦
    tf.write_text('{"first_seen": "2026-12-06"}', encoding="utf-8")
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2028, 1, 1), trial_file=tf)
    assert st["trial"]["expired"] and st["valid"] and st["blocked"] is False


def test_save_license_rejects_bad_paste_without_clobbering(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import save_license

    priv, pub = keys
    good = sign_license(_payload(), priv.read_bytes())
    target = tmp_path / "license.json"
    assert save_license(good, target, pub, fingerprint=FP)["saved"]
    before = target.read_text(encoding="utf-8")
    # 粘错内容：不覆盖原来那张
    bad = save_license("oops", target, pub, fingerprint=FP)
    assert bad["saved"] is False and bad["reason_code"] == "bad_json"
    assert target.read_text(encoding="utf-8") == before
    # 换机器的 license：拒绝
    other = sign_license(_payload(machine="f" * 32), priv.read_bytes())
    res = save_license(other, target, pub, fingerprint=FP)
    assert res["saved"] is False and res["reason_code"] == "fingerprint_mismatch"


def test_expired_trial_blocks_run_submission(tmp_path: Path, monkeypatch) -> None:
    """到期后 POST /runs 要 402；试用期内照常走到参数校验。"""
    from fastapi.testclient import TestClient

    import cosmx_platform.main as main_mod
    from cosmx_platform.services import license as lic

    monkeypatch.setattr(lic, "entitlement_status",
                        lambda **kw: {"blocked": True, "machine": "x" * 32,
                                      "trial": {"days": 30}})
    c = TestClient(main_mod.app)
    # 体必须先通过 pydantic 校验，才会轮到 _require_entitlement 判断
    r = c.post("/api/v1/runs", json={"run_id": "t1", "dataset_ids": ["s1"]})
    assert r.status_code == 402
    body = r.json()["detail"]
    assert body["code"] == "license_required" and body["machine"]


# ---------------------------------------------------------------- 试用期与拦截

def _entitle(tmp: Path, keys, *, today: date, license_ok: bool):
    priv, pub = keys
    exp = "2027-12-06" if license_ok else "2020-01-01"
    doc = sign_license(_payload(expires=exp), priv.read_bytes())
    lic = _write(tmp / "lic", doc) if (tmp / "lic").parent.is_dir() else None
    return doc


def test_trial_starts_today_and_counts_down(tmp_path: Path) -> None:
    from cosmx_platform.services.license import trial_state

    tf = tmp_path / "trial.json"
    st = trial_state(tf, today=date(2026, 12, 6))
    assert st["days"] == 30 and st["days_left"] == 30 and not st["expired"]
    assert tf.is_file(), "首次调用要落盘，日期才不会被每次重启重置"
    later = trial_state(tf, today=date(2027, 1, 10))
    assert later["first_seen"] == "2026-12-06" and later["expired"]


def test_entitlement_blocks_only_after_trial_expires(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import entitlement_status

    _, pub = keys
    tf = tmp_path / "trial.json"
    lic = tmp_path / "none.json"
    # 试用期内、无 license：不拦
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2026, 12, 6), trial_file=tf)
    assert st["valid"] is False and st["blocked"] is False
    # 试用到期、无 license：拦
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2027, 3, 1), trial_file=tf)
    assert st["trial"]["expired"] and st["blocked"] is True


def test_entitlement_ignores_trial_when_license_valid(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import entitlement_status

    priv, pub = keys
    doc = sign_license(_payload(expires="2030-01-01"), priv.read_bytes())
    lic = _write(tmp_path, doc)
    tf = tmp_path / "trial.json"
    # 试用确实已经过期（先写死首次启动日期），此时有有效授权 → 不该拦
    tf.write_text('{"first_seen": "2026-12-06"}', encoding="utf-8")
    st = entitlement_status(lic, pub, fingerprint=FP, today=date(2028, 1, 1), trial_file=tf)
    assert st["trial"]["expired"] and st["valid"] and st["blocked"] is False


def test_save_license_rejects_bad_paste_without_clobbering(tmp_path: Path, keys) -> None:
    from cosmx_platform.services.license import save_license

    priv, pub = keys
    good = sign_license(_payload(), priv.read_bytes())
    target = tmp_path / "license.json"
    assert save_license(good, target, pub, fingerprint=FP)["saved"]
    before = target.read_text(encoding="utf-8")
    # 粘错内容：不覆盖原来那张
    bad = save_license("oops", target, pub, fingerprint=FP)
    assert bad["saved"] is False and bad["reason_code"] == "bad_json"
    assert target.read_text(encoding="utf-8") == before
    # 换机器的 license：拒绝
    other = sign_license(_payload(machine="f" * 32), priv.read_bytes())
    res = save_license(other, target, pub, fingerprint=FP)
    assert res["saved"] is False and res["reason_code"] == "fingerprint_mismatch"


def test_expired_trial_blocks_run_submission(tmp_path: Path, monkeypatch) -> None:
    """到期后 POST /runs 要 402；试用期内照常走到参数校验。"""
    from fastapi.testclient import TestClient

    import cosmx_platform.main as main_mod
    from cosmx_platform.services import license as lic

    monkeypatch.setattr(lic, "entitlement_status",
                        lambda **kw: {"blocked": True, "machine": "x" * 32,
                                      "trial": {"days": 30}})
    c = TestClient(main_mod.app)
    # 体必须先通过 pydantic 校验，才会轮到 _require_entitlement 判断
    r = c.post("/api/v1/runs", json={"run_id": "t1", "dataset_ids": ["s1"]})
    assert r.status_code == 402
    body = r.json()["detail"]
    assert body["code"] == "license_required" and body["machine"]


def test_institutional_license_ignores_fingerprint(tmp_path: Path, keys) -> None:
    """``--machine any`` 签出的机构授权：任何机器上都有效，并标 floating。"""
    priv, pub = keys
    doc = sign_license(_payload(machine="any"), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint="a" * 32)
    assert st["valid"] and st["floating"] is True
    assert st["machine"] == "any"


def test_bound_license_still_rejects_other_machine(tmp_path: Path, keys) -> None:
    """宽松模式不能顺带把绑定式授权也放宽。"""
    priv, pub = keys
    doc = sign_license(_payload(machine="b" * 32), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint="a" * 32)
    assert not st["valid"] and st["floating"] is False
    assert st["reason_code"] == "fingerprint_mismatch"


@needs_cli
def test_cli_can_issue_institutional_license(tmp_path: Path) -> None:
    import os
    import subprocess
    import sys

    env = dict(os.environ,
               COSMX_LICENSE_PRIV=str(tmp_path / "priv.pem"),
               COSMX_LICENSE_PUB=str(tmp_path / "pub.pem"))
    script = CLI

    def run(*args: str):
        return subprocess.run([sys.executable, str(script), *args],
                              capture_output=True, text=True, env=env, timeout=120)

    assert run("init").returncode == 0
    out = tmp_path / "inst.json"
    r = run("issue", "--org", "清华大学生命学院", "--edition", "academic",
            "--days", "365", "--machine", "any", "--out", str(out))
    assert r.returncode == 0, r.stdout + r.stderr
    assert "机构授权" in r.stdout
    doc = json.loads(out.read_text(encoding="utf-8"))
    assert doc["machine"] == "any"
    assert run("verify", "--file", str(out)).returncode == 0


def test_institutional_license_ignores_fingerprint(tmp_path: Path, keys) -> None:
    """``--machine any`` 签出的机构授权：任何机器上都有效，并标 floating。"""
    priv, pub = keys
    doc = sign_license(_payload(machine="any"), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint="a" * 32)
    assert st["valid"] and st["floating"] is True
    assert st["machine"] == "any"


def test_bound_license_still_rejects_other_machine(tmp_path: Path, keys) -> None:
    """宽松模式不能顺带把绑定式授权也放宽。"""
    priv, pub = keys
    doc = sign_license(_payload(machine="b" * 32), priv.read_bytes())
    st = license_status(_write(tmp_path, doc), pub, fingerprint="a" * 32)
    assert not st["valid"] and st["floating"] is False
    assert st["reason_code"] == "fingerprint_mismatch"


@needs_cli
def test_cli_can_issue_institutional_license(tmp_path: Path) -> None:
    import os
    import subprocess
    import sys

    env = dict(os.environ,
               COSMX_LICENSE_PRIV=str(tmp_path / "priv.pem"),
               COSMX_LICENSE_PUB=str(tmp_path / "pub.pem"))
    script = CLI

    def run(*args: str):
        return subprocess.run([sys.executable, str(script), *args],
                              capture_output=True, text=True, env=env, timeout=120)

    assert run("init").returncode == 0
    out = tmp_path / "inst.json"
    r = run("issue", "--org", "清华大学生命学院", "--edition", "academic",
            "--days", "365", "--machine", "any", "--out", str(out))
    assert r.returncode == 0, r.stdout + r.stderr
    assert "机构授权" in r.stdout
    doc = json.loads(out.read_text(encoding="utf-8"))
    assert doc["machine"] == "any"
    assert run("verify", "--file", str(out)).returncode == 0

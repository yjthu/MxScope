"""云上部署的两个开关：口令门禁与只读演示。

本地单机必须零影响（两个环境变量都不设时完全透明）；部署到内网/公网时
才启用。测试直接打 TestClient，不启真实服务。
"""
from __future__ import annotations

import base64

import pytest
from fastapi.testclient import TestClient


@pytest.fixture()
def client():
    from cosmx_platform.main import app

    return TestClient(app)


def _hdr(user: str, pwd: str) -> dict[str, str]:
    raw = base64.b64encode(f"{user}:{pwd}".encode()).decode()
    return {"Authorization": f"Basic {raw}"}


def test_gate_off_by_default(client, monkeypatch) -> None:
    monkeypatch.delenv("COSMX_BASIC_AUTH", raising=False)
    monkeypatch.delenv("COSMX_READONLY", raising=False)
    r = client.get("/api/v1/health")
    assert r.status_code == 200
    assert r.json()["auth"] is False and r.json()["readonly"] is False


def test_basic_auth_requires_and_accepts(client, monkeypatch) -> None:
    monkeypatch.setenv("COSMX_BASIC_AUTH", "demo:secret")
    r = client.get("/api/v1/health")
    assert r.status_code == 401
    assert "Basic" in r.headers.get("www-authenticate", "")
    assert client.get("/api/v1/health", headers=_hdr("demo", "wrong")).status_code == 401
    ok = client.get("/api/v1/health", headers=_hdr("demo", "secret"))
    assert ok.status_code == 200 and ok.json()["auth"] is True


def test_readonly_blocks_writes_only(client, monkeypatch) -> None:
    monkeypatch.setenv("COSMX_READONLY", "1")
    monkeypatch.delenv("COSMX_BASIC_AUTH", raising=False)
    assert client.get("/api/v1/health").json()["readonly"] is True
    # 写操作一律 403，且给出可读原因
    r = client.post("/api/v1/datasets/scan", json={"path": "x"})
    assert r.status_code == 403 and "只读" in r.json()["detail"]
    assert client.get("/api/v1/runs").status_code == 200


def test_auth_takes_precedence_over_readonly(client, monkeypatch) -> None:
    """没通过口令时先要口令，不该先告诉对方「这是只读实例」。"""
    monkeypatch.setenv("COSMX_BASIC_AUTH", "demo:secret")
    monkeypatch.setenv("COSMX_READONLY", "1")
    r = client.post("/api/v1/datasets/scan", json={"path": "x"})
    assert r.status_code == 401
    r2 = client.post("/api/v1/datasets/scan", json={"path": "x"}, headers=_hdr("demo", "secret"))
    assert r2.status_code == 403


def test_windows_launcher_parses_host(tmp_path, monkeypatch) -> None:
    """启动器的监听地址解析：配置写什么就用什么，环境变量优先。

    这条以前没有测试兜着：一次改动用错误的写法把 `_config_host` 写成了
    语法错误，不 import 它的测试全都照常通过，但开始菜单一按就崩。
    """
    import importlib.util
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "win" / "launcher.py"
    spec = importlib.util.spec_from_file_location("_launcher_probe", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)          # 语法错误会在这里抛出来

    cfg = tmp_path / "windows.yaml"
    cfg.write_text(
        """analysis:
  remote_mode: false
server:
  host: "0.0.0.0"
  port: 8899
""",
        encoding="utf-8",
    )
    monkeypatch.setattr(mod, "PROFILE_FILE", cfg)
    monkeypatch.delenv("COSMX_HOST", raising=False)
    assert mod._config_host() == "0.0.0.0"
    monkeypatch.setenv("COSMX_HOST", "10.0.0.5")
    assert mod._config_host() == "10.0.0.5"

def test_readonly_demo_reports_notice(client, monkeypatch) -> None:
    """只读实例要给前端一段提示文案，页面据此显示横幅。

    部署方可以用 COSMX_DEMO_NOTICE 换成自己的话（写成联系方式之类），
    留空则由前端用内置中英文案。
    """
    monkeypatch.setenv("COSMX_READONLY", "1")
    monkeypatch.delenv("COSMX_DEMO_NOTICE", raising=False)
    assert client.get("/api/v1/health").json()["notice"] == ""

    monkeypatch.setenv("COSMX_DEMO_NOTICE", "演示实例：仅展示预计算结果")
    assert client.get("/api/v1/health").json()["notice"] == "演示实例：仅展示预计算结果"
    # 英文可单独给；不给时前端用内置英文案，不会中英混排
    assert client.get("/api/v1/health").json()["notice_en"] == ""
    monkeypatch.setenv("COSMX_DEMO_NOTICE_EN", "Demo instance: precomputed results only")
    assert client.get("/api/v1/health").json()["notice_en"] == \
        "Demo instance: precomputed results only"


def test_page_has_demo_banner() -> None:
    """横幅只在前端声明里出现，默认 display:none —— 本地版不能看到它。"""
    from pathlib import Path

    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert 'id="demoBar"' in html and 'id="demoPill"' in html
    assert "function showDemoNotice" in html
    assert ".demo-bar{display:none" in html
    assert "h.readonly" in html

def test_demo_page_keeps_license_contact(client, monkeypatch) -> None:
    """只读演示实例也要保留授权方联系电话与邮箱（激活页需要知道找谁申请）。"""
    for readonly in ("1", None):
        if readonly is None:
            monkeypatch.delenv("COSMX_READONLY", raising=False)
        else:
            monkeypatch.setenv("COSMX_READONLY", readonly)
        html = client.get("/").text
        assert 'id="licContact"' in html
        assert "62772736" in html and "62783170" in html
        assert "+86-010-62772736" in html
        assert "yanlizhang12@mail.tsinghua.edu.cn" in html

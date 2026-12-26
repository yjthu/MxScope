"""离线授权：机器指纹 + Ed25519 签名的 license 文件。

为什么不用 PyArmor：它的 ``--bind-*`` 只对**混淆后的脚本**生效，本项目不做混淆
（分析脚本要能读 traceback 才好排障），所以根本用不上；而且混淆会把排障和热修
都拖慢。这里用一个几十行的离线授权方案就够了：

* license 是一段 JSON，内容（机构、版本、机器指纹、有效期、功能项）由**私钥签名**；
* 程序里只放**公钥**，改内容就验不过——不需要联网，也不怕被改；
* 机器指纹 = 主机名 + 系统机器码（machine-id / MachineGuid / IOPlatformUUID）
  + 主网卡 MAC，取 sha256 前 32 位十六进制。

授权状态分三种：``valid``（签名对、指纹对、未过期）、``expired``、``invalid``
（签名错/指纹不符/字段缺失）。校验只做判定，不负责阻断——是否强制由调用方决定。
"""
from __future__ import annotations

import base64
import hashlib
import json
import os
import platform
import socket
import subprocess
import uuid
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any

EDITION_LABELS = {
    "academic": "学术许可 / Academic",
    "commercial": "商业许可 / Commercial",
    "trial": "试用 / Trial",
}


# ---------------------------------------------------------------- 机器指纹

def _machine_id() -> str:
    """系统级机器码；拿不到就返回空串（后面还有主机名和 MAC 兜底）。"""
    system = platform.system()
    try:
        if system == "Linux":
            for p in ("/etc/machine-id", "/var/lib/dbus/machine-id"):
                f = Path(p)
                if f.is_file():
                    return f.read_text(encoding="utf-8").strip()
        elif system == "Windows":
            import winreg  # 仅 Windows 可用

            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                                r"SOFTWARE\Microsoft\Cryptography") as key:
                return str(winreg.QueryValueEx(key, "MachineGuid")[0])
        elif system == "Darwin":
            out = subprocess.run(["ioreg", "-rd1", "-c", "IOPlatformExpertDevice"],
                                 capture_output=True, text=True, timeout=5)
            for line in out.stdout.splitlines():
                if "IOPlatformUUID" in line:
                    return line.split('"')[-2]
    except Exception:  # noqa: BLE001 - 取不到就不参与指纹
        pass
    return ""


def machine_fingerprint() -> str:
    """当前机器的授权指纹（32 位十六进制）。

    同一台机器上稳定；换主板/换主机名/换网卡会变——这正是「绑定机器」的含义。
    虚拟机克隆会得到相同指纹，属于已知限制（需要时按机构名另行约束）。
    """
    parts = [
        socket.gethostname().strip().lower(),
        _machine_id().strip().lower(),
        f"{uuid.getnode():012x}",
    ]
    raw = "|".join(parts).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()[:32]


# ---------------------------------------------------------------- 签名/验签

def _canonical(payload: dict[str, Any]) -> bytes:
    """签名与验签必须用同一份字节：键排序、无空格、UTF-8。"""
    return json.dumps(payload, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=False).encode("utf-8")


def sign_license(payload: dict[str, Any], private_key_pem: bytes) -> dict[str, Any]:
    """给 payload 签上 Ed25519 签名，返回可直接写盘的 dict。

    优先用 ``cryptography``；没装时退回自带的纯 Python 实现——签发工具要能在
    只有标准库 + tkinter 的 Python 上双击运行（绿色工具，不装依赖）。
    """
    message = _canonical(payload)
    try:
        from cryptography.hazmat.primitives import serialization
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

        key = serialization.load_pem_private_key(private_key_pem, password=None)
        assert isinstance(key, Ed25519PrivateKey)
        sig = key.sign(message)
    except ImportError:
        from cosmx_platform.services import ed25519 as _pure

        sig = _pure.sign(_pure.seed_from_pkcs8(private_key_pem), message)
    return {**payload, "sig": base64.b64encode(sig).decode("ascii")}


def verify_license(doc: dict[str, Any], public_key_pem: bytes) -> tuple[bool, str]:
    """验签名本身。返回 ``(ok, reason)``，不做有效期/指纹判断。"""
    from cryptography.exceptions import InvalidSignature
    from cryptography.hazmat.primitives import serialization

    sig_b64 = str(doc.get("sig") or "")
    if not sig_b64:
        return False, "license 里没有签名"
    payload = {k: v for k, v in doc.items() if k != "sig"}
    try:
        key = serialization.load_pem_public_key(public_key_pem)
        key.verify(base64.b64decode(sig_b64), _canonical(payload))
        return True, ""
    except InvalidSignature:
        return False, "签名不匹配（内容被改过，或不是同一把私钥签的）"
    except Exception as exc:  # noqa: BLE001
        return False, f"验签失败：{type(exc).__name__}: {exc}"


# ---------------------------------------------------------------- 路径与状态

def default_license_path() -> Path:
    return Path(os.environ.get("COSMX_LICENSE_FILE")
                or Path(__file__).resolve().parents[3] / "config" / "license.json")


def default_public_key_path() -> Path:
    return Path(os.environ.get("COSMX_LICENSE_PUB")
                or Path(__file__).resolve().parents[3] / "config" / "license_pub.pem")


def license_status(path: Path | None = None, public_key: Path | None = None,
                   fingerprint: str | None = None,
                   today: date | None = None) -> dict[str, Any]:
    """读取并判定授权状态。

    Returns:
        ``{valid, state, reason, org, edition, edition_label, machine, expires,
        days_left, features}``；没有 license 文件时 ``state="missing"``，
        ``valid=False``（是否允许继续运行由调用方决定）。
    """
    path = path or default_license_path()
    pub = public_key or default_public_key_path()
    fp = fingerprint or machine_fingerprint()
    out: dict[str, Any] = {
        "valid": False, "state": "missing", "reason": "", "reason_code": "", "org": "",
        "edition": "", "edition_label": "", "machine": fp, "floating": False,
        "expires": "",
        "days_left": None, "features": [], "file": str(path),
    }
    if not path.is_file():
        out["reason_code"] = "missing_file"
        out["reason"] = "没有找到 license 文件"
        return out
    if not pub.is_file():
        out["state"] = "invalid"
        out["reason_code"] = "no_public_key"
        out["reason"] = f"缺少公钥文件：{pub}"
        return out
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        out["state"] = "invalid"
        out["reason_code"] = "bad_json"
        out["reason"] = f"license 不是合法 JSON：{exc}"
        return out

    ok, reason = verify_license(doc, pub.read_bytes())
    if not ok:
        out["state"] = "invalid"
        out["reason_code"] = "bad_signature"
        out["reason"] = reason
        return out

    for key in ("org", "edition", "machine", "expires"):
        if not doc.get(key):
            out["state"] = "invalid"
            out["reason_code"] = "missing_field"
            out["reason"] = f"license 缺少字段：{key}"
            return out

    out.update(org=str(doc["org"]), edition=str(doc["edition"]),
               edition_label=EDITION_LABELS.get(str(doc["edition"]), str(doc["edition"])),
               expires=str(doc["expires"]), features=list(doc.get("features") or []))

    # machine 写成 any / * 表示「机构授权」：不绑机器，一台 license 覆盖一个机构
    # 的多台设备（台数靠合同约束）。绑定式的授权仍然严格比对指纹。
    lic_machine = str(doc["machine"]).strip().lower()
    floating = lic_machine in {"any", "*"}
    out["floating"] = floating
    if floating:
        out["machine"] = str(doc["machine"])   # 展示「any」，而不是本机指纹
    if not floating and lic_machine != fp.lower():
        out["state"] = "invalid"
        out["reason_code"] = "fingerprint_mismatch"
        out["reason"] = (f"机器指纹不匹配（license={str(doc['machine'])[:12]}…，"
                         f"本机={fp[:12]}…）")
        return out

    try:
        exp = date.fromisoformat(str(doc["expires"]))
    except ValueError:
        out["state"] = "invalid"
        out["reason_code"] = "bad_expires"
        out["reason"] = "expires 不是 YYYY-MM-DD"
        return out
    now = today or datetime.now(timezone.utc).date()
    out["days_left"] = (exp - now).days
    if out["days_left"] < 0:
        out["state"] = "expired"
        out["reason_code"] = "expired"
        out["reason"] = f"已于 {exp.isoformat()} 到期"
        return out
    out["valid"] = True
    out["state"] = "valid"
    return out


# ---------------------------------------------------------------- 试用期与拦截

TRIAL_DAYS = int(os.environ.get("COSMX_TRIAL_DAYS", "30") or 30)


def trial_path() -> Path:
    """试用计时文件放在任务库目录（本地盘），不进安装包。"""
    from cosmx_platform.config import state_dir

    return state_dir() / "trial.json"


def trial_state(path: Path | None = None, today: date | None = None) -> dict[str, Any]:
    """首次启动开始计时的试用期状态。

    第一次调用会写 ``trial.json``——删掉它就能重置试用，这是明摆着的漏洞，
    但在不混淆代码的前提下无法避免；真正的约束仍是合同与授权。
    """
    p = path or trial_path()
    now = today or datetime.now(timezone.utc).date()
    first: date | None = None
    if p.is_file():
        try:
            first = date.fromisoformat(str(json.loads(p.read_text(encoding="utf-8"))
                                           .get("first_seen") or ""))
        except (json.JSONDecodeError, ValueError):
            first = None
    if first is None:
        first = now
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"first_seen": first.isoformat()}), encoding="utf-8")
    left = TRIAL_DAYS - (now - first).days
    return {"days": TRIAL_DAYS, "first_seen": first.isoformat(),
            "days_left": max(0, left), "expired": left <= 0,
            "file": str(p)}


def enforcement_enabled() -> bool:
    """是否在试用期结束后拦截新分析。

    默认开启（选了「试用期 + 授权」）；开发/内测机器可用
    ``COSMX_LICENSE_ENFORCE=0`` 关掉，不必为了跑测试去签 license。
    """
    return str(os.environ.get("COSMX_LICENSE_ENFORCE", "1")).lower() not in {"0", "false", "no"}


def entitlement_status(path: Path | None = None, public_key: Path | None = None,
                       fingerprint: str | None = None, today: date | None = None,
                       trial_file: Path | None = None) -> dict[str, Any]:
    """授权 + 试用 + 是否拦截，给页面和提交接口共用的一个状态对象。"""
    st = license_status(path=path, public_key=public_key,
                        fingerprint=fingerprint, today=today)
    tr = trial_state(path=trial_file, today=today)
    enforce = enforcement_enabled()
    st["trial"] = tr
    st["enforce"] = enforce
    # 有有效授权就不用管试用；没授权且试用到期才拦
    st["blocked"] = bool(enforce and not st["valid"] and tr["expired"])
    return st


def save_license(text: str | dict[str, Any], path: Path | None = None,
                 public_key: Path | None = None,
                 fingerprint: str | None = None) -> dict[str, Any]:
    """把页面粘贴/上传的 license 落到本地，先验后用。

    先写到同目录临时文件再改名：验不过就不会覆盖掉客户手里原来那张（可能只是
    粘错了括弧），也不会留下半截文件。
    """
    target = path or default_license_path()
    if isinstance(text, dict):
        doc = text
    else:
        try:
            doc = json.loads(text)
        except json.JSONDecodeError as exc:
            return {"saved": False, "reason_code": "bad_json",
                    "reason": f"粘贴的内容不是合法 JSON：{exc}"}
    if not isinstance(doc, dict):
        return {"saved": False, "reason_code": "bad_json", "reason": "粘贴的内容不是 JSON 对象"}

    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    st = license_status(path=tmp, public_key=public_key, fingerprint=fingerprint)
    if not st["valid"]:
        tmp.unlink(missing_ok=True)
        return {"saved": False, **{k: st[k] for k in
                                   ("state", "reason", "reason_code", "machine")}}
    tmp.replace(target)
    st = license_status(path=target, public_key=public_key, fingerprint=fingerprint)
    return {"saved": True, **{k: st[k] for k in
                              ("valid", "state", "org", "edition", "edition_label",
                               "expires", "days_left", "machine")}}

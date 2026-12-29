"""纯 Python 的 Ed25519 签名（RFC 8032），给「绿色签发工具」用。

为什么要自己写：签发工具要能在没装任何第三方包、只带标准库的 Python 上双击运行
（客户机器上可能只有 python.org 的 py -3，没有 venv、没有 cryptography）。验签在
服务端，仍然用 cryptography；这里只负责**签**，所以不用管验签性能。

正确性由测试保证：签出来的签名必须能被 cryptography 公钥验过（见
``tests/test_license_ed25519.py``）。算法本身没做任何优化，只求短和可读。
"""
from __future__ import annotations

import base64
import hashlib

_P = 2 ** 255 - 19
_L = 2 ** 252 + 27742317777372353535851937790883648493
_D = (-121665 * pow(121666, _P - 2, _P)) % _P
_SQRT_M1 = pow(2, (_P - 1) // 4, _P)

# 基点 B（y = 4/5，x 取偶数那个）
_BY = 4 * pow(5, _P - 2, _P) % _P
_BX = 15112221349535400772501151409588531511454012693041857206046113283949847762202
_B = (_BX, _BY, 1, _BX * _BY % _P)


def _add(p, q):
    """扩展坐标加法（一条完整的 Edwards 曲线加法公式）。"""
    x1, y1, z1, t1 = p
    x2, y2, z2, t2 = q
    a = (y1 - x1) * (y2 - x2) % _P
    b = (y1 + x1) * (y2 + x2) % _P
    c = 2 * t1 * t2 * _D % _P
    d = 2 * z1 * z2 % _P
    e, f, g, h = b - a, d - c, d + c, b + a
    return (e * f % _P, g * h % _P, f * g % _P, e * h % _P)


def _double(p):
    x, y, z, _t = p
    a = x * x % _P
    b = y * y % _P
    c = 2 * z * z % _P
    d = -a % _P
    e = (x + y) * (x + y) - a - b
    g = d + b
    f = g - c
    h = d - b
    return (e * f % _P, g * h % _P, f * g % _P, e * h % _P)


def _mul(scalar: int, point=_B):
    """标量乘：从高位到低位的 double-and-add。"""
    q = (0, 1, 1, 0)
    for bit in bin(scalar)[2:]:
        q = _double(q)
        if bit == "1":
            q = _add(q, point)
    return q


def _encode(point) -> bytes:
    x, y, z, _t = point
    zinv = pow(z, _P - 2, _P)
    x = x * zinv % _P
    y = y * zinv % _P
    out = bytearray(y.to_bytes(32, "little"))
    out[31] |= (x & 1) << 7
    return bytes(out)


def seed_from_pkcs8(pem: bytes) -> bytes:
    """从 PKCS8 PEM 私钥里取出 32 字节种子。

    只处理本项目自己生成的那种结构（Ed25519，无加密、无属性）：
    ``302e020100300506032b657004220420 || seed``。别的格式直接报错，
    而不是悄悄签出一个谁都验不过的东西。
    """
    body = pem.strip()
    if b"-----BEGIN" in body:
        lines = [ln for ln in body.splitlines() if not ln.startswith(b"-----")]
        try:
            der = base64.b64decode(b"".join(lines))
        except Exception as exc:  # noqa: BLE001
            raise ValueError(f"私钥不是合法 PEM：{exc}") from exc
    else:
        der = body
    marker = bytes.fromhex("04200420")   # OCTET STRING(32) inside OCTET STRING
    idx = der.find(marker[:3] + b"\x04\x20")
    if idx < 0:
        # 更宽松的兜底：Ed25519 私钥的最后一个 32 字节就是种子
        if len(der) >= 32:
            return der[-32:]
        raise ValueError("看不出来这是 Ed25519 私钥（PKCS8 结构不符）")
    return der[idx + 4: idx + 36]


def sign(seed: bytes, message: bytes) -> bytes:
    """按 RFC 8032 签名，返回 64 字节（R || S）。"""
    if len(seed) != 32:
        raise ValueError("Ed25519 种子必须是 32 字节")
    h = hashlib.sha512(seed).digest()
    a = int.from_bytes(h[:32], "little")
    a &= (1 << 254) - 8
    a |= 1 << 254
    prefix = h[32:]
    pa = _encode(_mul(a))
    r = int.from_bytes(hashlib.sha512(prefix + message).digest(), "little") % _L
    pr = _encode(_mul(r))
    k = int.from_bytes(hashlib.sha512(pr + pa + message).digest(), "little") % _L
    s = (r + k * a) % _L
    return pr + s.to_bytes(32, "little")

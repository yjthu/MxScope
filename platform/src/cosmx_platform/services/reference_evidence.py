# -*- coding: utf-8 -*-
"""报告前的「参考证据」自动计算：B 同平台 profile 核对 + C 生成模型后验。

为什么不写进分析流水线（远程）：
  * 两者都只读联合对象/p1 的 h5ad，而 h5ad 在同步后就在本机，远程跑反而要多传数据；
  * 它们不进裁决，失败不该拖垮整条流水线——报告是最终产物，宁可少一节。

前提：`config/ref_profiles/` 里有厂商导出的 profile CSV（`*_1k.profiles.csv` 之类）。
没有就不做，报告里对应小节自然消失，不会出现空表。

脚本本身仍是 `scripts/ref_check.py` 与 `scripts/posterior_typing.py`（可单独重跑），
这里只是按任务调用它们，避免把两套实现写两遍。
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path
from typing import Any

from cosmx_platform.config import get_settings


def profiles_dir() -> Path:
    return Path(get_settings().config_dir) / "ref_profiles"


def _panel_size_of(name: str) -> int:
    """从文件名里的 `_1k` / `_6k` / `_WTx` 猜 panel 规模；猜不出返回 0。"""
    m = re.search(r"_(\d+)k\b", name, re.I)
    if m:
        return int(m.group(1)) * 1000
    return 0


def pick_profiles(tissue: str, n_panel: int = 0) -> Path | None:
    """按组织与 panel 规模挑一份 profile。

    组织匹配用文件名（`Kidney_1k` → kidney），panel 规模取最接近的：两者都只是
    挑输入，不参与结论。组织已登记但目录里没有同组织 profile 时返回 None——
    宁可不做，也不用别的组织的 profile 硬套（挑错了会满篇错标签）。
    """
    d = profiles_dir()
    if not d.is_dir():
        return None
    cands = sorted(d.glob("*.profiles.csv"))
    if not cands:
        return None
    tk = str(tissue or "").strip().lower()
    if tk:
        same = [p for p in cands if tk in p.name.lower()]
        if not same:
            # 没有同组织 profile 就明确不做（返回 None → 报告不渲染这一节）。
            # 不能退回「按 panel 规模挑一份别的组织的」：Phase 0 实测把
            # Kidney_1k 套到 6K 人脑上，每个脑簇都被判成「Thick ascending limb
            # of Loop of Henle」，数字看着像结果、其实是错组织的硬匹配。
            return None
        cands = same
    if n_panel:
        cands.sort(key=lambda p: abs((_panel_size_of(p.name) or n_panel) - n_panel))
    return cands[0]


def panel_size(h5: str | Path | None) -> int:
    """读 h5ad 的基因数（backed 模式只读元数据，不加载矩阵）。

    不要用 h5py 直接读 ``var``：anndata 把分类索引存成 group（categories/codes），
    按 ``var["gene"]`` 取长度会拿到 group 而不是数据集。
    """
    if not h5:
        return 0
    try:
        import anndata as ad

        a = ad.read_h5ad(str(h5), backed="r")
        try:
            return int(a.n_vars)
        finally:
            if getattr(a, "file", None) is not None:
                a.file.close()
    except Exception:  # noqa: BLE001 - 维数只用于挑 profile，失败返回 0
        return 0


def run_checks(run_id: str, run_dir: Path, tissue: str = "",
               n_panel: int = 0, timeout: int = 900) -> dict[str, Any]:
    """依次跑 B、C 两个脚本；返回每步的状态，不抛异常。

    单步失败只记录原因：报告会少一节，但不会因为「参考核对没跑成」而失败。
    """
    out: dict[str, Any] = {"profile": "", "B": "skipped", "C": "skipped"}
    prof = pick_profiles(tissue, n_panel)
    if not prof:
        out["B"] = out["C"] = "no_profile"
        return out
    out["profile"] = prof.name

    scripts = Path(__file__).resolve().parents[3] / "scripts"
    jobs = (("B", "ref_check.py"), ("C", "posterior_typing.py"))
    for key, script in jobs:
        exe = scripts / script
        if not exe.is_file():
            out[key] = f"missing:{script}"
            continue
        try:
            proc = subprocess.run(  # noqa: S603 - 固定脚本、参数由本模块拼
                [sys.executable, str(exe), "--run-id", run_id,
                 "--profiles", str(prof)],
                capture_output=True, text=True, timeout=timeout, cwd=str(scripts.parent),
            )
            if proc.returncode == 0:
                out[key] = "ok"
            else:
                tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-1:]
                out[key] = f"failed: {tail[0][:120] if tail else proc.returncode}"
        except subprocess.TimeoutExpired:
            out[key] = f"timeout:{timeout}s"
        except OSError as exc:
            out[key] = f"error: {exc}"
    return out

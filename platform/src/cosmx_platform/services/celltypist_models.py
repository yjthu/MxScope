"""本地 CellTypist 模型登记。

为什么需要这一层

官方库只有 60 来个模型，1K panel + 特殊组织（胃、肾、脑亚区）经常一个都对不上，
``atlases`` 只能降级到「仅免疫区室」甚至 ``level=0``。用户手里若有自训练的
CellTypist 模型，接进来就能把注释做对。

⚠️ 安全边界（必须写在代码里，不能只写在文档里）

CellTypist 模型是 ``pickle``：**加载即执行任意代码**。所以：

* 只接受**本地模式**的上传，且只落在 ``config/celltypist_models/``（不进数据根，
  避免被当成样本数据集扫进来）；
* 只认登记过的文件（按 id 查注册表），不接受从请求里拼任意路径；
* 不做任何「填 URL 自动下载」——那等于让远端决定在本机执行什么代码。

重叠率为什么必须提前给

全转录组训练的模型对上 1K panel，重叠基因常常只有几个百分点；这种转移结果
几乎等于随机，但脚本照样会输出一堆标签。所以这里在**跑之前**就把重叠数、
重叠率和「不可用」判定算出来，让用户先看到再决定。
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import time
import uuid
from pathlib import Path
from typing import Any

from cosmx_platform.config import get_settings

# 自定义模型的兼容性检查门槛；转移脚本本身只跳过零重叠模型，
# 其余可用性由报告层的覆盖率/置信度门槛把关
MIN_OVERLAP_GENES = 20
MIN_OVERLAP_RATIO = 0.03       # 与 panel 基因数的比值

_SAFE = re.compile(r"[^A-Za-z0-9_.\-]+")


def models_dir() -> Path:
    d = Path(get_settings().config_dir) / "celltypist_models"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _registry_path() -> Path:
    return models_dir() / "registry.json"


def _read_registry() -> list[dict[str, Any]]:
    p = _registry_path()
    if not p.is_file():
        return []
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        return [r for r in data if isinstance(r, dict) and r.get("id")]
    except Exception:      # noqa: BLE001 - 坏注册表当成空，不要让整个页面挂掉
        return []


def _write_registry(rows: list[dict[str, Any]]) -> None:
    _registry_path().write_text(
        json.dumps(rows, ensure_ascii=False, indent=2), encoding="utf-8")


def list_models() -> list[dict[str, Any]]:
    """登记过的模型；文件被手工删掉的条目标记为 missing。"""
    out = []
    for r in _read_registry():
        f = models_dir() / str(r.get("file") or "")
        item = dict(r)
        item["exists"] = f.is_file()
        out.append(item)
    return out


def get_model(model_id: str) -> dict[str, Any] | None:
    for r in list_models():
        if r["id"] == model_id:
            return r
    return None


def model_path(model_id: str) -> Path:
    """按 id 取路径：只认注册表里的文件，杜绝路径拼接穿越。"""
    r = get_model(model_id)
    if not r:
        raise ValueError("模型不存在")
    p = (models_dir() / str(r["file"])).resolve()
    root = models_dir().resolve()
    if root not in p.parents or not p.is_file():
        raise ValueError("模型文件已不存在（可能被手工删除）")
    return p


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _inspect(p: Path) -> dict[str, Any]:
    """读出模型的 feature 数与细胞类型数。

    这是唯一一次真正 ``pickle.load``：文件已经落在受信目录、由本机用户上传，
    但仍然只做「读属性」，不调用任何模型方法。
    """
    try:
        from celltypist import models as ct_models

        m = ct_models.Model.load(model=str(p))
        features = [str(x) for x in getattr(m, "features", [])]
        types = [str(x) for x in getattr(m, "cell_types", [])]
        return {"n_features": len(features), "features": features,
                "n_cell_types": len(types), "cell_types": types[:60]}
    except Exception as exc:      # noqa: BLE001 - 读不出属性就只登记文件
        return {"n_features": 0, "n_cell_types": 0,
                "inspect_error": f"{type(exc).__name__}: {exc}"}


def save_upload(zip_path: Path, filename: str,
                note: str = "") -> dict[str, Any]:
    """把一个 .pkl 收进受信目录并登记。

    Args:
        zip_path: 已经落盘的上传文件（调用方用流式写盘，避免大文件进内存）。
        filename: 原始文件名，用来生成展示名。
        note: 备注（比如训练组织、来源）。

    Raises:
        ValueError: 不是 .pkl / 文件为空 / 同名且内容不同。
    """
    zip_path = Path(zip_path)
    name = Path(filename or zip_path.name).name
    if not name.lower().endswith(".pkl"):
        raise ValueError("只接受 CellTypist 的 .pkl 模型文件")
    if not zip_path.is_file() or zip_path.stat().st_size == 0:
        raise ValueError("文件为空")

    digest = _sha256(zip_path)
    rows = _read_registry()
    for r in rows:
        if r.get("sha256") == digest:
            # 同一个文件重复上传：直接复用，不产生第二份
            r["exists"] = True
            return dict(r)

    mid = uuid.uuid4().hex[:10]
    safe = _SAFE.sub("_", name)[:80]
    stored = f"{mid}_{safe}"
    dest = models_dir() / stored
    shutil.move(str(zip_path), str(dest))

    info = _inspect(dest)
    rec = {
        "id": mid,
        "name": name,
        "label": (Path(name).stem or name)[:60],
        "file": stored,
        "bytes": dest.stat().st_size,
        "sha256": digest,
        "uploaded_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "note": note[:200],
        "n_features": int(info.get("n_features") or 0),
        "n_cell_types": int(info.get("n_cell_types") or 0),
        "cell_types": info.get("cell_types") or [],
    }
    if info.get("inspect_error"):
        rec["inspect_error"] = info["inspect_error"]
    rows.append(rec)
    _write_registry(rows)
    return rec


def delete_model(model_id: str) -> dict[str, Any]:
    rows = _read_registry()
    keep, gone = [], None
    for r in rows:
        if r.get("id") == model_id:
            gone = r
        else:
            keep.append(r)
    if not gone:
        raise ValueError("模型不存在")
    p = models_dir() / str(gone.get("file") or "")
    if p.is_file():
        p.unlink()
    _write_registry(keep)
    return {"deleted": model_id}


def overlap(model_id: str, genes: list[str]) -> dict[str, Any]:
    """模型 feature 与 panel 基因的重叠情况。

    ``usable`` 的判据与脚本里一致：重叠基因数 ≥ 20 且占 panel 的比例 ≥ 3%。
    低于这个线跑出来的东西是噪声，界面应当直接标红而不是让人跑完再看。
    """
    r = get_model(model_id)
    if not r:
        raise ValueError("模型不存在")
    feats = [str(x).upper() for x in (r.get("features") or [])]
    if not feats and model_path(model_id).is_file():
        feats = [str(x).upper() for x in
                 (_inspect(model_path(model_id)).get("features") or [])]
    panel = [str(g).upper() for g in genes if str(g).strip()]
    inter = sorted(set(feats) & set(panel))
    n_panel = max(1, len(panel))
    ratio = len(inter) / n_panel
    usable = len(inter) >= MIN_OVERLAP_GENES and ratio >= MIN_OVERLAP_RATIO
    reason = ""
    reason_en = ""
    if not usable:
        reason = (f"与当前 panel 只重叠 {len(inter)} 个基因"
                  f"（{ratio:.1%}），低于门槛 {MIN_OVERLAP_GENES} 个 / "
                  f"{MIN_OVERLAP_RATIO:.0%}；这份模型在这个 panel 上给不出可信标签。")
        reason_en = (f"Only {len(inter)} genes overlap the current panel ({ratio:.1%}), below the "
                     f"threshold of {MIN_OVERLAP_GENES} genes / {MIN_OVERLAP_RATIO:.0%}; this model "
                     "cannot give reliable labels on this panel.")
    return {
        "model_id": model_id,
        "n_model_features": len(feats),
        "n_panel_genes": len(panel),
        "n_overlap": len(inter),
        "overlap_ratio": round(ratio, 4),
        "usable": bool(usable),
        "reason": reason,
        "reason_en": reason_en,
        "overlap_genes": inter[:200],
        "n_cell_types": int(r.get("n_cell_types") or 0),
    }

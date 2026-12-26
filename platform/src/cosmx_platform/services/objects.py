"""主分析对象定位。

单样本流程下主对象是主样本的 ``p1/adata_p1.h5ad``；启用整合后主对象是联合矩阵
``integration/adata_integrated.h5ad``（含批次校正后的嵌入、联合 Leiden 与 UMAP）。

所有「要读一份带表达的细胞表」的地方都走这里，避免有的模块读 p1、有的读联合对象，
出现同一份报告里簇号对不上的情况。
"""
from __future__ import annotations

import json
from pathlib import Path

JOINT_REL = Path("integration") / "adata_integrated.h5ad"
PRIMARY_REL = Path("p1") / "adata_p1.h5ad"


def integration_mode(run_dir: str | Path) -> str:
    """这份任务是怎么整合的：``first``（整合在聚类之前）/``late``（事后整合）/``none``。

    只看文件在不在是不够的：旧的「逐样本聚类 + 事后整合」任务也有
    ``integration/adata_integrated.h5ad``，但它的注释、裁决、报告全部基于主样本
    p1，联合对象只是附加产物。把联合对象当主对象会让注释跑在 scale 过的矩阵上，
    marker 阈值与检出率全部失真。
    """
    d = Path(run_dir)
    s: dict = {}
    try:
        s = json.loads((d / "integration" / "integration_summary.json")
                       .read_text(encoding="utf-8"))
    except (OSError, ValueError):
        s = {}
    if str(s.get("status") or "") != "ok":
        return "none"
    if str(s.get("flow") or "") == "integration_first":
        return "first"
    # 老产物没有 flow 字段；新脚本会额外写 provenance.json（事后整合不会写）
    if (d / "integration" / "provenance.json").is_file():
        return "first"
    return "late"


def master_h5ad(run_dir: str | Path) -> Path:
    """整合在前的任务用联合矩阵，其余（无整合 / 事后整合）用主样本矩阵。"""
    d = Path(run_dir)
    if integration_mode(d) == "first":
        joint = d / JOINT_REL
        if joint.is_file():
            return joint
    return d / PRIMARY_REL


def join_posix(run_dir: str | Path, rel: str | Path) -> str:
    """把运行目录与相对路径按 POSIX 规则拼成字符串。

    远程模式下 run_dir 是 Linux 路径（/data/...），用 Windows 的 Path 拼接会
    产出 ``\\data\\...`` 反斜杠串传给远端脚本（实测 annotate 报 FileNotFound）。
    """
    base = str(run_dir).replace("\\", "/").rstrip("/")
    tail = str(rel).replace("\\", "/").lstrip("/")
    return f"{base}/{tail}"


def master_h5ad_remote(run_dir: str | Path, integrated_first: bool = False) -> str:
    """分析主机上的主对象 POSIX 路径（远程模式用：不做本地文件系统检查）。

    本地模式用 ``master_h5ad``（按本地盘上是否存在联合矩阵与 integration_mode
    决定）；远程模式下本地盘看不到远端联合矩阵，由调用方按「整合是否已成功
    跑过」决定 integrated_first。
    """
    rel = JOINT_REL if integrated_first else PRIMARY_REL
    return join_posix(run_dir, rel.as_posix())


def has_master(run_dir: str | Path) -> bool:
    return master_h5ad(run_dir).is_file()

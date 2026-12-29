# -*- coding: utf-8 -*-
"""扩展模块共用的矩阵取值与稠密化工具。

为什么需要：扩展模块读的是「任务的主对象」，而主对象有两种形态，取决于任务
怎么跑：

* 单样本（p1）：``X`` 是 log-normalized（0–8），**没有 counts 层**；
* 整合任务：``X`` 是 z-score（−4 到 +9），原始计数在 ``layers['counts']``。

模块原本一律 ``a.X``，于是整合任务上要么 ``log1p(-4)`` 报 invalid、要么
Moran's I / 差异倍数算在 z-score 上（数值还能出来，但含义全错）。统一走
``expr_matrix()``：**有 counts 层就用 counts，没有才用 X**——这与主线的口诀
一致（「原始计数在哪就读哪」）。
"""
from __future__ import annotations

import numpy as np


def expr_matrix(a):
    """返回用于表达量计算的矩阵：优先 ``layers['counts']``，其次 ``X``。

    支持 backed 读取：backed 时返回的是 h5py Dataset，切片仍按需读取，不会把
    整张矩阵拉进内存。
    """
    layers = getattr(a, "layers", None)
    try:
        if layers is not None and "counts" in layers:
            return layers["counts"]
    except (KeyError, TypeError):
        pass
    return a.X


def as_dense(x):
    """稀疏 / 稠密 / backed 取出的 ndarray 统一转成 numpy 数组。

    模块里原本直接 ``x.todense()``，遇到稠密数据就 AttributeError（整合对象
    是稠密写出的），实测就是这么崩的。
    """
    return x.todense() if hasattr(x, "todense") else x


def row_sums(x, block: int = 20000) -> np.ndarray:
    """每行的和；backed 的 h5py Dataset 没有 ``.sum()``，分块算。"""
    if hasattr(x, "sum"):
        return np.asarray(x.sum(axis=1)).ravel().astype(float)
    n = int(x.shape[0])
    step = max(int(block), 1000)
    out = np.zeros(n, dtype=float)
    for s in range(0, n, step):
        out[s:s + step] = np.asarray(x[s:s + step]).sum(axis=1)
    return out

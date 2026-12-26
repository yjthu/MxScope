# 第三方组件与许可

本软件自身以 **GPL-3.0-or-later** 开源（见 `LICENSE` 与 `NOTICE.md`），**依赖**的
第三方组件各自适用其原许可。下面列出主要组件与许可证类型，便于合规评估。

> **English summary**: MxScope itself is released under **GPL-3.0-or-later** (see
> `LICENSE` and `NOTICE.md`). Its dependencies keep their own licences. The Windows
> offline installer redistributes them (bundled Python runtime + site-packages),
> notably leidenalg (GPL-3.0-or-later), igraph (GPL-2.0-or-later), harmonypy
> (GPL-3.0+), paramiko (LGPL-2.1) and a few MPL-2.0 packages. MxScope's own
> GPL-3.0-or-later licence is compatible with the bundled GPL libraries; closed-source
> editions must replace those libraries (see below).

> 许可类型以各项目仓库中的 `LICENSE` 文件为准；本表不构成法律意见。

## 运行平台（Web 层，随安装脚本由 pip 安装）

| 组件 | 用途 | 许可 |
|---|---|---|
| fastapi | HTTP 接口 | MIT |
| uvicorn | ASGI 服务器 | BSD-3-Clause |
| pydantic / pydantic-settings | 配置与校验 | MIT |
| jinja2 | 报告模板 | BSD-3-Clause |
| httpx | HTTP 客户端 | BSD-3-Clause |
| PyYAML | 配置解析 | MIT |
| paramiko | SSH（远程分析） | LGPL-2.1（动态调用） |

## 分析层（由 `install.sh` / `install-analysis` 从公共仓库安装）

| 组件 | 用途 | 许可 |
|---|---|---|
| numpy / scipy / pandas | 数值与表格 | BSD-3-Clause |
| scikit-learn | 降维、聚类、近邻 | BSD-3-Clause |
| scikit-image | 图像处理 | BSD-3-Clause |
| matplotlib | 出图 | PSF/BSD 兼容（Matplotlib License） |
| h5py / tifffile / imagecodecs | HDF5、TIFF 读写 | BSD-3-Clause |
| opencv-python-headless | 分割轮廓可视化 | Apache-2.0 |
| anndata / scanpy | 单细胞数据结构与流程 | BSD-3-Clause |
| umap-learn / pynndescent / numba | UMAP 与加速 | BSD-3-Clause / BSD-2-Clause |
| leidenalg | Leiden 聚类 | GPL-3.0 |
| igraph | 图算法（leidenalg 依赖） | GPL-2.0-or-later |
| celltypist | 参考图谱标签转移 | MIT |
| harmonypy | 多样本整合（Harmony 批次校正） | GPL-3.0 |

**GPL / LGPL 组件的分发说明**：

- MxScope 以 **GPL-3.0-or-later** 开源，与随包分发的 GPL 组件（`leidenalg`、
  `igraph`、`harmonypy`）兼容；这些组件保持未修改，各许可文本位于对应
  `*.dist-info` 目录，源码可从上游仓库获取。
- 演示版（只读）仅含 Web 层依赖，不含上述分析组件。
- 闭源商业交付如需替换 GPL 组件：`leidenalg`（及 `igraph`）对应 Leiden 聚类，
  `harmonypy` 对应多样本整合，`paramiko` 为纯 Python 的 SSH 客户端，可按需替换为
  兼容实现。

## 可选「细胞分割补丁包」（默认不随主安装包分发）

安装 `MxScope-SegPatch-<版本>.exe` 后，以下组件会叠加到主程序目录（torch CPU +
Cellpose-SAM + `models/cpsam_v2` 权重，约 +1.7 GB）。它们各自适用原许可；由于本软件
整体为 GPL-3.0-or-later，这些组件（含 LGPL）与本软件兼容：

| 组件 | 用途 | 许可 |
|---|---|---|
| torch（CPU） | 模型推理 | BSD-3-Clause / Apache-2.0（含 LLVM exception） |
| torchvision | 图像预处理（cellpose 依赖） | BSD-3-Clause |
| cellpose | 细胞分割（Cellpose-SAM） | BSD-3-Clause |
| segment-anything | SAM 主干（cellpose 依赖） | Apache-2.0 |
| fastremap | 标签重映射（cellpose 依赖） | LGPL-3.0 |
| fill-voids | 孔洞填充（cellpose 依赖） | LGPL-3.0-or-later |
| roifile | ROI 读写（cellpose 依赖） | BSD-3-Clause |
| `models/cpsam_v2` | Cellpose-SAM 权重（离线加载） | 随 Cellpose 4 官方发布；引用 Cellpose-SAM 论文（Pachitariu & Stringer） |

> Cellpose-SAM 在 CPU 上较慢（一个 1600×1000 视野数分钟）；模块的「自动」后端在
> 无 GPU 时不会自动选它，要用 SAM 分割请在模块参数里选「强制 Cellpose」。

## 随包分发的前端资源

| 组件 | 位置 | 许可 |
|---|---|---|
| plotly.js（`plotly.min.js`，随包分发） | `platform/src/cosmx_platform/static/` | MIT |
| 前端自研代码（`app.html`、`i18n.js`） | 同上 | 本软件自身许可 |

> plotly.js 是本软件随包分发的第三方前端库（离线出图，不依赖 CDN），按 MIT 许可分发，
> 保留其版权与许可声明即可。

## 数据与参考图谱

- 演示数据来自 Zenodo 公开记录（23928600、15933208、8333281、20413197），均为
  **CC-BY 4.0**；署名与许可见 `DATA-SOURCES.md` 与 `NOTICE.md`。正式分析请使用
  自己的数据。
- RNA × 蛋白联合演示使用同一张 WTx FFPE 切片的真实 RNA 与蛋白配对数据（见 `DATA-SOURCES.md`）。
- CellTypist 参考模型由用户自行下载或在安装后按文档获取；模型本身适用其发布方的
  许可与引用要求，本软件不代为分发。

## 引用

若在论文中使用本软件，建议注明软件名称、版本与项目地址（见 `NOTICE.md`）；方法学
部分请同时引用所用第三方工具（scanpy、CellTypist、Leiden 等）的原始文献。

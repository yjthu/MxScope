# MxScope 授权与声明（NOTICE）

> 著作权人：清华大学细胞影像平台（Imaging Core Facility of Tsinghua University）
> 联系：yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170
> 生效日期：2026-12-15
> English: see [LICENSE.en](LICENSE.en)

## 一、开源许可

MxScope（含 `platform/` 与 `code/` 目录下的全部源代码、脚本、模板与文档，下称
「本软件」）是**自由软件**：你可以依据自由软件基金会发布的 **GNU 通用公共许可协议
第 3 版（或任何更新版本）** 对本软件进行再分发和/或修改，即
**GPL-3.0-or-later**（SPDX: `GPL-3.0-or-later`）。

- 完整许可条款见 [`LICENSE`](LICENSE)（GNU GPL v3 正式文本）；
- 本软件按「现状」提供，不附带任何明示或默示担保（无担保）；详见 GPL 第 15、16 条；
- **任何人——包括企业——都可以免费使用、修改与分发本软件**，无需向著作权人付费，
  只需遵守 GPL：再分发时（含修改版、集成进产品后的分发）须提供对应源代码、保留
  著作权与许可声明，且不得附加额外限制；
- 在论文、报告等成果中使用本软件时，建议注明名称、版本号，并按 `THIRD-PARTY.md`
  引用所用第三方工具。

## 二、商业许可与商业服务（付费、可选）

商业收费**不是**使用本软件的前提，而是面向有额外需求的客户的可选服务。以下情形
可考虑选购商业许可或商业服务（详见 [`LICENSE-COMMERCIAL.md`](LICENSE-COMMERCIAL.md)）：

- 希望以**闭源/专有方式**集成或再分发、不愿承担 GPL 开源义务（OEM、嵌入仪器软件等）；
- 需要官方提供的 **SLA、技术支持、部署培训、定制开发**；
- 需要官方签发、带 30 天试用的**商业版安装包**与版本更新。

商业许可只覆盖许可方自有代码；随包的第三方 GPL 组件（`leidenalg`、`igraph`、
`harmonypy`）不归许可方所有，闭源交付需按 GPL 处理或替换为兼容实现（许可方可协助）。

> 官方安装包内置 30 天试用与离线授权文件功能；源代码同样以 GPL-3.0-or-later 提供，
> 可依法使用、修改与分发。

## 三、第三方组件

本软件随 Windows 离线安装包分发若干第三方开源组件，它们各自适用原许可。
其中 `leidenalg`、`igraph`、`harmonypy` 与本软件自身的 GPL-3.0-or-later 兼容；
`paramiko` 为 LGPL-2.1；另有少量 MPL-2.0 组件。完整清单、用途与许可文本位置见
[`THIRD-PARTY.md`](THIRD-PARTY.md)。

## 四、演示数据来源与署名

演示快照使用 Zenodo **CC-BY 4.0** 公开记录与 Bruker CosMx 公开数据集；
Bruker 数据集再分发或商业使用前请核对官方条款。来源与署名见下表及
[`DATA-SOURCES.md`](DATA-SOURCES.md)：

| 演示数据 | 来源 | 许可 |
|---|---|---|
| `kidney_tumor6`、`kidney_tumor14`、`audit_rna` | [Zenodo 23928600](https://zenodo.org/records/23928600) | CC-BY 4.0 |
| 小鼠结肠 `mouse_colon` / `d4_integrated_full` | [Zenodo 15933208](https://zenodo.org/records/15933208) | CC-BY 4.0 |
| 人胃黏膜 `gastric_F001…` | [Zenodo 8333281](https://zenodo.org/records/8333281) | CC-BY 4.0 |
| 蛋白演示（SAHA 等指标，`protein_demo`） | [Zenodo 20413197](https://zenodo.org/records/20413197) | CC-BY 4.0 |
| 皮层 6K（`cortex6k_full`） | Bruker CosMx Human Frontal Cortex FFPE 公开数据集 | Bruker 公开数据集（再分发前核对官方条款） |
| 乳腺 WTx + 蛋白（`breast_wtx_full_srv5`、`breast_wtx_p10_r15e`、`breast_protein_p10`） | Bruker CosMx Human Breast FFPE Multiomic 公开数据集 | Bruker 公开数据集（同上） |

演示中的 RNA×蛋白联合分析 `2a71cf941c52` 来自同一张 WTx FFPE 切片的真实 RNA 与蛋白配对数据。
完整说明见 [`DATA-SOURCES.md`](DATA-SOURCES.md)。

## 五、其他

- 中英文文本不一致时，以中文版本为准；`LICENSE` 为 GPL 官方英文文本，两者法律
  含义一致，GPL 文本以 GNU 发布原文为准。
- 本文不构成法律意见。

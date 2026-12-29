# 演示数据来源与署名（DATA SOURCES）

> 用于说明演示数据来源并履行 CC-BY 4.0 署名义务。
> English summary: demo datasets come from public Zenodo records under CC-BY 4.0
> (records 23928600, 15933208, 8333281, 20413197) and Bruker CosMx open datasets
> (Human Frontal Cortex 6K; Human Breast FFPE Multiomic WTx + 64-plex protein).
> Verify Bruker's terms before redistribution or commercial use. The RNA × protein
> joint demo (WTx 10-FOV) is a real same-slide pairing.

## 一、公开数据集（CC-BY 4.0）

| 演示数据 / 任务 | 来源（Zenodo） | 说明 | 许可 |
|---|---|---|---|
| `kidney_tumor6`、`audit_rna` | [记录 23928600](https://zenodo.org/records/23928600) | 肾移植相关细胞癌 CosMx 1K panel（*Fusion-driven oncogenic programs shape the immune landscape in translocation RCC*, Nat Commun 17:10191）；`audit_rna` 为同一数据的质控示例 | CC-BY 4.0 |
| `kidney_tumor14` | [记录 23928600](https://zenodo.org/records/23928600) | 同上研究的第二份样本，用于双样本整合/空间邻域演示 | CC-BY 4.0 |
| `mouse_colon_cosmx` | [记录 15933208](https://zenodo.org/records/15933208) | 小鼠结肠 CosMx（Weill Cornell） | CC-BY 4.0 |
| `gastric_F001…` | [记录 8333281](https://zenodo.org/records/8333281) | 人胃黏膜 CosMx（Cell Reports） | CC-BY 4.0 |
| 蛋白演示样本（`protein_demo`） | [记录 20413197](https://zenodo.org/records/20413197) | CosMx protein 64-plex 标准化指标（SAHA 等） | CC-BY 4.0 |
| `mouse_colon`（`d4_integrated_full`，10 只小鼠） | [记录 15933208](https://zenodo.org/records/15933208) | 小鼠结肠 AOM/DSS 模型 CosMx 1K，10 鼠（5 HET / 5 KO） | CC-BY 4.0 |
| `cortex_6k`（`cortex6k_full`） | Bruker CosMx Human Frontal Cortex FFPE 公开数据集，直链 `https://smi-public.objects.liquidweb.services/6k_release/flatFiles.zip`；来源页见 [Bruker FFPE datasets](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/) | 人额叶皮层 FFPE，6K Discovery（分析 panel 6,278 基因）；演示用 188,686 细胞全量结果 | Bruker 公开数据集（再分发/商业使用前请核对官方条款并保留来源） |
| `breast_wtx_full` / `breast_wtx_p10` / `breast_protein_p10`（WTx + 蛋白） | Bruker CosMx Human Breast FFPE Multiomic 公开数据集（来源页 <https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/cosmx-human-multiomic-breast-dataset/>；扁平表 `Flatfiles_RNA.zip` / `Flatfiles_Protein.zip`） | 同一张 FFPE 切片：WTx 全转录组 RNA（152,451 细胞）+ 64-plex 蛋白（153,839 细胞 / 108 FOV）；演示含全量 RNA 与 10-FOV 配对联合分析 | Bruker 公开数据集（同上） |

**署名格式建议**：`Data: Zenodo record <ID> (CC-BY 4.0), https://zenodo.org/records/<ID>`。
完整研究请连同原始论文一并引用；各记录的作者与引用格式以 Zenodo 页面为准。

## 二、RNA × 蛋白联合演示

演示快照中的联合分析 `2a71cf941c52` 使用同一张 WTx FFPE 切片的真实配对数据：Bruker WTx 10-FOV RNA（`breast_wtx_p10_r15e`，11,153 细胞）与真实蛋白任务 `4950e40b6af0`（`breast_protein_p10`，12,010 细胞）按细胞配对（匹配 11,153，coverage 1.0）。

## 三、不包含的内容

演示快照**不含**任何未公开的临床样本或可识别个人信息；真实样本数据请由使用者
自行导入，本软件不代为上传或收集数据。

## 四、再次分发要求

若你在公开演示、论文补充材料或商业材料中再分发上述演示快照，请保留本节与
`NOTICE.md` 中的署名；各数据集的具体许可条款以 Zenodo 记录为准。

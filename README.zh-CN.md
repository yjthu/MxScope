# MxScope

**CosMx 空间转录组智能分析平台** —— 把一份导出的数据文件夹，变成带判定、证据与可执行建议的图文报告。

13 阶段 RNA 主流程 · 14 个扩展分析模块 · 64-plex 蛋白分析 · RNA × 蛋白联合分析 · 中英文界面与报告 · 对话式调参智能体。
Windows / Linux 同一份代码，可单机本地运行（子进程），也可连接 Linux 分析服务器（SSH）。

[English](README.md) · [项目主页](https://yjthu.github.io/MxScope/) · [快速上手指南（中文）](platform/快速上手指南.pdf) · [Quick Start Guide (English)](platform/Quick_Start_Guide_en.pdf)

---

## 它解决什么问题

CosMx（NanoString 空间分子成像）一次上机产出几十个 FOV、上百万细胞的表达矩阵 + 坐标 + 分割。
从这份原始数据到「这批样本能不能报、细胞构成是什么、空间上谁挨着谁」，中间是十几个互相牵制的
步骤：读入与坐标系判定、负对照质控、分割验证、聚类、marker 注释、参考图谱转移、双方法裁决、
多样本整合、稳定性网格、可报告性诊断、空间邻域、报告。

MxScope 把这套流程固定成**有顺序、有产物、有结论**的流水线，每一步都能单独重跑，
每个结论都能追到一个数字上；判定为「不可报告」时会说清是哪条闸门没过、该怎么改，
而不是给一张好看的 UMAP。

## Quick Start

### 方式一：安装包（推荐给直接使用的用户）

- **Windows**：下载 `MxScope-Setup-1.0.0.exe`，双击安装；安装时选「完整本地分析版」（可提交本地分析）
  或「演示版」（只读浏览随包演示结果）。
- **Linux**：下载 `mxscope-1.0.0-all.tar.gz`，解包后执行 `./install.sh --accept-license`，再 `./start.sh`。
- 安装包在 [Releases](https://github.com/yjthu/MxScope/releases) 页面（v1.0.0）。
- 可选补丁包：`MxScope-SegPatch-1.0.0.exe`（Cellpose 运行时与 cpsam_v2 权重，约 1.3 GB）叠装在 Windows 安装目录上，用于本地重分割；标准分析不需要。
- 启动后浏览器访问 <http://127.0.0.1:8765/>；安装器默认 30 天试用。演示版自带 5 个演示任务、
  蛋白任务与一份真实同片配对的联合分析，不提交新分析。

第一次使用请跟着《[快速上手指南](platform/快速上手指南.pdf)》（[English](platform/Quick_Start_Guide_en.pdf)）走：
放数据 → 扫描文件夹 → 分析参数 → 提交任务 → 中途确认 → 下载报告，五步即可。

### 方式二：从源码运行

```bash
git clone https://github.com/yjthu/MxScope.git
cd MxScope/platform
uv sync                                              # Web 层（不含 scanpy / cellpose）
uv run cosmx-serve                                   # 终端 1：API + 页面
uv run cosmx-worker                                  # 终端 2：后台 worker
```

打开 <http://127.0.0.1:8765/>，首次启动会生成 30 天试用凭证。

分析依赖（scanpy / anndata / celltypist 等）默认**不装**在 Web 环境里，而是通过
`config/local.yaml` 的 `analysis.python` 指向一个已有分析环境（或本机 `uv sync --extra analysis`）：

```yaml
# platform/config/local.yaml（已 gitignore，每台机器一份）
analysis:
  python: "/opt/envs/cosmx/bin/python"
  wrapper: "/opt/cosmx/code/server_run.sh"   # 设置 HDF5 锁与线程数；本机模式可留空
  code_root: "/opt/cosmx"
  remote_mode: true                          # false = 分析在本机子进程跑
  ssh_host: ""                               # remote_mode=true 时必填
  ssh_user: ""
```

### 打包发行（Windows / Linux）

`platform/release/` 是发行包模板（安装脚本与包内首页 README）；源码包与 Windows 安装器由
`platform/scripts/make_release.py`、`build_win_payload.py` 与 `deploy/windows/MxScope.iss` 生成。
详见 [platform/release/README.md](platform/release/README.md)（[English](platform/release/README.en.md)）。

## 主要能力

| 能力 | 说明 |
|---|---|
| 13 阶段主线 | ingest → reader → segmentation → qc → cluster → annotate → transfer → adjudicate → integration → stability → evaluate → spatial_neighborhood → report |
| 可报告性闸门 | 样本覆盖、坐标、schema/计数、深度、负对照、混合谱系、参考转移、裁决冲突、低深度覆盖、面积一致性、设计混杂、稳定性、期望谱系、marker 歧义等；输出 `REPORTABLE / WITH_CAVEATS / NOT_REPORTABLE`，每条未过闸门都带原因与可执行建议 |
| 注释与裁决 | marker 规则 + CellTypist 多模型参考转移，按证据强度裁决；无匹配图谱时降级 marker-only 并记录原因；宁可留空（Unresolved）也不硬猜 |
| 多样本整合 | Harmony，按 `chip_id`（上机批次）校正；跨物种拒绝、同芯片不同组织告警、设计混杂闸门（分组 vs 批次） |
| 多样本 FOV 处理 | 读取 `FOVindexing.csv` 识别每个 FOV 的样本身份（FFPE ID / Sample position / Genotype / sample_id）；扫描与上传 ZIP 自动拆分多来源目录，上传 FOV 映射表则在可编辑文本框中修改并走两段式流程：**确认拆分** → 等待提示 → 拆分结果明细 → **确认样本注册**（取消不注册、保留待确认结果；样本行显示「拆分待注册」并提供「继续注册」按钮，重新导入同一张表也可继续）。子样本按清单回读父目录 `exprMat` 并按 FOV 过滤、不复制大文件；样本表把拆分出的子样本挂在父样本下一级（行首 ▾/▸ 或点击父行展开/收起，子样本缩进），不再给子样本标注「FOV 样本 1」（仅含多个 FOV 样本的父目录显示 FOV 数量）。已注册样本不能重复注册（父样本已拆分、子样本与已注册顶层样本同名或子样本 ID 已存在都会拒绝并弹窗说明，不写映射不建目录）；不同父样本下的二级拆分子样本允许同名，内部存储 ID 自动加父样本前缀（如 `p2__A`），存储与一起分析时样本名自动区分。原目录作为容器不可提交，删除时级联清理子样本。**空间蛋白导出同步使用同一套 FOV 拆分流程**：蛋白页扫描带多样本 `FOVindexing.csv` 的目录时自动拆分；上传 FOV 样本信息表同样走两段式确认与注册（取消保留待确认结果，可点「继续注册」恢复）。蛋白子样本通过 `_fov_subset.json` 回读父目录 `proteinExpr`/`exprMat` 并按 FOV 过滤、不复制矩阵；蛋白样本表按树形显示「FOV 样本 N」与子样本徽标，父容器不可直接分析，重复注册判定与跨父同名自动前缀区分规则与 RNA 一致 |
| 任务控制与并发 | 运行中任务的按钮变为「停止」（弹窗确认、保留已写出的中间产物，跨 API/worker 进程生效；扩展分析模块同样支持）；「分析参数」面板可设并行任务数（1–8，默认串行），worker 按当前空闲内存、数据大小和 CPU 自动限流排队，并行 > 1 时收敛子进程 BLAS/OpenMP/joblib 线程数 |
| 空间分析 | 邻域（半径/近邻图、置换检验、niche 聚类）、空间感知差异（界面 vs 内部）、Moran's I、邻域富集、配体–受体通讯 |
| 蛋白与联合 | 64-plex 蛋白 QC / 分型 / 共表达 / 谱系对比；RNA × 蛋白按细胞配对或近似模式 |
| 14 个扩展模块 | FOV 拼接、低深度诊断、单视野细查、分割可视化、基因表达、通讯、注释阈值标定、空间邻域定量、空间基因、niche、差异表达、重分割、样本间差异、富集 |
| 参数稳定性 | 两条轴：推断轴（固定 min_counts 改 resolution）只有结构性翻转才降档；QC 轴（改 min_counts）只披露筛选敏感性。报告给事件表与占比区间，不把单个数值当结论 |
| 对话式调参 | 自然语言 → `IntentPatch`，校验后生成新 revision，从不覆盖旧结果；可对已有产物表格直接提问（只给命名算子，不执行任意代码） |
| 报告 | 单文件 HTML，图 base64 内嵌，离线可开；中英双语，章节一一对应（最多 15 章）；每章说明口径与读法 |
| 许可 | 开源 GPL-3.0-or-later（含商业使用均免费，须遵守 GPL）；另可选商业许可与商业服务 |

硬件建议（无需 GPU；仅 Cellpose-SAM 重分割可选加速）：演示/只读 2 核 4 GB；小数据（1K，≤10 万细胞）4–8 核 16 GB；6K/WTx 全量 8–16 核 64 GB；多用户共享 16–32 核 128 GB 起。详见快速上手指南与 `platform/README.md`。

## 文档

| 文档 | 链接 |
|---|---|
| 快速上手指南（中文） | [md](platform/快速上手指南.md) · [PDF](platform/快速上手指南.pdf) |
| 用户手册（完整功能说明） | [md](platform/用户手册.md) · [PDF](platform/用户手册.pdf) |
| Quick Start Guide (English) | [md](platform/Quick_Start_Guide_en.md) · [PDF](platform/Quick_Start_Guide_en.pdf) |
| User Manual (English) | [md](platform/User_Manual_en.md) · [PDF](platform/User_Manual_en.pdf) |
| 发行包安装、部署与演示数据 | [platform/release/README.md](platform/release/README.md) · [English](platform/release/README.en.md) |
| 数据来源与署名 | [DATA-SOURCES.md](DATA-SOURCES.md) |
| 第三方组件许可 | [THIRD-PARTY.md](THIRD-PARTY.md) |
| 安装排错与日志位置 | 指南第八节「常见问题」；日志在 `platform/runs/logs/`（`launcher.log` / `api.log` / `worker.log`） |

## 仓库结构

```
code/             分析脚本（主线 13 阶段 + 14 个扩展模块共用；远程/本机同一份）
platform/         Web 层：FastAPI + 单页前端 + 编排 + 报告模板
  config/         分层配置 base.yaml → <profile>.yaml → 环境变量
  src/            schemas / services / repositories / workers / templates / static
  release/        发行包模板（安装脚本与包内首页 README）
  scripts/        bootstrap_demo / verify_all / make_release / gen_config …
  tests/          pytest 测试
  Quick_Start_Guide_en.md/pdf   英文快速上手指南
  User_Manual_en.md/pdf        英文用户手册
  用户手册.md/pdf              中文用户手册
  快速上手指南.md/pdf           中文快速上手指南
deploy/           部署资产（发行包依赖清单、运行入口、Windows 安装器脚本与图标）
scripts/          开发辅助（引导配置、远程探测、测试）
NOTICE.md、LICENSE、LICENSE.en、LICENSE-COMMERCIAL(.en).md、THIRD-PARTY.md、DATA-SOURCES.md
```

## 测试

```bash
cd platform && uv sync && uv run pytest tests -q
```

覆盖参数白名单与下发、阶段编排、报告模板与中英文种子、前端文案一致性、仓库查询、状态目录、
授权链路、发行包资产与文档一致性。

## 引用

如果 MxScope 对你的研究有帮助，请引用本仓库（版本 1.0.0）。介绍本平台方法与基准验证的论文正在准备，
录用后此处会更新正式引用格式。

## 许可

- **开源（GPL-3.0-or-later）**：本软件是自由软件，任何人——包括企业——都可以免费
  使用、修改与分发；再分发时（含修改版、集成进产品）须按 GPL 提供对应源代码、
  保留声明、不得附加额外限制。全文见 [LICENSE](LICENSE)，授权说明见
  [NOTICE.md](NOTICE.md) / [LICENSE.en](LICENSE.en)。
- **商业收费是可选的商业许可与服务**：面向不愿承担 GPL 义务的闭源集成 / OEM、需要
  SLA 与技术支持 / 部署培训 / 定制的客户，条款见
  [LICENSE-COMMERCIAL.md](LICENSE-COMMERCIAL.md) / [LICENSE-COMMERCIAL.en.md](LICENSE-COMMERCIAL.en.md)；
  官方安装包内置 30 天试用与离线授权文件。
- 第三方组件各自适用原许可；`leidenalg` / `igraph` / `harmonypy` 为 GPL，与本软件
  GPL-3.0-or-later 兼容（闭源商业版需替换，见 [THIRD-PARTY.md](THIRD-PARTY.md)）。
- 演示数据来自 Zenodo 公开记录（CC-BY 4.0）与 Bruker CosMx 公开数据集（条款见
  [DATA-SOURCES.md](DATA-SOURCES.md)），RNA × 蛋白联合演示为真实同片配对。
- 中英文不一致时以中文版为准。

商业许可与服务咨询：清华大学细胞影像平台（Imaging Core Facility of Tsinghua University）
yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170

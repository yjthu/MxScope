# MxScope

**CosMx 空间转录组智能全流程分析平台**。原始目录 → 全自动分析 → 可下载图文报告，支持对话式调参。

## 快速开始

```bash
# 首次：创建环境（轻量 Web 栈，不含 scanpy / cellpose）
uv sync
uv pip install -e . --python .venv/Scripts/python.exe   # Windows
# 或 uv pip install -e . --python .venv/bin/python      # Linux/macOS

# 启动服务
uv run cosmx-serve

# 另一个终端启动 worker
uv run cosmx-worker
```

服务默认绑定 `127.0.0.1:8765`，不暴露公网。

### Windows 单机（无 Linux 服务器）

双击 `启动_Windows.bat` 即可：自动建 `.venv`、装依赖、生成 `config/windows.yaml`
（`remote_mode: false`，分析在本机子进程执行）、拉起 API+worker 并打开页面。
命令行等价：

```bat
环境体检.bat                                :: 只读体检
python win\launcher.py install              :: Web 层依赖
python win\launcher.py install-analysis     :: scanpy 等分析依赖
python win\launcher.py start                :: 启动（--port / --no-browser 可选）
python win\launcher.py stop                 :: 停止
```

详见 `Windows部署.md`。

## 环境分层

- 默认环境：FastAPI + Jinja2 + paramiko + numpy/pandas（读产物表要用），不含 scanpy/cellpose。
- 分析阶段通过 `config/base.yaml` 的 `analysis.python` / `wrapper` 指向已有分析环境。
- 完整独立环境：`uv sync --extra analysis`（体积数 GB，用于迁移到无现成分析环境的机器）。

## 迁移

拷贝整个 `platform/` 目录到新机器，改 `config/local.yaml`（或 Windows 下用
`python win\launcher.py config` 生成 `config/windows.yaml`）里的分析解释器路径
与数据根目录，然后 `uv sync` 即可。

## 目录

```
config/            分层配置（base/local/server + sources）
src/cosmx_platform/
  schemas/         Pydantic 配置与意图模型
  services/        编排、阶段封装、报告
  repositories/    SQLite 任务表、产物索引
  workers/         后台执行器
  templates/       Jinja2 报告模板
tests/             测试
data/              输入数据（外置）
runs/              运行产物
```

## 分析阶段（默认顺序）

```
ingest → reader → segmentation → qc → integration → cluster → annotate
       → transfer → adjudicate → stability → evaluate → spatial_neighborhood → report
```

**整合是模式，不是可选支线**：

| | 单样本模式 | 整合模式（`integration.enabled=true`） |
|---|---|---|
| QC | 主样本 | **逐样本**（`qc/<样本>/`） |
| 聚类 | `cluster`（p1 管线） | **不跑**：联合 Leiden 就是聚类结果 |
| 注释 / 转移 / 裁决 | 主样本 `p1` | **联合对象** `integration/adata_integrated.h5ad` |
| 稳定性网格 | 默认跑 | 默认**不跑**（`stability.in_integrated=true` 才跑） |
| 空间邻域 | 可开 | 多样本默认关（各样本 FOV 编号会重叠） |

其余（分割默认 `provided`、空间邻域默认关闭）不变。修订在整合模式下从 `integration`
起重跑；`cluster` 参数变化同样落到 `integration`。

## 对话调参

智能体把自然语言翻译成 `IntentPatch` JSON，通过 `POST /api/v1/runs/{id}/patch` 提交。系统校验后创建新 revision，不覆盖旧结果。

## 多样本整合

样本元数据登记在 SQLite 的 `samples` 表（界面操作）；首次启动时可从
`config/sources.example.yaml` 复制一份 `config/sources.yaml` 预置。每个样本必须声明
`chip_id`（芯片/上机批次）与 `sample_id`（生物学样本）。

整合默认按 **chip_id** 校正批次，而不是按 sample_id——同芯片不同样本的生物学差异不应被当作批次效应抹掉。

```bash
# 通过 API 指定要整合的样本
POST /api/v1/runs
{"run_id":"x","dataset_ids":["kidney_tumor6","kidney_tumor14"],
 "config":{"integration":{"enabled":true,"method":"harmony"}}}
```

系统会自动校验：同芯片分组、跨物种拒绝、同芯片不同组织给出降强度警告。

开启整合后，下游不再有「逐样本聚类」：批次校正后的联合对象是**唯一主对象**，
注释、参考转移、裁决、扩展模块与报告都基于它。报告会在聚类/整合两章写明这一点，
质控章则按样本列出各自的保留比例。

## 空间邻域分析

`config.base.yaml` 中 `spatial_neighborhood.enabled=false` 默认关闭。通过对话补丁可开启：

```json
{"patches":[{"intent":"toggle_spatial","value":true}]}
```

参数：radius_um=[30,50,100]、k_neighbors=20、n_permutations=999、confidence_filter=high_only。

## 分割（独立可选模块）

默认 `segmentation.mode=provided`：数据细胞已分割好，流水线从 QC 开始，**不重新分割**。三种模式：

| mode | 行为 | 流水线起点 |
|---|---|---|
| `provided`（默认） | 使用数据提供方分割 | reader → QC |
| `verify` | 只验证已有分割质量（面积/DAPI/polygon） | reader → segmentation → QC |
| `rerun` | Cellpose 重新分割，并与原分割做敏感性对比 | reader → segmentation → QC |

切换方式（对话补丁）：

```json
{"patches":[{"intent":"set_segmentation_mode","value":"rerun"}]}
```

样本分割来源登记在样本表里（字段 `segmentation_mode` / `segmentation_source`，
`config/sources.yaml` 的同名字段供远程脚本读取）。空间邻域分析建议在分割稳定后运行。

### 依赖原图的两个模块（分割结果可视化 / MOSAIK 重分割）

两者都要原始形态学图像。图像来源按以下顺序解析，界面上可以三选一：

1. 「图像来源」留空 → 用**当前任务的数据目录**；
2. 下拉里选一个目录 —— 列表包含数据根下的数据集、已登记的图像集，以及
   **当前任务目录与它的同级目录**（真实导出常是 csv 在一层、`<run>/RawMorphologyImages`
   在另一层，只扫数据根会让人以为「我的样本没被识别」）；
3. 点「浏览…」挑任意目录，或直接把图像目录的绝对路径粘进输入框 ——
   图像在别的盘、别的共享盘时用这条。

目录里没有 tif/png 时模块直接说明原因，不会跑出一个空结果。发行包自带
`data/image_demo/`（真实形态学图 + CellLabels + CompartmentLabels 的裁剪块，
约 4 MB），开箱即可演示这两个模块。MOSAIK 的分割后端 `auto` 只在检测到 GPU 时
才用 Cellpose-SAM：CPU 上一个视野要数分钟，此时自动改走分水岭核扩张；
需要 SAM 效果可在参数里选「强制 Cellpose」。

## 云上部署（公网演示 / 内网共享）

本机默认只监听 `127.0.0.1`，是单机版。要给别人看，同一套代码支持两种形态：

| | 内网共享 | 公网演示 |
|---|---|---|
| 地址 | `http://<服务器IP>/` | 域名 + 自动 HTTPS |
| 口令 | `COSMX_BASIC_AUTH=user:pass` | 必须设 |
| 写操作 | 允许 | `COSMX_READONLY=1` 全部 403 |
| 分析 | 起 worker + 分析镜像 | 只读镜像，不起 worker |

`deploy/cloud/` 下是一份 docker compose（API + 可选 worker + Caddy）与说明，
`cp .env.example .env` 改几行即可；Linux 非容器部署则用 `start.sh` 配
`COSMX_HOST=0.0.0.0`。两个开关也可直接用于手工启动的服务，细节见
`deploy/cloud/README.md`。云上是新机器，授权需按机构授权重签（或先用 30 天试用）。

## 任务控制、并发与 FOV 样本来源

- **停止与删除**：`RUNNING` / `REPORTING` / `WAITING_APPROVAL` 任务行只有「停止」按钮、不提供删除（其操作目的是终止运行，不是删除记录）；点「停止」弹窗确认后终止分析子进程、标 `STOPPED` 并保留已写出的产物，任务以 `STOPPED` 终态保留在列表中，之后才出现「删除」按钮。`DELETE /api/v1/runs/{run_id}` 拒绝直接删除 `RUNNING`/`REPORTING`/`WAITING_APPROVAL` 记录（409）；只有未运行任务可删除：`QUEUED` 任务点「删除」确认后直接从队列移除并删记录（无产物），也可点「停止」移出队列并标 `STOPPED`；完成/失败/已停止任务点「删除」只删平台记录（磁盘产物不删）。worker 领取前通过 `claim_queued` 原子确认仍为 `QUEUED`，已删除/已停止的排队任务不会被补跑；`update_status` 对已删除记录直接忽略，避免孤儿事件。停止是终态，后台线程晚到的状态不会把它改回 `RUNNING`/`FAILED`。扩展分析的执行记录在运行中也同样显示「停止」。
- **排队顺序**：排队中任务返回 `queue_pos`/`queue_order`，任务行显示「排队中：第 N 位」与「上移 / 下移」按钮（`POST /api/v1/runs/{run_id}/queue/move`，`{"direction":"up"|"down"}`）；调整会与相邻排队任务交换并固化为 `runs.queue_order`，worker `pending()` 按此顺序出队；新任务 `queue_order=NULL` 排在所有已定序任务之后（按 `created_at` 先进先出）。仅 `QUEUED` 可调整。
- **并行任务数**：在「分析参数」面板底部的「运行设置 → 同时运行的任务数」中设置同时运行的主分析任务数（1–8，默认 1 即串行；存入 `config/ui.json` 的 `max_parallel_runs`，也可用环境变量 `COSMX_MAX_PARALLEL` 覆盖）。worker 数秒内自动读取新值，无需重启；正在运行的任务不受影响，新提交的任务会按新的上限并行。这个值是**上限而不是保证值**：worker 每次领取任务前会按当前空闲内存、总内存的 75% 预算、CPU 核数（大中型任务占 2 个槽，较小任务占 1 个）和任务的估算内存综合判断；估算内存取自样本登记的细胞数与 panel，读不到时用本地 `exprMat` 文件大小或保守的 panel 默认值。放不下的任务保持「排队中」，严格按提交顺序等待（后面的任务不插队），等运行中的任务结束释放资源后再启动。空闲机器上单个任务即便估算超过预算也允许启动，避免队首永久等待。并行数 > 1 时，分析子进程的 `OMP_NUM_THREADS` / `OPENBLAS_NUM_THREADS` / `MKL_NUM_THREADS` / `LOKY_MAX_CPU_COUNT` 会自动限制为 `CPU 核数 ÷ 并行上限`，防止多个任务各自开满线程互相拖慢；扩展分析模块不占主任务队列名额，但同样受该线程数限制，多个重型模块建议错开启动。
- **服务器运行、本地访问**：本机默认监听 `127.0.0.1`。把整套代码放在服务器上运行、在本地浏览器访问时，在 `config/base.yaml` / profile 里设 `server.host: "0.0.0.0"`（或启动时 `COSMX_HOST=0.0.0.0`、`PORT=8765`），用 `release/start.sh` 或同时启动 `cosmx-serve` + `cosmx-worker`，然后在本地访问 `http://<服务器IP>:8765/`。内网共享建议加 `COSMX_BASIC_AUTH=user:pass`；公网请置于 HTTPS 反向代理之后。分析本身也可以留在 Linux 服务器上、平台跑在本地（`remote_mode: true`）。
- **FOV 样本来源**：导出目录包含 `FOVindexing.csv` 时，读取阶段会把每个 FOV 的 `Sample position`、`FFPE ID`、`Genotype` 解析为 `obs.fov_sample_position / fov_ffpe_id / fov_genotype / fov_sample_id`（组合键格式 `FFPE:position`），同时写入 `qc/fov_qc.csv`；一份数据含多个样本时按 `fov_sample_id` 区分，未在索引表中出现的 FOV 留空并在报告中告警。数据页样本行会显示 `FOV 样本 N` 徽标（悬停可见各样本与 FOV 数）。没有 `FOVindexing.csv` 时不会把不同样本硬当成同一个，报告会明确标注无法识别。
- **按 FOV 样本拆分目录（后台自动，无新增界面）**：扫描文件夹、上传 ZIP、导入样本表时，只要 `FOVindexing.csv`（或平台保存的手工映射 `FOVindexing_manual.csv`，优先）把 FOV 明确分到 ≥2 个样本来源，登记后自动拆分：每个有标注的样本生成独立子样本，未标注来源的 FOV 合成一个 `<原目录>__unassigned` 子样本（厂商自动索引口径；若最终只有一个样本来源则不拆）。**上传的 FOV 样本信息表（`FOVindexing_manual.csv`）走 overlap 口径**：每个样本只保留上传表 ∩ 数据 metadata 实际存在的 FOV，表内数据不存在的 FOV 忽略、无交集样本丢弃，数据里未出现在上传表的 FOV 不生成 `unassigned`、不参与分析；单样本上传表覆盖部分数据 FOV 时仍生成只含交集的子样本，覆盖全部数据时无需拆分，样本表文件可用任意文件名：CSV/TSV 由浏览器解码，Excel `.xlsx/.xlsm` 先 POST `/api/v1/datasets/sheet/parse`（标准库 zip+XML 解析，自动选最像 FOV 表的 sheet、扫描前 30 行定位表头行、返回 CSV 文本；旧版 `.xls` 返回 400 提示另存为），结果填入可编辑文本框，用户修改后再导入。列顺序不限：FOV 列支持 `FOV/FOV_ID/视野/视野编号` 等，样本列支持 `sample_id/sample_name/Sample Name/样本名称/FFPE ID+Sample position/Genotype` 等。上传前先调用 `/api/v1/datasets/fov-map/preview`（无副作用）返回交集内的样本数、FOV 数、识别到的列名、逐样本明细（含 `source_name` 原名、`sample_id` 将注册名、`sanitized`）与重名映射 `name_changes`；确认框展示原名→注册名（特殊字符 `+()空格/` 等自动替换为 `-`，冲突自动加父目录前缀），确认后才调用 `/register` 写入映射并注册，取消不改任何文件或记录。完全无交集时预览返回 `ok=false, code=no_fov_overlap` 及上传表/数据 FOV 列表（直接调用 `/register` 也会撤回映射并返回同样结构化 400），页面弹框提示并列出两边 FOV。样本名优先取索引/映射里的显式样本名（`sample_id` / `sample` 等列，经路径安全化后直接作为子样本名，重名时退回 `<原目录>__<名称>`）；没有显式样本名时沿用原规则 `<原目录>__<FFPE-Position 或 Genotype>`，未标注组固定为 `<原目录>__unassigned`。拆分产物写在各子样本目录下：带按 FOV 过滤后的 `metadata`、`fov_positions`、`FOVindexing.csv` 和 `_fov_subset.json` 清单，表达矩阵不复制（清单记录原 `exprMat` 路径，读取层按 FOV 过滤行；`reader`、`p1`、`fov_qc`、`evaluator` 与配对 RNA 读取均已支持）。子样本继承 panel / 物种 / 组织；`genotype` 取自索引表，`condition` 在原目录为空时用 genotype 填充（`unassigned` 两栏为空）。原目录保留为容器且在样本表里不可再勾选以避免混样，未标注 FOV 的细胞数会记录在子样本与 `fov_subset` 中。**FOV 样本信息表导入（界面两段式）**：上传后文本框可查看/修改 FOV 信息，主按钮自动变为「确认拆分」；点击后先弹预览（样本数、有交集 FOV 数、重名/清理映射），确认后显示「正在拆分样本」等待遮罩，调用 `/api/v1/datasets/fov-map/split` 生成子样本目录但不写样本库；拆分完成弹窗展示子样本明细（显示名、内部名、FOV 数、细胞数），点「确认样本注册」才调用 `/api/v1/datasets/fov-map/register` 写入样本库（取消则保留待确认结果，同一张表再次确认拆分可继续注册；待注册行显示「拆分待注册」与「继续注册」按钮，可按 `GET /api/v1/datasets/fov-map/pending?dataset_id=…` 再次查看待确认明细并确认注册）。待注册期间父目录在样本表中标为「拆分待注册」且不可提交，选中会被自动移除。**重复注册判定**：已拆分的父样本再次导入、候选子样本名与已注册顶层样本同名、或提交时子样本 ID 已存在，一律返回 400「不能重复注册」并弹窗说明，不写映射、不建目录；**不同父样本下的二级拆分子样本允许同名**（如 p1 下 A 与 p2 下 A 都显示为 A），内部存储 ID 自动用父样本前缀区分（`p2__A`），目录、注册表与一起分析时的样本名因而天然不冲突；**界面展示**：拆分出的子样本挂在父样本行的下一级，点击父行或行首箭头 ▾/▸ 展开/收起，子样本缩进带 └ 标记，并去掉了子样本 ID 后的「FOV 样本 1」徽标（仅多 FOV 样本的父目录显示 FOV 数量徽标）。
- **空间蛋白导出的 FOV 拆分**：与 RNA 共用拆分核心与两段式规则。空间蛋白页「扫描文件夹」遇到带多样本 `FOVindexing.csv` 的蛋白导出会自动拆分为蛋白子样本；也可先选用一个未拆分的顶层蛋白样本，再选择 FOV 样本信息表（CSV/Excel/可粘贴文本），走「预览 → 确认拆分 → 等待遮罩 → 结果弹窗 → 确认样本注册」；取消后父行显示「拆分待注册」并提供「继续注册」按钮恢复。蛋白子样本目录不含复制的表达矩阵，读取层通过 `_fov_subset.json` 从父目录解析 `proteinExpr` / `exprMat` 并按 FOV 过滤；蛋白 QC、聚类及扩展模块支持直接跑在拆分后的子样本上；蛋白样本列表树形展示（父行显示 FOV 样本数与子样本数徽标、容器锁定；子样本缩进），重复注册与跨父同名规则同 RNA（自动父前缀区分，如 `pb__A`）。接口：`POST /api/v1/protein/fov-map/preview`、`POST /api/v1/protein/fov-map/split`、`GET /api/v1/protein/fov-map/pending`、`POST /api/v1/protein/fov-map/register`。
- **匹配后的共检数据统一用 flatFiles 输入**：面向用户的数据入口只支持 CosMx flatFiles（RNA 三件套 `exprMat_file` + `metadata_file` + `fov_positions_file`，蛋白三件套 `proteinExpr_file` + `metadata_file` + `fov_positions_file`），**不提供 rds / h5ad 导入入口**，也不在平台内做跨模态细胞匹配或分割一致性判断；匹配由上游完成后按原始列布局导出 flatFiles（只裁剪为匹配后的细胞行，保留 `fov`/`cell_ID` 与坐标列、RNA 原始 counts 与负对照探针列、蛋白原始强度与同型对照列，不做归一化）。匹配后的 RNA 与蛋白分别放在两个独立目录导入，不要把原始 flatFiles 与匹配后目录混在同一扫描根下；平台按既有流程分别分析，联合分析再按两侧一致的细胞键核对。
- **手工 FOV 映射（复用「导入 metadata」按钮）**：当导出目录缺少 `FOVindexing.csv` 或索引里没有样本信息时，可准备 CSV 映射表（至少含 `FOV` 列 + 样本身份列 `sample_id`，也接受 `FFPE ID`+`Sample position`、`Genotype`），在样本表中勾选目标数据集后点「导入 metadata」。平台自动判断 CSV 类型：有 `FOV` 列且带样本列即为 FOV 映射（不需要改按钮或新增界面），其余按原有样本 metadata 表解析。映射写到该数据集的 `FOVindexing_manual.csv`（覆盖优先级高于厂商 `FOVindexing.csv`），随后触发拆分；目标也可由 CSV 里的 `dataset_id` 列给出。已有子样本时需先注销子样本再更换映射。metadata 表与 FOV 映射表可分两次各自导入，互不影响。

## 多用户共享与硬件要求

- **同一服务器实例的所有访问者共用一份数据**：同一个页面地址（同一个 `state_dir/platform.db` 与 `runs` 目录）下，任务列表、样本表、报告、扩展分析与对话记录都是共享的——每个人都能看到并可操作所有人的任务（停止/删除/修订/改样本）。平台目前没有按用户隔离的账号与权限：`COSMX_BASIC_AUTH` 只是单一共享口令（挡外人不分人），`COSMX_READONLY=1` 只让整站只读。并发任务数（`max_parallel_runs`）也是实例级全局设置。
- **需要各人只看自己的任务时**：为每人部署独立实例（各自独立的 `platform` 目录/容器/虚拟机、端口、`home`/`state_dir`、`runs` 与 `ui.json`；原始数据目录可只读共享），或使用「本机平台 + 服务器分析（`remote_mode: true`）」——后者任务库和任务列表在各自本机、互不可见，但服务器上的 `remote_runs_root` 若共用，请用不同任务名或让管理员按人分配工作目录，且并发由各本机各自调度，需自行约定避免超载。
- **硬件建议**（主流程不需要 GPU）：

| 场景 | CPU | 内存 | 磁盘（可用空间） |
|---|---|---|---|
| 演示版 / 只读浏览 | 2 核 | 4 GB | 5 GB |
| 本地单机，小数据（1K panel，≤10 万细胞） | 4–8 核 | 16 GB（最低 8 GB） | 100 GB |
| 本地单机，6K / WTx 全量（15–19 万细胞，最高 18,942 基因） | 8–16 核 | 64 GB（32 GB 最低，建议 64 GB） | 200–500 GB |
| 服务器多人共享 | 16–32 核 | 128 GB（同时 2 个大任务；4 个并行建议 256 GB） | 2 TB+ NVMe，另留备份 |

  - 内存依据平台的自动资源上限：8 GB 内存对 6K panel 自动限制约 5 万细胞；15–19 万细胞的 6K/WTx 任务建议按 32–64 GB 预留。worker 会按「总内存 × 75%」和当前空闲内存自动限制实际同时运行的任务数（例如 64 GB 机器跑 6K 全量通常同时只放行 1 个，即使把并行数设成 4），其余保持排队；估算按样本细胞数、`exprMat` 大小或 panel 默认值计算，remote 模式下看不到本地数据文件时按 panel 保守估算（6K 默认 36 GB、WTA 48 GB）。稳定性网格在单机串行，主要增加时间；整合与多个大任务并行会叠加内存。
  - 磁盘：程序与依赖约 1–2 GB；每个样本的分析产物通常 5–20 GB，6K/WTx 加稳定性网格/扩展模块可能更大，重要结果请另留备份空间；上传的大 ZIP 还需要额外临时空间。
  - GPU 仅在进行 Cellpose-SAM 重分割时能加速；没有 GPU 会自动退回分水岭核扩张（CPU 可用但慢）。其余质控、聚类、注释、空间模块均用 CPU。
  - 软件：Linux 服务器推荐 Ubuntu 22.04+ / Debian 12，Python 3.10–3.12（推荐 3.12；3.13 的 numba/leidenalg wheel 可能不全）；本地版支持 Windows 10/11；浏览器用较新的 Chrome/Edge。

## 产物与下载

三层下载入口，都是同源直链，不需要额外客户端：

| 位置 | 拿到什么 |
|---|---|
| 任务与结果 →「结果文件」 | 按阶段分组的全部中间产物，单文件下载；「打包下载 ZIP」= 整个 run 目录 |
| 扩展分析 → 模块详情面板 | 该模块最新一次运行的产物：静态图单张下载 / 全部打包 ZIP（图与表；内部 JSON 不打包） |
| 报告 | `report_r<N>.html` 可在线看，也可「下载报告」存离线单页 |

约定：

* 图片与 CSV 都带 `?download=1` 的附件头。不加时浏览器会内联打开 CSV / 图片，批量取产物很碍事。
* ZIP 会跳过 `.h5ad` / `.h5` / `.tif` / `.zarr`：这类文件动辄几个 GB，重复打包只会让下载失败，原始数据本来就在磁盘上。
* 扩展分析（FOV 校验、低深度、单视野细查、分割可视化、基因表达）的产物落在 `<run>/modules/<module>/`，随主线 ZIP 一起交付。
* 远程模式下改过 `code/` 或 `remote_scripts/` 的脚本，要先 `python scripts/upload_script.py --all`：服务器执行的是它上面那份副本，不同步就会出现「本地改了、远程结果没变」。
* **接入一个新样本目录前先预检**：`python platform/scripts/inspect_input.py --dir <目录>` 会回答「这是什么平台的导出、panel 多大、缺不缺件」并把契约写到 `ingest/manifest.json`（ingest 阶段还会再写一份到 run 目录）。接 Xenium / Atera 时只需在这里加一条探测规则和一个 reader，不必动 11 个分析阶段。
* 改过报告模板（`src/cosmx_platform/templates/report.html.j2`）的措辞后，已有任务的 `report_r<N>.html` 还是旧文案：`python platform/scripts/rerender_reports.py` 按当前模板重渲一遍即可，不重跑分析，数字不动。

## 资源自适应

`resources.max_cells_full=0` 表示按当前机器可用内存自动计算细胞上限（稀疏存储与稠密 PCA 中间量双约束取小）。迁移到其它服务器时无需改配置：内存 8 GB 时 6000 基因面板上限约 5 万细胞，900 GB 时约 341 万。

探测失败一律降级到保守值（假定 8 GB），不会因探测异常导致任务失败。

## 运行

```bash
# 终端 1：API 服务
uv run uvicorn cosmx_platform.main:app --host 127.0.0.1 --port 8765

# 终端 2：后台 worker（轮询任务表）
uv run python -m cosmx_platform.workers.worker
```

凭据放在 `.env`（已 gitignore）：`COSMX_SSH_PASSWORD=...`

## 修订（revision）与历史版本

「修订」= 同一 `run_id` 的新 revision：只重跑被配置改动影响的阶段（见
`services/revise.py` 的段→阶段映射），**输出目录不变**，被重跑阶段的同名文件
会被覆盖。为了让上一版还能查：

- 每版报告是独立文件 `report_r<N>.html`（图片内嵌，离线可看）；
- 开跑前会把上一版的小文件快照到 `<run>/_prev_r<N>/`（CSV、图、JSON 等；
  `.h5ad`/`.tif` 这类大二进制不复制，附 `SNAPSHOT.json` 说明跳过了多少）；
- 任务列表默认只显示最新版，勾选「显示历史版本」可展开每一版，历史行提供
  「报告」入口（旧版的交互结果已被覆盖，只有报告可读）；
- 「清除」会连同快照一起删掉（整个任务目录）。

换目录跑同一个任务仍然不支持：同一 run 只能有一个输出根，跨根会让预览、打包、
purge 的路径口径全部分叉。需要独立留存时用「任务名换一个」新建任务。

## 确认点

交互模式下主线在 `after_qc` / `after_integration` / `after_cluster` / `after_annotate` 暂停：

```bash
curl localhost:8765/api/v1/runs/<id>/checkpoint   # 查看产物
curl -X POST localhost:8765/api/v1/runs/<id>/approve -d '{}'  # 继续
```

暂停时产物会通过 SFTP 同步到本地 `runs/<id>/`，可直接查看 UMAP 与质控图。

## 从某个阶段重跑（改完上游产物之后）

`POST /api/v1/runs/{id}/rerun`，body `{"from_stage": "annotate", "note": "..."}`。
不新建 revision（配置没变），把同一 revision 从该阶段起重算到报告：

```bash
curl -X POST localhost:8765/api/v1/runs/<id>/rerun \
  -H 'Content-Type: application/json' \
  -d '{"from_stage":"annotate","note":"人工复核 3 簇"}'
```

起点写在 `current_stage` 的 `<stage>:rerun` 后缀里，worker 解析后 `continue` 掉前面的阶段；
报告不参与循环，跑完后自动重出。任务在 `QUEUED/RUNNING/REPORTING` 时返回 409
（worker 正拿着它）；停在确认点时允许重跑，旧确认点会自动作废。
阶段名非法或为 `report` 时返回 422（只重出报告用 `POST /runs/<id>/report`）。

界面上：结果页「人工复核」面板保存标签后会弹确认框，一次点击完成
`注释 → 参考转移 → 裁决 → 报告`；不点也可以在面板上点「重跑使其生效」回到这里。

## 对话工作区：对已有表格提问

任务产物里的 CSV（主分析 + 各扩展模块）可以直接在对话里问，不需要重跑。

```bash
curl localhost:8765/api/v1/runs/<id>/workspace/tables          # 有哪些表、多少行
curl -X POST localhost:8765/api/v1/runs/<id>/workspace/query \
  -H 'Content-Type: application/json' \
  -d '{"op":"filter","table":"modules/ora_enrich/<job>/ora_results.csv",
       "column":"qval","cmp":"<","value":0.05}'
```

**只提供命名算子，不执行任意代码**：`filter / sort / top / groupby / value_counts /
describe / join`。该服务运行在用户本机，命名算子覆盖常见的表格查询需求。

三条约束：

- 只读，不改原表；要留存结果就带 `save_as`，落到 `<run>/workspace/<name>.csv`
- 路径必须落在该任务目录内（`../`、绝对路径、非 csv/tsv 一律 422）
- 单次返回有行数上限，超了会在 `note` 里说明「只给了前 N 行」，不会静默少给

对话侧对应 `list_tables` / `read_table` / `query_table` 三个工具。`list_tables` 只返回路径、行数与模块名，不返回全部列名；需要列信息时用 `read_table` 或 `query_table` 查看。

## 跨物种处理

- `annotate.organism: auto` 按基因名大小写自动判定物种，内置 mouse/human 两套 marker。
- 人源数据若配置的是小鼠 CellTypist 模型，`transfer` 自动跳过并在事件里记录原因，裁决降级为 marker-only。

## 参考模型

优先按**组织**选择，其次按物种：

| 组织 / 物种 | 模型 | 来源 |
|---|---|---|
| kidney | Adult_Human_Kidney.pkl | CellTypist Organ Atlas（41 型，10396 特征） |
| colon / stomach | Human_Colorectal_Cancer.pkl | CellTypist 标准模型 |
| mouse（默认） | Adult_Mouse_Gut.pkl | CellTypist 标准模型 |

器官图谱模型不在 `download_models` 清单中，需手动放置：

```bash
curl -fsSL -o ~/.celltypist/data/models/Adult_Human_Kidney.pkl \
  https://celltypist.cog.sanger.ac.uk/Resources/Organ_atlas/Kidney/models/Adult_Human_Kidney.pkl
```

配置见 `transfer.model_by_tissue` / `model_by_organism`。

### 模型选择建议

优先使用与组织匹配的图谱模型（如 `Adult_Human_Kidney.pkl`）。跨组织或泛免疫图谱只适合作为粗谱系参考，不建议单独用于实体瘤分型。

裁决门槛：`strong_margin=0.5`（marker 强则不采纳转移）、`min_transfer_share=0.25`（转移无信号不参与冲突）。marker margin 高于 `strong_margin` 时，参考转移判为不同谱系不构成冲突——跨组织模型的证据强度低于组织内 marker。

## 样本注册（不再写死）

样本注册表在 SQLite `samples` 表，来源有三种：

1. **文件夹扫描**：在"数据与样本"页填写数据根路径（本地或服务器），点"扫描文件夹"。系统会列出所有子文件夹，只有同时含 `exprMat*`、`metadata*`、`fov_positions*` 的才被注册为可用样本。
2. **Sample sheet（CSV）**：选择 CSV 文件并导入。列名不区分大小写，可用别名：
   - 样本 ID：`sample_id` / `folder` / `folder_name` / `sample` / `dataset`
   - 芯片批次：`chip_id` / `chip` / `run` / `run_id` / `slide` / `batch`
   - 组织：`tissue` / `organ`
   - 物种：`organism` / `species`
   - 分组：`genotype` / `group` / `condition`
   - 分割：`segmentation_mode` / `segmentation`
3. **手工编辑**：表格每行有"编辑"按钮。

多次导入按字段合并，不会清空之前提供的其它字段。`config/sources.yaml` 只在首次启动时作为历史数据迁移来源，之后以 SQLite 为准。

```bash
# 扫描
curl -X POST localhost:8765/api/v1/datasets/scan \
  -H "Content-Type: application/json" \
  -d '{"path":"/data/.../data/raw"}'

# 导入 CSV 内容
curl -X POST localhost:8765/api/v1/datasets/register \
  -H "Content-Type: application/json" \
  -d '{"sheet":"sample_id,chip_id,tissue,organism\ns1,RunA,kidney,human\n"}'
```

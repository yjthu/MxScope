# Windows 本地模式部署

平台有两种运行方式，代码完全一样，只是「计算跑在哪」不同：

| | 远程模式（默认，`config/base.yaml`） | 本地模式（Windows，`config/windows.yaml`） |
|---|---|---|
| Web / 调度 | 任意机器 | 本机 |
| 分析计算 | Linux 服务器，SSH 执行 | 本机子进程 |
| 数据 | 服务器 `/data/...` | 本机 `platform/data/raw` |
| 适用 | 数据在服务器、机器不是 Windows | 单机交付、演示、无 Linux 服务器 |

两种模式共用同一个 SQLite 库（`platform/runs/platform.db`），切换不会丢任务记录。

---

## 一、前置条件

- **Python 3.10+，推荐 3.12**。3.13 上 `numba`/`leidenalg` 的 wheel 有时滞后，
  装不上就换 3.12 重建环境。安装时务必勾选 *Add python.exe to PATH*。
- 磁盘：程序 ~1–2 GB（分析依赖），另外每个样本的产物按数据量给 5–20 GB（6K/WTx 加稳定性网格与扩展模块更大）；建议数据盘留 200–500 GB。
- 内存：10 万细胞 × 1K panel 的质控+聚类约需 8–12 GB（建议机器 16 GB）；15–19 万细胞的 6K/WTx 全量任务建议 64 GB（最低 32 GB，平台会按可用内存自动限制过大任务）；稳定性网格（9 组参数）在单机上是**串行**跑的，耗时约为单次分析的 9 倍，先确认能接受再开。
- 系统：Windows 10/11 均可，无需 WSL；GPU 非必需（仅 Cellpose-SAM 重分割可选加速）。
- 多用户：同一个服务器实例/页面地址下所有访问者共享同一份任务库、样本表与报告，互相可见且可操作；需要各人隔离时，请每人部署独立实例（独立目录/容器/端口/任务库），或每人用本地平台 + `remote_mode` 连服务器分析（各自任务列表独立，但服务器输出目录共用时请用不同任务名）。

> 计算脚本调用的是 `<仓库根>\code\*.py` 与 `platform/remote_scripts\*.py`，
> 所以 **整个仓库目录**要一起拷贝，不能只拷 `platform/`。

---

## 二、三步启动

双击或命令行均可（都在 `platform` 目录下）：

```bat
:: 1) 体检：Python 版本、虚拟环境、依赖、配置、数据目录、端口
环境体检.bat

:: 2) 装依赖（第一次做一次）
python win\launcher.py install            :: Web 层，约 1-3 分钟
python win\launcher.py install-analysis   :: 分析绘图依赖，5-15 分钟

:: 3) 启动（同时拉起 API 与 worker，并打开浏览器）
启动_Windows.bat
```

关闭：本窗口 `Ctrl+C`，或双击 `停止_Windows.bat`。

`启动_Windows.bat` 做的事：确认 `.venv` 存在 → 检查 Web 依赖 → 生成/校验
`config/windows.yaml` → 起 `uvicorn`（端口占用会自动往后找）→ 起 worker →
健康检查通过后打开 `http://127.0.0.1:8765/`。

---

## 三、数据放哪

```
platform/data/raw/<sample_id>/
    *_exprMat_file.csv.gz        # 必需
    *_metadata_file.csv.gz       # 必需
    *_fov_positions_file.csv.gz  # 可选，缺了就没有 FOV 相关模块
    *_F001_Morphology2D.tif      # 可选，「分割结果可视化」用
    *_F001_CellLabels.tif        # 可选，同上
```

启动后在「① 数据与样本」里点 **扫描文件夹**（路径已自动填成本机数据根），
勾选样本即可提交分析。样本目录也可以放在任意盘，扫描时填那个路径即可，
之后按样本记在注册表里。

---

## 四、`config/windows.yaml` 说明

由 `python win\launcher.py config` 生成，**只写和远程模式不同的部分**，
与 `config/base.yaml` 深合并：

```yaml
analysis:
  python: "D:/MxScope/platform/.venv/Scripts/python.exe"  # 分析用的解释器
  wrapper: ""                                             # Windows 上没有 .sh 包装
  code_root: "D:/MxScope"                                 # 仓库根
  code_subdir: ["code", "platform/remote_scripts"]        # 候选脚本目录，按序找
  remote_mode: false                                      # 本地执行
  local_data_root: "D:/MxScope/data/raw"
```

运行产物固定在 `platform/runs/`（和 `platform.db` 同目录），不在这里单独配，
这样界面、报告、产物索引不会指向两个地方。

- 换机器/换目录后重新执行 `python win\launcher.py config` 即可，不要手改
  路径以外的内容。
- `code_subdir` 是候选列表：主线 13 个阶段在 `code/`，独立模块在
  `platform/remote_scripts/`，解析时按顺序取第一个存在的。
- 想换端口就改 `server.port`；被占用时启动器会自动顺延一个可用端口并打印出来。

切换回远程模式：不设 `COSMX_CONFIG_PROFILE=windows` 启动即可（`base.yaml` 里
`remote_mode: true`）。启动器只在它拉起的进程里注入这个变量，不影响手动启动。

---

## 五、排错

| 现象 | 原因 / 处理 |
|---|---|
| 任务失败，`找不到分析脚本` | `code_root` 指错了，或没拷 `code/`；重跑 `launcher.py config` |
| 任务失败，`[WinError 2] 系统找不到指定的文件` | 同上：`code_root` 指错或未拷 `code/` |
| 界面正常但任务一直「排队」 | 没起 worker；用 `启动_Windows.bat` 启动而不是只起 uvicorn |
| 日志中文乱码 | 子进程未走 UTF-8；已在 `runner.run_local` 强制 `PYTHONUTF8=1`，若自建脚本再 `subprocess` 需同样设置 |
| 图里文字是英文 | 有意如此：所有图的标题/坐标轴/图例统一英文，字体固定 DejaVu Sans，不依赖机器上装没装中文字体，Linux 与 Windows 出的图完全一致 |
| `ImportError: numpy/scanpy` | 没装分析依赖：`python win\launcher.py install-analysis` |
| `database is locked` | 已开 WAL 缓解；仍有的话确认没有把 `runs/` 放在网络盘（SMB）上 |
| 端口被占用 | 启动器自动顺延；也可 `--port 8800` |
| 任务跑到一半机器休眠 | 单机模式没有断点续跑，建议电源计划设为「不睡眠」 |

自检接口：`GET /api/v1/system` 会返回当前模式、分析解释器、数据根、
脚本解析结果与文件是否存在，排查配置时先看它。

---

## 六、迁移到另一台 Windows

1. 拷贝整个仓库目录（含 `code/`、`platform/remote_scripts/`）。
2. 在新机器装 Python 3.12，然后：

```bat
cd platform
python win\launcher.py install            :: 建 .venv（旧 .venv 不要拷）
python win\launcher.py install-analysis
python win\launcher.py config             :: 按新机器路径重写 windows.yaml
```

3. `data/raw` 与 `runs/` 按需拷（`runs/` 里的 `platform.db` 带着任务历史）。

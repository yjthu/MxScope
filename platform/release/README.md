# MxScope · CosMx 空间转录组分析平台

单细胞空间转录组（CosMx）的本地分析平台：RNA 主流程 13 阶段、14 个扩展分析模块、
64-plex 蛋白分析、RNA × 蛋白联合分析、中英文界面与报告、对话式智能体。
**解包即用，自带演示数据**，Windows 与 Linux 同一份代码。

English: [README.en.md](README.en.md)

快速上手指南：`platform/快速上手指南.pdf`（中文）· `platform/Quick_Start_Guide_en.pdf`（English）

---

## 1. 目录结构

```
mxscope-<version>/
  platform/          Web 层：FastAPI + 页面 + 编排 + 报告模板
  code/              分析脚本（读取 / 质控 / 聚类 / 注释 / 整合 / 空间 / 报告…）
  data/              演示数据（肾脏 1K panel、蛋白 64-plex）
  install.sh          Linux 安装
  start.sh            Linux 启动
  安装_Windows.bat    Windows 安装
  启动_Windows.bat    Windows 启动
  停止_Windows.bat    Windows 停止
  NOTICE.md           授权与声明（中文正本：开源许可 + 商业选项 + 数据署名）
  LICENSE             GPL-3.0-or-later 全文
  LICENSE.en          英文授权说明
  LICENSE-COMMERCIAL(.en).md  商业许可与商业服务要点（中 / 英）
  THIRD-PARTY.md      第三方组件许可
  DATA-SOURCES.md     演示数据来源与署名（CC-BY 4.0 / Bruker 条款见文件）
```

运行产物默认写 `platform/runs/`，蛋白与联合分别写 `platform/runs_protein/`、
`platform/runs_joint/`；任务库 `platform/runs/platform.db`。安装包**预置了演示快照**
（见 §6，与 Windows 安装器同一份）；你自己新跑的任务和结果也写在这几个目录，升级或
迁移前请备份这些目录。

---

## 2. 许可（开源 GPL-3.0-or-later；商业许可与服务可选）

- **本软件是自由软件**：以 GPL-3.0-or-later 发布，任何人（含企业）可**免费**使用、
  修改与分发；再分发时（含修改版、集成进产品）须按 GPL 提供对应源代码、保留声明、
  不附加额外限制。全文见 `LICENSE`，说明见 `NOTICE.md` / `LICENSE.en`；
- **商业收费是可选的商业许可与服务**：面向不愿承担 GPL 义务的闭源集成 / OEM、需要
  SLA 与技术支持 / 部署培训 / 定制的客户（`LICENSE-COMMERCIAL.md` / `.en.md`）。
  能遵守 GPL 就不需要付费授权；
- 第三方组件各自适用原许可；`leidenalg` / `igraph` / `harmonypy` 为 GPL，与本软件
  GPL-3.0-or-later 兼容（闭源商业版需替换，见 `THIRD-PARTY.md`）；
- 演示数据来自 Zenodo 公开记录（CC-BY 4.0）与 Bruker CosMx 公开数据集（条款见下），
  预置联合演示为真实同片配对；署名与再分发注意见 `DATA-SOURCES.md` 与 `NOTICE.md`；
- 中英文不一致时以中文版为准。

官方安装包内置 **30 天试用**（从首次启动算），到期后页面顶栏会变成「需要授权」，点它即可
**在页面里申请与激活**：弹窗会把机构名、版本、机器指纹拼成一段申请信息，一键复制发给
授权方；对方回一份 `license.json`，粘回同一个弹窗点「激活」即可，全程不用命令行、不联网。
到期只拦「提交新分析」，历史结果仍可查看与导出。授权可绑定机器，也可签成**机构授权**
（不绑定单机，适用台数以合同约定为准）。

安装时显示许可摘要并要求确认；自动化安装用 `--accept-license` 跳过提示：

```bash
./install.sh --accept-license          # Linux
install-windows.bat --accept-license   # Windows
```

> 授权由许可方签发 `license.json` 后回发，客户在页面授权弹窗粘贴即可激活。
>
> 商业许可 / 服务咨询：清华大学细胞影像平台（Imaging Core Facility of Tsinghua University）
> yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170

## 3. Windows

1. 装 Python 3.12（python.org，勾选 *Add python.exe to PATH*）。
2. 双击 **安装_Windows.bat**（首次建 venv + 装依赖，约 5–10 分钟）。
3. 双击 **启动_Windows.bat**，浏览器打开 <http://127.0.0.1:8765/>。
4. 停止：关窗口，或双击 **停止_Windows.bat**。

配置写在 `platform/config/windows.yaml`（首次启动自动生成，含本机绝对路径）。

## 4. Linux

```bash
./install.sh          # 建 .venv、装依赖、生成 config/linux.yaml
./start.sh            # 启动；浏览器访问 http://127.0.0.1:8765/
```

- 需要 Python ≥ 3.11，**推荐 3.12**。
  Debian/Ubuntu 若提示缺 venv：`sudo apt install python3-venv python3-dev build-essential`
- 只先看界面：`./install.sh --web-only`（跳过 scanpy / celltypist 等重依赖）
- 端口：`PORT=9000 ./start.sh`

## 5. 装在共享盘（NFS）上

任务库是 SQLite，依赖 POSIX 文件锁；NFSv3（尤其不带 lockd 的挂载）上会**静默卡死**——
接口一直不返回、`platform.db` 停在 0 字节，而不是报错。

`install.sh` 会自动判断安装目录所在的文件系统：是 `nfs/cifs/smb/9p/fuse` 时把任务库指到
本地盘（`$XDG_STATE_HOME/mxscope`，默认 `~/.local/state/mxscope`），并写进 `platform/.env`：

```
state_dir    /home/<user>/.local/state/mxscope   ← 任务库改到本地盘（nfs 上 SQLite 会卡死）
```

分析产物（h5ad、图、报告）仍留在安装目录（共享盘）上，不占本地空间。
手动指定：`./install.sh --state-dir /var/lib/mxscope` 或设 `COSMX_STATE_DIR`。

## 6. 自带的演示数据

**预置演示快照**随安装包分发，包含 `platform/runs/` 中的 5 个 RNA 任务、`runs_protein/` 中的 2 个蛋白任务，以及 `runs_joint/` 中 1 份同片配对的 RNA × 蛋白联合分析（WTx 10-FOV，`2a71cf941c52`，按细胞配对 11,153 个细胞，coverage 1.0）。Windows 安装器的演示版将其设为只读（`platform/demo.flag`）；完整版与 Linux 包可直接浏览，也可继续提交自己的分析（新结果同样写入 `platform/runs*`）。

| 目录 | 内容 | 用途 |
|---|---|---|
| `data/kidney_tumor6` | 肾脏 1K panel，11.4 万细胞 | RNA 主流程（单样本约 2 分钟） |
| `data/protein_demo` | 62 抗体 panel，66,785 细胞（Zenodo CC-BY 4.0） | 蛋白 QC / 分型 / 扩展模块 |
| `platform/runs/` 等预置快照 | 5 个 RNA 运行 + 2 个蛋白样本 + 1 个同片配对联合分析（242 MB，预计算结果） | 直接浏览演示结果与联合分析 |

## 7. 数据与配置

- 换数据目录：界面第 1 段填绝对路径，或改 `config/<profile>.yaml` 的 `analysis.local_data_root`。
- 中文/英文：右上角切换；报告语言跟随提交时的界面语言。
- 大模型对话（可选）：界面右上角「模型设置」，或环境变量
  `COSMX_LLM_BASE_URL / COSMX_LLM_API_KEY / COSMX_LLM_MODEL`；不配也能用
  （自动回退为本地问答与规则解析）。
- 授权（可选）：把签发的 `license.json` 与 `license_pub.pem` 放到 `platform/config/`，
  `GET /api/v1/license` 可看机构、版本与到期日。
- 并发：界面「分析参数」面板底部的「同时运行的任务数」只是上限（1–8，默认串行）；
  实际同时运行数还会按空闲内存、数据大小与 CPU 自动限流，放不下的任务保持排队。
- 硬件建议（无需 GPU）：演示/只读 2 核 4 GB；小数据 4–8 核 16 GB；6K/WTx 全量 8–16 核 64 GB；
  多用户共享 16–32 核 128 GB 起。详见《快速上手指南》。

## 8. 常见问题

| 现象 | 处理 |
|---|---|
| 页面打不开 | 看启动窗口是否报错；`http://127.0.0.1:8765/api/v1/health` 应返回 `ok` |
| 端口被占 | `PORT=9000 ./start.sh`（Linux）或改 `config/*.yaml` 的 `server.port` |
| 分析阶段失败 | 页面「任务与结果」点任务看阶段输出；多半是缺文件或内存不足 |
| pip 装不上 leidenalg / numba | 换 Python 3.12；Linux 装 `python3-dev build-essential` |
| 报告里参考转移「被跳过」 | 参考库缺对应组织图谱，属正常，报告会写明原因 |
| 接口一直不返回、db 是 0 字节 | 任务库落在了 NFS 上，见第 5 节，把 `COSMX_STATE_DIR` 指到本地盘 |

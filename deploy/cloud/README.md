# 云上部署：公网演示 / 内网共享，同一套文件

一台装了 Docker 的 Linux 机器即可。两种形态只是 `.env` 里几行不同：

| | 内网共享 | 公网演示 |
|---|---|---|
| `SITE_ADDRESS` | `:80`（直接用 IP 访问） | 域名，如 `demo.example.com`（自动 HTTPS） |
| `BASIC_AUTH` | 可留空（建议设） | **必须设** |
| `READONLY` | `0`（要能提交任务） | `1`（只读，防污染） |
| worker | 起（`--profile internal`） | 不起 |
| 镜像 | `WITH_ANALYSIS=1`（要跑分析） | 默认（只看结果） |

## 0. 演示版会怎么提示访客

`READONLY=1` 时页面顶部自动出现一条浅黄横幅，中英随界面语言切换：

> 演示版：只展示已经算好的结果，不能提交新分析或修改数据。需要完整功能请安装本地版。

顶栏另有常驻 `DEMO` 药丸，标签页标题带 `[DEMO]` 前缀；访客点「运行」会被后端
以 403 拒绝并说明原因。想换成自己的话（例如试用申请入口、联系人），设
`COSMX_DEMO_NOTICE`（英文另用 `COSMX_DEMO_NOTICE_EN`）即可，留空用内置文案。不设 `READONLY` 的本地版**看不到**这条横幅。

## 1. 准备

```bash
cd deploy/cloud
cp .env.example .env
# 按上表改 .env；公网演示记得 BASIC_AUTH=demo:你的口令
```

数据目录默认指向仓库里的 `data_local`（含演示数据）。展示自己的数据时把
`DATA_DIR` 改成那个目录——它会被**只读**挂到容器的 `/app/data`。

## 2. 启动

```bash
# 内网共享（要跑分析）
docker compose --profile internal up -d --build
# 公网演示（只看结果，轻量镜像）
docker compose up -d --build
```

打开：

- 内网：`http://<服务器IP>/`
- 公网：`https://<你的域名>/`（首次访问时 Caddy 自动申请证书，等十几秒）

## 3. 演示快照（让访客一进来就有东西看）

空实例的任务列表是空的。要展示「全部功能」，先把本机算好的结果打成快照：

```bash
# 在仓库根执行；只想带一个任务就去掉 --runs 里的第二个
python platform/scripts/make_demo_snapshot.py --out dist/demo-snapshot \
    --runs audit_rna,kidney_t14 \
    --protein-samples protein_demo \
    --joint-ids <联合任务 id>
```

快照内容：任务库 + 各任务目录（报告、图、表、扩展模块产物）+ 蛋白与联合分析，
**剔除 h5ad/tif 这类大二进制**，并把任务库与 JSON 里的本机绝对路径改写成容器内的
`/app`。当前演示快照覆盖：

当前演示快照覆盖 RNA 主流程、扩展模块、蛋白分析与 RNA × 蛋白联合分析等预计算结果；具体任务可在页面「任务与结果」中查看。

把快照放到 `deploy/cloud/demo-snapshot/`（或在 `.env` 里用 `SNAPSHOT_DIR` 指定），
容器首次启动时 entrypoint 会把它拷进任务卷；任务库已存在则跳过，不会覆盖运行中的数据。
要重新导入：`docker compose down -v`（会清空任务卷，慎用）。

## 4. 授权

云上是一台新机器，机器指纹与本地不同，旧的 `license.json` 不能直接用：

- **短期演示**：首次启动自动进入 30 天试用，全部功能可用，不用做任何事；
- **长期使用**：让维护方按 `--machine any` 签一份机构授权（不绑定机器），
  在页面右上角「授权」里粘贴激活即可。

## 5. 数据与备份

两个命名卷：

```bash
docker volume ls | grep mxscope          # mxscope_config / mxscope_runs
docker run --rm -v mxscope_runs:/data -v $PWD:/backup alpine \
  tar czf /backup/runs-$(date +%F).tar.gz -C /data .
```

`mxscope_runs` 里是任务库（`platform.db`）与全部产物、报告；`mxscope_config`
里是配置与 `license.json`。换机器时把两个卷搬过去即可（授权需重签）。

## 6. 注意事项

- **不要直接暴露 8765**。compose 里 API 只 `expose` 在容器网络内，外部访问一律走 Caddy；
  自己改 compose 时别把 `8765:8765` 打开。
- **只读模式挡住的是「写」**：所有 POST/PUT/DELETE 返回 403。演示实例建议一直开；
  要演示「提交任务」的流程，改成 `READONLY=0` 并启用 worker + 分析镜像。
- **别再挂 NFS 给任务库**：容器内 `COSMX_STATE_DIR` 已指到卷（本地盘）。
- 分析在容器里是 CPU 跑的：10 万细胞一个样本约十几分钟到半小时，
  并发多个任务只会互相抢核。需要更快就上多台 worker 或给宿主机加 GPU
  （镜像里没装 CUDA 版 torch）。
- 单实例部署：SQLite 任务库不支持多副本水平扩容，`api` 只跑一个副本。
- 日志：`docker compose logs -f api caddy`；门禁与只读开关可通过
  `GET /api/v1/health` 返回的 `auth` / `readonly` 字段确认。

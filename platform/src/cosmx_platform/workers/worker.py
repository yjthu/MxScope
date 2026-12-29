"""Background worker: polls SQLite for queued runs and executes stages."""
from __future__ import annotations

import json
import shutil
import time
from pathlib import Path

from cosmx_platform.config import db_path, get_settings, max_parallel_runs, seed_state_db
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import cancel
from cosmx_platform.services.runner import AnalysisRunner
from cosmx_platform.services.stages import STAGES, STAGE_ORDER

CHECKPOINTS = {"qc": "after_qc", "integration": "after_integration",
               "cluster": "after_cluster", "annotate": "after_annotate"}


def job_key(run_id: str, revision: int) -> str:
    """Cancellation key: include revision so stopping rev1 cannot kill rev2."""
    return f"{run_id}:{revision}"


def _db_cancelled(repo: SqliteRepo, key: str) -> bool:
    """跨进程停止：API 把状态写成 STOPPED 后，worker 靠任务库感知。

    API（uvicorn）与 worker 是两个进程，``cancel.request`` 的内存事件到不了
    这里；所以 runner 的轮询会通过 ``cancel.is_cancelled`` 回调本函数查询状态。
    """
    try:
        if key.startswith("module:"):
            job = repo.get_module_job(key.split(":", 1)[1])
            return bool(job and str(job.get("status")) == "STOPPED")
        if ":" in key:
            rid, rev = key.rsplit(":", 1)
            rec = repo.get_run(rid, int(rev))
            return bool(rec is not None and getattr(rec, "status", "") == "STOPPED")
    except Exception:  # noqa: BLE001 - a broken probe must not kill the task
        return False
    return False


def _stopped(repo: SqliteRepo, rec, stage: str = "") -> None:
    repo.update_status(rec.run_id, rec.revision, "STOPPED", stage or "stopped",
                       message="用户停止任务")


def _pull_artifacts(repo: SqliteRepo, rec) -> list[str]:
    """Mirror remote artifacts locally so the user can inspect them at a checkpoint."""
    try:
        from cosmx_platform.services.sync import sync_run
        sync_run(rec.run_id)
    except Exception as exc:  # noqa: BLE001 - inspection is best effort
        print(f"[worker] checkpoint sync failed: {exc}", flush=True)
    from cosmx_platform.config import local_runs_dir
    local = local_runs_dir() / rec.run_id
    paths: list[str] = []
    if local.exists():
        for p in sorted(local.rglob("*")):
            if p.is_file():
                repo.add_artifact(rec.run_id, rec.revision, p.name, str(p),
                                  p.suffix.lstrip("."), p.stat().st_size)
                paths.append(str(p))
    return paths


def _organism_from_annot(rec) -> str:
    """Read the organism the annotate stage detected (synced locally)."""
    import json

    from cosmx_platform.config import local_runs_dir
    p = local_runs_dir() / rec.run_id / "annot" / "annotation_summary.json"
    if not p.exists():
        return ""
    try:
        return str(json.loads(p.read_text(encoding="utf-8")).get("organism") or "")
    except Exception:  # noqa: BLE001
        return ""


def _apply_adjudicated_labels(h5ad: str, adj_csv: str) -> int:
    """把裁决后的簇级最终标签写回主对象（h5ad 的 ``celltype``）。

    为什么必须写回：注释阶段的 p1 主对象里 ``celltype`` 是逐细胞初步标签
    （Unassigned / Proliferating / …），最终的「裁决后标签」只落在
    annot/adata_annotated.h5ad 与 adjudicate/adjudication.csv。可下游模块
    （差异表达、样本间差异、基因导出、细胞通讯……）拿的都是 master_h5ad
    （= p1），它们按 ``celltype`` 分组——不写回就会按「Proliferating /
    Unassigned」做差异，结论全错（实测 6K 的 p1 里 928 个细胞是 Proliferating，
    而最终标签是 Oligodendrocyte）。
    """
    from pathlib import Path as _P

    adj = _P(adj_csv)
    if not h5ad or not adj.is_file():
        return 0
    try:
        import anndata as ad
        import numpy as np
        import pandas as pd

        df = pd.read_csv(adj, dtype={"leiden": str})
        if not {"leiden", "final"}.issubset(df.columns):
            return 0
        mp = {str(a): str(b) for a, b in zip(df["leiden"], df["final"]) if str(b).strip()}
        a = ad.read_h5ad(h5ad)
        if "leiden" not in a.obs.columns:
            return 0
        old = a.obs["celltype"].astype(str).to_numpy() if "celltype" in a.obs.columns else None
        mapped = a.obs["leiden"].astype(str).map(mp)
        ok = mapped.notna().to_numpy()
        if not ok.any():
            return 0
        if old is not None and "celltype_preliminary" not in a.obs.columns:
            a.obs["celltype_preliminary"] = old
        cur = a.obs["celltype"].astype(str).to_numpy(copy=True) if "celltype" in a.obs.columns             else np.array([""] * a.n_obs)
        vals = np.where(ok, mapped.fillna("").astype(str).to_numpy(), cur)
        a.obs["celltype"] = pd.Categorical(vals)
        a.obs["celltype_cluster"] = pd.Categorical(vals)
        a.write_h5ad(h5ad)
        return int(ok.sum())
    except Exception as exc:  # noqa: BLE001 - 写回失败不影响裁决产物与报告
        print(f"[worker] 最终标签写回主对象失败: {exc}", flush=True)
        return 0


def _write_atlas_choice(run_id: str, atlas: dict) -> None:
    """把图谱选择落盘：报告与前端都读这个文件，保证「页面说的」和
    「实际用的」是同一件事。写本地 runs 目录（远程模式下 sync 不会删它），
    写失败不影响分析主线。"""
    import json

    from cosmx_platform.config import local_runs_dir
    if not run_id:
        return
    try:
        d = local_runs_dir() / run_id / "transfer"
        d.mkdir(parents=True, exist_ok=True)
        (d / "atlas_choice.json").write_text(
            json.dumps(atlas, ensure_ascii=False, indent=2), encoding="utf-8")
    except Exception as exc:  # noqa: BLE001
        print(f"[worker] atlas_choice.json 写入失败: {exc}", flush=True)


def _write_transfer_skipped(ctx: dict, model: str, reason: str,
                            reason_en: str = "", disabled: bool = False) -> None:
    """参考转移被跳过时也落一份 summary：报告靠它把「为什么没有参考结果」讲出来。

    ``reason`` 是中文（报告文本节点会经 report_i18n 翻成英文）；``reason_en`` 给
    英文界面直接显示，避免英文页面把中文原因原样露出来。
    """
    import json as _json
    try:
        if ctx.get("remote") and ctx.get("run_id"):
            # 远程模式：run_dir 是 POSIX 路径，报告/UI 读的是本机镜像目录。
            from cosmx_platform.config import local_runs_dir
            tdir = local_runs_dir() / str(ctx["run_id"]) / "transfer"
        else:
            tdir = Path(ctx["run_dir"]) / "transfer"
        tdir.mkdir(parents=True, exist_ok=True)
        reason_en = reason_en or reason
        summary = {
            "model": str(model or ""),
            "models": [{"model": str(model or ""), "usable": False,
                        "error": reason, "error_en": reason_en}],
            "n_models_used": 0, "informative": False, "skipped_reason": reason,
            "skipped_reason_en": reason_en, "disabled": bool(disabled),
            "by_cluster": [], "n_clusters_total": 0, "n_clusters_with_evidence": 0,
            "median_cell_confidence": 0.0,
        }
        (tdir / "labeltransfer_summary.json").write_text(
            _json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    except Exception as exc:  # noqa: BLE001 - 写失败不该拖垮主线
        print(f"[worker] labeltransfer_summary.json 写入失败: {exc}", flush=True)


def _retire_transfer_outputs(runner, ctx: dict) -> None:
    """Move stale transfer artefacts aside before rewriting/omitting them.

    不清理会出真实的陈旧结果事故：从上一版重跑（不启用参考转移或参考转移
    失败）时，旧的 labeltransfer_*.csv/png 还在原目录里，报告和结果页会把
    上一版的结果当成这一版的。
    """
    run_dir = str(ctx.get("run_dir") or "")
    stamp = time.strftime("%Y%m%d-%H%M%S")
    def _park(here: Path) -> None:
        if not here.is_dir():
            return
        try:
            trash = here.parent / ".trash"
            trash.mkdir(parents=True, exist_ok=True)
            target = trash / f"transfer_{stamp}"
            n = 1
            while target.exists():
                target = trash / f"{target.name}_{n}"
                n += 1
            shutil.move(str(here), str(target))
        except Exception as exc:  # noqa: BLE001 - best effort
            print(f"[worker] 清理旧参考转移产物失败: {exc}", flush=True)

    if ctx.get("remote"):
        # 本地镜像（报告和界面读这里）
        if ctx.get("run_id"):
            try:
                from cosmx_platform.config import local_runs_dir
                _park(local_runs_dir() / str(ctx["run_id"]) / "transfer")
            except Exception as exc:  # noqa: BLE001
                print(f"[worker] 清理本地参考转移镜像失败: {exc}", flush=True)
        # 远端目录：必须同样移走，否则任务结束时 sync_run 又把旧文件拉回来
        if run_dir and runner is not None and hasattr(runner, "run_remote"):
            try:
                cmd = ["sh", "-c",
                       f"mkdir -p '{run_dir}/.trash' && "
                       f"if [ -d '{run_dir}/transfer' ]; then mv '{run_dir}/transfer' "
                       f"'{run_dir}/.trash/transfer_{stamp}'; fi"]
                runner.run_remote(cmd, timeout=60)
            except Exception as exc:  # noqa: BLE001
                print(f"[worker] 清理远端参考转移产物失败: {exc}", flush=True)
    elif run_dir:
        _park(Path(run_dir) / "transfer")


def _prepare_transfer(rec, ctx: dict, repo: SqliteRepo, runner) -> bool:
    """Resolve the atlas for this run and decide whether to execute transfer.

    Returns True when the transfer script should run; returns False after
    recording a truthful skip summary (no atlas / tissue mismatch / unexpected
    resolution error) so transfer failures never abort the mainline.
    """
    from cosmx_platform.services import atlases
    _retire_transfer_outputs(runner, ctx)
    try:
        # 远程运行 annotate 产物还没同步回本地，_organism_from_annot 会读空；
        # 先用 ctx 中已确定的物种（配置/样本），否则参考转移会因未知物种被跳过。
        organism = str(ctx.get("organism") or _organism_from_annot(rec) or "")
        atlas = atlases.resolve_for_config(
            rec.config.transfer, ctx.get("tissue", ""), organism)
        # 只有同物种的图谱能注解这份数据（基因名大小写/命名体系不同，
        # 跨物种时重叠为 0，脚本会直接报 No features overlap）。多模型时
        # 剔除不兼容的那几张，而不是因为其中一张就整步跳过。
        models = atlases.filter_compatible(
            list(atlas.get("models") or ([atlas["model"]] if atlas.get("model") else [])),
            organism)
        if models != (atlas.get("models") or []) or atlas.get("model") not in models:
            dropped = [m for m in (atlas.get("models") or [atlas.get("model")])
                       if m and m not in models]
            atlas = dict(atlas)
            atlas["models"] = models
            atlas["compartment_only"] = [
                m for m in (atlas.get("compartment_only") or []) if m in models]
            if atlas.get("model") not in models:
                atlas["model"] = models[0] if models else ""
                atlas["reason"] = (
                    f"{atlas.get('reason', '')}；跳过 {', '.join(dropped)}"
                    f"（与 {organism or '未知'} 数据物种不符）").strip("；")
                atlas["reason_en"] = (
                    f"{atlas.get('reason_en') or atlas.get('reason', '')}; skipped "
                    f"{', '.join(dropped)} (species does not match {organism or 'unknown'} data)"
                ).strip("; ")
        ctx["atlas"] = atlas
        _write_atlas_choice(rec.run_id, atlas)
        if atlas.get("model") and not atlas.get("evidence_ok", True):
            # 组织不匹配的图谱只配「粗核对」，报告也从不当证据展示（evidence_ok
            # false → transfer_usable false）。它的标签若写进 summary 与裁决会造成
            # 「未参与裁决」与「已用参考」自相矛盾；直接跳过并留下原因。
            reason = (f"参考图谱 {atlas.get('model')} 与样本组织"
                      f"（{ctx.get('tissue') or '未知'}）不匹配，已跳过参考转移："
                      f"{atlas.get('reason')}")
            reason_en = (f"Reference atlas {atlas.get('model')} does not match the sample "
                         f"tissue ({ctx.get('tissue') or 'unknown'}); reference transfer "
                         f"skipped: {atlas.get('reason_en') or atlas.get('reason')}")
            _write_transfer_skipped(ctx, str(atlas.get("model") or ""), reason,
                                    reason_en=reason_en)
            repo.update_status(rec.run_id, rec.revision, "RUNNING",
                               "transfer:skipped", error=reason)
            ctx["transfer_ok"] = "0"
            return False
        if not atlas.get("model"):
            # 没有匹配图谱时硬跑一个不相关组织的图谱只会制造噪声标签；
            # 直接跳过并落一份带原因的 summary，报告仍能回答「为什么没有参考结果」。
            _reason = str(atlas.get("reason") or "没有可用的参考图谱")
            _reason_en = str(atlas.get("reason_en") or "No usable reference atlas")
            _write_transfer_skipped(ctx, "", _reason, reason_en=_reason_en)
            repo.update_status(rec.run_id, rec.revision, "RUNNING",
                               "transfer:skipped", error=_reason)
            ctx["transfer_ok"] = "0"
            return False
        return True
    except Exception as exc:  # noqa: BLE001 - reference transfer is optional
        reason = (f"参考转移准备失败（{type(exc).__name__}: {exc}），"
                  "已跳过；裁决改用 marker 证据")
        reason_en = (f"Reference transfer could not be prepared "
                     f"({type(exc).__name__}: {exc}); skipped, adjudication uses marker evidence")
        _write_transfer_skipped(ctx, "", reason, reason_en=reason_en)
        repo.update_status(rec.run_id, rec.revision, "RUNNING",
                           "transfer:skipped", error=reason[:1000])
        ctx["transfer_ok"] = "0"
        return False



def _integrated(cfg) -> bool:
    """cfg.integration 可能是 Pydantic 模型（RunRecord）或 dict（表单合并结果）。"""
    integ = getattr(cfg, "integration", None)
    if hasattr(integ, "enabled"):
        return bool(getattr(integ, "enabled", False))
    return bool((integ or {}).get("enabled", False))


def _sample_dirs(repo, rec, ctx: dict[str, str]) -> list[tuple[str, str]]:
    """样本 id → 实际目录。样本可以登记在不同根目录，不能只按全局 data_root 拼。"""
    import posixpath

    rows = {r["sample_id"]: r for r in repo.all_samples()}
    out: list[tuple[str, str]] = []
    for sid in rec.dataset_ids or []:
        root = (rows.get(sid) or {}).get("data_root") or ctx.get("data_root", "")
        if not root:
            continue
        # 主样本沿用 build_context 已解析好的路径（远程/本地口径由它统一）
        if sid == (rec.dataset_ids or [""])[0] and ctx.get("dataset_path"):
            out.append((sid, ctx["dataset_path"]))
        else:
            out.append((sid, posixpath.join(root, sid) if ctx.get("remote")
                        else str(Path(root) / sid)))
    return out


def _data_present(ctx: dict[str, str]) -> bool:
    """True when the dataset already exists under the analysis data root.

    Most users upload data before starting a run, so re-ingesting would be a
    costly no-op that can also fail on permissions.
    """
    path = ctx.get("dataset_path")
    if not path:
        return False
    if ctx.get("remote", False):
        return True  # presence checked remotely by the reader itself
    from pathlib import Path
    return Path(path).exists()


def _write_intake_contract(runner, ctx: dict) -> tuple[bool, str]:
    """数据已就位时补写接入契约：只探测，不拷贝。

    为什么必须补：报告第 2 章的「数据接入」与「分辨率上界」两段都读
    ``ingest/manifest.json``。以前这里直接 continue，本地模式（Windows 单机版
    的主路径）的报告因此永远缺这两段——实测 0.3.22 的端到端任务就是这样。
    """
    from pathlib import Path as _P

    run_dir, path = ctx.get("run_dir"), ctx.get("dataset_path")
    if not run_dir or not path:
        return False, "缺少 run 目录或数据路径"
    if ctx.get("remote"):
        # 远程模式下 run_dir 是 Linux POSIX 路径：用本地 Path 拼会把 / 变成 \
        # 并去掉前导 /，远程脚本把 manifest 写到字面文件名（实测 WTx 远程
        # intake 卡死并写错位置）。目录由 intake 脚本自行创建。
        out = f"{run_dir}/ingest/manifest.json"
    else:
        out_p = _P(run_dir) / "ingest" / "manifest.json"
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out = str(out_p)
    # 走 runner.execute 而不是自己拼命令：本地/远程、脚本查找、UTF-8 与 HDF5
    # 环境变量都在那里面统一处理过，测试里的 FakeRunner 也只实现这一个接口。
    # 远程共享服务器负载高时 Python 启动 + NFS 读取可能超过 5 分钟（实测
    # 负载 180 时 20 秒都进不了解释器），远程给更宽的接入超时，避免主线还没
    # 开始就被 300 秒判死；本地仍维持 300 秒。
    res = runner.execute("cosmx_intake.py",
                         ["--dir", str(path), "--json", out, "--coverage"],
                         timeout=1800 if ctx.get("remote") else 300)
    if not res.ok:
        return False, (res.stderr or res.stdout or "")[-300:]
    return True, ""


def input_kind(path) -> str:
    """输入是厂商目录、单个 canonical h5ad，还是不存在。

    抽成函数是为了可测，也让 preflight 与阶段跳过用同一套判据——以前只判
    is_dir()，登记一份 h5ad 会被当成「数据目录不存在」直接失败。
    """
    if not path:
        return "missing"
    p = Path(path)
    if p.is_file() and p.suffix.lower() == ".h5ad":
        return "h5ad"
    if p.is_dir():
        return "dir"
    return "missing"


def skip_stage_for_h5ad(name: str, ctx: dict) -> str:
    """输入是 canonical h5ad 时，哪些阶段无事可做。返回原因，空串表示照常执行。

    读取（目录→h5ad）以「厂商目录」为前提，输入已是规范 h5ad 时继续走只会让
    脚本把一个文件当目录用，所以跳过。接入不再跳过：它改成「只写接入契约」，
    报告第 2 章的「数据接入」与「分辨率上界」两段都读那份 manifest。
    """
    if name == "reader" and input_kind(ctx.get("dataset_path")) == "h5ad":
        return "输入是 canonical h5ad，跳过读取（无需从厂商目录重建）"
    return ""


def build_context(rec) -> dict[str, str]:
    """Build stage paths, mapping to the compute host's roots.

    Local and remote runs use different absolute paths; passing a Windows path
    to a Linux script fails immediately, so the mapping is centralised here.
    ``data_root_str``/``runs_root_str`` already resolve the active profile, so
    a Windows install (``remote_mode: false``) gets native paths automatically.
    """
    import posixpath

    from cosmx_platform.config import data_root_str, db_path, is_remote, runs_root_str

    s = get_settings()
    remote = is_remote(s)
    data_root = data_root_str(s)
    # 样本可以登记在任意目录（扫描时按实际位置写入 data_root）。优先用样本
    # 自己的根，否则一个放在 D: 盘的样本会被拼到默认 data/raw 下面找不到。
    if rec.dataset_ids:
        try:
            rows = {r["sample_id"]: r for r in SqliteRepo(db_path(s)).all_samples()}
            own = (rows.get(rec.dataset_ids[0]) or {}).get("data_root") or ""
            if own:
                data_root = own
        except Exception:  # noqa: BLE001 - 注册表读不到就退回全局根
            pass
    if remote:
        run_dir = posixpath.join(runs_root_str(s), rec.run_id)
        dataset_path = posixpath.join(data_root, rec.dataset_ids[0]) if rec.dataset_ids else ""
    else:
        # 必须走 config.run_dir()：它带「换过输出根之后，旧任务仍在原根下」的
        # 回退。直接用 runs_root_str 拼路径的话，改过输出目录之后所有历史任务的
        # 产物都指向新根下的一个空目录——扩展模块会报「还没有主样本 h5ad」，
        # 重跑也会在错误的目录里找不到上游产物。
        from cosmx_platform.config import run_dir as _run_dir
        run_dir = str(_run_dir(rec.run_id, s))
        dataset_path = str(Path(data_root) / rec.dataset_ids[0]) if rec.dataset_ids else ""
    ctx = {"run_dir": run_dir, "data_root": data_root, "remote": remote}
    if rec.dataset_ids:
        ctx["dataset_id"] = rec.dataset_ids[0]
        ctx["dataset_path"] = dataset_path
    return ctx


def _rerun_start(current_stage: str) -> int:
    """把 ``<stage>:rerun`` 标记翻译成 STAGE_ORDER 下标（无标记返回 -1）。

    起点之所以写在 current_stage 上，是因为它本来就存着一个「当前在哪儿」的
    字符串，加后缀不用改表结构，事件表里也天然留下一行可审计的记录。
    """
    cur = str(current_stage or "")
    if not cur.endswith(":rerun"):
        return -1
    name = cur.rsplit(":", 1)[0]
    return STAGE_ORDER.index(name) if name in STAGE_ORDER else -1


def execute_run(repo: SqliteRepo, runner: AnalysisRunner, rec,
                resume_from: int = 0) -> None:
    """Execute stages, pausing at checkpoints in interactive mode.

    Args:
        resume_from: Stage index to resume from (0 = beginning).
    """
    rec = repo.get_run(rec.run_id, rec.revision)
    if rec is None:
        return
    _key = job_key(rec.run_id, rec.revision)
    if cancel.is_cancelled(_key):
        _stopped(repo, rec)
        return
    auto = rec.config.confirm_mode == "auto"
    ctx = build_context(rec)
    # 本地模式下「数据在不在」必须先说清楚：否则 ingest 阶段会去跑一个
    # 本机没有的接入脚本，报出来的是「找不到分析脚本」，看不出根因。
    if not ctx["remote"] and ctx.get("dataset_path"):
        _kind = input_kind(ctx["dataset_path"])
        if _kind == "missing":
            repo.update_status(rec.run_id, rec.revision, "FAILED", "preflight",
                               error=f"数据目录不存在：{ctx['dataset_path']}\n"
                                     "请确认样本的 data_root 与本机实际目录一致"
                                     "（可在「数据与样本」里重新扫描该文件夹）；"
                                     "若登记的是一份 h5ad，请检查该文件是否存在。")
            return
    # 修订会在同一目录里重跑，同名文件被覆盖：开跑前先存一份上一版快照。
    # 只做一次（有 SNAPSHOT.json 就跳过），失败不影响分析。
    if rec.parent_revision:
        try:
            from cosmx_platform.services.snapshot import snapshot_before_revision
            snap = snapshot_before_revision(Path(ctx["run_dir"]), rec.parent_revision)
            if not snap.get("skipped"):
                print(f"[worker] snapshot r{rec.parent_revision}: "
                      f"{snap.get('copied')} files -> {snap.get('target')}", flush=True)
        except Exception as exc:  # noqa: BLE001
            print(f"[worker] snapshot skipped: {exc}", flush=True)
    # 续跑/修订时联合矩阵可能已经存在：初始就要指向主对象，而不是写死 p1
    from cosmx_platform.services.objects import master_h5ad, master_h5ad_remote
    if ctx.get("remote"):
        # 远程 run_dir 是 POSIX 路径：不能用 Windows Path 拼（会变反斜杠）。
        # 初始指向 p1；若本次是从 integration 之后续跑，下面会改联合对象。
        ctx["h5ad"] = master_h5ad_remote(ctx["run_dir"], False)
    else:
        ctx["h5ad"] = str(master_h5ad(ctx["run_dir"]))
    ctx["run_id"] = rec.run_id
    ctx["annot_dir"] = f"{ctx['run_dir']}/annot"
    ctx["transfer_dir"] = f"{ctx['run_dir']}/transfer"
    # Resume may skip annotate, so preload the detected organism from disk.
    ctx["organism"] = _organism_from_annot(rec) or str(
        (rec.config.annotate or {}).get("organism", "auto"))
    from cosmx_platform.services.samples import load_samples
    _reg = load_samples()
    _first = _reg.get(rec.dataset_ids[0]) if rec.dataset_ids else None
    # SQLite 是样本表的正本（sources.yaml 只是旧版遗留的一种子集/兼容导出）：
    # 只读 yaml 会让「在页面/接口登记了 tissue」的样本在 worker 里变成未登记组织，
    # atlas 解析直接跳过参考转移（基准 Phase 0 实测 6K/WTx/小鼠全部 tissue=""）。
    _row0 = next((r for r in repo.all_samples()
                  if str(r.get("sample_id") or "") == str(rec.dataset_ids[0])), None) \
        if rec.dataset_ids else None
    ctx["tissue"] = str(((_row0 or {}).get("tissue")) or
                        (getattr(_first, "tissue", "") if _first else "") or "")
    ctx["transfer_ok"] = "0"
    # Integration needs every selected sample, not just the primary one, and
    # the chip each sample came from so batch correction can group by slide.
    ctx["dataset_ids"] = ",".join(rec.dataset_ids)
    _rows = {r["sample_id"]: r for r in repo.all_samples()}
    ctx["chip_map"] = ",".join(
        f"{sid}={_rows[sid]['chip_id']}" for sid in rec.dataset_ids
        if sid in _rows and _rows[sid].get("chip_id"))
    # 分组（实验处理）：供整合脚本核对「分组与批次/样本是否完全混杂」
    ctx["sample_groups"] = ",".join(
        f"{sid}={_cond}" for sid in rec.dataset_ids
        if sid in _rows and (_cond := str(_rows[sid].get("condition") or
                                         _rows[sid].get("genotype") or "").strip()))
    # 整合阶段要逐样本读原始目录；样本可能登记在不同盘，不能只靠 data_root
    _dirs = _sample_dirs(repo, rec, ctx)
    ctx["sample_dirs"] = ",".join(f"{sid}={p}" for sid, p in _dirs)
    ctx["integrated"] = "0"

    # 「从某阶段重跑」：API 把起点写进 current_stage（annotate:rerun），这里解出来。
    # 名字拼错时 _rerun_start 返回 -1，退回整条重跑——比默默从第 0 步起好，
    # 也比崩溃好，但正常情况下 API 已经校验过阶段名。
    if resume_from == 0:
        _start = _rerun_start(rec.current_stage)
        if _start >= 0:
            resume_from = _start
            print(f"[worker] run {rec.run_id} 从 {STAGE_ORDER[_start]} 阶段重跑", flush=True)
    if ctx.get("remote"):
        # 远程续跑越过 integration 阶段 → 联合矩阵已生成，主对象要切到它
        # （本地盘看不到远端文件，按起点位置判断）。config.integration 是
        # pydantic 模型（不是 dict），不能直接 .get。
        _ic = getattr(rec.config, "integration", None)
        _ien = bool(_ic.get("enabled") if isinstance(_ic, dict)
                    else getattr(_ic, "enabled", False))
        if _ien:
            try:
                if resume_from > STAGE_ORDER.index("integration"):
                    ctx["h5ad"] = master_h5ad_remote(ctx["run_dir"], True)
                    ctx["integrated"] = "1"
            except Exception:  # noqa: BLE001 - 起点判断失败退回 p1 即可
                pass
    # Resume after an approved checkpoint instead of re-running from scratch.
    if resume_from == 0 and rec.current_stage.endswith(":approved"):
        cp_name = rec.current_stage.rsplit(":", 1)[0]
        # Checkpoint names are "after_qc", stage names are "qc"; map back.
        stage_name = {v: k for k, v in CHECKPOINTS.items()}.get(cp_name, cp_name)
        if stage_name in STAGE_ORDER:
            resume_from = STAGE_ORDER.index(stage_name) + 1
            repo.resolve_checkpoint(rec.run_id, rec.revision, cp_name)

    repo.update_status(rec.run_id, rec.revision, "RUNNING", "INIT")
    for idx, name in enumerate(STAGE_ORDER):
        if idx < resume_from:
            continue
        if cancel.is_cancelled(_key):
            _stopped(repo, rec, name)
            return
        if name == "report":
            continue
        stage = STAGES[name]
        if name == "ingest" and _data_present(ctx):
            # 数据已经在分析根下：不重复拷贝，但接入契约仍要写（报告要读）
            _ok, _why = _write_intake_contract(runner, ctx)
            repo.update_status(
                rec.run_id, rec.revision, "RUNNING", "ingest:present",
                error="" if _ok else f"接入契约未写成（不影响分析）：{_why}")
            continue
        _skip = skip_stage_for_h5ad(name, ctx)
        if _skip:
            repo.update_status(rec.run_id, rec.revision, "RUNNING",
                               name + ":skipped", error=_skip)
            continue
        if not stage.enabled(rec.config):
            # 「配置为只用 marker」「没配置图谱」「参考转移被关闭」在报告里
            # 是不同的原因；这里把原因写进事件，报告才能分开讲。
            note = ""
            if name == "transfer":
                method = str((rec.config.adjudicate or {}).get("method") or "")
                enabled_cfg = bool((rec.config.transfer or {}).get("enabled", True))
                _retire_transfer_outputs(runner, ctx)
                if method == "marker_only":
                    note = ("裁决方法设为「只用 marker」：跳过参考转移（CellTypist）"
                            "与双方法裁决，最终标签直接采用 marker 注释")
                elif not enabled_cfg:
                    note = ("配置中已关闭参考转移（CellTypist）：跳过该阶段，"
                            "裁决按「仅 marker」执行")
                ctx["transfer_ok"] = "0"
            repo.update_status(rec.run_id, rec.revision, "RUNNING", name + ":skipped",
                               error=note)
            continue
        if name == "transfer":
            if not _prepare_transfer(rec, ctx, repo, runner):
                continue
        repo.update_status(rec.run_id, rec.revision, "RUNNING", name)
        try:
            result = stage.execute(rec.config, runner, ctx)
        except Exception as exc:  # noqa: BLE001 - transfer is optional; others must fail
            if name == "transfer":
                reason = (f"参考转移运行异常（{type(exc).__name__}: {exc}），"
                          "已跳过；裁决改用 marker 证据")
                _retire_transfer_outputs(runner, ctx)
                _write_transfer_skipped(ctx, "", reason,
                                        reason_en="Reference transfer failed "
                                                  f"({type(exc).__name__}: {exc}); "
                                                  "skipped, adjudication uses marker evidence")
                repo.update_status(rec.run_id, rec.revision, "RUNNING",
                                   "transfer:skipped", error=reason[:1000])
                ctx["transfer_ok"] = "0"
                continue
            raise
        if cancel.is_cancelled(_key) or getattr(result, "stopped", False):
            _stopped(repo, rec, name)
            return
        if not result.ok:
            detail = (result.stderr or result.stdout)[-2000:]
            # argparse 报「不认识这个参数」说明 config/script_args.yaml 与
            # 计算主机上那份脚本不同步（换机器/换版本最常见）。直接点出来，
            # 否则用户只看到一屏 usage。
            if "unrecognized arguments" in detail:
                detail += ("\n\n[提示] 平台给该脚本传了它不认识的参数："
                           "config/script_args.yaml 的登记与这台机器上的脚本版本不一致，"
                           "按脚本 --help 的实际参数删掉多余项即可。")
            if name == "transfer":
                # 参考图谱只提供「第二份证据」：模型下不下来、离线部署、
                # 物种不匹配、输入缺 marker 列或脚本异常都不该让整条主线判死。
                # 裁决脚本在没有转移表时会退回只用 marker 证据；这里如实记
                # skipped、清除旧转移产物并把原因留给人看。
                reason = "参考转移不可用，裁决改用 marker 证据：" + detail[-400:]
                reason_en = "Reference transfer unavailable; adjudication uses marker evidence: " + detail[-400:]
                _retire_transfer_outputs(runner, ctx)
                _write_transfer_skipped(ctx, "", reason, reason_en=reason_en)
                repo.update_status(rec.run_id, rec.revision, "RUNNING",
                                   "transfer:skipped", error=reason[:1000])
                ctx["transfer_ok"] = "0"
                continue
            # 整合模式里 integration 是主线必要环节：后续 annotate/transfer/adjudicate
            # 全部以联合对象为主对象。它失败后若继续跑，注释会去找整合模式下根本
            # 不会生成的 p1/adata_p1.h5ad，报出的「找不到 p1」掩盖真正的整合错误。
            if name == "integration" and _integrated(rec.config):
                repo.update_status(
                    rec.run_id, rec.revision, "FAILED", "integration",
                    error=("整合阶段失败（下游注释/裁决依赖联合对象，任务已终止）：\n"
                           + detail[-1600:]))
                return
            if stage.optional:
                note = ("not implemented" if result.not_implemented else "failed")
                _tail = [ln.strip() for ln in detail.splitlines() if ln.strip()]
                _brief = (" | " + _tail[-1][-300:]) if _tail else ""
                repo.update_status(rec.run_id, rec.revision, "RUNNING",
                                   name + ":skipped",
                                   error=f"optional stage {name} {note}; mainline continues{_brief}")
                continue
            repo.update_status(rec.run_id, rec.revision, "FAILED", name, error=detail)
            return
        if name == "qc" and _integrated(rec.config):
            # 整合模式：逐样本做质控。主样本已经写到 qc/（报告沿用这个目录），
            # 其余样本各写 qc/<样本>/，出问题时能定位到具体样本而不是一张汇总表。
            for _sid, _path in _dirs[1:]:
                _c2 = dict(ctx)
                _c2["dataset_path"] = _path
                _c2["qc_out"] = f"{ctx['run_dir']}/qc/{_sid}"
                _r2 = stage.execute(rec.config, runner, _c2)
                repo.update_status(rec.run_id, rec.revision, "RUNNING",
                                   f"qc:{_sid}" + ("" if _r2.ok else ":failed"),
                                   error="" if _r2.ok else (_r2.stderr or "")[-600:])
        if name == "integration" and result.ok:
            # 整合产物成为后面所有阶段的主对象：注释/转移/裁决/稳定性都读它。
            if ctx.get("remote"):
                # 远程本地盘看不到远端文件；脚本 exit 0 即联合矩阵已写出
                _joint_s = master_h5ad_remote(ctx["run_dir"], True)
                ctx["h5ad"] = _joint_s
                ctx["integrated"] = "1"
                print(f"[worker] 主对象切换为联合矩阵 {_joint_s}", flush=True)
            else:
                _joint = Path(ctx["run_dir"]) / "integration" / "adata_integrated.h5ad"
                if _joint.is_file():
                    ctx["h5ad"] = str(_joint)
                    ctx["integrated"] = "1"
                    print(f"[worker] 主对象切换为联合矩阵 {_joint}", flush=True)
                else:
                    _why = ""
                    try:
                        _sum_p = Path(ctx["run_dir"]) / "integration" / "integration_summary.json"
                        if _sum_p.is_file():
                            _sum = json.loads(_sum_p.read_text(encoding="utf-8"))
                            _why = str(_sum.get("message") or "")
                            _extra = []
                            if _sum.get("empty_samples"):
                                _extra.append("QC 后 0 细胞：" + ", ".join(map(str, _sum["empty_samples"][:8])))
                            if _sum.get("failed_samples"):
                                _extra.append("读取失败：" + ", ".join(list(_sum["failed_samples"])[:8]))
                            if _extra:
                                _why += "（" + "；".join(_extra) + "）"
                    except Exception:  # noqa: BLE001 - 读取摘要失败不应掩盖主错误
                        _why = ""
                    repo.update_status(
                        rec.run_id, rec.revision, "FAILED", "integration",
                        error=("整合阶段没有产出 adata_integrated.h5ad，"
                               "下游注释无法在联合对象上运行。"
                               + (f"\n{_why}" if _why else "")))
                    return
        if name == "annotate":
            ctx["organism"] = _organism_from_annot(rec) or str(
                (rec.config.annotate or {}).get("organism", "auto"))
        if name == "adjudicate" and result.ok:
            # 最终标签写回主对象，否则下游模块按 p1 的初步 celltype 分组（见函数注释）
            _n = _apply_adjudicated_labels(
                str(ctx.get("h5ad") or ""),
                str(Path(ctx["run_dir"]) / "adjudicate" / "adjudication.csv"))
            if _n:
                print(f"[worker] 裁决后最终标签已写回主对象：{_n} 个细胞", flush=True)
        if name == "stability":
            # Reuse the grid for evaluation instead of recomputing it.
            ctx["stability_csv"] = f"{ctx['run_dir']}/stability/stability_long.csv"
        if name == "transfer":
            # Adjudication needs to know whether transfer produced a usable table.
            ctx["transfer_ok"] = "1" if result.ok else "0"
        if name in CHECKPOINTS and not auto:
            cp = CHECKPOINTS[name]
            arts = _pull_artifacts(repo, rec)
            repo.add_checkpoint(rec.run_id, rec.revision, cp, arts)
            repo.update_status(rec.run_id, rec.revision, "WAITING_APPROVAL", cp)
            return
    if cancel.is_cancelled(_key):
        _stopped(repo, rec, "sync")
        return
    repo.update_status(rec.run_id, rec.revision, "REPORTING", "sync")
    try:
        from cosmx_platform.services.sync import sync_run
        counts = sync_run(rec.run_id)
        print(f"[worker] synced {counts}", flush=True)
    except Exception as exc:  # noqa: BLE001 - sync failure must not lose the run
        print(f"[worker] sync failed: {exc}", flush=True)

    if cancel.is_cancelled(_key):
        _stopped(repo, rec, "report")
        return
    repo.update_status(rec.run_id, rec.revision, "REPORTING", "report")
    try:
        from cosmx_platform.services.samples_backfill import backfill_samples
        n = backfill_samples(repo, rec)
        print(f"[worker] sample metadata refreshed: {n}", flush=True)
    except Exception as exc:  # noqa: BLE001 - registry refresh is best effort
        print(f"[worker] sample backfill skipped: {exc}", flush=True)
    # 参考证据 B/C：只在本地有厂商 profile 时执行，失败不阻断出报告
    try:
        from cosmx_platform.services import reference_evidence as rv
        from cosmx_platform.services.objects import master_h5ad
        from cosmx_platform.config import run_dir as _rd
        _d = _rd(rec.run_id)
        # annotate 段是 dict（不是 BaseModel），取组织要按 dict 取，否则 AttributeError
        _ann = rec.config.annotate or {}
        _tissue = str((_ann.get("tissue") if isinstance(_ann, dict)
                       else getattr(_ann, "tissue", "")) or "")
        res = rv.run_checks(rec.run_id, _d, tissue=_tissue,
                            n_panel=rv.panel_size(master_h5ad(_d)))
        if res.get("profile"):
            print(f"[worker] reference evidence: {res}", flush=True)
    except Exception as exc:  # noqa: BLE001 - 少两节报告也比失败好
        print(f"[worker] reference evidence skipped: {exc}", flush=True)

    try:
        from cosmx_platform.services.report import render_report
        path = render_report(rec)
        repo.add_artifact(rec.run_id, rec.revision, path.name, str(path), "report",
                          path.stat().st_size)
    except Exception as exc:  # noqa: BLE001
        repo.update_status(rec.run_id, rec.revision, "FAILED", "report",
                           error=f"report rendering failed: {exc}"[:2000])
        return
    repo.update_status(rec.run_id, rec.revision, "COMPLETED", "report")


def _run_record(repo: SqliteRepo, runner: AnalysisRunner, rec) -> None:
    key = job_key(rec.run_id, rec.revision)
    token = cancel.CURRENT_JOB.set(key)
    try:
        # 从 pending() 到线程真正开跑之间，用户可能已把排队任务删除或停止：
        # 必须先原子地把 QUEUED 改成 RUNNING，领不到就直接退出，不能“删了又跑”。
        if not repo.claim_queued(rec.run_id, rec.revision):
            return
        execute_run(repo, runner, rec)
    except Exception as exc:  # noqa: BLE001 - worker must survive
        repo.update_status(rec.run_id, rec.revision, "FAILED", "WORKER",
                           error=f"{type(exc).__name__}: {exc}"[:2000])
    finally:
        cancel.clear(key)
        cancel.CURRENT_JOB.reset(token)


def main(poll_interval: float = 3.0) -> None:
    """Run forever, polling for queued runs with configurable parallelism."""
    from concurrent.futures import ThreadPoolExecutor

    s = get_settings()
    # 与 API 侧同样先做一次随包演示库的种子复制：worker 与 API 同时启动，
    # 若只有 API 做，worker 会先把状态目录建成空库，种子就被 dst.exists() 挡住了。
    seed_state_db(s)
    repo = SqliteRepo(db_path(s))
    runner = AnalysisRunner(s)
    cancel.set_checker(lambda key: _db_cancelled(repo, key))
    # 启动时先回收上一进程遗留的 RUNNING：worker 只领 QUEUED，否则这些任务
    # 会一直显示「运行中」却再也不会前进。
    try:
        # 启动时库里任何 RUNNING 都属于**上一个进程**（本进程还没开始领任务）。
        # 用 120s 会漏掉「刚开跑就被重启」的任务：它会永远停在运行中。
        # 单任务库只允许一个 worker（多实例见 README），因此这里可以严格回收。
        n = repo.reclaim_running(stale_seconds=0)
        if n:
            print(f"[worker] reclaimed {n} orphan RUNNING run(s) -> FAILED", flush=True)
    except Exception as exc:  # noqa: BLE001 - 回收失败不能挡住出货
        print(f"[worker] orphan reclaim skipped: {exc}", flush=True)
    print(f"[worker] watching {repo.db_path}, poll={poll_interval}s", flush=True)
    pool = ThreadPoolExecutor(max_workers=8, thread_name_prefix="mxworker")
    active: dict[str, object] = {}
    active_demands: dict[str, object] = {}
    wait_notes: dict[str, str] = {}
    try:
        while True:
            # 清理已结束的线程
            for rid in list(active):
                fut = active[rid]
                if getattr(fut, "done", lambda: False)():
                    active.pop(rid, None)
                    active_demands.pop(rid, None)
                    try:
                        fut.result()  # type: ignore[union-attr]
                    except Exception as exc:  # noqa: BLE001
                        print(f"[worker] thread failed for {rid}: {exc}", flush=True)
            try:
                limit = max_parallel_runs(s)
            except Exception:  # noqa: BLE001
                limit = 1
            pending = repo.pending() if len(active) < limit else []
            hw = None
            samples: dict[str, dict] = {}
            if pending:
                from cosmx_platform.services import scheduling
                hw = scheduling.hardware()
                try:
                    samples = {str(r["sample_id"]): r for r in repo.all_samples()}
                except Exception as exc:  # noqa: BLE001
                    print(f"[worker] sample registry unreadable: {exc}", flush=True)
                    samples = {}
            seen_runs: set[str] = set()
            for rec in pending:
                if len(active) >= limit:
                    break
                if rec.run_id in active or rec.run_id in seen_runs:
                    continue
                seen_runs.add(rec.run_id)
                demand = scheduling.estimate_run_demand(rec, samples)
                ok, why = scheduling.can_start(demand, active_demands, hw, limit)
                if not ok and not active:
                    # 空载时估算可能偏保守，或这台机器一次只够跑一个任务：
                    # 允许单任务启动，避免排在队首永远等下去。
                    print(f"[worker] run {rec.run_id} 空载启动（估算 {demand.mem_gb:.1f} GB："
                          f"{why}）", flush=True)
                    ok = True
                if not ok:
                    # 严格按提交顺序排队：队首资源不够时后面的也不插队。
                    if wait_notes.get(rec.run_id) != why:
                        wait_notes[rec.run_id] = why
                        print(f"[worker] run {rec.run_id} 继续排队：{why}"
                              f"（估算 {demand.mem_gb:.1f} GB，来源 {demand.source}）",
                              flush=True)
                    break
                wait_notes.pop(rec.run_id, None)
                active_demands[rec.run_id] = demand
                print(f"[worker] run {rec.run_id} rev {rec.revision} "
                      f"(parallel {len(active) + 1}/{limit}, 估算 {demand.mem_gb:.1f} GB)",
                      flush=True)
                active[rec.run_id] = pool.submit(_run_record, repo, runner, rec)
            time.sleep(poll_interval)
    finally:
        cancel.set_checker(None)
        pool.shutdown(wait=False)

if __name__ == "__main__":
    main()

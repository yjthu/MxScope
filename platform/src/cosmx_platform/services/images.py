"""FOV 图像集：把用户自己的形态学图像登记进来，供分割可视化模块使用。

平台本身只跑数值流程，不碰原图；但「分割到底准不准」必须看图。所以这里做一层
轻量文件管理：

* 一个「图像集」= 本地目录 ``data/image_sets/<set_id>/``，里面是原始 tif/png
* 元信息写在同目录 ``manifest.json``，不用改数据库
* 远程模式：分析前同步到服务器 ``<remote_runs_root>/_image_sets/<set_id>/``；
  本地模式（Windows）：图像集目录本身就是分析输入，不需要搬运
* ``list_sources()`` 额外扫描数据目录，把自带 ``CellLabels_*`` 的数据集也列成
  来源，这样不准备图也能直接看官方分割结果
"""
from __future__ import annotations

import json
import os
import posixpath
import re
import shutil
import time
import uuid
from pathlib import Path
from typing import Any

import paramiko

from cosmx_platform.config import (Settings, analysis_config, data_root_str,
                                   get_settings, is_remote)

IMAGE_EXT = {".tif", ".tiff", ".png", ".jpg", ".jpeg", ".bmp"}
MASK_HINTS = ("celllabel", "cell_label", "mask", "labels", "seg")
MAX_FILE_MB = 200

# 远程扫描结果缓存：目录内容变化不频繁，没必要每次开卡片都 ssh 一遍
_SRC_CACHE: dict[str, Any] = {"ts": 0.0, "data": None}
_CACHE_TTL = 120.0


def _root(s: Settings | None = None) -> Path:
    s = s or get_settings()
    p = s.home / "data" / "image_sets"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _remote_root() -> str:
    a = analysis_config(get_settings())
    return posixpath.join(str(a.get("remote_runs_root", "")).rstrip("/"), "_image_sets")


def _fov_no(name: str) -> int | None:
    s = Path(name).stem
    for pat in (r"[Ff][Oo][Vv][_\-]?(\d{1,3})", r"[_\-\s][Ff](\d{1,3})", r"(\d{1,3})"):
        m = re.search(pat, s)
        if m:
            return int(m.group(1))
    return None


def _role(name: str) -> str:
    low = name.lower()
    if "compartment" in low:
        return "ignore"
    return "mask" if any(h in low for h in MASK_HINTS) else "image"


def _safe_name(name: str) -> str:
    """只保留最后一段文件名，挡掉 ../ 之类。"""
    base = os.path.basename(str(name).replace("\\", "/")).strip()
    if not base or base.startswith("."):
        raise ValueError("文件名不合法")
    if Path(base).suffix.lower() not in IMAGE_EXT:
        raise ValueError(f"不支持的图像格式：{Path(base).suffix}（支持 tif/tiff/png/jpg/bmp）")
    return base


def _load(set_id: str, s: Settings | None = None) -> dict[str, Any]:
    p = _root(s) / set_id / "manifest.json"
    if not p.exists():
        raise ValueError("图像集不存在")
    return json.loads(p.read_text(encoding="utf-8"))


def _save(m: dict[str, Any], s: Settings | None = None) -> None:
    m["updated_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    p = _root(s) / m["set_id"] / "manifest.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(m, ensure_ascii=False, indent=1), encoding="utf-8")


def create(name: str = "", s: Settings | None = None) -> dict[str, Any]:
    set_id = "img" + uuid.uuid4().hex[:10]
    m = {
        "set_id": set_id,
        "name": (name or "").strip() or time.strftime("图像集 %m-%d %H:%M"),
        "files": [],
        "total_bytes": 0,
        "remote_dir": "",
        "synced": False,
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (_root(s) / set_id).mkdir(parents=True, exist_ok=True)
    _save(m, s)
    return m


def add_file(set_id: str, filename: str, blob: bytes, s: Settings | None = None) -> dict[str, Any]:
    """写入一张图；同名自动加后缀，避免覆盖。"""
    if len(blob) > MAX_FILE_MB * 1024 * 1024:
        raise ValueError(f"单张图不能超过 {MAX_FILE_MB} MB")
    m = _load(set_id, s)
    safe = _safe_name(filename)
    d = _root(s) / set_id
    target = d / safe
    if target.exists():
        stem, suf = Path(safe).stem, Path(safe).suffix
        i = 2
        while (d / f"{stem}_{i}{suf}").exists():
            i += 1
        safe = f"{stem}_{i}{suf}"
        target = d / safe
    target.write_bytes(blob)
    m["files"] = [f for f in m["files"] if f["name"] != safe]
    m["files"].append({
        "name": safe,
        "size": len(blob),
        "fov": _fov_no(safe),
        "role": _role(safe),
    })
    m["files"].sort(key=lambda f: (f["fov"] if f["fov"] is not None else 999, f["name"]))
    m["total_bytes"] = sum(f["size"] for f in m["files"])
    m["synced"] = False
    _save(m, s)
    return m


def delete(set_id: str, s: Settings | None = None) -> None:
    m = _load(set_id, s)
    d = _root(s) / set_id
    # 先删文件再删目录，Windows 上目录被占用时能给出更明确的错
    shutil.rmtree(d, ignore_errors=True)
    rd = m.get("remote_dir") or ""
    if rd and is_remote(s or get_settings()):
        try:
            _ssh(lambda c: c.exec_command(f"rm -rf '{rd}'")[1].channel.recv_exit_status())
        except Exception:  # noqa: BLE001 - 远程删不掉不影响本地
            pass


def list_sets(s: Settings | None = None) -> list[dict[str, Any]]:
    out = []
    for d in sorted(_root(s).iterdir()):
        mp = d / "manifest.json"
        if not mp.is_file():
            continue
        try:
            m = json.loads(mp.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            continue
        m["n_files"] = len(m.get("files", []))
        m["n_masks"] = sum(1 for f in m.get("files", []) if f.get("role") == "mask")
        out.append(m)
    out.sort(key=lambda x: x.get("created_at", ""), reverse=True)
    return out


def _ssh(fn):
    s = get_settings()
    a = analysis_config(s)
    host, user = a.get("ssh_host"), a.get("ssh_user")
    pw = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (host and user and pw):
        raise RuntimeError("远程模式未配置 SSH 凭据")
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(host, username=user, password=pw, timeout=30,
              look_for_keys=False, allow_agent=False)
    try:
        return fn(c)
    finally:
        c.close()


def sync_remote(set_id: str, s: Settings | None = None) -> dict[str, Any]:
    """把本地图像集传到服务器；已传过且大小一致就跳过。

    本地模式（Windows）没有服务器，图像集目录本身就是分析输入，直接标记为
    可用即可——否则界面上「同步」按钮永远失败。
    """
    s = s or get_settings()
    m = _load(set_id, s)
    local = _root(s) / set_id
    targets = [f for f in m["files"] if f["role"] != "ignore"]
    if not targets:
        raise ValueError("这个图像集里没有可用的图像")
    if not is_remote(s):
        m["remote_dir"] = str(local)
        m["synced"] = True
        _save(m, s)
        return {"set_id": set_id, "remote_dir": str(local), "uploaded": 0,
                "mode": "local"}
    remote = posixpath.join(_remote_root(), set_id)

    def work(c):
        sftp = c.open_sftp()
        try:
            c.exec_command(f"mkdir -p '{remote}'")[1].channel.recv_exit_status()
            sent = 0
            for f in targets:
                rp = posixpath.join(remote, f["name"])
                try:
                    if sftp.stat(rp).st_size == f["size"]:
                        continue
                except OSError:
                    pass
                sftp.put(str(local / f["name"]), rp)
                sent += 1
            return sent
        finally:
            sftp.close()

    sent = _ssh(work)
    m["remote_dir"] = remote
    m["synced"] = True
    _save(m, s)
    return {"set_id": set_id, "remote_dir": remote, "uploaded": sent}


def list_sources(force: bool = False, run_id: str = "",
                 s: Settings | None = None) -> list[dict[str, Any]]:
    """可作为「分割可视化」输入的目录：数据集目录 + 已上传图像集。

    ``run_id`` 给了就把**当前任务自己的数据目录**与它的**同级目录**也加进来：
    真实导出经常是「csv 在一个目录、原图在同级的 <run>/RawMorphologyImages」，
    只按全局数据根扫一层，用户会看到「下拉里没有我这个样本」。
    """
    s = s or get_settings()
    out: list[dict[str, Any]] = []
    now = time.time()
    if force or not _SRC_CACHE["data"] or now - _SRC_CACHE["ts"] > _CACHE_TTL:
        out = _scan_datasets(s)
        _SRC_CACHE["data"] = out
        _SRC_CACHE["ts"] = now
    else:
        out = list(_SRC_CACHE["data"])

    local_mode = not is_remote(s)
    for m in list_sets(s):
        # 本地模式没有「上传」这一步，图像集目录直接就是输入
        usable = local_mode or (m.get("synced") and m.get("remote_dir"))
        if not usable:
            continue
        imgs = [f for f in m["files"] if f["role"] == "image"]
        masks = [f for f in m["files"] if f["role"] == "mask"]
        out.append({
            "kind": "upload",
            "path": (str(_root(s) / m["set_id"]) if local_mode
                     else m["remote_dir"]),
            "name": m["name"],
            "label": f"{m['name']}（{'本地' if local_mode else '已上传'} {len(m['files'])} 张）",
            "n_images": len(imgs),
            "n_masks": len(masks),
            "fovs": sorted({f["fov"] for f in m["files"] if f["fov"] is not None}),
            "set_id": m["set_id"],
        })
    if run_id:
        seen = {str(x.get("path") or "").rstrip("/\\") for x in out}
        for extra in _run_image_sources(run_id, s):
            key = str(extra.get("path") or "").rstrip("/\\")
            if key and key not in seen:
                out.append(extra)
                seen.add(key)
    return out


def _count_dir_local(d: Path, max_depth: int = 4) -> tuple[int, int]:
    """(图片数, 分割标签数)。CompartmentLabels 不算分割，和扫描口径一致。"""
    n_img = n_mask = 0
    base_depth = len(d.parts)
    for cur, dirs, files in os.walk(d):
        if len(Path(cur).parts) - base_depth >= max_depth:
            dirs[:] = []
        for fn in files:
            low = fn.lower()
            if Path(fn).suffix.lower() not in IMAGE_EXT:
                continue
            if "compartment" in low or "compartmentlabels" in cur.lower():
                continue
            n_img += 1
            if "celllabel" in low or "_mask" in low:
                n_mask += 1
    return n_img, n_mask


def probe_dir(path: str, s: Settings | None = None) -> dict[str, Any]:
    """快速判断一个目录能不能当图像来源。

    前端在选择/粘贴路径后立刻调用：目录不存在、目录里没有 tif/png 都当场提示，
    不用等到点「运行」才由脚本报错。远程模式要真去服务器数一次。
    """
    import shlex

    s = s or get_settings()
    base = str(path or "").strip().rstrip("/\\")
    out: dict[str, Any] = {"path": base, "exists": False, "n_images": 0,
                           "n_masks": 0, "remote": bool(is_remote(s)), "error": ""}
    if not base:
        out["error"] = "路径为空"
        return out

    if out["remote"]:
        script = (
            f'd="{base}"; '
            '[ -d "$d" ] || { echo "NO_DIR"; exit 0; }; '
            'n=$(find "$d" -maxdepth 4 -type f 2>/dev/null '
            "| grep -icE '\\.(tif|tiff)$'); "
            'o=$(find "$d" -maxdepth 4 -type f 2>/dev/null '
            "| grep -icE '\\.(png|jpg|jpeg|bmp)$'); "
            'm=$(find "$d" -maxdepth 4 -type f 2>/dev/null '
            "| grep -iE 'celllabel|_mask' | grep -iv compartment | wc -l); "
            'echo "$n|$m|$o"'
        )
        try:
            def work(c):
                _, o, _ = c.exec_command("bash -lc " + shlex.quote(script))
                return o.read().decode("utf-8", "replace").strip()

            raw = _ssh(work)
        except Exception as exc:  # noqa: BLE001 - 连不上就交给脚本兜底
            out["error"] = f"服务器探测失败：{str(exc)[:80]}"
            return out
        if raw.startswith("NO_DIR"):
            out["error"] = "目录在服务器上不存在"
            return out
        try:
            parts = [int(x) for x in raw.split("|")[:3]]
            n_img, n_mask, n_other = parts
        except ValueError:
            out["error"] = "服务器返回无法解析"
            return out
        out.update(exists=True, n_images=n_img, n_masks=n_mask, n_other=n_other)
        return out

    q = Path(base)
    if not q.is_dir():
        out["error"] = "目录不存在"
        return out
    n_tif = n_other = n_mask = 0
    depth0 = len(q.parts)
    for cur, dirs, files in os.walk(q):
        if len(Path(cur).parts) - depth0 >= 4:
            dirs[:] = []
        for fn in files:
            ext = Path(fn).suffix.lower()
            if ext not in IMAGE_EXT:
                continue
            low = fn.lower()
            if "compartment" in low or "compartmentlabels" in cur.lower():
                continue
            if ext in (".tif", ".tiff"):
                n_tif += 1
            else:
                n_other += 1
            if "celllabel" in low or "_mask" in low:
                n_mask += 1
    out.update(exists=True, n_images=n_tif, n_other=n_other, n_masks=n_mask)
    return out


def _run_image_sources(run_id: str, s: Settings | None = None) -> list[dict[str, Any]]:
    """当前任务的数据目录 + 它的同级目录里带图的那些。

    用户的真实场景：扫描注册的目录里只有 csv.gz（图像在导出包的另一个位置），
    这时「图像来源」下拉里看不到任何可用目录。把任务自己的目录与同级目录补进
    候选，就能直接在界面里选到，不用去改配置。
    """
    try:
        from cosmx_platform.config import db_path
        from cosmx_platform.repositories.sqlite_repo import SqliteRepo
        from cosmx_platform.workers.worker import build_context

        s = s or get_settings()
        rec = SqliteRepo(db_path(s)).get_run(run_id)
        if rec is None:
            return []
        ctx = build_context(rec)
    except Exception:  # noqa: BLE001 - 路径解析失败不该让下拉整体为空
        return []

    ds = str(ctx.get("dataset_path") or "").rstrip("/\\")
    if not ds:
        return []
    out: list[dict[str, Any]] = []
    if ctx.get("remote"):
        # 远程模式下目录在服务器上，只有确认真存在才给；计数留给脚本
        try:
            out_path = ds
            if _dir_has_images(ds, ctx):
                out.append(_dataset_entry(out_path, posixpath.basename(out_path), 0, 0))
        except Exception:  # noqa: BLE001
            pass
        return out

    base = Path(ds)
    if not base.is_dir():
        return []
    n_img, n_mask = _count_dir_local(base)
    if n_img:
        out.append(_dataset_entry(ds, base.name, n_img, n_mask))
    # 同级目录：CosMx 常见做法是 <样本>/<run>/RawMorphologyImages，样本目录里没图
    parent = base.parent
    for entry in _scan_local_datasets(parent):
        if Path(entry["path"]).resolve() != base.resolve():
            out.append(entry)
    return out


def _scan_datasets(s: Settings) -> list[dict[str, Any]]:
    """找出数据根下带图像（最好还带 CellLabels）的样本目录。

    远程模式走一次 shell 扫服务器；本地模式直接用 pathlib 扫，逻辑一致但
    不会去连不存在的 SSH。
    """
    root = data_root_str(s).rstrip("/\\")
    if not root:
        return []
    if not is_remote(s):
        return _scan_local_datasets(Path(root))
    script = (
        f"for d in {root}/*/; do "
        "n=$(find \"$d\" -maxdepth 4 -type f 2>/dev/null "
        "| grep -icE '\\.(tif|tiff|png|jpg|jpeg)$'); "
        # CompartmentLabels 是核/质/膜分区图，不是细胞分割，不计数
        "m=$(find \"$d\" -maxdepth 4 -type f 2>/dev/null "
        "| grep -iE 'celllabel|_mask' | grep -iv compartment | wc -l); "
        "if [ \"$n\" -gt 0 ]; then echo \"$d|$n|$m\"; fi; done"
    )
    try:
        def work(c):
            # 用 shlex 包一层：脚本内部有单引号和 $d，json.dumps 的双引号会提前截断
            import shlex
            _, o, _ = c.exec_command("bash -lc " + shlex.quote(script))
            return o.read().decode("utf-8", "replace")

        raw = _ssh(work)
    except Exception:  # noqa: BLE001 - 扫描失败就只返回上传集
        return []

    out = []
    for line in raw.splitlines():
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 3:
            continue
        path = parts[0].rstrip("/")
        try:
            n_img, n_mask = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        name = posixpath.basename(path)
        out.append(_dataset_entry(path, name, n_img, n_mask))
    out.sort(key=lambda x: x["name"])
    return out


def _dataset_entry(path: str, name: str, n_img: int, n_mask: int) -> dict[str, Any]:
    return {
        "kind": "dataset",
        "path": path,
        "name": name,
        # 中英两版给前端挑（界面语言在客户端定，服务端只提供两种写法）
        "label": f"{name}（数据集，{n_img} 张图"
                 f"{'，' + str(n_mask) + ' 个分割标签' if n_mask else '，无分割标签'}）",
        "label_en": f"{name} (dataset, {n_img} images, "
                    f"{str(n_mask) + ' label masks' if n_mask else 'no label mask'})",
        "n_images": n_img,
        "n_masks": n_mask,
        "fovs": [],
    }


def _scan_local_datasets(root: Path, max_depth: int = 4) -> list[dict[str, Any]]:
    """本地模式下的同一份扫描：数图与分割标签，跳过 CompartmentLabels。

    必须递归：CosMx 原始数据是 ``<dataset>/<run>/{RawMorphologyImages,
    CellLabels}/xxx.tif``，只看一层会数出 0 张图，于是「图像来源」下拉是空的，
    分割可视化根本没法选输入。
    """
    if not root.is_dir():
        return []
    out: list[dict[str, Any]] = []
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        n_img, n_mask = _count_dir_local(d, max_depth)
        if not n_img:
            continue
        out.append(_dataset_entry(str(d), d.name, n_img, n_mask))
    return out


def local_file(set_id: str, name: str, s: Settings | None = None) -> Path:
    safe = _safe_name(name)
    p = _root(s) / set_id / safe
    if not p.is_file():
        raise ValueError("文件不存在")
    return p

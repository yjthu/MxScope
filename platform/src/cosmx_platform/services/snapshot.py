"""修订前的产物快照。

修订（revise）是同一个 run 目录里重跑受影响的阶段，同名文件会被覆盖：旧版的
图、表、中间产物就没了（报告本身按 ``report_r<N>.html`` 留着，但文件不在）。

这里在开跑前把目录里「小而有用」的文件复制一份到 ``_prev_r<N>/``：

* 不复制大二进制（``.h5ad`` / ``.h5`` / ``.tif`` / ``.zarr``）：动辄几 GB，
  而「回看上一版」靠的是报告内嵌图与 CSV；
* 不复制 ``report_r*.html``：报告按版本命名，本来就不会被覆盖；
* 不复制 ``_prev_*``：快照不会套娃。

失败一律吞掉：快照是附加价值，不能因为磁盘满/权限问题挡住分析。
"""
from __future__ import annotations

import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

SKIP_SUFFIX = {".h5ad", ".h5", ".tif", ".tiff", ".zarr", ".zip"}
MAX_FILE_MB = 200


def snapshot_before_revision(run_dir: Path, parent_revision: int,
                             max_file_mb: float = MAX_FILE_MB) -> dict:
    """把 run_dir 复制一份到 ``_prev_r<parent_revision>/``。

    Returns:
        ``{"skipped": bool, "target": str, "copied": int, "bytes": int,
        "skipped_large": int, "skipped_binary": int, "error": str}``
    """
    info = {"skipped": False, "target": "", "copied": 0, "bytes": 0,
            "skipped_large": 0, "skipped_binary": 0, "error": ""}
    try:
        base = Path(run_dir)
        if not base.is_dir():
            info["skipped"] = True
            info["error"] = "任务目录不存在"
            return info
        target = base / f"_prev_r{int(parent_revision)}"
        info["target"] = str(target)
        if (target / "SNAPSHOT.json").is_file():
            info["skipped"] = True
            return info

        copied = 0
        nbytes = 0
        for p in sorted(base.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(base)
            if rel.parts and rel.parts[0].startswith("_prev_"):
                continue
            if p.name.startswith("report_r") and p.suffix == ".html":
                continue
            if p.suffix.lower() in SKIP_SUFFIX:
                info["skipped_binary"] += 1
                continue
            try:
                size = p.stat().st_size
            except OSError:
                continue
            if size > max_file_mb * 1024 * 1024:
                info["skipped_large"] += 1
                continue
            dst = target / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, dst)
            copied += 1
            nbytes += size

        target.mkdir(parents=True, exist_ok=True)
        (target / "SNAPSHOT.json").write_text(json.dumps({
            "parent_revision": int(parent_revision),
            "created_at": datetime.now(timezone.utc).isoformat(),
            "copied": copied,
            "bytes": nbytes,
            "skipped_large": info["skipped_large"],
            "skipped_binary": info["skipped_binary"],
            "note": "修订重跑会覆盖同名文件；这里是上一版的快照（大二进制未复制）",
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        info["copied"] = copied
        info["bytes"] = nbytes
    except Exception as exc:  # noqa: BLE001 - 快照失败不能挡住分析
        info["error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    return info

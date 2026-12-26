# -*- coding: utf-8 -*-
"""组装 Windows「细胞分割补丁包」payload（torch CPU + cellpose + cpsam_v2 权重）。

主安装包默认不带 cellpose（体积大且多数用户用不到）。本补丁在主程序安装目录上
叠加：``runtime/Lib/site-packages`` 里相对完整版运行时新增的包（torch / torchvision
/ cellpose 及其依赖）+ ``models/cpsam_v2`` 权重（Cellpose-SAM，离线加载）+ 最新
``platform/win/launcher.py``（设置 ``CELLPOSE_LOCAL_MODELS_PATH``，不联网）。

前置：``_internal/_winbuild/seg/runtime`` 已由 pip --target 备好（与 full/runtime
同一 Python 3.12 嵌入式）。增量 = seg/runtime 中相对 full/runtime 新增/变化的文件。
"""
from __future__ import annotations

import hashlib
import shutil
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BUILD = REPO / "_internal" / "_winbuild"
SEG_RUNTIME = BUILD / "seg" / "runtime"
FULL_RUNTIME = BUILD / "full" / "runtime"
STAGE = BUILD / "seg_stage" / "app"
WEIGHT = REPO / "data_local" / "cpsam_v2"
OLD = REPO / "_internal" / ".trash" / "winbuild-old"


def stale(p: Path) -> None:
    if not p.exists():
        return
    OLD.mkdir(parents=True, exist_ok=True)
    shutil.move(str(p), str(OLD / f"{p.name}-{time.strftime('%H%M%S')}"))


def sha1(p: Path) -> str:
    h = hashlib.sha1()
    with open(p, "rb") as fh:
        while True:
            b = fh.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main() -> None:
    assert SEG_RUNTIME.is_dir(), f"缺少分割运行时：{SEG_RUNTIME}"
    assert FULL_RUNTIME.is_dir(), f"缺少完整版运行时：{FULL_RUNTIME}"
    assert WEIGHT.is_file(), f"缺少 Cellpose-SAM 权重：{WEIGHT}"
    if STAGE.exists():
        stale(STAGE)
    STAGE.mkdir(parents=True, exist_ok=True)

    new_files = 0
    skip_cache = 0
    total = 0
    for p in SEG_RUNTIME.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(SEG_RUNTIME)
        if "__pycache__" in rel.parts or p.suffix == ".pyc":
            skip_cache += 1
            continue
        q = FULL_RUNTIME / rel
        if q.exists() and q.stat().st_size == p.stat().st_size and sha1(q) == sha1(p):
            continue
        out = STAGE / "runtime" / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, out)
        new_files += 1
        total += p.stat().st_size

    models = STAGE / "models"
    models.mkdir(parents=True, exist_ok=True)
    shutil.copy2(WEIGHT, models / "cpsam_v2")
    total += WEIGHT.stat().st_size

    launcher = STAGE / "platform" / "win" / "launcher.py"
    launcher.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(REPO / "platform" / "win" / "launcher.py", launcher)
    # 图标也顺带更新（旧版包内 ico 是全 PNG 帧，个别 Shell 表面会回落默认图标）
    shutil.copy2(REPO / "deploy" / "windows" / "mxscope.ico", STAGE / "mxscope.ico")
    seg_script = STAGE / "platform" / "remote_scripts" / "segment_mosaiik.py"
    seg_script.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(REPO / "platform" / "remote_scripts" / "segment_mosaiik.py", seg_script)

    print(f"runtime new files: {new_files}（跳过 pycache {skip_cache}）"
          f" | 总体积 {total / 1e6:.1f} MB")
    print("stage:", STAGE)


if __name__ == "__main__":
    main()

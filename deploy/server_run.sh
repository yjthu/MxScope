#!/usr/bin/env bash
# 统一运行入口：线程数 / TMPDIR / pip 缓存 / HDF5 文件锁四项固定
#
# 安装位置假定为 <BASE>/cosmx/code/server_run.sh，因此 BASE 由脚本自身路径推导，
# 不需要写死任何绝对路径：
#     <BASE>/cosmx/code/server_run.sh  ->  BASE = <BASE>
#     <BASE>/envs/cosmx/bin/python     ->  分析解释器
# 目录布局不同时用 COSMX_BASE / COSMX_VENV 覆盖即可。
set -euo pipefail
SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${COSMX_BASE:-$(cd "$SELF_DIR/../.." && pwd)}"
VENV="${COSMX_VENV:-$BASE/envs/cosmx}"

export TMPDIR="${TMPDIR:-$BASE/tmp}"
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-$BASE/.pipcache}"
# NFS 上没有可靠的 flock，HDF5 默认文件锁会让 h5ad 读挂住
export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1
export CELLPOSE_LOCAL_MODELS_PATH="${CELLPOSE_LOCAL_MODELS_PATH:-$BASE/software/cellpose_models}"
mkdir -p "$TMPDIR"
exec "$VENV/bin/python" "$@"

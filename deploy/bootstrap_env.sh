#!/usr/bin/env bash
# 在 Linux 分析服务器上初始化 MxScope 分析环境（venv + pip）
# 约束：目标盘若是 NFSv3(local_lock=none)，不能用 conda create，只能用 venv + pip
# 约束：CUDA 12.2 上限的驱动需用 cu121 构建的 torch（且 <=2.5.x 才有 cp311 wheel）
# 用法：COSMX_BASE=/data/<项目目录> nohup setsid bash deploy/bootstrap_env.sh > logs/bootstrap_env.log 2>&1 &

set -uo pipefail

BASE="${COSMX_BASE:-/opt/mxscope}"
ROOT="${COSMX_ROOT:-$BASE/cosmx}"
VENV="${COSMX_VENV:-$BASE/envs/cosmx}"

export TMPDIR=$BASE/tmp
export PIP_CACHE_DIR=$BASE/.pipcache
export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
mkdir -p "$TMPDIR" "$PIP_CACHE_DIR" "$BASE/envs" "$ROOT/logs"

echo "[$(date '+%F %T')] start"

# 优先 3.11：torch cu121 有 cp311 wheel，且 scanpy/spatialdata 支持良好
PY=""
# 候选解释器：优先 COSMX_PYTHON 显式指定，否则在 PATH 里找 3.11/3.12/3
for c in \
  ${COSMX_PYTHON:-} \
  "$(command -v python3.11 || true)" \
  "$(command -v python3.12 || true)" \
  "$(command -v python3 || true)"
do
  [ -x "$c" ] || continue
  v=$("$c" -c 'import sys;print("%d.%d"%sys.version_info[:2])' 2>/dev/null || echo "0.0")
  has_pip=$("$c" -c 'import ensurepip' 2>/dev/null && echo yes || echo no)
  echo "  candidate $c -> $v (ensurepip=$has_pip)"
  if [ "$has_pip" = "yes" ]; then PY="$c"; break; fi
done
[ -z "$PY" ] && { echo "[error] no python with ensurepip found"; exit 1; }
echo "[$(date '+%F %T')] using $PY"

rm -rf "$VENV"
"$PY" -m venv "$VENV" || { echo "[error] venv failed"; exit 1; }

"$VENV/bin/python" -m pip install --upgrade pip wheel setuptools \
  || { echo "[error] pip bootstrap failed"; exit 1; }

echo "[$(date '+%F %T')] installing torch cu121 (pinned)"
"$VENV/bin/python" -m pip install torch==2.5.1 torchvision==0.20.1 \
  --index-url https://download.pytorch.org/whl/cu121 \
  || { echo "[error] torch install failed"; exit 1; }

echo "[$(date '+%F %T')] installing core requirements"
"$VENV/bin/python" -m pip install -r "$ROOT/code/requirements.txt" -c "$ROOT/code/constraints.txt" \
  || { echo "[error] core install failed"; exit 1; }

echo "[$(date '+%F %T')] installing optional requirements"
"$VENV/bin/python" -m pip install -r "$ROOT/code/requirements-optional.txt" -c "$ROOT/code/constraints.txt" \
  && echo "[ok] optional installed" \
  || echo "[warn] optional install failed, core stack still usable"

"$VENV/bin/python" -m pip freeze > "$ROOT/logs/env_freeze.txt" 2>/dev/null

"$VENV/bin/python" - <<'PYEOF'
import torch, scanpy, spatialdata
print("torch", torch.__version__, "cuda_build", torch.version.cuda, "cuda_available", torch.cuda.is_available())
if torch.cuda.is_available():
    print("gpu", torch.cuda.get_device_name(0))
print("scanpy", scanpy.__version__, "spatialdata", spatialdata.__version__)
PYEOF

echo "[$(date '+%F %T')] done"

#!/usr/bin/env bash
# MxScope Linux 启动：API + 后台 worker 一起拉起，Ctrl+C 一起退出。
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PLATFORM="$ROOT/platform"
VENV="$PLATFORM/.venv"
PORT="${PORT:-8765}"
# 监听地址：默认只给本机；内网/公网部署用 COSMX_HOST=0.0.0.0
HOST="${COSMX_HOST:-127.0.0.1}"

if [ ! -x "$VENV/bin/python" ]; then
  echo "还没有虚拟环境：先运行 ./install.sh"
  exit 1
fi
if [ ! -f "$PLATFORM/config/linux.yaml" ]; then
  "$VENV/bin/python" "$PLATFORM/scripts/gen_config.py" --profile linux --port "$PORT"
fi

export COSMX_CONFIG_PROFILE="${COSMX_CONFIG_PROFILE:-linux}"
export PYTHONUTF8=1
# NFS 上 HDF5 默认的文件锁不可用，读 h5ad 会报 "Unable to lock file"。
# 分析子进程由平台再传一次，这里同时导出，手动跑脚本也不踩。
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export PYTHONUNBUFFERED=1
export PYTHONPATH="$PLATFORM/src${PYTHONPATH:+:$PYTHONPATH}"

cd "$PLATFORM"
echo "MxScope 启动中：http://$HOST:$PORT/    （Ctrl+C 停止）"
"$VENV/bin/python" -m uvicorn cosmx_platform.main:app \
    --host "$HOST" --port "$PORT" --log-level info &
API=$!
"$VENV/bin/python" -m cosmx_platform.workers.worker &
WORKER=$!

cleanup() {
  kill "$API" "$WORKER" 2>/dev/null || true
  wait 2>/dev/null || true
}
trap cleanup INT TERM EXIT

wait "$API"

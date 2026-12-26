#!/usr/bin/env bash
# 容器入口：首次启动时把演示快照灌进任务卷，然后正常启动。
#
# 为什么不在 compose 里直接把快照只读挂到 /app/platform/runs：
# API 启动后还要写 trial.json、sources 同步、日志等，只读挂载会直接报错。
# 所以这里「拷贝一次」进命名卷，之后所有写操作都落在卷里。
set -euo pipefail

RUNS=/app/platform/runs
SNAP=/app/demo-snapshot

if [ -d "$SNAP" ] && [ ! -f "$RUNS/platform.db" ]; then
  echo "[entrypoint] 首次启动：导入演示快照 $SNAP"
  mkdir -p "$RUNS"
  cp -a "$SNAP/runs/." "$RUNS"/ 2>/dev/null || true
  for extra in runs_protein runs_joint; do
    if [ -d "$SNAP/$extra" ]; then
      cp -a "$SNAP/$extra" /app/platform/ 2>/dev/null || true
      echo "[entrypoint]   + $extra"
    fi
  done
  # 快照里的 DB 是只读演示库：清掉残留的 WAL/SHM，避免 SQLite 拿旧日志回放
  rm -f "$RUNS/platform.db-wal" "$RUNS/platform.db-shm" 2>/dev/null || true
  echo "[entrypoint] 演示快照导入完成"
elif [ -d "$SNAP" ]; then
  echo "[entrypoint] 任务库已存在，跳过快照导入"
else
  echo "[entrypoint] 没有演示快照（/app/demo-snapshot），以空任务库启动"
fi

exec "$@"

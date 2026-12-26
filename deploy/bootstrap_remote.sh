#!/usr/bin/env bash
# MxScope 项目：Linux 服务器端目录骨架初始化
# 目标根目录：$COSMX_ROOT（默认 /opt/mxscope/cosmx）
# 用法（在分析服务器上执行）：COSMX_ROOT=/data/<项目目录> bash bootstrap_remote.sh
# 幂等：重复执行只补缺失目录，不覆盖已有环境。

set -euo pipefail

ROOT="${COSMX_ROOT:-/opt/mxscope/cosmx}"

echo "==> 目标根目录: $ROOT"
if [ ! -d "$ROOT" ]; then
  echo "!! 目录不存在，请先创建: mkdir -p $ROOT" >&2
  exit 1
fi

# 1. 目录骨架
mkdir -p "$ROOT"/src/cosmx_agent \
         "$ROOT"/scripts \
         "$ROOT"/configs \
         "$ROOT"/tests \
         "$ROOT"/notebooks \
         "$ROOT"/docs \
         "$ROOT"/data/raw \
         "$ROOT"/data/interim \
         "$ROOT"/data/processed \
         "$ROOT"/refs/atlases \
         "$ROOT"/refs/panels \
         "$ROOT"/runs \
         "$ROOT"/envs \
         "$ROOT"/logs

# 2. 忽略规则
if [ ! -f "$ROOT/.gitignore" ]; then
  cat > "$ROOT/.gitignore" <<'EOF'
data/
runs/
logs/
envs/
*.sif
**/__pycache__/
*.pyc
.ipynb_checkpoints/
.env
EOF
fi

# 3. 数据约定
if [ ! -f "$ROOT/data/README" ]; then
  cat > "$ROOT/data/README" <<'EOF'
raw/       原始 CosMx 下机目录，只读，禁止原地修改；建议用软链指向实际存储
interim/   解析后的中间产物（zarr / SpatialData）
processed/ 分析结果
命名约定: <dataset_id>/<run_id>/
EOF
fi

# 4. conda 环境
CONDA_BIN="$(command -v mamba || command -v conda || true)"
if [ -z "$CONDA_BIN" ]; then
  echo "!! 未找到 conda/mamba，请先 module load 或安装 micromamba" >&2
  exit 1
fi
ENVP="$ROOT/envs/cosmx-agent"
echo "==> 使用: $CONDA_BIN"
if [ -d "$ENVP" ]; then
  echo "==> 环境已存在，跳过: $ENVP"
else
  "$CONDA_BIN" env create -p "$ENVP" -f "$(dirname "$0")/environment.yml"
fi

# 5. 注册 kernel
"$ENVP/bin/python" -m ipykernel install --user \
  --name cosmx-agent --display-name "Python (cosmx-agent)" >/dev/null 2>&1 || true

# 6. git 初始化
if [ ! -d "$ROOT/.git" ]; then
  git -C "$ROOT" init -q && echo "==> 已初始化 git 仓库"
fi

cat <<EOF

==> 完成
  conda activate $ENVP
  export COSMX_ROOT=$ROOT

后续：
  1. torch/CUDA 按驱动单独装：
     $ENVP/bin/pip install torch --index-url https://download.pytorch.org/whl/cu121
  2. ProSeg(Rust)/Baysor(Julia) 用 Apptainer 隔离，不进本环境
  3. 原始数据用软链：ln -s <实际路径> $ROOT/data/raw/<dataset_id>
  4. 首次核对：
     $ENVP/bin/python scripts/cosmx_qc_audit.py --dir data/raw/<dataset_id> --out runs/_audit
EOF

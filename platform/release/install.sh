#!/usr/bin/env bash
# MxScope Linux 安装脚本：建 venv、装依赖、生成本机配置。
#   ./install.sh              # 装 Web + 分析依赖（首次 3~8 分钟）
#   ./install.sh --web-only   # 只装 Web 层（先看看界面）
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PLATFORM="$ROOT/platform"
VENV="$PLATFORM/.venv"
PY="${PYTHON:-python3}"
PORT="${PORT:-8765}"

WEB_ONLY=0
ACCEPT=0
STATE_DIR=""
for arg in "$@"; do
  case "$arg" in
    --web-only) WEB_ONLY=1 ;;
    --accept-license) ACCEPT=1 ;;
    --state-dir=*) STATE_DIR="${arg#--state-dir=}" ;;
    -h|--help) sed -n '2,8p' "$0"; exit 0 ;;
  esac
done

# ---- 许可确认（开源 GPL-3.0-or-later；商业许可与服务可选）--------------------
if [ "$ACCEPT" != "1" ]; then
  echo
  echo "许可：本软件以 GPL-3.0-or-later 开源，任何人（含企业）可免费使用、修改与分发，"
  echo "      再分发须遵守 GPL（提供对应源代码、保留声明、不附加额外限制）。"
  echo "  LICENSE                    GPL-3.0-or-later 全文"
  echo "  NOTICE.md / LICENSE.en     授权与声明（中 / 英；含商业许可与服务说明）"
  echo "  LICENSE-COMMERCIAL.md/.en  商业许可与商业服务要点（可选付费）"
  echo "  THIRD-PARTY.md / DATA-SOURCES.md  第三方许可、演示数据来源与 CC-BY 署名"
  echo "  联系：yanlizhang12@mail.tsinghua.edu.cn  +86-010-62772736 / +86-010-62783170"
  echo "继续安装即表示你已阅读并同意遵守 GPL 条款；本提示不限制 GPL 授予你的权利。"
  echo "自动化安装可加 --accept-license 跳过本提示。"
  echo
  if [ -t 0 ] && [ -t 1 ]; then
    printf "输入 yes 表示已阅读并接受："
    read -r answer
    if [ "$answer" != "yes" ]; then
      echo "未确认许可，安装终止。"
      exit 2
    fi
  else
    echo "当前为非交互运行：确认接受请加 --accept-license 重跑。"
    exit 2
  fi
fi

echo "== MxScope 安装 =="
echo "目录   $ROOT"
echo "Python $($PY -V 2>&1)"

$PY - <<'EOF'
import sys
if sys.version_info < (3, 11):
    sys.exit("需要 Python 3.11 或更高版本（建议 3.12）")
if sys.version_info[:2] >= (3, 13):
    # scanpy/numba/leidenalg 的 wheel 在新版 Python 上跟得慢，先提醒一句，
    # 装不上时用户知道该换 3.12 而不是以为包坏了。
    print("提示：当前 Python %d.%d，scanpy/numba 在新版本上偶有安装问题；"
          "若装不上，请换 Python 3.12 后重建环境。" % sys.version_info[:2])
EOF

if [ ! -d "$VENV" ]; then
  echo "[1/4] 创建虚拟环境 $VENV"
  "$PY" -m venv "$VENV" || {
    echo "创建 venv 失败：Debian/Ubuntu 先装 python3-venv（apt install python3-venv）"
    exit 1
  }
else
  echo "[1/4] 复用已有虚拟环境"
fi

echo "[2/4] 安装依赖"
"$VENV/bin/python" -m pip install -U pip wheel -q
# Web 层永远要装：requirements-linux.txt 只有分析/绘图依赖（scanpy 那一套），
# 少这一步装出来的环境连 uvicorn 都没有，start.sh 会直接报 No module named uvicorn。
# Windows 的 launcher.py 是 install / install-analysis 两步，这里保持等价行为。
"$VENV/bin/python" -m pip install -q \
  "fastapi>=0.115" "uvicorn[standard]>=0.34" "pydantic-settings>=2.6" \
  "jinja2>=3.1" "httpx>=0.28" "pyyaml>=6.0" "paramiko>=3.5" "numpy>=1.26" "pandas>=2.2"
if [ "$WEB_ONLY" = "1" ]; then
  echo "     （--web-only：跳过分析/绘图依赖）"
else
  "$VENV/bin/python" -m pip install -q -r "$ROOT/requirements-linux.txt"
fi
"$VENV/bin/python" - <<'EOF'
# 装完自检：能 import 到 uvicorn/fastapi，才算这套环境起得来
import importlib.util
missing = [m for m in ("uvicorn", "fastapi", "jinja2", "paramiko", "h5py", "scanpy")
           if not importlib.util.find_spec(m)]
if missing:
    print("缺少模块：" + ", ".join(missing) + "（--web-only 时 h5py/scanpy 缺失属正常）")
EOF

echo "[3/4] 生成本机配置"
"$VENV/bin/python" "$PLATFORM/scripts/gen_config.py" --profile linux --port "$PORT" \
  ${STATE_DIR:+--state-dir "$STATE_DIR"}

echo "[4/4] 完成"
cat <<MSG

启动：   ./start.sh
地址：   http://127.0.0.1:$PORT/
演示数据：$ROOT/data（肾脏 1K panel + 蛋白 64-plex）

装完之后建议跑一遍最小验收（约 2 分钟）：
  ./start.sh            # 另开一个终端保持服务运行
  ./platform/.venv/bin/python platform/scripts/bootstrap_demo.py
  ./platform/.venv/bin/python platform/scripts/verify_all.py --run-id demo_rna

停止：Ctrl+C
MSG

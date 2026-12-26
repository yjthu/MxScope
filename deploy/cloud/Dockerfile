# MxScope 云镜像
#
# 默认只装 Web 层：足够「公网/内网演示 + 浏览已有结果 + 下载报告」。
# 要在容器里真跑分析，用 --build-arg WITH_ANALYSIS=1（镜像会大几个 GB，
# 且单机版分析是 CPU 跑的，10 万细胞一个样本要十几分钟到半小时）。
#
# 构建（在仓库根执行）：
#   docker build -f deploy/cloud/Dockerfile -t mxscope:latest .
FROM python:3.12-slim

ARG WITH_ANALYSIS=0

ENV PYTHONUNBUFFERED=1 \
    PYTHONUTF8=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    COSMX_CONFIG_PROFILE=linux \
    HDF5_USE_FILE_LOCKING=FALSE

WORKDIR /app

# Web 层依赖（与 platform/pyproject.toml 的 dependencies 保持一致）
RUN pip install --no-cache-dir \
        "fastapi>=0.115" "uvicorn[standard]>=0.34" "pydantic>=2.9" \
        "pydantic-settings>=2.6" "jinja2>=3.1" "httpx>=0.28" "pyyaml>=6.0" \
        "paramiko>=3.5" "numpy>=1.26" "pandas>=2.2"

COPY code ./code
COPY platform ./platform

# 可选：分析依赖（scanpy/leidenalg/cellpose…）。体积大，按需开。
RUN if [ "$WITH_ANALYSIS" = "1" ]; then \
        apt-get update && apt-get install -y --no-install-recommends \
            build-essential libgomp1 && \
        pip install --no-cache-dir -r platform/requirements-win.txt && \
        rm -rf /var/lib/apt/lists/*; \
    fi

# 云上固定走本地执行 + 容器内路径；真正的密钥/路径不进镜像。
RUN printf '%s\n' \
    '# 容器内配置（镜像生成，勿手改：改请挂 volume 覆盖本文件）' \
    'analysis:' \
    '  python: "/usr/local/bin/python"' \
    '  wrapper: ""' \
    '  code_root: "/app"' \
    '  code_subdir: ["code", "platform/remote_scripts"]' \
    '  remote_mode: false' \
    '  local_data_root: "/app/data"' \
    'server:' \
    '  host: "0.0.0.0"' \
    '  port: 8765' \
    > platform/config/linux.yaml

COPY deploy/cloud/entrypoint.sh /usr/local/bin/mxscope-entrypoint.sh
RUN chmod 0755 /usr/local/bin/mxscope-entrypoint.sh

EXPOSE 8765

ENTRYPOINT ["/usr/local/bin/mxscope-entrypoint.sh"]
CMD ["python", "-m", "uvicorn", "cosmx_platform.main:app", \
     "--host", "0.0.0.0", "--port", "8765", "--log-level", "info"]

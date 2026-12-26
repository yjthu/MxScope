"""Optional OpenAI-compatible LLM client for the dialog panel.

The platform ships without an embedded model. Connection settings are resolved
in two layers, highest priority first:

1. ``config/llm.json`` — written by the web UI (智能体对话 → 模型设置).
2. ``COSMX_LLM_*`` environment variables — for headless / container deploys.

With neither configured the dialog layer keeps using the rule parser, so
behaviour is unchanged for offline installs. The saved file holds an API key,
so it is git-ignored and written with owner-only permissions where possible.

Any OpenAI-compatible endpoint works (OpenAI, Anthropic's compatibility layer,
Google Gemini, xAI, Mistral, DeepSeek, Moonshot, Qwen/DashScope compatible mode,
OpenRouter, Groq, vLLM, Ollama's /v1). Only ``/chat/completions`` and the
``tools`` field are used, which all of them implement.

**Azure OpenAI** is the one shape that differs: the deployment name replaces
``model`` in the path and the key travels in an ``api-key`` header. It is
handled by ``provider="azure"`` so the UI can keep one endpoint field.
"""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import quote

import httpx

SETTINGS_FILENAME = "llm.json"
_ENV_KEYS = {
    "base_url": "COSMX_LLM_BASE_URL",
    "api_key": "COSMX_LLM_API_KEY",
    "model": "COSMX_LLM_MODEL",
    "timeout": "COSMX_LLM_TIMEOUT",
    "temperature": "COSMX_LLM_TEMPERATURE",
    "provider": "COSMX_LLM_PROVIDER",
    "api_version": "COSMX_LLM_API_VERSION",
}

# Display names for the provider badge. Keys match what the web UI sends.
PROVIDER_LABELS = {
    "openai": "OpenAI",
    "anthropic": "Anthropic Claude",
    "google": "Google Gemini",
    "xai": "xAI Grok",
    "mistral": "Mistral AI",
    "azure": "Azure OpenAI",
    "openrouter": "OpenRouter",
    "groq": "Groq",
    "deepseek": "DeepSeek",
    "qwen": "Alibaba Qwen",
    "moonshot": "Moonshot Kimi",
    "zhipu": "Zhipu GLM",
    "ollama": "Ollama",
    "custom": "Custom",
}

# Host fragment -> provider key. Used when an existing config/llm.json predates
# the explicit ``provider`` field, and to keep the badge honest after a host
# change the UI did not re-save.
_HOST_HINTS = (
    ("api.anthropic.com", "anthropic"),
    ("claude.ai", "anthropic"),
    ("generativelanguage.googleapis.com", "google"),
    ("aiplatform.googleapis.com", "google"),
    ("api.x.ai", "xai"),
    ("api.mistral.ai", "mistral"),
    ("openai.azure.com", "azure"),
    ("openrouter.ai", "openrouter"),
    ("api.groq.com", "groq"),
    ("api.deepseek.com", "deepseek"),
    ("dashscope", "qwen"),
    ("api.moonshot", "moonshot"),
    ("bigmodel.cn", "zhipu"),
    ("localhost", "ollama"),
    ("127.0.0.1", "ollama"),
    ("api.openai.com", "openai"),
)

DEFAULT_AZURE_API_VERSION = "2024-10-21"


def infer_provider(base_url: str) -> str:
    """Best-effort provider key for a base URL ('' when nothing matches)."""
    host = base_url.split("//")[-1].split("/")[0].lower()
    for frag, key in _HOST_HINTS:
        if frag in host:
            return key
    return "custom" if base_url else ""


@dataclass(frozen=True)
class LLMSettings:
    """Resolved LLM connection settings."""

    base_url: str
    api_key: str
    model: str
    timeout: float
    temperature: float
    provider: str = ""
    api_version: str = ""

    @property
    def ready(self) -> bool:
        """True when the endpoint has everything needed to make a call."""
        return bool(self.api_key and self.base_url and self.model)

    @property
    def provider_key(self) -> str:
        """Explicit provider key, falling back to host sniffing."""
        return self.provider or infer_provider(self.base_url)

    @property
    def provider_label(self) -> str:
        """Human-readable provider name for the UI badge."""
        key = self.provider_key
        if key in PROVIDER_LABELS:
            return PROVIDER_LABELS[key]
        host = self.base_url.split("//")[-1].split("/")[0]
        return host or "custom"


def settings_path() -> Path:
    """Location of the UI-managed settings file."""
    from cosmx_platform.config import get_settings
    return get_settings().config_dir / SETTINGS_FILENAME


def load_saved() -> dict[str, Any]:
    """Read ``config/llm.json``; missing or malformed files yield ``{}``."""
    path = settings_path()
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def save_saved(payload: dict[str, Any]) -> dict[str, Any]:
    """Persist connection settings and return the stored dict.

    The file is chmod 600 on POSIX; on Windows the ACL is inherited from the
    user profile, which is already per-user.
    """
    data = {k: payload[k] for k in ("base_url", "api_key", "model",
                                    "temperature", "timeout",
                                    "provider", "api_version") if k in payload}
    data["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    path = settings_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(path)
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass
    return data


def clear_saved() -> bool:
    """Delete the saved file. Returns True when something was removed."""
    path = settings_path()
    try:
        path.unlink()
        return True
    except FileNotFoundError:
        return False
    except OSError as exc:
        raise LLMError(f"无法删除配置文件：{exc}") from exc


def mask_key(key: str) -> str:
    """Render an API key for display: never returns the full secret."""
    if not key:
        return ""
    if len(key) <= 8:
        return "•" * len(key)
    return f"{key[:4]}…{key[-4:]}"


def _as_float(value: Any, default: float) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def get_llm_settings() -> LLMSettings:
    """Resolve settings: saved file first, environment variables as fallback."""
    saved = load_saved()
    env = {k: os.getenv(name) for k, name in _ENV_KEYS.items()}
    pick = {k: (saved.get(k) or env.get(k)) for k in _ENV_KEYS}
    base_url = str(pick["base_url"] or "").rstrip("/")
    return LLMSettings(
        base_url=base_url,
        api_key=str(pick["api_key"] or ""),
        model=str(pick["model"] or ""),
        timeout=_as_float(pick["timeout"], 60.0),
        temperature=_as_float(pick["temperature"], 0.2),
        provider=str(pick["provider"] or "") or infer_provider(base_url),
        api_version=str(pick["api_version"] or ""),
    )


def describe_settings() -> dict[str, Any]:
    """UI-safe snapshot: key is masked, source tells where values came from."""
    saved = load_saved()
    s = get_llm_settings()
    source = "saved" if saved.get("api_key") or saved.get("base_url") else (
        "env" if s.api_key or s.base_url else "none")
    return {
        "base_url": s.base_url,
        "model": s.model,
        "temperature": s.temperature,
        "timeout": s.timeout,
        "provider": s.provider_key,
        "provider_label": s.provider_label if s.ready else "",
        "api_version": s.api_version,
        "has_key": bool(s.api_key),
        "key_hint": mask_key(s.api_key),
        "source": source,
        "ready": s.ready,
        "updated_at": saved.get("updated_at", ""),
        "path": str(settings_path()),
    }



def _completion_url(s: LLMSettings) -> str:
    """Build the ``/chat/completions`` URL for the active provider.

    Vendors differ in two places only: Azure puts the deployment in the path
    and requires ``api-version``; everyone else appends
    ``/chat/completions`` to a base that already ends in ``/v1``.
    """
    base = s.base_url.rstrip("/")
    if base.endswith("/chat/completions"):
        return base
    if s.provider_key == "azure":
        ver = s.api_version or DEFAULT_AZURE_API_VERSION
        if "/openai/deployments/" in base:
            return f"{base}/chat/completions?api-version={ver}"
        return (f"{base}/openai/deployments/{quote(s.model, safe='')}"
                f"/chat/completions?api-version={ver}")
    return f"{base}/chat/completions"


def _headers(s: LLMSettings) -> dict[str, str]:
    """Auth headers per provider style."""
    head = {"Content-Type": "application/json"}
    if s.provider_key == "azure":
        head["api-key"] = s.api_key
        return head
    head["Authorization"] = f"Bearer {s.api_key}"
    if s.provider_key == "anthropic":
        # Anthropic's OpenAI-compatibility layer still wants the API version.
        head["anthropic-version"] = "2023-06-01"
    elif s.provider_key == "openrouter":
        # Optional but recommended by OpenRouter for attribution/quota buckets.
        head["X-Title"] = "CosMx Spatial Transcriptomics Platform"
    return head


class LLMError(RuntimeError):
    """Raised when the upstream model cannot be reached or returns garbage."""


def chat(payload_messages: list[dict[str, Any]],
         tools: list[dict[str, Any]] | None = None,
         settings: LLMSettings | None = None,
         max_tokens: int | None = None) -> dict[str, Any]:
    """Call ``/chat/completions`` and return the raw response body.

    Args:
        payload_messages: OpenAI-style message list.
        tools: Optional tool definitions; when given, the model may answer with
            ``tool_calls`` instead of content.
        settings: Override the resolved settings (used by the connection test).
        max_tokens: Optional output cap, mainly for cheap connectivity checks.

    Returns:
        Parsed JSON response.

    Raises:
        LLMError: Missing configuration, transport failure, or HTTP error.
    """
    s = settings or get_llm_settings()
    if not s.ready:
        raise LLMError("LLM 未配置：需要 base_url / api_key / model")
    body: dict[str, Any] = {
        "messages": payload_messages,
        "temperature": s.temperature,
    }
    if s.provider_key != "azure":
        # Azure derives the model from the deployment in the path.
        body["model"] = s.model
    if max_tokens:
        body["max_tokens"] = max_tokens
    if tools:
        body["tools"] = tools
        body["tool_choice"] = "auto"
    url = _completion_url(s)
    try:
        with httpx.Client(timeout=s.timeout) as client:
            resp = client.post(url, json=body, headers=_headers(s))
    except httpx.HTTPError as exc:
        raise LLMError(f"无法连接模型服务：{exc}") from exc
    if resp.status_code >= 400:
        raise LLMError(f"模型服务返回 {resp.status_code}：{resp.text[:300]}")
    try:
        return resp.json()
    except ValueError as exc:
        raise LLMError("模型服务返回的不是 JSON") from exc


def test_connection(settings: LLMSettings | None = None) -> dict[str, Any]:
    """Send one minimal completion so the UI can verify a config before saving.

    Returns:
        ``{"ok": bool, "latency_ms": int, "model": str, "reply"|"error": str}``.
        Never raises: transport problems are reported as ``ok=False``.
    """
    s = settings or get_llm_settings()
    started = time.perf_counter()
    try:
        # 预算给足：推理型模型（deepseek-flash / deepseek-v4-pro / o3 一类）先把
        # token 花在 reasoning_content 上，给 16 个 token 时 content 必然为空，
        # 于是「能连上」被误判成「模型返回空内容」。
        resp = chat([{"role": "user", "content": "回复两个字：可用"}],
                    settings=s, max_tokens=96)
    except LLMError as exc:
        return {"ok": False, "error": str(exc), "model": s.model,
                "latency_ms": int((time.perf_counter() - started) * 1000)}
    elapsed = int((time.perf_counter() - started) * 1000)
    text = message_text(resp).strip()
    # content 为空但有推理内容 / 有 finish_reason，说明链路是通的，只是这个模型
    # 在本次预算内没产出正文。连通性检查的目的是「能不能连上」，不是评测模型。
    reasoning = reasoning_text(resp).strip()
    model_used = ""
    try:
        model_used = str(resp.get("model") or "")
    except AttributeError:
        model_used = ""
    if not text:
        if reasoning:
            return {"ok": True, "model": model_used or s.model,
                    "latency_ms": elapsed,
                    "reply": "", "reasoning_only": True,
                    "note": "模型已连通（本次只返回了推理内容，正文受 max_tokens 限制）"}
        return {"ok": False, "model": model_used or s.model, "latency_ms": elapsed,
                "error": "模型返回了空内容（检查 model 名称是否为对话模型）"}
    return {"ok": True, "model": model_used or s.model, "latency_ms": elapsed,
            "reply": text[:120]}



def message_text(resp: dict[str, Any]) -> str:
    """Extract assistant text from a completion response."""
    try:
        msg = resp["choices"][0]["message"]
    except (KeyError, IndexError, TypeError):
        return ""
    content = msg.get("content")
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return "".join(p.get("text", "") for p in content if isinstance(p, dict))
    return ""


def reasoning_text(resp: dict[str, Any]) -> str:
    """推理型模型的思考内容（``reasoning_content`` / ``reasoning``）。

    这类模型先输出思考再给正文；``max_tokens`` 太小时只有思考、正文为空。
    判断「链路是否通」要看得到它，判断「回答是什么」仍以 ``message_text`` 为准。
    """
    try:
        msg = resp["choices"][0]["message"]
    except (KeyError, IndexError, TypeError):
        return ""
    for key in ("reasoning_content", "reasoning"):
        v = msg.get(key)
        if isinstance(v, str) and v.strip():
            return v
    return ""


def tool_calls(resp: dict[str, Any]) -> list[dict[str, Any]]:
    """Extract tool calls from a completion response."""
    try:
        calls = resp["choices"][0]["message"].get("tool_calls") or []
    except (KeyError, IndexError, TypeError):
        return []
    out = []
    for c in calls:
        fn = c.get("function") or {}
        raw = fn.get("arguments") or "{}"
        try:
            args = json.loads(raw) if isinstance(raw, str) else dict(raw)
        except json.JSONDecodeError:
            args = {}
        out.append({"id": c.get("id", ""), "name": fn.get("name", ""), "args": args})
    return out

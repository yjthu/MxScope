"""Cooperative cancellation for long-running analysis jobs.

The API process receives the stop request; the worker process (or a module
thread) owns the actual subprocess.  A small process-wide registry bridges the
two: API calls :func:`request` with a job key, the runner registers the active
child process under the same key (through :data:`CURRENT_JOB`), and the worker
checks :func:`is_cancelled` between stages.

Keys include the run revision (``"<run_id>:<revision>"``) so stopping an old
revision never kills a newly submitted revision with the same run name.
"""
from __future__ import annotations

import threading
from contextvars import ContextVar
from typing import Callable

CURRENT_JOB: ContextVar[str] = ContextVar("cosmx_current_job", default="")

_lock = threading.Lock()
_events: dict[str, threading.Event] = {}
_handlers: dict[str, list[Callable[[], None]]] = {}
# API 和 worker 在部署时是两个进程：API 收到「停止」后只更新任务库状态，
# worker 里的子进程需要通过这个外部查询（通常是 SQLite 状态）知道该停了。
# 查询函数在 worker 启动时注册；返回 True 时把它当作一次 request()。
_checker: Callable[[str], bool] | None = None


def set_checker(fn: Callable[[str], bool] | None) -> None:
    """Install (or clear) a cross-process cancellation probe for ``is_cancelled``."""
    global _checker
    _checker = fn


def current_key() -> str:
    return CURRENT_JOB.get("")


def request(key: str) -> None:
    """Ask a job to stop and trigger registered kill handlers immediately."""
    if not key:
        return
    with _lock:
        ev = _events.setdefault(key, threading.Event())
        ev.set()
        handlers = list(_handlers.get(key, []))
    for fn in handlers:
        try:
            fn()
        except Exception:  # noqa: BLE001 - cancellation is best effort
            pass


def is_cancelled(key: str | None = None) -> bool:
    k = key if key is not None else current_key()
    if not k:
        return False
    with _lock:
        ev = _events.get(k)
    if ev is not None and ev.is_set():
        return True
    fn = _checker
    if fn is not None:
        try:
            hit = bool(fn(k))
        except Exception:  # noqa: BLE001 - probe failure must not break jobs
            hit = False
        if hit:
            request(k)
            return True
    return False


def register(key: str, handler: Callable[[], None]) -> bool:
    """Register a kill handler. Returns True if stop was already requested
    (in which case the handler is invoked immediately so callers can bail out)."""
    if not key:
        return False
    with _lock:
        ev = _events.setdefault(key, threading.Event())
        active = ev.is_set()
        if not active:
            _handlers.setdefault(key, []).append(handler)
    if active:
        try:
            handler()
        except Exception:  # noqa: BLE001
            pass
    return active


def unregister(key: str, handler: Callable[[], None]) -> None:
    if not key:
        return
    with _lock:
        hs = _handlers.get(key)
        if hs and handler in hs:
            hs.remove(handler)


def clear(key: str) -> None:
    if not key:
        return
    with _lock:
        _events.pop(key, None)
        _handlers.pop(key, None)

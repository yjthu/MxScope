"""Runtime hardware detection, so the same code runs on 64 GB and 1 TB hosts.

No third-party dependency: /proc/meminfo on Linux, ctypes on Windows, and
os.sysconf on macOS. Every probe degrades gracefully to a conservative default.
"""
from __future__ import annotations

import os
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Hardware:
    total_mem_gb: float
    available_mem_gb: float
    cpu_count: int
    disk_free_gb: float

    @property
    def profile(self) -> str:
        """Coarse tier used to pick safe defaults."""
        g = self.available_mem_gb
        if g >= 256:
            return "xl"
        if g >= 96:
            return "large"
        if g >= 32:
            return "medium"
        return "small"


def _linux_mem() -> tuple[float, float]:
    info: dict[str, int] = {}
    with open("/proc/meminfo", encoding="ascii") as f:
        for line in f:
            k, _, rest = line.partition(":")
            parts = rest.split()
            if parts:
                info[k] = int(parts[0])
    total = info.get("MemTotal", 0) / 1024 / 1024
    avail = info.get("MemAvailable", info.get("MemFree", 0)) / 1024 / 1024
    return total, avail


def _windows_mem() -> tuple[float, float]:
    import ctypes

    class MEMORYSTATUSEX(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

    stat = MEMORYSTATUSEX()
    stat.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat))
    return (stat.ullTotalPhys / 1024**3, stat.ullAvailPhys / 1024**3)


def detect(disk_path: Path | None = None) -> Hardware:
    """Probe memory, CPU and disk.

    Args:
        disk_path: Path used to measure free space; defaults to the project root.

    Returns:
        Hardware with conservative fallbacks when a probe fails.
    """
    total = avail = 8.0
    try:
        if sys.platform.startswith("linux"):
            total, avail = _linux_mem()
        elif sys.platform == "win32":
            total, avail = _windows_mem()
        else:
            total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024**3
            avail = total * 0.7
    except Exception:  # noqa: BLE001 - detection must never break a run
        pass

    p = disk_path or Path(__file__).resolve().parents[3]
    try:
        free_gb = shutil.disk_usage(str(p)).free / 1024**3
    except OSError:
        free_gb = 0.0

    return Hardware(round(total, 1), round(avail, 1), os.cpu_count() or 1, round(free_gb, 1))


def safe_max_cells(hw: Hardware, bytes_per_cell_per_gene: float = 4.0,
                   genes: int = 1000, density: float = 0.05,
                   reserve_ratio: float = 0.25,
                   copies: float = 3.0) -> int:
    """Estimate how many cells fit in half of available memory.

    Args:
        hw: Detected hardware.
        bytes_per_cell_per_gene: bytes per matrix entry.
        genes: Panel size.
        density: Expected non-zero fraction.
        reserve_ratio: Fraction of available memory we are willing to use.

    Returns:
        A conservative cell ceiling, at least 50,000.

    Notes:
        PCA/clustering keeps several temporary copies of the matrix, so the
        budget is divided by ``copies`` rather than assuming a single copy.
    """
    # Sparse PCA/neighbours stay sparse when zero_center=False; the dense
    # fallback only happens for the reduced PCA space. Budget on sparse size
    # with a density floor so very sparse panels do not get over-generous limits.
    budget_bytes = hw.available_mem_gb * 1024**3 * reserve_ratio
    # Two constraints: sparse storage for I/O, dense for the PCA intermediate.
    # The tighter one wins, which keeps both small hosts and large panels safe.
    sparse_per_cell = max(genes * bytes_per_cell_per_gene * max(density, 0.01) * 1.6, 1.0)
    dense_per_cell = max(genes * bytes_per_cell_per_gene, 1.0) * copies
    limit_sparse = budget_bytes / sparse_per_cell
    limit_dense = budget_bytes / dense_per_cell
    return max(int(min(limit_sparse, limit_dense)), 50_000)

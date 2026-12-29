"""Pull remote run artifacts back to the local workspace before reporting.

Analysis runs on the data server while the report is rendered locally, so the
run directory must be mirrored. Only small text/JSON/PNG/CSV artifacts are
pulled; large h5ad files are skipped unless explicitly requested.
"""
from __future__ import annotations

import os
import posixpath
from pathlib import Path

import paramiko

from cosmx_platform.config import Settings, analysis_config, get_settings
from cosmx_platform.config import local_runs_dir

SKIP_SUFFIXES = {".h5ad", ".h5", ".bam", ".tif", ".tiff", ".zarr"}
MAX_FILE_MB = 200


def sync_run(run_id: str, settings: Settings | None = None,
             include_large: bool = False) -> dict[str, int]:
    """Mirror the remote run directory into the local runs directory.

    A no-op in local mode: the analysis already wrote into this machine's run
    directory, so there is nothing to copy back.

    Args:
        run_id: Run identifier.
        settings: Optional settings override.
        include_large: Also copy h5ad/tiff artifacts.

    Returns:
        Counts of copied and skipped files.

    Raises:
        RuntimeError: If SSH credentials are missing in remote mode.
    """
    s = settings or get_settings()
    a = analysis_config(s)
    if not a.get("remote_mode"):
        return {"copied": 0, "skipped": 0}

    remote_root = a.get("remote_runs_root")
    host, user = a.get("ssh_host"), a.get("ssh_user")
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (remote_root and host and user and password):
        raise RuntimeError("remote sync requires ssh_host/ssh_user/password")

    local_root = local_runs_dir(s) / run_id
    local_root.mkdir(parents=True, exist_ok=True)
    copied = skipped = 0

    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(host, username=user, password=password, timeout=30,
              look_for_keys=False, allow_agent=False)
    sftp = c.open_sftp()
    try:
        base = posixpath.join(remote_root, run_id)
        try:
            sftp.stat(base)
        except OSError:
            return {"copied": 0, "skipped": 0}

        def walk(remote_dir: str, local_dir: Path) -> None:
            nonlocal copied, skipped
            local_dir.mkdir(parents=True, exist_ok=True)
            for entry in sftp.listdir_attr(remote_dir):
                if entry.filename == ".trash":
                    continue  # retired prior-revision artefacts, not current outputs
                rp = posixpath.join(remote_dir, entry.filename)
                lp = local_dir / entry.filename
                if entry.st_mode & 0o040000:  # directory
                    walk(rp, lp)
                    continue
                suffix = Path(entry.filename).suffix.lower()
                if (suffix in SKIP_SUFFIXES and not include_large) or \
                        entry.st_size > MAX_FILE_MB * 1024 * 1024:
                    skipped += 1
                    continue
                sftp.get(rp, str(lp))
                copied += 1

        walk(base, local_root)
    finally:
        sftp.close()
        c.close()
    return {"copied": copied, "skipped": skipped}

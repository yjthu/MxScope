"""Split multi-sample CosMx exports into per-FOV-sample derived datasets.

The filesystem work lives in ``platform/remote_scripts/fov_split_remote.py``
(standard library only) so the same code runs locally and on the analysis
server over SSH.  This service resolves the sample folder, runs the splitter
either on the local disk or through the configured remote runner, and registers
the derived samples in the SQLite registry.

Remote mode (``remote_mode: true``) no longer refuses to split: the script is
uploaded to the server's code directory on demand and executed with the
configured analysis Python, so folders living on the server can be split there
(provided the platform's SSH account may write next to the data directory).
"""
from __future__ import annotations

import csv
import importlib.util
import io
import json
import os
import posixpath
import time
from pathlib import Path
from typing import Any

from cosmx_platform.config import (Settings, analysis_config, data_root_str,
                                   db_path, get_settings, is_remote, state_dir)
from cosmx_platform.repositories.sqlite_repo import SqliteRepo

SPLIT_MANIFEST = "_fov_subset.json"
REMOTE_SCRIPT = "fov_split_remote.py"
PENDING_DIRNAME = "pending_fov_splits"

_CORE = None


def _core():
    """Load the shared splitter script bundled under platform/remote_scripts."""
    global _CORE
    if _CORE is not None:
        return _CORE
    here = Path(__file__).resolve()
    cands = [here.parents[3] / "remote_scripts" / REMOTE_SCRIPT]
    # frozen / relocated deployments may put remote_scripts next to the package
    cands.append(Path.cwd() / "remote_scripts" / REMOTE_SCRIPT)
    for p in cands:
        if p.is_file():
            spec = importlib.util.spec_from_file_location("mx_fov_split_core", p)
            mod = importlib.util.module_from_spec(spec)
            assert spec and spec.loader
            spec.loader.exec_module(mod)
            _CORE = mod
            return mod
    raise RuntimeError(
        f"找不到拆分核心脚本 {REMOTE_SCRIPT}（预期在 {cands[0]}）；"
        "请确认 platform/remote_scripts 随程序一起安装")


def _children_by_parent(rows: list[dict[str, Any]]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for r in rows:
        pid = str(r.get("parent_sample_id") or "")
        if pid:
            out.setdefault(pid, []).append(str(r["sample_id"]))
    for v in out.values():
        v.sort()
    return out


def _existing_map(rows: list[dict[str, Any]], sample_id: str) -> dict[str, str]:
    """{index sample key: existing child sample_id} for idempotent re-runs."""
    out: dict[str, str] = {}
    for r in rows:
        if str(r.get("parent_sample_id") or "") != sample_id:
            continue
        raw = str(r.get("fov_subset") or "")
        try:
            info = json.loads(raw) if raw else {}
        except ValueError:
            info = {}
        key = str(info.get("sample_id") or "").strip()
        if key:
            out[key] = str(r["sample_id"])
    return out


def _pending_path(sample_id: str, s) -> Path:
    """Staging file for a split whose child samples await registration."""
    import hashlib as _h
    import re as _re

    safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", str(sample_id))[:60] or "sample"
    digest = _h.sha1(str(sample_id).encode("utf-8")).hexdigest()[:8]
    return state_dir(s) / PENDING_DIRNAME / f"{safe}-{digest}.json"


def has_pending_split(sample_id: str, settings=None) -> bool:
    """True when a completed split for ``sample_id`` is awaiting registration."""
    s = settings or get_settings()
    try:
        return _pending_path(sample_id, s).is_file()
    except Exception:  # noqa: BLE001 - never break catalog listing
        return False


def _read_pending(sample_id: str, s) -> dict[str, Any] | None:
    p = _pending_path(sample_id, s)
    if not p.is_file():
        return None
    try:
        payload = json.loads(p.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None
    return payload if isinstance(payload, dict) else None


def _write_pending(sample_id: str, s, payload: dict[str, Any]) -> None:
    p = _pending_path(sample_id, s)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    os.replace(tmp, p)


def _clear_pending(sample_id: str, s) -> None:
    try:
        _pending_path(sample_id, s).unlink()
    except OSError:
        pass


def _sheet_digest(csv_text: str) -> str:
    import hashlib as _h

    return _h.sha256((csv_text or "").lstrip("\ufeff").encode("utf-8")).hexdigest()


def _subset_display_name(row: dict[str, Any]) -> str:
    raw = str(row.get("fov_subset") or "")
    try:
        info = json.loads(raw) if raw else {}
    except ValueError:
        info = {}
    if isinstance(info, dict):
        return str(info.get("display_name") or "").strip()
    return ""


def _child_name_conflicts(rows: list[dict[str, Any]], parent_sample_id: str,
                          samples: list[dict[str, Any]]) -> list[str]:
    """Return child names that would duplicate already-registered samples.

    Two cases are rejected:
    * the candidate storage id already belongs to any registered sample;
    * the candidate display/short name matches a registered top-level sample
      (a non-split sample cannot be registered again under a split child).

    A split child may share its display name with a split child of a
    *different* parent: the internal id is parent-prefixed automatically
    (``<parent>__<name>``) so both can coexist and be told apart in an analysis.
    Same-parent children are rejected earlier via ``_existing_map``.
    """
    registered_ids = {str(r.get("sample_id") or "") for r in rows if r.get("sample_id")}
    top_names: set[str] = set()
    for r in rows:
        if str(r.get("parent_sample_id") or ""):
            continue
        sid = str(r.get("sample_id") or "")
        if sid:
            top_names.add(sid.lower())
    out: set[str] = set()
    for x in samples:
        sid = str(x.get("sample_id") or "")
        disp = str(x.get("display_name") or x.get("safe_name") or sid or "").strip()
        if sid and sid in registered_ids:
            out.add(disp or sid)
        if disp and disp.lower() in top_names:
            out.add(disp)
    return sorted(out)


def _row_map(repo: SqliteRepo) -> dict[str, dict[str, Any]]:
    return {r["sample_id"]: r for r in repo.all_samples()}


def _folder_for(row: dict[str, Any], sample_id: str, s, remote: bool) -> str:
    base = str(row.get("data_root") or data_root_str(s)).rstrip("/\\")
    if remote:
        return posixpath.join(base.replace("\\", "/"), sample_id)
    p = Path(base) / sample_id
    if not p.is_dir():
        alt = Path(data_root_str(s)) / sample_id
        if alt.is_dir():
            return str(alt)
        raise ValueError(f"数据目录不存在：{p}")
    return str(p)


# ---------------------------------------------------------------- remote runner
def _ensure_remote_script(s, a: dict[str, Any]) -> str:
    """Upload the splitter to the server's code dir if missing or out of date."""
    import paramiko

    host, user = a.get("ssh_host"), a.get("ssh_user")
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    code_root = str(a.get("code_root") or "").rstrip("/\\")
    sub = a.get("code_subdir") or "code"
    sub = (sub[0] if isinstance(sub, (list, tuple)) else str(sub)) or "code"
    if not (host and user and password and code_root):
        raise ValueError("远程分析模式缺少 ssh_host / ssh_user / 密码 / code_root，无法执行拆分")
    local = Path(__file__).resolve().parents[3] / "remote_scripts" / REMOTE_SCRIPT
    if not local.is_file():
        raise ValueError(f"本机缺少远程拆分脚本：{local}")
    data = local.read_bytes()
    remote_dir = posixpath.join(code_root.replace("\\", "/"), str(sub).strip("/\\"))
    remote = posixpath.join(remote_dir, REMOTE_SCRIPT)
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    try:
        c.connect(host, username=user, password=password, timeout=30,
                  look_for_keys=False, allow_agent=False)
        sftp = c.open_sftp()
        try:
            try:
                with sftp.open(remote, "rb") as fh:
                    if fh.read() == data:
                        return remote
            except IOError:
                pass
            try:
                sftp.stat(remote_dir)
            except IOError:
                sftp.mkdir(remote_dir)
            with sftp.open(remote, "wb") as fh:
                fh.write(data)
            try:
                sftp.chmod(remote, 0o755)
            except Exception:  # noqa: BLE001
                pass
        finally:
            sftp.close()
    except Exception as exc:  # noqa: BLE001
        raise ValueError(
            f"无法把拆分脚本上传到服务器代码目录（{remote_dir}）：{exc}；"
            f"可先运行 scripts/upload_script.py {REMOTE_SCRIPT} 再重试") from exc
    finally:
        c.close()
    return remote


def _run_remote(s, sample_id: str, folder: str, root: str,
                existing: dict[str, str], min_coverage: float,
                preview: bool) -> dict[str, Any]:
    from cosmx_platform.services.runner import AnalysisRunner

    a = analysis_config(s)
    _ensure_remote_script(s, a)
    args = ["--dir", folder, "--root", root, "--parent-id", sample_id,
            "--existing", json.dumps(existing, ensure_ascii=False)]
    if preview:
        args.append("--preview")
    else:
        args += ["--min-coverage", str(min_coverage)]
    runner = AnalysisRunner(s)
    res = runner.execute(REMOTE_SCRIPT, args, timeout=1800)
    lines = [ln.strip() for ln in (res.stdout or "").splitlines() if ln.strip()]
    payload = None
    for ln in reversed(lines):
        if ln.startswith("{"):
            try:
                payload = json.loads(ln)
                break
            except ValueError:
                continue
    if payload is None:
        detail = (res.stderr or res.stdout or "").strip()[-500:]
        raise ValueError(f"服务器拆分脚本未返回结果（exit {res.returncode}）：{detail}")
    if not payload.get("ok"):
        raise ValueError(str(payload.get("error") or "服务器拆分失败"))
    return payload


# ---------------------------------------------------------------- manual FOV map
MAPPING_FILE = "FOVindexing_manual.csv"


def _norm_header(s: Any) -> str:
    """Normalize a CSV header: case, whitespace, underscores and hyphens ignored.

    Makes "Sample ID" / "sample_id" / "sample-id" equivalent so real-world FOV
    sheets (and the frontend's detection) agree with what the splitter accepts.
    """
    import re as _re
    return _re.sub(r"[\s_\-]+", "", str(s).strip().lstrip("\ufeff")).lower()


FOV_COL_ALIASES = {
    "fov", "fovid", "fovnumber", "fovindex", "fieldofview", "fieldofviewid",
    "fov编号", "视野", "视野编号", "视野id", "fov索引", "fov索引号",
}
IDENTITY_COL_ALIASES = {
    "sampleid", "sample", "samplename", "subject", "subjectid", "donor", "donorid",
    "样本id", "样本编号", "样本", "样本名", "样本名称", "样品", "样品id",
    "样品编号", "样品名称",
    "sampleposition", "position", "样本位置", "样本位点", "位置",
    "ffpeid", "ffpe", "patientid", "patient", "ffpe编号", "患者编号",
    "genotype", "condition", "group", "基因型", "分组", "实验分组",
}
_IDENTITY_COLS = IDENTITY_COL_ALIASES


def _sheet_rows(text: str) -> tuple[list[str], list[dict[str, str]]]:
    text = (text or "").lstrip("\ufeff")
    first = next((ln for ln in text.splitlines() if ln.strip()), "")
    delim = "," if "," in first else (";" if ";" in first else ("\t" if "\t" in first else ","))
    rdr = csv.DictReader(io.StringIO(text), delimiter=delim)
    headers = [str(c).strip().lstrip("\ufeff") for c in (rdr.fieldnames or [])]
    rows = []
    for r in rdr:
        rows.append({str(k).strip().lstrip("\ufeff"): ("" if v is None else str(v).strip())
                     for k, v in r.items()})
    return headers, rows


def sheet_kind(text: str) -> str:
    """Return 'fov_map' when the table maps FOVs to sample identity, else 'sample_sheet'.

    Detection is by column header aliases only (case/spacing/order independent;
    supports English & Chinese headers such as FOV/视野, sample_id/样本名称).
    """
    headers, _ = _sheet_rows(text)
    low = {_norm_header(h) for h in headers}
    if (low & FOV_COL_ALIASES) and (low & IDENTITY_COL_ALIASES):
        return "fov_map"
    return "sample_sheet"


def sheet_dataset_id(text: str) -> str:
    """Optional dataset_id column inside a mapping CSV."""
    headers, rows = _sheet_rows(text)
    col = next((h for h in headers if _norm_header(h) in
                ("datasetid", "dataset", "parentsampleid", "sampledir",
                 "数据集", "数据集id")), None)
    if not col:
        return ""
    vals = sorted({str(r.get(col) or "").strip() for r in rows if str(r.get(col) or "").strip()})
    return vals[0] if len(vals) == 1 else ""


def _write_remote_file(s, remote_path: str, data: bytes) -> None:
    import paramiko

    a = analysis_config(s)
    host, user = a.get("ssh_host"), a.get("ssh_user")
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (host and user and password):
        raise ValueError("远程模式缺少 ssh_host / ssh_user / 密码，无法写入 FOV 映射")
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    try:
        c.connect(host, username=user, password=password, timeout=30,
                  look_for_keys=False, allow_agent=False)
        sftp = c.open_sftp()
        try:
            with sftp.open(remote_path, "wb") as fh:
                fh.write(data)
        finally:
            sftp.close()
    except Exception as exc:  # noqa: BLE001
        raise ValueError(f"无法在服务器写入 FOV 映射（{remote_path}）：{exc}") from exc
    finally:
        c.close()


def _delete_remote_file(s, remote_path: str) -> None:
    import paramiko

    a = analysis_config(s)
    host, user = a.get("ssh_host"), a.get("ssh_user")
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (host and user and password):
        return
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    try:
        c.connect(host, username=user, password=password, timeout=30,
                  look_for_keys=False, allow_agent=False)
        sftp = c.open_sftp()
        try:
            sftp.remove(remote_path)
        finally:
            sftp.close()
    except Exception:  # noqa: BLE001 - temp cleanup is best effort
        pass
    finally:
        c.close()


def _run_remote_mapping_preview(s, sample_id: str, folder: str,
                                csv_text: str) -> dict[str, Any]:
    """Remote preview: upload the sheet to a temp file next to the script,
    run the splitter's preview mode, then remove the temp file."""
    from cosmx_platform.services.runner import AnalysisRunner

    a = analysis_config(s)
    remote_script = _ensure_remote_script(s, a)
    remote_dir = posixpath.dirname(remote_script)
    stamp = f"{os.getpid()}_{int(time.time() * 1000)}"
    tmp = posixpath.join(remote_dir, f"_fov_map_preview_{stamp}.csv")
    _write_remote_file(s, tmp, (csv_text or "").lstrip("\ufeff").encode("utf-8"))
    try:
        runner = AnalysisRunner(s)
        res = runner.execute(
            REMOTE_SCRIPT,
            ["--dir", folder, "--parent-id", sample_id,
             "--mapping-file", tmp, "--preview"],
            timeout=1800)
        lines = [ln.strip() for ln in (res.stdout or "").splitlines() if ln.strip()]
        payload = None
        for ln in reversed(lines):
            if ln.startswith("{"):
                try:
                    payload = json.loads(ln)
                    break
                except ValueError:
                    continue
        if payload is None:
            detail = (res.stderr or res.stdout or "").strip()[-500:]
            raise ValueError(f"服务器 FOV 映射预览未返回结果（exit {res.returncode}）：{detail}")
        if not payload.get("ok") and payload.get("code") != "no_fov_overlap":
            raise ValueError(str(payload.get("error") or "服务器 FOV 映射预览失败"))
        return payload
    finally:
        _delete_remote_file(s, tmp)


def _validate_mapping(text: str) -> None:
    headers, rows = _sheet_rows(text)
    low = {_norm_header(h) for h in headers}
    if not (low & FOV_COL_ALIASES):
        raise ValueError("FOV 映射表缺少 FOV 列（支持 FOV / FOV_ID / 视野 / 视野编号 等列名）")
    if not (low & IDENTITY_COL_ALIASES):
        raise ValueError("FOV 映射表缺少样本身份列（sample_id / 样本名称 / FFPE ID + Sample position / Genotype）")
    if not rows:
        raise ValueError("FOV 映射表没有数据行")
    id_cols = [h for h in headers if _norm_header(h) in IDENTITY_COL_ALIASES]
    if not any(any(str(r.get(c) or "").strip() for c in id_cols) for r in rows):
        raise ValueError("FOV 映射表的样本列为空：没有任何 FOV 标出样本来源")


_SAMPLE_NAME_COLS = {
    "sampleid", "sample", "samplename", "subject", "subjectid", "donor", "donorid",
    "样本id", "样本编号", "样本", "样本名", "样本名称", "样品", "样品id", "样品编号", "样品名称",
}
_FFPE_COLS = {"ffpeid", "ffpe", "patientid", "patient", "ffpe编号", "患者编号"}
_POS_COLS = {"sampleposition", "position", "样本位置", "样本位点", "位置"}
_GENO_COLS = {"genotype", "condition", "group", "基因型", "分组", "实验分组"}


def _clean_cell(v: Any) -> str:
    s = "" if v is None else str(v).strip()
    if s.lower() in ("nan", "none", "na", "n/a", "null"):
        return ""
    if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
        s = s[:-2]
    return s


def _row_list_text(idxs: list[int], limit: int = 8) -> str:
    shown = "、".join(str(i) for i in idxs[:limit])
    return shown + (f" 等 {len(idxs)} 行" if len(idxs) > limit else "")


def validate_fov_map(text: str) -> dict[str, Any]:
    """Format ("shape") check of an uploaded FOV sample sheet; no data access.

    Checks what can be judged from the sheet alone: non-empty, parseable,
    required FOV + sample columns present, data rows present, every row has a
    FOV and a sample identity, and no FOV is mapped to two different samples.
    Used by the upload step so bad files are rejected before any target
    dataset is touched (the caller may then ask the user to re-upload).
    """
    out: dict[str, Any] = {
        "ok": False, "is_fov_map": False, "errors": [], "warnings": [],
        "n_rows": 0, "n_valid_rows": 0, "n_fov": 0, "n_samples": 0,
        "fov_column": "", "sample_column": "", "identity_columns": [],
        "columns": [], "has_fov_column": False, "has_identity_column": False,
    }
    raw = (text or "").lstrip("\ufeff")
    if not raw.strip():
        out["errors"].append("文件内容为空")
        return out
    try:
        headers, rows = _sheet_rows(raw)
    except Exception as exc:  # noqa: BLE001 - malformed CSV reported as a format error
        out["errors"].append(f"无法解析表格：{exc}")
        return out
    headers = [str(h or "").strip() for h in headers]
    out["columns"] = headers
    if not headers or not any(headers):
        out["errors"].append("无法识别表头：第一行需要列名（例如 FOV、sample_id / 样本名称）")
        return out

    def pick(cands: set[str]) -> str:
        for h in headers:
            if _norm_header(h) in cands:
                return h
        return ""

    fov_col = pick(FOV_COL_ALIASES)
    sample_col = pick(_SAMPLE_NAME_COLS)
    ffpe_col = pick(_FFPE_COLS)
    pos_col = pick(_POS_COLS)
    geno_col = pick(_GENO_COLS)
    id_cols = [c for c in (sample_col, ffpe_col, pos_col, geno_col) if c]
    out["has_fov_column"] = bool(fov_col)
    out["has_identity_column"] = bool(id_cols)
    out["is_fov_map"] = bool(fov_col and id_cols)
    out["fov_column"] = fov_col or ""
    out["sample_column"] = sample_col or ""
    out["identity_columns"] = id_cols
    if not fov_col:
        out["errors"].append("缺少 FOV 列（支持 FOV / FOV_ID / 视野 / 视野编号 等列名）")
    if not id_cols:
        out["errors"].append("缺少样本列（支持 sample_id / 样本名称 / 样本编号 / FFPE ID + Sample position 等列名）")

    data = [r for r in rows if any(_clean_cell(v) for v in r.values())]
    out["n_rows"] = len(data)
    if not data:
        out["errors"].append("只有表头，没有数据行")
        return out
    if not (fov_col and id_cols):
        return out

    bad_fov: list[int] = []
    bad_id: list[int] = []
    conflict: dict[str, list[str]] = {}
    seen: dict[str, str] = {}
    dup = 0
    for line_no, r in enumerate(data, start=2):
        fov = _clean_cell(r.get(fov_col))
        explicit = _clean_cell(r.get(sample_col)) if sample_col else ""
        ffpe = _clean_cell(r.get(ffpe_col)) if ffpe_col else ""
        pos = _clean_cell(r.get(pos_col)) if pos_col else ""
        geno = _clean_cell(r.get(geno_col)) if geno_col else ""
        if not fov:
            bad_fov.append(line_no)
            continue
        if explicit:
            key = explicit
        elif ffpe or pos:
            key = ":".join(x for x in (ffpe, pos) if x)
        elif geno:
            key = geno
        else:
            bad_id.append(line_no)
            continue
        prev = seen.get(fov)
        if prev is None:
            seen[fov] = key
        elif prev != key:
            vals = conflict.setdefault(fov, [prev])
            if key not in vals:
                vals.append(key)
        else:
            dup += 1
    if bad_fov:
        out["errors"].append(f"第 {_row_list_text(bad_fov)} 行缺少 FOV 编号")
    if bad_id:
        out["errors"].append(
            f"第 {_row_list_text(bad_id)} 行未填写样本来源（样本名称 / FFPE ID + Sample position / 基因型）")
    if conflict:
        items = "；".join(f"FOV {k} → {'、'.join(v)}" for k, v in list(conflict.items())[:5])
        more = f" 等 {len(conflict)} 个 FOV" if len(conflict) > 5 else ""
        out["errors"].append(f"同一个 FOV 同时对应多个样本：{items}{more}；每个 FOV 只能属于一个样本")
    if dup:
        out["warnings"].append(f"有 {dup} 行重复列出了相同的 FOV-样本对应关系，将自动去重")
    out["n_valid_rows"] = len(data) - len(bad_fov) - len(bad_id)
    out["n_fov"] = len(seen)
    out["n_samples"] = len(set(seen.values()))
    out["ok"] = not out["errors"] and bool(seen)
    return out


def _pending_response(sample_id: str, pending: dict[str, Any],
                      suffix: str = "") -> dict[str, Any]:
    staged = dict(pending.get("result") or {})
    samples = []
    for x in staged.get("samples") or []:
        samples.append({
            "sample_id": x.get("sample_id"),
            "sample_key": x.get("sample_key", ""),
            "display_name": x.get("display_name") or x.get("sample_id"),
            "n_fov": x.get("n_fov"),
            "n_cells": x.get("n_cells", 0),
            "genotype": x.get("genotype", ""),
            "unassigned": bool(x.get("unassigned")),
        })
    out = {
        "ok": True, "pending": True, "already_split": True,
        "mapping": True, "dataset_id": sample_id, "parent": sample_id,
        "mapping_file": MAPPING_FILE, "n_samples": len(samples),
        "samples": samples, "created": list(staged.get("created") or []),
        "skipped": list(staged.get("skipped") or []),
        "n_fov_analyzed": staged.get("n_fov_analyzed"),
        "note": str(staged.get("note") or "") + suffix,
    }
    return out


def pending_split(sample_id: str, settings=None) -> dict[str, Any]:
    """Return the staged split result waiting for sample registration."""
    s = settings or get_settings()
    pending = _read_pending(sample_id, s)
    if not pending:
        raise ValueError("没有待确认注册的拆分结果：请先上传 FOV 样本信息表并确认拆分")
    return _pending_response(sample_id, pending)


def write_manual_mapping(sample_id: str, csv_text: str, settings=None,
                         repo: SqliteRepo | None = None,
                         register: bool = True) -> dict[str, Any]:
    """Save a user-provided FOV -> sample table for one dataset and split it.

    ``register=True`` keeps the legacy behaviour (split folders are created and
    child samples are registered in one call).  ``register=False`` is the
    two-phase flow used by the workbench: folders are created and the child
    list is staged for review; registration happens only after
    :func:`commit_pending_split`.
    """
    s = settings or get_settings()
    repo = repo or SqliteRepo(db_path(s))
    rows = repo.all_samples()
    parent = next((r for r in rows if r["sample_id"] == sample_id), None)
    if parent is None:
        raise ValueError(f"目标数据集不存在：{sample_id}")
    _validate_mapping(csv_text)
    digest = _sheet_digest(csv_text)
    pending = _read_pending(sample_id, s)
    if pending:
        if not register and pending.get("sheet") == digest:
            return _pending_response(
                sample_id, pending,
                "（拆分已完成，等待确认样本注册；取消不会注册任何样本）")
        raise ValueError(
            "该数据集已有待确认注册的 FOV 拆分结果：请先在拆分明细中确认样本注册，"
            "再重新导入" + ("" if not register else "或更换 FOV 映射"))
    existing = _existing_map(rows, sample_id)
    if existing:
        raise ValueError(
            f"该数据集已拆分为子样本（{', '.join(sorted(existing.values()))}）并已注册，"
            "不能重复注册；如需更换 FOV 映射，请先注销这些子样本再重新导入")
    # 注册过的样本不能重复注册：先做一次无副作用预览，按真实命名规则检查冲突，
    # 冲突时直接报错，不写映射文件也不创建任何子样本目录。
    preview_manual_mapping(sample_id, csv_text, settings=s, repo=repo)
    remote = is_remote(s)
    folder = _folder_for(parent, sample_id, s, remote)
    text = (csv_text or "").lstrip("\ufeff")
    if not text.endswith("\n"):
        text += "\n"
    data = text.encode("utf-8")
    if remote:
        _write_remote_file(s, posixpath.join(folder, MAPPING_FILE), data)
    else:
        d = Path(folder)
        if not d.is_dir():
            raise ValueError(f"数据目录不存在：{d}")
        try:
            (d / MAPPING_FILE).write_bytes(data)
        except OSError as exc:
            raise ValueError(f"无法写入 FOV 映射文件：{exc}") from exc
    try:
        out = split_dataset(sample_id, settings=s, repo=repo, register=register,
                            pending_meta={"sheet": digest})
    except ValueError as exc:
        # 单样本映射表没有问题（只记录分组，不拆分）；其它错误如实报出
        if "无需拆分" in str(exc):
            return {"ok": True, "mapping": True, "dataset_id": sample_id,
                    "mapping_file": MAPPING_FILE, "created": [], "skipped": [],
                    "samples": [], "n_samples": 1, "note": str(exc)}
        # 映射无交集等校验失败：撤掉刚写入的手工映射，避免下一次扫描/拆分
        # 继续优先读这份无效文件；数据目录恢复原状。
        if not remote:
            try:
                (Path(folder) / MAPPING_FILE).unlink()
            except OSError:
                pass
        msg = str(exc)
        if "没有交集" in msg:
            import re as _re
            up, data = [], []
            m = _re.search(r"上传表 FOV \[([^\]]*)\][^；]*；数据 FOV \[([^\]]*)\]", msg)
            if m:
                up = [x.strip() for x in m.group(1).split(",") if x.strip() and x.strip() != "…"]
                data = [x.strip() for x in m.group(2).split(",") if x.strip() and x.strip() != "…"]
            err = ValueError(msg)
            err.code = "no_fov_overlap"
            err.uploaded_fovs = up
            err.data_fovs = data
            raise err from exc
        raise
    out.update({"mapping": True, "dataset_id": sample_id, "mapping_file": MAPPING_FILE})
    return out


def preview_manual_mapping(sample_id: str, csv_text: str, settings=None,
                           repo: SqliteRepo | None = None) -> dict[str, Any]:
    """Read-only preview of an uploaded FOV sample sheet for confirmation.

    Validates the CSV, checks the target dataset can be (re)split, and returns
    how many samples / overlapping FOVs would be analysed.  Writes nothing:
    the caller shows these counts in a confirmation dialog first.
    """
    s = settings or get_settings()
    repo = repo or SqliteRepo(db_path(s))
    rows = repo.all_samples()
    parent = next((r for r in rows if r["sample_id"] == sample_id), None)
    if parent is None:
        raise ValueError(f"目标数据集不存在：{sample_id}")
    _validate_mapping(csv_text)
    existing = _existing_map(rows, sample_id)
    if existing:
        raise ValueError(
            f"该数据集已拆分为子样本（{', '.join(sorted(existing.values()))}）并已注册，"
            "不能重复注册；如需更换 FOV 映射，请先注销这些子样本再重新导入")
    remote = is_remote(s)
    folder = _folder_for(parent, sample_id, s, remote)
    if remote:
        out = _run_remote_mapping_preview(s, sample_id, folder, csv_text)
    else:
        out = _core().preview_mapping_text(Path(folder), csv_text, sample_id)
    out = dict(out)
    conflicts = _child_name_conflicts(rows, sample_id, out.get("samples") or [])
    if conflicts:
        raise ValueError(
            f"以下样本名已注册，不能重复注册：{'、'.join(conflicts)}；"
            "不同父样本下的二级拆分子样本允许同名（会自动按父样本前缀区分），"
            "但已注册的顶层样本不能再重复注册。请先在样本表中注销已注册样本，"
            "或修改 FOV 样本信息表中的样本名")
    out["dataset_id"] = sample_id
    out["parent"] = sample_id
    return out


# ---------------------------------------------------------------- public API
def split_preview(sample_id: str, settings=None) -> dict[str, Any]:
    s = settings or get_settings()
    repo = SqliteRepo(db_path(s))
    rows = repo.all_samples()
    row = next((r for r in rows if r["sample_id"] == sample_id), None)
    if row is None:
        raise ValueError("样本不存在")
    existing = _existing_map(rows, sample_id)
    remote = is_remote(s)
    folder = _folder_for(row, sample_id, s, remote)
    if remote:
        root = posixpath.dirname(folder)
        pv = _run_remote(s, sample_id, folder, root, existing,
                         min_coverage=0.0, preview=True)
    else:
        pv = _core().preview_files(Path(folder), existing)
        pv["sample_id"] = sample_id
    return pv


def _register_children(repo: SqliteRepo, parent: dict[str, Any], sample_id: str,
                       result: dict[str, Any], root_str: str) -> None:
    for item in result.get("samples") or []:
        if not item.get("is_new"):
            continue
        sid = str(item["sample_id"])
        key = str(item.get("sample_key") or "")
        g = {
            "sample_id": key, "ffpe_id": item.get("ffpe_id", ""),
            "sample_position": item.get("sample_position", ""),
            "genotype": item.get("genotype", ""), "n_fov": int(item.get("n_fov") or 0),
        }
        single = {
            "n_samples": 1, "available": True, "n_fov": g["n_fov"],
            "samples": [{"sample_id": key, "ffpe_id": g["ffpe_id"],
                         "sample_position": g["sample_position"],
                         "genotype": g["genotype"], "n_fov": g["n_fov"]}],
        }
        rec = {
            "sample_id": sid,
            "data_root": root_str,
            "chip_id": parent.get("chip_id", ""),
            "tissue": parent.get("tissue", ""),
            "organism": parent.get("organism", ""),
            "genotype": g["genotype"] or parent.get("genotype", ""),
            "condition": (parent.get("condition", "") or g["genotype"] or ""),
            "panel": parent.get("panel", ""),
            "segmentation_mode": parent.get("segmentation_mode") or "provided",
            "segmentation_source": parent.get("segmentation_source", ""),
            "source": "split",
            "has_expr": 1,
            "has_metadata": 1,
            "has_positions": 1,
            "n_cells": int(item.get("n_cells") or 0),
            "n_analytes": int(parent.get("n_analytes") or 0),
            "n_fov_samples": 1,
            "fov_samples": json.dumps(single, ensure_ascii=False),
            "parent_sample_id": sample_id,
            "fov_subset": json.dumps({
                "sample_id": key,
                "display_name": str(item.get("display_name") or item.get("sample_id") or key),
                "ffpe_id": g["ffpe_id"],
                "sample_position": g["sample_position"],
                "genotype": g["genotype"], "n_fov": g["n_fov"],
                "n_cells": int(item.get("n_cells") or 0),
                **({"unassigned": True} if item.get("unassigned") else {}),
            }, ensure_ascii=False),
            "note": (f"由 {sample_id} 按 FOV 映射拆分：未标注来源的 FOV（{g['n_fov']} FOV）"
                     if item.get("unassigned") else
                     f"由 {sample_id} 按 FOV 映射拆分：{key}（{g['n_fov']} FOV）"),
        }
        repo.upsert_sample(rec)


def split_dataset(sample_id: str, settings=None, repo: SqliteRepo | None = None,
                  min_coverage: float = 0.0, register: bool = True,
                  pending_meta: dict[str, Any] | None = None) -> dict[str, Any]:
    """Create one derived dataset per FOV sample found in ``FOVindexing.csv``.

    With ``register=False`` child folders are created and a pending stage file
    is written instead of registering the children in SQLite; the caller then
    asks the user to confirm registration (:func:`commit_pending_split`).
    """
    s = settings or get_settings()
    repo = repo or SqliteRepo(db_path(s))
    rows = repo.all_samples()
    row = next((r for r in rows if r["sample_id"] == sample_id), None)
    if row is None:
        raise ValueError("样本不存在或已注销")
    existing = _existing_map(rows, sample_id)
    remote = is_remote(s)
    folder = _folder_for(row, sample_id, s, remote)
    if remote:
        root_str = posixpath.dirname(folder)
        result = _run_remote(s, sample_id, folder, root_str, existing,
                             min_coverage=min_coverage, preview=False)
    else:
        root = Path(folder).parent
        result = _core().split_files(sample_id, Path(folder), root=root,
                                     existing=existing, min_coverage=min_coverage)
        root_str = str(root)
    if register:
        _register_children(repo, row, sample_id, result, root_str)
        _clear_pending(sample_id, s)
    else:
        pending_payload = {
            "parent": sample_id,
            "root": root_str,
            "remote": bool(remote),
            "created_at": time.strftime("%Y-%m-%dT%H:%M:%S", time.gmtime()),
            "sheet": (pending_meta or {}).get("sheet", ""),
            "result": {
                k: result.get(k) for k in
                ("samples", "created", "skipped", "n_fov_analyzed", "n_samples",
                 "manual_mapping", "note")
            },
        }
        _write_pending(sample_id, s, pending_payload)
    out = {k: v for k, v in result.items() if k != "ok"}
    out["parent"] = sample_id
    if not register:
        out["pending"] = True
    # keep the public shape used by the UI/API and earlier tests
    out["samples"] = [
        {"sample_id": x["sample_id"], "n_fov": x["n_fov"],
         "n_cells": x.get("n_cells", 0), "sample_key": x.get("sample_key", ""),
         "display_name": x.get("display_name") or x["sample_id"],
         "genotype": x.get("genotype", ""),
         "unassigned": bool(x.get("unassigned"))}
        for x in (result.get("samples") or [])
    ]
    return out

def commit_pending_split(sample_id: str, settings=None,
                         repo: SqliteRepo | None = None) -> dict[str, Any]:
    """Register the children of a split that was created with register=False."""
    s = settings or get_settings()
    repo = repo or SqliteRepo(db_path(s))
    rows = repo.all_samples()
    parent = next((r for r in rows if r["sample_id"] == sample_id), None)
    if parent is None:
        raise ValueError(f"目标数据集不存在：{sample_id}")
    pending = _read_pending(sample_id, s)
    if not pending:
        raise ValueError("没有待确认注册的拆分结果：请先上传 FOV 样本信息表并确认拆分")
    existing = _existing_map(rows, sample_id)
    if existing:
        _clear_pending(sample_id, s)
        raise ValueError(
            f"该数据集的子样本已注册（{', '.join(sorted(existing.values()))}），无需重复注册")
    result = pending.get("result") or {}
    root_str = str(pending.get("root") or "")
    samples = list(result.get("samples") or [])
    if not samples:
        _clear_pending(sample_id, s)
        raise ValueError("待确认的拆分结果为空：请重新上传 FOV 样本信息表")
    conflicts = _child_name_conflicts(rows, sample_id, samples)
    if conflicts:
        raise ValueError(
            f"以下样本名已注册，不能重复注册：{'、'.join(conflicts)}；"
            "请先在样本表中注销已注册样本，或修改 FOV 样本信息表后重新拆分")
    _register_children(repo, parent, sample_id, result, root_str)
    _clear_pending(sample_id, s)
    children = [str(x.get("sample_id")) for x in samples]
    return {
        "ok": True,
        "parent": sample_id,
        "dataset_id": sample_id,
        "registered": len(children),
        "children": children,
        "samples": [
            {"sample_id": x.get("sample_id"), "n_fov": x.get("n_fov"),
             "n_cells": x.get("n_cells")}
            for x in samples
        ],
        "n_fov_analyzed": result.get("n_fov_analyzed"),
        "note": result.get("note") or f"已注册 {len(children)} 个子样本",
    }


# MxScope · CosMx Spatial Transcriptomics Platform

A local analysis platform for CosMx spatial transcriptomics: a 13-stage RNA pipeline,
14 optional analysis modules, 64-plex protein analysis, RNA × protein joint analysis,
bilingual UI and reports, and a conversational agent.
**Unpack and run — demo data included.** Same code base for Windows and Linux.

Chinese version: [README.md](README.md)

Quick Start Guide (English): `platform/Quick_Start_Guide_en.pdf`; the Chinese edition is in the same folder.

---

## 1. Layout

```
mxscope-<version>/
  platform/          Web layer: FastAPI + UI + orchestration + report templates
  code/              Analysis scripts (read / QC / cluster / annotate / integrate / spatial / report…)
  data/              Demo data (kidney 1K panel, protein 64-plex)
  install.sh         Linux installer
  start.sh           Linux launcher
  安装_Windows.bat    Windows installer
  启动_Windows.bat    Windows launcher
  停止_Windows.bat    Windows stop script
  NOTICE.md                        licensing statement (Chinese: open source + commercial options + data attribution)
  LICENSE                          GPL-3.0-or-later full text
  LICENSE.en                       English licensing statement
  LICENSE-COMMERCIAL(.en).md       commercial licence and services terms (Chinese / English)
  THIRD-PARTY.md                   third-party licenses
  DATA-SOURCES.md                  demo data sources and attribution (CC-BY 4.0 / Bruker terms inside)
```

Run artifacts go to `platform/runs/` by default; protein and joint runs to
`platform/runs_protein/` and `platform/runs_joint/`; the task database is
`platform/runs/platform.db`. The package **ships a precomputed demo snapshot** in
those folders (see §6, same data as the Windows installer); your own runs are written
there too, so back these directories up before upgrading or migrating.

---

## 2. Licence (open source GPL-3.0-or-later; optional commercial licence and services)

- **This is free software**: released under GPL-3.0-or-later. Anyone — including companies —
  may use, modify and redistribute it **free of charge**; on redistribution (including
  modified versions or embeddings) the GPL requires the corresponding source, keeping
  notices and adding no further restrictions. See `LICENSE` for the full text and
  `NOTICE.md` / `LICENSE.en` for the statement.
- **Commercial charging is optional**: paid commercial licences and services exist for
  customers who cannot comply with the GPL (closed-source integration / OEM) or need an
  SLA, priority support, deployment, training or custom development
  (`LICENSE-COMMERCIAL.en.md`). If you can comply with the GPL, no payment is required.
- Third-party components keep their own licences; `leidenalg` / `igraph` / `harmonypy` are
  GPL and compatible with MxScope's GPL-3.0-or-later (closed-source commercial editions must
  replace them — see `THIRD-PARTY.md`).
- Demo datasets come from public Zenodo records (CC-BY 4.0) plus Bruker CosMx open datasets
  (verify Bruker terms before redistribution/commercial use); the bundled joint demo is a real
  same-slide pairing — see `DATA-SOURCES.md` and `NOTICE.md` for attribution.
- If the Chinese and English texts differ, the Chinese version prevails.

The official installer includes a **30-day trial** (counted from first start). When it ends
the top-bar badge turns into “License required”; click it to **request and activate inside
the page**: the dialog builds a request containing organisation, edition and machine
fingerprint (one click to copy); paste the returned `license.json` back into the same
dialog. No command line, no network. After expiry only *new analyses* are blocked —
existing results stay readable and exportable. A licence can be bound to one machine or
issued as an **institutional licence** not bound to a single machine (installation count
governed by the contract).

The installer prints a license summary and asks for confirmation; automation can skip it
with `--accept-license`:

```bash
./install.sh --accept-license          # Linux
install-windows.bat --accept-license   # Windows
```

> Commercial licensing / custom terms: Imaging Core Facility of Tsinghua University
> yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170

## 3. Windows

1. Install Python 3.12 from python.org (tick *Add python.exe to PATH*).
2. Double-click **安装_Windows.bat** (first run creates a venv and installs dependencies, 5–10 min).
3. Double-click **启动_Windows.bat**, then open <http://127.0.0.1:8765/>.
4. To stop: close the window, or double-click **停止_Windows.bat**.

Configuration lives in `platform/config/windows.yaml` (generated on first start, with
absolute paths for this machine).

## 4. Linux

```bash
./install.sh          # create .venv, install dependencies, generate config/linux.yaml
./start.sh            # start; open http://127.0.0.1:8765/
```

- Requires Python ≥ 3.11, **3.12 recommended**.
  On Debian/Ubuntu, if venv is missing:
  `sudo apt install python3-venv python3-dev build-essential`
- UI only, skip the heavy analysis stack: `./install.sh --web-only`
- Custom port: `PORT=9000 ./start.sh`

## 5. Installing on a shared volume (NFS)

The task database is SQLite, which relies on POSIX file locks. On NFSv3 (especially mounts
without lockd) it **hangs silently** — requests never return and `platform.db` stays at
0 bytes instead of raising an error.

`install.sh` inspects the filesystem of the install directory: for `nfs/cifs/smb/9p/fuse`
it moves the task database to local disk (`$XDG_STATE_HOME/mxscope`, default
`~/.local/state/mxscope`) and records it in `platform/.env`:

```
state_dir    /home/<user>/.local/state/mxscope   ← task DB moved to local disk
```

Analysis artifacts (h5ad, figures, reports) stay on the shared volume and consume no local
space. To set it manually: `./install.sh --state-dir /var/lib/mxscope` or `COSMX_STATE_DIR`.

## 6. Bundled demo data

A **precomputed demo snapshot** ships with the package: 5 RNA runs under `platform/runs/`, 2 protein runs under `runs_protein/`, and 1 same-slide paired RNA × protein joint analysis under `runs_joint/` (WTx 10-FOV, `2a71cf941c52`, 11,153 cells paired, coverage 1.0). The Windows Demo edition marks it read-only (`platform/demo.flag`); the Full edition and the Linux package can browse it and still submit new analyses (new results go to the same `platform/runs*` folders).

| Path | Content | Use |
|---|---|---|
| `data/kidney_tumor6` | Kidney 1K panel, 114k cells | RNA main pipeline (~2 min for one sample) |
| `data/protein_demo` | 62-antibody panel, 66,785 cells (Zenodo CC-BY 4.0) | Protein QC / phenotyping / modules |
| `platform/runs/` etc. (snapshot) | 5 RNA runs + 2 protein samples + 1 paired joint run (242 MB, precomputed) | Browse demo results and the joint analysis |

## 7. Data and configuration

- Change the data folder: enter an absolute path in section 1 of the UI, or edit
  `analysis.local_data_root` in `config/<profile>.yaml`.
- Language: toggle in the top-right corner; reports follow the UI language used at submission.
- LLM chat (optional): "Model settings" in the UI, or the environment variables
  `COSMX_LLM_BASE_URL / COSMX_LLM_API_KEY / COSMX_LLM_MODEL`. Without a model the agent
  falls back to local Q&A and rule-based parsing.
- Licensing (optional): drop the issued `license.json` and `license_pub.pem` into
  `platform/config/`; `GET /api/v1/license` shows organization, edition and expiry.
- Concurrency: **Run settings -> Concurrent runs** at the bottom of the Parameters panel is
  an upper bound (1-8, default serial); actual concurrency is further capped by free
  memory, data size and CPU, and runs that do not fit stay queued.
- Hardware guidance (no GPU needed): demo/read-only 2 cores / 4 GB; small data 4-8 cores /
  16 GB; full 6K/WTx 8-16 cores / 64 GB; shared multi-user server 16-32 cores / 128 GB+
  (see the Quick Start Guide).

## 8. Troubleshooting

| Symptom | Fix |
|---|---|
| Page does not open | Check the start window for errors; `http://127.0.0.1:8765/api/v1/health` should return `ok` |
| Port already in use | `PORT=9000 ./start.sh` (Linux) or change `server.port` in `config/*.yaml` |
| An analysis stage failed | Open the run under "Runs & Results" and read its stage output; usually missing files or memory |
| pip cannot install leidenalg / numba | Use Python 3.12; on Linux install `python3-dev build-essential` |
| Report says reference transfer was "skipped" | The reference atlas for that tissue is missing — expected, and the report explains why |
| Requests hang, db is 0 bytes | The task database landed on NFS — see section 5, point `COSMX_STATE_DIR` to local disk |

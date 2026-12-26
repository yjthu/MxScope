# MxScope

**A CosMx spatial transcriptomics analysis platform** — from an exported data folder to a
figure-complete report with verdicts, evidence and actionable next steps.

13-stage RNA mainline · 14 extension-analysis modules · 64-plex protein analysis · joint RNA x protein
analysis · bilingual interface and reports · conversational agent for parameter changes. The same code
base runs locally on a single Windows/Linux machine (sub-process mode) or against a Linux analysis
server over SSH.

[Chinese (zh-CN)](README.zh-CN.md) · [Homepage](https://yjthu.github.io/MxScope/) · [Quick Start Guide (English)](platform/Quick_Start_Guide_en.pdf) · [Chinese Quick Start Guide](platform/%E5%BF%AB%E9%80%9F%E4%B8%8A%E6%89%8B%E6%8C%87%E5%8D%97.pdf)

---

## The problem it solves

One CosMx run (NanoString spatial molecular imaging) produces dozens of FOVs and up to millions of
cells: an expression matrix plus coordinates plus segmentation masks. Between that export and the
questions that matter — *is this sample reportable, what is its cell composition, who sits next to
whom in space* — lie a dozen interlocking steps: ingest and coordinate-convention detection,
negative-control QC, segmentation validation, clustering, marker-based annotation, reference-atlas
transfer, two-method adjudication, multi-sample integration, stability grids, reportability
diagnosis, spatial neighbourhoods, and the report itself.

MxScope fixes that as an **ordered pipeline with artifacts and verdicts**. Every stage can be rerun
on its own, every verdict traces back to a number, and a "not reportable" call names the gate that
failed and what to change, instead of hiding it behind a nice-looking UMAP.

## Quick Start

### Option 1: release package (for users who do not develop)

- **Windows**: download `MxScope-Setup-1.0.0.exe` and run the installer; choose "Full local analysis
  edition" (can submit analyses locally) or "Demo edition" (read-only browsing of bundled results).
- **Linux**: download `mxscope-1.0.0-all.tar.gz`, unpack, run `./install.sh --accept-license`, then `./start.sh`.
- Assets are on the [Releases](https://github.com/yjthu/MxScope/releases) page (v1.0.0).
- Optional add-on: `MxScope-SegPatch-1.0.0.exe` (Cellpose runtime and cpsam_v2 weights, ~1.3 GB) adds
  local re-segmentation on top of the Windows installation; standard analyses do not need it.
- Open <http://127.0.0.1:8765/> in a browser. The installer starts a 30-day trial. The Demo edition
  ships five demo runs, protein jobs and one same-slide joint analysis; it does not
  submit new analyses.

For a first run, follow the [Quick Start Guide (English)](platform/Quick_Start_Guide_en.pdf)
([Chinese edition](platform/%E5%BF%AB%E9%80%9F%E4%B8%8A%E6%89%8B%E6%8C%87%E5%8D%97.pdf)):
put the data in place, scan the folder, check parameters, submit, confirm once or twice, download the
report.

### Option 2: run from source

```bash
git clone https://github.com/yjthu/MxScope.git
cd MxScope/platform
uv sync                                              # lightweight web stack (no scanpy / cellpose)
uv run cosmx-serve                                   # terminal 1: API + UI
uv run cosmx-worker                                  # terminal 2: background worker
```

Open <http://127.0.0.1:8765/>. A 30-day trial entitlement is created on first start.

Analysis dependencies (scanpy / anndata / celltypist, ...) are **not** installed into the web
environment by default. Point `analysis.python` in `config/local.yaml` at an existing analysis
environment (or run `uv sync --extra analysis` for a self-contained machine):

```yaml
# platform/config/local.yaml  (gitignored, one per machine)
analysis:
  python: "/opt/envs/cosmx/bin/python"
  wrapper: "/opt/cosmx/code/server_run.sh"   # pins HDF5 locking and thread counts; may be empty
  code_root: "/opt/cosmx"
  remote_mode: true                          # false = run analysis in local sub-processes
  ssh_host: ""                               # required when remote_mode is true
  ssh_user: ""
```

### Building release packages (Windows / Linux)

`platform/release/` is the distributable template (installer scripts and the in-package README).
Source archives and the Windows installer are produced by `platform/scripts/make_release.py`,
`build_win_payload.py` and `deploy/windows/MxScope.iss`. See
[platform/release/README.en.md](platform/release/README.en.md).

## Installation and troubleshooting

- **Windows**: run `MxScope-Setup-1.0.0.exe` from Releases; uninstall from the Start menu or
  Windows Settings. Logs are written to `platform\runs\logs\`.
- **Linux**: unpack `mxscope-1.0.0-all.tar.gz`, run `./install.sh --accept-license`, then
  `./start.sh`.
- **Troubleshooting**: see section 8 of the [Quick Start Guide](platform/Quick_Start_Guide_en.pdf)
  and the Troubleshooting section of `platform/release/README.en.md`.

## Capabilities

| Capability | What it does |
|---|---|
| 13-stage mainline | ingest → reader → segmentation → qc → cluster → annotate → transfer → adjudicate → integration → stability → evaluate → spatial_neighborhood → report |
| Reportability gates | sample coverage, coordinates, schema/counts, depth, negative control, mixed lineage, reference transfer, adjudication conflict, low-depth override, area consistency, design confounding, stability, expected lineage, marker ambiguity and others → `REPORTABLE / WITH_CAVEATS / NOT_REPORTABLE`, each failed gate with a reason and an actionable suggestion |
| Annotation and adjudication | marker rules + CellTypist multi-model reference transfer, adjudicated by evidence strength; falls back to marker-only with a recorded reason when no atlas matches; leaves a cell unassigned rather than guessing |
| Multi-sample integration | Harmony, corrected by `chip_id` (instrument run); rejects cross-species, warns on same-chip/different-tissue, flags design confounding (group vs batch) |
| Multi-sample FOV handling | Reads `FOVindexing.csv` to identify each FOV's sample (FFPE ID / Sample position / Genotype / sample_id); scanning and ZIP upload split multi-sample folders automatically, while an uploaded FOV mapping sheet is editable and follows a two-step confirm-and-register flow: **Confirm & split** -> waiting overlay -> split result dialog -> **Confirm sample registration** (cancelling registers nothing; the pending split stays resumable via the row's **Resume registration** button or by re-importing the same sheet). Children read the parent `exprMat` through a manifest and filter by FOV without copying the matrix; split children are nested under their parent in the sample table (expand/collapse arrow or click the parent row; children are indented), replacing the old per-child "FOV samples 1" badge (only parents with multiple FOV samples show an FOV count). Registered samples cannot be registered again (already-split parent, child name colliding with a registered top-level sample, or an existing child ID are rejected with a clear dialog and nothing is written or created); split children under *different* parents may share a display name, with internal IDs automatically parent-prefixed (e.g. `p2__A`) so they stay distinct in storage and when analysed together. The parent folder remains a non-submittable container and deleting it cascades to the children. **Protein exports use the same FOV split flow** on the Spatial protein page: scanning/registering a protein folder with a multi-sample `FOVindexing.csv` auto-splits it, and an uploaded FOV sheet follows the same two-step confirm-and-register flow (cancel keeps a resumable pending split). Protein children read the parent `proteinExpr`/`exprMat` through `_fov_subset.json` filtered to their FOVs without copying the matrix; the protein sample table shows a tree with FOV-sample/child badges and blocks split parents, and registered-name duplicate guards (including cross-parent same names prefixed automatically) match the RNA rules |
| Task control and concurrency | Running tasks show a Stop button (confirmation dialog, partial artifacts kept; works across API and worker processes, also for extension module jobs); the Parameters panel sets concurrent runs (1–8, default serial), while the worker queues runs based on free memory, data size and CPU and caps child BLAS/OpenMP/joblib threads when running in parallel |
| Spatial analysis | neighbourhood (radius/kNN graphs, permutation tests, niche clustering), spatially aware differential expression (interface vs interior), Moran's I, neighbourhood enrichment, ligand-receptor communication |
| Protein and joint | 64-plex protein QC / typing / co-expression / lineage comparison; RNA x protein paired by cell or in approximate mode |
| 14 extension modules | FOV stitching, low-depth diagnosis, single-FOV detail, segmentation visualisation, gene expression, communication, annotation threshold calibration, spatial neighbourhood quantification, spatial genes, niche, differential expression, re-segmentation, between-sample comparison, enrichment |
| Parameter stability | two axes: inference axis (min_counts fixed, resolution varied) downgrades only on structural flips; QC axis (min_counts varied) discloses filtering sensitivity only. The report gives an event table and proportion bands rather than a single number |
| Conversational control | natural language → `IntentPatch`, validated into a new revision, never overwriting earlier results; artifact tables can also be queried (named operators only, no arbitrary code execution) |
| Reports | single-file HTML with base64-embedded figures, opens offline; bilingual editions with corresponding chapters (up to 15 chapters); each chapter explains definitions and how to read it |
| License | open source GPL-3.0-or-later (free for all uses incl. commercial, must comply with GPL); optional commercial license and services |

Hardware guidance (no GPU needed; Cellpose-SAM re-segmentation is optional): demo/read-only 2 cores / 4 GB; small data (1K, ≤100k cells) 4–8 cores / 16 GB; full 6K/WTx 8–16 cores / 64 GB; shared multi-user server 16–32 cores / 128 GB+. See the Quick Start Guide and `platform/README.md`.

## Documentation

| Document | Link |
|---|---|
| Quick Start Guide (English) | [md](platform/Quick_Start_Guide_en.md) · [PDF](platform/Quick_Start_Guide_en.pdf) |
| User Manual (English, complete reference) | [md](platform/User_Manual_en.md) · [PDF](platform/User_Manual_en.pdf) |
| User Manual (Chinese, complete reference) | [md](platform/%E7%94%A8%E6%88%B7%E6%89%8B%E5%86%8C.md) · [PDF](platform/%E7%94%A8%E6%88%B7%E6%89%8B%E5%86%8C.pdf) |
| Chinese Quick Start Guide | [md](platform/%E5%BF%AB%E9%80%9F%E4%B8%8A%E6%89%8B%E6%8C%87%E5%8D%97.md) · [PDF](platform/%E5%BF%AB%E9%80%9F%E4%B8%8A%E6%89%8B%E6%8C%87%E5%8D%97.pdf) |
| Release package: install, deployment, demo data | [platform/release/README.en.md](platform/release/README.en.md) |
| Data sources and attribution | [DATA-SOURCES.md](DATA-SOURCES.md) |
| Third-party notices | [THIRD-PARTY.md](THIRD-PARTY.md) |

## Repository layout

```
code/             analysis scripts shared by the 13-stage mainline and the 14 modules
platform/         web layer: FastAPI + single-page UI + orchestration + report templates
  config/         layered config: base.yaml → <profile>.yaml → env vars
  src/            schemas / services / repositories / workers / templates / static
  release/        distributable template (installers and the in-package README)
  scripts/        bootstrap_demo / verify_all / make_release / gen_config ...
  tests/          pytest suite
  Quick_Start_Guide_en.md/pdf   English quick start guide
deploy/           deployment assets (release requirements, run wrapper, Windows installer script and icons)
scripts/          developer helpers (config bootstrap, remote probe, testing)
NOTICE.md, LICENSE, LICENSE.en, LICENSE-COMMERCIAL(.en).md, THIRD-PARTY.md, DATA-SOURCES.md
```

## Tests

```bash
cd platform && uv sync && uv run pytest tests -q
```

Covers parameter whitelisting and propagation, stage orchestration, report templates and bilingual
seeds, frontend copy consistency, repository queries, state-directory handling, licensing, release
assets and documentation consistency.

## Citation

If MxScope helps your research, please cite this repository (version 1.0.0). A paper describing the
platform and its benchmark validation is in preparation; the formal citation will be added here once
it is accepted.

## License

- **Open source (GPL-3.0-or-later)**: this is free software — anyone, including companies, may use,
  modify and redistribute it free of charge; on redistribution (including modified versions or
  embeddings) the GPL requires making the corresponding source available and keeping notices
  without adding restrictions. Full text: [LICENSE](LICENSE); statement: [NOTICE.md](NOTICE.md) /
  [LICENSE.en](LICENSE.en).
- **Commercial charging is optional**: paid commercial licenses and services are available for
  customers who cannot comply with the GPL (closed-source integration / OEM) or need an SLA,
  priority support, deployment, training or custom development — see
  [LICENSE-COMMERCIAL.en.md](LICENSE-COMMERCIAL.en.md). The official installer includes a 30-day
  trial and an offline licence file.
- Third-party components keep their own licenses; `leidenalg` / `igraph` / `harmonypy` are GPL and
  compatible with MxScope's GPL-3.0-or-later. See [THIRD-PARTY.md](THIRD-PARTY.md).
- Demo datasets are public Zenodo records (CC-BY 4.0) plus Bruker CosMx open datasets (verify Bruker
  terms before redistribution/commercial use); the RNA x protein joint demo is a real same-slide
  pairing — see [DATA-SOURCES.md](DATA-SOURCES.md) for attribution.
- If the Chinese and English texts differ, the Chinese version prevails.

Commercial license and service enquiries: Imaging Core Facility of Tsinghua University
yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170

# MxScope User Manual

**CosMx Spatial Transcriptomics Intelligent Analysis Platform · Version 1.0.0**

This manual is written for users of MxScope. It describes the complete feature set, operating procedures, parameter meanings and how to read the results. If this is your first time using the software, work through the Quick Start Guide first to complete one analysis; then consult this manual by chapter whenever you need details about a feature or a parameter.

---

## 1. How to Use This Manual

### 1.1 Intended audience

This manual is for researchers, analysts and platform administrators using MxScope for CosMx spatial transcriptomics (RNA) and spatial protein analyses. Daily analysis is performed entirely in the browser and requires no coding. Server deployment and system maintenance are handled by the administrator according to the deployment notes.

### 1.2 Manual structure

| Chapter | Content |
|---|---|
| 2 | What the software does, the analysis mainline and result boundaries |
| 3 | Installation, startup, access modes and hardware requirements |
| 4 | Interface layout, navigation and basic operations |
| 5 | Data preparation, sample registration, multi-sample FOV splitting and metadata management |
| 6 | Submitting runs, checkpoint confirmation, run management and parallel queueing |
| 7 | Detailed description of analysis parameters |
| 8 | How to read the analysis report and verdicts |
| 9 | The 14 extension analysis modules |
| 10 | Spatial protein analysis |
| 11 | RNA × protein joint analysis |
| 12 | Agent chat |
| 13 | Result files, downloads and archiving |
| 14 | Licensing, trial activation and technical support |
| 15 | Quick troubleshooting table |
| Appendix | Glossary and frequently used defaults |

### 1.3 Important notes

- MxScope is a research analysis tool. Verdicts, annotations and statistics in the report must be reviewed by researchers in the context of the experimental design and raw data; they do not replace expert judgement.
- The bundled demo data are for demonstrating functionality only and do not represent any biological conclusion.
- The Chinese and English interfaces and reports correspond to each other. If the wording differs, the Chinese edition is authoritative.

---

## 2. Software Overview

### 2.1 What MxScope does

MxScope turns a CosMx export folder into a readable, traceable, downloadable illustrated report. It covers:

- **RNA analysis mainline**: starting from the raw export folder, it automatically performs data intake and reading, quality control, clustering, lineage annotation, reference atlas comparison, two-method adjudication, multi-sample integration, stability assessment, quality verdict, spatial neighbourhood analysis and report generation.
- **Extension analysis modules (14)**: optional focused analyses on top of the mainline results, including FOV stitching checks, low-depth diagnosis, single-FOV inspection, segmentation visualization, gene expression, cell communication, annotation threshold calibration, technical-quality profiling, spatially variable genes, spatial niches, differential expression, re-segmentation, between-sample comparison and pathway enrichment.
- **Spatial protein analysis**: quality control, clustering/phenotyping and extra analyses for targeted antibody panels (commonly 64-plex).
- **RNA × protein joint analysis**: compares RNA and protein results from the same slide or similar samples, automatically choosing paired or approximate mode according to how well the cells align.
- **Agent chat**: ask about results, metrics and tables in natural language, or request parameter changes; every parameter change takes effect only after you confirm it.
- **Chinese / English interface and reports**: switch languages with one click in the top-right corner; each run can produce a Chinese or English report with corresponding chapters and figures.

### 2.2 Analysis mainline at a glance

A single-sample run executes the following stages in order. When multi-sample integration is enabled, joint clustering replaces independent clustering of each sample, and downstream annotation and reports are based on the integrated object.

| Stage | What it does | What the user sees |
|---|---|---|
| Data intake | Confirms the data folder and required files; registers analysis input | Input checklist and intake information |
| Reading and coordinates | Reads expression matrix, cell metadata and coordinates; identifies FOVs and sample identity; checks the coordinate convention | Reading and data-quality summary |
| Segmentation check (optional) | Summarizes cell area and morphology of the provided segmentation to flag over-segmentation or merging | Segmentation quality statistics |
| Quality control | Filters low-quality cells by counts, gene count and negative-control share; summarizes per-FOV depth | Pass rate and FOV QC plots |
| Clustering and UMAP | Normalization, PCA, neighbour graph, Leiden clustering and UMAP | UMAP plots, cluster and composition summary |
| Lineage annotation | Scores marker rules for each cluster and assigns preliminary cell types | Annotation results, unresolved share and reasons |
| Reference transfer | Uses a published reference atlas to predict each cluster independently as a second line of evidence | Transfer results and atlas match status |
| Cross-method adjudication | Combines marker and reference evidence for final labels; keeps unresolved cells when evidence is weak | Final labels, conflicting clusters and rationale |
| Multi-sample integration (optional) | Batch correction and joint clustering across samples (Harmony by default) | Before/after integration comparison and per-sample distribution |
| Stability grid | Repeats assessment under varied QC thresholds and clustering resolutions to test robustness | Stability events and proportion shifts |
| Quality verdict | Summarizes all quality gates and produces overall reportability verdict with reasons | Verdict level and itemized reasons |
| Spatial neighbourhood | Analyses which cells sit next to which from coordinates; spatial niches and autocorrelation | Enrichment, spatial maps |
| Report | Renders a single-file HTML illustrated report | Offline-openable report and result files |

### 2.3 Result boundaries and verdict levels

The report opens with an overall verdict:

| Verdict | Meaning | How to use it |
|---|---|---|
| REPORTABLE | Key quality gates passed; conclusions can be used in downstream analysis or presentation | Cite with run ID and parameters |
| WITH_CAVEATS | Some limitations or failed gates exist; results still have reference value | Always state the caveats and applicable boundaries when citing |
| NOT_REPORTABLE | Critical data quality or design conditions are insufficient | Improve data or design as indicated, then re-run |

Reports may also contain labels such as "Unresolved", "insufficient for comparison" or "added later": these mean evidence is insufficient, too few lineages are comparable, or the chapter comes from a module run later. Read these labels together with the corresponding chapter; do not draw conclusions from a single number alone.

---

## 3. Installation, Startup and Access

### 3.1 Windows installation

Windows users install from the official package `MxScope-Setup-1.0.0.exe`:

1. Double-click the setup file and choose the installer language (Simplified Chinese / English).
2. Choose an installation type:
   - **Full local analysis edition**: can submit and run new analyses; suitable for daily use.
   - **Demo edition**: read-only browsing of bundled demo runs, protein jobs and one RNA × protein joint analysis; cannot submit new analyses.
3. Launch from the desktop or Start menu **MxScope** shortcut. The service starts in the background without a black console window and the browser opens automatically; if it does not, open `http://127.0.0.1:8765/`.
4. Closing the browser tab does not stop the background service. To exit, right-click the MxScope icon in the notification area (system tray) and choose `Exit MxScope`, or use "Stop MxScope" in the Start menu.
5. To watch live logs, run `Start_MxScope.bat` in the installation folder (opens a console); logs are kept under `platform\runs\logs\`.
6. Uninstall from Start menu → MxScope → "Uninstall MxScope", or from Windows Settings → Apps → Installed apps → MxScope. Your own analysis outputs are not removed by the uninstaller; back up `platform\runs`, `platform\runs_protein` and `platform\runs_joint` beforehand if needed.

### 3.2 Linux and server deployment

Administrators can deploy MxScope on a Linux server for multiple users through browsers. Unpack the source archive and run the installation and startup scripts. Server deployments normally require configuring the access address, port, shared password and/or HTTPS reverse proxy according to site policy. End users only need to confirm with the administrator:

1. the browser address;
2. which server folder holds the analysis data;
3. whether a shared access password is required.

> When installed on a shared network volume (NFS/SMB etc.), the task database must be placed on local disk; the administrator should follow the deployment notes, otherwise the page may not respond.

### 3.3 Deployment modes and data locations

Confirm which mode you are using before starting:

| Mode | Browser address | Where scans and uploads live | Typical use |
|---|---|---|---|
| Local full installation | `http://127.0.0.1:8765/` | Local machine or mounted disk; scans local folders, ZIP uploads stay local | Single workstation |
| Server deployment, local browser | `http://<server>:8765/` (password or HTTPS may apply) | Server; scans server folders, ZIP uploads go to the server data folder | Team sharing, centralised data |
| Local interface + server execution | `http://127.0.0.1:8765/` | Data on the server: enter server paths when scanning; local ZIP upload is not accepted; metadata and FOV mapping CSVs can still be imported locally | Interface locally, compute and data on the server |

### 3.4 Multiple users sharing one instance

All visitors to the same server address (same instance) share one sample registry, run list, reports and dialog history: everyone can see and operate everyone else's runs, including viewing, stopping, deleting, revising and editing samples. MxScope currently has no per-user account isolation; a shared password only restricts access from outside.

If each person must see only their own runs, use one of:

- the administrator deploys a separate instance for each person (separate folder, port and task database);
- each person uses "local interface + server execution", keeping their own run list locally, with distinct run names or output folders on the server.

### 3.5 Hardware and disk recommendations

The standard pipeline does not require a GPU. A GPU only accelerates re-segmentation with Cellpose-SAM; without one, the software falls back to CPU segmentation automatically.

| Usage | CPU | RAM | Free disk |
|---|---|---|---|
| Demo / read-only browsing | 2 cores | 4 GB | 5 GB |
| Local workstation, small data (1K panel, ≤100k cells) | 4–8 cores | 16 GB (8 GB minimum) | 100 GB |
| Local workstation, full 6K / WTx (150k–190k cells) | 8–16 cores | 64 GB (32 GB minimum) | 200–500 GB |
| Shared multi-user server | 16–32 cores | 128 GB+ (256 GB+ recommended for two large runs simultaneously) | 2 TB+ SSD |

- The software automatically limits oversized runs by available memory, and queues concurrent runs according to free memory, data size and CPU so that too many runs never exhaust memory.
- The program takes about 1–2 GB; analysis outputs typically 5–20 GB per sample, more for 6K/WTx with stability grids or extra modules; large ZIP uploads also need temporary space.
- More memory allows more large runs at once. If memory is close to the limit, keep concurrent runs at 1.

---

## 4. Interface and Basic Operations

### 4.1 Left navigation

| Menu | Purpose |
|---|---|
| Data & samples | Scan, upload and register samples; import sample sheets or FOV mappings; manage samples |
| Parameters | Configure QC, clustering, annotation, integration, stability, spatial analysis and other parameters |
| Submit | Select samples, enter a run name and submit; review inputs and parameters for this run |
| Runs & results | Track progress and stage status, view online charts and result files; revise, stop or delete runs |
| Extra analyses | Add focused analyses on top of a completed mainline run |
| Spatial protein | Scan, register and analyse protein antibody data |
| RNA × protein | Compare an RNA run with a protein job |
| Agent chat | Query results, ask about metrics and propose parameter changes in natural language |

The top-right corner provides the **中 / EN** language switch and the **license status** entry. Green means licensed, yellow means trial and red means expired.

### 4.2 Workbench layout

The RNA workbench arranges **Data & samples → Parameters → Submit → Runs & results → Extra analyses** in one page; each section can be collapsed and the left menu jumps between them.

- After editing parameters in section 2, click **Confirm parameters** so the changes enter the pending configuration; click **Reset** at any time to restore defaults.
- Section 3 lists the selected samples, parameter summary and confirmation mode; review and click **Submit analysis**.
- After you select samples, the page shows recommended QC defaults for the detected panel; values you have edited manually are not overwritten.

### 4.3 Language and report language

- Switch the interface with **中 / EN** in the top-right corner.
- Report language follows the interface language at submission time. Opening an existing run's report while the interface is in English also renders the English edition.
- English reports use built-in terminology and translations; a configured external model can fill rare sentences not pre-translated.
- Both languages have corresponding chapters, figures, tables and numbers. For formal citation, the Chinese edition is recommended.

### 4.4 Run and stage statuses

- **Queued**: submitted and waiting for free resources or a concurrency slot; runs start in submission order.
- **Running**: analysis in progress; the current stage is shown.
- **Waiting for confirmation**: a checkpoint reached in step-by-step mode; waiting for you to review intermediate results and continue.
- **Reporting**: analysis and synchronization finished; report is being generated.
- **Completed**: results and report are ready.
- **Failed**: the run stopped; the reason is shown in run details.
- **Stopped**: stopped by the user; partial intermediate outputs are kept.

---

## 5. Data Preparation and Sample Management

### 5.1 What a data folder should contain

Use one folder per sample and keep the original vendor file names; MxScope recognises files by their name keywords. A typical RNA export folder contains:

| File | Required | Purpose |
|---|---|---|
| Expression matrix (name contains `exprMat`, e.g. `*_exprMat_file.csv.gz`) | Yes | Counts of genes/transcripts per cell |
| Cell metadata (name contains `metadata`, usually `*_metadata_file.csv.gz`) | Yes | Per-cell FOV, coordinates, area, DAPI and counts |
| FOV positions (name contains `fov_positions`, e.g. `*_fov_positions_file.csv.gz`) | Recommended | Global FOV layout; needed by spatial analysis and FOV-related modules |
| FOV index (`FOVindexing.csv`) | For multi-sample folders | Maps each FOV to its sample; without it the whole folder is treated as one sample, or supply a manual mapping (see 5.4) |

- The panel type (1K / 6K / WTx) is detected automatically; no manual entry is needed.
- When a folder already contains derived child sample folders from earlier splitting, re-scanning skips those child folders to avoid duplicate registration.
- Protein export folders contain a protein expression table (name contains `proteinExpr`) and metadata; register them on the Spatial protein page (see Chapter 10).

### 5.2 Three ways to register samples

On the **Data & samples** page:

1. **Scan folder**: enter the data directory and click **Scan folder**. MxScope lists and registers every qualifying sample folder under it. If nothing is found, the expression matrix or metadata is usually missing.
2. **Upload ZIP**: choose a ZIP archive to upload, extract and register. Useful for copying data to a server or workstation. A single outer folder is stripped automatically; mixed protein exports or multi-sample archives may be rejected. In server-execution mode local uploads are disabled — copy the archive to the server, extract it there and scan.
3. **Import metadata**: upload a CSV sample sheet to add or update tissue, species, group, chip/batch and other fields; the same button also imports a manual FOV mapping table (see 5.4).

### 5.3 Multi-sample folders and automatic splitting

A single CosMx export folder may contain several samples (for example several FFPE blocks or Sample positions). MxScope identifies each FOV's sample from `FOVindexing.csv`:

1. Each row gives one FOV and its sample information. Accepted columns include:
   - `FOV`;
   - sample identity columns: `sample_id` / `sample`, or a combination of `FFPE ID` and `Sample position`, or `Genotype`.
2. When scanning a folder, uploading a ZIP or importing a sample sheet, if **two or more sample sources** are identified, the folder is split automatically into child samples:
   - each sample with an explicit source becomes its own child sample;
   - FOVs not listed in the index are grouped into one `<folder>__unassigned` child sample, so no cells are dropped;
   - there is no minimum coverage threshold: as long as the index clearly distinguishes different samples, it splits; if only one source is found, it does not split.

**Naming rules**

- Explicit sample names from the mapping (e.g. the `sample_id` column) are preferred; they are sanitized for paths and fall back to `<folder>__<name>` on collision. Generic words such as `sample`, `unassigned`, `unknown` are not used as child names.
- Without explicit names, children are named `<folder>__<FFPE ID>-<Sample position>` (or `<folder>__<Genotype>`).
- The unlabelled group is always `<folder>__unassigned`.

**How it appears in the interface**

- The original folder remains in the sample table with an **FOV samples N** badge (hover to see each sample and its FOV count), and its checkbox is locked so it cannot be submitted as a single sample; tick the child samples instead.
- Children inherit the parent's panel, species, tissue and chip fields. Genotype comes from the index; the condition field falls back to genotype when the parent's is empty (both empty for the unassigned group).
- Children do not duplicate the large expression matrix: they store only FOV-filtered metadata, positions and index, plus a manifest pointing to the parent expression matrix; analyses filter by FOV automatically when reading.
- Deleting the original folder cascades to its child samples (with an option to remove files).

### 5.4 Manual FOV mapping table

When a folder lacks `FOVindexing.csv`, or the index has no sample information (only FOV numbers), prepare a mapping table:

1. In the Data & samples table, **tick only the target folder**.
2. Click **Import metadata** and choose the mapping CSV. MxScope detects the type automatically: a CSV with an `FOV` column and a sample column is treated as an FOV mapping; otherwise it is treated as a sample metadata sheet.
3. The mapping is written to the folder as `FOVindexing_manual.csv` (higher priority than the vendor's `FOVindexing.csv`), and splitting is triggered automatically.

The simplest mapping needs two columns:

```text
FOV,sample_id
1,S1
2,S1
3,S2
4,S2
```

You can also use `FOV, FFPE ID, Sample position, Genotype` or `FOV, Genotype`. To import mappings for several folders at once, add a `dataset_id` column indicating each row's target dataset; pre-selecting the folder is then unnecessary.

- Manual mappings and ordinary metadata sheets can be imported separately without interfering with each other.
- If a folder already has child samples and you need to change the mapping, unregister/delete the existing children first, then import the new mapping.
- If the mapping resolves to only one sample source, it is recorded without creating multiple children.

### 5.5 Importing a sample metadata sheet

Choose an ordinary sample sheet (without an FOV column) through **Import metadata** to update sample fields in bulk. Column names are case-insensitive and UTF-8 (with BOM) and common delimiters are supported. `sample_id` is required; all other columns are optional:

| Column (aliases) | Meaning | Used for |
|---|---|---|
| sample_id (folder / sample / dataset etc.) | Sample folder name | Matches a scanned sample |
| tissue (organ) | Tissue type | Marker panel and reference atlas matching |
| organism (species) | Species (human / mouse) | Marker and atlas matching; inferred if empty |
| genotype | Genotype | Sample attribute; default condition when parent condition is empty |
| condition (group / treatment / arm / status) | Experimental group | Grouping for between-sample (pseudobulk) comparison |
| chip_id (chip / run / slide / batch) | Chip or instrument batch | Batch correction in multi-sample integration |
| segmentation_mode / segmentation_source | Segmentation mode and source | Records segmentation details |
| note (notes / description) | Free-text note | Annotation only |

- The sample registry is saved and used by subsequent analyses; fields you edit manually are not overwritten by later scans.
- Fields absent from the sheet keep their current values; you can import different columns in separate sheets.

### 5.6 Image source

**Segmentation visualization** and **MOSAIK re-segmentation** need raw microscopy images (tif etc.):

- Choose a folder containing images in the module's **Image source** dropdown, click **Browse…**, or paste the absolute image-folder path directly.
- A message appears immediately indicating whether images are found; the demo data includes `data/image_demo` for testing.
- Other modules (FOV stitching, low depth, differential expression, etc.) do not need an image source.

---

## 6. Creating and Running Analyses

### 6.1 Submission workflow

1. Tick one or more samples in **Data & samples**. Selecting two or more samples enables multi-sample integration automatically; one sample runs the single-sample mainline.
2. Review or edit parameters in **Parameters** (see Chapter 7), then click **Confirm parameters**.
3. In **Submit**, enter a run name (letters, digits and underscores only, e.g. `patient01`) and choose the run mode:
   - **Step by step**: pauses at key nodes such as QC, integration, clustering and annotation for you to inspect;
   - **Run through**: no pauses; suitable for re-runs with settled parameters or batch submission.
4. Review the input checklist and click **Submit analysis**. Track progress on **Runs & results**.

> Revising an existing run does not create a new run name; it creates a new revision sharing the same folder and reusing unaffected upstream results. Reports and parameter snapshots of earlier revisions remain available.

### 6.2 Checkpoints and confirmation

In step-by-step mode, the run pauses after:

- quality control (QC);
- multi-sample integration (when enabled);
- clustering;
- annotation.

A pause is not an error. Open the confirmation panel to review intermediate results (QC plots, embedding, composition and stage summary). If everything looks normal, click **Confirm and continue**. If something is clearly wrong, stop the run, fix data or parameters, and resubmit. Run-through mode never pauses at these points.

### 6.3 Run management

| Action | Where | Description |
|---|---|---|
| View results | "Results" on a run row | Opens the result page with charts, diagnosis and files |
| Download report | Result page / Report button | Single-file HTML report, openable offline and shareable |
| Download package | Result page | ZIP with report, figures and result tables; raw expression matrices are not included |
| Revise | "Revise" on a run row | Loads that revision's parameters; submitting creates a new revision and reruns only affected stages |
| History | Tick "Show history" on a run row | View and open reports of earlier revisions |
| Stop | Button changes to "Stop" while active | Confirms and terminates the current run, keeping partial outputs. Stopped is terminal; resubmit or revise if needed |
| Delete | Available after completion/failure/stop | Deletes the platform run record only; analysis files on disk remain |
| Purge | "Purge" on a run row | Deletes analysis files on disk while keeping the record for comparison |

Module jobs also have their own Stop and Delete actions: running jobs show **Stop**; finished jobs can be viewed or deleted.

### 6.4 Concurrent runs and resource queueing

At the bottom of the Parameters panel, **Run settings -> Concurrent runs** sets 1–8 main runs (default 1, serial):

- This number is an **upper bound**, not a guarantee of simultaneous execution. The backend decides how many runs actually start from free memory, the total memory budget, CPU cores and each run's estimated data size (cell count, matrix size or panel).
- Runs that do not fit stay **Queued**, waiting strictly in submission order and starting automatically once resources free up. Raising the number never overcommits memory.
- Changes take effect within seconds without restarting; running jobs are unaffected.
- With concurrency above 1, internal computation threads of each job are capped automatically so parallel jobs do not all fight for the full CPU.
- On memory-limited machines keep the default 1; raise it only when memory is ample (see 3.5) and datasets are modest.

---

## 7. Analysis Parameters in Detail

The parameter panel is grouped by function. For a first run, keep the defaults and click **Confirm parameters**. Change a parameter only after understanding its effect; use Revise to compare results under different settings.

### 7.1 Run settings

- **Analysis goal** (describe composition / compare groups): recorded on the report cover only; it changes no computation or threshold. For real group comparison use the Between-sample difference (pseudobulk) module.
- **Run mode** (step by step / run through): whether to pause at checkpoints (see 6.2).
- **Random seed**: recorded in the report only and not used in computation; the same data and parameters always give the same result, and changing it only re-renders the report.
- **Concurrent runs**: concurrency ceiling and resource queueing — see 6.4.

### 7.2 Data reading

- **Strict coordinate check**: when on, a FOV with bad coordinates stops the run with a message; if you already know certain FOVs are dirty, turn it off to warn only.
- **Rows per read**: chunk size when reading the expression matrix; lower it when memory is tight, normally keep the default.

### 7.3 Quality control

| Parameter | Default | Description and advice |
|---|---|---|
| Threshold mode | Auto | Auto relaxes the depth threshold to the sample distribution when fixed cutoffs would leave no cells, and records the effective cutoffs in the QC chapter; Fixed applies the values below strictly and fails when nothing survives |
| Minimum counts | 100 | Cells with total counts below this are removed; larger panels usually need higher values. After selecting samples the page suggests a panel reference (about 50 for 1K, 100 for 6K, 200 for WTx); check the matching note in report Chapter 2 |
| Minimum genes | 20 | Cells detecting fewer genes than this are removed |
| Max negative-control share (%) | 5.0 | Cells with a higher share of negative-control probes are treated as high background and removed |
| Low-depth FOV threshold | 110 | Affects FOV-level charts only: FOVs with median counts below this are flagged as low depth; cells are not filtered by it |

> Sequencing depth can differ greatly between samples. Reports express cutoffs relative to the sample median (e.g. how many times the median) — do not copy numeric cutoffs from one sample to another.

### 7.4 Clustering and UMAP

- **Principal components**: number of PCs used for clustering, default 30; smaller is more stable, larger keeps more detail.
- **Highly variable genes**: applies to large panels such as 6K / whole-transcriptome (WTx) only; PCA uses the most variable genes, default 2000. 1K panels always use all genes. For WTx with tight memory lower it to 1000; 0 disables filtering (use only when explicitly needed).
- **Clustering resolution**: default 0.8; higher values give finer clusters and tend to split one cell type apart. It is one of the strongest influences on composition conclusions, and the stability assessment examines it separately.

### 7.5 Lineage annotation

- **Species**: default Auto (inferred from gene-name case); set manually if the automatic guess is wrong.
- **Minimum marker expression**: default 1.0; markers averaging below this in a cluster are treated as unusable.
- **Minimum markers per type**: default 2; types with fewer usable markers are not called, avoiding single-gene conclusions.
- **Minimum score margin**: default 0.25; if the top and runner-up scores differ by less than this, the cell is left unresolved instead of forced.
- **Margin sensitivity sweep**: default `0.15,0.20,0.25,0.30,0.35`; re-decides at each margin and reports lineage shares, flagging lineages that move more than 5 percentage points.
- **Single-subtype threshold (z)**: default 1.0; when only one subtype of a parent class is measurable on the panel, allows one-sided naming above this z score; raise for conservatism.
- **State marker threshold (z)**: default 0.5; affects state labels such as proliferation only, never lineage.
- **Random-control repeats**: default 2; scores random markers as a control to check annotation beats chance.
- **Neighbour smoothing (k)**: default 0 (off); with a positive value, the nearest k neighbours vote to adjust cell-level labels only, not cluster calls.
- **Majority share for smoothing**: default 0.6; if neighbours do not agree this strongly the original label stays.
- **Custom marker table**: leave empty, or give a `.json` or `.csv/.tsv` file path (columns celltype, gene), or inline `T_NK: CD3D,CD3E; Tumor: EPCAM,KRT8`. Custom types participate in calling and the report notes their source.
- **How to use the custom table**: Merge into built-in overrides same-named types; Use only the custom table suits unusual tissues or non-standard panels.
- **Expected lineages (human prior)**: comma-separated, e.g. `T_NK,B,Endothelial`; checks whether declared lineages are detected and distinguishes coarse clustering from panel/depth limitation when missing.

### 7.6 Reference transfer and cross-method adjudication

- **Enable reference transfer**: on by default; uses a published atlas to predict cluster types independently as a second line of evidence. Turning it off leaves marker evidence only.
- **Reference atlas**: default Auto matches by tissue and species; you can also specify an atlas (pan-cancer, human lung, mouse gut, etc.). A wrong species causes gene-name mismatch and the step is skipped.
- **Multi-model cross-check**: default Auto adds a same-organ-system secondary atlas for cross-checking; can be turned off.
- **When no atlas matches**: default skip reference transfer and use marker evidence only; alternatively fall back to a pan-tissue immune atlas (interpretable for immune lineages only; use with caution).
- **Adjudication method**: default Cross-check both (markers + reference); Markers only is suitable for samples without a matching atlas or non-human/non-mouse samples.
- **Strong-evidence threshold**: default 0.5; when marker margin exceeds this, a different reference call is treated as agreement rather than conflict.
- **Minimum score margin**: default 0.25; when both methods are weaker, the cluster is left unresolved.
- **Minimum reference confidence**: default 0.25; reference calls below this do not take part in adjudication.

### 7.7 Multi-sample integration

Integration turns on automatically when two or more samples are selected and can be disabled manually.

| Parameter | Default | Description |
|---|---|---|
| Method | Harmony | Also ComBat or PCA only (no batch correction); falls back to PCA with a note if Harmony is unavailable |
| Batch definition | Chip (chip_id) | Correct across chips; when all samples share one chip the system falls back to sample and says so |
| Post-integration resolution | 0.8 | Granularity of joint clustering |
| Principal components | 30 | PCs used for integration |
| Minimum counts before integration | 100 | Keep equal to the QC threshold so the same cell is counted consistently in QC and integration chapters |
| Highly variable genes | 2000 | Applies to large panels only, same rule as clustering |
| Cells per sample cap | 60000 | Prevents one large sample from dominating; 0 means no cap |

Complete species, tissue and chip information in the sample table before integrating. Cross-species integration is rejected; same-chip/different-tissue and fully confounded group-vs-batch designs are flagged and reported.

### 7.8 Stability grid

- **Enable stability check**: on by default; turning it off removes the variation evidence from the verdict.
- **Also run in integrated mode**: off by default; when on, evaluates the joint object after stratified subsampling per sample, so runtime grows with sample count.
- **Counts values / Resolution values**: when left blank, derived around the current working point (counts 0.5×, 1×, 1.3×; resolution 2/3×, 1×, 4/3×); or give comma-separated custom grids.
- **Principal component values**: default 30; multiple values are needed to assess variation along this axis.
- **Robust below / Unstable above**: default 5 / 15 percentage points; a lineage moving less than the former is robust, more than the latter is unstable and named in the report.
- The report splits stability into an **inference axis** (structural changes under resolution variation, which may downgrade the verdict) and a **QC axis** (proportion drift under threshold variation, disclosed without downgrading).

### 7.9 Spatial neighbourhood

- **Enable spatial neighbourhood**: on by default; computes enrichment, self-clustering and spatial autocorrelation from cell coordinates.
- **Candidate radii (µm)**: default `30,50,100`; the median (50 µm) is used as working radius. A single value is used as-is; 0 adapts to nearest-neighbour distance.
- **Minimum cells per FOV**: default 30; smaller FOVs are excluded from statistics to avoid spurious enrichment.
- **Permutations**: default 100; more gives steadier z scores at linear cost.
- In multi-sample runs each sample builds its own graph; no edges cross samples. If fewer than two lineages are comparable, the chapter is marked "insufficient for comparison" with an explanation.

### 7.10 Segmentation check

- **Mode**: default Use the provided segmentation; Check it runs area and morphology statistics on existing cells to flag over-segmentation or merging.
- **Minimum / Maximum area (µm²)**: default 50 / 1500, used for the small/large cell fractions.
- **Compare with provided segmentation**: adds a comparison column in check mode. To actually re-segment, use the MOSAIK re-segmentation extension module.

### 7.11 Parameter advice

| Goal | Adjust first | Note |
|---|---|---|
| Too few or too many cells retained | QC minimum counts / minimum genes | Check threshold matching and removal share in report Chapter 2 |
| One cluster mixes clearly different cells | Raise clustering resolution | Watch the stability chapter for fluctuation |
| Clusters too fragmented / over-split | Lower clustering resolution | Judge together with composition and stability |
| Too many unresolved cells | Read the annotation reason and panel resolution ceiling | Do not blindly relax thresholds; a larger panel or better markers is more reliable |
| Results differ greatly between samples | Compare each sample's median depth and re-evaluate cutoffs | Do not copy numeric cutoffs across samples |
| Batches separate in multi-sample runs | Check chip_id and integration settings | Ensure group and batch are not completely confounded |

---

## 8. Reading the Analysis Report

### 8.1 Report structure

The report is a single HTML file with embedded figures, openable offline. Chapters are generated according to what actually ran, up to about 15 chapters:

1. **Overview**: overall verdict, key numbers and summary.
2. **Data intake and QC**: input completeness, FOV and depth QC, comparison of cutoffs with published references.
3. **Embedding and Leiden clustering**: UMAP, cluster stability and cluster summary.
4. **Cell-type annotation**: composition, unresolved share and reasons, annotation threshold sensitivity.
5. **Reference transfer and adjudication**: atlas match, agreement/conflict and final labels.
6. **Multi-sample integration** (if enabled): before/after comparison and distribution by batch and sample.
7. **Spatial neighbourhood analysis**: who neighbours whom, enrichment and spatial niches.
8. **Spatially aware differential expression** (if module results exist): interface vs interior expression differences.
9. **Between-sample comparison** (if module results exist): pseudobulk group comparison.
10. **Cell segmentation quality** (if re-segmentation results exist): comparison with provided segmentation.
11. **Parameter stability**: structural flip events and proportion shifts under varied thresholds and resolution.
12. **Diagnosis and quality verdict**: per-gate results, reasons and suggestions.
13. **Main software versions / Main parameters**: for reproducibility and citation.
14. **Result files**: purpose of each file in the download package.

If a chapter's result was produced by a module run after the mainline rather than by the run itself, the chapter title carries an "added later" tag. To cite that result formally, include the module in the analysis and rerun so parameters and results align.

### 8.2 Quality gates at a glance

| Gate / message | What it means | Suggested action |
|---|---|---|
| Insufficient sample coverage | Cells/FOVs do not fully match metadata; possible missing cells or mixed samples | Check metadata, coordinates and FOV index |
| Coordinate problem | Local and global coordinates disagree, or duplicates/missing | Verify export settings; if needed disable strict coordinate check and record why |
| Count/depth anomaly | Many low-count cells or strong FOV depth variation | Check threshold matching in Chapter 2 and reassess data quality |
| High negative control | Background signal share exceeds threshold | Check staining/imaging background; consider stricter negative-control cutoff |
| MIXED_LINEAGE | One cluster strongly expresses markers of two lineages (often coarse resolution or doublets) | Raise clustering resolution or review the cluster manually |
| ADJUDICATION_CONFLICT | Marker and reference atlas disagree | Check panel coverage, atlas match and resolution; do not cite conflicting clusters directly |
| EXPECTED_LINEAGE | A declared expected lineage was not detected | Distinguish coarse clustering from panel/depth limitation and act accordingly |
| LOW_DEPTH_OVERRIDE | Strong marker evidence overrode reference transfer in a low-depth cluster | Raise min_counts or resolution, or review the cluster |
| Area consistency anomaly | Cell area distribution deviates strongly from reference | Check segmentation; run segmentation check or re-segmentation if needed |
| DESIGN_CONFOUNDING | Groups coincide completely with batch/sample | Add independent samples per group and rerun; avoid between-group claims |
| Insufficient stability | Structural flips in main lineages or ordering under resolution/threshold changes | Cite composition cautiously with the event table |
| Marker ambiguity | Marker signals weak or two lineage signatures close | Judge with panel coverage and manual review |

Common report wording:

- **"Panel vs threshold match"**: how the current QC cutoff compares with the sample's own median counts and public reference ranges.
- **"Resolution ceiling: 3/10 subtypes distinguishable"**: the panel can only distinguish 3 of 10 subtypes; the rest are not covered by the data, not missed by the algorithm.
- **"Reasons for unresolved cells"**: whether unresolved comes from insufficient panel expression, close scores or mixed lineage; do not force labels by relaxing thresholds.
- **"Annotation threshold sensitivity"**: composition changes when the margin changes; lineages moving more than 5 percentage points should not be cited as stable conclusions.
- **"Sample-size lower bound"**: with too few samples, between-group differences cannot pass multiple testing; use the suggested samples-per-group for design planning.

### 8.3 Citing results properly

- Cite only what the verdict allows; for WITH_CAVEATS also state the caveats; do not cite NOT_REPORTABLE results as conclusions.
- Record the run ID, software version, analysis parameters and report language; keep the original HTML report or result package for external submission.
- When citing MxScope, state the name and version (1.0.0), and cite third-party tools as listed in `THIRD-PARTY.md`.

---

## 9. Extension Analysis Modules

Extension analyses run on existing mainline results and **do not create a new run revision**. Each execution keeps its own parameters and outputs, can be rerun with different settings, appears in the corresponding report chapter (tagged "added later" when outside the mainline), and can be downloaded from Runs & results → Result files.

### 9.1 Module list

| Module | Question it answers | Prerequisites and notes |
|---|---|---|
| FOV stitching check | Whether FOV local coordinates differ from global only by a translation, whether spacing is uniform, and whether empty or outlier FOVs exist | Uses raw coordinates; no mainline needed |
| Low-depth FOV diagnosis | Which FOVs have globally low sequencing depth; distinguishes whole-FOV vs few-cell problems | Raw data only; supports selecting specific FOVs |
| Single-FOV detail | Cell count, depth distribution, low-depth share, background and area for one FOV, and its rank among all FOVs | Raw data only; empty FOV picks the highest low-depth FOVs automatically |
| Segmentation visualization | Overlay of segmentation contours on the raw image, random colouring and zoom-ins of suspicious cells | Needs raw microscopy images; choose an image folder in Image source |
| Gene expression distribution | Expression of selected genes on UMAP and space, plus mean expression and positive rate per lineage | Needs a completed run |
| Cell communication (ligand-receptor) | Which lineage pairs may communicate through ligand-receptor pairs and how strong the signal is | Needs a completed run; built-in common pairs, with direction and family charts |
| Annotation threshold calibration | Whether annotation expression and discrimination thresholds are effective on this sample and how many types they can call | Needs a completed run; fast |
| Technical quality profile | Sensitivity, specificity, dynamic range, complexity and segmentation-related technical metrics against public reference intervals | Needs a completed run |
| Spatially variable genes | Which genes show clear spatial organisation in the tissue | Needs a completed run; output ranking can feed Gene expression distribution |
| Spatial niche partitioning | How many microenvironments the tissue contains, which cells form each and where they sit | Needs a completed run |
| Differential expression (marker evidence + interface) | Cluster signature genes per cell type, and expression differences between interface and interior cells of the same type | Needs a completed run; one set supports annotation, the other analyses location effects |
| MOSAIK re-segmentation | Re-segments cells from raw morphology images and compares cell by cell with the provided segmentation | Needs raw images and optionally Cellpose; falls back to CPU segmentation and says so |
| Between-sample comparison (pseudobulk) | Expression differences of the same cell type between experimental groups | Needs at least two samples with different groups; uses each sample's latest mainline run and treats samples as replicates |
| Pathway enrichment (ORA) | Which functional pathways a differential gene list enriches | Reads between-sample results or a manual gene list; background is limited to genes detected on the panel |

### 9.2 Usage advice

- Read the mainline report first, then run only modules that answer your question; avoid running everything at once.
- If an image-dependent module reports no images, check that Image source points to a folder containing tif/image files.
- Between-sample comparison and enrichment are sensitive to design: groups come from the sample table's Condition column. With one sample per group the software explicitly warns that significant testing is not possible rather than producing misleading significance.
- Module runs can be filtered by run or module in the execution history; running jobs can be stopped; finished jobs can be viewed or deleted.

---

## 10. Spatial Protein Analysis

### 10.1 Data preparation

A protein export usually contains a protein expression table (name contains `proteinExpr`) and cell metadata, covering a targeted antibody panel (commonly 64-plex). On the **Spatial protein** page:

1. Enter the folder holding protein data and click **Scan folder** to list all protein exports under it; if the folder itself is one export, click **Use this folder**.
2. Click the target export in the candidate list (or its Use button).
3. Review parameters and submit.

Protein jobs do not need registration in the RNA sample table; their results are stored separately.

### 10.2 Parameters

| Parameter | Default | Description |
|---|---|---|
| Isotype reference percentile | 90 | Background defined as isotype control intensity (Ms IgG1 / Rb IgG) at this percentile; an antibody's p95 bright tail must reach 1.5× background to count as detected |
| Max cells | 30000 | Cap on cells analysed; 0 means all cells |
| Normalisation | arcsinh (recommended) | Per-antibody p95 scaling; CLR also available. With 2–3 orders of magnitude between antibodies, arcsinh avoids weak signals being swamped |
| Resolution | 1.0 | Higher gives finer clusters |
| PCA components | 20 | Protein dimensionality is low; 20 is usually sufficient |
| Min z score | 0.3 | Signature scores below this do not receive a type name |
| Min margin | 0.15 | Top-1 vs top-2 gap below this leaves the cluster unresolved |
| Min absolute score | 0.2 | Lowest score in normalised units, filtering clusters that are low everywhere |
| Seed | 0 | Random seed for clustering and embedding; keeps reruns consistent |

### 10.3 Analyses and outputs

Main analyses:

- **QC**: cell count, FOV count, antibody count, strong/marginal/undetected antibody counts and distributions to judge staining and background quality.
- **Cluster phenotyping**: embeds and clusters single-cell protein expression, then assigns cell-type labels by signature scoring (unresolved when thresholds are not met).

Extension analyses (use as needed): segmentation QC, phenotype co-occurrence, spatial niche, antibody stability, cell-state scoring, lineage × antibody, FOV phenotyping, and comparison between jobs.

The result page provides key metric cards, charts, tables and a ZIP package. If parameters need adjustment, resubmit or load parameters from a previous job and rerun.

---

## 11. RNA × Protein Joint Analysis

### 11.1 Prerequisites

Joint analysis reads existing results and reruns neither RNA nor protein pipelines:

- an **RNA run containing an expression matrix** (completed at least through clustering; demo tasks with only reports and figures cannot be used to create new joint analyses);
- a completed protein job (with phenotyping results);
- or an RNA flat export folder in place of an RNA run.

On the **RNA × protein** page, select an RNA run and a protein job (or folder). A preview shows matched cells and coverage and reports the feasible mode.

### 11.2 Two modes

| Mode | Criterion | Can do | Cannot do |
|---|---|---|---|
| Paired | Cell IDs correspond between the two datasets (same segmentation) and match sufficiently | Per-cell correlation, phenotype confusion matrix, marker vs antibody detection comparison | — |
| Approximate | Different cells, or insufficient matching | Composition and distribution-level comparison only | No per-cell correspondence claims, avoiding spurious correlation |
| Incompatible | No cells match at all | No result; reason shown | — |

The software selects the mode from alignment; it will not force a joint result when incompatible.

### 11.3 Operation and results

1. Select an RNA run or RNA folder, and a protein job.
2. Review matched cells and coverage in the preview, then click **Run joint analysis** and confirm.
3. On completion, paired mode shows concordance, confusion matrix, co-expression and detection comparisons; approximate mode shows composition comparison.
4. Click **Download ZIP** for the package of figures and tables.

**Interpretation note**: RNA and protein use different label systems; agreements and disagreements should be read in light of antibody targets, panel coverage and segmentation differences. Approximate mode is for composition-level reference only and must not be read as single-cell correspondence.

---

## 12. Agent Chat

The **Agent chat** page offers natural-language interaction for quick queries and parameter requests:

- **Ask about results and metrics**: e.g. "What is this run's overall verdict?", "What are the cell-type proportions?", "Which gates failed?", "Sort the differential table by logFC".
- **Query tables and plot**: filter, sort, group or summarise result tables and redraw charts; outputs are saved in the workspace.
- **Propose parameter changes**: describe what you want to change; the agent produces a parameter patch proposal. It takes effect only after you confirm, creating a new run revision while old results remain.
- **Protein and joint Q&A**: ask about protein job summaries, phenotype composition or joint concordance.

**Boundaries**

- The agent never modifies raw data and never executes arbitrary code; it reads existing results and workspace tables only, and parameter changes follow the normal confirmation and run flow.
- Numbers in answers should be traceable to result files or figures; review important conclusions manually.
- Without an external model configured, chat uses local rules and offline Q&A. When an external model is configured, conversation content is sent to that provider; do not enter sensitive personal data.

---

## 13. Result Files, Downloads and Archiving

### 13.1 Online viewing

**Runs & results** gathers run status and stage progress, verdict summary, key figures (QC, UMAP, composition, spatial maps), diagnosis reasons and the result-file list. Click **Results** for the detailed page; module results open from their cards or execution history.

### 13.2 Downloads

- **Report**: one HTML file with embedded images, openable offline, printable or shareable by email.
- **Download package (ZIP)**: report, figures and result tables (QC statistics, cell composition, differential results, stability summaries, etc.). It contains public report products only — not raw expression matrices or internal configuration files.
- **Protein / joint analyses**: likewise offer figures, tables and a full ZIP package.

### 13.3 Archiving and backup

By default results are written under `platform/runs` (RNA), `platform/runs_protein` (protein) and `platform/runs_joint` (joint); the task database is `platform/runs/platform.db` (on shared volumes the administrator moves it to local disk). Back up these folders before:

- upgrading, reinstalling or uninstalling;
- cleaning disk space;
- long-term archiving (download both report and result ZIP).

---

## 14. Trial, Licensing and Support

### 14.1 Trial and activation

The official installer includes a 30-day trial with full functionality. After expiry the top-bar license status prompts for activation; existing results remain viewable and exportable, but new analyses cannot be submitted.

Activation is done in the page:

1. Click the license status at top right to open the license dialog;
2. Check organisation and version, copy the request information and send it to the licensor;
3. Paste or upload the issued license file (`license.json`) in the same dialog and click Activate.

Licenses can bind to a specific machine or be issued as institutional licenses for an agreed number of seats. Activation is offline and needs no internet connection.

### 14.2 License notes

- MxScope is released under GPL-3.0-or-later; you may use, modify and redistribute it under the terms of that license (redistribution must comply with GPL obligations).
- Optional commercial licenses and services (closed-source integration, SLA, deployment training, customisation) are also available; see `LICENSE-COMMERCIAL` and `NOTICE`.
- Third-party components follow their own licenses (`THIRD-PARTY.md`); demo data sources and attribution are in `DATA-SOURCES.md`.

### 14.3 Technical support

If the Quick Start Guide section 8 and Chapter 15 here do not resolve the issue, contact the platform administrator or licensor with:

- the run ID and a problem description (visible on Runs & results);
- screenshots or the relevant report page;
- for failed runs, logs from `platform\runs\logs\` around the same time.

Phone: +86-010-62772736 / +86-010-62783170

Email: yanlizhang12@mail.tsinghua.edu.cn

---

## 15. Quick Troubleshooting

| Symptom | Likely cause and action |
|---|---|
| Page does not open | Confirm MxScope is running (tray icon present); check `http://127.0.0.1:8765/`; for server deployment confirm address and port |
| No samples found by scan | Check the folder for expression matrix and metadata; missing position file disables some spatial functions; confirm the path is accessible in the current deployment mode |
| Multi-sample folder not split | Check that `FOVindexing.csv` has sample columns; otherwise prepare a mapping (5.4), tick the folder and use Import metadata |
| Original folder cannot be ticked after splitting | It contains multiple samples and is locked as a container; tick the child samples instead |
| ZIP upload unavailable in server-execution mode | Put data on the server and scan the server folder instead |
| Run stays queued | Concurrency slots or memory are occupied; it starts automatically once earlier runs finish |
| Need to stop a run | Click Stop on the active run in Runs & results and confirm; partial outputs are kept |
| Run failed | Open run details for the reason (often missing files/path or unreasonable parameters); fix and revise/resubmit |
| Report says not reportable / with caveats | Not an operating error: data or design did not meet some quality gates; follow the stated reasons and rerun |
| Many unresolved cells | Usually panel coverage or expression limits; read the annotation reasons and resolution ceiling, do not relax thresholds blindly |
| Segmentation visualization / re-segmentation finds no images | Choose or paste the image folder in Image source; `data/image_demo` is available in demo data |
| Raising concurrent runs gives no speedup | The system caps actual concurrency by memory and CPU; queueing is expected protection |
| Everyone sees the same runs | A shared instance shares runs and samples; use separate instances or local-interface + server-execution for isolation |
| License status turned red | Trial expired; click the license status to request and activate a license file; existing results remain available |
| Want a report in another language | Switch the interface to EN and open the report again to render English; new runs follow the interface language at submission |

---

## Appendix A: Glossary

| Term | Meaning |
|---|---|
| FOV | Field of view, one imaging region in spatial imaging |
| panel | Targeted gene/protein assay panel, commonly 1K, 6K or WTx (whole transcriptome) |
| counts | Total transcript counts detected in a cell |
| marker | Characteristic gene used to identify a cell type |
| Reference transfer | Independent prediction of cell types using a published reference atlas |
| Two-method adjudication | Final type determination combining marker annotation and reference transfer evidence |
| Unresolved | Result kept open when evidence is insufficient or conflicting, rather than forced |
| Stability | Whether main conclusions hold under varied thresholds or clustering resolution |
| Quality gate | Check determining whether data are usable for a report; failures come with reasons and advice |
| pseudobulk | Summing expression of the same cell type within each sample and comparing at the sample level |
| Revision | A new version under the same run name, reusing unaffected upstream results |
| Added later | A chapter's result comes from a module run after the mainline completed |

## Appendix B: Frequently Used Defaults

| Category | Parameter | Default |
|---|---|---|
| QC | Threshold mode / min counts / min genes / negative-control cap | Auto / 100 / 20 / 5% |
| Clustering | Principal components / highly variable genes / resolution | 30 / 2000 / 0.8 |
| Annotation | Min marker expression / min markers / min margin | 1.0 / 2 / 0.25 |
| Reference transfer | Enabled / atlas / multi-model cross-check | On / Auto / Auto |
| Adjudication | Method / strong margin / min margin / min confidence | Both / 0.5 / 0.25 / 0.25 |
| Integration | Method / batch key / resolution / cells per sample cap | Harmony / chip / 0.8 / 60000 |
| Stability | Enabled / run in integrated mode / robust and unstable thresholds | On / Off / 5 and 15 percentage points |
| Spatial neighbourhood | Enabled / radii / min cells per FOV / permutations | On / 30,50,100 µm / 30 / 100 |
| Protein | Isotype percentile / max cells / normalisation / resolution | 90 / 30000 / arcsinh / 1.0 |
| Run settings | Concurrent runs | 1 (serial) |

---

*This manual corresponds to MxScope Intelligent Analysis Platform V1.0 (build 1.0.0). Interface and features may change with future versions; refer to the release notes for the installed version.*

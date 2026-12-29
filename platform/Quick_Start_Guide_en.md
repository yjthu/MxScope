# MxScope Quick Start Guide

For first-time users: no programming or analysis experience is needed. Follow the steps below and you will have a report.

> Screenshots in this guide show the English interface. The Chinese interface has the same layout: click the Chinese button at the top right to switch.

---

## 1. What does MxScope do?

It turns an exported microscopy data folder into a **complete, figure-rich analysis report**.

You only need to do three things:

1. Put the data folder on your computer;
2. Click a few buttons in the web page;
3. Wait for the run to finish, then download the report.

The dozen-plus computational steps in between (quality control, clustering, cell typing, spatial analysis, diagnostics, ...) are carried out automatically.

---

## 2. Three things you do not need before starting

| What you might expect | Reality |
|---|---|
| Installing a long list of software | Not needed. After installation, double-click the **MxScope** shortcut on the desktop |
| Using the command line | Not needed. Everything is done with buttons in the browser |
| Reading specialised charts | Not needed. The report carries conclusions and plain-language notes |

---

## 3. Opening the software

1. Double-click the **MxScope** shortcut on the desktop or in the Start menu: the service starts silently in the background, without a black console window (the first start usually takes a few seconds).
2. Your browser opens the workbench automatically; if it does not, open `http://127.0.0.1:8765/` manually.
3. To quit, right-click the **MxScope icon** in the notification area (system tray) and choose **Exit MxScope** (or use Start menu > **Stop MxScope**).

> **Closing the browser tab does not stop the background service.** Click the tray icon or the shortcut again to reopen the page.
> If the page does not open, first check whether the tray icon is still there. To watch live logs while troubleshooting, run `Start_MxScope.bat` in the installation folder; logs are written to `platform\runs\logs\`.
>
> **Installation types:** choose **Full local analysis edition** to submit and run new analyses; **Demo edition** is read-only and only browses the bundled demo results (five demo runs, protein jobs and one same-slide joint analysis). A DEMO banner is shown at the top of the page.

**Deployment type and access address (check which one you use)**

| Deployment | Browser address | Where the data is scanned / uploaded |
|---|---|---|
| Local installation (described above) | `http://127.0.0.1:8765/` | Local disk or mounted drive: scan local folders, ZIP uploads stay on this computer |
| Platform installed on a server, opened from your local browser | `http://<server-ip>:8765/` (login / HTTPS may be added by your administrator) | The server: you scan server folders and ZIP uploads are transferred to the server data folder |
| Platform locally, analysis on the server (`remote_mode`) | `http://127.0.0.1:8765/` | The server: type **server paths** when scanning; ZIP upload is disabled; metadata and FOV mapping CSVs can still be imported on the local page |

> If unsure, ask your administrator which machine hosts the page and where the data lives. Do not type local paths into a server-hosted page; in "local page + server analysis" mode, put the data on the server and scan it there instead of uploading a ZIP.
**When several people share one server, whose tasks do they see?**

Everyone opening the same server address (same instance) shares **one** task list, sample table and report workspace: all runs are visible to all, and anyone can stop, delete, revise or edit samples. There are no per-user accounts or permissions (COSMX_BASIC_AUTH is only one shared password for the whole site). If each person must see only their own tasks, ask your administrator to deploy one instance/container per person (separate port and task directories), or use the "local platform + server analysis" mode (task lists stay on each local machine; keep run names distinct on a shared server output directory).

**Recommended computer configuration (the standard pipeline needs no GPU)**

| Usage | CPU | RAM | Free disk |
|---|---|---|---|
| Demo / read-only browsing | 2 cores | 4 GB | 5 GB |
| Local single user, small data (1K panel, <=100k cells) | 4-8 cores | 16 GB (8 GB minimum) | 100 GB |
| Local single user, 6K / WTx full (150k-190k cells, up to ~19k genes) | 8-16 cores | 64 GB (32 GB minimum) | 200-500 GB |
| Shared server, several users | 16-32 cores | 128 GB (two large jobs at once; 256 GB for four) | 2 TB+ SSD |

- RAM: MxScope caps oversized jobs by available memory (8 GB holds roughly 50k cells for a 6K panel). Actual concurrency is also capped by free memory, a 75% total-memory budget and CPU cores (estimated from cell counts, exprMat size or a conservative panel default); runs that do not fit stay queued. Reserve memory from the table before running full 6K/WTx data.
- Disk: the program needs ~1-2 GB; results are typically 5-20 GB per sample, more for large panels with stability grids or extra modules; large ZIP uploads also need temporary space.
- GPU: only optional acceleration for Cellpose-SAM re-segmentation; without a GPU it falls back to watershed segmentation (works on CPU, slower). All other analyses use CPU.
- OS/software: Linux server recommended (Ubuntu 22.04+ etc.) with Python 3.12 (3.10+); Windows 10/11 for the local edition; a current Chrome or Edge browser.

![Figure 1 The workbench: navigation on the left, language switch and license status at the top right](images/ui_overview_en.png)

---

## 4. Getting around (left menu)

| Menu | What it is for, in one sentence |
|---|---|
| **Data & Samples** | Register "which data do I want to analyse" |
| **Parameters** | QC, clustering, annotation and integration settings; click **Confirm parameters** after any change |
| **Submit** | Name the run, tick samples, submit |
| **Runs & Results** | Watch progress, view figures, download results and reports |
| **Extended Analysis** | Optional add-on analyses on top of the main result |
| **Spatial protein** | Analyse protein antibody data |
| **RNA x protein** | Compare the two data types side by side |
| **Agent Chat** | Adjust the analysis or ask about results by typing |

At the top right are two small controls: the language buttons (**EN** for English) and the **license status** (green = active, amber = trial).

---

## 5. Your first report in 5 steps

### Step 1: put the data on the computer

One folder per sample, containing the files exported by the platform (file names do not need changing; MxScope recognises them):

```
my_data/
  sample_A/
    expression matrix   (file name starts with exprMat)
    cell metadata       (starts with metadata)
    FOV positions       (starts with fov_positions)  -> optional
    FOVindexing.csv     (FOV to sample mapping)       -> needed for multi-sample folders
```

The folder can be anywhere (local disk, USB drive, network share; a server path for a server deployment); you simply point to it during the scan.

**What if one folder contains several samples?**

- If the folder has `FOVindexing.csv` (columns such as `FOV, Sample position, FFPE ID, Genotype`, or simply `FOV, sample_id`) that resolves at least two sample sources, scanning/uploading splits it into separate child samples (named after the mapping's sample names when available, otherwise `<folder>__<sample key>`). FOVs with no labelled source are grouped into `<folder>__unassigned`. The original row stays but cannot be ticked; tick the child samples instead.
- If there is no `FOVindexing.csv`, or it has no sample information: tick **only that folder** in the Data & Samples table, then use the **Import metadata** button to upload a mapping CSV (at least `FOV,sample_id` columns), e.g. rows `1,S1`, `2,S1`, `3,S2`.
- The same **Import metadata** button also imports a sample metadata sheet (`sample_id,tissue,organism,genotype,condition`, no `FOV` column). MxScope recognises the CSV type automatically: a CSV with a `FOV` column plus a sample column is treated as a **FOV mapping**; anything else as a **sample metadata sheet**. Import them separately in any order. A mapping needs exactly one target folder ticked, or a `dataset_id` column in the CSV naming that folder.

### Step 2: register the samples

Open **Data & Samples**, enter the path of the data folder and click **Scan folder**.

MxScope lists every sample folder underneath and automatically registers those that can be analysed. A folder that does not appear is missing a required file: add the file and scan again.

### Step 3: set up and submit the run

The workbench is laid out in the order **Data & Samples -> Parameters -> Submit**; the left menu jumps to the matching section:

1. In **Data & Samples**, tick the samples registered in step 2;
2. In **Parameters**, review the defaults; after any change, click **Confirm parameters**;
3. In **Submit**, give the run a name (anything, e.g. `patient01`; letters, digits and underscore only);
4. Click **Submit analysis**.

> At the bottom of the Parameters panel, **Run settings -> Concurrent runs** sets how many tasks may run in parallel (1–8; default 1, serial). A change reaches the background worker within seconds and needs no restart. This value is an **upper bound**: the worker also looks at free memory, data size (cell count / exprMat size / panel) and CPU cores before actually starting a run; anything that does not fit stays **Queued** in submission order instead of overloading memory. While a task is running, its button in Runs & Results becomes **Stop**; confirm to terminate it (already written intermediate files are kept), and it returns to **Delete** once finished or stopped.
>
> Report language follows the interface language (the language switch at the top right): switch to EN before submitting to get an English report. For a run that has already finished, switch the interface to EN and open the report; the English edition is rendered on the spot.
>
> Spatial analysis (spatial neighbourhood) is on by default; you do not need to look for a switch. It answers "who sits next to whom" and takes only seconds even for tens of thousands of cells. When several samples are selected, each sample is analysed separately and edges are never drawn across samples.
>
> **Parameter stability** is also on by default and adds a few minutes (the same sample is re-clustered at several resolutions and QC thresholds to see whether conclusions hold). Two things are checked: changing resolution may flip a major lineage or the order of lineages; only such a structural flip downgrades the verdict, and the report names the lineage. Changing the QC threshold only shows how far proportions drift; it is disclosed, not used to downgrade. To look at results sooner, turn it off on the Parameters page and run it later.

### Step 4: wait and confirm once or twice

Progress is shown on **Runs & Results**.

**Important:** the run pauses once or twice and the status reads **Pending confirmation**. This is not an error: MxScope is showing you intermediate results.

1. Open the confirmation panel and check the QC and embedding plots for anything unusual;
2. If all looks fine, click **Confirm and continue**;
3. If the data itself looks wrong, stop the run, fix the data and submit again.

A single sample usually takes from a few minutes to about a quarter of an hour, depending on the number of cells.

![Figure 2 The Runs & Results page: progress and stages on top, key result figures below](images/ui_runs_en.png)

### Step 5: download the report

When the status becomes **Completed**:

- **View results** shows the figures and tables online;
- **Download report** gives a single HTML file: double-click it to open in any browser, ready to e-mail to colleagues;
- **Download all as ZIP** packs the whole result set (reports, figures and result tables; the raw expression matrix and configuration/index JSON files are not included).

---

## 6. How to read the report (three places are enough)

1. **Verdict** (at the top): says whether this data "can be reported" or "is not recommended for reporting". When it is not recommended, the reason is given (for example, background signal too high) together with what to fix in the data;
2. **Cell composition chart**: how much each cell type accounts for;
3. **Spatial map**: how cells are arranged on the tissue section.

Every figure has explanatory text underneath; just follow it.

![Figure 3 QC and diagnostic charts on the result page, each with a caption](images/ui_results_en.png)

### What these sentences in the report mean

The report states how far its claims can go. The following sentences are the ones most often misread; check them against this table:

| In the report | What it really means | What to do |
|---|---|---|
| "Whether the panel and thresholds match ... about 1.9x the median" | MxScope compared your QC threshold with the count level of this dataset | If the conclusion says "comparable to 1K practice" or "within the official reference", no action is needed; if it says "too loose / too strict", consider changing the threshold and rerunning |
| "This ratio is computed from the current distribution; recompute for a new sample" | Do not copy this threshold to the next sample | With the same kit, median counts can differ several-fold between samples; compare ratios, do not copy numbers |
| "Resolution ceiling of this panel: 3/10 subtypes resolvable" | Only 3 of the 10 subtype marker sets are on the panel; the other 7 are absent from the data, not missed by the software | Do not attribute "epithelial dominates" to the algorithm; finer typing needs a larger panel |
| "Annotation threshold sensitivity" table | How proportions change when the calling threshold is tightened or loosened | For types flagged as changing by more than 5 percentage points, the share is "what the current threshold calls", not a biological conclusion |
| "Why unassigned: even the top score is below 0.5" | These cells are neither mixed nor mislabelled; the panel provides too little discriminative information | A larger panel or more markers is needed; loosening the threshold only writes wrong labels into the report |
| "Only 1 lineage comparable" / "insufficient to compare" | Too few types were resolved to judge heterotypic adjacency | Fix typing first; do not cite this chapter's spatial conclusions |
| "Post-hoc rerun" next to a chapter title | The chapter was not produced by this run but by a separate module run later | To cite it, reopen the module and rerun so that parameters and results align |
| "MIXED_LINEAGE: ... two lineages mixed" | Markers of two lineages are both strong and nearly tied in one cluster (common at low resolution or with doublets) | Raise `cluster.resolution` and rerun as suggested, or review the cluster manually |
| "ADJUDICATION_CONFLICT: ... the two methods disagree" | Marker rules and reference transfer assign different lineages; the final label keeps the marker call by rule | Do not cite directly; check resolution, panel coverage and atlas match |
| "EXPECTED_LINEAGE: ... an expected lineage was not confirmed" | A lineage you declared as expected is missing: either diluted by resolution or limited by panel/depth | Raise resolution in the first case; use a larger panel or manual review in the second |
| "LOW_DEPTH_OVERRIDE" | Strong marker evidence in a low-depth cluster overrides reference transfer (low-depth scores are sensitive to ambient RNA) | Raise `min_counts` or resolution and rerun, or review the cluster manually |
| "DESIGN_CONFOUNDING: ... fully confounded" | Group and batch/sample coincide completely (e.g. one sample per group) | Group differences cannot be separated from batch; add independent samples per group (3 or more recommended) and rerun |
| "Sample-size floor: smallest possible q = ..." | With so few samples no gene can pass 0.05 after BH correction; "zero significant" does not mean "no difference" | Add samples as suggested; for now read only the direction of logFC |
| "Design check (group vs batch)" in multi-sample reports | Whether group is separable from batch; fully confounded cases are flagged in red | Add independent samples when confounded; group comparisons are valid only when separable |

---

## 7. Quick reference

| I want to ... | Where |
|---|---|
| Switch to English / Chinese interface | Top-right language buttons (**EN** for English) |
| Data was not recognised | Check that the three file types are present, then **Scan folder** again |
| Rerun with changed parameters | **Runs & Results** > **Revise** on that run; or ask in **Agent Chat** what to change |
| Look at a previous revision | **Runs & Results** > **Show revision history**, then click **Report** on the old row |
| Analyse several samples together | Tick several samples and enable **Integration** when submitting: QC per sample first, then batch correction and joint clustering; annotation and report use the integrated result |
| See who is next to whom | Report chapter "Spatial neighbourhood analysis" (on by default); with several samples each is analysed separately, no edges between samples, and per-sample edge counts are listed |
| Judge whether the threshold is appropriate | Report chapter 2, "Whether the panel and thresholds match": gives fold changes and public references, followed by a paragraph comparing the CosMx tutorial's tier thresholds and the observed removal share |
| Judge whether conclusions are stable | Report "Annotation threshold sensitivity" + "Parameter stability": the former varies the calling threshold; the latter varies resolution and QC threshold ("structural flips" downgrade; proportion drift is disclosed only) |
| Have both Chinese and English reports | Report language follows the interface language: one run can render either edition with identical chapters, figures and numbers |
| Analyse protein antibody data | **Spatial protein** page; same as RNA: choose a folder -> submit -> wait |
| Look at RNA and protein together | **RNA x protein** page: the Demo edition shows the bundled real pair automatically; the Full edition needs one finished RNA job and one protein job, then create a joint analysis |
| Ask "what does this result mean" | **Agent Chat**: type a question, e.g. "which cell types are most abundant?" |
| Find a figure or table | **Runs & Results** > **Result files**, grouped by stage; single file or ZIP (reports, figures and result tables only) |
| See segmentation on the original image | **Extended Analysis** > segmentation visualisation; choose an image folder under **Image source**, or click **Browse**, or paste any image folder path |
| No original images at hand | Use the bundled `data/image_demo` folder (it appears under **Image source** after scanning) |
| Stop a running task | Click **Stop** on its row in Runs & Results and confirm (only shown while running; **Delete** returns afterwards) |
| One folder has several samples | Put `FOVindexing.csv` in the folder and rescan (automatic split); without an index, tick that folder and use **Import metadata** to upload a `FOV,sample_id` mapping CSV |
| Run several tasks at once | Bottom of the Parameters panel -> **Run settings -> Concurrent runs** (1–8) |
| Check which address to open | See "Deployment type and access address" in section 3: local install / server-hosted page / local page + server analysis use different data paths |

---

## 8. Frequently asked questions

**Q: The page does not open.**
Check that the MxScope tray icon is still present (the service runs in the background) and that the address is `http://127.0.0.1:8765/`. If that does not help, choose Exit MxScope in the tray menu and open the shortcut again. To inspect logs, run `Start_MxScope.bat`.

**Q: Nothing happens after submitting.**
The run is queued or computing, which is normal. Refresh **Runs & Results** to see progress; if the status is **Failed**, read the reason on that line. It is usually a data file problem.

**Q: My sample does not appear in the scan result.**
A file is missing from the folder. Compare with the list in step 1 (expression matrix and cell metadata are required).

**Q: Segmentation visualisation and MOSAIK resegmentation say "no images".**
After choosing a folder, the input line immediately shows either "N images found" or "no tif in folder"; you do not need to submit to find out. Both modules need the original microscopy images (tif), and many export packages keep images at a different level from the csv files. Any of three options works: (1) choose a folder containing images from the **Image source** dropdown (sibling folders of the current sample are listed too); (2) click **Browse** and pick a folder; (3) paste the absolute path of an image folder into **Image source**. The demo data includes an image folder, `image_demo`, which you can pick to try the module.

**Q: The license status at the top right turned red.**
The 30-day trial has ended. Click it, copy the request text to the administrator as shown on the page, and activate the license file you receive. Existing results are not affected.

**Q: The run is slow.**
More cells take longer, which is normal. For multi-sample tasks, run the samples one at a time.

**Q: The report says "not recommended for reporting". Did I do something wrong?**
No. The data itself does not meet the reporting standard (MxScope names the gate that failed). Improve the data quality as suggested and submit again.

**Q: Half of the cells are "Unassigned". Did the analysis fail?**
No. Unassigned means MxScope leaves the label empty rather than guessing. The reason is written in the annotation chapter: usually the panel does not cover enough markers (compare with the "resolution ceiling" in chapter 2); occasionally two cell types have very similar expression. Do not loosen the threshold just to "type everything", because that writes wrong labels into the report. Use a larger panel or add markers instead.

**Q: The report says the threshold is below the official reference (counts greater than 256). Should I change it?**
This means a large panel (e.g. WTx) is being run with the customary 1K threshold. Raise `min_counts` to about 256 and rerun as suggested; when the report says "too loose", the same upward adjustment applies.

**Q: Can I reuse the previous parameter set on a new sample?**
Do not copy thresholds. With the same kit, median counts can differ several-fold between samples. The report gives a ratio (threshold as a multiple of this sample's median), not a recommended number: check the ratio, do not copy the number.

**Q: The RNA x protein page says none of the existing jobs has an expression matrix (h5ad).**
This is expected: the bundled demo snapshot keeps result artifacts only and no raw expression matrix, so preset demo jobs cannot be used to create a new joint analysis. The Demo edition is read-only and opens on the bundled real WTx paired joint result automatically. In the Full edition, submit and finish an RNA analysis (at least up to clustering); the job then appears in the dropdown and can be paired with a protein job.

**Q: Can the installer and interface be fully English?**
Yes. The Windows installer can be run in English or Simplified Chinese; click **EN** at the top right to switch the interface. Report language follows the interface language: switch to EN before submitting to get an English report, and for an existing run, open the report with the interface in EN to render the English edition on the spot. The two editions correspond chapter by chapter, figure by figure. English reports use a bundled pre-translated seed, so a complete English report is produced without configuring a translation model; a rare phrasing that misses the seed stays in Chinese and the number of such blocks is noted at the top of the report (configuring a model fills them in automatically).

**Q: How do I uninstall? Where are the license contact details?**
Uninstall: Start menu > MxScope > Uninstall MxScope, or Windows Settings > Apps > Installed apps > MxScope > Uninstall (or run `unins000.exe` in the installation folder). Uninstalling removes the program and the demo snapshot written by the installer; back up `platform\runs`, `runs_protein` and `runs_joint` first if you want to keep your own results.
The license dialog (top-right license status > License) always lists the licensor contact at the bottom: Imaging Core Facility, Tsinghua University, +86-010-62772736 / +86-010-62783170, yanlizhang12@mail.tsinghua.edu.cn. Fill in the organisation name and edition, then copy or send the request text.

**Q: Why is there no black console window, and how do I quit?**
The installed shortcuts start the service silently with the bundled `pythonw.exe`; API and worker both run in the background and write to `platform\runs\logs\` (`launcher.log`, `api.log`, `worker.log`). A **MxScope icon appears in the notification area (system tray)**: left-click or double-click opens the page; right-click shows `Open MxScope` and `Exit MxScope`. Closing the browser tab does not stop the service. You can also use Start menu > Stop MxScope or run `Stop_MxScope.bat`; neither opens a console window. To watch logs while troubleshooting, run `Start_MxScope.bat` in the installation folder; a failed start shows a message box with the log path.

**Q: Are the Chinese and English versions identical?**
Yes. The same run can render either edition on demand, with chapters, figures and tables in one-to-one correspondence and identical numbers. The English text is machine-translated with a unified terminology list. For citation, the Chinese edition is authoritative for terminology; the English edition is for colleagues who do not read Chinese.

---

**Q: "Upload and register" says remote mode does not accept a local archive?**
You are in "local page + server analysis" mode (`remote_mode`). The data must live on the server: copy the archive there, unpack it and use **Scan folder** with the server path; or ask your administrator to host the whole platform on the server, where browser ZIP upload is allowed.

**Q: Scanning says the directory does not exist, or my local D: path is not found?**
Check the deployment table in section 3: server-hosted pages and remote analysis scan **server paths** (e.g. `/data/...`), not local drive letters. Only the local Windows installation scans local paths.

**Q: A folder clearly contains several samples but was not split?**
Check whether it has `FOVindexing.csv` with non-empty sample columns (`Sample position` / `FFPE ID`, or `sample_id`). Without them MxScope does not guess: prepare a `FOV,sample_id` mapping CSV as in step 1, tick that folder and use **Import metadata**; it splits automatically. If it says the folder is already split and you need a new mapping, unregister the existing child samples first.

**Q: How many tasks can run at the same time?**
One by default (serial). Set **Run settings -> Concurrent runs** at the bottom of the Parameters panel to 1–8; the background worker picks it up within seconds, no restart needed. Even above 1, actual concurrency is limited by free memory and data size; runs that do not fit stay queued and start automatically once resources free up.

---

## 9. When you cannot resolve a problem

Contact the platform administrator with the run ID (shown on **Runs & Results**) and a one-sentence description of the problem.

---

*This guide corresponds to MxScope Intelligent Analysis Platform V1.0 (build 1.0.0).*

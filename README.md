# GCC DNAm Preprocessing Pipeline

This repository, written in R, provides a clean, chunk-aware pipeline for Illumina DNA methylation array preprocessing from raw IDAT files through sample QC, Noob normalization, probe filtering, and BMIQ normalization, with downstream epigenetic clocks, cell-type estimates, summary figures and a PDF report.

The pipeline is designed for large datasets that may not fit in memory as a single object. Chunks are supported throughout the workflow: samples are split into chunks, each step processes one chunk at a time, and the chunk-level outputs are merged at the end. All steps can be run with one command or one at a time.

The pipeline assumes users begin with a sample sheet and a directory of paired IDAT files. AWS/S3 downloading and study-specific data access are intentionally excluded from the public pipeline.

**Tested on:** EPICv1 and EPICv2 arrays. The pipeline detects the array type (450k, EPICv1 or EPICv2) from the data and has code for all three, but 450k has not been tested with this version. On 450k data, check the results with extra care: the SNP outlier and sex checks, the probe filtering and the downstream modules have not been tested there, and the 450k probe lists are not included (see [Probe filtering](#probe-filtering)).

**Using it takes four steps:** [1. Install the R packages](#step-1-install-the-r-packages), [2. Prepare your data](#step-2-prepare-your-data), [3. Clone the pipeline and fill in the config](#step-3-clone-the-pipeline-and-fill-in-the-config), [4. Run the pipeline](#step-4-run-the-pipeline). Then open the report (see [What you get](#what-you-get)).

## Quick start

If R and the packages are installed (Step 1), and your IDAT files and sample sheet are ready (Step 2):

```bash
git clone https://github.com/CPRyan/GCC-DNAm-preprocessing-pipeline.git
cd GCC-DNAm-preprocessing-pipeline
cp config/example_config.yml config/my_study.yml   # then set study_name and the three paths in it
Rscript scripts/run_all_steps.R --config=config/my_study.yml
```

When it finishes, open the report: `output/data/Derived_Variables/{study_name}_report.pdf`.

## Step 1: Install the R packages

R 4.0 or newer is needed (we tested R 4.4.1 with rlang 1.1.4: see the note on rlang below). The example config switches on every result (cell counts, PC clocks, SystemsAge, DunedinPACE and FraminghamPACE), so a default run needs all of the packages below. Install them in R:

```r
# from CRAN
install.packages(c("yaml", "ggplot2", "diptest", "remotes", "BiocManager"))

# RPMM (needed by BMIQ) is no longer on CRAN's main list, so install it from the CRAN archive
install.packages("https://cran.r-project.org/src/contrib/Archive/RPMM/RPMM_1.25.tar.gz",
                 repos = NULL, type = "source")

# from Bioconductor
BiocManager::install(c("minfi", "Biobase", "wateRmelon", "FlowSorted.Blood.EPIC"))

# from GitHub
# ewastools is pinned to version 1.7.2 on purpose. In the newest version (1.8.2) the control
# metric "Non-polymorphic Green" came out about 50 times lower on the same IDATs (about 0.2
# instead of about 10), so every sample failed it, and the function the SNP outlier check
# uses (dont_normalize) is gone. Check with packageVersion("ewastools"): it should say 1.7.2.
remotes::install_github("hhhh5/ewastools@f7646cacd73266708479b3fea5d625054d179f95")
# methylCIPHER must come from HigginsChenLab, pinned to this commit: it has calcPCClocks and calcSystemsAge, which use
# the data files that the pipeline downloads from Zenodo. The older MorganLevineLab/methylCIPHER also says version 0.2.0,
# but it does not have these functions: PC clocks and SystemsAge then fail with "'calcPCClocks' is not an exported
# object from 'namespace:methylCIPHER'". Check: "calcPCClocks" %in% getNamespaceExports("methylCIPHER") should be TRUE.
remotes::install_github("HigginsChenLab/methylCIPHER@19b12296b0d7eb7055a97d068064df635f44ce3e")
remotes::install_github("danbelsky/DunedinPACE")
remotes::install_github("will-marella/FraminghamPACE")
```

**Array annotation.** Install the packages for your array:

```r
# EPICv2
BiocManager::install(c("IlluminaHumanMethylationEPICv2manifest",
                       "IlluminaHumanMethylationEPICv2anno.20a1.hg38"))

# EPICv1
BiocManager::install(c("IlluminaHumanMethylationEPICmanifest",
                       "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"))

# 450k
BiocManager::install(c("IlluminaHumanMethylation450kmanifest",
                       "IlluminaHumanMethylation450kanno.ilmn12.hg19"))
```

What the packages are used for:

| Package | Used for |
|---|---|
| `minfi`, `Biobase`, `wateRmelon`, `RPMM` | loading the IDATs, QC, Noob and BMIQ normalization |
| `ewastools` (version 1.7.2, see above) | the EWAS tools control metrics, the SNP outlier check and the sex check |
| `FlowSorted.Blood.EPIC` | cell counts |
| `methylCIPHER` (HigginsChenLab version, see above) | PC clocks and SystemsAge |
| `DunedinPACE` | DunedinPACE |
| `FraminghamPACE` | FraminghamPACE |
| `diptest` | the dip test of unimodality of the BMIQ betas |
| `yaml`, `ggplot2` | reading the config; the figures and the report |

Notes:

- **Skipping a result.** If you switch a result off in the config (`noob_downstream`, `bmiq_downstream` and `FAST_QC`), you do not need its package. If a package is missing for a result that is switched on, that module fails with a warning and the other modules still run.
- **Cell-count reference.** The default is `FlowSorted.Blood.EPIC`. The extended reference (12 cell types) is restricted: it needs a licence agreement signed by an authorized representative of your institution (see the LICENSE on the package's GitHub page, github.com/immunomethylomics/FlowSorted.BloodExtended.EPIC). To use it, install it with `remotes::install_github("immunomethylomics/FlowSorted.BloodExtended.EPIC")` and set `noob_downstream: cell_reference: FlowSorted.BloodExtended.EPIC` in the config.
- **rlang version (PC clocks and SystemsAge).** methylCIPHER checks its data files by comparing `rlang::hash()` with fixed values, and rlang 1.3.0 (July 2026) changed all hash values, so with rlang 1.3.0 or newer the PC clocks and SystemsAge fail with "Data integrity check failed" although the files are intact. The cell counts need the newer rlang (a package they load requires it), so the pipeline uses both: when it finds rlang 1.3.0 or newer, step 06 installs rlang 1.2.0 into `local_data/rlang_1.2.0` in the pipeline folder the first time (it needs internet and a C compiler: the Xcode command line tools on a Mac, Rtools on Windows) and runs the PC clocks and SystemsAge in a separate R process that uses it. Everything else keeps your rlang, and nothing is installed in your R library. With an older rlang (we tested R 4.4.1 with rlang 1.1.4), no separate process is needed. If the installation fails, switch the two modules off (`pc_clocks: false` and `systems_age: false` under `noob_downstream` in the config).

## Step 2: Prepare your data

Prepare the IDAT files and the sample sheet wherever you like, on your computer or on a server. In Step 3 you point the config to them.

**IDAT files.** One folder with a pair of files for every sample, `..._Red.idat` and `..._Grn.idat`. Subfolders are searched too.

```text
203546000006_R01C01_Red.idat
203546000006_R01C01_Grn.idat
```

**Sample sheet.** A CSV file with one row per sample and these columns:

| Column | Used for | What to put in it |
|---|---|---|
| `Sample_Name` | your name or ID for the sample (for example the participant ID), shown next to the `IDATid` in the logs, the report and the output tables | required; put it in the first column |
| `Sentrix_ID` | finding the IDAT files | the chip ID, 12 digits, e.g. `203546000006` |
| `Sentrix_Position` | finding the IDAT files | the position on the chip, e.g. `R01C01` |
| `IDATid` | the sample ID in all outputs | unique for every sample; usually `Sentrix_ID` + `_` + `Sentrix_Position` |
| `Age` | clocks and plots against age | age in years (a number) |
| `Female` | sex check, clocks, plots by sex | `1` = female, `0` = male |
| `SubjectID` | keeping samples of one person together | only needed when the samples are split into chunks (`n_chunks` above 1); samples of the same person share the same value |
| `Replicate_Group` | the correlation between replicates | marks the replicates for the replicate check of FAST QC (see below); replicates of the same sample share the same value, and samples that are not replicated are left empty (e.g. rep_001, rep_001, rep_002, rep_002, rep_002) |

`Age` and `Female` must have exactly these names, because the clocks look for them. The other column names can be changed in the config (section `sample_sheet`; the replicate column in `FAST_QC: replicates`).

An example (the last column, `Replicate_Group`, marks the replicates: here `sample_001` and `sample_001_rep` are replicates of each other, and `sample_002` is not replicated, so its value is empty):

```text
Sample_Name,Sentrix_ID,Sentrix_Position,SubjectID,IDATid,Female,Age,Replicate_Group
sample_001,203546000006,R01C01,subj_001,203546000006_R01C01,1,34,rep_001
sample_001_rep,203546000006,R02C01,subj_001,203546000006_R02C01,1,34,rep_001
sample_002,203546000006,R03C01,subj_002,203546000006_R03C01,0,41,
```

Notes:

- Spreadsheet programs can turn the 12-digit `Sentrix_ID` into `2.03546E+11` when you save. Open the CSV in a text editor to check that the digits are intact.
- An Illumina sample sheet with a `[Data]` section also works.

**Replicates.** The correlation between replicates (the same sample measured more than once) is a check of FAST QC, so mark the replicates in the sample sheet: add the column `Replicate_Group` and give the replicates of one sample the same value, for example `rep_001` (see the example above). Leave it empty for samples that are not replicated. If you use another column name, or several columns that must all match (for example a subject and a time point), list them under `FAST_QC: replicates: group_cols` in the config.

In step 09, the pipeline calculates the Pearson correlation of the BMIQ betas for every pair of samples in a group (three replicates give three pairs: 1-2, 1-3 and 2-3). The replicates of a group are kept in the same chunk. A pair passes if its correlation is above `FAST_QC: replicate_correlation_threshold` (0.9 by default); the others are flagged in the plot and the table, and nothing is removed. The correlations are a FAST QC check (see [Run checks](#run-checks)), so they are made whenever `FAST_QC: enabled` is `true`. A sample sheet without replicates (no `Replicate_Group` column, or no value shared by two or more samples) fails this check: the run still goes to the end and is marked FAILED in the report (the replicates are missing).

## Step 3: Clone the pipeline and fill in the config

### Clone the repository

Clone the repository from a terminal and go into its folder:

```bash
git clone https://github.com/CPRyan/GCC-DNAm-preprocessing-pipeline.git
cd GCC-DNAm-preprocessing-pipeline
```

All the commands in this step and in Step 4 are run from this repository folder. In a new terminal, go back to it first (`cd /path/to/GCC-DNAm-preprocessing-pipeline`); `pwd` should print a path that ends in `GCC-DNAm-preprocessing-pipeline`.

### Fill in the config

Copy the example config and edit the copy:

```bash
cp config/example_config.yml config/my_study.yml
```

At the top of the file, set the run name (`study_name`) and the three paths in the `paths` section: `idat_dir` (the folder with the IDAT files), `sample_sheet` (the sample sheet file) and `output_dir` (where the results go). Use full paths: no `~`, no relative paths and no `/` at the end. The config file shows an example for each path.

The `study_name` is used to name all outputs. You set only the output folder; the subfolders `data`, `figures` and `logs` are created inside it. Inside `data`, every step has its own folder, named like its script (for example `08_bmiq` for `08_bmiq.R`).

That is all you need to start. Everything below the line `ADVANCED SETTINGS` in the file has working defaults and can be left as it is. The advanced settings are grouped as follows:

| Section | What it controls |
|---|---|
| `sample_sheet` | the names of the sample sheet columns, and whether IDATs are searched in subfolders |
| `chunking` | number of chunks, grouping columns, random seed |
| `noob_downstream` | which results are calculated on the Noob data (cell counts and their reference, PC clocks, SystemsAge, DunedinPACE) |
| `qc_thresholds` | sample QC thresholds |
| `ewas_tools_qc` | the EWAS tools checks (must stay on) |
| `sample_filtering` | which failed checks remove a sample |
| `probe_filtering` | probe filters, their thresholds and the probe list file names |
| `bmiq` | number of cores and log detail for BMIQ |
| `bmiq_downstream` | FraminghamPACE, the report, the matrices, and its own `plots` (cell counts, clocks, pace of aging, beta and M value distributions) |
| `FAST_QC` | all or nothing: `enabled: true` (the default) or `false`. Also the thresholds of the run checks, the `replicates` setting (the sample sheet column(s) that mark the replicates) and its own `plots` (see [Run checks](#run-checks)) |

## Step 4: Run the pipeline

### Run everything with one command

From the repository folder (see Step 3):

```bash
Rscript scripts/run_all_steps.R --config=config/my_study.yml
```

This runs steps 00 to 09 in order, for all chunks. Each step runs in its own R process, exactly as if you had started it yourself, so it writes its own log (see [Logs](#logs)) and frees its memory before the next step starts. The run stops at the first step that fails. At the end, a summary table shows the status, run time, number of warnings and number of failed modules of every step.

The first run downloads two reference files into the `data` folder of the repository (about 6 GB in total), so it needs an internet connection and disk space. BMIQ is the slowest step.

When it finishes, look at:

- `output/data/Derived_Variables/My_study_report.pdf`: the report, with the sample and probe numbers and which samples were removed and why, ready for a methods section;
- `output/data/09_bmiq_downstream/My_study_methods_summary.txt`: the same numbers as text;
- `output/data/Derived_Variables`: the files meant for further analysis (see [What you get](#what-you-get));
- `output/data/FAST_qc_output`: the tables and plots of the run checks (see [QC output](#qc-output));
- `output/logs`: one log per step, with everything the step printed.

### Options

```bash
# check your inputs only (fast): validates the sample sheet and the IDAT files
Rscript scripts/run_all_steps.R --config=config/my_study.yml --to=00

# run only some steps, for example stop before BMIQ (the slowest step)
Rscript scripts/run_all_steps.R --config=config/my_study.yml --to=07

# restart from a step, for example after fixing an error
# (earlier steps are not rerun: their saved outputs are used)
Rscript scripts/run_all_steps.R --config=config/my_study.yml --from=05

# run a range of steps
Rscript scripts/run_all_steps.R --config=config/my_study.yml --from=05 --to=07
```

BMIQ took about half a minute per sample on one core in our test. Set `bmiq: n_cores` in the config to use more cores.

### Long runs on a server

To keep a run going after you close the terminal, start it in the background and follow the progress in the log:

```bash
nohup Rscript scripts/run_all_steps.R --config=config/my_study.yml > /dev/null 2>&1 &
tail -F output/logs/run_all_steps.log
```

Press Ctrl+C to stop following the log; the run itself continues. Each step also writes its own log in `output/logs`.

### Run step by step

```bash
Rscript scripts/00_validate_inputs.R --config=config/my_study.yml
Rscript scripts/01_create_targets_and_chunks.R --config=config/my_study.yml
Rscript scripts/02_load_rgset_chunks.R --config=config/my_study.yml --chunk=all
Rscript scripts/03_run_raw_qc.R --config=config/my_study.yml --chunk=all
Rscript scripts/04_filter_samples.R --config=config/my_study.yml --chunk=all
Rscript scripts/05_noob_normalize.R --config=config/my_study.yml --chunk=all
Rscript scripts/06_noob_downstream.R --config=config/my_study.yml --chunk=all
Rscript scripts/07_probe_filter.R --config=config/my_study.yml --chunk=all
Rscript scripts/08_bmiq.R --config=config/my_study.yml --chunk=all
Rscript scripts/09_bmiq_downstream.R --config=config/my_study.yml
```

### Large studies: one chunk at a time

If the data do not fit in memory, set `chunking.n_chunks` in the config to split the samples (`1` means no chunking). Every step then works on one chunk at a time. `--chunk=all` runs all chunks in sequence and is the default; `--chunk=N` runs a single chunk.

Steps 02 to 08 can be run for one chunk at a time, and each chunk is independent of the others (see [Probe filtering](#probe-filtering) for what this means for the probes). Step 09 works on one chunk or on all of them: with `--chunk=N`, the merged table, the figures and the report cover that chunk only, and their names end in `_chunkN`. Run it without `--chunk`, after all chunks have finished step 08, to merge them.

```bash
# for each chunk N = 1, 2, ...: steps 02 to 08
Rscript scripts/02_load_rgset_chunks.R --config=config/my_study.yml --chunk=N
Rscript scripts/03_run_raw_qc.R --config=config/my_study.yml --chunk=N
Rscript scripts/04_filter_samples.R --config=config/my_study.yml --chunk=N
Rscript scripts/05_noob_normalize.R --config=config/my_study.yml --chunk=N
Rscript scripts/06_noob_downstream.R --config=config/my_study.yml --chunk=N
Rscript scripts/07_probe_filter.R --config=config/my_study.yml --chunk=N
Rscript scripts/08_bmiq.R --config=config/my_study.yml --chunk=N

# once: M values, FraminghamPACE, merged results, figures and report for all chunks
Rscript scripts/09_bmiq_downstream.R --config=config/my_study.yml
```

If a run is interrupted, rerun the failed step for the relevant chunk. Chunk-level output files are written separately, so completed chunks do not need to be regenerated unless upstream settings changed.

## What you get

The pipeline writes outputs to `paths.output_dir`: data files under `data` (in one folder for each step, see [Data files](#data-files)), figures under `figures`, and logs under `logs`.

### Derived variables

The outputs meant for further analysis and sharing are collected in `data/Derived_Variables`, which is created at the end of the analysis (step 09):

| File | Content |
|---|---|
| `{study_name}_BMIQ_betas.rds` | the BMIQ-normalized beta values: a matrix with the probes in the rows and the samples in the columns (named by the `IDATid`). All chunks together, on the probes they share. Read it with `readRDS()` |
| `{study_name}_BMIQ_Mvalues.rds` | the M values calculated from these betas, in the same layout |
| `{study_name}_report.pdf` | the report (see below) |
| `{study_name}_cell_composition_and_clocks.csv` | one row per sample: cell composition, PC clocks, SystemsAge, DunedinPACE and FraminghamPACE |
| `{study_name}_sample_qc_filtering_decisions.csv` | for every sample: the checks it failed, which of them were used to remove it, and whether it was removed; all chunks together |
| `{study_name}_sample_qc_pass_fail.csv` | for every sample: the result of every QC check; all chunks together |
| `{study_name}_control_probe_pca_scores.csv` | the control-probe PCA scores of every sample (technical variation); calculated before samples are removed, so removed samples are included |

### QC output

The tables and plots of the run checks are saved at the end of step 09 in the folder `FAST_qc_output`, inside `output/data` (see [Run checks](#run-checks)). The files are named `{study_name}_...`. Each check has a table, a summary table (columns `metric` and `value`) and a plot.

**All checks**

- `{study_name}_run_checks.csv`: one row per check, with the `rule`, the `result`, the `status` (`PASSED`, `FAILED` or `NOT RUN`), the `reason` if it failed and the `report_section` that shows it.

**Probe QC pass rate**

- `{study_name}_probe_qc_pass_rate_per_chunk.csv`: the row `all` (all chunks together, the one the check uses) and one row per chunk (for information), with `probes_at_start`, `probes_after_exclusions` (after the SNP, cross-reactive and XY probes are excluded), `probes_kept` (for `all`: the probes kept in every chunk), `pass_rate_percent` (`probes_kept` / `probes_after_exclusions`) and `meets_threshold`. The probes are filtered per chunk, so there is no per-sample table for this check.
- `{study_name}_probe_qc_pass_rate_summary.csv`: `n_chunks`, `probes_at_start`, `probes_after_exclusions`, `probes_kept_in_all_chunks`, `pass_rate_percent`, `required_percent`.
- `{study_name}_probe_pass_rate.pdf`: bars for all chunks together and for every chunk, with the required pass rate as a dashed line.

**Bead count**

- `{study_name}_bead_count_per_sample.csv`: one row per sample (all samples of the run, including the ones removed by the sample QC): the sample name and `IDATid`, the `chunk`, `mean_beadcount`, the `threshold`, `meets_threshold` and `removed_by_sample_qc`.
- `{study_name}_bead_count_summary.csv`: `n_samples`, `n_with_value`, `threshold`, `n_meeting_threshold`, `percent_meeting_threshold`, `required_percent`.
- `{study_name}_bead_count.pdf`: the mean bead count of every sample, ordered by value, with the threshold as a dashed line.

**Detection p-value**

- `{study_name}_detection_pvalue_per_sample.csv` and `{study_name}_detection_pvalue_summary.csv`: the same as for the bead count, with `average_det_pval` instead of `mean_beadcount`.
- `{study_name}_detection_pvalue.pdf`: the average detection p-value of every sample (log scale), ordered by value, with the threshold as a dashed line.

**Dip test**

- `{study_name}_BMIQ_dip_test.csv`: the dip test of unimodality of the BMIQ betas of every sample (all chunks together): the sample name, the `IDATid`, the `p_value` and `non_unimodal` (`TRUE` when the p-value is below `dip_p_threshold`, 0.05 by default).
- `{study_name}_BMIQ_dip_test_summary.csv`: `n_samples`, `p_value_threshold`, `n_non_unimodal`, `percent_non_unimodal` (the same numbers as in the report).

**Replicates** (only when the sample sheet has replicates)

- `{study_name}_BMIQ_replicate_correlations.csv`: one row per pair of replicates (all chunks together): the `replicate_group`, the sample name and `IDATid` of both samples (`Sample_Name_1`, `IDATid_1`, `Sample_Name_2`, `IDATid_2`), the Pearson `correlation` of their BMIQ betas, and `above_threshold` (`TRUE` when the correlation is above `FAST_QC: replicate_correlation_threshold`, 0.9 by default).
- `{study_name}_BMIQ_replicate_correlation_summary.csv`: `n_pairs`, `mean_correlation`, `median_correlation`, `min_correlation`.
- `{study_name}_replicate_correlations.pdf`: one point per pair, ordered by correlation, with the threshold as a dashed line.

**Control-probe PCA** (information only: it does not decide if the run passes)

- `{study_name}_control_probes_pca_scores.csv`: the scores of every sample on the control-probe PCs that explain at least `control_pca_variance_percent` (80) % of the variance: the sample name, the `IDATid` and the columns `PC1`, `PC2`, ... The PCA was done in step 03 on all samples before any sample was removed, so removed samples are included.
- `{study_name}_control_probes_pca_summary.csv`: `n_samples`, `n_control_probes_used`, `n_pcs_total`, `variance_threshold_percent`, `n_pcs_for_threshold`, `cumulative_variance_percent_at_cutoff`.
- `{study_name}_control_probes_pca_variance_explained.csv`: every PC with `variance_explained_percent`, `cumulative_percent` and `in_variance_set` (`TRUE` for the PCs needed to reach the threshold).
- `{study_name}_control_probes_pca_variance.pdf`: the variance explained by each PC (bars) and the cumulative variance (line), with the threshold as a dashed line. The PCs needed to reach the threshold are blue.

In the plots of the run checks, samples (or pairs, or chunks) that meet the rule are blue and the others dark red. The legend shows both colours, also when nothing is dark red.

### Report

At the end of step 09, the pipeline writes a report and a text file with the numbers behind it (switch both off with `bmiq_downstream: report: false`).

**`data/Derived_Variables/{study_name}_report.pdf`** is an A4 report of about fourteen pages:

| Page | What it shows |
|---|---|
| 1. Overview | the summary boxes, the run status (**PASSED** or **FAILED**, see [Run checks](#run-checks)), the list of run checks with a PASSED / FAILED label, and the contents of the report |
| 2. Samples | the identity and control checks, all sample QC checks with their rules, the removed samples, and the samples that failed a check that is not used for filtering |
| 3. Sample QC plots | one point per sample for signal intensity, probes not detected, bead count, SNP outlier score, the sex check (X against Y signal) and the control-probe PCA, coloured by passed, flagged or removed |
| 4. Sample QC checks | the bead count and detection p-value run checks: a small table (samples meeting the rule, percentage, percentage required, and the PASSED or FAILED label in the column *FAST QC status*) and a plot with one point per sample |
| 5. Control-probe PCA | the PCs that explain at least 80% of the variance (information only, not a run check): a summary table, the variance explained by each PC, and a table of the first PCs |
| 6. Probes | every filter with its number, percentage and reason, and a chart (for each chunk, if the chunks end up with different probes) |
| 7. Probe QC pass rate | the probe QC pass rate run check: the pass rate of all chunks together and of every chunk (the *FAST QC status* is on the row of all chunks), and a bar plot |
| 8. Normalization | the distribution of the BMIQ betas and of the M values, and a small table with the dip test result (number and percentage of non-unimodal samples, the threshold and the *FAST QC status*) |
| 9. Cell composition | the estimated cell-type proportions |
| 10. Epigenetic clocks | PC clocks against age |
| 11. SystemsAge | the scores of the systems against age |
| 12. Pace of aging | the DunedinPACE and FraminghamPACE scores |
| 13. Replicates | only when the sample sheet has replicates: a small table (number of pairs, mean, median and minimum correlation, with the *FAST QC status* on the row of the minimum) and the plot of every pair; pairs above the threshold are blue and the others dark red |
| 14. Settings and software | the settings of the run and the versions of R and the main packages |

The plots on the normalization, cell composition, clocks and pace of aging pages are the same as the figures in `figures`; the plots on the check, control-probe PCA and replicate pages are the same as the plots in `FAST_qc_output`. If you switch a plot off in `bmiq_downstream: plots` or `FAST_QC: plots`, its page is left out of the report. A page that fails is replaced by a note, and the other pages are still made.

**`data/09_bmiq_downstream/{study_name}_methods_summary.txt`** has the same numbers as text for a methods section, plus the settings and the versions of R and the main packages.

### Run checks

At the end of step 09, the pipeline checks the run against the rules below (FAST QC). The result is on page 1 of the report: the banner **FAST QC RUN STATUS: PASSED** or **FAILED**, and the list of checks under **FAST QC Run checks**, each with its result, a PASSED, FAILED or NOT RUN label and the page of the report where it is shown. The same table is saved in `FAST_qc_output/{study_name}_run_checks.csv` and at the top of the methods summary, and a failed check gives a warning in the log.

| Check | Rule | Setting |
|---|---|---|
| Probe QC pass rate | of the probes left after the SNP, cross-reactive/polymorphic and sex-chromosome (XY) probes are excluded, at least `probe_pass_rate_min_percent` (80) % also pass the bead count and detection p-value filters. The rate is for all chunks together: the probes that are kept in every chunk (the probes of the merged data), from the probe filtering tables of step 07. The rate of each chunk is shown for information | `FAST_QC: probe_pass_rate_min_percent` |
| Bead count | the mean bead count of the sample (the average over all probes) is at least `bead_count_min` (3) in at least `bead_count_min_percent` (95) % of the samples | `FAST_QC: bead_count_min`, `bead_count_min_percent` |
| Detection p-value | the average detection p-value of the sample (over all probes) is below `detection_p_max` (0.05) in at least `detection_p_min_percent` (95) % of the samples | `FAST_QC: detection_p_max`, `detection_p_min_percent` |
| Non-unimodality of the sample beta distributions | the dip test p-value is below `dip_p_threshold` (0.05) for at least `dip_min_percent` (95) % of the samples | `FAST_QC: dip_p_threshold`, `dip_min_percent` |
| Correlation between replicates | every pair of replicates has a Pearson correlation of the BMIQ betas above `replicate_correlation_threshold` (0.9) | `FAST_QC: replicate_correlation_threshold` (and `FAST_QC: replicates: group_cols`) |

The thresholds are in the `FAST_QC` block of the config, next to `bmiq_downstream`. The control-probe PCs (`control_pca_variance_percent`, 80) are shown for information only and do not decide if the run passes.

**All or nothing.** `FAST_QC: enabled: true` (the default) makes all the checks. `enabled: false` (or the short form `FAST_QC: false`) makes none of them: no run checks, no FAST QC RUN STATUS, no check pages, no dip test or replicate correlations, and no `FAST_qc_output` folder. There is no switch for a single check. The `plots` of `FAST_QC` only choose which plots are made (the tables and the checks stay); the `plots` of `bmiq_downstream` are for the other figures.

**How the status is decided.**

- The run is FAILED if at least one check failed. A failed check does not stop the pipeline: all outputs are still written.
- A check that has no results to check (for example no dip test results) is NOT RUN and does not make the run fail.
- A study without replicates (no replicate column in the sample sheet, or no value shared by two or more samples) fails the replicate check. The run still goes to the end, and the report shows it as FAILED, with the replicates missing as the reason.
- Step 01 keeps the samples of a replicate group in the same chunk, so that every pair can be correlated. If you add or change the replicate column in the sample sheet, run step 01 again.
- The bead count and detection p-value checks use the sample QC metrics of step 03 and cover every sample of the run, including the samples that the sample QC removed.

For each check the pipeline writes a table, a summary table and a plot in `FAST_qc_output` (see [QC output](#qc-output)), and a page in the report. The checks are listed on page 1 in the order of the pages that show them. More checks can be added in `compute_run_checks()` in `R/report.R`.

Older configs still work: a `replicates:` block at the top level of the config (instead of inside `FAST_QC`; its `enabled` setting is no longer used), the thresholds in `run_checks:`, `replicates: correlation_threshold`, and `dip_p_threshold` and `dip_min_percent` directly in `bmiq_downstream:` are read when the `FAST_QC` block does not have them.

### Figures

All figures are PDFs in `figures`, named `{study_name}_...`:

| File | Content |
|---|---|
| `{study_name}_cell_counts_boxplots_{reference}.pdf` | cell-type proportions |
| `{study_name}_clocks_vs_age.pdf` | PC clocks against chronological age |
| `{study_name}_systemsage_vs_age.pdf` | SystemsAge scores against chronological age |
| `{study_name}_pace_scores_distribution.pdf` | histograms of the DunedinPACE and FraminghamPACE scores |
| `{study_name}_pace_scores_by_sex.pdf` | pace scores by sex |
| `{study_name}_bmiq_beta_distribution.pdf` | density of the BMIQ betas, one curve per sample |
| `{study_name}_bmiq_mvalue_distribution.pdf` | density of the M values, one curve per sample |

### Data files

Every step saves its files in its own folder inside `data`, named like the script (`08_bmiq.R` saves in `data/08_bmiq`). All files are named `{study_name}_...`:

- `00_validate_inputs`: the validated manifest `{study_name}_sample_manifest_validated.csv` (and `{study_name}_missing_idats.csv` when IDAT pairs are missing)
- `01_create_targets_and_chunks`: the chunk assignments `{study_name}_targets_chunks.csv` (and `{study_name}_targets.csv`)
- `02_load_rgset_chunks`: the raw RGsets `{study_name}_RGset_raw_chunk{chunk}.rds`
- `03_run_raw_qc`:
  - QC metrics: `{study_name}_sample_qc_metrics_chunk{chunk}.csv`
  - QC pass/fail flags: `{study_name}_sample_qc_pass_fail_chunk{chunk}.csv`
  - EWAS tools checks: `{study_name}_ewas_tools_qc.rds`
  - Control-probe betas: `{study_name}_control_probe_beta_chunk{chunk}.rds`
  - Control-probe PCA (all chunks): `{study_name}_control_probe_pca_scores_all_chunks.csv`, `{study_name}_control_probe_pca_variance_all_chunks.csv` and `{study_name}_control_probe_pca_all_chunks.rds`
- `04_filter_samples`:
  - Filtering decisions: `{study_name}_sample_qc_filtering_decisions_chunk{chunk}.csv`
  - Good-sample RGsets: `{study_name}_RGset_good_samples_chunk{chunk}.rds`
- `05_noob_normalize`: the Noob-normalized GRsets `{study_name}_Noob_GRset_chunk{chunk}.rds`
- `06_noob_downstream`: one table per module and chunk, for example `{study_name}_PCClocks_noob_chunk{chunk}.csv`
- `07_probe_filter`:
  - Probe-filtered GRsets: `{study_name}_probe_filtered_GRset_chunk{chunk}.rds`
  - Probe filtering table: `{study_name}_probe_filter_attrition_chunk{chunk}.csv`, and the probes that each filter removed: `{study_name}_probe_filter_removed_chunk{chunk}.csv`
- `08_bmiq`: the BMIQ beta matrices `{study_name}_BMIQ_betas_chunk{chunk}.rds`
- `09_bmiq_downstream`:
  - BMIQ M values: `{study_name}_BMIQ_Mvalues_chunk{chunk}.rds`
  - Dip test: `{study_name}_BMIQ_dip_test_chunk{chunk}.csv`
  - Replicate correlations (only when the sample sheet has replicates): `{study_name}_BMIQ_replicate_correlations_chunk{chunk}.csv`
  - FraminghamPACE tables per chunk
  - Methods summary: `{study_name}_methods_summary.txt`

The folders `Derived_Variables` (see [Derived variables](#derived-variables)) and `FAST_qc_output` (see [QC output](#qc-output)) are also in `data`; step 09 makes them.

QC outputs are intentionally separated into measured values and decisions:

- **Metrics table**: observed values such as mean bead count, low-bead fraction, average detection P-value, SNP outlier score, predicted sex, and EWAS tools values
- **Pass/fail table**: all QC flags, regardless of whether they are used for filtering
- **Filtering decisions table**: which failed checks were actually used to remove each sample

### Log files

`logs/{script name}.log`, one for every step (see [Logs](#logs)).

## What each step does

### `00_validate_inputs.R`

Validates the sample sheet and confirms that every sample has paired `_Red.idat` and `_Grn.idat` files. IDATs may be located directly in the IDAT directory or in recursive subdirectories.

### `01_create_targets_and_chunks.R`

Creates the target manifest and assigns samples to chunks. If grouping columns are provided, related samples are kept in the same chunk where possible. With FAST QC on and a replicate column in the sample sheet, the samples of a replicate group are also always kept in the same chunk, so that every pair of replicates can be correlated. With `n_chunks: 1` there is a single chunk.

### `02_load_rgset_chunks.R`

Loads raw IDAT files into `minfi` `RGChannelSetExtended` objects, one RDS file per chunk.

### `03_run_raw_qc.R`

Runs raw sample QC and the mandatory EWAS tools checks: the Illumina control metrics, the SNP outlier check and the sex check (see [Sample QC checks](#sample-qc-checks)). It produces separate metrics, pass/fail and control-probe PCA outputs.

### `04_filter_samples.R`

Uses the config file to decide which failed checks remove samples. Each check can be switched on or off. The log lists the number of samples removed by each check, and every removed sample with its ID, name and reason.

### `05_noob_normalize.R`

Noob-normalizes good-sample RGsets and saves chunk-level normalized `GenomicRatioSet` objects.

### `06_noob_downstream.R`

Runs the downstream modules that use Noob-normalized data before probe filtering, as enabled in the config: cell counts (FlowSorted.Blood.EPIC or FlowSorted.BloodExtended.EPIC), PC clocks and SystemsAge (methylCIPHER), and DunedinPACE. Each module writes its own table per chunk, and a module that fails gives a warning without stopping the others.

The reference files for the PC clocks (about 2.1 GB) and SystemsAge (about 3.6 GB) are downloaded automatically into the `data` folder of the repository the first time those modules run, so the first run needs an internet connection and disk space.

### `07_probe_filter.R`

Filters probes after Noob normalization (see [Probe filtering](#probe-filtering)). Each chunk is filtered on its own, with its own samples.

### `08_bmiq.R`

Runs BMIQ normalization on the probe-filtered data. BMIQ works on each sample separately, so chunking does not change its results. It can be time-consuming: use `--to=07` with `run_all_steps.R` to stop before it and inspect the earlier outputs first. The `bmiq` section of the config sets the number of cores and whether BMIQ's own progress output is shown.

### `09_bmiq_downstream.R`

Works on the BMIQ-normalized betas:

1. calculates M values (saved per chunk);
2. runs the dip test of unimodality on the BMIQ betas of every sample (saved per chunk), when enabled. The null hypothesis is that the distribution is unimodal, so a p-value below `dip_p_threshold` means that the sample is non-unimodal. Methylation data are normally bimodal, so most samples are expected to be non-unimodal; a unimodal sample deserves a look;
3. when the sample sheet has replicates, calculates the Pearson correlation of the BMIQ betas (all probes) for every pair of samples in each replicate group (saved per chunk), and plots the correlation of every pair against the threshold (`FAST_QC: replicate_correlation_threshold`, 0.9 by default; pairs at or below it are flagged, not removed). A replicate that was removed by the sample QC is left out;
4. runs FraminghamPACE (ElasticNet and Ridge), when enabled;
5. merges all downstream results (cell counts, PC clocks, SystemsAge, DunedinPACE, FraminghamPACE) from all chunks into one table, `Derived_Variables/{study_name}_cell_composition_and_clocks.csv`;
6. creates the summary figures;
7. checks the run against the acceptance rules (probe QC pass rate, bead count, detection p-value, dip test, replicate correlations; see [Run checks](#run-checks)) and labels it PASSED or FAILED; the tables and plots of the checks are saved in `FAST_qc_output`;
8. writes the PDF report and a text file with the numbers for a methods section, and the sample QC tables of all chunks (see [What you get](#what-you-get)).

It runs on all chunks by default. With `--chunk=N`, the merged table, the figures and the report cover that chunk only, and their file names end in `_chunkN`.

## Sample QC checks

Every sample goes through the checks below. A sample is removed if it fails a check that is switched on in `sample_filtering`. The thresholds are in `qc_thresholds`; the values shown are the defaults.

| Check | A sample fails if |
|---|---|
| Signal intensity | the median log2 methylated or unmethylated intensity is below 10.5 |
| Bead count | more than 5% of its probes have fewer than 5 beads, or its mean bead count is 2 or less |
| Detection p-value | more than 1% of its probes have a detection p-value above 0.05 |
| EWAS tools control metrics (17) | it fails one of the Illumina control metrics, which include the bisulfite conversion controls (the thresholds are set by the `ewastools` package) |
| SNP outliers | its SNP outlier score (`ewastools`) is above -4. The SNP probes of the array should fall into three genotype clusters; a poor fit suggests a contaminated or failed sample |
| Sex mismatch | the sex predicted from the X and Y chromosome probes (`ewastools`) differs from the sex in the sample sheet. This suggests a swapped or mislabelled sample. By default this check only flags the sample: it is listed in the log and the report and kept in the analysis |

Notes:

- **EWAS tools metrics.** `ewastools::read_idats()` and `ewastools::control_metrics()` are called directly; `GCC.DNAmPipeline` is not required. Each of the 17 metrics is listed under `sample_filtering.ewas_tools_metrics` in the config and can be switched off there.
- **Not removing a sample.** Set any check to `false` in `sample_filtering` to record it but not use it for sample removal (in the example config, only the sex mismatch is set to `false`). Samples that fail such a check are listed as "flagged but kept" in the log and in the report, so you can look at them.
- **The sex check** only flags by default (`sex_mismatch: false` in `sample_filtering`). Samples whose predicted sex differs from the reported sex are listed in the log and in the report, with the reported and the predicted sex, and they are kept in the analysis, so that you can check the sex in your sample sheet and decide. To remove them instead, set `sex_mismatch: true` and rerun from step 04 (the later steps use the samples that step 04 keeps). The check needs the reported sex in the `Female` column (1 or 0) and both sexes in the data. A sample with a missing or inconclusive sex is never flagged. If the sex cannot be predicted for more than 20% of the samples, or more than half of the samples mismatch (which usually means the column is coded the wrong way round), the check is not run and a warning is shown.
- **Rerunning step 03.** The EWAS tools checks take a while, so they are calculated once and saved as `{study_name}_ewas_tools_qc.rds` in `data/03_run_raw_qc`. If you change `sex_col` or `snp_outlier_threshold` after running step 03, delete this file before rerunning, so that it is calculated again.

## Probe filtering

Step 07 removes probes in this order, and prints and saves how many each filter removed and why (`{study_name}_probe_filter_attrition_chunk{chunk}.csv`):

1. probes without a genomic position in the array annotation;
2. SNP probes (a SNP at the CpG or single-base-extension site);
3. cross-reactive and polymorphic probes (from the probe lists);
4. probes on the X and Y chromosomes (`remove_xy`);
5. probes with too few beads (`bead_min_count`, `bead_fail_fraction`);
6. probes that are not detected (`detection_p_threshold`, `detection_p_fail_fraction`).

Each filter can be switched on or off in the `probe_filtering` section of the config. To keep the X and Y chromosome probes, for example if all your samples have the same sex or you want to analyse the sex chromosomes, set `remove_xy: false`. If your samples are of both sexes, keep them removed unless you analyse them, because these probes differ strongly between the sexes.

The probes are filtered chunk by chunk: the bead count and detection p-value criteria ("in more than X% of the samples") are judged on the samples of each chunk. This has two consequences:

- With fewer than 100 samples in a chunk, one failing sample is already more than 1%, so a probe is removed if it fails in a single sample. Chunks of different sizes therefore use effectively different thresholds.
- Different chunks can end up with different probes. Combine chunks only on the probes they share.

The log of step 07 says so when the first applies, and the report shows the probe numbers of each chunk when the chunks differ.

The array type (EPICv1, EPICv2 or 450k) is detected from the data, so it does not need to be set. `remove_cross_reactive` and `remove_polymorphic` act as one filter, because the probe lists contain both kinds of probe.

For EPIC arrays, the pipeline includes Pidsley and McCartney probe lists under `data/probe_lists`. These lists were published for EPICv1, so probes that exist only on EPICv2 are not covered by them. For 450k arrays, the config includes expected Chen and Benton filenames, but those source files still need to be added if running 450k data. The bespoke `ReliableProbeList.csv` is not included or used by this pipeline.

## Logs

Every script writes a log with everything it printed (output, messages, warnings and errors) to `logs/{script name}.log`, for example `03_run_raw_qc.log`. The file names have no date or time, and a new run overwrites the log of the previous run. With `--chunk=N`, the name ends in `_chunkN`, so runs for different chunks do not overwrite each other. `run_all_steps.R` writes its own `run_all_steps.log` with the start and end of each step and the summary.

A warning that is repeated many times is written to the log three times, and the total number of repeats is written at the end of the log. Warnings that are known to be harmless carry a short note saying so.

## Analysis methods

The pipeline currently implements:

- Raw IDAT loading with `minfi::read.metharray()`
- Control-metric QC, SNP outlier detection and sex checks with `ewastools`
- Detection P-value QC with `minfi::detectionP()`
- Beadcount QC from extended RGsets or `wateRmelon`
- Signal intensity QC using `minfi::preprocessRaw()` followed by methylated/unmethylated intensity summaries
- Control-probe PCA from red/green control intensities
- Noob normalization with `minfi::preprocessNoob()`
- Cell-type proportions, PC clocks, SystemsAge and DunedinPACE on Noob-normalized data
- Probe filtering with `minfi`, beadcount, detection P-values, and external probe lists, with the beadcount and detection criteria judged within each chunk
- BMIQ normalization with `wateRmelon::BMIQ()`
- M values (`log2(beta / (1 - beta))`) and FraminghamPACE on the BMIQ-normalized betas

Cell counts, PC clocks, SystemsAge and DunedinPACE run on Noob-normalized data before probe filtering. FraminghamPACE runs on BMIQ-normalized betas, as recommended by the author of the package.

## Additional documentation

- `BLUEPRINT.md`: design decisions and intended workflow
- `TODO.md`: current implementation status and next steps
- `IMPLEMENTATION_NOTES.md`: smoke-test status and important implementation notes
- `docs/input_specification.md`: input format details
- `docs/output_specification.md`: output file descriptions
- `docs/qc_decisions.md`: QC metrics versus filtering decisions
- `docs/chunking.md`: chunking behavior
- `docs/package_requirements.md`: package requirements

## Data sharing and security

Do not commit raw IDATs, RDS/RData outputs, local configs, AWS keys, or study-specific restricted data. The repository `.gitignore` excludes common raw and intermediate data products by default. The downloaded reference files (`*.qs2`) should be ignored too.

AWS/S3 download and upload scripts should live outside this public pipeline or in a private study-specific repository.

## Contact

For bugs or issues, please submit an Issue in this repository.
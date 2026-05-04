# Library Batch Generator

**Stratified, weight-aware batch assignment for sequencing cohorts**

Assigns patient samples to sequencing library preparation batches such that key clinical covariates are balanced across batches and no batch exceeds its physical capacity. Designed for clinical trial and translational genomics workflows where uncontrolled batch effects can confound downstream differential expression, clustering, or survival analyses.

---

## Why This Exists

When sequencing libraries are prepared in groups (batches), samples in the same batch share reagent lots, technician handling, and instrument conditions. If batch membership correlates with a biological variable of interest — treatment arm, disease stage, institution — it becomes statistically impossible to separate technical noise from true biology. This is called **confounding**, and no amount of computational correction (ComBat, `limma::removeBatchEffect`) can fully recover a confounded design.

This tool prevents confounding at the design stage by distributing patients across batches proportionally with respect to their clinical covariates, before any library is prepared.

---

## Features

- **Single config block** — all study-specific settings (file paths, column names, covariates, batch size, seed) in one place; nothing else in the script changes between trials
- **Covariate balancing** — stratifies on any combination of categorical covariates (institution, treatment status, sex, disease stage) plus age binned into decades
- **Weight-aware capacity** — patients with multiple samples (e.g. baseline + on-treatment biopsies) consume proportional batch capacity, preventing overflow
- **Reproducible** — `set.seed()` with documented R version ensures identical assignments on every re-run
- **Safe single-draw sampling** — fixes a silent R base bug where `sample(x, 1)` on a length-1 vector samples from `1:x` instead of returning `x`, which causes capacity overflow in the original algorithm
- **Manual review step** — exports a draft assignment table for human curation before the final manifest is written
- **QC plots** — stacked proportion bars per covariate and age boxplots to visually verify balance across batches
- **Built-in demo data** — 48 synthetic patients × 60 library preps across 3 institutions; remove the demo section when using real data

---

## Inputs

Two Excel files are required. Column names are configurable in the config block.

### `sample_manifest.xlsx` — one row per sample (library prep)

| Column | Description |
|---|---|
| `Subject_ID` | Patient identifier — must match patient table |
| `Sample_ID` | Unique library preparation identifier |
| `stage` | Disease stage at sample level (e.g. Extensive / Limited) |
| *(other columns)* | Preserved but not used by the algorithm |

Patients with multiple samples (e.g. pre/post-treatment biopsies) appear on multiple rows. The algorithm keeps all samples from one patient in the same batch.

### `patient_table.xlsx` — one row per patient

| Column | Description |
|---|---|
| `Subject_ID` | Patient identifier — must match sample manifest |
| `institution` | Enrolling site (or any categorical covariate) |
| `status` | Treatment status (or any categorical covariate) |
| `sex` | Biological sex (or any categorical covariate) |
| `age_diagnosis` | Age at diagnosis — binned into decades for stratification |

Covariate column names and which columns to balance are fully configurable.

---

## Outputs

| File | Contents |
|---|---|
| `batch_assignments_CHECK.xlsx` | Draft patient-level batch assignments for manual review |
| `sample_manifest_BATCHED.xlsx` | Final sample-level manifest with `library_batch` and `batch_col` columns appended |

---

## Quick Start

### 1. Install dependencies

```r
install.packages(c("tidyverse", "readxl", "writexl", "patchwork", "here"))
```

### 2. Clone the repository

```bash
git clone https://github.com/<your-org>/library-batch-generator.git
cd library-batch-generator
```

### 3. Configure the script

Open `library_batch_generator_v2.Rmd` and edit the **Configuration** section at the top (Section 1). This is the only section that needs to change between trials:

```r
SEED           <- 330                          # Change per trial; document in methods
PATH_SAMPLES   <- here("data", "sample_manifest.xlsx")
PATH_PATIENTS  <- here("data", "patient_table.xlsx")
PATIENT_ID_COL <- "Subject_ID"                 # Match your column header exactly
SAMPLE_ID_COL  <- "Sample_ID"
STAGE_COL      <- "stage"
COVARIATE_COLS <- c("institution", "status", "sex")
AGE_COL        <- "age_diagnosis"              # Set NULL to exclude age
BATCH_SIZE     <- 11                           # Library preps per sequencing run
```

### 4. Run with demo data

The demo data section (Section 2) generates synthetic inputs automatically. Knit the document to HTML to see the full pipeline output including QC plots:

```r
rmarkdown::render("library_batch_generator_v2.Rmd")
```

### 5. Switch to real data

1. Remove or comment out **Section 2 (Demo Data)** entirely
2. Point `PATH_SAMPLES` and `PATH_PATIENTS` at your actual files
3. Update column name variables to match your headers
4. Re-knit

---

## Recommended Project Layout

```
your-trial/
├── library_batch_generator_v2.Rmd
├── data/
│   ├── sample_manifest.xlsx       ← input
│   └── patient_table.xlsx         ← input
└── output/
    ├── batch_assignments_CHECK.xlsx   ← review this before proceeding
    └── sample_manifest_BATCHED.xlsx   ← final deliverable
```

Use `here::here("data", "sample_manifest.xlsx")` in the config block for portable, project-relative paths that work across operating systems and collaborators.

---

## Algorithm

The core procedure is **stratified greedy bin-packing**:

1. **Strata** are formed by concatenating all covariate values into a composite key (e.g. `JHMI_Treatment-naive_Extensive_6_M`). Patients sharing the same key form one stratum.
2. **Capacity vector** is initialised — one entry per batch, each set to `BATCH_SIZE`. The final batch receives `num_samples %% BATCH_SIZE` if the total is not evenly divisible.
3. **Assignment loop** — for each stratum, patients are shuffled (seeded), then each patient is assigned to a randomly selected batch that has sufficient remaining capacity for that patient's weight.
4. **Weight** = number of samples per patient. A patient with two timepoints consumes two slots, preventing overflow.
5. **Unassigned patients** — if no batch has capacity for a patient, the patient is flagged in the console output and excluded from the draft file for manual placement.

### Known R gotcha patched in this implementation

Base R's `sample(x, 1)` treats a scalar `x` as `sample(seq_len(x), 1)`. This means when only one batch remains eligible, `sample(c(3), 1)` randomly returns 1, 2, or 3 — not always 3 — silently assigning patients to batches that were already full. This implementation uses a `safe_pick()` helper that bypasses this behaviour:

```r
safe_pick <- function(x) if (length(x) == 1L) x else x[sample(length(x), 1L)]
```

---

## Reproducibility

Record these three values in your study methods or lab CHANGELOG for every run:

| Item | Where to find it |
|---|---|
| `SEED` value | Config block, line 1 |
| R version | Printed by the config chunk; also in `sessionInfo()` at the bottom |
| Package versions | `sessionInfo()` output at the bottom of the knitted HTML |

> **Note:** R ≥ 3.6.0 changed the default random number generator algorithm. Seed 330 in R 3.5 produces different assignments than seed 330 in R 4.x. Always record the R version alongside the seed.

---

## Adapting for a New Trial

| Change | What to edit |
|---|---|
| Different column names | `PATIENT_ID_COL`, `SAMPLE_ID_COL`, `STAGE_COL` in config |
| Add or remove covariates | `COVARIATE_COLS` vector in config |
| Exclude age | Set `AGE_COL <- NULL` in config |
| Different batch size | `BATCH_SIZE` in config |
| New random assignment | Change `SEED` and document the new value |
| Real data | Remove Section 2 (Demo Data); update file paths |

---

## Dependencies

| Package | Version tested | Purpose |
|---|---|---|
| `tidyverse` | ≥ 2.0.0 | Data manipulation and plotting |
| `readxl` | ≥ 1.4.0 | Read `.xlsx` input files |
| `writexl` | ≥ 1.4.0 | Write `.xlsx` output files |
| `patchwork` | ≥ 1.2.0 | Combine QC plots into a single figure |
| `here` | ≥ 1.0.0 | Project-relative file paths (recommended) |

---

## Contributing

Pull requests are welcome. Please open an issue first for any substantive algorithm changes. When submitting:

- Test against the built-in demo data (`SEED = 330`, 48 patients, 60 library preps, `BATCH_SIZE = 11`) and confirm zero over-capacity batches
- Update this README if the config interface changes
- Record your R version in the PR description

---

## License

MIT License. See `LICENSE` for details.

---

*Developed for translational genomics workflows in clinical oncology trials. Originally written for a Small Cell Lung Cancer (SCLC) cohort; generalised for multi-institution clinical trial use.*

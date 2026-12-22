# da_case

PD vs Control differential abundance within each cohort, QC of the results, and meta-analysis across cohorts. Model, plate handling and meta-analysis are described in the top-level README.

```
make                                                         # preprocessing (if needed), then this module
COHORT=p118 PLATE_CORRECTION=covariate Rscript da_case/01_da.R   # one script by hand, from the repo root
```

| Script | Runs | Purpose | Output (`<OUT>/da_case/`) |
|---|---|---|---|
| `01_da.R` | per cohort and plate model | DA per target, sensitivity refits, QC annotation | `<cohort>/da_<plate>/` |
| `02_qc.R` | per cohort and plate model | Plate ICC, PCA covariate screen, zero report, QC figures | `<cohort>/qc_<plate>/` |
| `03_combine.R` | once | Stack per-cohort results into one table per plate model | `meta/DA_all_cohorts_combined_<model>.csv` |
| `04_meta.R` | per model (`META_INPUT`) | Random- and fixed-effect meta-analysis across cohorts | `meta/meta_<model>/` |
| `05_interaction.R` | once | Phenotype × sex and phenotype × age interactions, meta-analysed | `meta/interaction/` |

`<plate>` is `plate_none` for every cohort, plus `plate_adj` for cohorts in `PLATE_ADJ_COHORTS`.

**Inputs:** preprocessing's `SE_MERGED` and `SC_DRIFT_FILE`; shared functions in `R/da_functions.R`.

**Settings** (`config.R`): `DA_COVARIATES`, `PLATE_CORRECTION`, `COHORT_LABELS` (cohorts combined), `PLATE_ADJ_COHORTS`, `META_COHORTS` (cohorts meta-analysed), `META_INPUT`, thresholds.

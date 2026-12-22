# preprocessing

Loads each cohort's NULISA data, filters it, and joins participant metadata. Runs once per cohort and does not depend on any analysis model. Every analysis module reads its outputs.

```
make preprocessing                  # all cohorts in COHORTS
COHORT=p118 Rscript preprocessing/01_load_filter.R   # one script by hand, from the repo root
```

| Script | Purpose | Output (`<OUT>/preprocessing/<cohort>/`) |
|---|---|---|
| `01_load_filter.R` | Load NPQ, resolve donor IDs, compute detectability, build a SummarizedExperiment | `load_filter/` (`SE_FILTERED`) |
| `02_merge_metadata.R` | Join GP2 release metadata (manifest fallback), harmonise phenotype and sex | `merge_metadata/` (`SE_MERGED`, `se_merged_file()`) |
| `03_sc_drift.R` | Plate drift and intra-/inter-plate CV from sample control wells | `sc_drift/` (`SC_DRIFT_FILE`) |

01 → 02 run in order; 03 is independent of both.

## Outputs other modules use

- `SE_MERGED` / `se_merged_file(cohort)`: SummarizedExperiment with NPQ, sample QC and harmonised metadata (`phenotype_clean`, `age`, `sex_clean`, `PlateID`, GP2 fields).
- `SC_DRIFT_FILE`: per-target sample-control CV and plate drift.

Paths are defined in `config.R`, so modules refer to the variables, never to folder names.

Settings: cohort blocks (input files, sample ID handling, exclusions) and thresholds in `config.R`.

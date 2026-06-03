# Data Availability

All primary datasets used in the manuscript are public.
This repository archives the processed results, manuscript draft files, first-pass figure drafts, and supplementary table workbook used for pre-submission reproducibility checks.

## Primary cohorts

- GSE231643: public DFU single-cell RNA-seq cohort used for stromal state discovery and sample-level validation.
- GSE165816: public DFU single-cell foot-skin cohort used for independent scRNA validation.
- GSE134431: public bulk transcriptomic DFU healing-outcome cohort used for external cross-platform validation.

## Boundary or context datasets

Additional analyses used public DFU-related bulk, GeoMx/spatial-like, and genetic resources only as context or boundary evidence. They are not used to define the main stromal repair-state claim.

## Raw files

Large raw or supplementary files are not stored in this git repository. To rerun the audit workflow, download source files from GEO or the relevant public repositories and place them under:

```text
data_source_audit_20260603/downloads/
```

The processed result tables used for manuscript drafting are stored under `results/`. The reviewer-facing supplementary table workbook is stored under `supplementary/`.

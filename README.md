# DFU Stromal Repair-State Cross-Cohort Validation

This repository contains the analysis scripts, processed result tables, and draft figures supporting the manuscript:

**Cross-cohort single-cell and bulk transcriptomic validation of a stromal repair-remodeling state in diabetic foot ulcer healing**

Target journal: Biology Direct  
Article type: Research  
Current release status: pre-submission reproducibility archive

## Study Aim

The study tests whether diabetic foot ulcer (DFU) healing is associated with a reproducible fibroblast/stromal active repair-remodeling transcriptional state. The evidence chain uses two public DFU single-cell RNA-seq cohorts and one independent bulk transcriptomic healing-outcome cohort.

The manuscript is framed as a cross-cohort transcriptomic validation study. It is not a single-gene biomarker paper, not a therapeutic-target paper, and not a prospective clinical prediction model.

## Evidence Design

- `GSE231643`: DFU single-cell RNA-seq cohort used for stromal state discovery and sample-level validation.
- `GSE165816`: independent DFU single-cell foot-skin cohort used for cross-cohort stromal validation.
- `GSE134431`: external bulk transcriptomic DFU healing-outcome cohort used for cross-platform validation of the scRNA-derived stromal signature.

Focused HGF/MET and ligand-receptor analyses are included only as boundary analyses because they did not support a stable replicated primary mechanism.

## Repository Structure

- `analysis_scripts/`: Python scripts used for data parsing, scoring, sample-level testing, sensitivity analysis, and figure generation.
- `results/`: processed result tables and current figure outputs from the validation workflow.
- `figures/`: draft figure files copied from the submission package, including first-pass final-draft PNG/PDF files under `figures/final_drafts/`.
- `manuscript/`: current manuscript draft in Markdown.
- `tables/`: current manuscript table drafts.
- `supplementary/`: supplementary table workbook and sheet index for reviewer-side checks.
- `docs/`: data availability notes, analysis overview, and upload instructions.
- `data_source_audit_20260603/downloads/`: reserved location for public raw data downloads. Large raw files are not tracked by git.

## Main Results

Key evidence from the current analysis includes:

- Active-minus-homeostatic stromal score across two scRNA cohorts: pooled Hedges g = 2.071, 95% CI 1.008 to 3.133, meta p = 1.33e-4.
- Active repair-remodeling stromal score: pooled Hedges g = 1.739, 95% CI 0.754 to 2.724, meta p = 5.38e-4.
- Homeostatic/quiescent-like stromal score showed the opposite direction: pooled Hedges g = -1.906, 95% CI -3.196 to -0.616, meta p = 0.00378.
- Consensus stromal signature balance across two scRNA cohorts and the external bulk cohort: pooled Hedges g = 1.745, 95% CI 0.960 to 2.529, meta p = 1.30e-5.
- Top-gene removal and expression/variance-matched random gene-set controls supported signature-level robustness.

## Reuse And Rerun Notes

The archived `results/` folder contains the processed outputs used for manuscript drafting. To rerun analyses from public raw files, download the required GEO supplementary files into:

```text
data_source_audit_20260603/downloads/
```

Then run scripts from the repository root, for example:

```powershell
python analysis_scripts/run_stromal_signature_bridge_validation.py
python analysis_scripts/run_stromal_substate_validation.py
python analysis_scripts/run_meta_sensitivity_validation.py
```

The script set was originally developed as an audit workflow. Some scripts are exploratory or boundary analyses; the manuscript's central claim is carried by the stromal substate, bridge validation, and meta-sensitivity outputs.

## Python Environment

Install core dependencies with:

```powershell
pip install -r requirements.txt
```

## Contact

Corresponding author: Sun Quan  
Department of Endocrinology, The Second Affiliated Hospital of Shaoyang University  
Email: quansun.md@outlook.com  
ORCID: 0009-0006-2931-5462

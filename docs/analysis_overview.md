# Analysis Overview

## Main question

Does DFU healing show a reproducible fibroblast/stromal active repair-remodeling state across independent public transcriptomic cohorts?

## Evidence chain

1. Identify marker-inferred fibroblast/stromal compartments in two public scRNA-seq DFU cohorts.
2. Score active repair-remodeling and homeostatic/quiescent-like stromal programs at the sample level.
3. Derive a consensus stromal signature from scRNA fibroblast/stromal pseudobulk contrasts.
4. Test the scRNA-derived signature in the external bulk healing-outcome cohort GSE134431.
5. Evaluate robustness with effect-size meta-analysis, exact/permutation tests, leave-one-dataset or leave-one-sample checks, top-gene removal, rank scoring, and matched random gene-set controls.
6. Keep HGF/MET and ligand-receptor analyses as boundary evidence because they did not support a stable primary mechanism.

## Key result files

- `results/stromal_substate_validation_20260603/`: stromal substate scores, fractions, and sample-level validation tables.
- `results/stromal_signature_bridge_20260603/`: scRNA-to-bulk consensus stromal signature validation outputs.
- `results/meta_sensitivity_20260603/effect_size_meta_analysis.csv`: main effect-size summaries.
- `results/meta_sensitivity_20260603/signature_top_gene_removal_stats.csv`: top-gene removal sensitivity.
- `results/meta_sensitivity_20260603/random_gene_set_control_summary.csv`: expression/variance-matched random gene-set controls.
- `results/hard_evidence_validation_20260603/`: additional robustness summaries.
- `results/niche_axis_validation_20260603/`: focused niche and ligand-receptor boundary analyses.
- `supplementary/Supplementary_Tables_DFU_stromal_repair_state.xlsx`: reviewer-facing workbook collecting sample-level scores, effect-size summaries, robustness checks, random controls, scoring-method checks, and ligand-receptor boundary summaries.

## Claim boundary

The analysis supports a reproducible transcriptomic association and stromal repair-state hypothesis. It does not prove causality, establish a therapeutic target, or validate a prospective clinical prediction model.

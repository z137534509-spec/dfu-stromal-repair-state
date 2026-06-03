# Meta-analysis and Signature Robustness Add-on

## What Was Added

This add-on strengthens the current DFU healing stromal-program result with three reviewer-facing checks:

1. Hedges g effect-size tables and small-k random-effects summaries for key sample-level readouts.
2. Signature robustness tests using top-gene removal and a non-parametric rank-balance scoring method.
3. Expression/variance-bin matched random gene-set controls for the scRNA-derived stromal signature.

## Core Results

- Active repair minus homeostatic/quiescent score: pooled Hedges g=2.071 (95% CI 1.008 to 3.133), meta p=1.33e-04, k=2, I2=0.0%.
- Active repair-remodeling score: pooled Hedges g=1.739 (95% CI 0.754 to 2.724), meta p=5.38e-04, k=2, I2=0.0%.
- Homeostatic/quiescent-like score: pooled Hedges g=-1.906 (95% CI -3.196 to -0.616), meta p=0.0038, k=2, I2=27.4%.
- Classic wound activation minus homeostatic score: pooled Hedges g=2.000 (95% CI 0.967 to 3.032), meta p=1.47e-04, k=2, I2=0.0%.
- Consensus stromal signature balance: pooled Hedges g=1.745 (95% CI 0.960 to 2.529), meta p=1.30e-05, k=3, I2=0.0%.

## Signature Robustness

- After removing the top 15 healer-enriched and top 15 non-healer-enriched genes, z-mean signature balance stayed positive in 4/4 tested scoring contexts.
- With rank-balance scoring, the full signature stayed positive in 3/3 tested contexts.
- These checks reduce, but do not eliminate, the concern that the signal is driven by a few very large genes. The correct language is signature-level robustness, not definitive pathway causality.

## Random Gene-set Controls

- GSE231643_scRNA: observed diff=2.970, random 99th percentile=0.731, observed percentile=100.0%, empirical p(random >= observed)=9.99e-04.
- GSE165816_scRNA: observed diff=2.324, random 99th percentile=0.405, observed percentile=100.0%, empirical p(random >= observed)=9.99e-04.
- GSE134431_bulk_all_sample_z: observed diff=0.878, random 99th percentile=0.348, observed percentile=100.0%, empirical p(random >= observed)=9.99e-04.
- GSE134431_bulk_outcome_only_z: observed diff=0.846, random 99th percentile=0.441, observed percentile=100.0%, empirical p(random >= observed)=9.99e-04.

## Interpretation Boundary

- The strengthened main claim is: DFU wounds that heal show a reproducible stromal active repair-remodeling program, while non-healing wounds show a relative homeostatic/quiescent-like stromal bias.
- The evidence now supports a decent translational-bioinformatics manuscript if framed as a repair-state biology and external-validation study.
- It still should not be framed as a therapeutic target paper, a clinical prediction model, or a causal HGF/MET mechanism paper.
- The random-effects meta-analysis is descriptive because only two scRNA cohorts are available for most substate readouts. Report the dataset-level effects and use the pooled estimate as a compact summary, not as the sole evidence.
- The scRNA-derived signature is partly internally validated in the scRNA cohorts and externally challenged in GSE134431 bulk. To avoid circularity criticism, emphasize the external bulk validation and the marker-panel substate validation as independent hardening layers.

## Recommended Manuscript Sentence

Across two independent single-cell DFU cohorts, sample-level stromal active repair-remodeling scores were consistently higher in healing wounds, whereas homeostatic/quiescent-like stromal scores and fractions were higher in non-healing wounds. A consensus stromal signature derived from single-cell fibroblast/stromal pseudobulk profiles retained the same direction in an external bulk DFU healing cohort and remained positive under top-gene removal, rank-based scoring, and expression/variance-matched random gene-set controls.

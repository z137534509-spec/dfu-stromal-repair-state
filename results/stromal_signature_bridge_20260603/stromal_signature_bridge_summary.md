# scRNA-derived stromal signature bridge validation

Date: 2026-06-03

## Decision

The scRNA-derived stromal signature shows supportive external bulk outcome validation.

## Signature Construction

- Fibroblast/stromal pseudobulk expression was aggregated from GSE231643 and GSE165816 scRNA using the existing marker-inferred cell assignments.
- Genes were selected only from scRNA consensus direction and then tested in GSE134431 bulk outcome samples.
- Mitochondrial, ribosomal, hemoglobin, immunoglobulin, MALAT1, and sex-linked technical genes were excluded before signature selection.
- Bulk coverage: 30/30 healer-enriched genes and 30/30 nonhealer-enriched genes were available.

## Top Healer-Enriched Stromal Signature Genes

- MMP13, CXCL5, CHI3L1, CHI3L2, CXCL6, CCL20, COL10A1, PTPRN, SAA1, C15orf48, HAS1, IL7R, LBP, CXCL13, DGKI

## Top Non-Healer-Enriched Stromal Signature Genes

- CXCL14, HS3ST6, CRABP1, F10, ITIH5, PRSS12, BMP4, SELENOP, ROBO2, HPSE2, APCDD1, APOD, SLPI, LINC01091, MMP27

## GSE134431 Bulk Outcome Validation

- Healer stromal signature score: diff=0.901, perm p=0.04895, Cliff=0.667, LODO=13/13
- Non-healer stromal signature score: diff=0.024, perm p=0.9272, Cliff=-0.190, LODO=9/13
- Stromal signature balance: diff=0.878, perm p=0.04196, Cliff=0.619, LODO=13/13

## Interpretation Boundary

- This is a bulk-scRNA bridge, not proof that the same cells are directly measured in bulk.
- Because the signature was derived from public scRNA cohorts with small donor counts, it should support the repair-state model rather than serve as a standalone clinical predictor.
- A positive bulk bridge would support main-text inclusion; a null bridge should be reported as a boundary and keep the manuscript centered on scRNA donor-level evidence.

# Hard-evidence validation for DFU repair-state model

Date: 2026-06-03

## Decision

The strongest supported manuscript route is a fibroblast/stromal repair-remodeling state model, not an HGF/MET target paper and not a one-dimensional biomarker score.

## Fibroblast/Stromal Pseudobulk

All statistics below are sample-level within inferred fibroblast/stromal compartments.

### GSE231643

- Repair-remodeling axis: diff=0.873, perm p=0.08929, Cliff=0.733, LODO=8/8
- ECM-remodeling axis: diff=0.889, perm p=0.1071, Cliff=0.733, LODO=8/8
- Repair minus stress axis: diff=0.553, perm p=0.1429, Cliff=0.733, LODO=8/8

### GSE165816

- Repair-remodeling axis: diff=0.374, perm p=0.04196, Cliff=0.733, LODO=14/14
- ECM-remodeling axis: diff=0.499, perm p=0.02398, Cliff=0.689, LODO=14/14
- Repair minus stress axis: diff=0.185, perm p=0.1484, Cliff=0.378, LODO=14/14

### Combined Direction

- Repair-remodeling axis: Fisher p=0.02468; directions=GSE231643_scRNA:0.873;GSE165816_scRNA:0.374
- ECM-remodeling axis: Fisher p=0.01789; directions=GSE231643_scRNA:0.889;GSE165816_scRNA:0.499
- Repair minus stress axis: Fisher p=0.1029; directions=GSE231643_scRNA:0.553;GSE165816_scRNA:0.185

## Stromal Cell-State Proportions

- GSE231643_scRNA / Active remodeling/stress stromal: diff=0.223, perm p=0.1071, LODO=8/8
- GSE165816_scRNA / Active remodeling/stress stromal: diff=0.156, perm p=0.02697, LODO=14/14
- GSE231643_scRNA / Repair-dominant stromal: diff=0.058, perm p=0.5536, LODO=8/8
- GSE165816_scRNA / Repair-dominant stromal: diff=0.050, perm p=0.2897, LODO=14/14
- GSE165816_scRNA / Stress-dominant stromal: diff=-0.009, perm p=0.7607, LODO=13/14
- GSE231643_scRNA / Stress-dominant stromal: diff=-0.053, perm p=0.5714, LODO=7/8

## Two-Dimensional Balance Model

The balance model stores repair-remodeling and stress-inflammatory axes separately. This is intended to explain why bulk data can show both repair and stress activation in Healers while a simple core-minus-stress index fails.

Quadrant distributions are in `repair_state_balance_quadrant_distribution.csv`.

## Interpretation Boundary

- This supports a repair-state biology manuscript route.
- It does not support HGF/MET as the main causal target.
- It does not yet replace formal reference mapping or fibroblast subclustering.
- The next step should focus on stromal subcluster definition and donor-level pseudobulk meta-analysis after formal annotation.

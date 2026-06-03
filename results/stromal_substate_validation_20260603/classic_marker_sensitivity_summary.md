# Classic fibroblast/wound marker sensitivity

Date: 2026-06-03

This sensitivity uses sample-level fibroblast/stromal pseudobulk expression, not cell-level substate fractions.

## Coverage

- classic_wound_activation: 10/10 genes present.
- classic_homeostatic_universal: 8/8 genes present.
- classic_myofibroblast: 6/6 genes present.
- classic_pericyte_like: 5/5 genes present.
- classic_chemokine_stromal: 7/7 genes present.
- classic_proliferative: 5/5 genes present.

## Combined Results

- classic_wound_activation_z: Fisher p=0.001406, direction=positive, diffs=GSE231643_scRNA:1.405;GSE165816_scRNA:1.584, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_activation_minus_homeostatic_z: Fisher p=0.001563, direction=positive, diffs=GSE231643_scRNA:2.398;GSE165816_scRNA:2.284, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_chemokine_stromal_z: Fisher p=0.008877, direction=positive, diffs=GSE231643_scRNA:1.495;GSE165816_scRNA:1.2, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_myofibroblast_z: Fisher p=0.05584, direction=mixed, diffs=GSE231643_scRNA:-1.024;GSE165816_scRNA:1.139, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_proliferative_z: Fisher p=0.06761, direction=positive, diffs=GSE231643_scRNA:0.9365;GSE165816_scRNA:1.128, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_homeostatic_universal_z: Fisher p=0.2071, direction=negative, diffs=GSE231643_scRNA:-0.9927;GSE165816_scRNA:-0.7, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- classic_pericyte_like_z: Fisher p=0.2161, direction=mixed, diffs=GSE231643_scRNA:-1.557;GSE165816_scRNA:0.1739, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:11/14

## Interpretation Boundary

- Classic panels are used as sensitivity and annotation support, not as a separate discovery claim.
- Wound activation markers overlap with generic fibroblast activation; use repair-associated or wound-activation-associated language rather than causal repair labels.

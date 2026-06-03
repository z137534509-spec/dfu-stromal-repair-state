# Fibroblast/stromal substate hardening

Date: 2026-06-03

## Decision

This analysis hardens the central stromal claim by assigning marker-panel stromal substates within the existing fibroblast/stromal compartment and testing all outcomes at the sample level.

## Panel Coverage

- GSE165816_scRNA / active_repair_remodeling: at least 12/16 panel genes present across samples.
- GSE165816_scRNA / contractile_perivascular_like: at least 11/11 panel genes present across samples.
- GSE165816_scRNA / ecm_structural: at least 11/11 panel genes present across samples.
- GSE165816_scRNA / endothelial_negative: at least 5/5 panel genes present across samples.
- GSE165816_scRNA / fibroblast_core: at least 8/8 panel genes present across samples.
- GSE165816_scRNA / homeostatic_quiescent_like: at least 14/14 panel genes present across samples.
- GSE165816_scRNA / inflammatory_cytokine: at least 10/10 panel genes present across samples.
- GSE165816_scRNA / keratinocyte_negative: at least 5/6 panel genes present across samples.
- GSE165816_scRNA / lymphocyte_negative: at least 5/6 panel genes present across samples.
- GSE165816_scRNA / macrophage_negative: at least 7/7 panel genes present across samples.
- GSE165816_scRNA / neutrophil_negative: at least 2/4 panel genes present across samples.
- GSE165816_scRNA / proliferative: at least 9/9 panel genes present across samples.
- GSE231643_scRNA / active_repair_remodeling: at least 16/16 panel genes present across samples.
- GSE231643_scRNA / contractile_perivascular_like: at least 11/11 panel genes present across samples.
- GSE231643_scRNA / ecm_structural: at least 11/11 panel genes present across samples.
- GSE231643_scRNA / endothelial_negative: at least 5/5 panel genes present across samples.
- GSE231643_scRNA / fibroblast_core: at least 8/8 panel genes present across samples.
- GSE231643_scRNA / homeostatic_quiescent_like: at least 14/14 panel genes present across samples.
- GSE231643_scRNA / inflammatory_cytokine: at least 10/10 panel genes present across samples.
- GSE231643_scRNA / keratinocyte_negative: at least 6/6 panel genes present across samples.
- GSE231643_scRNA / lymphocyte_negative: at least 6/6 panel genes present across samples.
- GSE231643_scRNA / macrophage_negative: at least 7/7 panel genes present across samples.
- GSE231643_scRNA / neutrophil_negative: at least 4/4 panel genes present across samples.
- GSE231643_scRNA / proliferative: at least 9/9 panel genes present across samples.

## Main Score-Level Results

- GSE231643 active repair-remodeling z: diff=0.833, perm p=0.01786, Cliff=1.000, LODO=8/8
- GSE165816 active repair-remodeling z: diff=0.620, perm p=0.01149, Cliff=0.867, LODO=14/14
- Combined active repair-remodeling z: Fisher p=0.001947, direction=positive, diffs=GSE231643_scRNA:0.8331;GSE165816_scRNA:0.62
- Combined active-minus-homeostatic z: Fisher p=0.0009209, direction=positive, diffs=GSE231643_scRNA:1.838;GSE165816_scRNA:1.612
- Combined repair-inflammatory z: Fisher p=0.01979, direction=positive, diffs=GSE231643_scRNA:0.6876;GSE165816_scRNA:0.5274

## Main Substate-Fraction Results

- Active repair-remodeling stromal: Fisher p=0.01612, direction=positive, diffs=GSE231643_scRNA:0.1797;GSE165816_scRNA:0.1386
- Homeostatic/quiescent-like stromal: Fisher p=0.003047, direction=negative, diffs=GSE231643_scRNA:-0.3215;GSE165816_scRNA:-0.4063
- ECM-structural stromal: Fisher p=0.2399, direction=positive, diffs=GSE231643_scRNA:0.139;GSE165816_scRNA:0.09327
- Inflammatory-cytokine stromal: Fisher p=0.2368, direction=positive, diffs=GSE231643_scRNA:0.08951;GSE165816_scRNA:0.09098
- Contractile/perivascular-like stromal: Fisher p=0.4871, direction=mixed, diffs=GSE231643_scRNA:-0.07881;GSE165816_scRNA:0.03758
- Proliferative stromal: Fisher p=0.2044, direction=mixed, diffs=GSE231643_scRNA:-0.001278;GSE165816_scRNA:0.0479

## Top Combined Metrics

- active_minus_homeostatic_z: Fisher p=0.0009209, FDR=0.01146, direction=positive, diffs=GSE231643_scRNA:1.838;GSE165816_scRNA:1.612, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- active_repair_remodeling_score_z: Fisher p=0.001947, FDR=0.01146, direction=positive, diffs=GSE231643_scRNA:0.8331;GSE165816_scRNA:0.62, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- homeostatic_quiescent_like_score_z: Fisher p=0.002023, FDR=0.01146, direction=negative, diffs=GSE231643_scRNA:-1.004;GSE165816_scRNA:-0.9922, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- state_fraction:Homeostatic/quiescent-like stromal: Fisher p=0.003047, FDR=0.01295, direction=negative, diffs=GSE231643_scRNA:-0.3215;GSE165816_scRNA:-0.4063, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- state_fraction:Active repair-remodeling stromal: Fisher p=0.01612, FDR=0.0548, direction=positive, diffs=GSE231643_scRNA:0.1797;GSE165816_scRNA:0.1386, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- repair_inflammatory_z: Fisher p=0.01979, FDR=0.05606, direction=positive, diffs=GSE231643_scRNA:0.6876;GSE165816_scRNA:0.5274, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- inflammatory_cytokine_score_z: Fisher p=0.1325, FDR=0.2912, direction=positive, diffs=GSE231643_scRNA:0.5421;GSE165816_scRNA:0.4348, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- contractile_perivascular_like_score_z: Fisher p=0.1486, FDR=0.2912, direction=mixed, diffs=GSE231643_scRNA:-0.2474;GSE165816_scRNA:0.2966, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- proliferative_score_z: Fisher p=0.1721, FDR=0.2912, direction=mixed, diffs=GSE231643_scRNA:-0.01571;GSE165816_scRNA:0.2335, LODO=GSE231643_scRNA:5/8;GSE165816_scRNA:14/14
- fibroblast_stromal_fraction: Fisher p=0.2003, FDR=0.2912, direction=positive, diffs=GSE231643_scRNA:0.1394;GSE165816_scRNA:0.1213, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14
- state_fraction:Proliferative stromal: Fisher p=0.2044, FDR=0.2912, direction=mixed, diffs=GSE231643_scRNA:-0.001278;GSE165816_scRNA:0.0479, LODO=GSE231643_scRNA:5/8;GSE165816_scRNA:14/14
- ecm_structural_score_z: Fisher p=0.2318, FDR=0.2912, direction=positive, diffs=GSE231643_scRNA:0.2651;GSE165816_scRNA:0.2066, LODO=GSE231643_scRNA:8/8;GSE165816_scRNA:14/14

## Interpretation Boundary

- This is marker-panel substate hardening, not definitive reference-mapped fibroblast taxonomy.
- State labels should be described as repair-remodeling, homeostatic/quiescent-like, contractile/perivascular-like, inflammatory-cytokine, and proliferative programs.
- All outcome statistics are sample-level to avoid single-cell pseudoreplication.
- These results can strengthen Figure 2-3, but formal spatial/protein validation is still missing.

# Cell-source validation of locked DFU repair modules

Date: 2026-06-03

## Decision

This is a broad marker-inferred cell-source screen, not a final single-cell annotation. It is sufficient to decide whether the project has a plausible cell-source layer before investing in full annotation.

## Top Module UMI Sources

### GSE231643_scRNA
- repair_readiness_core: Fibroblast_stromal 0.90; Fibroblast_stromal 0.66; Endothelial 0.14; Pericyte_smooth_muscle 0.10; Pericyte_smooth_muscle 0.04
- ecm_remodeling_axis: Fibroblast_stromal 0.84; Fibroblast_stromal 0.52; Endothelial 0.14; Macrophage_monocyte 0.12; Pericyte_smooth_muscle 0.09
- nonhealing_stress: Fibroblast_stromal 0.52; Endothelial 0.27; Macrophage_monocyte 0.25; Macrophage_monocyte 0.21; Fibroblast_stromal 0.21
- hgf_met_axis: Fibroblast_stromal 0.91; Fibroblast_stromal 0.51; Endothelial 0.23; Neutrophil 0.07; Macrophage_monocyte 0.07

### GSE165816_scRNA
- repair_readiness_core: Fibroblast_stromal 0.74; Fibroblast_stromal 0.66; Pericyte_smooth_muscle 0.16; Pericyte_smooth_muscle 0.14; Endothelial 0.08
- ecm_remodeling_axis: Fibroblast_stromal 0.73; Fibroblast_stromal 0.58; Pericyte_smooth_muscle 0.14; Pericyte_smooth_muscle 0.14; Macrophage_monocyte 0.11
- nonhealing_stress: Macrophage_monocyte 0.37; Endothelial 0.30; Fibroblast_stromal 0.25; Macrophage_monocyte 0.24; Endothelial 0.20
- hgf_met_axis: Fibroblast_stromal 0.54; Fibroblast_stromal 0.35; Endothelial 0.25; Endothelial 0.18; Pericyte_smooth_muscle 0.16

### GSE223964_h5ad_reference
- repair_readiness_core: Fibroblast_stromal 0.26; Keratinocyte 0.08; Endothelial 0.06; Neutrophil 0.05; Pericyte_smooth_muscle 0.02
- ecm_remodeling_axis: Fibroblast_stromal 0.22; Keratinocyte 0.08; Endothelial 0.06; Neutrophil 0.06; Macrophage_monocyte 0.03
- nonhealing_stress: Endothelial 0.14; Fibroblast_stromal 0.11; Neutrophil 0.10; Keratinocyte 0.08; Macrophage_monocyte 0.04
- hgf_met_axis: Fibroblast_stromal 0.24; Keratinocyte 0.13; Endothelial 0.06; Macrophage_monocyte 0.03; Neutrophil 0.02

## Outcome Direction By Inferred Cell Type

Positive values mean Healer > Non-Healer in that inferred cell type.

### GSE231643_scRNA
- ecm_remodeling_axis / Fibroblast_stromal: diff=0.889, n=5/3
- ecm_remodeling_axis / Melanocyte: diff=0.782, n=5/3
- ecm_remodeling_axis / Neutrophil: diff=0.399, n=5/3
- ecm_remodeling_axis / Endothelial: diff=0.319, n=5/3
- ecm_remodeling_axis / Mast: diff=0.110, n=5/3
- ecm_remodeling_axis / Pericyte_smooth_muscle: diff=0.091, n=5/3
- ecm_remodeling_axis / Unassigned: diff=0.066, n=5/3
- ecm_remodeling_axis / B_plasma: diff=0.031, n=5/2
- ecm_remodeling_axis / T_NK: diff=-0.039, n=5/3
- ecm_remodeling_axis / Macrophage_monocyte: diff=-0.095, n=5/3
- ecm_remodeling_axis / Keratinocyte: diff=-0.150, n=2/3
- nonhealing_stress / Endothelial: diff=0.361, n=5/3
- nonhealing_stress / Keratinocyte: diff=0.335, n=2/3
- nonhealing_stress / Neutrophil: diff=-0.038, n=5/3
- nonhealing_stress / Fibroblast_stromal: diff=-0.073, n=5/3
- nonhealing_stress / T_NK: diff=-0.129, n=5/3
- nonhealing_stress / Mast: diff=-0.147, n=5/3
- nonhealing_stress / B_plasma: diff=-0.178, n=5/2
- nonhealing_stress / Unassigned: diff=-0.230, n=5/3
- nonhealing_stress / Pericyte_smooth_muscle: diff=-0.254, n=5/3
- nonhealing_stress / Melanocyte: diff=-0.298, n=5/3
- nonhealing_stress / Macrophage_monocyte: diff=-0.504, n=5/3
- repair_readiness_core / Fibroblast_stromal: diff=0.856, n=5/3
- repair_readiness_core / Neutrophil: diff=0.363, n=5/3

### GSE165816_scRNA
- ecm_remodeling_axis / Melanocyte: diff=0.684, n=4/3
- ecm_remodeling_axis / Fibroblast_stromal: diff=0.499, n=9/5
- ecm_remodeling_axis / Keratinocyte: diff=0.337, n=9/5
- ecm_remodeling_axis / Endothelial: diff=0.258, n=9/5
- ecm_remodeling_axis / Pericyte_smooth_muscle: diff=0.201, n=9/5
- ecm_remodeling_axis / Macrophage_monocyte: diff=0.156, n=9/5
- ecm_remodeling_axis / Unassigned: diff=0.141, n=9/5
- ecm_remodeling_axis / Neutrophil: diff=0.075, n=9/5
- ecm_remodeling_axis / T_NK: diff=0.067, n=9/5
- ecm_remodeling_axis / B_plasma: diff=0.055, n=9/5
- ecm_remodeling_axis / Mast: diff=-0.226, n=9/5
- nonhealing_stress / Endothelial: diff=0.253, n=9/5
- nonhealing_stress / Melanocyte: diff=0.129, n=4/3
- nonhealing_stress / Neutrophil: diff=0.093, n=9/5
- nonhealing_stress / Pericyte_smooth_muscle: diff=0.080, n=9/5
- nonhealing_stress / B_plasma: diff=0.070, n=9/5
- nonhealing_stress / Macrophage_monocyte: diff=0.068, n=9/5
- nonhealing_stress / Fibroblast_stromal: diff=0.067, n=9/5
- nonhealing_stress / Unassigned: diff=0.067, n=9/5
- nonhealing_stress / Keratinocyte: diff=0.042, n=9/5
- nonhealing_stress / Mast: diff=0.039, n=9/5
- nonhealing_stress / T_NK: diff=-0.017, n=9/5
- repair_readiness_core / Melanocyte: diff=0.308, n=4/3
- repair_readiness_core / Fibroblast_stromal: diff=0.248, n=9/5

## Interpretation Boundary

- HGF/MET should remain a minor explanatory axis unless it localizes clearly to a biologically relevant source and shows outcome direction.
- If repair-core and ECM-remodeling concentrate in fibroblast/stromal or keratinocyte compartments with consistent Healer direction, the repair-state article route remains viable.
- If sources are dominated by unassigned cells or contradict between GSE231643 and GSE165816, the project should not proceed to manuscript drafting.

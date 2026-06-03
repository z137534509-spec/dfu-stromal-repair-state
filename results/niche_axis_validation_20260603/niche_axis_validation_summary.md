# Focused niche-axis validation for DFU repair-state model

Date: 2026-06-03

## Decision

This is a focused sample-level ligand-receptor screen across two DFU scRNA cohorts. It is intended to nominate repair-niche axes, not to replace full CellChat/LIANA analysis or experimental validation.

## Gene Coverage

- GSE165816_scRNA: 29/30 LR genes present in the matrix.
- GSE231643_scRNA: 30/30 LR genes present in the matrix.

## Top Replicated Healer-Enriched Axes

- Fibroblast_to_Macrophage_CXCL12_CXCR4: Fisher p=0.102, FDR=0.2379, diffs=GSE165816_scRNA:0.2946;GSE231643_scRNA:0.6308, LODO=GSE165816_scRNA:13/14;GSE231643_scRNA:8/8
- Neutrophil_to_Fibroblast_IL6_IL6R_IL6ST: Fisher p=0.1566, FDR=0.3289, diffs=GSE165816_scRNA:0.1437;GSE231643_scRNA:0.1232, LODO=GSE165816_scRNA:14/14;GSE231643_scRNA:6/8
- Macrophage_to_Fibroblast_TGFB1_TGFBR1: Fisher p=0.2881, FDR=0.5501, diffs=GSE165816_scRNA:0.1899;GSE231643_scRNA:1.084, LODO=GSE165816_scRNA:14/14;GSE231643_scRNA:8/8
- Macrophage_to_Fibroblast_IL6_IL6R_IL6ST: Fisher p=0.3787, FDR=0.6627, diffs=GSE165816_scRNA:0.0921;GSE231643_scRNA:0.1123, LODO=GSE165816_scRNA:14/14;GSE231643_scRNA:7/8
- Fibroblast_to_Endothelial_VEGFA_KDR: Fisher p=0.6097, FDR=0.8536, diffs=GSE165816_scRNA:0.2252;GSE231643_scRNA:0.3546, LODO=GSE165816_scRNA:14/14;GSE231643_scRNA:8/8
- Fibroblast_to_Endothelial_VEGFA_FLT1: Fisher p=0.6591, FDR=0.865, diffs=GSE165816_scRNA:0.1411;GSE231643_scRNA:0.4261, LODO=GSE165816_scRNA:13/14;GSE231643_scRNA:8/8
- Macrophage_to_Fibroblast_TNF_TNFRSF1B: Fisher p=0.9938, FDR=0.9938, diffs=GSE165816_scRNA:0.004671;GSE231643_scRNA:0.008142, LODO=GSE165816_scRNA:8/14;GSE231643_scRNA:5/8

## Top Replicated Non-Healer-Enriched Axes

- Macrophage_to_Fibroblast_SPP1_CD44: Fisher p=0.8554, FDR=0.9454, diffs=GSE165816_scRNA:-0.00829;GSE231643_scRNA:-0.9496, LODO=GSE165816_scRNA:8/14;GSE231643_scRNA:7/8
- Macrophage_to_Fibroblast_TNF_TNFRSF1A: Fisher p=0.9936, FDR=0.9938, diffs=GSE165816_scRNA:-0.00837;GSE231643_scRNA:-0.07843, LODO=GSE165816_scRNA:7/14;GSE231643_scRNA:5/8

## HGF/MET Boundary

- GSE165816_scRNA Fibroblast_to_Keratinocyte_HGF_MET: diff=0.0419, perm p=0.3282, LODO=14/14
- GSE231643_scRNA Fibroblast_to_Keratinocyte_HGF_MET: diff=-0.1144, perm p=0.01786, LODO=8/8

## Interpretation Boundary

- These scores are sample-level ligand expression x receptor expression products, with an abundance-weighted version that also reflects source/target cell fractions.
- The results are directional and hypothesis-generating because cell types are marker-inferred and interactions are a focused curated panel.
- Axes with replicated direction across both scRNA cohorts are stronger than single-cohort nominal hits.
- Nominal p values and FDR are both reported; the manuscript should avoid causal wording unless an orthogonal validation layer is added.

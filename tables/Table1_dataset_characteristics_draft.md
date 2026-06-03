# Table 1. Dataset Characteristics and Evidence Roles

| Dataset | Data type | Disease/context | Outcome/contrast | Evidence role | Main use in manuscript | Boundary note |
|---|---|---|---|---|---|---|
| GSE231643 | scRNA-seq | DFU | Healer vs Non-Healer | Single-cell discovery/replication layer | Sample-level stromal repair-remodeling scores and consensus signature scoring | Source metadata and sample counts must be verified before final submission |
| GSE165816 | scRNA-seq | Foot skin/DFU | Healed DFU vs non-healing DFU and related controls | Independent scRNA validation | Stromal substate replication and consensus signature scoring | Also used in a prior Biology Direct DFU endothelial paper; differentiation must be explicit |
| GSE134431 | Bulk transcriptomics | DFU | Healing outcome | External cross-platform outcome validation | Testing scRNA-derived stromal signature balance | Bulk tissue cannot prove stromal cell origin by itself |
| GSE199939 | Bulk transcriptomics | DFU vs control | Disease context | Background/context only | Supports tissue-level DFU perturbation if needed | Not a healing-outcome validation cohort |
| GSE166120 | GeoMx/spatial-like ROI | DFU/wound context | Region-level/contextual | Boundary/context | Optional spatial-like context | Not supportive enough for primary healing claim |
| FinnGen/protein-QTL screen | Genetic/proteogenomic resources | Lower-limb ulcer proxy and target-related evidence | Genetic target prioritization | Negative/boundary evidence | HGF/MET should not be main mechanism | Proxy phenotype and target evidence are insufficient for causal claim |

## Finalization tasks

- Fill exact sample counts, tissue source, platform, and accession URLs.
- Add source citation for each dataset.
- Confirm whether GSE231643 and GSE134431 have associated manuscripts or should be cited via GEO records only.

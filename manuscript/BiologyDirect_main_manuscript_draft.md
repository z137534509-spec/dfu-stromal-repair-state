# Cross-cohort single-cell and bulk transcriptomic validation of a stromal repair-remodeling state in diabetic foot ulcer healing

Article type: Research

Target journal: Biology Direct

Draft version: 2026-06-03

## Author information

Zhong Shaowen^1; Sun Quan^1,*

^1 Department of Endocrinology, The Second Affiliated Hospital of Shaoyang University, Shaoyang, Hunan, P.R. China

*Correspondence: Sun Quan, Department of Endocrinology, The Second Affiliated Hospital of Shaoyang University, No. 16 Baoqing West Road, Shaoyang, Hunan 422000, P.R. China. Email: quansun.md@outlook.com. Telephone: +86-739-5314304. ORCID: 0009-0006-2931-5462.

Author email addresses: Zhong Shaowen, z137534509@gmail.com; Sun Quan, quansun.md@outlook.com.

## Abstract

### Background

Diabetic foot ulcers (DFUs) that fail to heal represent a major complication of diabetes, but the cellular programs that distinguish healing from non-healing wounds remain incompletely resolved. Single-cell RNA sequencing has enabled cell-type-resolved analysis of DFU tissue, yet many studies remain vulnerable to single-cohort interpretation, cell-level pseudoreplication, and single-gene target overclaiming. We asked whether a stromal repair-state signal associated with DFU healing is reproducible across independent single-cell cohorts and detectable in an external bulk transcriptomic healing-outcome cohort.

### Methods

We analyzed two public DFU single-cell RNA-seq cohorts with healing or non-healing annotations and one independent bulk transcriptomic cohort with wound-healing outcome. Fibroblast/stromal repair-remodeling and homeostatic/quiescent-like programs were evaluated at the sample level using marker-panel scores, state fractions, pseudobulk-derived stromal signatures, exact permutation testing, effect-size summaries, and small-k random-effects meta-analysis. A consensus stromal signature was derived from single-cell fibroblast/stromal pseudobulk profiles and tested in the external bulk cohort. Robustness was assessed by leave-one-dataset or leave-one-sample procedures, top-gene removal, rank-based scoring, and expression/variance-matched random gene-set controls. Focused ligand-receptor and HGF/MET-related analyses were used as boundary analyses rather than as primary mechanistic claims.

### Results

Across the two single-cell cohorts, healing samples showed a consistent increase in stromal active repair-remodeling scores and active-minus-homeostatic balance, whereas non-healing samples showed relatively higher homeostatic/quiescent-like stromal signals. In effect-size summaries, active-minus-homeostatic stromal score showed a pooled Hedges g of 2.071 (95% CI 1.008 to 3.133; meta p = 1.33e-4), active repair-remodeling score showed a pooled Hedges g of 1.739 (95% CI 0.754 to 2.724; meta p = 5.38e-4), and homeostatic/quiescent-like score showed an inverse association with healing (pooled Hedges g = -1.906; 95% CI -3.196 to -0.616; meta p = 0.00378). A consensus stromal signature balance was also associated with healing across the two single-cell cohorts and the external bulk cohort (pooled Hedges g = 1.745; 95% CI 0.960 to 2.529; meta p = 1.30e-5). In the external bulk cohort, the scRNA-derived stromal signature remained higher in healing samples under all-sample and outcome-only normalization. After removing the top 15 genes from each signature direction, the signal remained positive in all tested scoring contexts. Matched random gene-set controls showed that the observed stromal signature differences exceeded the 99th percentile of random controls in all cohorts and scoring contexts.

### Conclusions

DFU healing is associated with a reproducible stromal active repair-remodeling transcriptional state, whereas non-healing wounds show a relative homeostatic/quiescent-like stromal bias. These findings support a cross-cohort stromal repair-state framework for interpreting DFU healing biology and nominate stromal repair remodeling as a candidate biological context for future functional validation. The current evidence supports a reproducible transcriptomic association and repair-state hypothesis, not a causal therapeutic target or a prospective clinical prediction model.

## Keywords

Diabetic foot ulcer; wound healing; single-cell RNA sequencing; fibroblast; stromal cell; transcriptomics; bulk RNA-seq; repair remodeling; public omics; reproducibility

## 1. Introduction

Diabetic foot ulcers are among the most severe tissue complications of diabetes and are characterized by persistent inflammation, impaired re-epithelialization, defective angiogenesis, extracellular matrix remodeling abnormalities, and dysregulated stromal-immune communication [1-3]. Although many candidate genes and pathways have been proposed for DFU progression, wound healing is unlikely to be explained by one target or one isolated cell type. Instead, the wound bed contains epithelial, immune, endothelial, neural, and stromal components whose relative abundance and transcriptional states vary across patients, tissue regions, and disease stages.

Single-cell RNA sequencing has substantially improved the resolution with which human DFU tissue can be interpreted. The public DFU single-cell cohort GSE165816 has become a central resource for studying healed and non-healed foot skin [4], and recent work has used it to characterize endothelial heterogeneity and candidate mechanisms associated with DFU healing [7]. However, reuse of a single dataset creates a reproducibility challenge. Many single-cell disease studies treat cells as independent units, report visually compelling UMAPs, and nominate candidate genes without asking whether the same sample-level cell-state signal is reproducible in an independent cohort or portable to a different transcriptomic platform.

Fibroblast and broader stromal compartments are particularly relevant to this problem. Stromal cells remodel extracellular matrix, coordinate repair, regulate inflammatory cytokine tone, and influence angiogenic and epithelial responses in injured tissue. In chronic wounds, stromal cells may occupy a spectrum that ranges from quiescent/homeostatic-like states to activated repair-remodeling states. Distinguishing these states at the sample level may be more biologically informative than identifying individual hub genes. It may also reduce the risk that a public-data analysis becomes a generic differential-expression screen.

Here, we tested whether DFU healing is associated with a reproducible stromal active repair-remodeling program. We integrated two independent public DFU single-cell RNA-seq cohorts and one external bulk transcriptomic healing-outcome cohort [4-6]. Each dataset was assigned a distinct evidence function: one single-cell cohort supported stromal state discovery, a second single-cell cohort supported cross-cohort replication, and the bulk cohort tested whether the single-cell-derived stromal signal remained detectable in an independent outcome-labeled tissue dataset. We further evaluated the signal using sample-level statistics, effect-size summaries, top-gene removal, rank-based scoring, and expression/variance-matched random gene-set controls. Because prior candidate-target analyses did not yield a stable HGF/MET-centered mechanism, ligand-receptor and HGF/MET analyses were treated as exploratory boundary evidence.

Our results identify a healing-associated stromal repair-remodeling state that is reproducible across single-cell cohorts and detectable in bulk healing-outcome data. This framework complements prior DFU single-cell studies by shifting the emphasis from single-cell atlas description or single-gene target nomination to cross-cohort validation of a stromal repair-state program.

## 2. Materials and methods

### 2.1 Study design

This study was designed as a public-data, cross-cohort transcriptomic validation analysis. The primary biological question was whether healing DFU samples show a reproducible fibroblast/stromal active repair-remodeling state compared with non-healing DFU samples. The primary evidentiary principle was to analyze signals at the donor or sample level wherever possible, rather than treating individual cells as independent biological replicates.

The analysis used three main evidence layers:

1. Two independent scRNA-seq DFU cohorts to evaluate stromal substate direction, state fractions, and sample-level stromal signature scores.
2. One independent bulk transcriptomic DFU healing cohort to test cross-platform portability of the scRNA-derived stromal signature.
3. Robustness and boundary analyses to determine whether the signal depended on top-ranked genes, scoring method, random gene-set background, or an unstable HGF/MET ligand-receptor hypothesis.

### 2.2 Public datasets and evidence roles

The study analyzed GSE231643, GSE165816, and GSE134431 as the main evidence cohorts [4-6,8]. GSE231643 and GSE165816 were used as independent scRNA-seq cohorts with DFU healing or non-healing annotations. GSE134431 was used as an external bulk transcriptomic cohort with wound-healing outcome. Additional datasets and genetic analyses were used only for disease-context or boundary analyses and were not used to define the main claim.

Dataset characteristics and evidence roles are summarized in Table 1.

### 2.3 Single-cell processing and stromal compartment analysis

For each scRNA-seq dataset, available processed expression matrices and metadata were analyzed using a consistent downstream strategy. Cells were grouped by sample or donor, outcome category, and broad cell identity. Fibroblast/stromal compartments were defined using marker-supported annotations available in the source datasets and curated stromal marker logic [4,5,9]. Because the central claim concerns stromal state rather than definitive discovery of a new fibroblast subtype, we use the term "marker-inferred fibroblast/stromal compartment" throughout the manuscript.

For sample-level analyses, gene expression signals were summarized within the fibroblast/stromal compartment using pseudobulk or module-score approaches [10]. This reduced the risk of cell-level pseudoreplication and aligned the statistical unit with the biological sample.

### 2.4 Stromal repair-remodeling and homeostatic/quiescent-like scoring

We evaluated marker-panel-defined stromal programs representing active repair remodeling and homeostatic/quiescent-like stromal states. Active repair-remodeling scores were constructed from genes and pathways related to wound activation, extracellular matrix remodeling, fibroblast activation, tissue remodeling, and repair-associated stromal programs. Homeostatic/quiescent-like scores were constructed from stromal markers representing a more steady-state or less activated stromal phenotype.

For each sample, we calculated active repair-remodeling score, homeostatic/quiescent-like score, and active-minus-homeostatic balance. Where state assignment was possible, we also calculated the relative fraction of stromal cells assigned to active repair-remodeling and homeostatic/quiescent-like states.

Sample-level stromal scores, group-level score statistics, and stromal state-fraction statistics are provided in Supplementary Tables S1, S2, and S3.

### 2.5 Consensus stromal signature derivation

A consensus stromal signature was derived from fibroblast/stromal pseudobulk contrasts across the two scRNA-seq cohorts. Genes were prioritized by consistent direction across healing versus non-healing comparisons, and technical or poorly covered genes were filtered. The external bulk cohort GSE134431 was not used for gene selection.

The consensus signature was scored as a balance between healing-associated and non-healing-associated stromal genes. We evaluated the signature using z-score-based scoring, outcome-only z-score normalization in the bulk cohort, and rank-based scoring as a non-parametric sensitivity analysis.

Single-cell signature scores, external bulk signature scores, and bulk outcome-group statistics are provided in Supplementary Tables S4, S5, and S6.

### 2.6 External bulk transcriptomic validation

The scRNA-derived consensus stromal signature was tested in GSE134431. Bulk expression profiles were normalized and scored using the same positive-minus-negative signature logic. The primary external validation question was whether the stromal signature balance was higher in healing than non-healing samples. Because bulk tissue lacks single-cell resolution and may be influenced by cell composition, we interpreted bulk validation as cross-platform outcome support for the stromal state signal rather than proof of a clinical prediction model.

### 2.7 Effect-size summaries and meta-analysis

For key sample-level readouts, we calculated Hedges g with 95% confidence intervals to summarize effect magnitude. For readouts available in both scRNA-seq cohorts, small-k random-effects summaries were used as compact cross-cohort effect summaries. Because most stromal substate meta-analyses had only two cohorts, pooled estimates were interpreted descriptively and were not used as the sole evidence for any claim [12].

Multiple testing was controlled using false-discovery-rate correction across the main effect-size summaries [11].

The full effect-size and meta-analysis table is provided in Supplementary Table S7.

### 2.8 Permutation testing, leave-one-out stability, and random gene-set controls

Exact or permutation-based tests were used for group comparisons where sample size was limited. Leave-one-sample or leave-one-dataset stability checks were used to determine whether the direction of the stromal signature was robust to removal of individual samples or datasets.

To assess whether the consensus stromal signature was driven by a small number of large genes, we repeated signature scoring after removing the top 15 genes in each signature direction. To test whether the observed signal could be reproduced by arbitrary genes with similar expression properties, we generated 1000 expression/variance-bin matched random gene sets for each scoring context. The observed signature difference was compared with the random null distribution, and empirical p values were calculated as the proportion of random gene sets with a difference equal to or greater than the observed difference.

Top-gene removal, random gene-set controls, and alternative scoring-method sensitivity analyses are provided in Supplementary Tables S8, S9, and S10.

### 2.9 Focused ligand-receptor and HGF/MET boundary analyses

Focused ligand-receptor analyses were performed to evaluate whether a stable niche-axis mechanism could explain the stromal healing signal. HGF/MET was assessed because of its biological relevance to tissue repair and prior candidate-target interest. However, directionality and significance were not stable across cohorts. Therefore, HGF/MET and ligand-receptor analyses were used to define the boundary of current evidence rather than to support a primary mechanistic claim.

The focused ligand-receptor and HGF/MET boundary summary is provided in Supplementary Table S11.

### 2.10 Statistical analysis

Analyses were performed in Python and R using custom scripts and standard statistical libraries. Group differences were assessed using sample-level permutation or non-parametric procedures as appropriate for small sample sizes. Effect sizes were summarized as Hedges g. Cliff's delta was calculated where useful for non-parametric interpretation. FDR correction was applied across predefined result families. Analysis scripts and processed result tables are available in the public reproducibility repository listed under Availability of data and materials.

## 3. Results

### 3.1 A cross-cohort design separated discovery, replication, external validation, and boundary evidence

We first organized the available public data into evidence roles rather than treating all datasets as interchangeable validation resources (Fig. 1, Table 1). GSE231643 and GSE165816 provided two independent single-cell datasets with healing-related DFU annotations and sufficient stromal cell resolution for sample-level analysis. GSE134431 provided an independent bulk transcriptomic cohort with healing outcome and was reserved for cross-platform validation of the scRNA-derived stromal signature. Additional bulk, spatial-like, genetic, and ligand-receptor analyses were used as background or boundary evidence.

This design allowed us to test three linked questions. First, does a healing-associated stromal repair-remodeling state appear in more than one single-cell cohort? Second, can a single-cell-derived stromal signature be detected in an independent bulk outcome cohort? Third, do robustness analyses support a state-level signal rather than a top-gene or random gene-set artifact?

### 3.2 Healing samples showed higher stromal active repair-remodeling and lower relative homeostatic/quiescent-like signal

In both scRNA-seq cohorts, healing samples showed higher active repair-remodeling stromal scores than non-healing samples (Fig. 2). The same pattern was observed when active repair-remodeling signal was summarized as active-minus-homeostatic balance (Fig. 3). Conversely, homeostatic/quiescent-like stromal scores were relatively higher in non-healing samples.

Effect-size summaries supported a consistent direction across cohorts (Table 2; Supplementary Table S7). The active repair-remodeling score showed a pooled Hedges g of 1.739 (95% CI 0.754 to 2.724; meta p = 5.38e-4; FDR = 1.62e-3; k = 2). Active-minus-homeostatic balance showed a pooled Hedges g of 2.071 (95% CI 1.008 to 3.133; meta p = 1.33e-4; FDR = 7.34e-4; k = 2). Homeostatic/quiescent-like score showed an inverse association with healing, with a pooled Hedges g of -1.906 (95% CI -3.196 to -0.616; meta p = 0.00378; FDR = 0.00567; k = 2).

State-fraction analyses supported the same model (Supplementary Tables S1, S2, and S3). Active repair-remodeling stromal fraction was higher in healing samples (pooled Hedges g = 1.379; 95% CI 0.457 to 2.301; meta p = 0.00338; FDR = 0.00564; k = 2), whereas homeostatic/quiescent-like stromal fraction was lower in healing samples (pooled Hedges g = -1.653; 95% CI -2.614 to -0.692; meta p = 7.47e-4; FDR = 0.00187; k = 2).

### 3.3 A single-cell-derived stromal signature was detectable in an external bulk healing cohort

To test whether the stromal state signal was portable beyond single-cell data, we derived a consensus stromal signature from fibroblast/stromal pseudobulk contrasts in the two scRNA-seq cohorts and applied it to the independent bulk dataset GSE134431 (Fig. 4). GSE134431 was not used to select signature genes.

The consensus stromal signature balance was higher in healing samples across the single-cell and bulk validation contexts (Supplementary Tables S4, S5, and S6). In GSE231643, the signature balance difference was 2.970 with permutation p = 0.01786. In GSE165816, the difference was 2.324 with permutation p = 0.00350. In GSE134431, the bulk signature balance difference was 0.878 with permutation p = 0.04196 and Cliff's delta = 0.619. Outcome-only z-score sensitivity in GSE134431 gave a similar result, with difference = 0.846, p = 0.04021, and leave-one-out direction preserved in 13 of 13 tests.

Across all three cohorts, the consensus stromal signature balance showed a pooled Hedges g of 1.745 (95% CI 0.960 to 2.529; meta p = 1.30e-5; FDR = 1.94e-4; k = 3). These data suggest that the stromal repair-state signal was not restricted to the single-cell discovery context and could be detected in an independent tissue-level outcome cohort.

### 3.4 Top-gene removal and rank-based scoring supported signature-level robustness

We next tested whether the consensus stromal signature was dominated by the largest individual genes. After removing the top 15 healer-enriched and top 15 non-healer-enriched genes, z-mean signature balance remained positive in all tested contexts (Fig. 5; Supplementary Table S8). The top-gene removal differences were 2.814 in GSE231643 (p = 0.01786; Cliff's delta = 1.000; leave-one-out direction 8 of 8), 2.271 in GSE165816 (p = 0.002997; Cliff's delta = 0.867; leave-one-out direction 14 of 14), 0.766 in GSE134431 all-sample z scoring (p = 0.03438; Cliff's delta = 0.667; leave-one-out direction 13 of 13), and 0.727 in GSE134431 outcome-only z scoring (p = 0.04487; Cliff's delta = 0.714; leave-one-out direction 13 of 13).

Rank-based scoring provided an additional non-parametric sensitivity analysis (Supplementary Table S10). The full rank-balance score remained positive in GSE231643 (difference = 0.395; p = 0.01786), GSE165816 (difference = 0.269; p = 0.003996), and GSE134431 outcome-only scoring (difference = 0.132; p = 0.05128). The bulk rank-based result was borderline by p value, but its direction and effect size were consistent with the z-score-based analysis.

### 3.5 Expression/variance-matched random gene-set controls argued against a random signature artifact

To determine whether similar expression properties could generate comparable group differences by chance, we performed expression/variance-bin matched random gene-set controls. In each cohort or scoring context, 1000 random matched gene sets were generated and compared with the observed stromal signature difference (Fig. 5; Supplementary Table S9).

The observed stromal signature exceeded the 99th percentile of matched random controls in all contexts. In GSE231643, the observed difference was 2.970 compared with a random 99th percentile of 0.731 (empirical p = 0.000999). In GSE165816, the observed difference was 2.324 compared with a random 99th percentile of 0.405 (empirical p = 0.000999). In GSE134431 all-sample z scoring, the observed difference was 0.878 compared with a random 99th percentile of 0.348 (empirical p = 0.000999). In GSE134431 outcome-only z scoring, the observed difference was 0.846 compared with a random 99th percentile of 0.441 (empirical p = 0.000999).

These findings support the interpretation that the stromal signature captured a coordinated repair-state signal rather than an arbitrary high-expression or high-variance gene-set effect.

### 3.6 HGF/MET and focused niche analyses did not support a stable primary mechanism

Because HGF/MET signaling has plausible links to tissue repair, we evaluated it as a candidate niche-axis mechanism. However, the direction and significance of HGF/MET-related ligand-receptor evidence were not stable across scRNA-seq cohorts (Fig. 6; Supplementary Table S11). Broader focused ligand-receptor analyses nominated candidate microenvironmental axes, but no axis met the threshold for a strong replicated mechanism after accounting for direction and multiple-testing concerns.

We therefore did not use HGF/MET as the main mechanistic explanation. Instead, these analyses define an important boundary: the current evidence supports a reproducible stromal repair-remodeling state associated with healing, but it does not establish a causal ligand-receptor mechanism or therapeutic target.

## 4. Discussion

This study identifies a reproducible stromal active repair-remodeling state associated with DFU healing. Across two independent single-cell cohorts, healing samples showed higher stromal repair-remodeling scores and active-minus-homeostatic balance, whereas non-healing samples showed higher homeostatic/quiescent-like stromal signal. A consensus stromal signature derived from single-cell fibroblast/stromal pseudobulk profiles was detectable in an independent bulk transcriptomic healing-outcome cohort. Robustness analyses showed that the signal persisted after top-gene removal, alternative rank-based scoring, and matched random gene-set controls.

The main contribution of this work is not the nomination of a single therapeutic gene. Instead, it provides a cross-cohort framework for interpreting DFU healing as a stromal cell-state problem. This is important because chronic wound transcriptomes are heterogeneous mixtures of inflammatory, vascular, epithelial, neural, and stromal signals. Without cell-source and sample-level analysis, bulk or single-cell data can easily yield candidate genes whose apparent importance reflects cohort composition, highly expressed genes, or single-dataset artifacts.

Our findings complement prior DFU single-cell studies. A recent Biology Direct study used GSE165816 to characterize endothelial heterogeneity and healing-related mechanisms in DFU, including trajectory, communication, transcription-factor, and experimental endothelial-cell analyses [7]. Our study addresses a different question: whether the healing-associated signal in DFU is reproducible as a stromal/fibroblast repair-remodeling state across independent scRNA-seq cohorts and whether this state can be read out in an external bulk healing-outcome dataset. This distinction is central to the novelty of the present manuscript. We do not claim to supersede endothelial or immune mechanisms; rather, we identify a stromal repair-state layer that may coordinate or reflect successful wound-bed remodeling.

The biological interpretation is consistent with the known role of stromal cells in wound repair. Fibroblasts and related stromal populations regulate extracellular matrix deposition, matrix turnover, tissue tension, paracrine signaling, and the transition from inflammatory tissue damage to organized repair. A wound that heals may not simply be less inflamed; rather, it may occupy an active repair-inflammatory remodeling state in which stromal activation, matrix remodeling, and immune-stromal communication are coordinated. This interpretation explains why a one-dimensional anti-inflammatory or repair-minus-stress model may be insufficient.

The external bulk validation is a strength and should also be interpreted carefully. Bulk tissue data cannot prove that the signal originates exclusively from stromal cells. However, because the signature was derived from single-cell fibroblast/stromal pseudobulk contrasts and then tested in an independent bulk outcome cohort, the bulk result provides cross-platform support for the clinical portability of the stromal state signal. It does not constitute prospective validation of a clinical prediction model.

This work has several limitations. First, all datasets are public and retrospective, and no new experimental validation was performed. Second, stromal substate labels are marker-inferred and should not be treated as definitive new fibroblast taxonomies. Third, most scRNA substate meta-analyses include only two cohorts; pooled estimates are useful compact summaries but not replacements for cohort-level evidence. Fourth, the bulk validation cohort lacks single-cell resolution and may reflect both cell-state and cell-composition effects. Fifth, ligand-receptor and HGF/MET analyses did not identify a stable causal mechanism. Future work should test whether the stromal repair-remodeling state can be validated by spatial transcriptomics, protein-level staining, functional fibroblast assays, and prospective wound-healing cohorts.

Despite these limitations, the present analysis provides a reproducible transcriptomic framework for DFU healing biology. By separating discovery, scRNA replication, bulk outcome validation, and boundary analyses, we show that DFU healing is linked to a stromal active repair-remodeling state rather than a single unstable candidate target. This repair-state framework may help prioritize future functional experiments and guide interpretation of chronic wound transcriptomic datasets.

## 5. Conclusions

Healing DFU samples show a reproducible stromal active repair-remodeling program across independent single-cell cohorts, and this program is detectable in an external bulk transcriptomic healing-outcome cohort. Non-healing samples show a relative homeostatic/quiescent-like stromal bias. These findings support a stromal repair-state model of DFU healing and provide a reproducible computational framework for future mechanistic and translational validation.

## 6. Declarations

### Ethics approval and consent to participate

This study used publicly available de-identified transcriptomic datasets and did not involve new human participant recruitment, animal experiments, or identifiable private information. Ethics approval and consent procedures for the original cohorts were described in the source studies.

### Consent for publication

Not applicable.

### Availability of data and materials

All datasets analyzed in this study are publicly available from the Gene Expression Omnibus or other public repositories under the accessions listed in Table 1. Analysis scripts, processed result files, first-pass figure drafts, and the supplementary table workbook are available at https://github.com/z137534509-spec/dfu-stromal-repair-state. No new raw sequencing data were generated for this study.

### Competing interests

The authors declare that they have no competing interests.

### Funding

This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

### Authors' contributions

Zhong Shaowen conceived the study, designed the computational analysis, curated public datasets, performed analyses, generated figures, interpreted results, and drafted the manuscript. Sun Quan conceived and supervised the study, contributed to methodological design and project administration, interpreted results, and critically revised the manuscript. Both authors reviewed and approved the final manuscript.

### Acknowledgements

We thank the investigators who generated and deposited the public DFU transcriptomic datasets used in this study.

### Use of AI-assisted tools

AI-assisted writing and editing tools were used to help organize, summarize, and language-polish parts of the manuscript draft. All scientific interpretations, analyses, and final content were reviewed and approved by the authors.

## 7. References

1. Jeffcoate WJ, Vileikyte L, Boyko EJ, Armstrong DG, Boulton AJM. Current challenges and opportunities in the prevention and management of diabetic foot ulcers. Diabetes Care. 2018;41:645-652. https://doi.org/10.2337/dc17-1836.
2. Eming SA, Martin P, Tomic-Canic M. Wound repair and regeneration: mechanisms, signaling, and translation. Sci Transl Med. 2014;6:265sr6. https://doi.org/10.1126/scitranslmed.3009337.
3. Davis FM, Kimball A, Boniakowski A, Gallagher KA. Dysfunctional wound healing in diabetic foot ulcers: new crossroads. Curr Diab Rep. 2018;18:2. https://doi.org/10.1007/s11892-018-0970-z.
4. Theocharidis G, Thomas BE, Sarkar D, et al. Single cell transcriptomic landscape of diabetic foot ulcers. Nat Commun. 2022;13:181. https://doi.org/10.1038/s41467-021-27801-8.
5. Choi D, Bakhtiari M, Pilcher W, et al. Single-Cell Analysis of Debrided Diabetic Foot Ulcers Reveals Dysregulated Wound Healing Environment in Non-Hispanic Black Patients. J Invest Dermatol. 2025;145:678-690. https://doi.org/10.1016/j.jid.2024.07.017.
6. Sawaya AP, Stone RC, Brooks SR, et al. Deregulated immune cell recruitment orchestrated by FOXM1 impairs human diabetic wound healing. Nat Commun. 2020;11:4678. https://doi.org/10.1038/s41467-020-18276-0.
7. Zhao S, Yu H, Li Z, et al. Single-cell RNA sequencing reveals a new mechanism of endothelial cell heterogeneity and healing in diabetic foot ulcers. Biol Direct. 2025;20:34. https://doi.org/10.1186/s13062-025-00628-9.
8. Edgar R, Domrachev M, Lash AE. Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. Nucleic Acids Res. 2002;30:207-210. https://doi.org/10.1093/nar/30.1.207.
9. Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. Cell. 2021;184:3573-3587.e29. https://doi.org/10.1016/j.cell.2021.04.048.
10. Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun. 2020;11:6077. https://doi.org/10.1038/s41467-020-19894-4.
11. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57:289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x.
12. Hedges LV, Olkin I. Statistical Methods for Meta-Analysis. Orlando: Academic Press; 1985.

## 8. Figure legends

### Figure 1. Study design and dataset evidence roles.

Schematic of the cross-cohort transcriptomic validation design. Two independent DFU scRNA-seq cohorts were used to evaluate fibroblast/stromal substate direction and sample-level repair-remodeling scores. An external bulk transcriptomic healing-outcome cohort was used to test cross-platform portability of the scRNA-derived stromal signature. Additional genetic, spatial-like, and ligand-receptor analyses were used as boundary evidence.

### Figure 2. Stromal substate definition and sample-level scoring in scRNA-seq cohorts.

Marker-inferred fibroblast/stromal compartments were evaluated for active repair-remodeling and homeostatic/quiescent-like programs. Panels show stromal state score distributions and state fractions by healing outcome in each scRNA-seq cohort.

### Figure 3. Cross-cohort effect-size summary of stromal repair-state metrics.

Forest plot showing cohort-specific and pooled Hedges g estimates for key stromal state metrics, including active repair-remodeling score, homeostatic/quiescent-like score, active-minus-homeostatic balance, and stromal state fractions. Pooled estimates are interpreted as compact summaries because most readouts include two scRNA-seq cohorts.

### Figure 4. External bulk validation of a scRNA-derived stromal signature.

Consensus stromal signature balance derived from scRNA fibroblast/stromal pseudobulk profiles was tested in GSE134431 bulk transcriptomic healing-outcome data. Panels show signature construction, single-cell cohort signal, bulk validation, and outcome-only z-score sensitivity.

### Figure 5. Signature robustness and matched random gene-set controls.

Robustness analyses show that the stromal signature remains positive after top-gene removal and under rank-based scoring. Expression/variance-matched random gene-set controls show that observed differences exceed the 99th percentile of matched random controls across tested cohorts and scoring contexts.

### Figure 6. Conceptual model and evidence boundary.

Working model in which healing DFU samples show active stromal repair-remodeling, whereas non-healing samples show relative homeostatic/quiescent-like stromal bias. HGF/MET and ligand-receptor analyses are presented as exploratory boundary evidence because no stable replicated axis was identified.

## 9. Tables

Table 1. Dataset characteristics and evidence roles.

| Dataset/resource | Data type | Disease/context | Outcome or contrast used in this manuscript | Sample structure used in primary analysis | Evidence role | Boundary note |
|---|---|---|---|---|---|---|
| GSE231643 | scRNA-seq | Debrided DFU tissue | Healer vs non-healer | 8 samples: 5 healer and 3 non-healer | Single-cell stromal discovery and sample-level validation; consensus stromal signature scoring | Small sample size; donor/sample-level inference emphasized |
| GSE165816 | scRNA-seq | DFU and foot-skin wound context | Healed/healing-associated vs non-healing DFU context | 14 samples: 9 healer and 5 non-healer in the current stromal analysis | Independent scRNA validation of stromal substates and consensus signature scoring | Also used in a prior Biology Direct DFU endothelial study; the present study focuses on stromal/fibroblast repair-state validation |
| GSE134431 | Bulk transcriptomics | DFU wound tissue | Healing outcome | 13 samples: 7 healer and 6 non-healer | External cross-platform validation of the scRNA-derived stromal signature | Bulk tissue cannot prove stromal cell origin or prospective clinical prediction |
| GSE166120 | GeoMx/spatial-like wound resource | DFU/wound tissue context | Region-level or contextual wound signal | Not used for primary sample-level healing claims | Boundary/context resource for tissue interpretation | Contextual only; not treated as independent healing-outcome validation |
| GSE199939 | Bulk transcriptomics | DFU disease context | DFU-related tissue perturbation | Not used for primary sample-level healing claims | Disease-context resource | Contextual only; not used to define the stromal repair-state claim |
| FinnGen/protein-QTL resources | Genetic/proteogenomic public resources | Lower-limb ulcer proxy and target-related evidence | Target-related boundary analysis | Not applicable | Negative or boundary evidence for HGF/MET target prioritization | Proxy phenotypes and genetic target evidence are insufficient for causal or therapeutic claims |

Table 2. Key sample-level statistics and robustness results.

| Result family | Readout | Cohorts or contexts | Main result | Interpretation |
|---|---|---|---|---|
| Stromal score meta-analysis | Active repair minus homeostatic/quiescent score | GSE231643 + GSE165816 | Pooled Hedges g = 2.071; 95% CI 1.008 to 3.133; meta p = 1.33e-4; FDR = 7.34e-4 | Stronger active repair-remodeling balance in healing samples |
| Stromal score meta-analysis | Active repair-remodeling score | GSE231643 + GSE165816 | Pooled Hedges g = 1.739; 95% CI 0.754 to 2.724; meta p = 5.38e-4; FDR = 1.62e-3 | Healing samples show higher active repair-remodeling score |
| Stromal score meta-analysis | Homeostatic/quiescent-like score | GSE231643 + GSE165816 | Pooled Hedges g = -1.906; 95% CI -3.196 to -0.616; meta p = 0.00378; FDR = 0.00567 | Non-healing samples show relatively higher homeostatic/quiescent-like stromal signal |
| Stromal fraction meta-analysis | Homeostatic/quiescent-like stromal fraction | GSE231643 + GSE165816 | Pooled Hedges g = -1.653; 95% CI -2.614 to -0.692; meta p = 7.47e-4; FDR = 0.00187 | Healing samples show lower quiescent-like stromal fraction |
| Stromal fraction meta-analysis | Active repair-remodeling stromal fraction | GSE231643 + GSE165816 | Pooled Hedges g = 1.379; 95% CI 0.457 to 2.301; meta p = 0.00338; FDR = 0.00564 | Healing samples show higher active repair-remodeling stromal fraction |
| Signature bridge | Consensus stromal signature balance | GSE231643 + GSE165816 + GSE134431 | Pooled Hedges g = 1.745; 95% CI 0.960 to 2.529; meta p = 1.30e-5; FDR = 1.94e-4 | Stromal state signal is detectable across scRNA and external bulk contexts |
| Top-gene removal | z-mean balance after removing top 15 genes per direction | Four scoring contexts | Direction preserved in all contexts; p values 0.01786 to 0.04487 | Signature is not driven only by top-ranked genes |
| Rank sensitivity | Rank-balance scoring | Three scoring contexts | Positive in all contexts; GSE134431 outcome-only p = 0.05128 | Direction robust to non-parametric scoring; bulk rank result borderline |
| Random controls | Expression/variance-matched random gene sets | Four scoring contexts | Observed differences exceeded random 99th percentile in all contexts; empirical p = 0.000999 | Signature is unlikely to reflect arbitrary matched gene-set behavior |
| Boundary analysis | HGF/MET and focused ligand-receptor axes | scRNA cohorts | No stable replicated primary mechanism | HGF/MET should not be the title, abstract, or primary mechanism |

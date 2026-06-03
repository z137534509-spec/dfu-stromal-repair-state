# External validation of DFU repair-readiness score

Date: 2026-06-03

## Decision

外部验证只有一层 outcome 数据通过，路线仍可谨慎推进，但文章定位需要降低，必须补细胞类型证据。

The module genes were locked before this external run. No genes were added, removed, or reweighted using the external datasets.

## GSE165816 scRNA Foot-Skin Outcome Validation

- Repair-readiness index, Healer minus Non-Healer: 0.656
- Exact permutation two-sided p: 0.08741
- Cliff's delta: 0.733
- Leave-one-sample-out direction: 14/14

## GSE134431 Bulk Outcome Validation

- Repair-readiness index, Healer minus Non-Healer: -0.074
- Exact permutation two-sided p: 0.6538
- Cliff's delta: -0.048
- Leave-one-sample-out direction: 13/13

## GSE134431 DFU-vs-DFS Context

- Repair-readiness index, DFU minus DFS: -0.180
- Exact permutation two-sided p: 0.199

## Interpretation Boundary

- Passing outcome validation supports a repair-state framework, not an HGF/MET causal-target claim.
- GSE165816 is strong for sample-level scRNA outcome validation but is close to the established DFU single-cell literature, so novelty still depends on cell-type/source and spatial interpretation.
- GSE134431 is bulk tissue and should be treated as outcome-level transcriptomic support, not cell-source evidence.
- Next required analysis: cell-type-level module scoring and donor-level localization/communication-axis tiering.

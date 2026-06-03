# DFU repair-readiness 细胞来源验证判读

日期：2026-06-03

## 总结论

细胞来源初筛**通过**。

这一步用 broad marker 对 GSE231643、GSE165816 和 GSE223964 做了粗细胞类型推断。结果显示：repair-core 与 ECM-remodeling 模块不是由大量 unassigned cells 或随机免疫细胞撑起来，而是在两个 Healer/Non-Healer scRNA outcome 数据集中都主要来自 fibroblast/stromal compartment。

这说明项目可以继续进入“正式细胞类型注释/细胞状态分析”阶段。

## 关键结果

### GSE231643

细胞组成中 fibroblast/stromal 占比最高，平均约 47.4%；unassigned 约 8.3%。

模块 UMI 来源：

- repair-core：
  - Healer：fibroblast/stromal 平均贡献 90.0%；
  - Non-Healer：fibroblast/stromal 平均贡献 66.2%。
- ECM-remodeling：
  - Healer：fibroblast/stromal 平均贡献 83.6%；
  - Non-Healer：fibroblast/stromal 平均贡献 51.6%。
- nonhealing-stress：
  - Healer：fibroblast/stromal 52.3%，macrophage/monocyte 21.3%，neutrophil 14.2%，endothelial 7.8%；
  - Non-Healer：endothelial 27.4%，macrophage/monocyte 24.6%，fibroblast/stromal 21.0%，neutrophil 19.9%。

Outcome 方向：

- fibroblast/stromal repair-core：Healer - Non-Healer = 0.856；
- fibroblast/stromal ECM-remodeling：Healer - Non-Healer = 0.889；
- fibroblast/stromal repair-readiness index：Healer - Non-Healer = 0.929。

解释：GSE231643 支持一个很清楚的 fibroblast/stromal repair-ready compartment。

### GSE165816

细胞组成中 fibroblast/stromal 平均约 37.1%，pericyte/smooth muscle 15.6%，keratinocyte 12.7%，endothelial 9.6%；unassigned 约 2.9%。

模块 UMI 来源：

- repair-core：
  - Healer：fibroblast/stromal 平均贡献 73.9%；
  - Non-Healer：fibroblast/stromal 平均贡献 65.6%。
- ECM-remodeling：
  - Healer：fibroblast/stromal 平均贡献 73.1%；
  - Non-Healer：fibroblast/stromal 平均贡献 57.5%。
- nonhealing-stress：
  - Healer：fibroblast/stromal 25.3%，macrophage/monocyte 24.0%，endothelial 20.5%，neutrophil 16.9%；
  - Non-Healer：macrophage/monocyte 37.0%，endothelial 29.5%，fibroblast/stromal 13.9%。

Outcome 方向：

- fibroblast/stromal repair-core：Healer - Non-Healer = 0.248；
- fibroblast/stromal ECM-remodeling：Healer - Non-Healer = 0.499；
- fibroblast/stromal repair-readiness index：Healer - Non-Healer = 0.181。

解释：GSE165816 独立支持 fibroblast/stromal repair-core/ECM 来源，但效果小于 GSE231643。

### GSE223964 reference

GSE223964 h5ad 没有原始 cell type annotation，但 broad marker 推断显示：

- repair-core 最大来源：fibroblast/stromal；
- ECM-remodeling 最大来源：fibroblast/stromal；
- nonhealing-stress 最大来源：endothelial，其次 fibroblast/stromal 与 neutrophil；
- HGF/MET 最大来源：fibroblast/stromal，其次 keratinocyte/endothelial。

解释：reference 数据支持“repair-core/ECM 偏 fibroblast/stromal，stress 偏 vascular/immune”的总体框架。

## 对文章路线的影响

这一步把项目从“一个样本级 score”推进到了“有细胞来源的组织状态框架”：

> Healing DFUs show a fibroblast/stromal repair-competent remodeling state, whereas non-healing/stress programs are distributed across endothelial, macrophage/monocyte, neutrophil, and stromal compartments.

这个故事比普通 DEG/WGCNA 更有文章潜力。

## 仍然不能过度写的地方

- 这不是最终细胞注释，只是 broad marker-inferred source screen。
- HGF/MET 仍不能当主角：它偏 fibroblast/endothelial 来源，但 outcome 方向不够稳定。
- GeoMx subject-level 之前没有通过，不能写“空间验证成功”。
- 不能写因果靶点，只能写 repair-state / tissue-state framework。

## 下一步建议

建议继续，但下一步必须做正式化：

1. 对 GSE231643 和 GSE165816 做正式 broad cell type annotation 或 reference mapping；
2. 在 fibroblast/stromal compartment 内部分解 cell state，重点看 repair-ready fibroblast、ECM-remodeling fibroblast、inflammatory fibroblast；
3. 对 endothelial/macrophage/neutrophil stress compartments 做通信轴候选，而不是全网状 CellChat；
4. GeoMx 只做 ROI/tissue-context 投射，不作为独立预后验证。

当前决策：**可以继续，不建议止损。**

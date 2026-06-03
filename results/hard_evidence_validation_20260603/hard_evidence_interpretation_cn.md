# DFU repair-state 硬证据补强判读

日期：2026-06-03

## 总结论

硬证据补强结果支持继续。

目前最稳的主线不是 HGF/MET，也不是一维 repair-minus-stress biomarker，而是：

> Healing DFUs show a fibroblast/stromal repair-remodeling state, especially ECM-remodeling and active remodeling/stress stromal cells. Bulk and spatial inconsistency can be explained by a two-dimensional repair-remodeling versus stress-inflammatory balance model.

这一步显著降低了“普通生信”的风险，因为统计单位已经回到 sample/donor 层面，并且核心结果落在 fibroblast/stromal compartment。

## 1. Fibroblast/stromal pseudobulk 结果

所有结果均为 inferred fibroblast/stromal compartment 内的样本级统计。

### GSE231643

- repair-remodeling axis：Healer - Non-Healer = 0.873，permutation p = 0.0893，Cliff's delta = 0.733，LODO = 8/8；
- ECM-remodeling：Healer - Non-Healer = 0.889，permutation p = 0.107，Cliff's delta = 0.733，LODO = 8/8；
- repair-minus-stress：Healer - Non-Healer = 0.553，permutation p = 0.143，LODO = 8/8。

解释：样本数小，p 值不算强，但方向稳定，效果量中等偏强。

### GSE165816

- repair-remodeling axis：Healer - Non-Healer = 0.374，permutation p = 0.0420，Cliff's delta = 0.733，LODO = 14/14；
- ECM-remodeling：Healer - Non-Healer = 0.499，permutation p = 0.0240，Cliff's delta = 0.689，LODO = 14/14；
- repair-minus-stress：Healer - Non-Healer = 0.185，permutation p = 0.148，LODO = 14/14。

解释：外部 scRNA 中 ECM-remodeling 和 repair-remodeling axis 明确支持 Healer 更高；一维 repair-minus-stress 仍不够强。

### 跨数据集合并

Fisher combined p：

- repair-remodeling axis：p = 0.0247，两个数据集方向均为 Healer > Non-Healer；
- ECM-remodeling：p = 0.0179，两个数据集方向均为 Healer > Non-Healer；
- repair-minus-stress：p = 0.103，方向同向但统计不足。

结论：**repair-remodeling / ECM-remodeling 是稳主线；一维 index 不是稳主线。**

## 2. Fibroblast/stromal 状态比例

使用 fibroblast/stromal cells 的 repair-remodeling axis 与 stress-inflammatory axis，将细胞分为四类：

- Repair-dominant stromal；
- Active remodeling/stress stromal；
- Stress-dominant stromal；
- Low-response stromal。

### GSE231643

- Active remodeling/stress stromal：Healer - Non-Healer = 0.223，permutation p = 0.107，LODO = 8/8；
- Low-response stromal：Healer - Non-Healer = -0.228；
- Repair-dominant stromal：Healer - Non-Healer = 0.058；
- Stress-dominant stromal：Healer - Non-Healer = -0.053。

### GSE165816

- Active remodeling/stress stromal：Healer - Non-Healer = 0.156，permutation p = 0.0270，LODO = 14/14；
- Low-response stromal：Healer - Non-Healer = -0.196，permutation p = 0.0170，LODO = 14/14；
- Repair-dominant stromal：Healer - Non-Healer = 0.050；
- Stress-dominant stromal：Healer - Non-Healer = -0.009。

解释：愈合型 DFU 并不是简单“stress 低”，而是 active remodeling/stress stromal cells 增多、low-response stromal cells 减少。这个结果支持二维状态模型。

## 3. 二维 repair-state balance model

二维模型把：

- repair-remodeling axis；
- stress-inflammatory axis；

分开，而不是强行合成一个 core-minus-stress index。

### 为什么这个模型更合理

GSE134431 bulk outcome 中：

- repair-remodeling axis：Healer - Non-Healer = 0.769，permutation p = 0.0763；
- stress-inflammatory axis：Healer - Non-Healer = 0.825，permutation p = 0.109；
- repair-minus-stress：Healer - Non-Healer = -0.056，permutation p = 0.729。

这说明 bulk 中 Healer 同时有 repair 和 stress 升高，导致一维 index 失败。二维模型能解释该现象。

### 四象限分布

GSE134431 bulk：

- Healer：5/7 为 High repair / high stress；
- Non-Healer：5/6 为 Low repair / low stress。

GSE231643 fibroblast/stromal：

- Healer：3/5 为 High repair / high stress，1/5 为 High repair / low stress；
- Non-Healer：2/3 为 Low repair / low stress。

GSE165816 fibroblast/stromal：

- Healer：4/9 为 High repair / high stress，1/9 为 High repair / low stress；
- Non-Healer：4/5 为 Low repair / low stress。

解释：Healer 更像“活跃重塑状态”，而不是“低炎症静息状态”。Non-Healer 中有较多 low-response 状态，可能代表慢性停滞或修复反应不足。

## 4. 对文章主线的影响

现在可以把主线进一步收紧为：

> Healing DFUs are enriched for active fibroblast/stromal repair-remodeling states, whereas non-healing DFUs show reduced stromal activation or low-response states. DFU healing is better explained by a two-dimensional repair-remodeling versus stress-inflammatory balance than by a simple repair-minus-stress index.

更安全的中文表述：

> 愈合型 DFU 富集成纤维/基质细胞主导的活跃修复-重塑状态；非愈合型 DFU 更常表现为基质反应不足或低反应状态。DFU 愈合更适合用“修复重塑轴”和“炎症压力轴”的二维平衡来解释，而不是简单的一维 repair-minus-stress 指数。

## 5. 仍需谨慎

- 当前 fibroblast/stromal 是 broad marker-inferred，不是最终正式注释；
- stromal state 是模块驱动状态定义，不是无监督亚群发现；
- GSE231643 样本数小，p 值多在 0.05-0.10 区间，应强调方向稳定和外部数据一致；
- 不能声称预测 biomarker；
- 不能声称 HGF/MET 治疗靶点；
- 不能声称 GeoMx 空间验证通过。

## 6. 下一步建议

下一步应该做正式稿件级分析：

1. 正式 reference mapping / cell annotation；
2. fibroblast/stromal subclustering；
3. 用 pseudobulk 在 stromal subclusters 中验证 repair-remodeling axis；
4. 用二维 balance model 画主图；
5. GeoMx 仅做 ROI context；
6. 只做少数聚焦 ligand-receptor/niche axes。

当前决策：**继续推进，且文章主线应固定为 fibroblast/stromal repair-state balance model。**

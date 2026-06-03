# Fibroblast/stromal substate hardening 中文解释

日期：2026-06-03

## 总判断

这一步补得很有价值。它把原来的“repair/ECM 信号主要来自 fibroblast/stromal compartment”进一步升级为：

> DFU Healer 样本中的 fibroblast/stromal compartment 更倾向于 active repair-remodeling / wound-activation 程序，而 Non-Healer 样本更倾向于 homeostatic/quiescent-like 程序。

这不是完整的 reference mapping，也不是最终的成纤维细胞谱系分类，但已经明显强于 broad marker-inferred source analysis。

## 分析设计

- 复用已有 broad marker-inferred fibroblast/stromal cell mask。
- 从两个 scRNA 原始计数矩阵中重新抽取 stromal substate marker panel genes。
- 在 fibroblast/stromal 细胞内部计算状态面板分数。
- 所有 Healer/Non-Healer 比较均聚合到 sample/donor level，避免单细胞伪重复。
- 额外加入 classic wound/fibroblast marker sensitivity，不只依赖前面 scRNA signature 产生的基因。

## 面板覆盖率

主要 substate panel 覆盖率足够：

- GSE231643：active repair-remodeling 16/16，homeostatic/quiescent-like 14/14，ECM 11/11，contractile/perivascular 11/11，inflammatory 10/10，proliferative 9/9。
- GSE165816：active repair-remodeling 12/16，homeostatic/quiescent-like 14/14，ECM 11/11，contractile/perivascular 11/11，inflammatory 10/10，proliferative 9/9。

classic marker sensitivity 覆盖率完整：

- classic wound activation：10/10。
- classic homeostatic/universal fibroblast：8/8。
- classic myofibroblast：6/6。
- classic pericyte-like：5/5。
- classic chemokine stromal：7/7。
- classic proliferative：5/5。

## 核心结果 1：active repair-remodeling score

样本级 fibroblast/stromal active repair-remodeling z-score：

- GSE231643：Healer - Non-Healer = 0.833，p = 0.01786，Cliff = 1.000，LODO = 8/8。
- GSE165816：Healer - Non-Healer = 0.620，p = 0.01149，Cliff = 0.867，LODO = 14/14。
- 合并 Fisher p = 0.001947，FDR = 0.01146，两个队列方向一致。

解释：

- 这支持 Healer 样本中存在更强的 active repair-remodeling stromal program。
- 该证据比单纯 cell fraction 更稳，因为它是 compartment 内部的状态分数。

## 核心结果 2：active-minus-homeostatic balance

active repair-remodeling z-score 减去 homeostatic/quiescent-like z-score：

- GSE231643：diff = 1.838，p = 0.01786，LODO = 8/8。
- GSE165816：diff = 1.612，p = 0.004995，LODO = 14/14。
- 合并 Fisher p = 0.0009209，FDR = 0.01146。

解释：

- 这是这一层最强的 substate 结果。
- Healer 与 Non-Healer 的差异更像“状态转移”：从 homeostatic/quiescent-like 转向 active repair-remodeling，而不是某一个单独 marker 上升。

## 核心结果 3：homeostatic/quiescent-like 程序下降

homeostatic/quiescent-like score：

- GSE231643：diff = -1.004，p = 0.01786，LODO = 8/8。
- GSE165816：diff = -0.992，p = 0.01199，LODO = 14/14。
- 合并 Fisher p = 0.002023，FDR = 0.01146。

homeostatic/quiescent-like stromal fraction：

- GSE231643：diff = -0.3215，p = 0.03571，LODO = 8/8。
- GSE165816：diff = -0.4063，p = 0.00949，LODO = 14/14。
- 合并 Fisher p = 0.003047，FDR = 0.01295。

解释：

- Non-Healer 中相对低活化/homeostatic-like stromal program 更高。
- 不能写成“静息细胞导致不愈合”，更安全的说法是 Non-Healer wound bed 缺少 active repair-remodeling shift。

## 核心结果 4：active repair-remodeling substate fraction

Active repair-remodeling stromal fraction：

- GSE231643：diff = 0.1797，p = 0.05357，LODO = 8/8。
- GSE165816：diff = 0.1386，p = 0.04246，LODO = 14/14。
- 合并 Fisher p = 0.01612，FDR = 0.0548。

解释：

- 方向和效果量支持 Healer 中 active repair-remodeling stromal cells 比例更高。
- FDR 接近但略高于 0.05，主文可以展示，但应把它作为“supportive substate fraction”，不要把它写成唯一核心证据。

## 经典 marker 敏感性

classic wound activation panel：

- GSE231643：diff = 1.405，p = 0.07143，LODO = 8/8。
- GSE165816：diff = 1.584，p = 0.001998，LODO = 14/14。
- 合并 Fisher p = 0.001406，FDR = 0.00547。

classic activation-minus-homeostatic：

- GSE231643：diff = 2.398，p = 0.03571，LODO = 8/8。
- GSE165816：diff = 2.284，p = 0.00450，LODO = 14/14。
- 合并 Fisher p = 0.001563，FDR = 0.00547。

classic chemokine stromal：

- 合并 Fisher p = 0.008877，FDR = 0.0207，两个队列方向一致。

解释：

- 这说明主结论不是只靠前面 scRNA consensus signature genes 自证。
- 经典 wound activation / homeostatic marker 也支持同一方向。
- myofibroblast 和 pericyte-like 方向不一致，不能作为主线。

## 对主文的影响

这一步可以进入主文 Figure 2-3：

- Figure 2：fibroblast/stromal compartment 的 marker panel 与状态分布。
- Figure 3：Healer vs Non-Healer 的 active repair-remodeling score、active-minus-homeostatic balance、homeostatic/quiescent-like fraction。
- Supplement：完整 marker panel、coverage、classic marker sensitivity、lineage purity 表。

这一步显著降低了“只是 broad fibroblast source”的审稿风险。

## 仍需保守的地方

- 这仍然不是完整 reference mapping。
- 当前 state labels 是 marker-panel transcriptional programs，不是新的细胞类型。
- active repair-remodeling 不能写成“促愈合细胞”或“驱动修复”。
- chemokine/inflammatory stromal 结果不能写成真实分泌功能。
- 缺少空间/蛋白/功能验证，机制语言仍需克制。

## 推荐安全表述

可以写：

> Within marker-inferred fibroblast/stromal compartments, Healer samples showed a reproducible shift from homeostatic/quiescent-like stromal programs toward active repair-remodeling and wound-activation programs across two scRNA-seq cohorts.

中文：

> 在 marker-inferred fibroblast/stromal compartment 内，Healer 样本在两个 scRNA 队列中均表现出从 homeostatic/quiescent-like stromal program 向 active repair-remodeling/wound-activation program 的转变。

不建议写：

> 我们发现了一类促愈合成纤维细胞。

> active repair-remodeling stromal cells drive DFU healing。

> chemokine stromal cells mediate healing through cell-cell communication。

## 结论

这层补强成功。现在文章主线比之前更稳：

1. scRNA cell-source：repair/ECM 信号来自 fibroblast/stromal compartment。
2. stromal substate：Healer 中 active repair-remodeling/wound-activation program 更高，homeostatic/quiescent-like program 更低。
3. scRNA-derived stromal signature：能在独立 bulk outcome 队列 GSE134431 验证。

这已经可以支撑一个较稳的 repair-state biology / translational bioinformatics 文章框架。

# 给 GPT 质控用：当前硬证据核心结果

## 一句话结论

这条路线已经不是普通“差异基因 + 富集”的生信。当前最稳的主线是：糖尿病足溃疡中，愈合样本表现出可重复的成纤维/基质 active repair-remodeling 程序增强，而不愈合样本表现出相对 homeostatic/quiescent-like 基质状态偏高。证据来自两个单细胞队列、一个外部 bulk 愈合队列、marker-panel substate 验证、效应量 meta、top-gene removal、rank-based scoring 和表达/方差分箱随机基因集对照。

## 最硬的效应量证据

- active repair minus homeostatic/quiescent score：pooled Hedges g=2.071，95% CI 1.008 到 3.133，meta p=1.33e-4，FDR=7.34e-4，k=2。
- active repair-remodeling score：pooled Hedges g=1.739，95% CI 0.754 到 2.724，meta p=5.38e-4，FDR=1.62e-3，k=2。
- homeostatic/quiescent-like score：pooled Hedges g=-1.906，95% CI -3.196 到 -0.616，meta p=0.00378，FDR=0.00567，k=2。
- homeostatic/quiescent-like stromal fraction：pooled Hedges g=-1.653，95% CI -2.614 到 -0.692，meta p=7.47e-4，FDR=0.00187，k=2。
- active repair-remodeling stromal fraction：pooled Hedges g=1.379，95% CI 0.457 到 2.301，meta p=0.00338，FDR=0.00564，k=2。
- classic wound activation minus homeostatic score：pooled Hedges g=2.000，95% CI 0.967 到 3.032，meta p=1.47e-4，FDR=7.34e-4，k=2。
- consensus stromal signature balance：pooled Hedges g=1.745，95% CI 0.960 到 2.529，meta p=1.30e-5，FDR=1.94e-4，k=3。

## Signature 稳健性

scRNA-derived consensus stromal signature 不是靠前几个大基因撑起来的。剔除每个方向排名前 15 个基因后，z-mean balance 仍然保持 Healer > Non-Healer：

- GSE231643 scRNA：diff=2.814，permutation p=0.01786，Cliff's delta=1.000，LODO=8/8。
- GSE165816 scRNA：diff=2.271，permutation p=0.002997，Cliff's delta=0.867，LODO=14/14。
- GSE134431 bulk all-sample z：diff=0.766，permutation p=0.03438，Cliff's delta=0.667，LODO=13/13。
- GSE134431 bulk outcome-only z：diff=0.727，permutation p=0.04487，Cliff's delta=0.714，LODO=13/13。

替代打分方法也同向。使用非参数 rank-balance scoring 时：

- GSE231643 scRNA：diff=0.395，permutation p=0.01786，Cliff's delta=1.000，LODO=8/8。
- GSE165816 scRNA：diff=0.269，permutation p=0.003996，Cliff's delta=0.867，LODO=14/14。
- GSE134431 bulk outcome-only：diff=0.132，permutation p=0.05128，Cliff's delta=0.667，LODO=13/13。这个 bulk rank 结果是边界阳性，但方向和效应大小稳定。

## 随机基因集对照

做了 1000 次表达量/表达方差分箱匹配的随机基因集对照。观察到的 stromal signature 差值均超过随机背景 99 分位，经验 p 值均为 0.000999。

- GSE231643 scRNA：observed diff=2.970，random 99th percentile=0.731，empirical p=0.000999。
- GSE165816 scRNA：observed diff=2.324，random 99th percentile=0.405，empirical p=0.000999。
- GSE134431 bulk all-sample z：observed diff=0.878，random 99th percentile=0.348，empirical p=0.000999。
- GSE134431 bulk outcome-only z：observed diff=0.846，random 99th percentile=0.441，empirical p=0.000999。

## 可以怎么写文章

可以支撑一篇“DFU healing-associated stromal repair-state biology with external validation”的转化生信文章。亮点不是发现某一个单基因，而是把 healing vs non-healing 的基质修复状态差异，用两套单细胞队列、外部 bulk 队列、细胞状态 marker panel、签名外部验证和随机对照串成了一条证据链。

## 不能越界的地方

- 不能写成 HGF/MET 主机制。HGF/MET 在当前证据中不稳定，只能作为 negative/boundary 或讨论中的候选轴。
- 不能写成治疗靶点发现文章。现在证明的是 healing-associated repair state，不是干预因果。
- 不能写成临床预测模型。样本量不足，且没有前瞻队列。
- 不能声称发现了新细胞类型。当前 substate 是 marker-panel hardening，不是 reference mapping 后的 definitive fibroblast taxonomy。
- k=2 的 random-effects meta 只能描述性使用。正文应优先展示两个队列各自的效应量和方向一致性，再用 pooled Hedges g 做压缩总结。
- scRNA signature 在两个 scRNA 队列里有一定内部循环论证风险。缓解这个风险的关键是强调外部 GSE134431 bulk 验证、top-gene removal、rank scoring 和随机基因集对照。

## 我建议给 GPT 的质控问题

请重点判断：在不越界为因果/治疗靶点/临床预测的前提下，这条“DFU healing-associated stromal active repair-remodeling state”证据链是否足够支撑一篇较好的转化生信文章？还需要补哪类最低成本、最高增益的验证来提升投稿成功率？

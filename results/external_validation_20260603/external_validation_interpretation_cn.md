# DFU repair-readiness 外部验证判读

日期：2026-06-03

## 总结论

外部验证是**部分通过**，不是彻底通过。

这意味着项目还不能直接开写“好文章”，但已经比普通生信有希望：GSE165816 独立 scRNA foot-skin outcome 数据支持 Healer 中 repair-readiness index 更高；但 GSE134431 bulk outcome 数据没有支持单一 index。

因此，下一步可以继续，但文章定位要更谨慎：

- 不写 HGF/MET 因果靶点；
- 不写单一 repair-readiness score 已经被全面验证；
- 更合理地写成 repair-core/ECM remodeling 与 inflammatory-stress 之间的状态框架。

## GSE165816 scRNA 外部验证

使用 GEO metadata 中的 DFU foot skin 样本：

- Healer：9 个样本；
- Non-Healer：5 个样本；
- 不纳入 forearm、PBMC、非 DFU diabetic foot skin。

结果：

- repair-readiness index，Healer - Non-Healer = 0.656；
- exact permutation two-sided p = 0.0874；
- Welch p = 0.0355；
- Cliff's delta = 0.733；
- leave-one-sample-out = 14/14 同方向。

更强的分模块结果：

- repair-core：Healer - Non-Healer = 0.770，permutation p = 0.0180；
- ECM-remodeling：Healer - Non-Healer = 0.807，permutation p = 0.00749；
- HGF/MET axis：Healer - Non-Healer = -0.006，permutation p = 0.987。

解释：GSE165816 支持“修复核心/ECM remodeling 状态与愈合相关”，但不支持 HGF/MET 单独作为主轴。

## GSE134431 bulk outcome 验证

使用 RPKM 表中的 DFU 样本：

- Healer：7 个样本；
- Non-Healer：6 个样本；
- DFS 只作为 DFU-vs-DFS 背景，不参与 Healer/Non-Healer outcome 主验证。

结果：

- repair-readiness index，Healer - Non-Healer = -0.074；
- exact permutation two-sided p = 0.654；
- Cliff's delta = -0.048；
- leave-one-sample-out = 13/13 同负方向。

分模块结果：

- repair-core：Healer - Non-Healer = 0.685，permutation p = 0.102；
- ECM-remodeling：Healer - Non-Healer = 0.852，permutation p = 0.0612；
- inflammation：Healer - Non-Healer = 0.890，permutation p = 0.0909；
- nonhealing-stress：Healer - Non-Healer = 0.760，permutation p = 0.136。

解释：bulk 中 Healer 同时有 repair-core/ECM 和 inflammatory-stress 升高，导致 core-minus-stress 的单一 index 被抵消。因此 GSE134431 不支持“一个简单指数预测愈合”，但提示 Healer 可能是“修复与炎症重塑同时活跃”的状态。

## 对成稿潜力的影响

可以继续，但不能按原来的单线条写。

较可行的新故事是：

> Healing DFUs are not simply less inflamed; they show a repair-competent remodeling state, where repair-core and ECM-remodeling programs rise alongside inflammatory activity. Single-cell data preserve a repair-readiness separation, while bulk tissue collapses this into a mixed repair-stress state.

这比普通 DEG/WGCNA 更有解释力，但还差一个关键层：细胞类型来源。

## 下一步门槛

继续前必须做：

1. 在 GSE231643 和 GSE165816 中拆分细胞类型或至少做 cell-source 近似；
2. 判断 repair-core/ECM 信号主要来自 fibroblast、endothelial、macrophage 还是 keratinocyte；
3. GeoMx 只做 ROI/tissue-context，不再宣称 subject-level 空间验证；
4. 如果细胞来源也不清楚，项目停止。

## 当前决策

外部验证没有把项目打死，但也没有强到可以现在写好文章。

建议进入下一步“细胞类型来源验证”。如果这一层能说明 repair-core/ECM remodeling 主要来自愈合相关 fibroblast/endothelial/stromal niche，并且与 inflammatory-stress 模块形成清楚的状态框架，才值得继续成稿。

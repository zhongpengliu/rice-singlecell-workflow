# 模块来源与取舍（实际核读、非按新旧决定优劣）

A=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
B=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell/modules
C=Mac /Users/liuzhongpeng/同步/SC00_GRN/scripts 和 R

| 模块 | 实际对照及选择 | 没有继承/限制 |
|---|---|---|
|TSS|B的窗口/链向逻辑，额外让04按FASTA验证TF实际ID|A额外gene_id_map未伪造；新FASTA是当前合同|
|02/03来源|B的可读来源处理，兼容值中性化，04保留证据|A中identity0.5不是实际相似性，不继承|
|04模块化|实际移植A motif_sources.py、01_check_motif_sources.py、02_compare_motif_sources.py；B构建器改为循环来源目录并作证据主/扩展分离|A容差B规则默认关闭，只执行8位/反向互补等价；不因rank高就说生物学证据更真|
|05验证|实际移植A 02_validate_rankings.py并适配TSS合同：排列、方向、零分数/同分和ID检查，强于B原来的集合检查|没有复用A旧feather；旧库比较默认关闭；全矩阵验证是未来计算，不是本次已跑|
|06表达|采纳A organ×type×replicate、成员/过滤审计、counts守恒思想与全基因library denominator；使用新容量约束近邻分组与显式RNA PCA|A kmeans/30/logCP10k不被当最优；B只按organ与静默丢小群不继承。当前分组不是严格图连通约束，需真实数据半径/同质性验证|
|07GRN|B main guard/CLI骨架，吸收A heartbeat、tmp完成提交、ID/数值检查；新事务manifest管失败与批次|A旧32×2/seed42和时间超时不直接套用；尚未运行真实GRN|
|ctx/AUC|B已有ctx/AUC接口＋C单细胞评分目的；统一Python背景/集合/种子，显式ctx参数|A当前没有可对照的ctx/AUC模块，不能声称已选到A的实现；C人类参考、R独立评分参数不直接照搬|
|summary/可视化|B结构＋新members/nonself合同；C功能逐项资源映射见CASE_TO_RICE.md|C符号丢失、细胞级Wilcoxon当重复推断等不照搬|

这是一套按模块整合的实现候选，不是“第二套最好”的结论。当前仅廉价验证；真实数据/统计设计仍有明确前置阻塞。

审查覆盖限制：A侧重点完整核读04模块化、05、03_expression及04_grn；A侧02/03来源适配器尚未逐文件与B做完整差异比对，当前02/03主要采用已审查B实现并修改证据合同，不能声称每个适配器已证明全局最优。案例13个scripts和10个R辅助文件已读取；只有明确列为实现的功能进入当前代码。

# 06按00_metacell.R逐段对照：2026-11-25（北京时间）

## 范围与呈现原则

只依据用户已粘贴代码和已读取的SC00原文件，没有收到/观看视频，不推测视频讲解。用户需要边看讲解边看水稻代码，因此本版优先沿用原段名、先后、metacells.list / mc.mat / mc.cellmeta / TFs等对象与直接函数调用；不是把所有工作藏到main()或另造不执行的展示脚本。

正式入口`modules/06_metacells/01_prepare_metacells.R`从上轮55行变为144行；辅助文件120行、5个函数。与原案例相比仍需当前配置/事务入口，不能脱离workflow.py任意source。只改06呈现与必要测试/README/映射；其余模块/config/workflow/core不变。

## 原段落 → 当前入口

|原脚本段落|当前入口行|保留/必要差异|
|---|---:|---|
|Aims / Meta cell Aims|1|水稻目标；降稀疏/提速，不恢复真实零|
|读入数据|24|直接读现有器官list；不伪造CTRL/STIM|
|创建meta cell|30|metacells.list与直接makeMetaCells；保留RNA PCA/分层|
|mc.mat / mc.cellmeta合并|46|合并及成员不重复审计；保留实际基因/细胞顺序|
|summary(CELL_COUNT)|53|保留廉价控制台描述；本轮仅合成值，不是真实QC结果|
|直观感受 / FeatureScatter|55|保留段落说明，尚未加图|
|保存结果(meta cell matrix)|58|原raw_all、members、全组metadata先保存|
|准备pySCENIC的输入文件|63|段名保留|
|(1) TF list文件|64|先指定目录；为保持旧I/O顺序，实际读写仍在过滤后|
|(2) meta cell matrix|70|沿用retained训练组选择和不足报错|
|(2.1) 过滤低表达基因|77|保留原global/local阈值与完整library分母|
|(2.2) 过滤不在cisTargetDB中的基因|89|read_feather/intersect直接可见；RNA顺序不变|
|保存为loom文件 / close|126|直接build_loom与loom$close；原审计和对照输出保留|
|释放loom对象|142|rm/gc；无科学计算变化|

## 差异分开说明

- 物种/参考替代：原人类HGNC/hg38与相应TF资源换为本工程MSU7/LOC-Os与rice参考，并非所有水稻分析只能采用MSU7。
- 当前已选方法（不是物种必需）：RNA PCA邻域、organ×可靠type×明确bio重复分层、近等量分组、global/local基因筛选、全候选TF的表达过滤、raw主输入及logCP10k对照。参数和逻辑本轮均不调整；不为外观恢复UMAP2D、CTRL/STIM或案例单一>=5阈值。
- 为保持现有失败策略/写出顺序，先指定TF目录，实际readLines在表达及rankings过滤之后；原full raw/members/metadata仍先写。排名库交集保持RNA行序，不照搬案例数据库优先顺序。
- 未增加DimPlot/FeatureScatter依赖或实际图；仅显式展示现有CELL_COUNT summary，不能据合成测试生成真实生物学结论。

## 代码/行为检查与实际结果

本轮属于结构和局部变量命名重构，不声称主脚本AST不变。逐项核对准备RNA→PCA→核心聚合→ID前缀→合并/重复检查→完整组保存→训练选择→global/local过滤→rankings→TF→审计/训练输出→raw/log→loom/close的顺序。保留set.seed位置、PCA参数、核心调用、索引和基因顺序、函数返回值与错误消息。核心makeMetaCells.R逐字节未改。

部署前核对59个已快照文件的hash，防止覆盖同期修改；6个既有文件修改，另53个不变。新增本说明和本次证据目录；不改原工程或数据。

- 部署前、部署后：均11场景前后行为差分通过，对比上轮真实55行入口+旧辅助文件，不混用当前实现。检查聚合/过滤/TF名单/文件内容、调用及写出顺序、RNG、错误类与消息。
- 场景：成功、训练组不足、无TF、零深度、错误RNA层、重复未确认、基因集不符、缺器官、非整数counts、PCA维数不足、输出已存在。成功保留11个输出；训练不足保留原3个审计输出；零深度保留原8个输出后报错。
- 23 Python合同测试、18 R合成检查重新通过；实际R parse数量见verification_summary.json。
- summary及末尾rm/gc是允许的描述性控制台/资源释放变化，不属于输出文件或方法改变。
- 廉价preflight仍退出1：真实生物重复未确认的原阻断保留。

## 未验证与不可误读

未读真实RDS，不建rankings/GRN/ctx，不提交/取消Slurm，不操作RStudio。差分中Seurat/PCA/arrow读取与loom写接口为mock；实际分组/过滤与小文件值被比较，但不代表真实PCA或HDF5接口已集成验证。真实对象/外置指针、生物独立性与原13增强AUCell超时仍未验收。生产results仍为空，不把本次称为生产验证通过。

证据：`metacell_case_alignment_20261125/verification_summary.json`、前后behavior_comparison、部署hash清单与tests_after_deployment日志。备份：`_archive/metacell_case_alignment_before_20261125_010311/before_code.tar.gz`。上轮结构/格式报告保留为历史，不用其旧源码hash替代本轮覆盖。

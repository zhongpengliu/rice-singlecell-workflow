# 06按分析步骤组织的结构重构（2026-11-25，Asia/Shanghai）

## 真正的主脚本，不是展示副本
正式入口仍为`modules/06_metacells/01_prepare_metacells.R`，仍由原workflow.py/事务配置调用。主脚本从230行改为55行，明确列出水稻目标、输入/输出和五段实际分析顺序：读总对象；按器官准备RNA/重复/类型及几何并聚合；汇总质量与保存全部分组；选择训练并筛基因/TF；导出。

`metacell_workflow_helpers.R`承载八个实际调用的工作函数，不保留第二套生产实现；`makeMetaCells.R`核心155行原文不动。没有把人类IFNB处理照搬成水稻器官对照，没有新增QC图、训练规则或数据依赖。

## 修改范围
修改已有3文件：06入口、06 README、根README。新增2文件：06工作函数、tests/test_metacell_refactor.R。另新增本验收说明与验证证据。workflow.py、config、其它模块/工具、原18项R和23项Python测试源码均未改；部署前56项快照hash及两个新文件不存在条件全部核对，通过后再逐项发布，未发现同期编辑。核心文件完整SHA见验证摘要。

## 提取次序核验
这次是结构重构，主脚本AST确实改变，不能拿上次格式化AST相同的结论套用。

八个函数中移入的原语句块逐一用去srcref AST比较，与旧入口对应片段完全相同；新参数别名与返回list显式单列，不冒充旧语句。块与旧行号映射在behavior_comparison_after.json的extraction字段。

|函数|原职责与顺序|
|---|---|
|prepare_organ_rna_input|缺器官/单counts层/原始整数检查、基因对齐、类型及明确重复映射|
|calculate_rna_geometry|原NormalizeData→HVG→ScaleData→维数检查→RunPCA→同顺序坐标|
|create_organ_metacells|原makeMetaCells→器官前缀同步到矩阵/成员/metadata|
|collect_metacell_groups|原合并顺序、成员键唯一检查与metadata行名|
|save_all_metacell_groups|先写全部raw/members/metadata，保留原失败时已写文件行为|
|select_training_metacells|原retained与至少2个训练行检查|
|filter_training_features|原global/local过滤、先存全基因深度、rankings交集、表达TF与审计字段|
|export_training_inputs|原写出顺序、文件名、raw主矩阵/log对照、零深度报错位置及loom关闭|

种子仍在主入口读取总RDS之前设置一次；原PCA seed.use不变。基因顺序、索引、TF regex/名单规则、阈值、full-library分母和文件名均未修改。主输入仍为总RDS，未切换到追加保全的单器官RDS。

## 实际行为验证
部署前在候选、部署后在服务器正式入口，各运行一次11场景旧/新对照。实际核心聚合/过滤/表达TF规则运行于小Matrix矩阵；两入口使用相同fixture。

- success：全部11种原输出的值一致；成员/metadata文本一致，raw聚合、训练基因顺序、全基因深度log对照和TF名单有独立预期断言；Leaf刻意反转输入基因顺序。
- small_training、no_TF、zero_depth、bad_layer、unconfirmed、gene_mismatch、missing_organ、noninteger、bad_dims、output_exists：错误消息/类别、失败前文件集合及输出值一致。特别验证先保存全部分组再拒绝训练，以及先保存raw再报零深度。
- 11场景的调用/读写顺序和最终RNG状态完全一致；mock中对种子和PCA调用参数也记录比对。
- 重新运行已有23项Python合同、18项R合成检查，通过；12个当前模块/测试R文件parse通过。
- preflight仍退出1，仅真实生物重复独立性未确认；没有伪填映射。正式results为空。

## 验证边界，不作生产验收
没有反序列化真实RDS，没有运行真实Seurat/PCA、rankings/GRN/ctx/AUC、Slurm或RStudio。行为差分中的Seurat对象/归一化/PCA、arrow读取与loom构建器为mock；loom仅比较传给写出器的矩阵payload及调用/关闭顺序，不验证真实HDF5编码。不能由此保证真实包版本、内存、真实PCA数值、对象外部指针或所有动态异常已验证；结构提取后的调用栈/conditionCall位置可变，未声称traceback相同。

原先的生物重复证据缺口、真实assay/PCA与RDS内部引用未核验、13增强评分超时和科学稳健性等均保留。旧格式化验收文档只说明当时的格式整理；当前06以本结构验收为准，不重写历史_SUCCESS去伪装新源码已验收。

## 快照、指纹和复现
- 原代码快照：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/_archive/metacell_structure_before_20261125_003649/before_code.tar.gz`；解包副本在`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/_scratch/metacell_structure_20261125_003649/original`。
- 新入口/辅助源码及当前58项hash：本工程代码和`docs/metacell_structure_20261125/owned_source_after_sha256.json`。
- 原/新对照和日志：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/_scratch/metacell_structure_20261125_003649`；文档目录另存摘要日志及before/after行为JSON。
- 复现命令（仍只mock小数据，输出仅放scratch）：

```bash
ROOT=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2
RUN=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/_scratch/metacell_structure_20261125_003649
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript --vanilla \
  "$ROOT/tests/test_metacell_refactor.R" "$ROOT" \
  "$RUN/original/modules/06_metacells/01_prepare_metacells.R" \
  "$RUN/original/modules/06_metacells/makeMetaCells.R" \
  "$ROOT/_scratch/new_refactor_check"
```

首次运行证据目录应选择未使用的新名，避免混淆既有测试记录。

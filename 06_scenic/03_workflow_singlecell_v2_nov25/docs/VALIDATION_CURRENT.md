# V2 当前验证记录（2026-11-24，Asia/Shanghai）

## 定位
第一阶段：独立代码候选和合成验证，不是完整生产验收。服务器真实目录：
`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。
2026-11-24（Asia/Shanghai）复核该目录物理路径不经过旧share软链接；df为ustor_data、20T总、11T可用（文件系统容量，不代表个人quota）。正式`results/`为空、事务locks为空；没有提交或取消任何Slurm任务。

## 已实际运行
|检查|实际结果|证据（本项目_scratch/test_evidence）|
|---|---|---|
|Python/shell语法、DAG、路径隔离、CPU/seed、manifest失败/中断/篡改/混批拒绝、原子发布及已有输出不覆盖、成员与nonself边界|23 tests通过|python_contracts_final.log|
|R语法|9个R文件parse通过；Seurat/arrow/SCopeLoomR包路径可解析|r_parse_final.log|
|metacell合成|18 checks通过：n=1/9/10/29/30/31/60/61/80/136，确定性、近等量、不跨组、不重不丢、counts守恒、基因重排、小组标记、技术文库共享真实replicate和未确认replicate拒绝|r_synthetic_final.log|
|合成motif 04a→04d|2个来源矩阵精确/RC合并为1；主注释排除歧义关系，完整来源仍保留；合同/独立validator通过|motif_tiny_final.log|
|AUCell库级小样本|7 cells×100 genes；有限、ID一致、固定背景批量/非批量相等，通过|aucell_tiny_v1.log|
|项目13 scorer完整合成增强测试|**未完成/未通过验收**：timeout120返回124；含容器展开和多次导入/评分，总156秒含清理。不能据此断言是算法错或已通过。未做绕过，测试进程已无残留|aucell_tiny_final.log|
|廉价preflight|**BLOCKED（预期失败）**：唯一报告项是16个文库的生物独立性尚未证实|preflight_final.json|

注意SSH外层命令最后打印日志可能返回0，不能替代测试本身退出码；增强AUCell测试记录为124，而非0。未将23 tests与18 checks相加冒称全流程通过。

## 未运行/未证明
- 未读取4.7GB总RDS或约159MB单器官RDS；实际assay/layer/PCA来源尚未核查。小型metadata显示115395细胞，不等于验证了真实对象。
- 未建TSS/motif库/rankings、未运行真实06/GRN/ctx/AUC、未执行全量rankings validator。合成矩阵不证明真实数据库方向/版本/ID正确。
- 不能由Rep编号/GSM断言生物学独立性；replicate_map的真实生物重复留空、确认no，06/13因此不允许正式消费。
- 邻域容量分组target30为透明初值，非已证明最优；未做真实半径/状态保真/跨重复网络稳定性。
- 13c仍每器官读取总RDS，存在性能待优化；旧rankings导入器未实现，普通入口拒绝隐式reuse。
- 原SC00案例的celltype RSS、完整CSI/图聚类、真实contrast的差异/方差模型、植物通路与TSS位点扫描尚未全部实现，见CASE_TO_RICE。
- 第一套02/03适配器尚未逐文件穷尽对照，不把两个工程所有组件称为择优审查完成。

## 下一步（尚未执行）
先核对来源材料确定真实replicate定义；建议申请一次只读、单器官Flag_Leaf对象检查，限assay/layers/metadata/PCA来源，不聚类不建网。补完13增强合成测试与按单器官读盘前的来源一致性检查；确认后再提出最小真实集成测试资源/范围。无论如何不直接提交全量流程。

## 存储更新
2026-11-24必需依赖已实际移动至新工程；见migration_20261124/验收摘要.md。23项合同测试移动后重跑通过；replicate阻塞、真实对象未读与增强13测试timeout状态不变。

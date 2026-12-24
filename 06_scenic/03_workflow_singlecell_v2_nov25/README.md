# 水稻 SCENIC 迭代版 workflow_singlecell_v2

任务 SCE-2；2026-11-24。**这是独立的新代码候选，不是“第二套最好”的声明，也不是旧 scenic_v2_stepbystep。没有复制原results、没有迁移原数据。**

真实目标路径：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。

## 当前状态和第一步

本轮只进行代码、路径和小型合成验证，不运行全量RDS、rankings、GRN、ctx或全量AUCell，不提交Slurm。具体测试结果见 `docs/VALIDATION_CURRENT.md`（以实际记录为准）。**不泛称all pass：真实RDS/包行为/大规模内存/科学稳健性未验证。**

第一步仅运行廉价检查（在现有singlecell Python环境，不提交作业）：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2
PYTHONDONTWRITEBYTECODE=1 /public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python workflow.py preflight
```

`docs/replicate_map.tsv` 已依据实际小型metadata和16个GSM映射填写，但 `biological_independence_confirmed=no`。**biological_replicate当前留空，必须由来源证据填写；不同GSM/Rep编号不等于已证明独立生物取样。技术文库可映射到同一真实生物重复，不强制每个GSM独立**；现有可读论文扩展图称replicates，未据此冒认独立性。06/13消费真实数据前会失败并给出原因，不能为了通过把no无证据改yes。

实际输入RDS 4.7GB未读取；它的PCA来源尚未核实。本版不假装SCT PCA是RNA，会在未来06显式从RNA counts重做RNA-normalized PCA（仅用于邻域，不用于GRN表达）。下一步需先同意一个**单器官元数据/assay/已有PCA来源只读检查**（例如Flag_Leaf单器官RDS约159MB，不做聚类/建网）；本轮没有做。

## 默认科学设计与案例边界

默认：跨八器官发现全局候选regulons，再在原始单细胞上统一评分，按organ×cell_type和真实replicate汇总。全局共表达+motif支持不等于直接因果；不同器官也有年龄/采样差异。

- organ×可靠cell_type×明确replicate内，不重叠的局部容量近邻分组；target30只是可配置起点，非已证明最优。算法选择外围点作种子后取最近可用细胞、分配近等量容量；**不是kmeans，也不保证严格图连通/最优生物同质性**，须看真实组内半径/状态诊断。
- raw sum为主表达；logCP10k仅另存对照，分母采用过滤前全部RNA基因counts。小于min_cells的真实小群仍在raw_all和members，flag后不作为训练行，不跨重复凑数；后续单细胞仍保留，但不能补回未学到的稀有regulons。
- 基因检出单位为每metacell raw count≥1；默认全局≥5 metacells，或同organ/type内≥2 metacells且≥2 source replicates检出，避免只因单个小群而保留。阈值是透明初值，不保证最佳；过滤审计输出保留。
- TF目录并集先检查LOC-Os格式、与MSU7 TSS/rankings基因及训练表达交集，再要求≥2训练metacells检出；不是全部表达基因，也不只motif-supported。目录准确性/歧义来源仍须实际参考审查。
- 保留直接、无歧义推断及其来源；主注释排除all_ambiguous_candidates，完整来源/排除表仍在。compat identity1/q0均为中性接口值，**不称真实相似性/FDR**；不继承旧0.5的人为置信度。
- 精确8位/反向互补等价合并默认开启；容差合并默认关闭，near只诊断。来源schema、rank/key/文件合同来自第一套模块化实现。
- GRNBoost2 seed1仅单次；16个multiprocessing工作进程，BLAS线程上限1；64CPU/490GiB/12h模板。没有自动其它seeds、没有array提交。64worker ctx及metacell AUCell；ctx rank5000/AUC0.05/NES3等全部显式。负相关模块未自动开启。
- 单细胞Python AUCell统一训练gene universe/顺序、完整唯一ctx ID、无权重、seed1、5%窗口；默认成员最小1表示不额外应用09展示门槛（ctx本身有module门槛），小集合/低覆盖仍应标记审查。零表达细胞NA，低检出有flag。14读取统一结果，不再跑另一套R AUCell。
- 成员数、nonself targets和contains_TF分开；不因字段命名删TF。09的≥10成员仅展示导出；12/14不再按TF+大小猜ID。

真正的SC00_GRN案例目标、每个原脚本到水稻资源/步骤、已实现和未实现功能见 **[CASE_TO_RICE.md](docs/CASE_TO_RICE.md)**。**目前没有处理contrast：不能把器官命名为CTRL/STIM，也没有实现全部IFNB下游统计/CSI/通路/给定TSS扫描。**

## 00–14 输入输出与执行顺序

全部通过 `workflow.py run <stage> --execute` 单步运行。默认不执行；没有run-all、没有自动sbatch。旧模块Slurm入口已禁用，避免绕过事务合同。根 `run_stage.slurm` 是单步模板，**本轮未提交**；64CPU/490G模板主要匹配07，其它步骤以后应按参数合理覆盖资源。

|模块/阶段|输入→输出；主要变化|
|---|---|
|00 preflight|YAML、路径、replicate映射→廉价诊断；不读RDS、不建参考|
|01|genome/GTF→TSS±3000 FASTA；链向/边界检查|
|02a→b→c→d|CISBP原记录/映射/PWM→来源最终矩阵、annotation、catalog；保留证据|
|03a→b→c→d|PlantTFDB MEME/信息/目录→来源最终矩阵及注释；中性接口值|
|04a→b→c→d|已完成01/02d/03d＋来源registry→来源合同检查、矩阵等价、主/扩展注释、独立验证；模块化择优整合|
|05→05v|FASTA+新参考→scores/rankings；随后独立排列/方向/同分/ID检查，05v未成功禁止06|
|06|只读Seurat RNA/metadata+参考/05v→全组raw、训练raw、对照logCP10k、members/purity/半径/过滤审计、loom/TF列表|
|07|新06 loom+TF→单seed GRN，heartbeat与QC；stage事务失败不发布|
|08|07+06+05+04→ctx及QC，阈值显式|
|09|完整ctx→≥10成员GMT+TXT（保留唯一ID），不影响主AUCell|
|10|完整ctx+训练loom→metacell AUC；这是聚合层，不与单细胞混作重复|
|11|完整ctx→n_members/n_nonself/contains_TF及成员长表|
|12a/12b|metacell AUC+metadata→描述性器官图；11→候选TF–target网络，无因果宣称|
|13a/13b|保留器官RSS/Pearson描述性功能；不冒充案例celltype RSS/CSI完整复现|
|13c→13d|按器官导出原始cells的固定背景稀疏counts→统一Python AUC、QC、biological_replicate×cell_type均值（保留重复，不输出伪重复p值）|
|14|读取统一biological_replicate×type结果→RStudio表；不重读全RDS、不独立评分|

完整依赖由 `workflow.py:STAGES` 定义，不能跳过未完成的上游。13c当前沿用每次读总RDS的旧导出方式，八器官会重复读盘；**这是已知性能待优化项**，不影响其只读/评分定义，但在正式计算前应优先按单器官RDS并核对来源，不能暗称最优实现。

## 隔离、失败与复用

- 旧两套工程和共享原始资料只读。外部输入可能经软链接解析到`/public/share/Work`，只作读取。
- 所有产物在本目录`results/`；transaction、TMPDIR、cache、容器/tmp均在`_scratch/`（07不再使用Dask spill）；日志绝对写本目录`logs/`。
- 容器`/public:/public:ro`，仅本新根目录覆盖rw，`--containall --no-home --pwd`；不会给旧共享项目rw bind。主机R/Python脚本的写路径也由配置与transaction约束，关闭旧共享源码pycache。
- 每步先验证上游_SUCCESS、文件hash、run_id/config/source合同，再在新transaction目录计算；子进程失败写FAILED.json，不发布正式目录；成功后原子发布含_SUCCESS目录。已有输出不覆盖，旧失败scratch保留供诊断。锁可拦重复同时启动；进程被kill遗留锁需人工核对，不能自动重提。
- 正常入口暂时完全拒绝`reuse_inputs`，不自动混旧批次。rankings精确来源验证要求见`tools/reuse_policy.py`：FASTA、矩阵内容、motif/gene集合、工具版本/参数和feather hash；**该检查器不是已完成旧库导入器**。证据不足须显式审查，不能同数量就reuse。
- 真实运行完成manifest会hash大输入/产物，这是正式步骤的一部分，可能增加I/O；廉价preflight不会扫4.7GB RDS。
- 原旧结果可作为只读baseline，不能把旧AUC/pairs拼到新06上。采用新聚合/TF/证据后要重跑06以后；01–05仅在来源合同相同且审查确认后才可能复用，当前未导入旧库。

## 来源与仍需验证

详见 [MODULE_ORIGINS.md](docs/MODULE_ORIGINS.md)：第一套04 registry/comparator及05强验证已实际移植适配；第二套部分路径/主流程/绘图作骨架；06重新实现，吸收第一套组内/审计及全基因分母优点；SC00案例提供问题链条，但物种与实验设计不能照搬。

论文支持SCENIC和植物自建库这条路线，不证明target30、图/容量分组、任何归一化或TF全集一定更准。当前只交付可审查实现候选；真实对象层/PCA/ID、依赖、实际内存、motif读取、网络/评分稳定性均未由合成测试证明。先解除有证据的元数据阻塞、做限定范围对象检查，再决定小规模集成计算；没有立即运行全量的授权。

## 2026-11-24 原始依赖已实际移动

原先“旧资料只读留在原位”的描述已被本次明确移动授权替代。原始必需文件已移动入本工程，不再依赖即将删除的~/rice_singlecell_atlas；此变更不构成旧结果科学复用。准确清单、未迁项、其它工程影响和当前验证限制见[依赖移动验收](docs/migration_20261124/验收摘要.md)。历史文档和manifest旧路径只作溯源。

## 追加七器官RDS保全

本批移动7文件，共4,560,305,953字节；累计3050文件，共10,999,271,483字节。每项目标SHA256/大小独立复核且源路径不存在。

- Culm：`Culm_annotated.rds`，754,145,244字节。
- Root：`Root_annotated.rds`，1,302,430,150字节。
- SAM：`SAM_annotated.rds`，730,294,496字节。
- Tiller_Bud：`Tiller_Bud_annotated.rds`，358,916,202字节。
- Spikelet：`Spikelet_annotated.rds`，199,172,733字节。
- Leaf：`Leaf_annotated.rds`，533,953,745字节。
- SP：`SP_annotated.rds`，681,393,383字节。

统一目标：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/inputs/expression`。已有Flag_Leaf文件未再次移动。config未变，仍以annotated_list.rds为实际主输入；不声称总RDS与单器官等价，也未解码内部外部指针。未反序列化、未真实分析、未提交/取消作业、未操作RStudio。当前preflight退出1，原生物重复阻塞及科学未验收状态不变。详细记录见追加7_RDS保全.json。

## 源码可读性约定（2026-11-25）

- R 使用两空格、Python 使用四空格缩进；独立语句分行，长调用分段，优先照顾人工审查。
- 06 明确标注输入、输出、逐步做法与适用边界；重要原注释保留。为了精确 AST 等价，不擅自给原单语句分支增加花括号。
- 本轮只改空白、换行和注释；算法、参数、路径、变量名和接口不变。config.yaml 与 shell/Slurm 源码不改。第三方建库工具、资源、输入和 legacy 不在格式整理范围。
- 源码字节 hash 因格式改变；旧测试日志仅为历史证据。以本次格式后的语法、AST 等价与重新运行的合成测试记录为准，不把旧 manifest 冒充新代码验证。真实对象未审查、生物重复阻塞和增强13测试超时等边界仍保留。

## 06按分析步骤组织（2026-11-25）

06入口改为可逐段阅读的实际分析脚本，细节提取到同目录metacell_workflow_helpers.R；makeMetaCells.R核心不改。不是新的科学方案或另一套展示流程，原事务入口/种子/过滤/文件名保持。结构重构不宣称入口AST不变；前后合成行为差分及未验证边界见docs/METACELL_STRUCTURE_20261125.md。

## 06优先与案例逐段对照（2026-11-25后续）

当前06按00_metacell.R的段名/顺序和mc.mat、mc.cellmeta、metacells.list等对象呈现，主脚本直接展示makeMetaCells与build_loom/close。上轮55行框架式入口已被本版替代；科学方法/参数未变，旧格式/结构报告仅为历史。视频未提供，只据已贴原代码；映射和必要差异见docs/06_CASE_ALIGNMENT_20261125.md。

## 历史：07/08按案例分段对照（已被下节07实现切换替代）

07真实Dask driver按inputs/outputs/reference/build GRN呈现，实际pyscenic grn入口直接可见；08的唯一真实pyscenic ctx命令在modules/08_ctx/run_ctx.sh，Python适配器与原输出校验保留。由同一现有容器和workflow单步事务执行，不再运行另一份案例命令，不自动串联。新shell已纳入来源hash合同。参数与06/09后续均不改；没有真实计算。分段映射、输入输出、参数差异/验证边界见docs/07_08_CASE_ALIGNMENT_20261125.md。

## 当前07：已真正切换案例multiprocessing（2026-11-25）

真实命令在modules/07_grn/run_GRN.sh，薄适配/原QC在run_GRN.py；不再调用LocalCluster或pyscenic grn。默认16进程/seed1，GRNBoost2不变，Dask线程/每worker内存/heartbeat配置已移除。Normal64CPU/490GiB/12h模板不变，不能把16×4当实际资源。08实现、06及后续不改；不自动串联。

本轮遵照“不要测试运行”：只静态AST/bash-n/配置路由及hash检查；没有运行测试或项目。旧Dask版本23合同等结果是历史，不验证此新实现。新方法不承诺位等价；真实生物重复和原13超时阻断不变。依据与静态记录见docs/07_MULTIPROCESSING_20261125.md及docs/grn_multiprocessing_20261125/。

## 当前09：案例CLI与项目模式共用导出逻辑

modules/09_regulon_export/regulon2gmt.py支持两个位置参数（ctx文件、输出前缀）的独立导出，也保留workflow零位置参数+--config项目模式。项目继续输出02_ctx.regulons.gmt、POLICY.txt，新增02_ctx.regulons.txt；独立模式输出<prefix>.regulons.gmt/.txt与<prefix>.POLICY.txt。默认门槛10含TF自身，保留r.name，不加human logo，不影响完整ctx/AUCell。

本轮仅09和必要文档：原科学配置、06/07/08、10–14及framework不改；无测试/分析执行。接口、不覆盖/多文件失败边界及环境要求见modules/09_regulon_export/README.md、docs/09_EXPORT_CLI_20261125.md。

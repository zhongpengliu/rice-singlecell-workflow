# SC00_GRN 案例原代码 → 水稻分析映射（2026-11-24）

已实际读取 Mac `/Users/liuzhongpeng/同步/SC00_GRN/scripts/` 中13个R/Python/shell脚本，并读取其 `R/` 10个辅助R文件；原文件未改。这里不是把已有第二套工程当案例替代，也不声称改物种名就完成案例复现。

案例真正问题是 `00_metacell.R:1–4` 的 **IFNB外源刺激→TF活性→转录变化→通路**。现有八器官水稻表是normal、不同器官/发育年龄，不能把“Root vs Leaf”伪装为“CTRL vs STIM”。本版默认是全局regulons＋organ/type活性；condition_column=null、contrasts=[]。有可信处理/基因型及独立重复后，才能启动案例的处理效应链条。不能因图像类似就说复现了IFNB结论。

| 案例原脚本及证据 | 水稻资源/解释 | 本版落点与状态 |
|---|---|---|
|00_metacell.R:35–54按group分开、UMAP1:2聚类；77–88人类motif TF与hg38库；R/makeMetaCells.R聚合|MSU7 RNA counts、可靠cell_type与样本映射；按organ×type×replicate，使用RNA PCA邻域，不用二维UMAP决定距离；TF候选目录经表达/基因ID核验|06采用新局部容量分组，raw sum主输入，另存logCP10k对照；所有细胞在members有记录，小组flag；真实RDS尚未读，暂未运行|
|01_run_pyscenic_conda.sh / singularity.sh：GRN→ctx；02_regulon2gmt.py导出|水稻TSS FASTA、CISBP/PlantTFDB source registry、rankings、TF目录和容器|01–11对应，科学参数显式；来源与完成状态合同；不直接使用human库、没有提交作业|
|03_after_scenic.R:16–77单细胞regulon评分，78以后PCC/模块热图等|统一训练背景和完整ctx IDs，在水稻单细胞评分；共活性需区分组成/共享靶基因|13c/d统一评分，13b保留描述性metacell Pearson；14只读取统一结果。案例完整交互式模块热图/挑模块尚未逐项移植|
|03_ifnb_affected_cell_types.R:40–42 ComputeModuleScore；后续AUC空间PCA/UMAP与细胞类型受影响程度|器官/类型活性探索可做，不能把器官年龄/类型组成差当处理反应|共同评分矩阵接口就绪；受处理影响排序必须等待真实condition/contrast，未实现/未运行对应处理模型|
|04_ifnb_induced_tfs.R:20 PCA loadings；65 variance decomposition；125细胞级wilcox|有明确处理、配对/独立样本设计时才有“induced TF”含义；跨器官只能描述关联。每cell并非独立实验重复|不照搬wilcox伪重复；保留replicate×cell_type汇总接口。PCA/方差分解/重复层面contrast模型暂未实现，不假造样本关系|
|05_tf_modules.R:15 regulatory graph；123起activity/CSI模块聚类|水稻TF–target图、统一AUC；符号/唯一ID/共享靶基因需要保留；模块不是TF直接互作证据|12b网络＋13b Pearson基础保留；完整graph clustering/CSI模块选择尚未实现，列为后续案例功能，不能把Pearson表说成CSI复现|
|06_umap_rescue.R:5/34/55/80依次去指定TF模块/组/类型regulon再看UMAP|可作嵌入敏感性演示，不能删除真实生物信号后称“消除混杂”或证明因果|默认不自动去模块、不因图更混合判优；待模块定义/目标确认后作为可选探索，未实现|
|07_ifnb_downstream.R:16起细胞类型内DE→GSEA；43 human hallmark；56起TF解释|须水稻一致ID的GO/KEGG/其它gene sets、真实contrast与replicate层面RNA汇总；不能直接用人类hallmark/TSS坐标|原始RNA与统一TF评分接口可供后续；缺少本任务确认的处理contrast和水稻通路版本，GSEA链条未实现/未运行|
|08_nice_visualization.R:16/33 IFN-gamma网络|可以画水稻候选TF–target网络，或与已确认植物通路交集；网络边仅候选|12b提供基础图；通路着色需上述水稻gene sets，不把人类IFN通路硬改为水稻|
|09_cell_type_specific_regulons.R:43 calRSSMat|水稻cell_type/organ/type分层的RSS；类别大小、采样及replicate贡献影响需报告|目前13a是器官层RSS，**不是该脚本细胞类型RSS的完整复现**；统一单细胞AUC/metadata已设计为后续type RSS的输入，尚需实现type级RSS与重复敏感性|
|10_upstream_TF_for_given_TSS.R:15 hg19 JASPAR bigBed，CXCL10；53取SCENIC∩JASPAR，72以后活性图|需用户目标MSU7 gene/TSS；可先用ctx成员表反查候选TF，再与MSU7上植物motif的局部扫描结果交集。rankings没有TFBS碱基坐标，不能当作bigBed|当前11可提供候选TF查询基础；具体目标基因、植物motif位点扫描/背景阈值尚无实施，禁止复用hg19坐标。该功能未实现，后续不能说仅换gene symbol就完成|

## 三类数据必须分清

- **物种替换必需**：MSU7基因组/GTF及LOC-Os ID、植物TF目录、植物motif及annotation、匹配的cisTarget库；GO/KEGG等还要同ID和版本映射。
- **实验设计不能替换名称解决**：IFNB处理、CTRL/STIM、donor/replicate；本数据不同器官伴随不同发育年龄，不能伪造随机处理对照。
- **方法可继承但需验证**：计数聚合、GRNBoost2、motif剪枝、AUCell、RSS/CSI/图/富集框架。示例硬编码参数、人类TF名、挑选模块、2D UMAP、细胞级显著性检验都不是“最优方法”的证据。

本轮先交付可隔离、可追踪的核心管线实现与廉价合成验证；上表明确标为未实现的案例功能没有被悄悄替换成其它方法。后续应按用户研究问题补齐，而不是为了凑脚本编号批量生成未经验证的统计代码。

## 00_metacell.R的视频对照呈现更新

当前06入口尽量复用原案例段名/先后/对象名，makeMetaCells与build_loom直接可见；不把之前自定框架当模板。此处只据已贴代码/原文件，不声称看过视频。精确段落映射、物种资源替代与已选方法差异分列于06_CASE_ALIGNMENT_20261125.md；CTRL/STIM/二维UMAP未被恢复，科学参数未改。

## 01_run_pyscenic两种环境脚本 → 当前07/08

两份原脚本已完整读取。当前选择既有Singularity镜像：07真实GRN调用在run_GRN_16workers_4threads.py，08真实ctx命令在run_ctx.sh（Python适配器调用），不同时跑conda版。保留输入/输出/reference/1.build GRN/2.cisTarget分段；原第3步GMT对应09，本轮不改/不自动运行。逐项差异见07_08_CASE_ALIGNMENT_20261125.md。

## 当前07实现修正（2026-11-25，替代此前Dask映射）

原案例conda脚本的time arboreto_with_multiprocessing.py现在对应真实modules/07_grn/run_GRN.sh；本工程仍在既有SIF运行该已安装脚本，环境路线不同但入口/参数形式同案例。保留16进程/seed1，不照搬10/777；Dask实现已停用。只做静态检查，未运行任何测试或算法；旧Dask测试不覆盖新07。08与09不变。详见07_MULTIPROCESSING_20261125.md。

## 02_regulon2gmt案例接口 → 当前09（2026-11-25）

依据已给出的案例接口/逻辑说明适配：两个位置参数regulon_file/output_prefix、load_signatures、for r和>=10成员、GMT+TXT均保留为可读实质代码。新增兼容项目配置入口但共用一个导出循环；不用human logo、不按TF(Ng)重命名，保留完整r.name和成员（含TF若存在）。项目旧GMT/POLICY命名不变，新增TXT，不影响ctx/AUCell。本次据已确认的案例接口与逻辑说明适配，不声称逐字/字节复刻原附件。详情见09_EXPORT_CLI_20261125.md。

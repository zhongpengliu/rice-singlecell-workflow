# 15 · 在RStudio中跟着After SCENIC案例逐段阅读

这是**新增独立交互案例**，不是workflow.py的新stage。保留06–14、config评分定义和原launcher；不自动运行、提交或启动任何服务。

## 先知道目前能做什么

代码已编写，但**不能声称现在打开RStudio就可完整运行**：

- 只读安装清单确认：绑定的singlecell环境实际R **4.5.3**、Seurat **5.5.1**、SeuratObject **5.4.0**；镜像名字`rstudio_4.4.2.sif`不等于其绑定R的版本。
- 在R_ENV/lib/R/library及本次检查的常见用户库中，**未找到AUCell、clusterProfiler、qs的DESCRIPTION**。镜像内部未展开、用户自定义R_LIBS未执行核验；不能断言其他位置绝无这些包。本轮未加载包、安装或升级任何包。
- 默认09 GMT目前**不存在**。本模块不会替你生成ctx或GMT，运行前会准确报错。
- 真实RDS未读；assay/layers、基因ID交集、器官标签、外置指针、UMAP/PCA来源全部仍未验收。旧13超时与真实生物重复未确认的阻断仍保留。

## 文件与打开方式

新根：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。

1. RStudio中用Files打开`modules/15_rstudio_case_after_scenic/03_after_scenic.R`。
2. 先检查顶部配置：默认`inputs/expression/Flag_Leaf_annotated.rds`（静态存在，158,586,997 bytes）；不是删掉其余器官。可明确换其他器官；总list必须指定真实`list.element`；多器官Seurat必须填真实`organ.value`。不拼接各器官独立UMAP当联合UMAP。
3. 确认所用R库具备所需包、09已完成，检查`regulon.file`。默认`results/main_seed1/09_regulon_export/02_ctx.regulons.gmt`；对应09 `_SUCCESS.json`中的GMT/POLICY SHA256必须一致。它只是来源/文件完整性核对，不冒称重新验证全条生物学链。无manifest的独立GMT必须先人工核对，才显式改`allow.standalone.gmt=TRUE`；不造标记。
4. 按标题逐段选中运行，依次看到seu、regulon.list、ComputeModuleScore、FeaturePlot/VlnPlot、UMAP、PCA、qsave。不建议未经检查一键source；也不能只运行末段绕过对象来源。
5. 默认cell_type/sample列名来自现有配置，但真实RDS运行时再查。sample只作描述标签，默认不split；不假造CTRL/STIM或把器官冒充处理。

## 与视频原脚本一一对应

仅据已提供原代码/原文件，未观看未提供的视频。

|原案例段落|本模块对应|必要差异|
|---|---|---|
|Aims：PBMC CTRL vs IFNB|Aims：水稻单器官cell_type的描述性活性|物种/研究问题替换；不移植IFNB结论|
|library + source R helper|同名函数/分段，真实source模块内helper|helper从原Mac文件读取后最小兼容，非假实现|
|读Seurat、去人类细胞、原umap|seu <- readRDS、校验所选器官、原umap存在才画|不删除人类特定类型、不硬编码人类levels；不声称原图一定来自harmony|
|read.gmt → rg.names → lapply → summary → saveRDS|相同变量与顺序|09已保留canonical ID，不再sub TF(Ng)|
|ComputeModuleScore Windows/Linux|只调用一次，按当前分配限额|原案例cores5改为默认1、最多min(3,Slurm额度)，避免RStudio fork|
|AUCell/RNA FeaturePlot、VlnPlot|直接可见，显式切换assay|选择真实regulon/TF；缺umap/data/TF则明示跳过，不造结果|
|RAS UMAP → 原umap/RAS对比|直接RunUMAP + DimPlot|correlation是沿案例的探索选项，不是已证水稻最优|
|ScaleData → RunPCA → PC1/2图|相同主要调用|不移植PC1/PC2生物学含义；按数据规模限制npcs|
|qs::qsave|单独新文件|绝不覆盖输入/13/14|
|探索UMAP neighbors500/min.dist.05|默认关闭的同名段落|邻居数≤细胞数−1；结果另存|
|RNA HVG UMAP|默认关闭的同名段落|只用已存在RNA data/HVG；不复用SCT PCA，不自动NormalizeData|

细节来源和最小兼容改动见`SOURCE.md`。原案例未提供最终水稻图，本轮也**没有生成图或任何真实结果**。

## 评分定义：不要与13/14混用

- 输入：09的展示GMT（导出门槛默认10成员、包含TF自身若在集合中，非完整ctx）。主脚本再显式与所选RNA基因背景求交；**至少10个可测成员**才评分，原始/可测数与覆盖比例完整记录。这是相较案例的QC/方法选择，不是水稻必需规则，更不保证提高准确率。
- 背景：所选单细胞RNA raw counts的**全部feature，保留原顺序与零表达行**，不是仅取regulon基因。不同器官各自跑若背景不同，分数不能直接当统一尺度比较。
- 实现：原helper逐500细胞AUCell_buildRankings→AUCell_calcAUC→cbind；aucMaxRank=ceil(0.05×背景基因数)，normAUC=TRUE，keepZeroesAsNA=FALSE，随机打平含零值的并列排名。低深度警告不会被“归一化能消一切混杂”掩盖。
- seed=1、RNGkind=L'Ecuyer-CMRG；默认外层串行（RStudio fork不稳），显式请求才可到min(3,Slurm额度)，Windows固定1。AUCell排名内层SerialParam、calcAUC nCores1；future顺序执行，启动副本BLAS/OpenMP各1。**不是16×4，也不是cores5**。不同包/批次/核数不保证位等价。
- Seurat可能把下划线改掉，水稻LOC_Os常见：assay用RG000001等一一对应安全ID，`regulon_feature_map.tsv`和seu@misc记录canonical ID。原GMT/list与另存score矩阵仍是原ID；展示标题用原ID，不合并不同regulon。
- 降维排除零方差集合，但评分文件保留全部可评分集合。NA/Inf、全平凡、correlation常数向量、小样本越界明确停，不补0、不抖动造图。
- **13**：完整ctx、统一Python单细胞评分背景/参数，按已确认重复汇总；**14**：读取13的统一结果。本模块15重新做R AUCell描述性探索，两者集合/背景/实现/参数不同，不能混合、直接拼分数、当独立重复或替代正式13。

## 输出与中断

只写`results/15_rstudio_case_after_scenic/<run.label>/`。标签默认Flag_Leaf+时间，换器官同步改标签；已存在目录/文件/链接拒绝覆盖。默认主脚本会保存：

- `METHOD_SOURCE.json`：实际输入/代码SHA256、09来源、参数、包版本、所选字段。
- `RNA_gene_universe.tsv`、`selected_cell_metadata.tsv`、`regulon_coverage.tsv`。
- `03-1.rice.regulons.rds`：原GMT集合；`03-1.rice.R_AUCell_scores.rds`：本模块R分数（canonical ID）。
- `regulon_feature_map.tsv`：Seurat安全ID到canonical ID可逆映射。
- `03.umapRAS_cell_type.pdf`、`03.pcaRAS_cell_type.pdf`；其他图显示在RStudio Plots，不假称均已保存。
- `03-2.rice.seurat.R_AUCell.qs`；打开可选探索后另存`03-3.rice.optional_embeddings.qs`，不覆盖前文件。
- `sessionInfo.txt`、`COMPLETED.txt`。未完成保留`INCOMPLETE.txt`；中断可能已有部分文件，不能当完整结果消费。不创建workflow的`_SUCCESS`，不自动接续09/13/14。

对已有AUCell assay/同名降维拒绝覆盖。分析出错保留诊断产物，改新run.label重新开始；不要用旧对象跳到末段制造完成。

## RStudio启动副本（没有提交）

`modules/15_rstudio_case_after_scenic/scripts/rstudio_case_after_scenic.slurm`

- 基于实际原launcher复制，**原`~/rstudio_hpc/rstudio_no_workspace_scenic_v2.slurm`完全不改**。
- 保持Normal/1节点/1任务/3CPU/150G、原镜像和R_ENV、原HOME/共享标签状态、认证、动态密码、no-workspace。
- 移除11月30日旧共享目录bind；显式bind新项目rw，其中inputs/reference/references/resources若存在则ro。不是用旧目录软链接假装迁移。
- 会话临时文件在新根`_scratch/rstudio_case_after_scenic/<jobid>/`；Slurm日志在新根`logs/rstudio_case_after_scenic.<jobid>.out/.err`（日志含未来动态密码，只供本人读，勿公开）。新增文件内没有真实密码。
- 不加--containall隐藏HOME，不修改/清理RStudio状态，不启动/取消当前服务。副本只供未来经用户决定使用；当前会话若已启动不会被本次加文件影响。
- 先解决缺包/GMT等前提，再由用户自行决定提交。这里不替用户提交，也未运行容器或检查其内部包。

## 静态检查边界

本轮只允许R parse、bash -n、SHA256/不改旧文件核对。没有运行任何测试、mock、preflight、真实RDS、评分、降维、容器或Slurm。静态检查不等于该环境已能运行或生物学已验收。新增R文件会进入现有workflow的全modules来源hash；不改造/补写历史manifest，若旧完成契约因来源树变化拒绝复用，仍需按原来源审查处理。

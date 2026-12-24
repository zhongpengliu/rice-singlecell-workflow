# 水稻单细胞多组学技术路线与代码解读

依据论文 A single-cell multi-omics atlas of rice 与作者公开代码

阅读对象：正在复现水稻图谱、希望使用作者 marker 注释并进行差异表达分析的研究者。整理日期：2026 年 9 月 5 日。

## 1 先确定你在流程中的位置

你的近期目标是把已经完成 QC 和双胞过滤的 RNA 数据，使用作者提供的 marker 注释为细胞类型，再比较同一细胞类型在不同组织或时期中的基因表达。完成这个目标，不要求把作者 01–16 的所有分析都运行一遍。

论文先建立 RNA 与 ATAC 联合图谱，再基于图谱开展调控网络、拟时序、性状关联、跨物种比较和突变体验证。作者 01–16 是研究分析模块集合，其中包含探索式代码、外部对象和手工注释；文件编号不能理解为完全自动衔接的 16 道工序。

本文同时说明三种证据：**论文**是 Methods 与图注所报告的方法；**作者源码**是当前本地文件实际写出的操作；**你的实现**是 Step13、Step14、Step15 等改写脚本。发生差异时分别列出，避免将改写脚本误当成论文原样复现。

特别注意两套编号：作者 13 是 Monocle3 轨迹分析，你的 Step13 是 QC 与 DoubletFinder；作者 14 是跨物种比较，你的 Step14 是重复合并；作者 15 是 LTPL120 突变体实验分析，你的 Step15 是作者 marker 表达检查。后文用 A01–A16 指作者文件，用 U13–U15B 指你的文件。

**当前进度依据对话记录。** 原始输入路线的 Step13 已打印 Finished；这表示脚本已运行到结束，保存对象是否完整仍应以 readRDS 成功为准。CellBender 已准备安装和运行脚本，但本次没有远程服务器访问，也没有收到全部样本完成记录。Step14 和 Step15 已有脚本，不能据此认定已经完成合并或注释。

建议按顺序阅读：第 2 节看全图；第 3–8 节查作者每一步；第 9–10 节解决 marker 和差异分析；第 11–13 节定位你的文件和当前路径；第 14–16 节核对复现差异与来源。

从数据结构看，流程经历四次变化：FASTQ 序列变成计数矩阵；计数矩阵变成带 QC 的单细胞对象；对象获得 cluster 和 celltype 等元数据；最后围绕特定问题生成差异基因、模块、轨迹或调控网络。细胞条形码与 sample 信息贯穿整个过程。

## 2 论文的总体技术路线

![论文技术路线 每个阶段的软件与产物](rice_paper_route.png)

图 1 根据论文 Methods 的方法关系整理。A04 先构建未做 Harmony 的联合对象，A05 再校正降维并重建 WNN；图中以论文最终方法顺序概括。箭头表示数据依赖，不表示所有公开脚本已自动接通。来源：论文 PDF 第 11–13 页，A01–A16。

## 3 从原始测序到可靠单细胞

### A01 Cell Ranger ARC 和 CellBender

**问题与输入。** RNA 测序读段来自哪些基因，ATAC 片段落在哪些开放染色质区间，它们属于哪个细胞核？输入是每个文库配对的 RNA 与 ATAC FASTQ、library CSV 和水稻 MSU7 参考。

**软件与操作。** 论文使用 Cell Ranger ARC 2.0.2；A01 创建包含 Gene Expression 与 Chromatin Accessibility 的 library CSV，然后执行 count。得到基因计数、peak 计数、BAM、ATAC fragments 和 QC 报告。raw 矩阵保留空液滴，filtered 矩阵保留 Cell Ranger 判定的细胞条形码。两者都可能含 RNA 和 Peaks；表达分析时必须选 Gene Expression。

随后 A01 第 15 行确实执行 CellBender remove-background，第 16 行用 ptrepack 提取 H5 的 /matrix。CellBender 利用包含空液滴的原始计数估计背景 RNA；ptrepack 只改变 H5 组织方式，使 Seurat 更容易读取，不再进行一次生物学过滤。论文写明 CellBender 0.3.2、150 epochs、学习率 0.0001。你的安装脚本指定 0.4.0，实际运行版本以服务器日志为准。[P1 PDF 11；A01:8–16；S1]

**输出与衔接。** 你的 CellBender 路线读取 raw_feature_bc_matrix.h5，结果写入 results/cellbender_qc/样本/outs/。Step13 使用其中的 cellbender_output_filtered_seurat.h5。这里 filtered 是 CellBender 判断为非空液滴的集合，不保证与 Cell Ranger 的 filtered barcodes 完全相同。你的命令排除 Peaks；ATAC counts 原样保留于对应输出条形码，不代表 ATAC 已完成去噪或质量筛选。

**公开代码缺口。** A02 实际读取 Cell Ranger filtered_feature_bc_matrix，而非 A01 刚生成的去背景 H5。因此当前仓库有 CellBender 命令，但这两段公开代码的输入输出并未接通。你保留的两份 U13 已分别明确这两种输入。

### A02 单样本 QC 和 DoubletFinder

**问题。** 哪些条形码可以保留为质量可接受的单细胞核？RNA QC 衡量 nFeature_RNA 与 nCount_RNA；DoubletFinder 判断哪些表达谱可能混合了两个或更多细胞。CellBender 去背景与 DoubletFinder 去双胞解决的问题不同。

**源码顺序。** 创建 Seurat → 遍历 UMI cutoff → 标准化、高变基因、Scale 和 PCA → 扫描 pK → 估计双胞数量 → 两次 DoubletFinder 分类 → 删除 Doublet → 重新分析 RNA → 扫描 resolution → 保存对象及 clustree。[A02:12–32, 39–98]

**阈值有三套，不能混写。** 论文最终过滤标准是至少 500 个基因且至少 1000 UMI。A02 探索 nFeature >200 且 <8000，并循环 nCount >0、1000、2000、3000、4000、5000。你的 U13 使用 200<nFeature<8000 与 nCount/nFeature 的中位数 ±3×MAD。当前原始版和 CellBender 版 U13 的 QC 规则相同；使用 CellBender 本身并不会让阈值自动变成论文的标准。

CreateSeuratObject 的 min.cells=50 筛选的是基因：至少在 50 个细胞中检出；min.features=200 筛选的是细胞：至少检出 200 个基因。前者可能使稀有细胞的某些 marker 在对象建立时就被移除，后续匹配不到时要检查这一环节，不能立即认定该细胞类型不存在。

**DoubletFinder 参数怎么理解。** pN=0.25 指人工双胞在真实加人工的合并数据中所占比例，不是样本的真实双胞率；因此人工双胞数量约为真实细胞数的 1/3。pK 控制邻域大小比例，每个样本通过参数扫描选择 BCmetric 最大的候选值。pANN 是每个真实细胞邻域中人工双胞所占比例；nExp 控制把多少个高 pANN 细胞分为 Doublet。[S2]

你的 rate 表按百分数储存，故 nExp=round(细胞数×drate/100)。modelHomotypic 返回比例，因此你的校正为 nExp.adj=round(nExp×(1−homotypic))。第一轮生成当前样本的 pANN，第二轮复用这个样本的 pANN，仅用 nExp.adj 改分类阈值，不复用上一样本的结果。双胞率表和最高 7.6% 回退仍是经验假设，不能视为本次建库测得的真实双胞比例。

## 4 合并重复和建立 RNA 聚类

### A03 作者先看候选 marker 再合并重复

作者先加载单样本 pbmc.rna，用 FindAllMarkers 查各 cluster 的候选基因，并绘制 top3 DotPlot 与 FeaturePlot；然后以 merge 合并同组织的两个重复。合并后 A03 实际执行 ScaleData、FindVariableFeatures、RunPCA 和 RunUMAP，最终保存按组织命名的 alldata 列表。这个文件没有显式重跑 NormalizeData、FindNeighbors 或 FindClusters。[A03:13–54]

你的 U14 为后续统一注释补充了：只合并 counts、重新 NormalizeData、构建邻居图、扫描多个 resolution，以及输出 clustree。因此你的 Step14 是补全实现，不能把所有功能归为作者 A03 原样内容。你不想找新 marker，所以 U14 已跳过作者前半段 FindAllMarkers。

### 为什么要把两个重复放在一起

合并让同组织的 Rep1 和 Rep2 处于同一套特征、PCA 与聚类空间，便于一次性用相同 marker 定义细胞类型，也便于观察两个重复的细胞是否分布一致。独立注释每个样本也是可行方案；合并不是使用已知 marker 的强制前提。

merge 按细胞扩展矩阵。例如两个样本分别有 8000 和 9000 个细胞，合并后是 17000 个细胞，每个细胞仍是单独的一列。这不会把两个重复的 counts 加成一个样本。add.cell.ids 给条形码加样本前缀，sample 列保存来源；JoinLayers 将 v5 分开的 layers 接到同一 assay 中，也不会把 Rep1 和 Rep2 变成同一个统计重复。

### PCA UMAP 聚类和注释各做什么

NormalizeData 在默认 LogNormalize 下对每个细胞的总计数做尺度校正并 log 转换；FindVariableFeatures 选择变化较大的基因；ScaleData 为特征缩放；PCA 把大量基因压缩成少数综合表达轴。FindNeighbors 在选定的 PCA 空间建立邻居关系，FindClusters 在邻居图上找群，RunUMAP 把邻居结构显示在二维图中。celltype 则由 marker 和其他证据赋予生物学名称。

FindVariableFeatures 选择高变基因不等于寻找细胞类型 marker。UMAP 坐标也不是差异表达检验的输入。重新删除细胞或合并对象后，需要更新高变基因、Scale、PCA 和邻居；对保留细胞的逐细胞 LogNormalize 数值不一定仅因删细胞而变化，重跑标准化是当前流程统一处理 counts 的选择。

U14 扫描 0.1、0.3、…、1.9；循环终点 1.9 是最后一次运行的身份，不代表最佳 resolution。clustree 看群在不同分辨率下的分裂关系，作者 marker 表达帮助判断拆分是否有生物学意义。cluster 0、1、2 是数据内编号，不能照搬作者的编号。

## 5 构建 RNA 和 ATAC 联合图谱

### A04 构造多模态对象并建立第一版 WNN

输入是全样本聚合后的 gene/peak 矩阵、ATAC fragments、基因组注释，以及已有细胞条形码与标签。Signac 用 CreateChromatinAssay 建 ATAC assay，RNA 走 PCA；ATAC 走 RunTFIDF、FindTopFeatures、RunSVD，得到 LSI。TF-IDF 调整 peak 的检测频率和细胞测序深度影响，LSI 是适用于稀疏可及性矩阵的降维表示。[A04:8–74]

FindMultiModalNeighbors 根据同一细胞的两模态邻居信息构造 WNN；随后在联合邻居图上做 UMAP 和聚类。它要求 RNA 与 ATAC 对应同一个细胞，不能只按条形码字符串或细胞顺序猜测匹配。你的 sample 与 barcode_original 是将来对齐的依据，Cell Ranger aggr 改写的 barcode 后缀仍须额外映射。[A04:33–50, 75–93；S3]

A04 还计算 NucleosomeSignal 和 TSSEnrichment 并作图。前者反映核小体相关片段模式，后者衡量转录起始位点附近的 ATAC 信号富集。文件中未见据此执行明确的 TSS 或 nucleosome cutoff；“算了 QC 指标”不等于“已经按阈值过滤”。

### A05 两模态分别做 Harmony 后重建 WNN

论文最终方法先对 RNA PCA 和 ATAC LSI 各自做 Harmony，再把校正后的 RNA 1:30、ATAC 2:30 维送入 WNN。Harmony 对低维表示做对齐，WNN 在两个模态之间联合邻居；二者不等同于把计数矩阵 merge 到一起。[P1 PDF 11；A05:17–70]

一个容易误读的细节是 A05 的 RunHarmony 使用 group.by.vars="tissue"，并非只是 Rep1/Rep2。组织身份可能包含真实生物学差异，不能把这个选择无条件移植为所有组织或时期比较的默认设置。应按研究问题判断校正哪些技术差异，并用未校正表达与样本分布核对保留下来的生物学信号。

**你目前的位置。** U13–U15 是 RNA 处理与注释路线，并未构建上述联合图谱。作者 marker 可先用于 RNA 注释；若要复现论文的最终 WNN 图、ATAC motif 或多模态结果，仍需补齐 ATAC、fragments、统一 peak 坐标及 barcode、Harmony/WNN 和标签衔接。

## 6 从图谱分析表达和调控关系

### A06 RNA 与 ATAC 的相关性

输入为有分组标签的多模态对象。AverageExpression 先计算各群平均表达，再比较群之间 RNA 或 ATAC 特征的相关性；GeneActivity 从 ATAC fragments 汇总基因区域可及性，建立与 RNA 对照的 gene activity 矩阵。输出相关性图及 CSV。[A06:16–114]

这里的相关性主要发生在群体平均后的表达或可及性上，不是直接逐细胞检验“此细胞 ATAC 导致此细胞 RNA 变化”。GeneActivity 也不是实际测到的 RNA。该模块回答两模态刻画的群体结构是否一致。

### A07 motif 富集和 chromVAR

输入包括 ATAC peaks、fragments、基因组、水稻 TF motif PFM 与已有群标签。Signac AddMotifs 匹配 DNA 模式；RunChromVAR 估计每细胞 motif 可及性偏差；FindMarkers 找差异开放 peaks，再以匹配 GC 等特征的背景做 FindMotifs；CoveragePlot 展示基因附近的开放区间与表达。[A07:21–81, 93–108]

输出支持“哪些 TF 家族可能参与该细胞类型的调控”。同一家族可能共享 motif；可及性和 motif 富集不是 TF 蛋白结合的直接测量，也不能单独证明激活或抑制。论文进一步将 motif 与 TF 表达关联，并检索文献证据；不是所有推断都在 A07 内完整实现。

### A08 和 A09 pySCENIC 调控程序

A08 用 create_cisTarget_databases 工具，结合水稻 TSS 上下游 3 kb 序列、motif 文件和 motif 名单，构建 motif 排名数据库。它是参考资源准备，通常按物种、参考组装和窗口定义构建一次，不必每个样本重建。源码不包含这些 FASTA 与 motif 资源的完整提取和整理过程。[A08:2–15]

A09 读取表达 loom、TF 名单、motif 注释及排名库：pyscenic grn 的 GRNBoost2 推断 TF 与基因的关联，ctx 做 motif/context 分析，aucell 给每个细胞的 regulon 计算活性。输出包括 adj.tsv、reg.tsv 和 pyscenic.loom。论文给出 pySCENIC 0.12.1；源码 ctx 带 --no_pruning，不能未经核对就把它写成标准完整剪枝配置。[P1 PDF 12；A09:16–42]

regulon 是 TF 及其候选靶基因组成的集合，AUCell 是表达排序上的集合活性；这两者都不同于用于细胞类型命名的 marker 表。该分支可在注释后按需要开展。

### A10 CellOracle 模拟 RSR1 敲除

Notebook 从已保存的 rice_root.celloracle.oracle 和 rice_root_links.celloracle.links 开始，模拟将 RSR1 表达设为 0，再沿 GRN 传播并预测细胞状态变化。关键输入是 CellOracle 的模型与网络，不是 A09 的 pySCENIC 输出直接改后缀。[A10 notebook cell 7–8 及后续模拟；P1 PDF 12]

论文描述的前置建网还包括 Cicero peak 共可及性、TSS 关联、motif 扫描及 RNA 细胞类型网络拟合。这些准备不完整地体现在当前 Notebook 中。输出属于模型预测；真实突变体表型、基因表达与原位实验提供另一层验证。

## 7 比较细胞状态和共表达模块

### A11 叶与旗叶的差异和细胞亚群

输入是已注释的 leaf 与 Flag 数据。作者使用 Seurat 的 SCTransform 和 anchors 整合、PCA/UMAP，再切回 RNA assay 做表达分析；还选表皮、叶肉等亚群做 Monocle 的 DDRTree 轨迹。此文件同时包含新 marker 搜索、状态相关基因、组织间差异和通路富集，并非只有一次 DE。[A11:5–42, 72–112, 116–181]

真正的同细胞类型组织比较见 A11 第 179–181 行：用 FindMarkers 的 subset.ident 选 Mesophyll、Vascular_cylinder 或 Epidermis，再用 tissue 区分 Flag 与 leaf。代码中未显示按生物学重复聚合的 pseudobulk 检验；原始样本标识仍可保留，但当前这几个检验的分组是 tissue。

这解释了“作者做差异前是否合并”：作者确实在合并或整合的对象中比较；merge 本身没有丢掉细胞来源，检验是否考虑重复取决于后续统计模型。你的方案可先做统一注释，再按 sample×celltype 建立重复级比较，第 10 节给出例子。

### A12 hdWGCNA 共表达模块

输入是带 tissue、orig.ident、降维和 RNA data 的单个 Seurat 对象。该文件虽加载 alldata.Rdata，却将 alldata 当成单个对象使用；A03 保存的同名变量是对象列表，不能仅靠文件名直接衔接。[A12:3–25]

hdWGCNA 根据表达选基因，用相似细胞构建 metacells 以减轻稀疏性，测试 soft power、建立有符号共表达网络，计算模块特征向量和 kME，输出模块基因、模块活性及功能富集。源码网络 soft_power=8，论文 Methods 报告 9，复现时须说明采用哪一种。[A12:13–78；P1 PDF 13]

共表达模块表达的是“哪些基因一起变化”，不是天然具有方向的 TF→靶基因调控边。这里按 tissue 构建的 metacells 也不是保留生物学重复的 pseudobulk DE 样本。RNA regulon、共表达模块、ATAC motif 与 celltype marker 应分别理解。

## 8 轨迹 跨物种与独立实验

### A13 Monocle3 拟时序

输入为选定细胞的 counts 和 metadata。Monocle3 创建 cell_data_set，做 100 维预处理、按 tissue 对齐、UMAP、cluster、learn_graph 和 order_cells；输出轨迹图与 Rdata。论文说使用 CytoTRACE 预测效能帮助确定根状态，但公开 A13 没有指定 order_cells 的根，也没有包含该根选择的完整实现。[A13:10–54；P1 PDF 12–13]

拟时序根据细胞表达状态与选定起点推断相对顺序，不等于实际取样时间。Spikelet_s3/s4/s6 是已有实验时期；拟时序是模型给每个细胞的相对位置，二者应相互检验。论文穗发育还用 Slingshot 2.0.0 和表达模式聚类，不能认为 A13 已涵盖全部穗发育图。

### A14 多物种根细胞比较

水稻与玉米、高粱、绿狗尾草、拟南芥的表达先转为同源群特征。论文用 OrthoFinder 2.5.4 建同源群；A14 读取已存在 Orthogroups.tsv，将同一细胞内属于同源群的基因求和，再用 SCT anchors 整合。随后比较保守 marker、同细胞类型的物种差异与功能。[A14:4–123, 158–174, 224–333；P1 PDF 13]

这种求和改变的是单细胞的基因特征，不是把生物学重复相加。需要额外物种数据、基因 ID 和同源群资源；你的近期目标不依赖这个分支。

### A15 LTPL120 突变体的独立 scRNA 实验

输入是 LTP_G_1/2 与 NIP_G_1/2，属于 osltpl120 与 WT 的另一套实验。处理包括 QC、自定义 DoubletFinder 兼容函数、合并、Harmony、聚类、手工 cell_type 注释和同细胞类型的 LTP 对 WT 差异。它不要求你的 22 个图谱样本依次“流入”这里，也不能把你的样本重命名后当作真实突变体。[A15:221–319, 326–455, 495–523]

论文将这套 scRNA 处理报告为 Cell Ranger 8.0.0、Seurat 5.1.0、DoubletFinder 2.0.3，并以 Wilcoxon FindMarkers、adjusted P<0.05 与 |log2FC|≥0.5 定义差异。源码的部分聚类与阈值设置和 Methods 不完全一致。该 R 文件分析测序数据；突变体构建、表型和分子实验仍由论文 Methods 描述。

### A16 DensityScatter 绘图函数

该文件定义一个工具：从 Seurat metadata 取两列，用 MASS::kde2d 估计二维密度并用 ggplot2 绘图，可叠加分位数线。它返回图对象，不过滤细胞、不建立新的生物学结果，通常由 QC 脚本 source 调用，不是最后一道分析。[A16:1–77]

## 9 你如何直接使用作者 marker

你的注释来源已经有了：Supplementary_Table_2.xlsx 的 Supplementary Table 2 (used) 工作表。表中 organ、celltype、marker gene 和 reference 用于建立“器官内基因表达支持哪种细胞类型”的对应；不必重新运行 FindAllMarkers 发现这些基因。

作者先做自己的候选 marker 搜索，再结合已知 marker、解剖位置及原位杂交确认细胞类型。你复用的是作者汇总的 marker 和类型定义；需要把它们对应到自己重新生成的 cluster。表中 References 的 DOI 表示证据来源，this paper 表示本研究来源；不能仅凭这一列判定每个已发表 marker 都被本研究再次原位验证，须逐项对照图注和补充图。[P1 PDF 12 与 Extended Data Fig.2/8；S4]

U15 自动读取 used 表，按组织取基因，兼容 LOC_Os 与 LOC-Os 命名，绘制 DotPlot、按 sample 拆分的 FeaturePlot，以及候选 cluster UMAP。它选用已有 marker，不计算全基因差异筛选。U15 第一轮 resolution=0.5 只是看图起点。

例如作者表中 Crown root 的 Cortex marker 为 LOC_Os10g40520。若该基因在你的某些 Root 群中表达，并且与相关 marker、重复间一致性和群体结构相容，可把这些群标作 Cortex。同一种类型可对应多个 cluster；一个 marker 在多个群表达、检测不到，或与其他证据冲突时，保留 Unknown 或继续检查比强行给名更合适。实际群编号需要你的结果，文档不虚构编号。

U15 生成 cluster_annotations_res_*.csv，填写 celltype 后 U15B 按 cluster 匹配写入对象的 celltype 列，保存注释 RDS、细胞 metadata、样本×细胞类型数量表及 UMAP。原始作者 cluster 编号不能直接填给你的对象。后续组织/时期差异分析检验全基因表达，不应只检验这张 marker 表中的基因。

**两个样本映射仍须核实。** 当前 U15 对 SP 设置 NA，会跳过该组；对不带时期后缀的 Spikelet 暂按 SP8 取 marker。这是当前脚本中的映射假设，单凭名字不能确认，应依据 SRA metadata、样本描述和补充表核实。Root 与 Crown root 的组织对应也应以取材记录为依据，不能只依据缩写自动认定。

## 10 差异表达时如何保留生物学重复

merge、Harmony、WNN 和 pseudobulk 是不同层面的操作。merge 组合细胞；Harmony 对齐低维表示；WNN 合并两模态的邻居信息；pseudobulk 在一个原始样本内部、一个细胞类型内汇总基因 counts，以该样本为统计单位。前三者本身不决定检验的独立重复数。

作者 A11 展示的 FindMarkers 是细胞级比较，未在该调用中明确建模 Rep1/Rep2 的差异。你若要正式比较组织、时期或处理，建议在 celltype 注释后按 sample×celltype 汇总未 log 转换的 RNA counts，再用 edgeR 或 DESeq2 等样本级模型。这样可以把同一样本内细胞的相关性与样本间差异区分开。这是给你的统计建议，不是声称作者已经做了 pseudobulk。[S5；S6]

以共同存在的 Floret meristem 为例，若比较 SP3 与 SP4，且 Rep1/Rep2 确为独立生物学重复：

```text
Spikelet_s3_Rep1 的该类型全部细胞 → 一个 SP3 重复的 gene counts
Spikelet_s3_Rep2 的该类型全部细胞 → 另一个 SP3 重复的 gene counts
Spikelet_s4_Rep1 的该类型全部细胞 → 一个 SP4 重复的 gene counts
Spikelet_s4_Rep2 的该类型全部细胞 → 另一个 SP4 重复的 gene counts
```

得到每组 n=2，而不是把细胞数当成几千个独立重复。若这些只是同一份材料的技术重复，或两个时期取自配对材料，模型设计必须依据真实实验单位和配对关系调整；名字里的 Rep1 不能证明跨组配对。每组两个生物学重复可以开始分析，但统计能力有限，应同时检查各重复的表达方向与效应大小。

若某细胞类型只在一个组存在，不能把另一组“无该细胞类型”补成全零表达样本做同类型 DE；这首先是组成或检测问题。不同类型也不能只因 marker 名称相近就视为同一个比较单位。

原始路线与 CellBender 路线分别形成计数与细胞集合。比较处理效果时使用相同组织、类型定义与统计设计，并核对保留细胞的差别；两个预处理版本不是额外生物学重复。DE 输入选择 RNA counts，不能拿 ScaleData、Harmony 坐标、UMAP 或 integrated 校正表达直接代替基因计数。

## 11 你的两条实现路线

![原始输入与 CellBender 输入两条独立路线](rice_user_route.png)

图 2 左右两条路线是独立分析版本。当前 U14、U15、U15B 的路径只连接原始路线；图中右侧后续步骤表示应分别衔接的目标路径，本次技术文档没有新增或改写分析脚本。

### 两条路线的目录与对象

服务器根目录统一为 /public/home/liuzhongpeng/rice_singlecell_atlas。下面各结果路径均相对此目录。

**原始路线。** U13 original 读取 results/cellranger_arc/样本/outs/filtered_feature_bc_matrix，保存到 results/step13_QC_DoubletFinder。original 在这里指采用 Cell Ranger filtered counts，不是从未经 Cell Ranger 处理的 FASTQ 直接分析。

**CellBender 路线。** Step12_cellbender_cpu.slurm 从 cellranger_arc 的 raw H5 开始，在 results/cellbender_qc/样本/outs 保存 CellBender H5、报告、checkpoint 和 ptrepack 产物；U13 cellbender 读取后者，保存到 results/step13_CellBender_QC_DoubletFinder。

**当前 U14。** 读取原始路线的 all_samples_QC_DoubletFinder.rds，输出 results/step14_merge_replicates/all_tissues_resolution_candidates.rds。U15 从这里读取，输出 results/step15_author_markers；U15B 从相同目录读取人工标签表并写入 celltype。

若以后同时推进 CellBender 后续路线，需要把 U14 输入改为对应的 CellBender Step13 路径，并使用独立的 Step14 输出；U15 的输入/输出和 U15B 的工作目录也须同步区分。这些独立目标目录尚未在现有 U14/U15 中配置，不能因为两份 Step13 已有就认为下游也已自动分开。

### 当前主要对象与用途

- seob_list：每个样本一个已过滤 Seurat 对象；保持 22 个原始样本来源。
- all_samples_QC_DoubletFinder.rds：上述样本对象列表，承接 U14。
- alldata：U14 内按组织或时期命名的列表，预期 11 个对象。
- all_tissues_resolution_candidates.rds：已重新降维和扫描聚类的组织列表，尚未完成 celltype 注释。
- annotation_input_res_*.rds：U15 与指定 resolution 标签表相对应的对象。
- 组名_annotated_res_*.rds：U15B 写入 celltype 后的对象，是后续按 celltype 分析的主要入口。

两个 RDS 即使变量都叫 alldata，也可能是不同的数据结构；加载后应看 class、names、assay 和 metadata，而不能只看文件名。

## 12 你的 Step13 小步骤分别在做什么

U13 的两版分析主体一致，主要区别是输入路径、读取函数和结果目录。每一步一个 future_lapply，某一步完成后再进入下一步；普通 R 错误会附上步骤和样本名。

| 子步骤 | 核心操作 | 得到什么或为什么执行 |
| --- | --- | --- |
| 13.1 | Read10X 或 Read10X_h5 创建对象 | Gene Expression counts 与样本身份；保存基因名转换关系 |
| 13.2 | 基因数范围与 MAD 过滤 | QC 后的细胞及过滤前后图 |
| 13.3 | Normalize HVG Scale PCA | 为参数扫描及双胞检测准备表达空间 |
| 13.4 | 临时 resolution 0.5 聚类 | 给 modelHomotypic 提供初始细胞群 |
| 13.5 | paramSweep summarizeSweep find.pK | 每样本 pK 候选值及 BCmetric 图和表 |
| 13.6 | 双胞率表与同型比例校正 | 每样本 nExp 和 nExp.adj |
| 13.7 | 第一次 DoubletFinder | 生成该样本的 pANN 与初步分类 |
| 13.8 | 复用同样本 pANN 调整分类 | 最终 doublet 列 单样本和全部样本计数表 |
| 13.9 | subset Singlet | 真正删除 Doublet |
| 13.10 | 重新 RNA 分析 | 清理细胞后的 PCA UMAP 和邻居图 |
| 13.11 | resolution 0.1 到 1.9 扫描 | 多套候选聚类列 |
| 13.12 | clustree | 聚类随分辨率变化的图 |
| 13.13 | 查看候选 UMAP | 查看但不自动决定最终 resolution |
| 13.14 | saveRDS | 单样本 RDS 总列表 参数和双胞汇总 |

13.8 的计数表在删双胞前生成；13.9 以后的对象只有 Singlet，不能再从最终对象直接数出已经删掉的 Doublet。应读取 all_samples_doublet_summary.csv。

“去双胞后再次 Normalize、合并后再次 Normalize”不等于多次对已经 log 的数再取 log：这些 Seurat 调用从 counts 重新产生 data。标准化不会把每个样本的身份删除，聚类重做也不会自动确定细胞类型。

## 13 你的 Step14 和 Step15 如何接续

U14.1 加载样本列表；14.2 只去末尾 _Rep1/_Rep2 分组，检查对象仅含 Singlet，保存 sample、analysis_group、sample_cluster 和 barcode_original；14.3 按组 merge 并生成 barcode 对照；14.4 重算 Normalize/HVG/Scale/PCA；14.5 建邻居和 RNA UMAP；14.6 扫描分辨率；14.7 输出重复分布、elbow、clustree 和候选 UMAP；14.8 保存组织对象与总列表；14.9 仅查看一个组。

Spikelet_s3、Spikelet_s4 和 Spikelet_s6 保持为不同组；这里不把不同发育时期混成一个注释对象。sample_cluster 保存单样本最后的聚类结果，跨样本的相同数字没有共同细胞类型含义。

8 器官总体图谱与穗的多个发育时期有分析范围重叠。你的 22 个样本形成 11 个组织或时期分组，并不等于论文有 11 个互不重叠的器官。不能把论文各子分析的细胞总数相加，也不能将论文细胞数当作你应该得到的结果。

U15.1 读取 Step14 对象与作者 used marker 表；15.2 为每组确定 marker 来源和待看 resolution；15.3 绘图并记录基因匹配；15.4 输出待填写的 cluster→celltype 表及相应对象。U15B 检查每个 cluster 都有标签且无重复，把标签写回 celltype，然后保存。当前 SP 被跳过，后续需先核实来源。

因此你近期实际需要的是：已有 U13 输出 → U14 合并与候选聚类 → U15 作者 marker 图 → 填写类型对应 → U15B 注释对象 → 按样本与类型设计差异分析。最后的 pseudobulk 分析尚未在当前这些脚本中实现。

### 软件环境和并行如何理解

SLURM 负责服务器资源调度；CellBender 的 --cpu-threads 控制 CPU 模式的 PyTorch 线程；R 的 future multisession 启动独立 R 进程按样本或组工作。WORKERS=11 表示并行处理 11 个任务的进程上限，不表示每个样本 11 线程。BLAS/OpenMP 限为 1 用来减少 R 步骤的嵌套并行。

当前 CellBender 数组为 0-21%2，每任务申请 32 CPU、220 GB；CPU_THREADS=32 传给 --cpu-threads。%2 控制最多两个样本同时运行；--estimator-multiple-cpu 主要针对最终 MCKP count estimator 的并行。这是资源申请与运行配置，不保证所有阶段都占满核心，也不是总进程数的硬性监控上限。

future.globals.maxSize=400 GB 是 R 导出对象允许的大小，不是申请或预分配了 400 GB 内存；DoubletFinder 内存估算也只是并发规划用的近似值。计算性能问题与生物学质量问题应分开判断。[U12；U13:49–67, 301–309；S1]

## 14 论文与公开代码不一致的地方

以下问题影响复现方式，但本次文档没有修改作者源文件。

- **CellBender 输入衔接。** A01 生成去背景 H5；A02 读取 Cell Ranger filtered 目录。你的两条 U13 路线已将二者明确区分。
- **QC 标准。** 论文至少 500 genes 与 1000 UMI，A02 探索 200–8000 genes 与多个 UMI cutoff，你的 U13 为 200–8000 与 MAD。三者不可写成相同标准。
- **DoubletFinder 同型修正。** A02 写 1−homotypic.prop/100，但 modelHomotypic 给出比例时不应再次除以 100；且 A02 没有在该函数前显式初始聚类。你的 U13 使用临时聚类与 1−homotypic。旧代码 reuse.pANN=FALSE 与新接口 NULL 也需按安装版本理解，不能跨版本机械替换。[S2]
- **合并路径与样本表。** A02 保存路径含 UMI 子目录，A03 的 load 未完整对应；A03 引用 SP/ST，但开头样本列表没有其全部重复。
- **多模态入口。** A04 需要 aggr 的矩阵和 fragments，但 A01 未提供 aggr 命令；allmerge.list、cluster_name、cellnames 及其 barcode 映射存在外部前置依赖。
- **Harmony 输出。** A05 使用 tissue 校正，依赖已有标签与若干未定义变量；末尾未明确保存更新后的 obj，A06 又读 rice.sub.Rdata。不能假定自动接上最终 Harmony 对象。
- **软件版本。** 论文与 00.R_requirements.txt 中 Seurat、Signac、Harmony 版本不一致，作者 15 还包含 Seurat5 layers 及自定义 DoubletFinder。仓库不是一个完全锁定的环境，应记录各分析真实 sessionInfo。
- **下游模型参数。** A12 soft_power=8 而论文为 9；A09 包含 --no_pruning；A13 的轨迹根未显式给出。它们都是复现时需要记录的选择。
- **参考资源与保存。** 多处使用作者绝对路径、enrichment.R、提前准备的 counts/标签/模型；某些图表只在内存产生。不能仅凭对象同名或脚本无语法错误认定可以在你的目录直接运行。

本地作者代码快照的 Git commit 为 7a679748c845c16e5304777f215c1861595702aa；本文行号以这次查看的本地文件为准。你的改写脚本单独列在来源中。

## 15 论文还有哪些分析没有完整体现在这十六个文件里

**细胞身份验证。** 论文采用解剖学、已知 marker 和候选 marker 的 RNA 原位杂交验证。用于命名的生物学证据不是某个 Seurat 函数自动生成的。重新注释你的数据可以复用已有 marker，但数据分群与组织映射仍需核对。

**跨模态标签预测评估。** 论文把 RNA 与 ATAC 当成分开的数据，用 GeneActivity、FindTransferAnchors、TransferData 预测对应标签，再与实际配对多组学注释比较。这是检验计算匹配准确性的专题，不是使用 Supplementary Table 2 画图的必需步骤。[P1 PDF 12]

**穗分化轨迹。** 论文除 Monocle3 外还使用 Slingshot，围绕花分生组织到不同花器官的分支分析动态基因。当前仓库 A13 不等于全部穗轨迹复现脚本。[P1 PDF 13]

**性状关联。** 论文结合既有 GWAS 关联基因、Seurat AverageExpression 和 ArchR gene score 计算细胞类型与农艺性状的关联，再做可视化。这个证据层面是关联，不表示某一个细胞类型已经被实验确认决定性状。[P1 PDF 13]

**RSCA 分类工具。** 作者另有水稻根细胞自动分类代码，和这份多组学分析代码是两个发布条目。它可能用于根参考注释，但不应自动推广为所有器官和穗时期的通用分类器。[P1 PDF 14, 29；P3]

**基因功能实验。** RSR1、F3H、LTPL120 的候选筛选与模型结果后面，还有突变体、表型、生化或分子验证。A10 的计算机敲除不是实际基因编辑；A15 只处理真实 LTPL120 实验的测序数据。bulk RNA-seq 的 HISAT2、StringTie、DESeq 分析也不能直接当作图谱 scRNA 主线。[P1 PDF 10–13]

## 16 软件版本 来源与文件索引

以下版本是论文声称使用的版本，用于识别方法来源，不是要求你把当前环境全部降级：Cell Ranger ARC 2.0.2，CellBender 0.3.2，Seurat 5.1.0，DoubletFinder 2.0.3，Signac 0.2.5，Harmony 0.1.0，pySCENIC 0.12.1，Monocle3 1.3.7，CytoTRACE 0.1.0，hdWGCNA 0.2.24，Slingshot 2.0.0，OrthoFinder 2.5.4，ArchR 1.0.2，Cytoscape 3.9.1。A11 又使用 Monocle 的 DDRTree 老接口。版本间兼容性以实际依赖和运行记录为准；论文的个别函数描述也不能直接当成可执行参数位置。[P1 PDF 11–13]

### 论文与方法来源

- P1 Wang et al. A single-cell multi-omics atlas of rice. Nature 644, 722–732 (2025). [官方文章与补充材料](https://www.nature.com/articles/s41586-025-09251-0)。本文 Methods 页码按本地 PDF 的 1 起始物理页计算；正文第 1 页与 Extended Data Fig.1/8 描述总体图谱和重复情况。
- P2 [作者多组学代码发布](https://doi.org/10.5281/zenodo.15501781)；[GitHub 仓库](https://github.com/dongwei-2023/Single_cell_multiomics_in_rice)。A01–A16 对应下面的本地文件。
- P3 [作者 RSCA 根细胞分类工具发布](https://doi.org/10.5281/zenodo.15501779)。与 P2 是独立代码条目。
- S1 [CellBender 官方参数文档](https://cellbender.readthedocs.io/en/latest/reference/index.html)。输入必须包含空液滴；解释 feature 排除、FPR 和 CPU 参数。
- S2 [DoubletFinder 官方说明和示例](https://github.com/chris-mcginnis-ucsf/DoubletFinder)。解释 pN、pK、pANN、nExp 与同型校正。
- S3 [Seurat WNN 官方教程](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis)。解释两模态邻居联合。
- S4 作者 Supplementary Table 2 的 used 工作表，本地文件为 Supplementary_Table_2.xlsx；服务器在 table/2024-03-04957E-s3 下。
- S5 [Seurat 差异表达官方教程](https://satijalab.org/seurat/articles/de_vignette)。包括单细胞检验与 sample×celltype pseudobulk 的区分。
- S6 Squair et al. [Confronting false discoveries in single-cell differential expression](https://www.nature.com/articles/s41467-021-25960-2). Nature Communications 12, 5692 (2021)。支持考虑生物学重复的差异分析。

### 作者源码索引

下面文件均位于本地 Single_cell_multiomics_in_rice 项目目录。Axx 是本文用于引用的编号。

- A01 01.CellRanger_ARC_analyze_Multiomics_data.sh
- A02 02.QC_removes_doublet_cells_and_determines_resolution.R
- A03 03.Merging_duplicate_samples_within_the_same_tissue.R
- A04 04.Integration_based_on_ATAC_and_RNA_data.R
- A05 05.Integration_of_single-cell_data_with_Harmony.R
- A06 06.Correlation_analysis_of_RNA_and_ATAC.R
- A07 07.Analyzing_the_TF_and_motif_by_Signac.R
- A08 08.Create_the_ranking_and_score_database.sh
- A09 09.Construction_gene_regulatory_networks_with_PySCENIC.sh
- A10 10.RSR1_gene_KO_simulation_with_rice_root.ipynb
- A11 11.Comparison_of_the_differences_between_Leaf_and_Flag.R
- A12 12.Perform_gene_co-expression_network_analysis_with_hdWGCNA.R
- A13 13.Trajactory_analysis_of_Epidermis_and_Vascular_with_Monocle3.R
- A14 14.Comparative_analysis_of_cross-species_integration.R
- A15 15.Analyzing_scRNA_of_LTPL120.R
- A16 16.Plot_funciton_for_DensityScatter.R

### 你的实现索引

- U12 Step12_cellbender_cpu.slurm：按样本运行 CellBender 并输出 Seurat H5。
- U13 original Step13_QC_DoubletFinder_original.R：Cell Ranger filtered counts 路线。
- U13 cellbender Step13_QC_DoubletFinder_cellbender.R：CellBender corrected counts 路线。
- U14 Step14_Merge_replicates_by_tissue_parallel.R：合并同组织或时期的重复并重算 RNA 聚类。
- U15 Step15_Author_marker_plots.R：读作者 marker、绘图、生成待填写标签表。
- U15B Step15B_Apply_celltype_labels.R：写入 celltype 并保存注释结果。

本文是技术路线和代码证据的说明文档，没有执行服务器分析，没有给你的细胞虚构标签，也没有将未提供的实验或脚本步骤标作已完成。当前最直接的下一步是检查原始路线 Step13 保存对象，按 U14→U15→U15B 得到带 sample 和 celltype 的注释对象，再明确要比较的时期或组织及真实重复设计。

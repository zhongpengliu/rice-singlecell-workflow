> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# 分支 C：从已有 RNA 注释到水稻染色质调控分析

本套脚本接在 Step15 后面。输入是你已经注释好的 `annotated_list.rds`，以及各样本 Cell Ranger ARC 的 ATAC fragments。输出仍采用列表，方便像 Step15 一样通过 `multiome_list[[sample]]` 提取对象。

默认分析 Root、Culm、Leaf、Flag_Leaf、SAM、Tiller_Bud、SP、Spikelet，共8组、16个生物学重复样本。SP对应Panicle SP8，Spikelet对应Seed。要分析全部11组，可在Step20的`organs`中加入`Spikelet_s3`、`Spikelet_s4`、`Spikelet_s6`。

## 一、三个脚本的用途和运行顺序

1. `Step20_ATAC_QC_WNN_8_organs.R`：统一peak坐标；逐器官量化ATAC counts；对应RNA细胞注释；检查ATAC质量；分别建立RNA、ATAC和WNN空间。这里仍是8个独立器官对象。
2. `Step21_ATAC_author_motifs.R`：逐器官寻找细胞类型特征开放区域；匹配作者motif；用GC匹配的背景做富集；用chromVAR计算每细胞motif可及性偏差。
3. `Step22_Global_WNN_and_peak_gene.R`：把8组对象放进一个全局WNN空间绘制联合图谱；再手动选一个器官、若干基因做peak–gene关联与CoveragePlot。

脚本按“步骤的小循环”编写，不把读取、QC、降维和motif分析塞进一个大循环。每个循环都会打印步骤和器官/样本名称。

## 二、服务器上需要的输入

根目录参数为：`/public/home/liuzhongpeng/rice_singlecell_atlas`。

- RNA注释：`results/step15_manual_annotation/annotated_list.rds`。
- 每样本ATAC：`results/cellranger_arc/样本名/outs/atac_fragments.tsv.gz`，旁边须有`.tbi`索引。
- 每样本peaks：同一`outs/atac_peaks.bed`。
- 每样本QC：同一`outs/per_barcode_metrics.csv`。
- 参考：ARC `--reference`目录中的`fasta/genome.fa`和`genes/genes.gtf`或`.gtf.gz`。
- 作者motif：`rice.motif.pfmList2.Rds`。此文件已在本地仓库`data/`中，包含269个motif；服务器脚本默认寻找`author_code/data/rice.motif.pfmList2.Rds`。

上传三个脚本和motif文件，保留已有Step13–15输入。若服务器的motif文件不在上述位置，修改Step21的`MOTIF_FILE`即可。

Step20的`REF_DIR <- ""`会在`ROOT/reference`下自动寻找唯一的`fasta/genome.fa`。若找到零个或多个参考，填写你实际用于`cellranger-arc count --reference`的完整目录。不要用与ARC组装不同的FASTA/GTF，也不要自行给染色体添加`chr`前缀。

## 三、第一次运行前需要理解的参数

Step20默认`MIN_ATAC_COUNTS <- 1L`，只排除没有共同peak信号的细胞；`MIN_TSS <- NA_real_`和`MAX_NUCLEOSOME <- NA_real_`表示先查看质量分布，暂不按这两项筛选。这是一套可衔接的初始设置，**不能称为已经完成严格ATAC QC，也不代表论文的最终阈值**。

先查看各器官的`ATAC_QC.pdf`，根据自己的水稻数据选择阈值，再从Step20.4重跑。无需重算统一peak计数：

```r
multiome_list <- readRDS(file.path(OUT_DIR, "multiome_list_before_qc.rds"))
```

修改阈值后运行Step20.4–20.6，再运行Step21/22。修改细胞注释或共同peak集合时，需要从Step20相应前置步骤重算，不能直接使用旧检查点。

`WORKERS <- 4L`控制Signac `FeatureMatrix`内部的并行量化任务；外层器官循环顺序运行。并非声明64核就会让每个函数使用64线程。Step21的chromVAR使用4个Linux并行进程。其他步骤不额外创建大量并行Seurat对象，减少大对象复制。

## 四、R环境和新版软件接口

需要Seurat v5、Signac、Matrix、GenomicRanges、rtracklayer、Rsamtools、ggplot2、patchwork、future、TFBSTools、motifmatchr、BiocParallel、SummarizedExperiment和chromVAR。Step22启用Harmony时还需harmony。

在你运行这些脚本的同一R环境安装缺少的包，示例：

```r
install.packages(c("Seurat", "Signac", "ggplot2", "patchwork", "future", "harmony"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "GenomicRanges", "rtracklayer", "Rsamtools", "TFBSTools",
  "motifmatchr", "BiocParallel", "SummarizedExperiment", "chromVAR"
))
```

Signac 1.17移除了`RunChromVAR()`。Step21直接调用chromVAR包完成GC偏差、背景区域和deviation计算，不需要降级Signac。当前Bioconductor发行页提供chromVAR；安装时由BiocManager选择与你的R版本匹配的版本。[Signac更新记录](https://stuartlab.org/signac/news/index.html)、[chromVAR发行页](https://bioconductor.org/packages/release/bioc/html/chromVAR.html)

Step20沿用作者的`NucleosomeSignal()`和`TSSEnrichment()`定义。新版Signac仍保留但已弃用这两个函数，可能显示弃用提示，脚本不隐藏它们。新`ATACqc()`依赖额外工具fragtk，TSS计分窗口也发生变化；目前默认只从protein-coding注释生成TSS，因此不能直接替换未知biotype的水稻GTF。这里使用`GetTSSPositions(..., biotypes=NULL)`明确提供TSS，避免将未知基因类型假称为protein-coding。[新版ATACqc](https://stuartlab.org/signac/reference/atacqc)

## 五、运行

在服务器激活你安装这些R包的环境后，从脚本所在目录依次执行：

```bash
Rscript Step20_ATAC_QC_WNN_8_organs.R
Rscript Step21_ATAC_author_motifs.R
Rscript Step22_Global_WNN_and_peak_gene.R
```

Step22.3默认用Culm的`LOC-Os01g41160`作示例。修改`sample`和`TARGET_GENES`，即可分析自己选定的器官及hdWGCNA核心基因。100kb关联窗口、20细胞最低组大小等都是明确列出的探索设置，没有声称是水稻通用最佳参数。

## 六、结果保存在哪里，下一步读取哪个对象

- `results/step20_atac_qc_wnn/multiome_list.rds`：RNA+ATAC、原注释、每器官RNA/ATAC/WNN空间；也是Step21输入。
- 同目录`common_peaks.rds/.bed`：已量化的共同peak集合。
- 同目录各器官`ATAC_QC.pdf`、`RNA_ATAC_WNN.pdf`、`LSI_depth_correlation.pdf`及细胞metadata。
- `results/step21_atac_motifs/multiome_list.rds`：附加motif，运行chromVAR后还含`chromvar` assay；用于调控分析下游。
- Step21各器官目录：细胞类型特征peak表、motif富集表/图、chromVAR按类型平均z分数表/图。
- `results/step22_joint_atlas_peak_gene/eight_organs_multiome.rds`：一个合并8组的联合图谱对象。
- Step22的选定器官目录：`peak_gene_links.csv`、coverage PDF和含links的单器官对象。

例如：

```r
multiome_list <- readRDS(file.path(ROOT, "results/step21_atac_motifs/multiome_list.rds"))
samples <- names(multiome_list)
sample <- samples[1]
seob <- multiome_list[[sample]]
Assays(seob)                 # RNA、ATAC、chromvar（若已运行）
table(seob$sample, seob$cell_type)
```

## 七、与作者代码相同的思想，以及本次调整

作者04使用已经aggr的输入。本脚本从你现有的单样本ARC结果统一peak，再从fragments重新计数。条形码依据你Step14的`完整样本名_原始barcode`还原，保留`-1`，不照抄作者aggr的后缀改名规则。[Signac统一peaks教程](https://stuartlab.org/signac/articles/merging)、[fragment条形码对应](https://stuartlab.org/signac/reference/createfragmentobject)

RNA继续使用NormalizeData、HVG、ScaleData、PCA；ATAC使用TF-IDF、LSI；WNN综合两种坐标。原cell_type和RNA seurat_clusters保留，WNN展示不再次调用FindClusters。

作者05按`tissue`运行Harmony。Step22默认关闭Harmony，保留器官相关变化；若目的是复现作者的校正展示，可设`HARMONY_GROUP <- "tissue"`。这会调整器官相关变异，不能仅称为去除Rep1/Rep2技术批次。改变Harmony只影响低维展示；原始counts保持用于表达/可及性分析。

作者07采用LR与`nCount_ATAC`识别细胞群特征peaks，再做GC匹配motif富集和chromVAR。本脚本沿用该逻辑，但排除Low_类型作为确定注释的比较组，使用校正P值筛选motif查询peaks，显著peaks不足10个时记录并跳过富集。Low_细胞仍保留在联合对象内，并非删除它们。

**Step21是细胞类型特征分析，不是保留重复作为实验单位的条件差异分析。**如研究Leaf/Flag的同一类型或SP3–SP8的时期变化，应另外按`sample×cell_type`聚合ATAC counts，用DESeq2/edgeR作重复层面比较，不能把每个细胞当作独立生物学重复。

chromVAR在每器官单独计算，因此不同器官内的z分数受各自背景影响；本脚本不将它们直接作为跨器官统一尺度作正式比较。跨器官motif活性比较需在共同对象、共同背景下重新计算并考虑重复和细胞组成。

LinkPeaks/coverage提供相关性和位置证据，不单独证明TF直接结合或调控方向，也不等于已经构建可供CellOracle使用的完整定向GRN。已有作者motif名称中的TF基因ID可辅助筛选候选，但需要检查ID与RNA表达是否一致。

本地完成代码语法与接口核对；本电脑缺少Seurat/Signac等运行包，也未访问Linux服务器，因此没有声称实际数据已经运行通过。

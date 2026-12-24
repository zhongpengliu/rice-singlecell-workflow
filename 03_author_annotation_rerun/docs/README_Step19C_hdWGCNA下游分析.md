# Step 19C：hdWGCNA 下游分析（分模块版）

Step 19C 不重新构建共表达网络。它读取 Step 19 已经计算好的模块、MEs、hMEs 和 kME，继续回答四类问题：模块与器官或数值性状有什么关系、模块包含哪些功能、作者 marker 落在哪些模块、哪些器官的模块分数较高。

为了便于学习和排错，原来的一份长脚本已经拆开。总入口仍然是：

```text
rice_analysis_2026/author_obj_pipeline/scripts/Step19C_hdWGCNA_downstream_analysis.R
```

原来的单文件版本仅作为历史备份保存在：

```text
rice_analysis_2026/author_obj_pipeline/archived_copies/Step19C_hdWGCNA_downstream_analysis_monolithic.R
rice_analysis_2026/author_obj_pipeline/archived_copies/Step19C_02_Module_enrichment_combined.R
```

请不要同时运行备份版和分模块版。

## 一、七个小模块分别做什么

所有小模块都位于：

```text
rice_analysis_2026/author_obj_pipeline/scripts/step19c_modules/
```

1. `Step19C_00_Prepare_inputs.R`

   只读取和检查输入，不做统计检验。它建立后续脚本共用的 `alldata`、`metadata`、`MEs`、`hMEs`、`modules_MEs`、`modules_hMEs`、`sample_MEs`、`sample_hMEs` 和 `marker_table`。

2. `Step19C_01_Module_trait.R`

   以 16 个 Rep 样本为统计单位，计算模块与组织 0/1 变量或外部数值性状的 Pearson 相关。MEs 是主结果，hMEs 是敏感性结果。

3. `Step19C_02_Marker_module.R`

   把作者 marker 映射到 MEs 和 hMEs 两套模块归属，报告 marker 是否进入网络、属于哪个模块及 assigned kME；同时用 Fisher 精确检验检查 marker 集与模块的重叠。

4. `Step19C_03_GO_Slim_enrichment.R`

   对 MEs 和 hMEs 两套模块分别做 GO Slim 富集。全部建网基因（包括 grey）作为背景，grey 本身不作为待解释模块。

5. `Step19C_04_KEGG_enrichment.R`

   将 MSU GID 映射到 RAP ID，再对两套模块分别做水稻 KEGG 富集。该步骤需要访问 KEGG；不能联网时可以单独跳过。

   若服务器不能访问 KEGG，把 `Step19C_00_Prepare_inputs.R` 中的 `RUN_KEGG <- TRUE` 改成 `RUN_KEGG <- FALSE`。程序仍会输出 ID 映射与覆盖率，但不会发起在线富集查询。

6. `Step19C_05_Sample_DME.R`

   用 limma 做样本级 DME，是器官差异模块的主分析。统计单位为 16 个 Rep 样本；比较为“当前器官均值减去其余 7 个器官的等权均值”。

7. `Step19C_06_Cell_DME.R`

   用 hdWGCNA `FindAllDMEs()` 做细胞级 DME。它把细胞当作独立观测，不建模 Rep1/Rep2，因此只作为探索结果，并且可以关闭。

## 二、最简单的运行方法

在服务器终端运行总入口，它会按正确顺序运行全部模块：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step19C_hdWGCNA_downstream_analysis.R
```

全部输出保存在：

```text
results/analysis_2026/step19_hdwgcna_author_arc_raw/downstream_step19C/
```

## 三、在 RStudio 中一个模块一个模块地学习

先运行公共准备模块一次：

```r
rm(list = ls())

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

MODULE_DIR <- file.path(
  ROOT,
  "rice_analysis_2026/author_obj_pipeline/scripts/step19c_modules"
)

source(file.path(MODULE_DIR, "Step19C_00_Prepare_inputs.R"))
```

然后只运行当前想看的分析。例如只运行样本级 DME：

```r
source(file.path(MODULE_DIR, "Step19C_05_Sample_DME.R"))
```

只运行 marker 与模块对应：

```r
source(file.path(MODULE_DIR, "Step19C_02_Marker_module.R"))
```

除了 `00` 必须先运行以外，`01` 到 `06` 相互独立。也就是说，想做样本级 DME 时，不必先等待 GO、KEGG 或 marker 分析完成。

## 四、MEs 和 hMEs 为什么都输出

Step 19 中的 hMEs 使用 `tissue` 对模块特征值做了 Harmony 校正。组织本身正是当前希望比较的生物学变量，因此校正可能削弱真实器官差异。Step 19C 采用以下解释顺序：

- MEs：未经组织 Harmony 校正，作为组织关联和组织 DME 的主结果。
- hMEs：作为敏感性结果，用来观察校正后还剩下多少信号。
- 模块富集和 marker 映射：两套都输出，因为 Step 19 分别计算 kME 并允许基因重新分配模块。

MEs 与 hMEs 的数值尺度和生物学含义并不完全相同，不应直接比较两者效应量谁更大。

## 五、主要输入文件

```text
results/analysis_2026/step19_hdwgcna_author_arc_raw/eight_organs_hdwgcna.rds
results/analysis_2026/step19_hdwgcna_author_arc_raw/expression_matrices/module_eigengenes_MEs_cells_by_modules.rds
results/analysis_2026/step19_hdwgcna_author_arc_raw/expression_matrices/module_eigengenes_hMEs_cells_by_modules.rds
results/analysis_2026/step19_hdwgcna_author_arc_raw/tables/dual_kME_results_MEs_and_hMEs.rds
results/step15_author_markers/author_markers.rds
```

可选的外部性状文件为：

```text
metadata/step19c_sample_traits.csv
```

第一列必须是 `sample`，其余待分析性状必须是数值列。每行对应一个 Rep 样本。文件不存在时，程序仍会分析八个器官的 0/1 指示变量，并自动生成可填写的 `sample_traits_template.csv`。

不要把 Culm、Leaf、Root 等器官编码为 1、2、3 后直接计算相关。器官之间没有这种从小到大的数值顺序。

## 六、输出目录怎么读

`01_module_trait/` 保存模块与器官或数值性状的相关结果。

`02_marker/` 保存作者 marker 与模块的逐基因对应关系及 marker 集富集。

`03_GO_Slim/` 保存 GO Slim 富集、GID 与 GO 对应关系和注释覆盖率。

`04_KEGG/` 保存 KEGG 富集、MSU 与 RAP ID 对应关系和映射覆盖率。

`05_sample_DME/` 保存以 Rep 样本为统计单位的 DME 主结果。

`06_cell_DME/` 保存可选的细胞级探索 DME。

分析模块 `01` 到 `06` 会分别保存自己的 RDS；准备模块 `00` 保存样本均值表和性状模板。全部模块运行完成后，总入口还会生成：

```text
step19C_downstream_results.rds
sessionInfo.txt
```

## 七、四类结果应怎样解释

### 模块与表型关联

脚本先在每个 Rep 样本内对细胞的模块值取平均，得到“16 个样本 × 模块”的矩阵，再与性状相关。统计单位是 Rep 样本，不是数万个细胞。每个器官只有两个重复，因此要同时查看相关系数、两个重复的一致性和校正后的 P 值。

### GO Slim 与 KEGG

GO 路线为 `LOC-Os → LOC_Os（GID）→ GO Slim`。KEGG 路线为 `LOC-Os → LOC_Os（GID）→ RAP ID → dosa`。当前 `org.Osativa.eg.db` 的 GO 内容为 GO Slim，因此论文和图题中应写“GO Slim 富集”。

富集背景使用进入 hdWGCNA 网络的全部基因，包括 grey；grey 只充当背景，不作为需要解释的模块。

`clusterProfiler` 的 BH 校正在每个模块自己的富集条目内完成，没有再把所有模块的条目合并做一次全局校正。

### 作者 marker 与模块

逐基因映射表比富集 P 值更直接。作者表中许多细胞类型只有一个 marker，单个 marker 集的 Fisher 检验统计能力很弱，只适合辅助定位模块，不能单独证明模块代表某种细胞类型。

### 样本级 DME

`ME_difference > 0` 表示当前器官的平均模块分数高于其余七个器官的等权平均。它是模块特征值的差，不是基因表达的 log fold change，也不表示模块连接更强。

当前模型把 16 个 Rep 样本视为独立样本。如果不同器官的 Rep1/Rep2 实际来自相同植株或配对批次，则需要另建配对或 block 模型；不能仅凭样本名推断配对关系。

每个器官只有两个重复，而且当前只有少量非 grey 模块可供 limma 借用信息，因此显著性检验的能力有限。解释时优先查看 `ME_difference` 和两个重复是否一致，再参考 FDR。

### 细胞级 DME

`FindAllDMEs()` 比较“当前组细胞 vs 其余全部细胞”，把每个细胞当作独立观测，因此存在伪重复。它还会在内部处理模块值后再调用 Seurat 差异检验，所以 `avg_log2FC` 不是样本级 limma 中的 `ME_difference`。细胞级结果仅用于探索图形和候选模块。

## 八、需要的软件

需要 Seurat、hdWGCNA、WGCNA、limma、ggplot2、clusterProfiler、AnnotationDbi，以及同时包含 `GID` 和 `RAP` 键的 `org.Osativa.eg.db`。

若服务器缺少下游包：

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "limma",
  "clusterProfiler",
  "AnnotationDbi"
))

install.packages(
  "https://github.com/xuzhougeng/org.Osativa.eg.db/releases/download/v0.01/org.Osativa.eg.db.tar.gz",
  repos = NULL,
  type = "source"
)
```

安装后检查数据库键：

```r
library(org.Osativa.eg.db)
all(c("GID", "RAP") %in% AnnotationDbi::keytypes(org.Osativa.eg.db))
```

结果应为 `TRUE`。

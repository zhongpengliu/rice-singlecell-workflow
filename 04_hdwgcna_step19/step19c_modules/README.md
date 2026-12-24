# Step 19C 分模块脚本

先运行 `Step19C_00_Prepare_inputs.R`。它只读取和检查数据，并建立后续脚本共用的对象。

其余脚本可以按需要单独运行：

1. `Step19C_01_Module_trait.R`：模块与器官或数值性状相关。
2. `Step19C_02_Marker_module.R`：作者 marker 对应哪个模块。
3. `Step19C_03_GO_Slim_enrichment.R`：模块 GO Slim 富集。
4. `Step19C_04_KEGG_enrichment.R`：模块 KEGG 富集。
5. `Step19C_05_Sample_DME.R`：以 Rep 样本为单位的正式 DME。
6. `Step19C_06_Cell_DME.R`：把细胞当观测的可选探索 DME。

在 RStudio 中只运行某一项的示例：

```r
rm(list = ls())

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
MODULE_DIR <- file.path(
  ROOT,
  "rice_analysis_2026/author_obj_pipeline/scripts/step19c_modules"
)

# 公共准备只需运行一次。
source(file.path(MODULE_DIR, "Step19C_00_Prepare_inputs.R"))

# 下面只保留当前想运行的一行。
source(file.path(MODULE_DIR, "Step19C_01_Module_trait.R"))
# source(file.path(MODULE_DIR, "Step19C_02_Marker_module.R"))
# source(file.path(MODULE_DIR, "Step19C_03_GO_Slim_enrichment.R"))
# source(file.path(MODULE_DIR, "Step19C_04_KEGG_enrichment.R"))
# source(file.path(MODULE_DIR, "Step19C_05_Sample_DME.R"))
# source(file.path(MODULE_DIR, "Step19C_06_Cell_DME.R"))
```

若要全部运行，直接运行上一级目录中的 `Step19C_hdWGCNA_downstream_analysis.R`。

完整的输入、统计含义和输出说明见：

```text
rice_analysis_2026/author_obj_pipeline/docs/README_Step19C_hdWGCNA下游分析.md
```

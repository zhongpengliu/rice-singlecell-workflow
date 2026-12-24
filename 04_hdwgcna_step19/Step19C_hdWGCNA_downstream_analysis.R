# ============================================================
# Step 19C：运行全部hdWGCNA下游分析
#
# 这是总入口，只负责按顺序运行7个小文件。
# 每个小文件只完成一种任务，便于逐步阅读和调试。
# ============================================================

rm(list = ls())

# 项目根目录。服务器路径不变时无需修改。
ROOT <- Sys.getenv(
  "RICE_ATLAS_ROOT",
  unset = "/public/home/liuzhongpeng/rice_singlecell_atlas"
)

# 七个分析文件所在目录。
MODULE_DIR <- file.path(
  ROOT,
  "rice_analysis_2026/author_obj_pipeline/scripts/step19c_modules"
)

module_files <- file.path(
  MODULE_DIR,
  c(
    "Step19C_00_Prepare_inputs.R",
    "Step19C_01_Module_trait.R",
    "Step19C_02_Marker_module.R",
    "Step19C_03_GO_Slim_enrichment.R",
    "Step19C_04_KEGG_enrichment.R",
    "Step19C_05_Sample_DME.R",
    "Step19C_06_Cell_DME.R"
  )
)

if (any(!file.exists(module_files))) {
  stop(
    "缺少Step19C模块文件：",
    paste(module_files[!file.exists(module_files)], collapse = ", ")
  )
}

# ------------------------------------------------------------
# 按顺序运行
# ------------------------------------------------------------

source(module_files[1]) # 读取Step19结果并准备公共数据。
source(module_files[2]) # 模块 × 表型关联。
source(module_files[3]) # 作者marker与模块对应。
source(module_files[4]) # GO Slim富集。
source(module_files[5]) # KEGG富集。
source(module_files[6]) # Rep样本层面的DME主分析。
source(module_files[7]) # 可选的细胞层面DME探索分析。

# ------------------------------------------------------------
# 组合GO与KEGG结果
#
# GO和KEGG已经拆成两个脚本。这里把它们重新组合成原来熟悉的结构：
# enrichment_results$MEs$GO
# enrichment_results$MEs$KEGG
# enrichment_results$hMEs$GO
# enrichment_results$hMEs$KEGG
# ------------------------------------------------------------

summary_MEs <- merge(
  go_results$MEs$summary,
  kegg_results$MEs$summary,
  by = c("branch", "network_genes", "GID_recognized"),
  all = TRUE,
  sort = FALSE
)

summary_hMEs <- merge(
  go_results$hMEs$summary,
  kegg_results$hMEs$summary,
  by = c("branch", "network_genes", "GID_recognized"),
  all = TRUE,
  sort = FALSE
)

enrichment_results <- list(
  MEs = list(
    GO = go_results$MEs$GO,
    KEGG = kegg_results$MEs$KEGG,
    GO_map = go_results$MEs$GO_map,
    MSU_to_RAP = kegg_results$MEs$MSU_to_RAP,
    summary = summary_MEs
  ),
  hMEs = list(
    GO = go_results$hMEs$GO,
    KEGG = kegg_results$hMEs$KEGG,
    GO_map = go_results$hMEs$GO_map,
    MSU_to_RAP = kegg_results$hMEs$MSU_to_RAP,
    summary = summary_hMEs
  )
)

dme_results <- list(
  sample_level = dme_sample_results,
  exploratory_cell_level = dme_cell_results
)

# ------------------------------------------------------------
# 将四类结果合并为一个RDS，便于以后一次读入
#
# 前4项是新的清晰分层结构。
# 后5项是兼容原单文件脚本的快捷入口，已有下游代码仍可继续读取。
# 各模块也已经分别保存自己的RDS、CSV和PDF。
# ------------------------------------------------------------

downstream_results <- list(
  module_trait = trait_results,
  enrichment = enrichment_results,
  marker = marker_results,
  DME = dme_results,
  marker_map = marker_results$marker_map,
  marker_enrichment_MEs = marker_results$marker_enrichment_MEs,
  marker_enrichment_hMEs = marker_results$marker_enrichment_hMEs,
  sample_level_DME = dme_sample_results,
  exploratory_cell_level_DME = dme_cell_results
)

saveRDS(
  downstream_results,
  file.path(OUT_DIR, "step19C_downstream_results.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "sessionInfo.txt")
)

cat("\n============================================================\n")
cat("Step19C全部完成\n")
cat("MEs是组织差异主结果；hMEs是敏感性结果。\n")
cat("结果目录：", OUT_DIR, "\n")
cat("============================================================\n")

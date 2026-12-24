# ============================================================
# Step 19C.02：作者 marker 与共表达模块的对应关系
#
# 回答两个问题：
# 1. 每条作者 marker 是否进入了 hdWGCNA 网络？如果进入，属于哪个模块？
# 2. 某个“器官 | 细胞类型”的 marker 集，是否集中出现在某个模块中？
#
# 输入对象由 Step19C_00_Prepare_inputs.R 建立：
# marker_table  ：作者 marker 表，已经只保留本次分析的8个器官。
# modules_MEs   ：未经 Harmony 校正的 MEs 分支模块归属和 kME。
# modules_hMEs  ：Harmony 校正后的 hMEs 分支模块归属和 kME。
# real_modules  ：按 MEs 列顺序排列的非 grey 模块。
# MARKER_DIR    ：本模块的输出目录。
#
# 输出：
# 02_marker/author_markers_to_modules.csv
# 02_marker/author_marker_mapping_summary.csv
# 02_marker/author_marker_set_enrichment_MEs.csv
# 02_marker/author_marker_set_enrichment_hMEs.csv
# 02_marker/marker_results.rds
#
# 说明：
# MEs 是主结果；hMEs 是敏感性结果。Step19 对两套 kME 分别做过
# 基因重分配，因此 marker 映射和 Fisher 富集都需要分别计算。
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. 确认公共准备模块已经运行
# ------------------------------------------------------------

required_objects <- c(
  "marker_table",
  "modules_MEs",
  "modules_hMEs",
  "real_modules",
  "MARKER_DIR"
)

if (!all(vapply(required_objects, exists, logical(1)))) {
  stop("请先运行Step19C_00_Prepare_inputs.R")
}

# 00模块已经做过这些检查。这里再次检查最直接依赖的列，
# 这样在RStudio中误改对象后，会尽早得到清楚的错误信息。
required_marker_columns <- c(
  "analysis_group",
  "celltype",
  "gene_seurat"
)

if (!all(required_marker_columns %in% colnames(marker_table))) {
  stop("作者marker表缺少analysis_group、celltype或gene_seurat列")
}

required_module_columns <- c(
  "gene_name",
  "module",
  "color"
)

if (!all(required_module_columns %in% colnames(modules_MEs)) ||
    !all(required_module_columns %in% colnames(modules_hMEs))) {
  stop("模块表缺少gene_name、module或color列")
}

if (anyDuplicated(modules_MEs$gene_name) ||
    anyDuplicated(modules_hMEs$gene_name)) {
  stop("模块表中存在重复gene_name")
}

if (!setequal(modules_MEs$gene_name, modules_hMEs$gene_name)) {
  stop("MEs与hMEs模块表的建网基因背景不一致")
}

# ------------------------------------------------------------
# 1. 为每条 marker 查找模块和 assigned kME
#
# kME表示一个基因与模块特征值的相关程度。
# 一个基因被分到blue模块时，这里读取它自己的kME_blue，
# 而不是读取该行最大的任意kME列。
#
# 模块表若没有某个kME_<module>列，assigned_kME保持NA。
# 这与原始单文件脚本一致，也让缺失信息在输出中保持可见。
# ------------------------------------------------------------

prepare_marker_map <- function(
  module_table,
  branch_name
) {
  module_map <- module_table

  # NA_real_明确创建数值列，避免后续RDS中的列类型发生变化。
  module_map$assigned_kME <- NA_real_

  # unique()保持模块在原表中的首次出现顺序。
  for (module_name in unique(module_map$module)) {
    kme_column <- paste0("kME_", module_name)
    rows <- module_map$module == module_name

    if (kme_column %in% colnames(module_map)) {
      # 使用[[ ]]明确取出一个数值向量。
      # 即使module_map将来是tibble，也不会意外得到一列data.frame。
      module_map$assigned_kME[rows] <- as.numeric(
        module_map[[kme_column]][rows]
      )
    }
  }

  # 只从模块表带入下面4列；marker_table自己的其他说明列全部保留。
  module_map <- module_map[, c(
    "gene_name",
    "module",
    "color",
    "assigned_kME"
  )]

  # all.x=TRUE非常重要：没有进入建网背景的marker也必须保留。
  # sort=FALSE沿用原脚本的base::merge行为；不要在这里额外排序，
  # 否则CSV行序以及最终RDS的行名可能发生变化。
  result <- merge(
    marker_table,
    module_map,
    by.x = "gene_seurat",
    by.y = "gene_name",
    all.x = TRUE,
    sort = FALSE
  )

  # base::merge可能按匹配键重新排列记录。
  # 因此输出应按gene_seurat查找，而不要把当前行号理解成作者表原行号。

  result$branch <- branch_name

  # 三种状态：
  # not_used_in_network：marker没有进入建网基因集；
  # grey               ：进入网络，但没有分配到真实模块；
  # assigned_module    ：进入网络，并分配到一个非grey模块。
  result$status <- ifelse(
    is.na(result$module),
    "not_used_in_network",
    ifelse(
      result$module == "grey",
      "grey",
      "assigned_module"
    )
  )

  result
}

# 保持原脚本的分支顺序：先MEs主结果，再hMEs敏感性结果。
marker_map <- rbind(
  prepare_marker_map(
    module_table = modules_MEs,
    branch_name = "MEs_primary"
  ),
  prepare_marker_map(
    module_table = modules_hMEs,
    branch_name = "hMEs_sensitivity"
  )
)

write.csv(
  marker_map,
  file.path(
    MARKER_DIR,
    "author_markers_to_modules.csv"
  ),
  row.names = FALSE
)

# table()会统计“分支 × 状态”的所有组合。
# 某个组合没有marker时也会保留0，便于快速发现两条分支的差异。
marker_summary <- as.data.frame(
  table(
    factor(
      marker_map$branch,
      levels = c("MEs_primary", "hMEs_sensitivity")
    ),
    factor(
      marker_map$status,
      levels = c("assigned_module", "grey", "not_used_in_network")
    )
  ),
  stringsAsFactors = FALSE
)

colnames(marker_summary) <- c(
  "branch",
  "status",
  "marker_records"
)

write.csv(
  marker_summary,
  file.path(
    MARKER_DIR,
    "author_marker_mapping_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. 建立“器官 | 细胞类型”marker集
#
# 例如：
# Leaf | Mesophyll
# Root | Endodermis
#
# 逐基因映射表保留作者表中的重复记录；Fisher检验按基因集合计算，
# 所以在每个marker集内部才使用unique()去重。
# ------------------------------------------------------------

marker_table$marker_set <- paste(
  marker_table$analysis_group,
  marker_table$celltype,
  sep = " | "
)

# ------------------------------------------------------------
# 3. 对一条模块分支运行 Fisher 富集
#
# 对每个“模块 × marker集”建立2 × 2列联表：
#
#                         属于marker集   不属于marker集
# 属于当前模块                  a               b
# 不属于当前模块                c               d
#
# alternative="greater"检验marker是否在当前模块中过度出现。
# 背景是全部建网基因，包括grey；grey只是不作为待检验模块。
# ------------------------------------------------------------

run_marker_enrichment <- function(
  module_table,
  branch_name
) {
  # split()保留每个marker集内部的原始记录顺序，
  # 集合名称顺序也沿用base R规则；这里不额外排序。
  marker_sets <- split(
    marker_table$gene_seurat,
    marker_table$marker_set
  )

  # 背景包括该分支全部建网基因，也包括grey中的基因。
  network_background <- unique(module_table$gene_name)

  # 每个集合先去重，再只保留进入该分支建网背景的基因。
  marker_sets <- lapply(
    marker_sets,
    function(x) {
      intersect(
        unique(x),
        network_background
      )
    }
  )

  # 完全没有进入网络的marker集合不能构成有效检验，因此删除。
  marker_sets <- marker_sets[lengths(marker_sets) > 0L]

  if (length(marker_sets) == 0L) {
    stop(
      branch_name,
      "：作者marker中没有基因进入建网背景，无法进行marker模块检验"
    )
  }

  marker_tests <- list()
  test_number <- 1L

  # real_modules来自MEs列顺序，并已排除grey。
  # 00模块已经确认两条分支拥有相同的一组模块。
  for (module_name in real_modules) {
    module_genes <- unique(
      module_table$gene_name[
        module_table$module == module_name
      ]
    )

    for (marker_set_name in names(marker_sets)) {
      current_markers <- marker_sets[[marker_set_name]]

      # intersect()按module_genes中的顺序返回重叠基因。
      # 因此overlap_gene_names也保持模块表中的基因顺序。
      overlap <- intersect(
        module_genes,
        current_markers
      )

      a <- length(overlap)
      b <- length(module_genes) - a
      c <- length(current_markers) - a
      d <- length(network_background) - a - b - c

      fisher_result <- fisher.test(
        matrix(
          c(a, b, c, d),
          nrow = 2
        ),
        alternative = "greater"
      )

      marker_tests[[test_number]] <- data.frame(
        branch = branch_name,
        module = module_name,
        marker_set = marker_set_name,
        module_genes = length(module_genes),
        markers_in_background = length(current_markers),
        overlap_genes = a,
        overlap_gene_names = paste(
          overlap,
          collapse = ";"
        ),
        # fisher.test给出条件最大似然优势比，
        # 不能用a*d/(b*c)简单替换。
        odds_ratio = unname(fisher_result$estimate),
        p_value = fisher_result$p.value,
        stringsAsFactors = FALSE
      )

      test_number <- test_number + 1L
    }
  }

  result <- do.call(
    rbind,
    marker_tests
  )

  # 每条分支内，对所有“模块 × marker集”检验一起做BH校正。
  # 不按模块或marker集分别校正。
  result$FDR <- p.adjust(
    result$p_value,
    method = "BH"
  )

  result
}

# ------------------------------------------------------------
# 4. 分别运行MEs与hMEs
# ------------------------------------------------------------

marker_enrichment_MEs <- run_marker_enrichment(
  module_table = modules_MEs,
  branch_name = "MEs_primary"
)

marker_enrichment_hMEs <- run_marker_enrichment(
  module_table = modules_hMEs,
  branch_name = "hMEs_sensitivity"
)

# 保留原脚本的MEs文件名，并新增对应的hMEs文件。
write.csv(
  marker_enrichment_MEs,
  file.path(
    MARKER_DIR,
    "author_marker_set_enrichment_MEs.csv"
  ),
  row.names = FALSE
)

write.csv(
  marker_enrichment_hMEs,
  file.path(
    MARKER_DIR,
    "author_marker_set_enrichment_hMEs.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. 绘制有实际重叠基因的模块 × marker集气泡图
#
# 点大小表示重叠marker数；颜色表示BH校正后的显著性。
# 没有任何重叠时不生成空白PDF，但CSV和RDS仍会完整保存。
# ------------------------------------------------------------

plot_marker_overlap <- function(
  enrichment_table,
  file_name,
  plot_title
) {
  plot_file <- file.path(MARKER_DIR, file_name)

  # 若本次没有重叠，删除同名旧图，避免把上一次运行的PDF误当成本次结果。
  if (file.exists(plot_file)) {
    unlink(plot_file)
  }

  plot_data <- enrichment_table[
    enrichment_table$overlap_genes > 0L,
    ,
    drop = FALSE
  ]

  if (nrow(plot_data) == 0L) {
    return(invisible(NULL))
  }

  plot <- ggplot(
    plot_data,
    aes(
      x = module,
      y = marker_set,
      size = overlap_genes,
      color = -log10(pmax(FDR, 1e-300))
    )
  ) +
    geom_point(alpha = 0.85) +
    scale_color_viridis_c() +
    labs(
      title = plot_title,
      x = "模块",
      y = "器官 | 细胞类型",
      size = "重叠marker数",
      color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 10)

  ggsave(
    plot_file,
    plot,
    width = 12,
    height = max(
      8,
      0.28 * length(unique(plot_data$marker_set)) + 3
    ),
    limitsize = FALSE
  )
}

# 原文件名继续指向MEs主结果。
plot_marker_overlap(
  enrichment_table = marker_enrichment_MEs,
  file_name = "author_marker_module_overlap.pdf",
  plot_title = "作者marker与MEs模块的重叠"
)

plot_marker_overlap(
  enrichment_table = marker_enrichment_hMEs,
  file_name = "author_marker_module_overlap_hMEs.pdf",
  plot_title = "作者marker与hMEs模块的重叠"
)

# ------------------------------------------------------------
# 6. 汇总并独立保存本模块结果
#
# marker_results会被总入口收进step19C_downstream_results.rds。
# 单独的RDS让用户无需重新运行GO、KEGG或DME即可读取marker结果。
# ------------------------------------------------------------

marker_results <- list(
  marker_map = marker_map,
  marker_summary = marker_summary,
  marker_enrichment_MEs = marker_enrichment_MEs,
  marker_enrichment_hMEs = marker_enrichment_hMEs
)

saveRDS(
  marker_results,
  file.path(
    MARKER_DIR,
    "marker_results.rds"
  )
)

cat("\nStep19C.02完成：作者marker与模块对应及Fisher富集\n")

# ============================================================
# Step 19C.05：样本层面的差异模块特征值（DME）
#
# 回答的问题：
# “某个模块在一个器官中的平均模块值，是否高于或低于其余7个器官？”
#
# 统计单位：16个生物学重复样本，而不是115,395个单细胞。
# 每个器官有Rep1和Rep2两个样本。
#
# 输入：
# sample_MEs、sample_hMEs、real_modules、ORGANS、SAMPLE_DME_DIR
# 这些对象由Step19C_00_Prepare_inputs.R生成。
#
# 输出：
# 05_sample_DME/sample_level_DME_MEs_primary.csv/.pdf
# 05_sample_DME/sample_level_DME_hMEs_sensitivity.csv/.pdf
# 05_sample_DME/sample_level_DME_all.rds
#
# 结果使用规则：
# 1. 未经Harmony校正的MEs是组织DME主结果。
# 2. hMEs在Step19中按tissue做过Harmony，只用于观察校正后的残余信号。
# 3. ME_difference是模块PC分数的均值差，不是基因表达log2FC。
#
# 实验设计提醒：
# 当前模型把16个sample视为相互独立。
# 如果不同器官中同名的Rep1或Rep2来自同一株植物、属于配对取样，
# 则应在设计矩阵中增加plant/block；不能只根据样本名猜测是否配对。
# ============================================================

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
})

required_objects <- c(
  "sample_MEs",
  "sample_hMEs",
  "real_modules",
  "ORGANS",
  "SAMPLE_DME_DIR",
  "P_ADJUST_CUTOFF"
)

if (!all(vapply(required_objects, exists, logical(1)))) {
  stop("请先运行Step19C_00_Prepare_inputs.R")
}

# ------------------------------------------------------------
# 1. 再次检查样本层输入
#
# 00模块已经做过完整检查。
# 这里保留与本统计模型直接相关的检查，使本模块出错时提示更明确。
# ------------------------------------------------------------

check_sample_dme_input <- function(sample_table, table_name) {
  required_columns <- c("sample", "tissue", real_modules)
  missing_columns <- setdiff(required_columns, colnames(sample_table))

  if (length(missing_columns) > 0L) {
    stop(
      table_name,
      "缺少列：",
      paste(missing_columns, collapse = ", ")
    )
  }

  if (anyNA(sample_table[, c("sample", "tissue"), drop = FALSE])) {
    stop(table_name, "的sample或tissue中存在NA")
  }

  if (anyDuplicated(as.character(sample_table$sample))) {
    stop(table_name, "中sample重复；每个生物学样本只能有一行")
  }

  if (!setequal(unique(as.character(sample_table$tissue)), ORGANS)) {
    stop(table_name, "中的tissue与预期8个器官不一致")
  }

  module_is_numeric <- vapply(
    sample_table[, real_modules, drop = FALSE],
    is.numeric,
    logical(1)
  )

  if (!all(module_is_numeric)) {
    stop(
      table_name,
      "存在非数值模块列：",
      paste(names(module_is_numeric)[!module_is_numeric], collapse = ", ")
    )
  }

  module_values <- as.matrix(
    sample_table[, real_modules, drop = FALSE]
  )

  if (anyNA(module_values) || any(!is.finite(module_values))) {
    stop(table_name, "的模块值中存在NA、Inf或-Inf")
  }

  # 当前数据应为8个器官，每个器官正好两个Rep样本。
  replicate_counts <- table(
    factor(sample_table$tissue, levels = ORGANS)
  )

  if (any(replicate_counts != 2L)) {
    stop(
      table_name,
      "中每个器官都必须恰好有两个Rep样本；当前为：",
      paste(
        paste(names(replicate_counts), replicate_counts, sep = "="),
        collapse = ", "
      )
    )
  }

  invisible(TRUE)
}

check_sample_dme_input(sample_MEs, "sample_MEs")
check_sample_dme_input(sample_hMEs, "sample_hMEs")

# 两张表必须使用完全相同的样本顺序和组织顺序。
# limma按位置匹配矩阵；如果顺序不同而没有检查，模型仍可能运行，
# 但会把错误的模块值分配给样本，因此这里使用identical而不是setequal。
if (!identical(
  as.character(sample_MEs$sample),
  as.character(sample_hMEs$sample)
) || !identical(
  as.character(sample_MEs$tissue),
  as.character(sample_hMEs$tissue)
)) {
  stop("sample_MEs与sample_hMEs的样本或器官顺序不一致")
}

# ------------------------------------------------------------
# 2. 定义一次样本层DME分析
#
# sample_module_table的方向：样本 × 模块。
# limma需要的方向：特征 × 样本。
# 因此下面必须转置；这里的“特征”就是模块。
# ------------------------------------------------------------

run_sample_dme <- function(
  sample_module_table,
  result_name,
  plot_title
) {
  # tissue固定levels，保证设计矩阵列顺序始终与ORGANS一致。
  tissue <- factor(
    sample_module_table$tissue,
    levels = ORGANS
  )

  # 不使用截距：每一列直接表示一个器官的平均模块值。
  design <- model.matrix(~ 0 + tissue)
  colnames(design) <- ORGANS
  rownames(design) <- sample_module_table$sample

  # expression的每一行是一个模块，每一列是一个Rep样本。
  expression <- t(
    as.matrix(
      sample_module_table[, real_modules, drop = FALSE]
    )
  )
  rownames(expression) <- real_modules
  colnames(expression) <- sample_module_table$sample

  if (!identical(colnames(expression), rownames(design))) {
    stop(result_name, "的模块矩阵与设计矩阵样本顺序不一致")
  }

  # 满秩表示8个器官的均值都能从当前样本中估计。
  if (qr(design)$rank != ncol(design)) {
    stop(result_name, "的设计矩阵不满秩，请检查缺失器官或重复样本")
  }

  # 必须留有残差自由度，limma才能估计样本内变异。
  if (nrow(design) <= ncol(design)) {
    stop(result_name, "没有残差自由度，无法估计器官差异")
  }

  module_variance <- apply(expression, 1, var)
  constant_modules <- names(module_variance)[
    !is.finite(module_variance) | module_variance == 0
  ]

  if (length(constant_modules) > 0L) {
    stop(
      result_name,
      "存在没有样本间变化的模块：",
      paste(constant_modules, collapse = ", ")
    )
  }

  # ----------------------------------------------------------
  # 2.1 建立“一个器官 vs 其余器官等权平均”的对比矩阵
  #
  # 以8个器官为例，Culm这一列的权重为：
  # Culm = 1；其余每个器官 = -1/7。
  # 因此每个其余器官权重相同，不会因某器官细胞更多而权重更大。
  #
  # 直接建立数值矩阵，可避免makeContrasts解析器官名字符串时出错。
  # ----------------------------------------------------------

  n_organs <- length(ORGANS)

  if (n_organs < 2L) {
    stop("DME至少需要两个器官")
  }

  contrast_matrix <- matrix(
    -1 / (n_organs - 1),
    nrow = n_organs,
    ncol = n_organs,
    dimnames = list(ORGANS, ORGANS)
  )
  diag(contrast_matrix) <- 1

  # ----------------------------------------------------------
  # 2.2 拟合limma模型
  #
  # lmFit：估计每个器官的模块均值。
  # contrasts.fit：计算“当前器官 - 其余器官平均”。
  # eBayes：在模块之间借用信息，稳定每个模块的方差估计。
  # ----------------------------------------------------------

  fit <- limma::lmFit(expression, design)
  fit <- limma::contrasts.fit(fit, contrast_matrix)
  fit <- limma::eBayes(fit)

  # 另外计算每个器官的原始样本均值，便于直接核对ME_difference。
  mean_by_tissue <- do.call(
    cbind,
    lapply(ORGANS, function(organ) {
      rowMeans(
        expression[, tissue == organ, drop = FALSE]
      )
    })
  )
  rownames(mean_by_tissue) <- real_modules
  colnames(mean_by_tissue) <- ORGANS

  # ----------------------------------------------------------
  # 2.3 整理8个器官的结果
  #
  # topTable每次只处理一个器官，因此adj.P.Val是在该器官的全部模块内
  # 进行BH校正，下面命名为FDR_within_tissue。
  # ----------------------------------------------------------

  result_list <- lapply(seq_along(ORGANS), function(index) {
    organ <- ORGANS[index]
    other_organs <- setdiff(ORGANS, organ)

    result <- limma::topTable(
      fit,
      coef = index,
      number = Inf,
      sort.by = "none",
      adjust.method = "BH"
    )

    result$module <- rownames(result)
    result$tissue <- organ
    result$comparison <- paste0(
      organ,
      " vs mean(other ",
      length(other_organs),
      " tissues)"
    )

    result$mean_target_score <- mean_by_tissue[
      result$module,
      organ
    ]

    result$mean_other_tissues_score <- rowMeans(
      mean_by_tissue[
        result$module,
        other_organs,
        drop = FALSE
      ]
    )

    result$n_target_samples <- sum(tissue == organ)
    result$n_rest_samples <- sum(tissue != organ)
    result$n_total_samples <- length(tissue)
    result$residual_df <- fit$df.residual[
      match(result$module, rownames(expression))
    ]

    result
  })

  result <- do.call(rbind, result_list)
  rownames(result) <- NULL

  colnames(result)[
    colnames(result) == "logFC"
  ] <- "ME_difference"

  colnames(result)[
    colnames(result) == "adj.P.Val"
  ] <- "FDR_within_tissue"

  # 检查limma效应量是否等于表中两个均值之差。
  # 若此处失败，通常说明设计矩阵、对比矩阵或样本顺序被改错。
  direct_difference <- result$mean_target_score -
    result$mean_other_tissues_score

  if (!isTRUE(all.equal(
    result$ME_difference,
    direct_difference,
    tolerance = 1e-8,
    check.attributes = FALSE
  ))) {
    stop(result_name, "的ME_difference与直接计算的均值差不一致")
  }

  # FDR_global把8个器官的全部模块检验放在同一个校正集合中。
  # 若要声明“在整个DME扫描中显著”，应查看这一列。
  result$FDR_global <- p.adjust(
    result$P.Value,
    method = "BH"
  )

  result$direction <- ifelse(
    result$ME_difference > 0,
    "higher",
    ifelse(result$ME_difference < 0, "lower", "no_difference")
  )

  result$significant_within_tissue <-
    result$FDR_within_tissue < P_ADJUST_CUTOFF

  result$significant_global <-
    result$FDR_global < P_ADJUST_CUTOFF

  # 把最常用的解释列放到CSV前面。
  first_columns <- c(
    "module",
    "tissue",
    "comparison",
    "mean_target_score",
    "mean_other_tissues_score",
    "ME_difference",
    "direction",
    "P.Value",
    "FDR_within_tissue",
    "FDR_global",
    "significant_within_tissue",
    "significant_global",
    "n_target_samples",
    "n_rest_samples",
    "n_total_samples",
    "residual_df"
  )

  result <- result[
    ,
    c(first_columns, setdiff(colnames(result), first_columns)),
    drop = FALSE
  ]

  write.csv(
    result,
    file.path(
      SAMPLE_DME_DIR,
      paste0("sample_level_DME_", result_name, ".csv")
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # 2.4 绘制效应量热图
  #
  # 颜色表示ME_difference。
  # 星号沿用原Step19C定义，表示该器官内部BH-FDR < 0.05。
  # 全局显著性仍保存在CSV的FDR_global列中。
  # ----------------------------------------------------------

  plot_data <- result
  plot_data$label <- ifelse(
    plot_data$FDR_within_tissue < P_ADJUST_CUTOFF,
    "*",
    ""
  )
  plot_data$module <- factor(
    plot_data$module,
    levels = rev(real_modules)
  )
  plot_data$tissue <- factor(
    plot_data$tissue,
    levels = ORGANS
  )

  plot <- ggplot(
    plot_data,
    aes(x = tissue, y = module, fill = ME_difference)
  ) +
    geom_tile(color = "white") +
    geom_text(aes(label = label), size = 4) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0
    ) +
    labs(
      title = plot_title,
      subtitle = paste0(
        "每个器官 vs 其余",
        n_organs - 1,
        "个器官等权均值；* 表示器官内BH-FDR < ",
        P_ADJUST_CUTOFF
      ),
      x = "器官",
      y = "模块",
      fill = "ME均值差"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  ggsave(
    file.path(
      SAMPLE_DME_DIR,
      paste0("sample_level_DME_", result_name, ".pdf")
    ),
    plot,
    width = 12,
    height = max(6, 0.45 * length(real_modules) + 3),
    limitsize = FALSE
  )

  result
}

# ------------------------------------------------------------
# 3. MEs主分析
#
# MEs没有按tissue做Harmony，因此保留了要检验的器官差异。
# 论文中的组织DME结论应以这张表为主。
# ------------------------------------------------------------

dme_sample_MEs <- run_sample_dme(
  sample_module_table = sample_MEs,
  result_name = "MEs_primary",
  plot_title = "样本层组织DME | MEs主结果"
)

# ------------------------------------------------------------
# 4. hMEs敏感性分析
#
# 当前hMEs正是按tissue做Harmony校正的。
# 因此这里观察的是校正后还剩多少器官信号，不能把它当作独立验证，
# 也不能直接把hMEs与MEs的效应量大小作数值比较。
# ------------------------------------------------------------

dme_sample_hMEs <- run_sample_dme(
  sample_module_table = sample_hMEs,
  result_name = "hMEs_sensitivity",
  plot_title = "样本层组织DME | hMEs敏感性结果"
)

dme_sample_results <- list(
  MEs = dme_sample_MEs,
  hMEs = dme_sample_hMEs
)

saveRDS(
  dme_sample_results,
  file.path(SAMPLE_DME_DIR, "sample_level_DME_all.rds")
)

cat("\nStep19C.05完成：样本层组织DME\n")
cat("主结果：MEs；hMEs只作为敏感性结果。\n")


# ============================================================
# Step 19C.01：模块 × 表型关联
#
# 回答的问题：
# “哪个模块与哪个器官或连续性状关系最强？”
#
# 输入：
# sample_MEs、sample_hMEs、real_modules、TRAIT_FILE
# 这些对象由Step19C_00_Prepare_inputs.R生成。
#
# 输出：
# 01_module_trait/module_trait_MEs_primary.csv/.pdf
# 01_module_trait/module_trait_hMEs_sensitivity.csv/.pdf
# ============================================================

suppressPackageStartupMessages({
  library(WGCNA)
  library(ggplot2)
})

required_objects <- c(
  "sample_MEs",
  "sample_hMEs",
  "real_modules",
  "TRAIT_DIR",
  "TRAIT_FILE",
  "ORGANS",
  "P_ADJUST_CUTOFF"
)

if (!all(vapply(required_objects, exists, logical(1)))) {
  stop("请先运行Step19C_00_Prepare_inputs.R")
}

# ------------------------------------------------------------
# 1. 把8分类的tissue转换成8个0/1变量
#
# 例如tissue_Culm：
# Culm_Rep1和Culm_Rep2为1，其余14个样本为0。
#
# 不能把Culm、Leaf、Root编码成1、2、3后直接相关，
# 因为这些器官没有从小到大的数值顺序。
# ------------------------------------------------------------

tissue_factor <- factor(
  sample_MEs$tissue,
  levels = ORGANS
)

trait_matrix <- model.matrix(
  ~ 0 + tissue_factor
)

colnames(trait_matrix) <- paste0(
  "tissue_",
  ORGANS
)

rownames(trait_matrix) <- sample_MEs$sample

# ------------------------------------------------------------
# 2. 可选：加入用户自己的数值型性状
#
# 文件示例：
# sample,plant_height,grain_weight
# Culm_Rep1,105.2,23.1
# Culm_Rep2,103.8,22.7
# ...
#
# 如果TRAIT_FILE不存在，就只分析上面的组织0/1变量。
# ------------------------------------------------------------

if (file.exists(TRAIT_FILE)) {
  external_traits <- read.csv(
    TRAIT_FILE,
    check.names = FALSE
  )

  if (!"sample" %in% colnames(external_traits)) {
    stop("性状文件必须包含sample列")
  }

  if (anyDuplicated(external_traits$sample)) {
    stop("性状文件中的sample不能重复")
  }

  trait_columns <- setdiff(
    colnames(external_traits),
    c("sample", "tissue")
  )

  if (length(trait_columns) == 0L) {
    stop("性状文件除sample外至少需要一个数值型性状列")
  }

  is_numeric <- vapply(
    external_traits[, trait_columns, drop = FALSE],
    is.numeric,
    logical(1)
  )

  if (!all(is_numeric)) {
    stop("性状列必须全部为数值型")
  }

  if (any(trait_columns %in% colnames(trait_matrix))) {
    stop("外部性状名不能与自动生成的tissue_*列重名")
  }

  # 按sample_MEs的样本顺序重新排列性状表。
  external_traits <- external_traits[
    match(sample_MEs$sample, external_traits$sample),
    ,
    drop = FALSE
  ]

  if (anyNA(external_traits[, c("sample", trait_columns), drop = FALSE])) {
    stop("性状文件缺少样本或含NA，请按照sample_traits_template.csv补齐")
  }

  trait_values <- as.matrix(
    external_traits[, trait_columns, drop = FALSE]
  )

  if (any(!is.finite(trait_values))) {
    stop("性状文件中存在Inf或-Inf")
  }

  trait_matrix <- cbind(
    trait_matrix,
    trait_values
  )
}

# 常量性状的标准差为0，不能计算相关性，因此删除。
variable_trait <- apply(
  trait_matrix,
  2,
  function(x) is.finite(sd(x)) && sd(x) > 0
)

trait_matrix <- trait_matrix[
  ,
  variable_trait,
  drop = FALSE
]

write.csv(
  data.frame(
    sample = rownames(trait_matrix),
    trait_matrix,
    check.names = FALSE
  ),
  file.path(TRAIT_DIR, "trait_matrix_used.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. 定义一次相关分析
#
# sample_module_table：一行一个Rep样本，一列一个模块。
# trait_matrix       ：一行一个Rep样本，一列一个性状。
#
# cor()得到相关系数r。
# corPvalueStudent()根据样本数计算P值。
# p.adjust()对本张表中全部“模块 × 性状”检验做BH校正。
# ------------------------------------------------------------

run_trait_correlation <- function(
  sample_module_table,
  result_name,
  plot_title
) {
  module_values <- as.matrix(
    sample_module_table[, real_modules, drop = FALSE]
  )

  rownames(module_values) <- sample_module_table$sample

  # 让模块矩阵与性状矩阵的样本顺序完全一致。
  module_values <- module_values[
    rownames(trait_matrix),
    ,
    drop = FALSE
  ]

  module_sd <- apply(module_values, 2, sd)
  if (any(!is.finite(module_sd)) || any(module_sd == 0)) {
    stop(result_name, "存在没有样本间变化的模块")
  }

  correlation <- cor(
    module_values,
    trait_matrix,
    method = "pearson"
  )

  p_value <- WGCNA::corPvalueStudent(
    correlation,
    nSamples = nrow(module_values)
  )

  fdr <- matrix(
    p.adjust(as.vector(p_value), method = "BH"),
    nrow = nrow(p_value),
    dimnames = dimnames(p_value)
  )

  # 把三个矩阵整理成长表，方便查看和绘图。
  result <- as.data.frame(
    as.table(correlation),
    stringsAsFactors = FALSE
  )

  colnames(result) <- c(
    "module",
    "trait",
    "correlation"
  )

  result$p_value <- as.vector(p_value)
  result$FDR <- as.vector(fdr)
  result$n_samples <- nrow(module_values)
  result$significant <- result$FDR < P_ADJUST_CUTOFF

  write.csv(
    result,
    file.path(
      TRAIT_DIR,
      paste0("module_trait_", result_name, ".csv")
    ),
    row.names = FALSE
  )

  # 热图中的数字是相关系数；星号表示FDR < 0.05。
  plot_data <- result
  plot_data$label <- paste0(
    sprintf("%.2f", plot_data$correlation),
    ifelse(plot_data$FDR < P_ADJUST_CUTOFF, "*", "")
  )
  plot_data$module <- factor(
    plot_data$module,
    levels = rev(real_modules)
  )

  plot <- ggplot(
    plot_data,
    aes(x = trait, y = module, fill = correlation)
  ) +
    geom_tile(color = "white") +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    labs(
      title = plot_title,
      subtitle = "数字为Pearson r；* 表示BH-FDR < 0.05",
      x = "表型",
      y = "模块",
      fill = "Pearson r"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  ggsave(
    file.path(
      TRAIT_DIR,
      paste0("module_trait_", result_name, ".pdf")
    ),
    plot,
    width = max(10, 0.75 * ncol(trait_matrix) + 5),
    height = max(6, 0.45 * length(real_modules) + 3),
    limitsize = FALSE
  )

  result
}

# ------------------------------------------------------------
# 4. 分别计算MEs与hMEs
#
# MEs：没有按组织Harmony，作为组织差异主结果。
# hMEs：在Step19中按组织Harmony，只作为敏感性结果。
# ------------------------------------------------------------

trait_MEs <- run_trait_correlation(
  sample_module_table = sample_MEs,
  result_name = "MEs_primary",
  plot_title = "模块 × 表型 | MEs主结果"
)

trait_hMEs <- run_trait_correlation(
  sample_module_table = sample_hMEs,
  result_name = "hMEs_sensitivity",
  plot_title = "模块 × 表型 | hMEs敏感性结果"
)

trait_results <- list(
  MEs = trait_MEs,
  hMEs = trait_hMEs,
  trait_matrix = trait_matrix
)

# 独立保存本模块结果。
# 即使后面的富集或DME尚未运行，也可以直接读取这个RDS查看性状关联。
saveRDS(
  trait_results,
  file.path(TRAIT_DIR, "01_module_trait_results.rds")
)

cat("\nStep19C.01完成：模块 × 表型关联\n")

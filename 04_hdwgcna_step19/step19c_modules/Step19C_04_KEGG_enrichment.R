# ============================================================
# Step 19C.04：水稻模块KEGG富集
#
# 这个文件只回答一个问题：
# “每个共表达模块富集了哪些水稻KEGG通路？”
#
# 水稻ID转换路线：
# Seurat中的LOC-Os名称
#   → org.Osativa.eg.db使用的LOC_Os（GID）
#   → RAP-DB基因ID（RAP）
#   → KEGG的dosa物种数据库
#
# 输入来自Step19C_00_Prepare_inputs.R：
# modules_MEs   ：按未经Harmony校正的MEs计算的基因模块归属。
# modules_hMEs  ：按Harmony校正后的hMEs计算的基因模块归属。
# KEGG_DIR    ：本步骤的输出目录。
# RUN_KEGG      ：是否连接KEGG并运行富集。
# 其余对象是富集和绘图参数。
#
# 主要输出位于04_KEGG/：
# KEGG_enrichment_MEs_primary.csv/.pdf
# KEGG_enrichment_hMEs_sensitivity.csv/.pdf
# MSU_to_RAP_*.csv
# KEGG_annotation_mapping_summary_*.csv
# KEGG_errors_*.txt（只有发生联网或查询错误时才生成）
# KEGG_enrichment_results.rds
#
# 运行结束后，内存中的kegg_results结构为：
# kegg_results$MEs$KEGG
# kegg_results$MEs$MSU_to_RAP
# kegg_results$MEs$summary
# kegg_results$hMEs$KEGG
# kegg_results$hMEs$MSU_to_RAP
# kegg_results$hMEs$summary
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Osativa.eg.db)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. 检查公共准备文件是否已经运行
#
# 这里列出本文件真正依赖的全部公共对象。
# KEGG比GO多依赖RUN_KEGG，用它控制是否发起在线查询。
# ------------------------------------------------------------

required_objects <- c(
  "modules_MEs",
  "modules_hMEs",
  "KEGG_DIR",
  "P_ADJUST_CUTOFF",
  "MIN_GS_SIZE",
  "MAX_GS_SIZE",
  "TOP_TERMS",
  "RUN_KEGG"
)

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]

if (length(missing_objects) > 0L) {
  stop(
    "请先运行Step19C_00_Prepare_inputs.R；当前缺少对象：",
    paste(missing_objects, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 2. 检查水稻ID转换数据库并保存版本信息
#
# GID：MSU基因ID，例如LOC_Os01g01010。
# RAP：RAP-DB基因ID，例如Os01g0100100。
#
# enrichKEGG的水稻dosa数据库使用RAP ID，
# 因此当前org.Osativa.eg.db必须同时支持GID和RAP。
# ------------------------------------------------------------

orgdb <- org.Osativa.eg.db
required_keytypes <- c("GID", "RAP")

if (!all(required_keytypes %in% AnnotationDbi::keytypes(orgdb))) {
  stop(
    "当前org.Osativa.eg.db不包含GID和RAP键。",
    "请安装支持MSU与RAP转换的水稻注释包。"
  )
}

# 保存ID转换数据库自身记录的版本和来源。
# GO脚本也写同一文件；内容相同，所以覆盖不会改变结果。
orgdb_metadata <- AnnotationDbi::metadata(orgdb)

write.csv(
  orgdb_metadata,
  file.path(KEGG_DIR, "org.Osativa.eg.db_metadata.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. 将Seurat基因名还原为MSU GID
#
# 先去掉可能存在的末尾转录本版本号，例如“.1”；
# 再只把名称开头的LOC-Os改成LOC_Os。
# 这与原Step19C的转换规则完全相同。
# ------------------------------------------------------------

kegg_to_msu_gid <- function(gene) {
  gene <- sub("\\.[0-9]+$", "", gene)
  sub("^LOC-Os", "LOC_Os", gene)
}

# ------------------------------------------------------------
# 4. 绘制KEGG富集气泡图
#
# 每个模块最多展示TOP_TERMS条通路。
# 先按BH-FDR从小到大排序；FDR相同时，
# 命中基因数Count更多的通路排在前面。
#
# 如果没有显著通路，CSV仍会保存，PDF不生成。
# ------------------------------------------------------------

plot_kegg_enrichment <- function(
  enrichment_table,
  file_name,
  plot_title
) {
  plot_file <- file.path(KEGG_DIR, file_name)

  # 若本次没有富集通路，删除同名旧图，避免旧PDF残留。
  if (file.exists(plot_file)) {
    unlink(plot_file)
  }

  if (nrow(enrichment_table) == 0L) {
    return(invisible(NULL))
  }

  top_table <- do.call(
    rbind,
    lapply(
      split(enrichment_table, enrichment_table$module),
      function(x) {
        x <- x[order(x$p.adjust, -x$Count), , drop = FALSE]
        head(x, TOP_TERMS)
      }
    )
  )

  # 防止p.adjust为0时-log10产生Inf。
  top_table$minus_log10_FDR <- -log10(
    pmax(top_table$p.adjust, 1e-300)
  )

  plot <- ggplot(
    top_table,
    aes(
      x = minus_log10_FDR,
      y = reorder(Description, minus_log10_FDR),
      size = Count
    )
  ) +
    geom_point(
      color = "#2C7FB8",
      alpha = 0.85
    ) +
    facet_wrap(
      ~ module,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = plot_title,
      x = "-log10(BH-FDR)",
      y = NULL,
      size = "基因数"
    ) +
    theme_bw(base_size = 10)

  ggsave(
    plot_file,
    plot,
    width = 14,
    height = max(
      8,
      4 * ceiling(length(unique(top_table$module)) / 2)
    ),
    limitsize = FALSE
  )
}

# ------------------------------------------------------------
# 5. 对一套模块归属运行KEGG富集
#
# 背景选择原则：
# 1. 初始背景是模块表中的全部建网基因，包括grey。
# 2. 只有能从GID映射到RAP的基因能进入KEGG universe。
# 3. grey保留在universe中，但grey本身不作为目标模块检验。
#
# 这使背景代表实际参与建网且能够被KEGG识别的基因，
# 避免使用全基因组作为背景而夸大富集显著性。
# ------------------------------------------------------------

run_one_kegg_branch <- function(
  module_table,
  branch_name
) {
  module_table$GID <- kegg_to_msu_gid(module_table$gene_name)

  # 全部建网基因，包括grey，构成初始背景。
  background_gid <- unique(module_table$GID)

  # 先限制到org.Osativa.eg.db能够识别的GID。
  valid_gid <- intersect(
    background_gid,
    AnnotationDbi::keys(orgdb, keytype = "GID")
  )

  if (length(valid_gid) == 0L) {
    stop(branch_name, "没有建网基因能映射到水稻GID")
  }

  # 一条GID可能对应一个或多个RAP ID。
  # 删除缺失值并保留唯一的GID-RAP组合。
  id_map <- AnnotationDbi::select(
    orgdb,
    keys = valid_gid,
    columns = "RAP",
    keytype = "GID"
  )

  id_map <- unique(
    id_map[
      !is.na(id_map$RAP) & id_map$RAP != "",
      c("GID", "RAP")
    ]
  )

  # enrichKEGG实际使用的背景是所有成功映射的唯一RAP ID。
  background_rap <- unique(id_map$RAP)

  # 分母是全部建网基因，包括无法识别或无法转换的基因。
  # 分子按唯一GID计数，避免一对多RAP映射把覆盖率重复计算。
  rap_mapping_percent <- 100 *
    length(unique(id_map$GID)) /
    length(background_gid)

  if (rap_mapping_percent < 50) {
    warning(
      branch_name,
      "的MSU到RAP映射率低于50%，请谨慎解释KEGG结果"
    )
  }

  # grey只从待检验模块中排除，仍保留在background_rap中。
  module_names <- setdiff(
    unique(module_table$module),
    "grey"
  )

  kegg_tables <- list()
  kegg_errors <- character()

  for (module_name in module_names) {
    module_gid <- unique(
      module_table$GID[
        module_table$module == module_name
      ]
    )

    # 将当前模块的GID转换为RAP ID。
    # 无法转换的模块基因不会进入KEGG检验。
    module_rap <- unique(
      id_map$RAP[id_map$GID %in% module_gid]
    )

    # RUN_KEGG=FALSE时仍会输出映射表、映射率和空结果CSV，
    # 但不会访问KEGG服务器。
    if (RUN_KEGG) {
      # KEGG查询依赖网络。一个模块失败时只记录该模块错误，
      # 继续处理其他模块，也不影响已经独立完成的GO Slim结果。
      kegg_result <- tryCatch(
        clusterProfiler::enrichKEGG(
          gene = module_rap,
          universe = background_rap,
          organism = "dosa",
          keyType = "kegg",
          pAdjustMethod = "BH",
          pvalueCutoff = P_ADJUST_CUTOFF,
          qvalueCutoff = 0.20,
          minGSSize = MIN_GS_SIZE,
          maxGSSize = MAX_GS_SIZE,
          use_internal_data = FALSE
        ),
        error = function(error) {
          kegg_errors[module_name] <<- conditionMessage(error)
          NULL
        }
      )

      if (!is.null(kegg_result)) {
        kegg_table <- as.data.frame(kegg_result)

        if (nrow(kegg_table) > 0L) {
          kegg_table$module <- module_name
          kegg_table$branch <- branch_name
          kegg_tables[[module_name]] <- kegg_table
        }
      }
    }
  }

  kegg_table <- if (length(kegg_tables) == 0L) {
    data.frame()
  } else {
    do.call(rbind, kegg_tables)
  }

  # 保存显著KEGG通路。没有结果时也保存空CSV。
  write.csv(
    kegg_table,
    file.path(
      KEGG_DIR,
      paste0("KEGG_enrichment_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  # 保存本次实际使用的全部GID-RAP对应关系。
  write.csv(
    id_map,
    file.path(
      KEGG_DIR,
      paste0("MSU_to_RAP_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  kegg_mapping_summary <- data.frame(
    branch = branch_name,
    network_genes = length(background_gid),
    GID_recognized = length(valid_gid),
    # 沿用原Step19C的统计口径：这里数的是成功映射的唯一GID，
    # 不是id_map中唯一RAP字符串的数量。
    RAP_ID_mapped = length(unique(id_map$GID)),
    RAP_mapping_percent = round(rap_mapping_percent, 2)
  )

  write.csv(
    kegg_mapping_summary,
    file.path(
      KEGG_DIR,
      paste0(
        "KEGG_annotation_mapping_summary_",
        branch_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  # 每行记录“模块名: 错误信息”。
  # 先删除同名旧文件；本次没有错误时，目录中不应残留上一次错误。
  error_file <- file.path(
    KEGG_DIR,
    paste0("KEGG_errors_", branch_name, ".txt")
  )

  if (file.exists(error_file)) {
    unlink(error_file)
  }

  if (length(kegg_errors) > 0L) {
    writeLines(
      paste(
        names(kegg_errors),
        kegg_errors,
        sep = ": "
      ),
      error_file
    )
  }

  plot_kegg_enrichment(
    kegg_table,
    paste0("KEGG_enrichment_", branch_name, ".pdf"),
    paste0("KEGG富集 | ", branch_name)
  )

  list(
    KEGG = kegg_table,
    MSU_to_RAP = id_map,
    summary = kegg_mapping_summary
  )
}

# ------------------------------------------------------------
# 6. 分别分析MEs和hMEs两套基因模块归属
#
# Step19对两套kME都启用了reassign_modules=TRUE，
# 因而同一个基因可能在两套结果中属于不同模块。
# KEGG必须分别运行，不能把MEs结果直接当作hMEs结果。
# ------------------------------------------------------------

kegg_MEs <- run_one_kegg_branch(
  module_table = modules_MEs,
  branch_name = "MEs_primary"
)

kegg_hMEs <- run_one_kegg_branch(
  module_table = modules_hMEs,
  branch_name = "hMEs_sensitivity"
)

kegg_results <- list(
  MEs = kegg_MEs,
  hMEs = kegg_hMEs
)

saveRDS(
  kegg_results,
  file.path(KEGG_DIR, "KEGG_enrichment_results.rds")
)

cat("\nStep19C.04完成：水稻模块KEGG富集\n")

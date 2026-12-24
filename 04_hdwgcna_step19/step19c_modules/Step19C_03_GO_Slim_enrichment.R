# ============================================================
# Step 19C.03：水稻模块GO Slim富集
#
# 这个文件只回答一个问题：
# “每个共表达模块富集了哪些GO Slim功能条目？”
#
# 输入来自Step19C_00_Prepare_inputs.R：
# modules_MEs   ：按未经Harmony校正的MEs计算的基因模块归属。
# modules_hMEs  ：按Harmony校正后的hMEs计算的基因模块归属。
# GO_DIR    ：本步骤的输出目录。
# 其余对象是富集和绘图参数。
#
# 主要输出位于03_GO_Slim/：
# GO_Slim_enrichment_MEs_primary.csv/.pdf
# GO_Slim_enrichment_hMEs_sensitivity.csv/.pdf
# MSU_to_GO_Slim_*.csv
# GO_Slim_annotation_mapping_summary_*.csv
# GO_Slim_enrichment_results.rds
#
# 运行结束后，内存中的go_results结构为：
# go_results$MEs$GO
# go_results$MEs$GO_map
# go_results$MEs$summary
# go_results$hMEs$GO
# go_results$hMEs$GO_map
# go_results$hMEs$summary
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
# 这里把本文件真正使用的对象全部列出。
# 如果缺少任何一个对象，错误信息会直接指出缺少什么，
# 避免运行到脚本中间才出现“object not found”。
# ------------------------------------------------------------

required_objects <- c(
  "modules_MEs",
  "modules_hMEs",
  "GO_DIR",
  "P_ADJUST_CUTOFF",
  "MIN_GS_SIZE",
  "MAX_GS_SIZE",
  "TOP_TERMS"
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
# 2. 检查水稻注释数据库并保存版本信息
#
# GID是MSU基因ID，例如LOC_Os01g01010。
# 本分析使用的org.Osativa.eg.db是2019版自建水稻注释包；
# 其中保存的是GO Slim，不是完整的最新GO注释。
# ------------------------------------------------------------

orgdb <- org.Osativa.eg.db

if (!"GID" %in% AnnotationDbi::keytypes(orgdb)) {
  stop(
    "当前org.Osativa.eg.db不包含GID键。",
    "请安装支持水稻MSU GID的org.Osativa.eg.db。"
  )
}

# 保存数据库自己记录的版本和来源。
# 同一个文件也会被KEGG脚本写出；两次内容相同，
# 因而无论单独运行GO还是KEGG都能留下数据库记录。
orgdb_metadata <- AnnotationDbi::metadata(orgdb)

write.csv(
  orgdb_metadata,
  file.path(GO_DIR, "org.Osativa.eg.db_metadata.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. 将Seurat基因名还原为注释数据库使用的MSU GID
#
# Seurat会把feature名中的下划线改成短横线：
# LOC_Os01g01010 变成 LOC-Os01g01010。
#
# 有些基因名末尾还可能带转录本版本号，例如“.1”。
# 所以先去掉末尾版本号，再只替换开头的LOC-Os。
# 其他字符保持原样，避免误改非MSU基因名。
# ------------------------------------------------------------

go_to_msu_gid <- function(gene) {
  gene <- sub("\\.[0-9]+$", "", gene)
  sub("^LOC-Os", "LOC_Os", gene)
}

# ------------------------------------------------------------
# 4. 绘制GO Slim富集气泡图
#
# 每个模块最多显示TOP_TERMS个条目。
# 排序规则与原Step19C保持一致：
# 先按BH校正后的p.adjust从小到大排序；
# p.adjust相同时，命中基因数Count更多的条目排在前面。
#
# 没有显著条目时仍会保存空CSV，但不生成空白PDF。
# ------------------------------------------------------------

plot_go_slim_enrichment <- function(
  enrichment_table,
  file_name,
  plot_title
) {
  plot_file <- file.path(GO_DIR, file_name)

  # 若本次没有富集条目，删除同名旧图，避免旧PDF残留。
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

  # p.adjust可能非常接近0。
  # pmax避免-log10(0)得到Inf，从而保证图片可以正常绘制。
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
# 5. 对一套模块归属运行GO Slim富集
#
# 为什么背景包含grey？
# 背景应代表“有机会被分到模块并被检测到”的全部建网基因。
# grey基因虽然没有被分配到可解释模块，但确实参加了建网，
# 因此必须留在背景中。
#
# 为什么不检验grey？
# grey只是未分配基因的集合，不是一个生物学共表达模块，
# 所以它不应作为待解释的目标模块。
#
# 为什么GO背景还要进一步缩小？
# enrichGO只能使用具有GO Slim注释的GID。
# 因而先以全部建网基因为初始背景，
# 再把实际检验universe限定为具有GO Slim注释的基因。
# ------------------------------------------------------------

run_one_go_branch <- function(
  module_table,
  branch_name
) {
  # 为模块表增加数据库使用的GID，不修改原始gene_name列。
  module_table$GID <- go_to_msu_gid(module_table$gene_name)

  # 初始背景包含模块表中的全部建网基因，包括grey。
  background_gid <- unique(module_table$GID)

  # valid_gid是注释数据库能够识别的建网基因。
  # intersect保留background_gid中的原有顺序。
  valid_gid <- intersect(
    background_gid,
    AnnotationDbi::keys(orgdb, keytype = "GID")
  )

  if (length(valid_gid) == 0L) {
    stop(branch_name, "没有建网基因能映射到水稻GID")
  }

  # 一条GID可能对应多个GO条目，所以select会产生多行。
  # 去掉缺失条目后再unique，保留唯一的GID-GO-ONTOLOGY组合。
  go_map <- AnnotationDbi::select(
    orgdb,
    keys = valid_gid,
    columns = c("GO", "ONTOLOGY"),
    keytype = "GID"
  )

  go_map <- unique(
    go_map[
      !is.na(go_map$GO) & go_map$GO != "",
      c("GID", "GO", "ONTOLOGY")
    ]
  )

  # 只有真正具有GO Slim注释的基因才能进入enrichGO的universe。
  go_background <- unique(go_map$GID)

  if (length(go_background) == 0L) {
    stop(branch_name, "没有建网基因具有GO Slim注释")
  }

  # 映射率的分母仍是全部建网基因，包括不能被数据库识别的基因。
  # 这样可以真实反映注释覆盖率，而不会人为抬高比例。
  go_mapping_percent <- 100 *
    length(go_background) /
    length(background_gid)

  if (go_mapping_percent < 50) {
    warning(
      branch_name,
      "的GO Slim注释覆盖率低于50%，请谨慎解释富集结果"
    )
  }

  # unique保留模块在模块表中第一次出现的顺序。
  # setdiff只排除grey，不改变其余模块的顺序。
  module_names <- setdiff(
    unique(module_table$module),
    "grey"
  )

  go_tables <- list()

  for (module_name in module_names) {
    module_gid <- unique(
      module_table$GID[
        module_table$module == module_name
      ]
    )

    # 目标基因也只能使用有GO Slim注释的GID。
    module_go_gid <- intersect(
      module_gid,
      go_background
    )

    # 参数与原Step19C完全相同。
    # ont="ALL"同时检验BP、CC和MF；
    # p.adjust由clusterProfiler在当前模块内部按BH方法计算。
    go_result <- clusterProfiler::enrichGO(
      gene = module_go_gid,
      universe = go_background,
      OrgDb = orgdb,
      keyType = "GID",
      ont = "ALL",
      pAdjustMethod = "BH",
      pvalueCutoff = P_ADJUST_CUTOFF,
      qvalueCutoff = 0.20,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE,
      readable = FALSE
    )

    go_table <- as.data.frame(go_result)

    # 空结果不加入长表；该分支最终仍会写出一个空CSV。
    if (nrow(go_table) > 0L) {
      go_table$module <- module_name
      go_table$branch <- branch_name
      go_tables[[module_name]] <- go_table
    }
  }

  go_table <- if (length(go_tables) == 0L) {
    data.frame()
  } else {
    do.call(rbind, go_tables)
  }

  # 保存显著富集条目。
  write.csv(
    go_table,
    file.path(
      GO_DIR,
      paste0("GO_Slim_enrichment_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  # 保存所有有效的GID-GO Slim对应关系，便于核对注释来源。
  write.csv(
    go_map,
    file.path(
      GO_DIR,
      paste0("MSU_to_GO_Slim_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  go_mapping_summary <- data.frame(
    branch = branch_name,
    network_genes = length(background_gid),
    GID_recognized = length(valid_gid),
    GO_Slim_annotated_genes = length(go_background),
    GO_Slim_mapping_percent = round(go_mapping_percent, 2)
  )

  write.csv(
    go_mapping_summary,
    file.path(
      GO_DIR,
      paste0(
        "GO_Slim_annotation_mapping_summary_",
        branch_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  plot_go_slim_enrichment(
    go_table,
    paste0("GO_Slim_enrichment_", branch_name, ".pdf"),
    paste0("GO Slim富集 | ", branch_name)
  )

  # 返回值同时进入go_results，并单独保存为RDS。
  list(
    GO = go_table,
    GO_map = go_map,
    summary = go_mapping_summary
  )
}

# ------------------------------------------------------------
# 6. 分别分析MEs和hMEs两套基因模块归属
#
# 两套结果来自同一个网络，但Step19分别重新计算了kME并允许
# reassign_modules=TRUE，因此个别基因可能属于不同模块。
# 两个分支必须分别运行，不能只复制一套GO结果。
# ------------------------------------------------------------

go_MEs <- run_one_go_branch(
  module_table = modules_MEs,
  branch_name = "MEs_primary"
)

go_hMEs <- run_one_go_branch(
  module_table = modules_hMEs,
  branch_name = "hMEs_sensitivity"
)

go_results <- list(
  MEs = go_MEs,
  hMEs = go_hMEs
)

saveRDS(
  go_results,
  file.path(GO_DIR, "GO_Slim_enrichment_results.rds")
)

cat("\nStep19C.03完成：水稻模块GO Slim富集\n")

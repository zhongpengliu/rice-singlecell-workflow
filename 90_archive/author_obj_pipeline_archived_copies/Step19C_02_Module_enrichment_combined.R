# ============================================================
# Step 19C.02：模块GO Slim和KEGG富集
#
# 回答的问题：
# “每个共表达模块可能参与什么生物学过程？”
#
# 两条分析路线：
# LOC-Os基因 → LOC_Os（GID）→ GO Slim
# LOC-Os基因 → LOC_Os（GID）→ RAP ID → KEGG
#
# 注意：
# 这里使用的org.Osativa.eg.db来自2019年自建数据库，
# 它包含GO Slim，不是完整的2026年GO注释。
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Osativa.eg.db)
  library(ggplot2)
})

required_objects <- c(
  "modules_MEs",
  "modules_hMEs",
  "ENRICH_DIR"
)

if (!all(vapply(required_objects, exists, logical(1)))) {
  stop("请先运行Step19C_00_Prepare_inputs.R")
}

# ------------------------------------------------------------
# 1. 检查水稻注释数据库
#
# GID：MSU基因ID，例如LOC_Os01g01010。
# RAP：RAP-DB基因ID，例如Os01g0100100。
# ------------------------------------------------------------

orgdb <- org.Osativa.eg.db

required_keytypes <- c("GID", "RAP")

if (!all(required_keytypes %in% AnnotationDbi::keytypes(orgdb))) {
  stop(
    "当前org.Osativa.eg.db不包含GID和RAP键。",
    "请安装支持MSU与RAP转换的水稻注释包。"
  )
}

# 保存数据库自己记录的来源和版本，便于以后复现。
orgdb_metadata <- AnnotationDbi::metadata(orgdb)

write.csv(
  orgdb_metadata,
  file.path(ENRICH_DIR, "org.Osativa.eg.db_metadata.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. 基因ID转换函数
#
# Seurat会把feature名称中的下划线改成短横线：
# LOC_Os01g01010 → LOC-Os01g01010
#
# 水稻注释数据库使用原来的下划线格式，
# 所以这里只把开头的LOC-Os改回LOC_Os。
# ------------------------------------------------------------

to_msu_gid <- function(gene) {
  gene <- sub("\\.[0-9]+$", "", gene)
  sub("^LOC-Os", "LOC_Os", gene)
}

# ------------------------------------------------------------
# 3. 富集气泡图函数
#
# 每个模块最多显示TOP_TERMS个显著条目。
# 点的位置：-log10(FDR)，越靠右越显著。
# 点的大小：该条目中命中的模块基因数。
# ------------------------------------------------------------

plot_enrichment <- function(
  enrichment_table,
  file_name,
  plot_title
) {
  # 没有显著条目时只保留空CSV，不生成空白PDF。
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
      size = "命中基因数"
    ) +
    theme_bw(base_size = 10)

  ggsave(
    file.path(ENRICH_DIR, file_name),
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
# 4. 对一套模块归属运行富集
#
# module_table包含：
# gene_name：基因名。
# module   ：基因所属模块。
# grey     ：未分配基因。
#
# 富集背景必须是所有参与建网的基因，包括grey。
# 待检验目标只使用非grey模块。
# ------------------------------------------------------------

run_one_branch_enrichment <- function(
  module_table,
  branch_name
) {
  module_table$GID <- to_msu_gid(
    module_table$gene_name
  )

  # 全部建网基因是最初背景。
  background_gid <- unique(module_table$GID)

  # valid_gid：注释数据库能识别的建网基因。
  valid_gid <- intersect(
    background_gid,
    AnnotationDbi::keys(orgdb, keytype = "GID")
  )

  if (length(valid_gid) == 0L) {
    stop(branch_name, "没有建网基因能映射到水稻GID")
  }

  # ----------------------------------------------------------
  # 4.1 建立GID → GO Slim映射
  # ----------------------------------------------------------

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

  # 只有真正具有GO注释的基因才构成GO检验的有效背景。
  go_background <- unique(go_map$GID)

  if (length(go_background) == 0L) {
    stop(branch_name, "没有建网基因具有GO Slim注释")
  }

  # ----------------------------------------------------------
  # 4.2 建立GID → RAP映射，供KEGG使用
  # ----------------------------------------------------------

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

  background_rap <- unique(id_map$RAP)

  # 计算映射率。低于50%时仍继续，但给出警告。
  go_mapping_percent <- 100 *
    length(go_background) /
    length(background_gid)

  rap_mapping_percent <- 100 *
    length(unique(id_map$GID)) /
    length(background_gid)

  if (go_mapping_percent < 50) {
    warning(
      branch_name,
      "的GO Slim注释覆盖率低于50%，请谨慎解释结果"
    )
  }

  if (rap_mapping_percent < 50) {
    warning(
      branch_name,
      "的MSU到RAP映射率低于50%，请谨慎解释KEGG结果"
    )
  }

  # ----------------------------------------------------------
  # 4.3 逐个模块进行GO Slim和KEGG富集
  # ----------------------------------------------------------

  module_names <- setdiff(
    unique(module_table$module),
    "grey"
  )

  go_tables <- list()
  kegg_tables <- list()
  kegg_errors <- character()

  for (module_name in module_names) {
    module_gid <- unique(
      module_table$GID[
        module_table$module == module_name
      ]
    )

    # GO只使用有GO注释的模块基因。
    module_go_gid <- intersect(
      module_gid,
      go_background
    )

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

    if (nrow(go_table) > 0L) {
      go_table$module <- module_name
      go_table$branch <- branch_name
      go_tables[[module_name]] <- go_table
    }

    # KEGG需要联网。
    # 网络失败时记录错误，但不影响GO和后续模块。
    if (RUN_KEGG) {
      module_rap <- unique(
        id_map$RAP[id_map$GID %in% module_gid]
      )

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

  # 把各模块结果合成两张长表。
  go_table <- if (length(go_tables) == 0L) {
    data.frame()
  } else {
    do.call(rbind, go_tables)
  }

  kegg_table <- if (length(kegg_tables) == 0L) {
    data.frame()
  } else {
    do.call(rbind, kegg_tables)
  }

  # ----------------------------------------------------------
  # 4.4 保存表格、映射率和图片
  # ----------------------------------------------------------

  write.csv(
    go_table,
    file.path(
      ENRICH_DIR,
      paste0("GO_Slim_enrichment_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  write.csv(
    kegg_table,
    file.path(
      ENRICH_DIR,
      paste0("KEGG_enrichment_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  write.csv(
    go_map,
    file.path(
      ENRICH_DIR,
      paste0("MSU_to_GO_Slim_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  write.csv(
    id_map,
    file.path(
      ENRICH_DIR,
      paste0("MSU_to_RAP_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  mapping_summary <- data.frame(
    branch = branch_name,
    network_genes = length(background_gid),
    GID_recognized = length(valid_gid),
    GO_Slim_annotated_genes = length(go_background),
    GO_Slim_mapping_percent = round(go_mapping_percent, 2),
    RAP_ID_mapped = length(unique(id_map$GID)),
    RAP_mapping_percent = round(rap_mapping_percent, 2)
  )

  write.csv(
    mapping_summary,
    file.path(
      ENRICH_DIR,
      paste0("annotation_mapping_summary_", branch_name, ".csv")
    ),
    row.names = FALSE
  )

  if (length(kegg_errors) > 0L) {
    writeLines(
      paste(
        names(kegg_errors),
        kegg_errors,
        sep = ": "
      ),
      file.path(
        ENRICH_DIR,
        paste0("KEGG_errors_", branch_name, ".txt")
      )
    )
  }

  plot_enrichment(
    go_table,
    paste0("GO_Slim_enrichment_", branch_name, ".pdf"),
    paste0("GO Slim富集 | ", branch_name)
  )

  plot_enrichment(
    kegg_table,
    paste0("KEGG_enrichment_", branch_name, ".pdf"),
    paste0("KEGG富集 | ", branch_name)
  )

  list(
    GO = go_table,
    KEGG = kegg_table,
    GO_map = go_map,
    MSU_to_RAP = id_map,
    summary = mapping_summary
  )
}

# ------------------------------------------------------------
# 5. 分别运行MEs和hMEs两套模块归属
#
# 两套模块来自同一个网络，但Step19分别运行过基因重分配，
# 因此某些基因可能改变模块归属，需要分别分析。
# ------------------------------------------------------------

enrichment_MEs <- run_one_branch_enrichment(
  module_table = modules_MEs,
  branch_name = "MEs_primary"
)

enrichment_hMEs <- run_one_branch_enrichment(
  module_table = modules_hMEs,
  branch_name = "hMEs_sensitivity"
)

enrichment_results <- list(
  MEs = enrichment_MEs,
  hMEs = enrichment_hMEs
)

saveRDS(
  enrichment_results,
  file.path(ENRICH_DIR, "02_enrichment_results.rds")
)

cat("\nStep19C.02完成：模块GO Slim和KEGG富集\n")

# ============================================================
# Step 19C：hdWGCNA下游分析
#
# 输入：Step19最终对象、MEs/hMEs模块结果、作者marker
# 输出：
# 1. 模块 × 表型关联
# 2. 模块GO Slim/KEGG富集
# 3. 作者marker与模块的对应关系
# 4. 差异模块特征值（DME）分析
#
# 统计原则：
# - 组织差异的主结果使用未经Harmony校正的MEs。
# - hMEs在Step19中按tissue做过Harmony，仅作为敏感性结果。
# - 重复层面的组织DME以Rep1/Rep2为统计单位；细胞水平DME仅作探索。
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(ggplot2)
  library(limma)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Osativa.eg.db)
})

set.seed(1)

# ============================================================
# Step 19C.1：路径和参数
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

STEP19_DIR <- file.path(
  ROOT,
  "results/analysis_2026/step19_hdwgcna_author_arc_raw"
)

INPUT_RDS <- file.path(STEP19_DIR, "eight_organs_hdwgcna.rds")
ME_RDS <- file.path(
  STEP19_DIR,
  "expression_matrices/module_eigengenes_MEs_cells_by_modules.rds"
)
HME_RDS <- file.path(
  STEP19_DIR,
  "expression_matrices/module_eigengenes_hMEs_cells_by_modules.rds"
)
DUAL_KME_RDS <- file.path(
  STEP19_DIR,
  "tables/dual_kME_results_MEs_and_hMEs.rds"
)
MARKER_RDS <- file.path(
  ROOT,
  "results/step15_author_markers/author_markers.rds"
)

# 可选文件：第一列必须是sample，其余列必须是数值型性状。
# 文件不存在时仍可运行；脚本会分析组织哑变量并输出填写模板。
TRAIT_FILE <- file.path(ROOT, "metadata/step19c_sample_traits.csv")

OUT_DIR <- file.path(STEP19_DIR, "downstream_step19C")
TRAIT_DIR <- file.path(OUT_DIR, "01_module_trait")
ENRICH_DIR <- file.path(OUT_DIR, "02_enrichment")
MARKER_DIR <- file.path(OUT_DIR, "03_marker")
DME_DIR <- file.path(OUT_DIR, "04_DME")

for (path in c(OUT_DIR, TRAIT_DIR, ENRICH_DIR, MARKER_DIR, DME_DIR)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

WGCNA_NAME <- "eight_organs_arc_raw"
ORGANS <- c(
  "Culm", "Flag_Leaf", "Leaf", "Root",
  "SAM", "Tiller_Bud", "SP", "Spikelet"
)

P_ADJUST_CUTOFF <- 0.05
MIN_GS_SIZE <- 5L
MAX_GS_SIZE <- 500L
TOP_TERMS <- 10L
RUN_KEGG <- TRUE       # KEGG需要服务器能够访问KEGG数据库。
RUN_CELL_DME <- TRUE   # TRUE：另外运行hdWGCNA官方的细胞水平探索性DME。

# ============================================================
# Step 19C.2：读取并检查Step19结果
# ============================================================

input_files <- c(INPUT_RDS, ME_RDS, HME_RDS, DUAL_KME_RDS, MARKER_RDS)
if (any(!file.exists(input_files))) {
  stop("缺少输入文件：", paste(input_files[!file.exists(input_files)], collapse = ", "))
}

alldata <- readRDS(INPUT_RDS)
MEs <- as.data.frame(readRDS(ME_RDS), check.names = FALSE)
hMEs <- as.data.frame(readRDS(HME_RDS), check.names = FALSE)
dual_kME <- readRDS(DUAL_KME_RDS)
author_markers <- readRDS(MARKER_RDS)

# 同时读取最终对象内部的MEs/hMEs，排除外部RDS来自旧版本的可能。
if (is.null(alldata@misc[[WGCNA_NAME]])) {
  stop("最终对象中找不到hdWGCNA实验：", WGCNA_NAME)
}
if (is.null(alldata@misc[[WGCNA_NAME]]$hMEs)) {
  stop("最终对象中没有hMEs，请重新完成Step19")
}
if (is.null(alldata@misc[[WGCNA_NAME]]$dual_kME_results)) {
  stop("最终对象中没有dual_kME_results，请重新完成Step19")
}
if (!isTRUE(all.equal(
  dual_kME,
  alldata@misc[[WGCNA_NAME]]$dual_kME_results,
  check.attributes = TRUE
))) {
  stop("外部dual_kME RDS与最终Step19对象不一致，请清理旧文件并重新完成Step19")
}
object_MEs <- as.data.frame(
  GetMEs(alldata, harmonized = FALSE, wgcna_name = WGCNA_NAME),
  check.names = FALSE
)
object_hMEs <- as.data.frame(
  GetMEs(alldata, harmonized = TRUE, wgcna_name = WGCNA_NAME),
  check.names = FALSE
)
if (!isTRUE(all.equal(MEs, object_MEs, check.attributes = TRUE)) ||
    !isTRUE(all.equal(hMEs, object_hMEs, check.attributes = TRUE))) {
  stop("外部MEs/hMEs RDS与最终Step19对象不一致，请清理旧文件并重新完成Step19")
}
rm(object_MEs, object_hMEs)

metadata <- alldata[[]]
required_metadata <- c("sample", "tissue", "cell_type")
missing_metadata <- setdiff(required_metadata, colnames(metadata))
if (length(missing_metadata) > 0L) {
  stop("Step19对象缺少metadata列：", paste(missing_metadata, collapse = ", "))
}
if (anyNA(metadata[, required_metadata, drop = FALSE])) {
  stop("sample、tissue或cell_type中存在NA")
}
if (!setequal(unique(as.character(metadata$tissue)), ORGANS)) {
  stop("Step19对象中的tissue与预期8个器官不一致")
}
if (!setequal(rownames(MEs), rownames(metadata)) ||
    !setequal(rownames(hMEs), rownames(metadata))) {
  stop("MEs/hMEs中的细胞与Step19对象不一致")
}

# 按MEs的细胞顺序排列metadata和hMEs。
metadata <- metadata[rownames(MEs), , drop = FALSE]
hMEs <- hMEs[rownames(MEs), , drop = FALSE]

modules_MEs <- dual_kME$MEs$modules
modules_hMEs <- dual_kME$hMEs$modules
required_module_columns <- c("gene_name", "module", "color")
if (!all(required_module_columns %in% colnames(modules_MEs)) ||
    !all(required_module_columns %in% colnames(modules_hMEs))) {
  stop("dual_kME结果缺少gene_name、module或color列")
}

modules_MEs$module <- as.character(modules_MEs$module)
modules_hMEs$module <- as.character(modules_hMEs$module)
if (anyDuplicated(modules_MEs$gene_name) || anyDuplicated(modules_hMEs$gene_name)) {
  stop("模块表中gene_name重复")
}
if (!setequal(modules_MEs$gene_name, modules_hMEs$gene_name)) {
  stop("MEs与hMEs模块表的建网基因背景不一致")
}
if (!setequal(colnames(MEs), colnames(hMEs))) {
  stop("MEs与hMEs的模块列不一致")
}

# GetMEs通常包含grey；grey不是生物学模块，在下游分析前明确排除。
real_modules <- setdiff(colnames(MEs), "grey")
if (length(real_modules) == 0L) stop("没有可用于下游分析的非grey模块")
if (!setequal(real_modules, setdiff(unique(modules_MEs$module), "grey")) ||
    !setequal(real_modules, setdiff(unique(modules_hMEs$module), "grey"))) {
  stop("MEs/hMEs的模块列与dual_kME模块表不一致")
}
if (anyNA(MEs) || anyNA(hMEs) ||
    any(!is.finite(as.matrix(MEs))) || any(!is.finite(as.matrix(hMEs)))) {
  stop("MEs或hMEs中存在NA/Inf")
}

# 统一非grey模块顺序，便于不同结果之间直接比较。
MEs <- MEs[, real_modules, drop = FALSE]
hMEs <- hMEs[, real_modules, drop = FALSE]

cat("细胞数：", nrow(MEs), "\n")
cat("非grey模块数：", length(real_modules), "\n")
print(table(metadata$tissue, metadata$sample))

# ============================================================
# Step 19C.3：按生物学重复计算平均MEs/hMEs
#
# 一个样本（Rep1或Rep2）是一行；模块是一列。
# 这些样本均值用于模块-表型相关及重复层面的组织DME主分析。
# ============================================================

sample_MEs <- aggregate(
  MEs,
  by = list(
    sample = as.character(metadata$sample),
    tissue = as.character(metadata$tissue)
  ),
  FUN = mean
)

sample_hMEs <- aggregate(
  hMEs,
  by = list(
    sample = as.character(metadata$sample),
    tissue = as.character(metadata$tissue)
  ),
  FUN = mean
)

sample_MEs$tissue <- factor(sample_MEs$tissue, levels = ORGANS)
sample_MEs <- sample_MEs[order(sample_MEs$tissue, sample_MEs$sample), ]
sample_MEs$tissue <- as.character(sample_MEs$tissue)

# 保证两张表中的样本顺序完全一致。
sample_hMEs <- sample_hMEs[match(sample_MEs$sample, sample_hMEs$sample), ]
stopifnot(identical(sample_MEs$sample, sample_hMEs$sample))

replicate_counts <- table(sample_MEs$tissue)
replicate_counts <- replicate_counts[ORGANS]
if (anyNA(replicate_counts) || any(replicate_counts != 2L)) {
  stop("每个器官应有Rep1和Rep2两个样本，请检查sample和tissue")
}

write.csv(sample_MEs, file.path(TRAIT_DIR, "sample_mean_MEs.csv"), row.names = FALSE)
write.csv(sample_hMEs, file.path(TRAIT_DIR, "sample_mean_hMEs.csv"), row.names = FALSE)

# 输出外部性状填写模板。不要在模板中填写tissue或sample的编码值。
trait_template <- sample_MEs[, c("sample", "tissue")]
trait_template$example_numeric_trait <- NA_real_
write.csv(
  trait_template,
  file.path(TRAIT_DIR, "sample_traits_template.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19C.4：模块 × 表型关联
#
# 组织是无顺序的8分类变量，不能直接编码为1到8后做相关。
# 这里为每个组织建立0/1哑变量，再与样本平均模块值做Pearson相关。
# 若TRAIT_FILE存在，其数值型性状也会一并加入。
# ============================================================

tissue_factor <- factor(sample_MEs$tissue, levels = ORGANS)
trait_matrix <- model.matrix(~ 0 + tissue_factor)
colnames(trait_matrix) <- paste0("tissue_", ORGANS)
rownames(trait_matrix) <- sample_MEs$sample

if (file.exists(TRAIT_FILE)) {
  external_traits <- read.csv(TRAIT_FILE, check.names = FALSE)

  if (!"sample" %in% colnames(external_traits)) {
    stop("TRAIT_FILE第一部分必须包含sample列")
  }
  if (anyDuplicated(external_traits$sample)) {
    stop("TRAIT_FILE中的sample不能重复")
  }

  trait_columns <- setdiff(colnames(external_traits), c("sample", "tissue"))
  if (length(trait_columns) == 0L) {
    stop("TRAIT_FILE除sample外至少需要一个数值型性状列")
  }
  if (!all(vapply(external_traits[, trait_columns, drop = FALSE], is.numeric, logical(1)))) {
    stop("TRAIT_FILE中的性状列必须全部为数值型")
  }
  if (any(trait_columns %in% colnames(trait_matrix))) {
    stop("TRAIT_FILE性状列不能与自动生成的tissue_*列重名")
  }

  external_traits <- external_traits[
    match(sample_MEs$sample, external_traits$sample),
    ,
    drop = FALSE
  ]
  if (anyNA(external_traits[, c("sample", trait_columns), drop = FALSE])) {
    stop("TRAIT_FILE缺少样本或含NA，请按照sample_traits_template.csv补齐")
  }
  if (any(!is.finite(as.matrix(external_traits[, trait_columns, drop = FALSE])))) {
    stop("TRAIT_FILE性状列中存在Inf或-Inf")
  }

  trait_matrix <- cbind(
    trait_matrix,
    as.matrix(external_traits[, trait_columns, drop = FALSE])
  )
}

# 删除没有变化的性状；常量与任何模块都无法计算相关性。
variable_trait <- apply(trait_matrix, 2, function(x) is.finite(sd(x)) && sd(x) > 0)
trait_matrix <- trait_matrix[, variable_trait, drop = FALSE]
write.csv(
  data.frame(sample = rownames(trait_matrix), trait_matrix, check.names = FALSE),
  file.path(TRAIT_DIR, "trait_matrix_used.csv"),
  row.names = FALSE
)

# 同一套计算分别用于MEs主结果和hMEs敏感性结果。
run_trait_correlation <- function(sample_module_table, result_name, plot_title) {
  module_values <- as.matrix(sample_module_table[, real_modules, drop = FALSE])
  rownames(module_values) <- sample_module_table$sample
  module_values <- module_values[rownames(trait_matrix), , drop = FALSE]

  correlation <- cor(module_values, trait_matrix, method = "pearson")
  p_value <- WGCNA::corPvalueStudent(correlation, nSamples = nrow(module_values))
  fdr <- matrix(
    p.adjust(as.vector(p_value), method = "BH"),
    nrow = nrow(p_value),
    dimnames = dimnames(p_value)
  )

  result <- as.data.frame(as.table(correlation), stringsAsFactors = FALSE)
  colnames(result) <- c("module", "trait", "correlation")
  result$p_value <- as.vector(p_value)
  result$FDR <- as.vector(fdr)
  result$n_samples <- nrow(module_values)
  result$significant <- result$FDR < P_ADJUST_CUTOFF

  write.csv(
    result,
    file.path(TRAIT_DIR, paste0("module_trait_", result_name, ".csv")),
    row.names = FALSE
  )

  result$label <- paste0(
    sprintf("%.2f", result$correlation),
    ifelse(result$FDR < 0.05, "*", "")
  )
  result$module <- factor(result$module, levels = rev(real_modules))

  plot <- ggplot(result, aes(x = trait, y = module, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-1, 1)
    ) +
    labs(
      title = plot_title,
      subtitle = "数值为Pearson r；* 表示BH-FDR < 0.05",
      x = "表型", y = "模块", fill = "Pearson r"
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(
    file.path(TRAIT_DIR, paste0("module_trait_", result_name, ".pdf")),
    plot,
    width = max(10, 0.75 * ncol(trait_matrix) + 5),
    height = max(6, 0.45 * length(real_modules) + 3),
    limitsize = FALSE
  )

  result
}

trait_MEs <- run_trait_correlation(
  sample_MEs,
  result_name = "MEs_primary",
  plot_title = "模块 × 表型 | MEs主结果"
)

trait_hMEs <- run_trait_correlation(
  sample_hMEs,
  result_name = "hMEs_sensitivity",
  plot_title = "模块 × 表型 | hMEs敏感性结果"
)

# ============================================================
# Step 19C.5：模块GO Slim/KEGG富集
#
# 当前org.Osativa.eg.db基于2019版GO Slim，不是完整的2026 GO注释。
# GO Slim：LOC-Os转回org.Osativa.eg.db使用的LOC_Os（GID）。
# KEGG：先由GID映射到RAP ID，再查询dosa数据库。
# 富集背景为全部建网基因，包括grey；grey本身不作为待解释模块。
# MEs和hMEs在Step19中分别做过基因重分配，因此分别运行。
# ============================================================

orgdb <- org.Osativa.eg.db
if (!all(c("GID", "RAP") %in% AnnotationDbi::keytypes(orgdb))) {
  stop(
    "当前org.Osativa.eg.db不含GID和RAP键。",
    "请安装支持MSU(GID)与RAP转换的水稻注释包。"
  )
}

# 保存注释数据库自身记录的版本和来源，便于以后复现富集结果。
orgdb_metadata <- AnnotationDbi::metadata(orgdb)
write.csv(
  orgdb_metadata,
  file.path(ENRICH_DIR, "org.Osativa.eg.db_metadata.csv"),
  row.names = FALSE
)

# 仅转换Seurat改写的MSU前缀，并去掉可能存在的转录本版本号。
to_msu_gid <- function(gene) {
  sub("^LOC-Os", "LOC_Os", sub("\\.[0-9]+$", "", gene))
}

plot_enrichment <- function(enrichment_table, file_name, plot_title) {
  if (nrow(enrichment_table) == 0L) return(invisible(NULL))

  top_table <- do.call(
    rbind,
    lapply(split(enrichment_table, enrichment_table$module), function(x) {
      head(x[order(x$p.adjust, -x$Count), , drop = FALSE], TOP_TERMS)
    })
  )
  top_table$minus_log10_FDR <- -log10(pmax(top_table$p.adjust, 1e-300))

  plot <- ggplot(
    top_table,
    aes(x = minus_log10_FDR, y = reorder(Description, minus_log10_FDR), size = Count)
  ) +
    geom_point(color = "#2C7FB8", alpha = 0.85) +
    facet_wrap(~ module, scales = "free_y", ncol = 2) +
    labs(
      title = plot_title,
      x = "-log10(BH-FDR)", y = NULL, size = "基因数"
    ) +
    theme_bw(base_size = 10)

  ggsave(
    file.path(ENRICH_DIR, file_name),
    plot,
    width = 14,
    height = max(8, 4 * ceiling(length(unique(top_table$module)) / 2)),
    limitsize = FALSE
  )
}

run_module_enrichment <- function(module_table, branch_name) {
  module_table$GID <- to_msu_gid(module_table$gene_name)
  background_gid <- unique(module_table$GID)
  valid_gid <- intersect(
    background_gid,
    AnnotationDbi::keys(orgdb, keytype = "GID")
  )
  if (length(valid_gid) == 0L) {
    stop(branch_name, "没有任何建网基因能映射到水稻GID")
  }

  go_map <- AnnotationDbi::select(
    orgdb,
    keys = valid_gid,
    columns = c("GO", "ONTOLOGY"),
    keytype = "GID"
  )
  go_map <- unique(
    go_map[!is.na(go_map$GO) & go_map$GO != "", c("GID", "GO", "ONTOLOGY")]
  )
  go_background <- unique(go_map$GID)
  if (length(go_background) == 0L) {
    stop(branch_name, "没有任何建网基因具有GO注释")
  }

  id_map <- AnnotationDbi::select(
    orgdb,
    keys = valid_gid,
    columns = "RAP",
    keytype = "GID"
  )
  id_map <- unique(
    id_map[!is.na(id_map$RAP) & id_map$RAP != "", c("GID", "RAP")]
  )
  background_rap <- unique(id_map$RAP)
  go_mapping_percent <- 100 * length(go_background) / length(background_gid)
  rap_mapping_percent <- 100 * length(unique(id_map$GID)) / length(background_gid)
  if (go_mapping_percent < 50) {
    warning(branch_name, "的GO Slim注释覆盖率低于50%，请谨慎解释富集结果")
  }
  if (rap_mapping_percent < 50) {
    warning(branch_name, "的MSU到RAP映射率低于50%，请谨慎解释KEGG结果")
  }

  module_names <- setdiff(unique(module_table$module), "grey")
  go_tables <- list()
  kegg_tables <- list()
  kegg_errors <- character()

  for (module_name in module_names) {
    module_gid <- unique(module_table$GID[module_table$module == module_name])
    module_go_gid <- intersect(module_gid, go_background)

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

    if (RUN_KEGG) {
      module_rap <- unique(id_map$RAP[id_map$GID %in% module_gid])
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

  go_table <- if (length(go_tables) == 0L) data.frame() else do.call(rbind, go_tables)
  kegg_table <- if (length(kegg_tables) == 0L) data.frame() else do.call(rbind, kegg_tables)

  write.csv(
    go_table,
    file.path(ENRICH_DIR, paste0("GO_Slim_enrichment_", branch_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    kegg_table,
    file.path(ENRICH_DIR, paste0("KEGG_enrichment_", branch_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    id_map,
    file.path(ENRICH_DIR, paste0("MSU_to_RAP_", branch_name, ".csv")),
    row.names = FALSE
  )
  write.csv(
    go_map,
    file.path(ENRICH_DIR, paste0("MSU_to_GO_Slim_", branch_name, ".csv")),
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
    file.path(ENRICH_DIR, paste0("annotation_mapping_summary_", branch_name, ".csv")),
    row.names = FALSE
  )

  if (length(kegg_errors) > 0L) {
    writeLines(
      paste(names(kegg_errors), kegg_errors, sep = ": "),
      file.path(ENRICH_DIR, paste0("KEGG_errors_", branch_name, ".txt"))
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

enrichment_MEs <- run_module_enrichment(modules_MEs, "MEs_primary")
enrichment_hMEs <- run_module_enrichment(modules_hMEs, "hMEs_sensitivity")

# ============================================================
# Step 19C.6：作者marker与模块的对应关系
#
# gene_seurat是LOC-Os格式，可直接与hdWGCNA模块表的gene_name匹配。
# 输出会保留未进入建网基因集和落在grey中的marker，避免信息丢失。
# ============================================================

marker_table <- author_markers$marker_table
required_marker_columns <- c("analysis_group", "celltype", "gene_seurat")
if (!all(required_marker_columns %in% colnames(marker_table))) {
  stop("作者marker表缺少analysis_group、celltype或gene_seurat列")
}
marker_table <- marker_table[marker_table$analysis_group %in% ORGANS, , drop = FALSE]

prepare_marker_map <- function(module_table, branch_name) {
  module_map <- module_table
  module_map$assigned_kME <- NA_real_

  # 从每个基因所属模块对应的kME列，提取该基因的assigned kME。
  for (module_name in unique(module_map$module)) {
    kme_column <- paste0("kME_", module_name)
    rows <- module_map$module == module_name
    if (kme_column %in% colnames(module_map)) {
      module_map$assigned_kME[rows] <- module_map[rows, kme_column]
    }
  }

  module_map <- module_map[, c(
    "gene_name", "module", "color", "assigned_kME"
  )]
  result <- merge(
    marker_table,
    module_map,
    by.x = "gene_seurat",
    by.y = "gene_name",
    all.x = TRUE,
    sort = FALSE
  )
  result$branch <- branch_name
  result$status <- ifelse(
    is.na(result$module),
    "not_used_in_network",
    ifelse(result$module == "grey", "grey", "assigned_module")
  )
  result
}

marker_map <- rbind(
  prepare_marker_map(modules_MEs, "MEs_primary"),
  prepare_marker_map(modules_hMEs, "hMEs_sensitivity")
)

write.csv(
  marker_map,
  file.path(MARKER_DIR, "author_markers_to_modules.csv"),
  row.names = FALSE
)

marker_summary <- as.data.frame(
  table(marker_map$branch, marker_map$status),
  stringsAsFactors = FALSE
)
colnames(marker_summary) <- c("branch", "status", "marker_records")
write.csv(
  marker_summary,
  file.path(MARKER_DIR, "author_marker_mapping_summary.csv"),
  row.names = FALSE
)

# 用Fisher精确检验判断每个MEs模块是否富集某一“器官 | 细胞类型”marker集。
# 作者的许多细胞类型只有一个marker，因此该结果主要用于定位，不宜单独定论。
marker_table$marker_set <- paste(
  marker_table$analysis_group,
  marker_table$celltype,
  sep = " | "
)
marker_sets <- split(marker_table$gene_seurat, marker_table$marker_set)
network_background <- unique(modules_MEs$gene_name)
marker_sets <- lapply(marker_sets, function(x) intersect(unique(x), network_background))
marker_sets <- marker_sets[lengths(marker_sets) > 0L]
if (length(marker_sets) == 0L) {
  stop("作者marker中没有基因进入MEs建网背景，无法进行marker模块检验")
}

marker_tests <- list()
test_number <- 1L

for (module_name in real_modules) {
  module_genes <- unique(modules_MEs$gene_name[modules_MEs$module == module_name])

  for (marker_set_name in names(marker_sets)) {
    current_markers <- marker_sets[[marker_set_name]]
    overlap <- intersect(module_genes, current_markers)
    a <- length(overlap)
    b <- length(module_genes) - a
    c <- length(current_markers) - a
    d <- length(network_background) - a - b - c

    fisher_result <- fisher.test(
      matrix(c(a, b, c, d), nrow = 2),
      alternative = "greater"
    )

    marker_tests[[test_number]] <- data.frame(
      module = module_name,
      marker_set = marker_set_name,
      module_genes = length(module_genes),
      markers_in_background = length(current_markers),
      overlap_genes = a,
      overlap_gene_names = paste(overlap, collapse = ";"),
      odds_ratio = unname(fisher_result$estimate),
      p_value = fisher_result$p.value,
      stringsAsFactors = FALSE
    )
    test_number <- test_number + 1L
  }
}

marker_enrichment <- do.call(rbind, marker_tests)
marker_enrichment$FDR <- p.adjust(marker_enrichment$p_value, method = "BH")
write.csv(
  marker_enrichment,
  file.path(MARKER_DIR, "author_marker_set_enrichment_MEs.csv"),
  row.names = FALSE
)

marker_plot_data <- marker_enrichment[marker_enrichment$overlap_genes > 0L, ]
if (nrow(marker_plot_data) > 0L) {
  marker_plot <- ggplot(
    marker_plot_data,
    aes(x = module, y = marker_set, size = overlap_genes, color = -log10(pmax(FDR, 1e-300)))
  ) +
    geom_point(alpha = 0.85) +
    scale_color_viridis_c() +
    labs(
      title = "作者marker与MEs模块的重叠",
      x = "模块", y = "器官 | 细胞类型",
      size = "重叠marker数", color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 10)

  ggsave(
    file.path(MARKER_DIR, "author_marker_module_overlap.pdf"),
    marker_plot,
    width = 12,
    height = max(8, 0.28 * length(unique(marker_plot_data$marker_set)) + 3),
    limitsize = FALSE
  )
}

# ============================================================
# Step 19C.7：重复层面的组织DME（主结果）
#
# limma以16个Rep样本为统计单位。
# 每个器官与其余7个器官的平均值比较，正ME_difference表示该器官模块值更高。
# 每个器官只有两个重复，因此统计功效有限，需结合效应量和重复一致性解释。
# ============================================================

run_sample_DME <- function(sample_module_table, result_name, plot_title) {
  tissue <- factor(sample_module_table$tissue, levels = ORGANS)
  design <- model.matrix(~ 0 + tissue)
  colnames(design) <- ORGANS

  contrast_text <- vapply(ORGANS, function(organ) {
    other_organs <- setdiff(ORGANS, organ)
    paste0(organ, "-(", paste(other_organs, collapse = "+"), ")/", length(other_organs))
  }, character(1))

  contrasts <- limma::makeContrasts(
    contrasts = contrast_text,
    levels = design
  )
  colnames(contrasts) <- ORGANS

  expression <- t(as.matrix(sample_module_table[, real_modules, drop = FALSE]))
  fit <- limma::lmFit(expression, design)
  fit <- limma::contrasts.fit(fit, contrasts)
  fit <- limma::eBayes(fit)

  result_list <- lapply(ORGANS, function(organ) {
    result <- limma::topTable(
      fit,
      coef = organ,
      number = Inf,
      sort.by = "none"
    )
    result$module <- rownames(result)
    result$tissue <- organ
    result$comparison <- paste0(organ, " vs mean(other 7 tissues)")
    result
  })
  result <- do.call(rbind, result_list)
  rownames(result) <- NULL
  colnames(result)[colnames(result) == "logFC"] <- "ME_difference"
  colnames(result)[colnames(result) == "adj.P.Val"] <- "FDR_within_tissue"
  result$FDR_global <- p.adjust(result$P.Value, method = "BH")
  result$direction <- ifelse(result$ME_difference > 0, "higher", "lower")

  write.csv(
    result,
    file.path(DME_DIR, paste0("sample_level_DME_", result_name, ".csv")),
    row.names = FALSE
  )

  result$label <- ifelse(result$FDR_within_tissue < 0.05, "*", "")
  result$module <- factor(result$module, levels = rev(real_modules))
  result$tissue <- factor(result$tissue, levels = ORGANS)

  plot <- ggplot(result, aes(x = tissue, y = module, fill = ME_difference)) +
    geom_tile(color = "white") +
    geom_text(aes(label = label), size = 4) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    labs(
      title = plot_title,
      subtitle = "每个器官 vs 其余7个器官均值；* 表示该器官内BH-FDR < 0.05",
      x = "器官", y = "模块", fill = "ME差值"
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(
    file.path(DME_DIR, paste0("sample_level_DME_", result_name, ".pdf")),
    plot,
    width = 12,
    height = max(6, 0.45 * length(real_modules) + 3),
    limitsize = FALSE
  )

  result
}

dme_sample_MEs <- run_sample_DME(
  sample_MEs,
  result_name = "MEs_primary",
  plot_title = "样本层组织DME | MEs主结果"
)

dme_sample_hMEs <- run_sample_DME(
  sample_hMEs,
  result_name = "hMEs_sensitivity",
  plot_title = "样本层组织DME | hMEs敏感性结果"
)

# ============================================================
# Step 19C.8：hdWGCNA官方细胞水平DME（探索性结果）
#
# FindAllDMEs逐组进行“该组 vs 其余全部细胞”的Wilcoxon检验。
# 它把细胞当作独立观测，不建模Rep1/Rep2，所以不能替代上面的样本层结果。
# 函数内部还会先把负ME/hME截断为0，因此其avg_log2FC不同于上面的ME均值差。
# hMEs结果还受到按tissue做Harmony的影响，只用于敏感性比较。
# ============================================================

if (RUN_CELL_DME) {
  group_sizes <- c(
    table(metadata$tissue),
    table(metadata$cell_type)
  )
  if (any(group_sizes < 3L)) {
    stop("存在少于3个细胞的tissue或cell_type，无法运行FindAllDMEs")
  }

  dme_cell_results <- list(
    tissue_MEs = hdWGCNA::FindAllDMEs(
      alldata,
      group.by = "tissue",
      features = "MEs",
      harmonized = FALSE,
      wgcna_name = WGCNA_NAME,
      test.use = "wilcox",
      only.pos = FALSE,
      logfc.threshold = 0,
      min.pct = 0,
      verbose = FALSE
    ),
    tissue_hMEs = hdWGCNA::FindAllDMEs(
      alldata,
      group.by = "tissue",
      features = "MEs",
      harmonized = TRUE,
      wgcna_name = WGCNA_NAME,
      test.use = "wilcox",
      only.pos = FALSE,
      logfc.threshold = 0,
      min.pct = 0,
      verbose = FALSE
    ),
    cell_type_MEs = hdWGCNA::FindAllDMEs(
      alldata,
      group.by = "cell_type",
      features = "MEs",
      harmonized = FALSE,
      wgcna_name = WGCNA_NAME,
      test.use = "wilcox",
      only.pos = FALSE,
      logfc.threshold = 0,
      min.pct = 0,
      verbose = FALSE
    ),
    cell_type_hMEs = hdWGCNA::FindAllDMEs(
      alldata,
      group.by = "cell_type",
      features = "MEs",
      harmonized = TRUE,
      wgcna_name = WGCNA_NAME,
      test.use = "wilcox",
      only.pos = FALSE,
      logfc.threshold = 0,
      min.pct = 0,
      verbose = FALSE
    )
  )

  for (result_name in names(dme_cell_results)) {
    write.csv(
      dme_cell_results[[result_name]],
      file.path(DME_DIR, paste0("exploratory_cell_level_DME_", result_name, ".csv")),
      row.names = FALSE
    )
  }
  saveRDS(
    dme_cell_results,
    file.path(DME_DIR, "exploratory_cell_level_DME_all.rds")
  )
} else {
  dme_cell_results <- NULL
}

# ============================================================
# Step 19C.9：保存结果合集和软件版本
# ============================================================

downstream_results <- list(
  module_trait = list(MEs = trait_MEs, hMEs = trait_hMEs),
  enrichment = list(MEs = enrichment_MEs, hMEs = enrichment_hMEs),
  marker_map = marker_map,
  marker_enrichment_MEs = marker_enrichment,
  sample_level_DME = list(MEs = dme_sample_MEs, hMEs = dme_sample_hMEs),
  exploratory_cell_level_DME = dme_cell_results
)

saveRDS(downstream_results, file.path(OUT_DIR, "step19C_downstream_results.rds"))
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

cat("\nStep19C完成。\n")
cat("主结果：MEs；hMEs仅作为敏感性结果。\n")
cat("结果目录：", OUT_DIR, "\n")

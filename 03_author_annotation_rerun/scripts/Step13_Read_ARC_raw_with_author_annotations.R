# ============================================================
# Step 13：按作者保留的细胞读取Cell Ranger ARC raw数据，并沿用作者注释
# 第一部分：提取作者细胞ID、组织、样本及细胞类型。
# 第二部分：按样本 + barcode筛选你的矩阵，加入作者注释并标准化。
# 该obj包含8个器官、16个样本；不包含另外3个时期。
# 输入使用ARC raw RNA counts；沿用作者细胞集合，不再追加MAD或双胞过滤。
# cluster_names是细胞类型名称，final_id2是作者编号。
# obj中的细胞注释不等于marker基因表，本脚本不推断marker基因。
# raw包含空液滴，只有作者选定的barcode会进入Seurat对象。
# 任一样本未达到100%匹配时停止，避免保存不完整的最终列表。
# ============================================================

library(Seurat)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step13_author_cells_arc_raw")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 第一部分：从作者obj提取信息
# ============================================================

obj <- readRDS(file.path(ROOT, "zuozhe/GSE232863_scRNA_omics.Rds"))
meta <- obj[[]]
stopifnot(all(c("sample", "tissue", "cluster_names", "final_id2",
                "nCount_RNA", "nFeature_RNA") %in% colnames(meta)))

# 作者的样本名 -> 你自己的样本目录名，明确对应，避免跨样本匹配。
sample_map <- c(
  ST_1 = "Culm_Rep1", ST_2 = "Culm_Rep2",
  Flag_1 = "Flag_Leaf_Rep1", Flag_2 = "Flag_Leaf_Rep2",
  leaf_1 = "Leaf_Rep1", leaf_2 = "Leaf_Rep2",
  Root_1 = "Root_Rep1", Root_2 = "Root_Rep2",
  SAM_1 = "SAM_Rep1", SAM_2 = "SAM_Rep2",
  Bud_21 = "Tiller_Bud_Rep1", Bud_22 = "Tiller_Bud_Rep2",
  SP_1 = "SP_Rep1", SP_2 = "SP_Rep2",
  Seed_31 = "Spikelet_Rep1", Seed_32 = "Spikelet_Rep2"
)

author_table <- data.frame(
  author_cell_id = rownames(meta),
  author_sample = as.character(meta$sample),
  sample = unname(sample_map[as.character(meta$sample)]),
  author_tissue = as.character(meta$tissue),
  author_cell_type = as.character(meta$cluster_names),
  cell_type = as.character(meta$cluster_names),
  author_cluster_id = as.character(meta$final_id2),
  author_nFeature_RNA = meta$nFeature_RNA,
  author_nCount_RNA = meta$nCount_RNA,
  stringsAsFactors = FALSE
)

# 其他作者聚类/注释字段也原样保留，统一加author_前缀，避免混淆。
annotation_columns <- intersect(
  c("cluster", "seurat_clusters", "tissue_cluster", "tissue_cluster_names",
    "wsnn_res.0.1"),
  colnames(meta)
)
author_labels <- meta[, annotation_columns, drop = FALSE]
colnames(author_labels) <- paste0("author_", annotation_columns)
author_table <- cbind(author_table, author_labels)
# 完整作者metadata另存一份，可查询其他原始字段。
saveRDS(meta, file.path(OUT_DIR, "author_metadata.rds"))
if (anyNA(author_table$sample)) stop("作者样本名未完全对应，请检查sample_map")
if (anyNA(author_table$cell_type) || any(author_table$cell_type == "")) {
  stop("作者cluster_names中存在缺失注释，请先检查")
}

# 提取16位10x barcode及其-1等后缀，去掉合并对象增加的前后缀。
# 此表保留作者后缀；第二部分仅在同一样本内核对输入后缀差异。
author_table$barcode <- sub(
  "^.*?([ACGT]{16}-[0-9]+).*$", "\\1",
  author_table$author_cell_id, perl = TRUE
)
if (!all(grepl("^[ACGT]{16}-[0-9]+$", author_table$barcode))) {
  stop("部分作者细胞ID不是预期的10x barcode格式，请查看author_cell_id")
}
if (anyDuplicated(paste(author_table$sample, author_table$barcode, sep = "|"))) {
  stop("同一样本提取出重复barcode，不能唯一匹配，请核对作者细胞ID")
}

write.csv(author_table, file.path(OUT_DIR, "author_cell_annotations.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
saveRDS(author_table, file.path(OUT_DIR, "author_cell_annotations.rds"))
print(head(author_table))
rm(obj, meta, author_labels)
gc()

# ============================================================
# 第二部分：读取你的数据，按作者细胞筛选并加入注释
# 可单独运行本部分：保留顶部library、ROOT、OUT_DIR设置即可。
# ============================================================

author_table <- readRDS(file.path(OUT_DIR, "author_cell_annotations.rds"))
samples <- unique(author_table$sample)
annotated_list <- list()
match_tables <- list()
cell_annotation_tables <- list()

for (sample in samples) {
  cat("\n==========", sample, "==========\n")

  # 读取Cell Ranger ARC的raw矩阵，只提取RNA Gene Expression计数。
  input_h5 <- file.path(
    ROOT, "results/cellranger_arc", sample,
    "outs/raw_feature_bc_matrix.h5"
  )
  if (!file.exists(input_h5)) stop(sample, " 缺少输入：", input_h5)
  x <- Read10X_h5(input_h5)
  if (is.list(x)) x <- x[["Gene Expression"]]
  if (is.null(x)) stop(sample, " 缺少Gene Expression矩阵")
  if (anyDuplicated(colnames(x))) stop(sample, " 输入barcode存在重复")
  input_cells <- ncol(x)

  # 只在当前样本内匹配；先尝试完整barcode，保留正确的重复对应关系。
  annotation <- author_table[author_table$sample == sample, , drop = FALSE]
  input_barcode <- colnames(x)
  hit <- match(annotation$barcode, colnames(x))
  exact_matches <- sum(!is.na(hit))
  match_method <- "完整barcode"

  # 作者Flag_1/Flag_2分别用-2/-3，当前输入均为-1。
  # 对这种后缀差异，只在当前样本内按16位序列匹配。
  # 两侧必须各有一个后缀，且16位序列唯一；多GEM或重名时不能忽略后缀。
  if (exact_matches < nrow(annotation)) {
    if (!all(grepl("^[ACGT]{16}-[0-9]+$", input_barcode))) {
      stop(sample, " 输入barcode格式与预期不同，请先检查原始列名")
    }
    author_suffix <- unique(sub("^[ACGT]{16}", "", annotation$barcode))
    input_suffix <- unique(sub("^[ACGT]{16}", "", input_barcode))
    if (length(author_suffix) == 1 && length(input_suffix) == 1 &&
        author_suffix != input_suffix) {
      author_sequence <- substr(annotation$barcode, 1, 16)
      input_sequence <- substr(input_barcode, 1, 16)
      if (anyDuplicated(author_sequence) || anyDuplicated(input_sequence)) {
        stop(sample, " 16位序列存在重复，不能忽略后缀匹配")
      }
      hit <- match(author_sequence, input_sequence)
      match_method <- "同一样本16位序列（后缀不同）"
      cat("barcode后缀：作者", author_suffix, "；输入", input_suffix, "\n")
    }
  }
  matched <- !is.na(hit)

  # 记录没有匹配到的作者细胞，不凭空补入矩阵。
  write.csv(annotation[!matched, , drop = FALSE],
            file.path(OUT_DIR, paste0(sample, "_author_cells_missing.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
  if (!any(matched)) stop(sample, " 没有匹配细胞，请检查样本对应和barcode后缀")

  match_tables[[sample]] <- data.frame(
    sample = sample,
    作者细胞数 = nrow(annotation),
    输入条形码数 = input_cells,
    匹配保留数 = sum(matched),
    作者细胞未匹配数 = sum(!matched),
    输入条形码未保留数 = input_cells - sum(matched),
    作者细胞匹配率_percent = round(100 * mean(matched), 2),
    完整barcode匹配数 = exact_matches,
    匹配方式 = match_method,
    保留细胞中RNA零计数数 = NA_integer_,
    check.names = FALSE
  )
  print(match_tables[[sample]], row.names = FALSE)
  if (!all(matched)) {
    write.csv(do.call(rbind, match_tables),
              file.path(OUT_DIR, "barcode_match_summary.csv"), row.names = FALSE)
    stop(sample, " raw矩阵仍有作者细胞未匹配，已保存缺失名单；请核对样本和barcode，不能补造细胞。")
  }
  annotation <- annotation[matched, , drop = FALSE]
  x <- x[, hit[matched], drop = FALSE]
  # 原作者barcode另存；加入metadata时必须使用矩阵中的真实细胞名。
  annotation$author_barcode <- annotation$barcode
  annotation$barcode <- colnames(x)

  # 记录基因名称转换，兼容Seurat；没有追加基因或细胞QC。
  gene_name_map <- data.frame(
    input_gene = rownames(x),
    seurat_gene = gsub("_", "-", rownames(x), fixed = TRUE)
  )
  if (anyDuplicated(gene_name_map$seurat_gene)) stop(sample, " 转换后基因名重复")
  rownames(x) <- gene_name_map$seurat_gene

  # 作者已选定细胞集合，设0以免再次按200/500 genes或UMI下限过滤。
  s <- CreateSeuratObject(counts = x, project = sample,
                          min.cells = 0, min.features = 0)
  rownames(annotation) <- annotation$barcode
  s <- AddMetaData(s, metadata = annotation)
  s$analysis_group <- sub("_Rep[0-9]+$", "", sample)
  s$tissue <- s$analysis_group
  s$replicate <- sub("^.*_", "", sample)
  s$annotation_source <- "Author cluster_names"
  s$zero_RNA_counts <- s$nCount_RNA == 0
  Idents(s) <- "cell_type"
  s@misc$gene_name_map <- gene_name_map
  s@misc$counts_source <- list(method = "Cell Ranger ARC raw", input_file = input_h5)

  # 使用你自己的ARC RNA counts标准化，不复制作者表达矩阵。
  s <- NormalizeData(s, assay = "RNA", verbose = FALSE)
  # 给细胞名添加自己的样本前缀，方便以后合并；barcode列仍保留原名。
  s <- RenameCells(s, add.cell.id = sample)
  # 确认作者注释与矩阵列顺序一致，并输出每种细胞类型的数量。
  stopifnot(ncol(s) == nrow(annotation),
            identical(as.character(s$cell_type), annotation$cell_type),
            identical(as.character(s$author_cell_id), annotation$author_cell_id))
  cat("作者细胞类型及数量：\n")
  print(table(s$cell_type))
  match_tables[[sample]]$保留细胞中RNA零计数数 <- sum(s$zero_RNA_counts)
  cell_annotation_tables[[sample]] <- data.frame(
    cell_id = colnames(s), s[[]], row.names = NULL, check.names = FALSE
  )
  annotated_list[[sample]] <- s
  saveRDS(s, file.path(OUT_DIR, paste0(sample, "_annotated.rds")))
  rm(x, s)
  gc()
}

match_summary <- do.call(rbind, match_tables)
row.names(match_summary) <- NULL
write.csv(match_summary, file.path(OUT_DIR, "barcode_match_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
saveRDS(annotated_list, file.path(OUT_DIR, "annotated_list.rds"))
cell_annotation_table <- do.call(rbind, cell_annotation_tables)
row.names(cell_annotation_table) <- NULL
write.csv(cell_annotation_table, file.path(OUT_DIR, "retained_cell_annotations.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
if (interactive()) View(match_summary)
cat("\n结果保存在：", OUT_DIR, "\n")
# 后续提取示例：seob <- annotated_list[["Culm_Rep1"]]
# 当前列表以重复样本命名；后续可按analysis_group合并两个重复、重新降维。

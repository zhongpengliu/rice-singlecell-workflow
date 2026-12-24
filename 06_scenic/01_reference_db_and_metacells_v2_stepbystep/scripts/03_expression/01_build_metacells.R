# ============================================================
# 03-1：器官 × 细胞类型 × 重复内构建 metacell，生成 pySCENIC 表达矩阵
#
# 用法：Rscript 01_build_metacells.R <config.yaml>
# 输入（config.yaml）：inputs.seurat_rds、inputs.tss_fasta（排序库基因 = TSS 基因）、
#                     inputs.grn_tf_candidates（04 的 1,892 个候选 TF）、inputs.motif_supported_tfs（只用于统计）、
#                     parameters.expression（全部参数，见 config.yaml 注释）
# 输出（config.yaml）：outputs.expression（存在时停止，不覆盖）
#
# 用户决定（2026-11-17，审查见 00_notes/03_expression_review.md 第八节）：
# D1 每个子组内在 PCA 1:20 上做 k-means（seed 42），k = round(细胞数 / 30)；
#    少于 min_size(10) 个细胞的 metacell 并入最近的 metacell（按质心欧氏距离），不丢细胞
# D2 子组 = 器官 × 细胞类型 × 重复
# D3 目标 30 个细胞 / metacell
# D4 loom 是 log1p(CP10k)，总量用全部基因计算；原始求和 counts 另存 RDS
# D5 保留基因：全局 ≥ 1% metacell 检出，或在某个器官 × 细胞类型组内 ≥ 50% metacell 检出（该组 ≥ 3 个 metacell）
# D6 GRN TF = 04 的候选 TF ∩ 保留基因
# D7 保留 unknown 细胞类型，元数据中标记 is_unknown_cell_type
# 测试：parameters.expression.subset 可只处理指定的器官 / 细胞类型（正式运行为 null）
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SCopeLoomR); library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("用法：Rscript 01_build_metacells.R <config.yaml>")
cfg <- yaml::read_yaml(args[1])
P <- cfg$parameters$expression
OUT <- cfg$outputs$expression
dims <- seq(as.integer(P$dims[[1]]), as.integer(P$dims[[2]]))
t0 <- Sys.time()

# ---------- 运行前检查（都在建输出目录之前，出错不留空目录） ----------
stopifnot(P$method == "kmeans", P$normalization %in% c("log1p_cp10k", "cp10k", "raw"),
          P$target_size >= P$min_size, P$min_size >= 1, P$seed != 0,
          !is.null(P$cell_type_column), !is.null(P$replicate_column))
for (f in c(cfg$inputs$seurat_rds, cfg$inputs$tss_fasta, cfg$inputs$grn_tf_candidates, cfg$inputs$motif_supported_tfs)) {
  if (!file.exists(f)) stop("找不到输入：", f)
}
if (file.exists(OUT)) stop("输出目录已存在，停止：", OUT)
if (!is.null(P$subset) && startsWith(normalizePath(OUT, mustWork = FALSE),
                                     file.path(cfg$project_root, "03_expression"))) {
  stop("测试子集（parameters.expression.subset）不能写进正式目录 03_expression/")
}

tss_genes <- sub("\\s.*$", "", sub("^>", "", grep("^>", readLines(cfg$inputs$tss_fasta), value = TRUE)))
tf_cand <- readLines(cfg$inputs$grn_tf_candidates)
tf_motif <- readLines(cfg$inputs$motif_supported_tfs)
cat("排序库基因", length(tss_genes), "；候选 TF", length(tf_cand), "；有 motif 的 TF", length(tf_motif), "\n")

seu.list <- readRDS(cfg$inputs$seurat_rds)
cat("读取 RDS：", format(Sys.time() - t0), "\n")
sub_organ <- P$subset$organ; sub_ct <- P$subset$cell_type
if (!is.null(sub_organ)) {
  if (!all(sub_organ %in% names(seu.list))) stop("subset.organ 不存在：", paste(sub_organ, collapse = ","))
  seu.list <- seu.list[sub_organ]
  cat("测试模式：只处理器官", paste(sub_organ, collapse = ","), "；细胞类型", paste(sub_ct, collapse = ","), "\n")
}
dir.create(OUT, recursive = TRUE)

# ---------- 一个子组内的 k-means 划分 ----------
partition_group <- function(emb, target, min_size, seed, nstart, iter_max) {
  n <- nrow(emb)
  k <- max(1L, as.integer(round(n / target)))
  if (k == 1L) return(list(cl = rep(1L, n), k0 = 1L, merged = 0L))
  set.seed(seed)
  km <- kmeans(emb, centers = k, nstart = nstart, iter.max = iter_max, algorithm = "Hartigan-Wong")
  cl <- km$cluster
  merged <- 0L
  # 小 metacell 并入最近的 metacell：每次处理最小的一个，重算其余质心，直到都 ≥ min_size 或只剩 1 个
  repeat {
    sizes <- table(cl)
    if (length(sizes) == 1L || min(sizes) >= min_size) break
    small <- as.integer(names(sizes)[which.min(sizes)])
    keep <- setdiff(as.integer(names(sizes)), small)
    cent <- do.call(rbind, lapply(keep, function(j) colMeans(emb[cl == j, , drop = FALSE])))
    idx <- which(cl == small)
    d2 <- outer(rowSums(emb[idx, , drop = FALSE]^2), rowSums(cent^2), "+") - 2 * emb[idx, , drop = FALSE] %*% t(cent)
    cl[idx] <- keep[max.col(-d2, ties.method = "first")]
    merged <- merged + 1L
  }
  lev <- as.integer(names(sort(table(cl), decreasing = TRUE)))   # 按大小从大到小重新编号 1, 2, …
  list(cl = match(cl, lev), k0 = k, merged = merged)
}

mats <- list(); metas <- list(); members <- list(); plog <- list(); genes_ref <- NULL; n_input <- 0L
for (organ in names(seu.list)) {
  s <- seu.list[[organ]]
  md <- s[[]]
  counts <- LayerData(s, assay = "RNA", layer = "counts")
  if (is.null(genes_ref)) genes_ref <- rownames(counts)
  if (!identical(rownames(counts), genes_ref)) stop(organ, "：基因顺序与第一个器官不同")
  if (any(counts@x != round(counts@x))) stop(organ, "：counts 不是整数")
  if (!identical(colnames(counts), colnames(s))) stop(organ, "：counts 列名与细胞名不一致")
  emb <- Embeddings(s, P$reduction)[colnames(s), dims, drop = FALSE]
  ct <- as.character(md[[P$cell_type_column]])
  rp <- as.character(md[[P$replicate_column]])
  if (anyNA(ct) || anyNA(rp) || any(ct == "") || any(rp == "")) stop(organ, "：细胞类型或重复有缺失")
  use <- if (is.null(sub_ct)) rep(TRUE, ncol(s)) else ct %in% sub_ct
  n_input <- n_input + sum(use)
  grp <- paste(ct, rp, sep = "\t")
  mc_id <- rep(NA_character_, ncol(s))
  for (g in sort(unique(grp[use]))) {
    idx <- which(grp == g & use)
    r <- partition_group(emb[idx, , drop = FALSE], P$target_size, P$min_size, P$seed,
                         P$kmeans_nstart, P$kmeans_iter_max)
    parts <- strsplit(g, "\t")[[1]]
    mc_id[idx] <- sprintf("%s__%s__%s__MC%03d", organ, parts[1], parts[2], r$cl)
    plog[[length(plog) + 1]] <- data.frame(organ = organ, cell_type = parts[1], replicate = parts[2],
      n_cells = length(idx), k_initial = r$k0, small_merged = r$merged, n_metacells = max(r$cl))
  }
  used <- !is.na(mc_id)
  f <- factor(mc_id[used])
  ind <- sparseMatrix(i = seq_len(sum(used)), j = as.integer(f), x = 1, dims = c(sum(used), nlevels(f)),
                      dimnames = list(colnames(s)[used], levels(f)))
  mat <- counts[, used, drop = FALSE] %*% ind               # 基因 × metacell，counts 求和
  first <- match(levels(f), mc_id[used])
  metas[[organ]] <- data.frame(
    metacell_id = levels(f), organ = organ,
    cell_type = ct[used][first], replicate = rp[used][first],
    is_unknown_cell_type = grepl("unknown", ct[used][first], ignore.case = TRUE),
    n_cells = as.integer(table(f)[levels(f)]),
    total_UMI = as.numeric(Matrix::colSums(mat)), n_genes_detected = as.integer(Matrix::colSums(mat > 0)),
    stringsAsFactors = FALSE)
  members[[organ]] <- data.frame(cell = colnames(s)[used], organ = organ, cell_type = ct[used],
                                 replicate = rp[used], metacell_id = mc_id[used], stringsAsFactors = FALSE)
  mats[[organ]] <- mat
  cat(organ, "：", sum(used), "个细胞 →", nlevels(f), "个 metacell（", format(Sys.time() - t0), "）\n")
  rm(s, counts, mat, ind); gc(verbose = FALSE)
}
rm(seu.list); gc(verbose = FALSE)
mc <- do.call(cbind, unname(mats))
meta <- do.call(rbind, unname(metas)); rownames(meta) <- NULL
memb <- do.call(rbind, unname(members)); rownames(memb) <- NULL
plog <- do.call(rbind, plog)
stopifnot(identical(colnames(mc), meta$metacell_id), !anyDuplicated(meta$metacell_id),
          !anyDuplicated(memb$cell), sum(meta$n_cells) == nrow(memb), nrow(memb) == n_input)

saveRDS(mc, file.path(OUT, "01_metacell_counts_raw.rds"))
write.table(memb, file.path(OUT, "03_cell_to_metacell.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(plog, file.path(OUT, "07_partition_log.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 基因过滤（D5） ----------
det <- mc > 0
frac_global <- Matrix::rowMeans(det)
group <- paste(meta$organ, meta$cell_type, sep = "__")
big_groups <- names(which(table(group) >= P$gene_group_min_metacells))
if (length(big_groups) > 0) {
  frac_group <- vapply(big_groups, function(g) Matrix::rowMeans(det[, group == g, drop = FALSE]), numeric(nrow(mc)))
  frac_group <- matrix(frac_group, nrow = nrow(mc), dimnames = list(NULL, big_groups))
  max_group <- apply(frac_group, 1, max)
  best_group <- big_groups[apply(frac_group, 1, which.max)]
  best_group[max_group == 0] <- NA_character_                 # 没有任何组检出时不写组名
} else {
  max_group <- rep(0, nrow(mc)); best_group <- rep(NA_character_, nrow(mc))
}
in_db <- rownames(mc) %in% tss_genes
pass_global <- frac_global >= P$gene_min_frac_global
pass_group <- max_group >= P$gene_min_frac_in_group
keep <- in_db & (pass_global | pass_group)
gf <- data.frame(gene = rownames(mc), in_rankings = in_db, n_metacells_detected = as.integer(Matrix::rowSums(det)),
                 frac_metacells = round(frac_global, 6), max_frac_in_group = round(max_group, 6),
                 best_group = best_group, pass_global = pass_global, pass_group = pass_group, keep = keep,
                 is_candidate_TF = rownames(mc) %in% tf_cand, is_motif_TF = rownames(mc) %in% tf_motif)
write.table(gf, file.path(OUT, "04_gene_filter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 标准化（D4：总量用全部基因计算，再取保留的基因） ----------
lib <- Matrix::colSums(mc)
if (any(lib <= 0)) stop("有 metacell 的总 counts 为 0")
expr <- mc
if (P$normalization != "raw") {
  expr <- expr %*% Diagonal(x = P$scale_factor / lib)
  if (P$normalization == "log1p_cp10k") expr@x <- log1p(expr@x)
}
expr <- expr[keep, , drop = FALSE]
colnames(expr) <- colnames(mc)
meta$UMI_in_kept_genes <- as.numeric(Matrix::colSums(mc[keep, , drop = FALSE]))
write.table(meta, file.path(OUT, "02_metacell_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tfs <- sort(intersect(tf_cand, rownames(expr)))
writeLines(tfs, file.path(OUT, "06_grn_TF_list.txt"))

loom.file <- file.path(OUT, "05_expression_for_scenic.loom")
loom <- build_loom(file.name = loom.file, dgem = as.matrix(expr), default.embedding = NULL)
loom$close()

grp_n <- table(group)
summ <- c(
  sprintf("metacell：%d 个；细胞：%d 个（输入 %d，全部分配）", ncol(mc), nrow(memb), n_input),
  sprintf("metacell 细胞数：最小 %d，中位 %g，平均 %.1f，最大 %d", min(meta$n_cells), median(meta$n_cells), mean(meta$n_cells), max(meta$n_cells)),
  sprintf("子组（器官 × 细胞类型 × 重复）：%d 个；合并小 metacell %d 次", nrow(plog), sum(plog$small_merged)),
  sprintf("器官 × 细胞类型组：%d 个；每组 metacell 数最少 %d（%s），最多 %d（%s）", length(grp_n),
          min(grp_n), names(grp_n)[which.min(grp_n)], max(grp_n), names(grp_n)[which.max(grp_n)]),
  sprintf("unknown 细胞类型的 metacell：%d 个", sum(meta$is_unknown_cell_type)),
  sprintf("基因：%d → 保留 %d（全局规则 %d，组内规则另加 %d；不在排序库 %d）", nrow(mc), sum(keep),
          sum(keep & pass_global), sum(keep & !pass_global), sum(!in_db)),
  sprintf("GRN TF：%d / 候选 %d；其中有 motif %d / %d", length(tfs), length(tf_cand),
          length(intersect(tfs, tf_motif)), length(tf_motif)),
  sprintf("保留基因占 counts 比例：中位 %.4f，最小 %.4f", median(meta$UMI_in_kept_genes / lib), min(meta$UMI_in_kept_genes / lib)),
  sprintf("参数：%s（scale %g）；seed %d；目标大小 %d；最小 %d；PCA %s %d:%d；nstart %d",
          P$normalization, P$scale_factor, P$seed, P$target_size, P$min_size, P$reduction, min(dims), max(dims), P$kmeans_nstart),
  sprintf("用时：%s", format(Sys.time() - t0)))
writeLines(summ, file.path(OUT, "summary.txt")); cat(summ, sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

# 来源：SC00_GRN/R/compute_module_score.R。仍是逐批建排名 → AUCell → 合并。
# 改动边界：Seurat4/5读取、单列不降维、输入/输出核对、显式串行内层；
# 不把本模块的R评分冒充13的统一Python评分。原版指纹见SOURCE.md。

ComputeModuleScore <- function(x, ...) UseMethod("ComputeModuleScore")

# 只接受一个明确的RNA counts层；绝不静默挑第一层或取整合残差。
read_rna_counts <- function(x, assay = "RNA") {
  if (!assay %in% names(x@assays)) stop("缺少RNA assay：", assay)
  if (inherits(x[[assay]], "Assay5")) {
    layers <- SeuratObject::Layers(x[[assay]], search = "^counts($|\\.)")
    if (length(layers) != 1L) {
      stop("RNA counts层不是唯一的；请先独立审查分层/外置矩阵，不能自动JoinLayers。")
    }
    dge <- SeuratObject::LayerData(x[[assay]], layer = layers[[1L]])
  } else {
    dge <- if (utils::packageVersion("SeuratObject") >= "5.0.0") {
      SeuratObject::GetAssayData(x, assay = assay, layer = "counts")
    } else {
      SeuratObject::GetAssayData(x, assay = assay, slot = "counts")
    }
  }
  if (!is.matrix(dge) && !inherits(dge, "dgCMatrix")) {
    stop("仅支持内存matrix/dgCMatrix；外置/延迟指针须另行核验，不自动转稠密。")
  }
  if (nrow(dge) < 2L || ncol(dge) < 4L || is.null(rownames(dge)) ||
      is.null(colnames(dge)) || anyDuplicated(rownames(dge)) ||
      anyDuplicated(colnames(dge)) || anyNA(rownames(dge)) ||
      anyNA(colnames(dge)) || any(!nzchar(rownames(dge))) ||
      any(!nzchar(colnames(dge)))) stop("counts维度/基因ID/细胞ID无效。")
  if (!setequal(colnames(dge), colnames(x))) stop("RNA counts未覆盖全部所选细胞。")
  dge <- dge[, colnames(x), drop = FALSE]
  values <- if (inherits(dge, "dgCMatrix")) dge@x else as.vector(dge)
  if (any(!is.finite(values)) || any(values < 0) ||
      any(abs(values - round(values)) > 1e-8)) {
    stop("RNA counts必须为非负有限整数计数；不能将归一化/整合值当raw counts。")
  }
  if (any(Matrix::colSums(dge) <= 0)) stop("存在全零细胞；请先审查，不能伪造分数。")
  dge
}

ComputeModuleScore.default <- function(x, gene.sets, min.size = 10L,
                                       batch.size = 500L, cores = 1L,
                                       auc.fraction = 0.05, ...) {
  if (!is.list(gene.sets) || is.null(names(gene.sets)) ||
      anyDuplicated(names(gene.sets))) stop("gene.sets必须为唯一命名list。")
  if (!is.numeric(auc.fraction) || length(auc.fraction) != 1L ||
      !is.finite(auc.fraction) || auc.fraction <= 0 || auc.fraction > 1) {
    stop("auc.fraction必须在(0,1]内。")
  }
  for (value in list(min.size, batch.size, cores)) {
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
        value < 1 || value != as.integer(value)) stop("大小和进程数须为正整数。")
  }
  # 主脚本先写覆盖表，再显式求交并筛选；这里复核，不做第二种隐藏筛法。
  if (length(gene.sets) < 1L || any(lengths(gene.sets) < min.size) ||
      any(!vapply(gene.sets, function(g) all(g %in% rownames(x)), logical(1)))) {
    stop("gene.sets必须先与RNA背景求交，且每集合达到min.size。")
  }
  auc.max.rank <- ceiling(auc.fraction * nrow(x))
  if (auc.max.rank < 2L) stop("AUC前缀不足2基因，无法可靠计算。")
  if (!"BPPARAM" %in% names(formals(AUCell::AUCell_buildRankings))) {
    stop("当前AUCell缺少显式BPPARAM接口；需审查兼容性，不自动安装/换版本。")
  }
  n.cells <- ncol(x)
  batches <- floor((seq_len(n.cells) - 1L) / batch.size)
  batch.levels <- unique(batches)
  aucell <- function(i) {
    dge.tmp <- x[, batches == i, drop = FALSE]
    # sparse排名可自动分块；显式SerialParam避免内层再次开并行。
    cr <- AUCell::AUCell_buildRankings(
      dge.tmp, BPPARAM = BiocParallel::SerialParam(),
      plotStats = FALSE, keepZeroesAsNA = FALSE, verbose = FALSE
    )
    auc <- AUCell::AUCell_calcAUC(
      gene.sets, cr, nCores = 1L, normAUC = TRUE,
      aucMaxRank = auc.max.rank, verbose = FALSE
    )
    scores <- AUCell::getAUC(auc)
    if (!identical(rownames(scores), names(gene.sets)) ||
        !identical(colnames(scores), colnames(dge.tmp)) ||
        any(!is.finite(scores))) stop("AUCell返回缺集合/错顺序/非有限值。")
    scores
  }
  # RStudio内默认串行最稳；显式选择2/3核时才fork，Windows固定串行。
  # 这里的cores是最多并行批次数，不是AUCell内部线程数。
  auc_scores <- if (cores == 1L || .Platform$OS.type == "windows") {
    lapply(batch.levels, aucell)
  } else {
    parallel::mclapply(batch.levels, aucell, mc.cores = cores, mc.set.seed = TRUE)
  }
  if (any(vapply(auc_scores, inherits, logical(1), "try-error"))) {
    stop("至少一个AUCell批次失败；不拼接不完整结果。")
  }
  ras_mat <- do.call(cbind, auc_scores)
  if (!identical(colnames(ras_mat), colnames(x))) stop("合并后细胞顺序改变。")
  ras_mat
}

ComputeModuleScore.Seurat <- function(x, gene.sets, min.size = 10L,
                                      batch.size = 500L, cores = 1L,
                                      assay = "RNA", auc.fraction = 0.05, ...) {
  if ("AUCell" %in% names(x@assays)) stop("已有AUCell assay；拒绝覆盖。")
  dge <- read_rna_counts(x, assay = assay)
  ras_mat <- ComputeModuleScore.default(
    x = dge, gene.sets = gene.sets, min.size = min.size,
    batch.size = batch.size, cores = cores, auc.fraction = auc.fraction
  )
  # Seurat会改写_ / |；用一一对应安全feature，不改GMT/list的canonical ID。
  # 水稻LOC_Os...含下划线，不能简单拒绝全部，也不能悄悄变成LOC-Os...。
  regulon.map <- data.frame(
    assay_feature = sprintf("RG%06d", seq_len(nrow(ras_mat))),
    canonical_id = rownames(ras_mat), stringsAsFactors = FALSE
  )
  rownames(ras_mat) <- regulon.map$assay_feature
  x[["AUCell"]] <- SeuratObject::CreateAssayObject(data = ras_mat)
  if (!identical(rownames(x[["AUCell"]]), regulon.map$assay_feature)) {
    stop("Seurat改变安全feature ID，不能继续。")
  }
  x@misc$rstudio_case_aucell_feature_map <- regulon.map
  x
}

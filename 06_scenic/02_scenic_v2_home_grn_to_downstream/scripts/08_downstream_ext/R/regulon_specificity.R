# RSS：忠实移植参照 R/regulon_specificity.R 的计算方法。
# RSS = 1 - JSD(RAS, 组别指示向量)，philentropy::JSD(..., unit = "log2", est.prob = "empirical")。
# calIndMat 在传入 factor 时按 levels 排列表头（器官顺序、Unknown 放在最后）；
# 非 factor 时仍与参照一样用 unique() 的出现顺序。PlotRegulonRank 保持函数默认 topn=5、最多画 200 点。

calIndMat <- function(celltype.vector) {
  if (is.null(names(celltype.vector))) {
    stop("分组向量必须用 metacell id 作为 names，以便指示矩阵行名与 RAS 对齐。")
  }
  if (is.factor(celltype.vector)) {
    cell.types <- levels(celltype.vector)
  } else {
    cell.types <- as.character(unique(celltype.vector))
  }
  ctMat <- lapply(cell.types, function(ii) {
    as.numeric(as.character(celltype.vector) == ii)
  })
  ctMat <- do.call(cbind, ctMat)
  colnames(ctMat) <- cell.types
  rownames(ctMat) <- names(celltype.vector)
  ctMat
}

calRSSMat <- function(rasMat, ctMat, cores = 1) {
  if (!all(rownames(rasMat) == rownames(ctMat))) {
    stop("rasMat 与 ctMat 的行名（metacell）必须按相同顺序对齐。")
  }
  loop_fun <- function(i) {
    sapply(colnames(ctMat), function(j) {
      suppressMessages(
        1 - philentropy::JSD(rbind(rasMat[, i], ctMat[, j]), unit = "log2", est.prob = "empirical")
      )
    })
  }
  if (cores > 1) {
    rssMat <- do.call(rbind, parallel::mclapply(colnames(rasMat), loop_fun, mc.cores = cores))
  } else {
    rssMat <- do.call(rbind, lapply(colnames(rasMat), loop_fun))
  }
  rownames(rssMat) <- colnames(rasMat)
  colnames(rssMat) <- colnames(ctMat)
  rssMat
}

PlotRegulonRank <- function(rssMat, cell.type, topn = 5) {
  # 只作图有限 RSS。零方差导致的 NA 不进入 rank，以免 sort() 丢 NA 后出现行数不一致。
  # 不改变 JSD 公式；完整矩阵仍由调用方写出。
  v <- rssMat[, cell.type]
  v <- v[is.finite(v)]
  if (!length(v)) stop("该组没有任何有限 RSS，无法画 rank 图：", cell.type)
  data <- data.frame(
    Regulons = 1:length(v),
    RSS = sort(v, decreasing = TRUE),
    label = sub("(+)", "", names(sort(v, decreasing = TRUE)), fixed = TRUE)
  )
  data$pt.col <- ifelse(data$Regulons <= topn, "#007D9B", "#BECEE3")
  data <- head(data, n = 200)
  data.label <- head(data, n = topn)
  ggplot2::ggplot(data, ggplot2::aes(Regulons, RSS)) +
    ggplot2::geom_point(size = 3, color = data$pt.col) +
    ggrepel::geom_text_repel(
      inherit.aes = FALSE, data = data.label,
      ggplot2::aes(Regulons, RSS, label = label), size = 4
    ) +
    ggplot2::ggtitle(cell.type) + ggplot2::ylab("Specificity score") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "black"),
      axis.ticks = ggplot2::element_line(color = "black"),
      axis.text = ggplot2::element_text(color = "black"),
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
}

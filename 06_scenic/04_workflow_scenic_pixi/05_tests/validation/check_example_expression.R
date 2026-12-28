# 52B 只读复检。逐列重算计数、检出数与归一化值，不调用生成脚本。
suppressPackageStartupMessages(library(Matrix))
ids <- read.delim("02_database/promoters/promoters.bed", header=FALSE)$V4
tab <- read.delim("03_expression/gene_filter/demo52/gene_filter.tsv")
counts <- as.matrix(read.delim("03_expression/counts.tsv", row.names=1))
info <- read.delim("03_expression/normalized/demo52/normalization.tsv")
x <- readRDS("03_expression/normalized/demo52/log1p_cp10k.rds")
stopifnot(length(ids)==133, !anyDuplicated(ids), identical(tab$gene_id,ids),
          identical(tab$gene_id[!tab$keep],"SHADOW"), all(tab$n_metacells_detected[!tab$keep]==0),
          identical(rownames(counts), ids[ids!="SHADOW"]), identical(colnames(counts),sprintf("MC%02d",1:12)),
          identical(info$metacell_id,colnames(counts)), identical(dimnames(x),dimnames(counts)),
          inherits(x,"dgCMatrix"), validObject(x), identical(dim(x), c(132L,12L)), all(is.finite(x@x)), all(x@x>0))
for (j in seq_len(ncol(x))) {
    z <- counts[,j]
    stopifnot(all(z==((seq_len(nrow(counts))+2*j) %% 7)), sum(z>0)==info$n_genes_kept[j])
    reconstructed <- expm1(x[,j])*sum(z)/10000
    if (any(abs(reconstructed-z)>1e-10)) stop("计数或归一化不符，第 ", j, " 列。")
}
stopifnot(all(tab$n_metacells_detected[tab$keep]==rowSums(counts>0)))
cat("PASS  52B  genes", nrow(x), "metacells", ncol(x), "values", prod(dim(x)), "\n")

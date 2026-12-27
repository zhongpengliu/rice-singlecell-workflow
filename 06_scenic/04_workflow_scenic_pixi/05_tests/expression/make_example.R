# 只生成一个小型 Seurat 输入。使用虚构的细胞和计数，包含同名条形码、零表达及未匹配基因。
out <- "05_tests/results/expression/example.rds"
if (length(commandArgs(trailingOnly = TRUE))) stop("本脚本不需要参数。")
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，停止。")
suppressPackageStartupMessages(library(SeuratObject))
make_organ <- function(organ) {
  x <- matrix(c(2,0,1,0,1, 0,3,1,0,1, 1,1,0,0,0), nrow = 5)
  rownames(x) <- c("LOC-Os05g41070", "LOC-Os07g44200", "ChrSy.fgenesh.gene.1",
                   "LOC-Os01g01010", "demo-unmapped")
  colnames(x) <- paste0(organ, "_Rep1_cell", 1:3)
  obj <- CreateSeuratObject(counts = Matrix::Matrix(x, sparse = TRUE))
  obj$sample <- paste0(organ, "_Rep1")
  obj$barcode <- paste0("cell", 1:3)
  obj$cell_type <- c("type_A", "type_A", "unknown")
  obj
}
objects <- list(Root = make_organ("Root"), Leaf = make_organ("Leaf"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
saveRDS(objects, out)
cat("已生成模拟输入", out, "。请单独运行第 25 步。\n")

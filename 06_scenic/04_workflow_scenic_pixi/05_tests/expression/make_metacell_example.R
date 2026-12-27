# 仅生成第 26 步的模拟输入。运行后查看 cells.tsv，另行运行构建命令。
# 第 25 步的六细胞示例没有 PCA，不能用来测试本步的小簇重分配。
out <- "05_tests/results/expression/metacell_input"
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请直接使用或另建项目副本。")
suppressPackageStartupMessages(library(Matrix))

# 两个器官、四个分组。故意让器官间样本名相同，保留含前导零的文本和 unknown。
cells <- data.frame(cell_id = sprintf("cell_%03d", 1:185),
                    organ = rep(c("Root", "Leaf"), c(141, 44)),
                    sample = rep(c("001", "002", "001"), c(96, 45, 44)),
                    cell_type = rep(c("A", "unknown", "A"), c(90, 6, 89)),
                    replicate = rep(c("R1", "R2", "."), c(96, 45, 44)))
gene_id <- sprintf("gene_%02d", 1:8)
set.seed(26)
x <- matrix(sample(0:4, 8 * nrow(cells), replace = TRUE), nrow = 8,
            dimnames = list(gene_id, cells$cell_id))
x[1, ] <- 1
x[8, ] <- 0
counts <- as(x, "dgCMatrix")
cells$total_umi <- colSums(x)
cells$n_genes <- colSums(x > 0)
genes <- data.frame(gene_id, total_umi = rowSums(x), n_cells = rowSums(x > 0))

# 第一组有两个 44 细胞的大簇和一个 2 细胞的小簇。第 89、90 个细胞应分到不同的大簇。
pc <- matrix(rnorm(185 * 20, sd = 0.01), ncol = 20,
             dimnames = list(cells$cell_id, paste0("PC_", 1:20)))
pc[1:90, 1] <- c(rep(-10, 44), rep(10, 44), -1, 1)
pc[89:90, 2] <- 100
pc[97:141, 1] <- rep(c(-5, 5), c(24, 21))
pca <- list(Root = pc[1:141, ], Leaf = pc[142:185, ])

if (!dir.create(out, recursive = TRUE)) stop("无法创建模拟输入目录。")
write.table(cells, file.path(out, "cells.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(genes, file.path(out, "genes.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(counts, file.path(out, "counts.rds"))
saveRDS(pca, file.path(out, "pca_by_organ.rds"))
cat("模拟输入已保存到", out, "。预期 185 个细胞，6 个 metacell，1 个小于 10 个细胞的组。\n")

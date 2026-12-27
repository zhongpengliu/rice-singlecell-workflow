# 只生成第 28 步用到的五个模拟文件。两个目录分别模拟第 26、27 步。
out <- "05_tests/results/expression/normalization_input"
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请直接使用或另建项目副本。")
suppressPackageStartupMessages(library(Matrix))

# 每列依次为 gA、gB、gC 和一个已剔除基因。前两列 gA 的占比都是 1/10。
x <- cbind(MC1 = c(1, 2, 0, 7), MC2 = c(2, 4, 4, 10),
           MC3 = c(0, 0, 6, 0), MC4 = c(0, 1, 0, 3))
rownames(x) <- c("gA", "gB", "gC", "outside")
keep <- c(TRUE, TRUE, TRUE, FALSE)
y <- x[keep, , drop = FALSE]
labels <- data.frame(metacell_id = colnames(x), organ = "Root", cell_type = "A",
                     sample = c("001", "001", "002", "002"), replicate = c("R1", "R1", "R2", "R2"),
                     n_cells = c(12, 20, 15, 10))
before <- data.frame(labels, total_umi = colSums(x), n_genes = colSums(x > 0))
after <- data.frame(labels, total_umi_all = colSums(x), total_umi_kept = colSums(y),
                    n_genes_all = colSums(x > 0), n_genes_kept = colSums(y > 0))
genes <- data.frame(gene_id = rownames(x), keep)

if (!dir.create(out, recursive = TRUE)) stop("无法创建示例输入目录。")
raw <- file.path(out, "metacells")
filtered <- file.path(out, "gene_filter")
if (!dir.create(raw) || !dir.create(filtered)) stop("无法创建示例子目录。")
saveRDS(as(x, "dgCMatrix"), file.path(raw, "counts.rds"))
saveRDS(as(y, "dgCMatrix"), file.path(filtered, "counts.rds"))
write.table(before, file.path(raw, "metacells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(after, file.path(filtered, "metacells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, file.path(filtered, "gene_filter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("模拟输入已保存到", out, "。归一化后 gA 的前两列应同为 log1p(1000)。\n")

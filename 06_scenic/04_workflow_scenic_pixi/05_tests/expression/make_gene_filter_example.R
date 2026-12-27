# 仅生成第 27 步的模拟输入，供单独测试全局和组内的边界。已有目录时停止。
out <- "05_tests/results/expression/filter_input"
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请直接使用或另建项目副本。")
suppressPackageStartupMessages(library(Matrix))

# 300 列，故全局检出 3 列刚好达标。五组分别有 4、2、3、4、287 列。
organ <- rep(c("Root", "Leaf"), c(9, 291))
type <- rep(c("A", "B", "unknown", "A", "B"), c(4, 2, 3, 4, 287))
replicate <- rep(c("Rep1", "Rep2"), 150)
id <- sprintf("MC%03d", 1:300)
gene <- sprintf("g%02d", 1:11)
x <- matrix(0, 11, 300, dimnames = list(gene, id))
x[1, ] <- 1
x[2, 298:300] <- 2                       # 全局恰好 1%
x[3, 1:2] <- 3                           # Root A 恰好 50%，跨两个样本
x[4, 5:6] <- 4                           # Root B 只有两列，不能使用组内规则
x[5, 299:300] <- 1
x[6, 7:8] <- 2                           # unknown 组有三列，2/3 通过
x[7, ] <- 1                              # 未收入排名库
# g08 全零
x[9, c(1, 10)] <- 2                      # 跨器官同名类型，各组均为 1/4
x[10, c(1:2, 10:11)] <- 1               # 两个组并列最高
x[11, 250] <- 100                        # 计数高，但只在一列检出

meta <- data.frame(metacell_id = id, organ, cell_type = type,
                   sample = paste(organ, replicate, sep = "_"), replicate,
                   is_unknown_cell_type = type == "unknown", n_cells = 30L, below_min = FALSE,
                   total_umi = colSums(x), n_genes = colSums(x > 0))
genes <- data.frame(gene_id = gene, source_id = paste0("raw_", gene),
                    planttfdb = as.integer(1:11 %in% c(2, 3, 5, 7, 8)),
                    annotated_tf = as.integer(1:11 %in% c(2, 3, 7)),
                    experimental_tf = as.integer(1:11 == 3), total_umi = rowSums(x))
# 用倒序基因列模拟正式 Feather 结构，检查是否按编号匹配。
ranked <- rev(gene[-7])
db <- as.data.frame(rbind(seq_along(ranked) - 1L, rev(seq_along(ranked) - 1L)))
names(db) <- ranked
db$motifs <- c("test_A", "test_B")

if (!dir.create(out, recursive = TRUE)) stop("无法创建模拟输入目录。")
saveRDS(as(x, "dgCMatrix"), file.path(out, "counts.rds"))
write.table(meta, file.path(out, "metacells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, file.path(out, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
arrow::write_feather(db, file.path(out, "test.genes_vs_motifs.rankings.feather"))
cat("模拟输入已写入", out, "。预期保留 g01、g02、g03、g06、g10 和全部 300 列。\n")

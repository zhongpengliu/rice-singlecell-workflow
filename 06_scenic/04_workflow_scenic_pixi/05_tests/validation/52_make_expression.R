# 52B 只在 52A 创建的教学目录中生成 12 个模拟 metacell 的过滤表和稀疏表达矩阵。
# 完成后查看 03_expression/counts.tsv，单独复检。Loom 另用已有的第 29 步导出。
suppressPackageStartupMessages(library(Matrix))
out <- "03_expression"
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请直接复检或使用新的教学目录。")
genes <- read.delim("02_database/promoters/promoters.tsv")$gene_id
stopifnot(length(genes)==133, !anyDuplicated(genes), all(c("DEMO_A","A01","B04","SHADOW") %in% genes))
kept <- genes[genes!="SHADOW"]
cells <- sprintf("MC%02d", 1:12)

# 每个基因有不同计数和真实的零。按列归一化到一万后取自然对数 log(1+x)。
counts <- outer(seq_along(kept), 1:12, function(i,j) (i+2*j) %% 7)
dimnames(counts) <- list(kept, cells)
values <- log1p(sweep(counts, 2, colSums(counts)/10000, "/"))
x <- Matrix(values, sparse=TRUE)
detected <- rowSums(counts>0)
filters <- data.frame(gene_id=genes, keep=genes!="SHADOW",
                      n_metacells_detected=ifelse(genes=="SHADOW", 0, detected[genes]))
info <- data.frame(metacell_id=cells, n_genes_kept=colSums(counts>0))
if (!dir.create(out)) stop("无法新建 ", out)
dir.create("03_expression/gene_filter/demo52", recursive=TRUE)
dir.create("03_expression/normalized/demo52", recursive=TRUE)
write.table(data.frame(gene_id=kept,counts),"03_expression/counts.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(filters,"03_expression/gene_filter/demo52/gene_filter.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(info,"03_expression/normalized/demo52/normalization.tsv",sep="\t",quote=FALSE,row.names=FALSE)
saveRDS(x, "03_expression/normalized/demo52/log1p_cp10k.rds")
cat("DONE  52B  SIMULATED  genes",nrow(x),"metacells",ncol(x),"\n")

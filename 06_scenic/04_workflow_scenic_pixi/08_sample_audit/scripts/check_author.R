# 57A 独立复检。读另一处 GEO 原件和第 25 步原始输入，不调用处理脚本。
args <- commandArgs(TRUE)
if (length(args)!=2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args[2]))
  stop("用法  check_author.R 上游根目录 运行名")
suppressPackageStartupMessages(library(Matrix))
out <- file.path("08_sample_audit/author",args[2])
tab <- read.delim(file.path(out,"samples.tsv"),stringsAsFactors=FALSE)
layers <- read.delim(file.path(out,"layers.tsv"),stringsAsFactors=FALSE)
cells <- read.delim("03_expression/single_cell/rice/cells.tsv",quote="",comment.char="")
src <- readRDS(file.path(args[1],"raw_data/GSE232863_scRNA_omics.Rds"))
md <- attr(src,"meta.data")
rna <- attr(attr(src,"assays")$RNA,"counts")
key <- rownames(md)
stopifnot(length(key)==115395L, !anyDuplicated(key), !anyDuplicated(cells$author_cell_id),
          setequal(cells$author_cell_id,key), nrow(cells)==length(key),
          setequal(colnames(rna),key), nrow(tab)==16L, !anyDuplicated(tab$sample),
          !anyDuplicated(tab$author_sample), setequal(tab$author_sample,as.character(md$sample)))
cells <- cells[match(key,cells$author_cell_id),]
stopifnot(all(cells$author_sample==as.character(md$sample)),
          all(cells$cell_type==as.character(md$cluster_names)))

# 另从稀疏矩阵按作者样本取列求总数，不借用元数据的 UMI 汇总。
for (i in seq_len(nrow(tab))) {
  row <- tab[i,]
  at <- which(as.character(md$sample)==row$author_sample)
  pos <- match(key[at],colnames(rna))
  stopifnot(length(at)>0, all(cells$sample[at]==row$sample),
            all(as.character(md$tissue[at])==row$author_tissue),
            all(c(row$author_cells,row$annotated,row$retained)==length(at)),
            sum(rna[,pos,drop=FALSE])==row$author_RNA_UMI)
}
# 直接检查存储的列名和降维行名。无需加载或升级旧 ATAC 对象。
expected <- c("metadata","RNA/counts","ATAC/counts","atacRNA/counts","chromvar/data",
              paste0("reduction/",names(attr(src,"reductions"))))
stopifnot(setequal(layers$layer,expected), !anyDuplicated(layers$layer),
          all(layers$cells==length(key)), all(layers$absent==0), all(layers$extra==0))
for (n in setdiff(expected,"metadata")) {
  part <- strsplit(n,"/",fixed=TRUE)[[1]]
  if (part[1]=="reduction") {
    id <- rownames(attr(attr(src,"reductions")[[part[2]]],"cell.embeddings"))
  } else {
    obj <- attr(attr(src,"assays")[[part[1]]],part[2])
    id <- colnames(obj)
  }
  stopifnot(length(id)==length(key),setequal(id,key))
}
print(tab[tab$author_tissue=="Flag",],row.names=FALSE)
cat("原件复核通过  ",length(key),"个细胞，",nrow(layers),"组编号\n")
rm(src,md,rna,obj)
invisible(gc())

# 回到输入的八个器官，检查合并后保留的作者编号、样本及细胞标签。
x <- readRDS("03_expression/inputs/annotated_list.rds")
stopifnot(length(x)==8L,setequal(names(x),unique(cells$organ)),!anyDuplicated(names(x)))
for (org in names(x)) {
  z <- attr(x[[org]],"meta.data")
  y <- cells[cells$organ==org,]
  stopifnot(nrow(z)==nrow(y),setequal(rownames(z),y$cell_id),
            all(c("sample","cell_type","author_cell_id","author_sample") %in% names(z)))
  y <- y[match(rownames(z),y$cell_id),]
  for (k in c("sample","cell_type","author_cell_id","author_sample"))
    stopifnot(identical(as.character(z[[k]]),as.character(y[[k]])))
}
cat("PASS  57A independent  author and input cells",nrow(cells),"samples",nrow(tab),
    "RNA UMI",sum(tab$author_RNA_UMI),"\n")

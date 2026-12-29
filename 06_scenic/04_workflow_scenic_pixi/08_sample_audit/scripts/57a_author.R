# 57A 从 GEO 作者对象数细胞。参数为上游项目根目录和新的运行名。
# 只读旧版 Seurat 对象。输出 author/<运行名>/samples.tsv 和 layers.tsv。
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法  57a_author.R 上游根目录 运行名")
out <- file.path("08_sample_audit/author", args[2])
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，停止。")
root <- args[1]
input <- file.path(root, "zuozhe/GSE232863_scRNA_omics.Rds")
prior <- file.path(root, "results/analysis_2026/step13_author_cells_arc_raw")
x <- readRDS(input)
m <- attr(x, "meta.data")
ids <- rownames(m)
stopifnot(is.data.frame(m), length(ids) > 0L, !anyDuplicated(ids),
          all(c("sample","tissue","cluster_names","nCount_RNA") %in% names(m)),
          !anyNA(m[,c("sample","tissue","cluster_names","nCount_RNA")]))

# 直接读已经保存的矩阵槽，不运行旧版 Signac 方法，不修改对象。
assays <- attr(x, "assays")
rna <- attr(assays[["RNA"]], "counts")
stopifnot(inherits(rna, "dgCMatrix"), identical(colnames(rna), ids))
umi <- as.numeric(Matrix::colSums(rna))
stopifnot(all(umi == m$nCount_RNA), all(is.finite(umi)), all(umi >= 0))
layer <- function(name, cells) {
  if (is.null(cells) || anyDuplicated(cells)) stop("缺少或重复的细胞编号  ", name)
  data.frame(layer=name, cells=length(cells), absent=sum(!ids %in% cells),
             extra=sum(!cells %in% ids))
}
layers <- list(layer("metadata",ids))
for (n in names(assays)) {
  # 部分降维衍生 assay 仅保存 data。只读有细胞列的第一份矩阵。
  for (key in c("counts","data")) {
    mat <- attr(assays[[n]],key)
    cols <- attr(mat,"Dimnames")[[2]]
    if (is.null(cols)) cols <- attr(mat,"dimnames")[[2]]
    if (length(cols)) {
      layers[[length(layers)+1L]] <- layer(paste(n,key,sep="/"),cols)
      break
    }
  }
}
for (n in names(attr(x,"reductions"))) {
  emb <- attr(attr(x,"reductions")[[n]],"cell.embeddings")
  layers[[length(layers)+1L]] <- layer(paste0("reduction/",n),rownames(emb))
}
layers <- do.call(rbind,layers)
stopifnot(all(c("RNA/counts","ATAC/counts") %in% layers$layer))

# 样本和作者细胞编号共同定位同一个细胞。先检查源表，再核对保留名单。
align <- function(name) {
  z <- read.csv(file.path(prior,name),colClasses="character",check.names=FALSE)
  want <- paste(m$sample,ids,sep="|")
  seen <- paste(z$author_sample,z$author_cell_id,sep="|")
  stopifnot(length(seen)==length(want), !anyDuplicated(seen), setequal(seen,want))
  z <- z[match(want,seen),]
  stopifnot(all(z$author_tissue == m$tissue),all(z$cell_type == m$cluster_names),
            all(as.numeric(z$author_nCount_RNA) == umi))
  z
}
a <- align("author_cell_annotations.csv")
b <- align("retained_cell_annotations.csv")
stopifnot(identical(a$sample,b$sample), identical(a$barcode,b$author_barcode),
          !anyDuplicated(b$cell_id))
idx <- split(seq_along(ids), as.character(m$sample))
by_sample <- do.call(rbind,lapply(idx,function(i) {
  stopifnot(length(unique(a$sample[i]))==1L, length(unique(a$author_tissue[i]))==1L)
  j <- i[1]
  data.frame(sample=a$sample[j],author_sample=a$author_sample[j],
             author_tissue=a$author_tissue[j],author_cells=length(i),
             author_RNA_UMI=sum(umi[i]),annotated=length(unique(a$author_cell_id[i])),
             retained=length(unique(b$cell_id[i])))
}))
stopifnot(!anyDuplicated(by_sample$sample))
if (!dir.create(out,recursive=TRUE)) stop("不能创建新目录  ",out)
write.table(by_sample,file.path(out,"samples.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(layers,file.path(out,"layers.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(by_sample[by_sample$author_tissue=="Flag",],row.names=FALSE)
cat("PASS  57A  cells",length(ids),"samples",nrow(by_sample),"RNA UMI",sum(umi),
    "layers",nrow(layers),"  检查 samples.tsv 和 layers.tsv\n")

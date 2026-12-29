# 57C 只读复检。从上游作者名单、第 25 步原始计数和细胞到 metacell 的关系重新汇总。
args <- commandArgs(TRUE)
if (length(args)!=2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args[2]))
  stop("用法  check_coverage.R 上游根目录 运行名")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
setDTthreads(1)
path <- file.path("08_sample_audit/coverage",args[2])
up <- file.path(args[1],"results/analysis_2026/step13_author_cells_arc_raw")
members <- "03_expression/metacells/rice"
a <- fread(file.path(up,"author_cell_annotations.csv"))
b <- fread(file.path(up,"retained_cell_annotations.csv"))
cells <- fread("03_expression/single_cell/rice/cells.tsv")
links <- fread(file.path(members,"cell_to_metacell.tsv"))
mc <- fread(file.path(members,"metacells.tsv"))
flow <- fread(file.path(path,"flow.tsv"))
pair <- fread(file.path(path,"replicates.tsv"))
design <- fread(file.path(path,"design.tsv"))
counts <- readRDS("03_expression/single_cell/rice/counts.rds")
stopifnot(nrow(cells)==115395L, nrow(mc)==3522L, !anyDuplicated(cells$cell_id),
          identical(colnames(counts),cells$cell_id),
          all(Matrix::colSums(counts)==cells$total_umi), all(diff(counts@p)==cells$n_genes))

# 独立按原始细胞编号对齐。细胞缺失或多出时不允许依靠内连接缩小分母。
order_like <- function(table, field, ids) {
  key <- table[[field]]
  stopifnot(!anyDuplicated(ids),!anyDuplicated(key),setequal(key,ids))
  table[match(ids,key)]
}
a <- order_like(a,"author_cell_id",cells$author_cell_id)
b <- order_like(b,"cell_id",cells$cell_id)
links <- order_like(links,"cell_id",cells$cell_id)
stopifnot(all(a$author_cell_id==b$author_cell_id),all(a$barcode==b$author_barcode),
          all(b$barcode==cells$barcode),all(b$nCount_RNA==cells$total_umi),
          all(b$nFeature_RNA==cells$n_genes),all(b$tissue==cells$organ),
          all(b$replicate==cells$replicate),all(cells$sample==paste(cells$organ,cells$replicate,sep="_")))
for (n in c("sample","author_sample","cell_type"))
  stopifnot(all(a[[n]]==cells[[n]]),all(b[[n]]==cells[[n]]))
pos <- match(links$metacell_id,mc$metacell_id)
stopifnot(!anyNA(pos),!anyDuplicated(mc$metacell_id),all(tabulate(pos,nrow(mc))==mc$n_cells))
for (n in c("sample","cell_type","organ","replicate"))
  stopifnot(all(cells[[n]]==links[[n]]),all(links[[n]]==mc[[n]][pos]))
cells[,metacell_id:=links$metacell_id]
sums <- cells[,.(umi=sum(total_umi)),by=metacell_id]
stopifnot(all(sums$umi[match(mc$metacell_id,sums$metacell_id)]==mc$total_umi))

# 每份样本及每个“器官 × 标签 × 样本”重新计数。
s <- fread(file.path("08_sample_audit/sources",args[2],"samples.tsv"))
flow <- order_like(flow,"sample",s$sample)
stopifnot(nrow(s)==16L, setequal(s$sample,cells$sample))
for (n in names(s)) stopifnot(all(flow[[n]]==s[[n]]))
for (i in seq_len(nrow(flow))) {
  z <- flow[i]
  at <- which(cells$sample==z$sample)
  stopifnot(all(c(z$author_cells,z$retained,z$step25,z$step26)==length(at)),
            all(cells$author_sample[at]==z$author_sample),all(cells$organ[at]==z$organ),
            all(cells$replicate[at]==z$replicate),z$arc_UMI==sum(cells$total_umi[at]),
            z$metacells==uniqueN(cells$metacell_id[at]),z$lost_after_author==0,
            z$cell_types==uniqueN(cells$cell_type[at]))
}
by_group <- cells[,.(n_cells=.N,n_metacells=uniqueN(metacell_id),total_umi=sum(total_umi)),
                   by=.(organ,cell_type,sample,replicate)]
summary <- fread(file.path(members,"group_summary.tsv"))
stopifnot(fsetequal(by_group,summary[,names(by_group),with=FALSE]),nrow(by_group)==112L)
key <- function(tab) paste(tab$organ,tab$cell_type,sep="|")
stopifnot(!anyDuplicated(key(pair)),setequal(key(pair),key(by_group)),nrow(pair)==56L)
for (rep in c("Rep1","Rep2")) {
  g <- by_group[replicate==rep]
  i <- match(key(pair),key(g))
  stopifnot(!anyNA(i),all(g$n_cells[i]==pair[[paste0("n_cells_",rep)]]),
            all(g$n_metacells[i]==pair[[paste0("n_metacells_",rep)]]))
}
unknown <- grepl("unknown",mc$cell_type,ignore.case=TRUE)
stopifnot(all(unknown==mc$is_unknown_cell_type),
          all(grepl("unknown",pair$cell_type,ignore.case=TRUE)==as.logical(pair$is_unknown_cell_type)),
          all(pair$samples_present==2L),all(mc$below_min==(mc$n_cells<10)))

# 用 R 的模型矩阵和 QR 分解检查可辨识性。只读第 38 步的拟合标记。
v <- fread("06_downstream/variance/rice/variance.tsv")
diagnosis <- c(samples=uniqueN(cells$sample),organs=uniqueN(cells$organ),
               replicate_labels=uniqueN(cells$replicate),stages=uniqueN(s$stage),
               organ_rank=qr(model.matrix(~organ,s))$rank,
               organ_stage_rank=qr(model.matrix(~organ+stage,s))$rank,
               groups=nrow(by_group),organ_types=nrow(pair),paired=sum(pair$samples_present==2),
               unknown_metacells=sum(unknown),below_min=sum(mc$n_cells<10),
               variance_models=sum(v$status=="OK"),singular=sum(v$singular,na.rm=TRUE),
               nonconverged=sum(!v$converged,na.rm=TRUE),constant=sum(v$status=="ZERO_VARIANCE"))
stopifnot(nrow(design)==1L, identical(names(design),names(diagnosis)),
          all(unlist(design)==diagnosis),all(v$status %in% c("OK","ZERO_VARIANCE")))
cat("PASS  57C independent  cells",nrow(cells),"metacells",nrow(mc),
    "paired",nrow(pair),"organ + stage rank",diagnosis["organ_stage_rank"],"\n")

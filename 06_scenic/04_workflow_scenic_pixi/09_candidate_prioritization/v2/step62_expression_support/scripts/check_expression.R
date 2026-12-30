# 62A 只读复检。从第 26 步 UMI 重建 log1p(CP10K)，不读 Loom 和处理端的统计函数。
# 参数为 global、organ、cell_type 之一及运行名。末行查看 PASS 62A。
suppressPackageStartupMessages({library(Matrix); library(data.table); library(matrixStats)})
setDTthreads(1)
options(warn=2)
args <- commandArgs(TRUE)
if (length(args)!=2 || !args[1] %in% c("global","organ","cell_type") ||
    !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args[2])) stop("用法  check_expression.R 范围 运行名")
scope <- args[1]
root <- "09_candidate_prioritization/v2"
out <- file.path(root,"step62_expression_support",scope,args[2])
files <- file.path(out,c("all.tsv.gz","robust.tsv"))
if (!all(file.exists(files)) || any(nzchar(Sys.readlink(c(dirname(out),out,files)))))
  stop("请检查结果目录和文件")
read_tab <- function(...) fread(file=file.path(...),sep="\t",quote="",na.strings="NA")
edges <- read_tab(root,"step61_ranking/ranking",args[2],"ranked_edges.tsv")
setorder(edges,review_order)
key <- edges[,.(review_order,priority,TF,target)]
focus <- read_tab("07_validation/integration/rice/robust_edges.tsv")
marked <- !is.na(focus[key,on=.(TF,target),which=TRUE])
stopifnot(nrow(key)==19424, identical(key$review_order,seq_len(19424L)),all(key$TF!=key$target),
          !anyDuplicated(key,by=c("TF","target")),sum(marked)==187,nrow(focus)==187,
          all(marked==(edges$stability_flag %in% "ALL_96")))
meta <- read_tab("03_expression/metacells/rice/metacells.tsv")
umi <- readRDS("03_expression/metacells/rice/counts.rds")
stopifnot(!anyDuplicated(meta$metacell_id),!anyDuplicated(rownames(umi)),!anyDuplicated(colnames(umi)),
          setequal(meta$metacell_id,colnames(umi)),nrow(meta)==3522)
meta <- meta[match(colnames(umi),metacell_id)]
lib <- Matrix::colSums(umi)
stopifnot(all(lib==meta$total_umi),all(lib>0),sum(meta$n_cells)==115395)
genes <- unique(c(key$TF,key$target))
stopifnot(all(genes %in% rownames(umi)))
x <- log1p(sweep(as.matrix(umi[genes,,drop=FALSE]),2,1e4/lib,"*"))
i <- match(key$TF,genes)
j <- match(key$target,genes)

# 逐块标准化后求行内积。Spearman 先按行取平均秩，保留所有零值。
blocks <- split(seq_len(nrow(key)),ceiling(seq_len(nrow(key))/512))
cor_rows <- function(z) {
  length2 <- sqrt(rowSums(z*z))
  unit <- z/ifelse(length2==0,NA_real_,length2)
  unlist(lapply(blocks,function(b) rowSums(unit[i[b],,drop=FALSE]*unit[j[b],,drop=FALSE])),
         use.names=FALSE)
}
joint <- function(z) {
  unlist(lapply(blocks,function(b) rowSums(z[i[b],,drop=FALSE]>0 & z[j[b],,drop=FALSE]>0)),
         use.names=FALSE)
}
stats <- function(z) {
  n <- ncol(z)
  nz <- rowSums(z>0)
  avg <- rowMeans(z)
  fixed <- rowMins(z)==rowMaxs(z)
  flat <- fixed[i] | fixed[j]
  p <- cor_rows(z-avg)
  r <- rowRanks(z,ties.method="average",useNames=FALSE)
  rho <- cor_rows(r-rowMeans(r))
  p[flat | n<3] <- rho[flat | n<3] <- NA_real_
  count <- joint(z)
  state <- rep("OK",length(i))
  state[nz[i]<3 | nz[j]<3] <- "SPARSE"
  state[flat] <- "CONSTANT"
  if (n<10) state[] <- "FEW_MC"
  data.table(n_mc=n,tf_n=nz[i],target_n=nz[j],joint_n=count,tf_pct=nz[i]/n*100,target_pct=nz[j]/n*100,
             joint_pct=count/n*100,mean_tf=avg[i],mean_target=avg[j],pearson=p,spearman=rho,status=state)
}
residual <- function(label) {
  group <- factor(label)
  means <- rowsum(t(x),group)/as.numeric(table(group))
  cor_rows(x-t(means[as.integer(group),,drop=FALSE]))
}

# 显式取同一样本中焦点类型之外的 metacell，另按其余类型逐类计算共同检出率。
contrast <- function(tab,index) {
  rest <- which(meta$sample==meta$sample[index[1]] & !seq_len(nrow(meta)) %in% index)
  tab[,other_mc:=length(rest)]
  if (!length(rest)) {
    tab[,c("delta_tf","delta_target","delta_joint_pp","equal_joint_pp"):=rep(list(NA_real_),4)]
    return(tab)
  }
  m <- rowMeans(x[,rest,drop=FALSE])
  rates <- vapply(split(rest,meta$cell_type[rest]),function(b) joint(x[,b,drop=FALSE])/length(b),
                  numeric(length(i)))
  tab[,delta_tf:=mean_tf-m[i]]
  tab[,delta_target:=mean_target-m[j]]
  tab[,delta_joint_pp:=joint_pct-100*joint(x[,rest,drop=FALSE])/length(rest)]
  tab[,equal_joint_pp:=joint_pct-100*rowMeans(rates)]
  tab
}

# 直接按组读取压缩输入。只需同时保留一个组，核对全部字段和实际行序。
compare <- function(got,want,label) {
  if (!identical(names(got),names(want)) || nrow(got)!=nrow(want)) stop(label," 表头或行数不符")
  for (col in names(want)) {
    u <- got[[col]]
    v <- want[[col]]
    if (is.numeric(v)) {
      u <- as.numeric(u)
      ok <- identical(is.na(u),is.na(v)) && all(abs(u-v)<2e-9,na.rm=TRUE)
    } else ok <- identical(as.character(u),as.character(v))
    if (!ok) stop(label," 数值、缺失或行序不符 ",col)
  }
}
if (scope=="global") {
  auc <- fread("04_network/aucell/rice/auc.csv",check.names=FALSE)
  col <- match(edges$regulon,names(auc))
  stopifnot(!anyNA(col),setequal(auc$Cell,meta$metacell_id))
  constant <- vapply(auc, function(z) uniqueN(z)==1, logical(1))
  groups <- data.table(organ="ALL",cell_type="ALL")
} else if (scope=="organ") {
  groups <- unique(meta[,.(organ,cell_type="ALL")])
} else groups <- unique(meta[,.(organ,cell_type)])
setorder(groups,organ,cell_type)
robust <- read_tab(files[2])
stopifnot(nrow(robust)==187*nrow(groups), nrow(groups)==switch(scope,global=1,organ=8,cell_type=56))
con <- gzfile(files[1],"rt")
header <- readLines(con,n=1)
for (b in seq_len(nrow(groups))) {
  org <- groups$organ[b]
  label <- groups$cell_type[b]
  if (scope=="global") {
    want <- cbind(key,stats(x))
    want[,constant_activity:=as.integer(constant[col])]
    want[,within_organ_r:=residual(meta$organ)]
    want[,within_sample_r:=residual(meta$sample)]
    want[,within_sample_type_r:=residual(paste(meta$sample,meta$cell_type,sep=":"))]
  } else {
    ix <- which(meta$organ==org & (label=="ALL" | meta$cell_type==label))
    want <- cbind(copy(key)[,c("organ","cell_type"):=list(org,label)],stats(x[,ix,drop=FALSE]))
    for (rep_id in c("Rep1","Rep2")) {
      part <- ix[meta$sample[ix]==paste(org,rep_id,sep="_")]
      stopifnot(length(part)>0)
      tab <- stats(x[,part,drop=FALSE])
      if (scope=="cell_type") tab <- contrast(tab,part)
      setnames(tab,paste0(rep_id,"_",names(tab)))
      want <- cbind(want,tab)
    }
  }
  lines <- readLines(con,n=nrow(key))
  if (length(lines)!=nrow(key)) stop("结果截断 ",org," ",label)
  got <- fread(text=paste(c(header,lines),collapse="\n"),sep="\t",quote="",na.strings="NA")
  compare(got,want,paste(org,label,"all"))
  compare(robust[(b-1L)*187L+seq_len(187L)],want[marked],paste(org,label,"robust"))
}
if (length(readLines(con,n=1))) stop("全量表存在额外数据")
close(con)
cat("PASS 62A",scope,"groups",nrow(groups),"all",nrow(key)*nrow(groups),"robust",nrow(robust),"\n")

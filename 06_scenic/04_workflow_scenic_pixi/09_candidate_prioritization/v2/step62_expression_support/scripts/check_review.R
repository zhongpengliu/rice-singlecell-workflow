# 62B。只读 62A 全量数据及上游排名，从头复算分组标签、每条边的计数和汇总。
# 用法  check_review.R rice。五类汇总以及所有逐组行通过后显示 PASS 62B。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)
arg <- commandArgs(TRUE)
if (length(arg)!=1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",arg)) stop("用法  check_review.R 运行名")
root <- "09_candidate_prioritization/v2"
base <- file.path(root,"step62_expression_support")
out <- file.path(base,"review",arg)
read_tab <- function(...) fread(file=file.path(...),sep="\t",quote="",na.strings="NA")
files <- c("contexts.tsv.gz","robust_contexts.tsv","all_edges.tsv","robust_edges.tsv",
           "by_group.tsv","summary.tsv","by_tf.tsv")
if (!all(file.exists(file.path(out,files))) ||
    any(nzchar(Sys.readlink(c(dirname(out),out,file.path(out,files)))))) stop("请核对汇总目录")

verify <- function(actual,ref,label) {
  if (!identical(names(actual),names(ref)) || nrow(actual)!=nrow(ref)) stop(label," 表头或行数错误")
  for (k in names(ref)) {
    x <- actual[[k]]
    y <- ref[[k]]
    ok <- if (is.numeric(y)) {
      identical(is.na(x),is.na(y)) && all(abs(as.numeric(x)-y)<2e-9,na.rm=TRUE)
    } else identical(as.character(x),as.character(y))
    if (!isTRUE(ok)) stop(label," 字段或顺序错误 ",k)
  }
}
get_block <- function(con,header) {
  lines <- readLines(con,n=19424)
  if (length(lines)!=19424) stop("分组数据不足")
  fread(text=paste(c(header,lines),collapse="\n"),sep="\t",quote="",na.strings="NA")
}
id <- c("review_order","priority","TF","target")
index <- read_tab(root,"step61_ranking/ranking",arg,"ranked_edges.tsv")
setorder(index,review_order)
keys <- index[,..id]
focus <- index$stability_flag %in% "ALL_96"
stopifnot(nrow(index)==19424,sum(focus)==187,!anyDuplicated(index,by=c("TF","target")))
# 从 59 的原榜名次判定 RSS 去向。器官与跨器官合并的同类细胞不能互换。
top <- read_tab("08_sample_audit/step59/review/rice/top10.tsv")
top[,state:=fcase(is.na(kept10),"UNAVAILABLE",kept10,"KEPT",default="DROPPED")]
rss <- function(kind,label) {
  t <- top[grouping==kind & group==label]
  v <- t$state[match(index$regulon,t$regulon)]
  v[is.na(v)] <- "NOT_LISTED"
  v
}
meta <- read_tab("08_sample_audit/coverage/rice/replicates.tsv")
unknown <- meta[as.logical(is_unknown_cell_type),cell_type]
coverage <- unique(meta[,.(organ,cell_type)])
organs <- unique(coverage[,.(organ,cell_type="ALL")])
setorder(coverage,organ,cell_type)
setorder(organs,organ)
stopifnot(nrow(coverage)==56,nrow(organs)==8,nrow(top)==390)
# 分别取每份样本的两个系数。正负方向只在两份样本都能评估时判定。
eps <- 1e-10
direction <- function(p,s) {
  ifelse(p>eps & s>eps,1L,ifelse(p< -eps & s< -eps,-1L,0L))
}
check_group <- function(d,org,cell) {
  stopifnot(all(d$organ==org),all(d$cell_type==cell))
  verify(d[,..id],keys,"62A groups")
  z <- d[,.(review_order,priority,TF,target,organ,cell_type)]
  is_type <- cell!="ALL"
  z[,rss_organ:=rss("organ",org)]
  z[,rss_type:=if (is_type) rss("cell_type",if(cell %in% unknown) "Unknown" else cell) else NA_character_]
  ok <- with(d,pmin(Rep1_n_mc,Rep2_n_mc)>=10 &
               pmin(Rep1_tf_n,Rep1_target_n,Rep2_tf_n,Rep2_target_n)>=3 &
               is.finite(Rep1_pearson) & is.finite(Rep2_pearson) &
               is.finite(Rep1_spearman) & is.finite(Rep2_spearman))
  stopifnot(all(ok==(d$Rep1_status=="OK" & d$Rep2_status=="OK")))
  u <- direction(d$Rep1_pearson,d$Rep1_spearman)
  v <- direction(d$Rep2_pearson,d$Rep2_spearman)
  z[,paired:=fcase(!ok,"UNAVAILABLE",u+v==2,"BOTH_POS",u+v== -2,"BOTH_NEG",
                   u*v== -1,"OPPOSITE",default="MIXED")]
  z[,min_corr:=with(d,pmin(Rep1_pearson,Rep1_spearman,Rep2_pearson,Rep2_spearman))]
  z[!ok,min_corr:=NA_real_]
  z[,min_joint:=pmin(d$Rep1_joint_n,d$Rep2_joint_n)]
  z[,co_positive:=as.integer(paired=="BOTH_POS" & min_joint>=3)]
  z[!ok,co_positive:=NA_integer_]
  cols <- c("min_delta_pp","min_equal_pp","higher","localized","sensitivity")
  z[,(cols):=rep(list(NA_real_),5)]
  if (is_type) {
    can <- ok & pmin(d$Rep1_other_mc,d$Rep2_other_mc)>=10 & !cell %in% unknown
    z[,min_delta_pp:=pmin(d$Rep1_delta_joint_pp,d$Rep2_delta_joint_pp)]
    z[,min_equal_pp:=pmin(d$Rep1_equal_joint_pp,d$Rep2_equal_joint_pp)]
    improve <- with(d,pmin(Rep1_delta_tf,Rep2_delta_tf,Rep1_delta_target,Rep2_delta_target)>eps)
    z[can,higher:=as.numeric(improve[can] & min_delta_pp>eps)]
    z[can,localized:=as.numeric(co_positive==1 & higher==1 & min_equal_pp>eps)]
    z[can,sensitivity:=as.numeric(localized==1 & min_corr>=.30 & pmin(min_delta_pp,min_equal_pp)>=10)]
  }
  z
}


# 按上游器官和细胞类型次序逐块复算，检查所有分组和 187 条子集。
open_part <- function(level) gzfile(file.path(base,level,arg,"all.tsv.gz"),"rt")
finish <- function(con) {
  if (length(readLines(con,n=1))) stop("发现额外记录")
  close(con)
}
g <- open_part("global")
h <- readLines(g,n=1)
w <- get_block(g,h)
finish(g)
verify(w[,..id],keys,"global")
e <- cbind(index[,.(review_order,priority,TF,target,regulon,binding,model_status=status)],
           w[,setdiff(names(w),id),with=FALSE])
e[,r_minus_within_organ:=pearson-within_organ_r]
small <- read_tab(out,"robust_contexts.tsv")
stopifnot(nrow(small)==187*64)
all_con <- gzfile(file.path(out,files[1]),"rt")
all_header <- readLines(all_con,n=1)
labels <- rep("",nrow(e))
group_rows <- list()
block <- 0L
for (level in c("organ","cell_type")) {
  groups <- if (level=="organ") organs else coverage
  a <- open_part(level)
  header <- readLines(a,n=1)
  for (k in seq_len(nrow(groups))) {
    org <- groups$organ[k]
    cell <- groups$cell_type[k]
    z <- check_group(get_block(a,header),org,cell)
    verify(get_block(all_con,all_header),z,paste(org,cell,"all"))
    verify(small[block*187L+seq_len(187L)],z[focus],paste(org,cell,"robust"))
    block <- block+1L
    flags <- z[,.(evaluable=paired!="UNAVAILABLE",positive=paired=="BOTH_POS",
                  negative=paired=="BOTH_NEG",opposite=paired=="OPPOSITE",mixed=paired=="MIXED",
                  co_positive=co_positive %in% 1,comparable=!is.na(localized),higher=higher %in% 1,
                  localized=localized %in% 1,sensitivity=sensitivity %in% 1)]
    if (level=="organ") flags[,c("comparable","higher","localized","sensitivity"):=NA]
    for (co in c("robust","remaining")) {
      ix <- if (co=="robust") focus else !focus
      group_rows[[length(group_rows)+1L]] <- cbind(data.table(organ=org,cell_type=cell,cohort=co,edges=sum(ix)),
                                                 flags[ix,lapply(.SD,sum)])
    }
    if (level=="organ") flags <- flags[,1:6,with=FALSE]
    if (k==1) total <- as.matrix(flags)*1L else total <- total+as.matrix(flags)
    hit <- which(z$localized==1)
    if (length(hit)) {
      name <- paste(org,cell,sep="=")
      labels[hit] <- ifelse(labels[hit]=="",name,paste(labels[hit],name,sep="|"))
    }
  }
  finish(a)
  colnames(total) <- paste(level,colnames(total),sep="_")
  e <- cbind(e,as.data.table(total))
}
finish(all_con)
e[,localized_types:=fifelse(cell_type_comparable==0,NA_character_,fifelse(labels=="","NONE",labels))]
verify(read_tab(out,"by_group.tsv"),rbindlist(group_rows),"by_group")
verify(read_tab(out,"all_edges.tsv"),e,"all_edges")
verify(read_tab(out,"robust_edges.tsv"),e[focus],"robust_edges")

# 每条关系在一个队列中只计一次。核对 5 个队列及按 TF 分组的全部统计。
counts <- function(d) with(d,list(
  edges=length(TF),TFs=uniqueN(TF),targets=uniqueN(target),
  overall_positive=sum(status=="OK" & pearson>eps & spearman>eps),
  within_organ_negative=sum(pearson>eps & within_organ_r< -eps),
  within_stratum_negative=sum(pearson>eps & within_sample_type_r< -eps),
  organ_evaluable=sum(organ_evaluable>0),organ_co_positive=sum(organ_co_positive>0),
  organ_opposite=sum(organ_opposite>0),type_evaluable=sum(cell_type_evaluable>0),
  type_co_positive=sum(cell_type_co_positive>0),type_opposite=sum(cell_type_opposite>0),
  type_comparable=sum(cell_type_comparable>0),type_higher=sum(cell_type_higher>0),
  localized=sum(cell_type_localized>0),sensitivity=sum(cell_type_sensitivity>0)))
cohorts <- list(all=e,robust=e[focus],remaining=e[!focus],"01A"=e[priority=="01A"],"01B"=e[priority=="01B"])
stats <- rbindlist(lapply(cohorts,counts),idcol="cohort")
verify(read_tab(out,"summary.tsv"),stats,"summary")
per_tf <- function(t) {
  ids <- sort(unique(t$TF),method="radix")
  r <- rbindlist(lapply(ids,function(tf) counts(t[TF==tf])))
  r[,TFs:=NULL]
  cbind(data.table(TF=ids),r)
}
by_tf <- rbindlist(lapply(cohorts[c("robust","remaining")],per_tf),idcol="cohort")
verify(read_tab(out,"by_tf.tsv"),by_tf,"by_tf")
cat("PASS 62B",nrow(e),"edges",sum(focus),"robust",block*nrow(e),"contexts",
    nrow(small),"robust contexts",stats[cohort=="robust",localized],"localized\n")

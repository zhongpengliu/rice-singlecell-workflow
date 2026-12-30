# 61 独立复检。读 06–08 上游分表，在内存重建五张表，成功末行 PASS 61。
# 不调用处理脚本，也不读取第 50、58、59 步的汇总或第 60 步交叉表。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)
args <- commandArgs(TRUE)
if (length(args)!=1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args[1]))
  stop("用法  check_prioritization.R rice")
out <- file.path("09_candidate_prioritization/v2/step61_ranking/ranking",args[1])
if (!dir.exists(out) || nzchar(Sys.readlink(out)) || nzchar(Sys.readlink(dirname(out))))
  stop("请指定已有的真实结果目录")
read_table <- function(...) fread(file=file.path(...),sep="\t",quote="",na.strings="NA",
                                  header=TRUE,colClasses="character",showProgress=FALSE)
v <- function(folder,name) read_table("07_validation",folder,"rice",name)
a <- function(path) read_table("08_sample_audit",path)
key <- c("TF","target")

# 表头、行序、空值和内容都要符合。仅允许上游 R 文件反复读写造成的浮点末位差。
verify <- function(name,want) {
  file <- file.path(out,paste0(name,".tsv"))
  if (nzchar(Sys.readlink(file))) stop("结果文件为链接 ",file)
  got <- read_table(file)
  if (!identical(names(got),names(want)) || nrow(got)!=nrow(want)) stop(name," 表头或行数不同")
  for (k in names(want)) {
    x <- got[[k]]
    y <- as.character(want[[k]])
    equal <- identical(x,y)
    if (k %in% c("RSS","spearman","centered_spearman","known_ge3_spearman","sample")) {
      i <- !is.na(y)
      equal <- identical(is.na(x),!i) && isTRUE(all(abs(as.numeric(x[i])-as.numeric(y[i])) < 1e-12))
    }
    if (!equal) stop(name," 列或排序不符 ",k)
  }
  cat("OK",name,nrow(got),"rows",ncol(got),"columns\n")
}

# 从第 42 步完整成员、45–48 的分表还原关系、峰对和两个 TF 层面的检验。
x <- read_table("06_downstream/importance/rice/tf_target.tsv")[TF!=target]
d <- v("dap","edges.tsv")[,.(TF,target,source,dap_status=status,chrom)]
g <- v("evidence","graded_edges.tsv")[,.(TF,target,grade,supporting_gsms)]
m <- v("enrichment","match/matches.tsv")[target==gene,.(TF,target,match_status=status)]
p <- v("motif_position","position/by_edge.tsv")
p[,near50:=as.integer(!is.na(max_bp) & as.numeric(max_bp)<=50)]
p <- p[,.(TF,target,near50,max_bp,motif_id,site_start0,site_end0,site_strand)]
stopifnot(nrow(x)==19424,uniqueN(x,by=key)==19424,fsetequal(d[,..key],x[,..key]),
          nrow(g)==628,fsetequal(g[,..key],p[,..key]),nrow(m)==1545)
for (table in list(d,g,m,p)) {
  stopifnot(!anyDuplicated(table,by=key),nrow(fsetdiff(table[,..key],x[,..key]))==0)
  x <- merge(x,table,by=key,all.x=TRUE)
}
x[,review_sequence:=as.integer(chrom %in% c("ChrSy","ChrUn"))]
bg <- v("enrichment","permute/by_tf.tsv")
pos <- v("motif_position","centrality/by_tf.tsv")
# 两项检验各用本来的全套非缺失 P 值做 BH，然后才取 P1。
bg[!is.na(p_empirical),q:=p.adjust(as.numeric(p_empirical),"BH")]
pos[!is.na(p_upper),q:=p.adjust(as.numeric(p_upper),"BH")]
bg <- bg[endpoint=="P1",.(TF,tf_bg_p1_pass=as.integer(q<.05 & as.numeric(observed)>as.numeric(background_expected)))]
pos <- pos[group=="P1",.(TF,tf_pos_p1_pass=as.integer(q<=.05))]
x <- merge(merge(x,bg,by="TF",all.x=TRUE),pos,by="TF",all.x=TRUE)

# 第 49 步按四个半径重数命中。只有普通序列 P1 能达到 96 次。
z <- v("robustness","grid/by_edge.tsv")
stopifnot(!anyDuplicated(z,by=c(key,"rule","p_limit")),
          fsetequal(unique(z[,..key]),g[grade %in% c("P1","P2"),..key]))
z[,scope:=1L+as.integer(!chrom %in% c("ChrSy","ChrUn"))]
z[,n:=0L]
for (bp in c(25,50,100,200)) {
  z[,n:=n+(!is.na(any_bp) & as.numeric(any_bp)<=bp)+(!is.na(fixed_bp) & as.numeric(fixed_bp)<=bp)]
}
grid <- z[,.(included=8L*sum(scope),evaluable=8L*sum(scope*as.integer(evaluable)),
             hits=sum(n*scope),strict_missing=all(evaluable[p_limit=="1e-5"]=="0")),by=key]
fixed <- z[p_limit=="1e-4" & ((grade=="P1" & rule=="max") | (grade=="P2" & rule=="median")),
           .(TF,target,fixed_near50=as.integer(!is.na(fixed_bp) & as.numeric(fixed_bp)<=50))]
x <- merge(x,merge(grid,fixed,by=key),by=key,all.x=TRUE)
x[!is.na(included),stability_flag:="OTHER"]
x[grade=="P1" & near50==1 & included==96 & evaluable==96 & hits==96,stability_flag:="ALL_96"]
x[grade=="P1" & near50==1 & included==96 & evaluable==64 & hits==64 & strict_missing,stability_flag:="LIMITED_64"]
stopifnot(x[stability_flag=="ALL_96",.N]==187,x[stability_flag=="LIMITED_64",.N]==4)

# 以第 39 步原榜为准，从第 59 步 11 份对照全榜重新找名次。只有前八项参与判定。
ids <- c("grouping","group","regulon")
full <- read_table("06_downstream/rss/rice/rss_ranks.tsv")
contexts <- full[as.integer(rank)<=10,.(grouping,group,regulon,rank=as.integer(rank),RSS)]
scores <- rbind(a("step59/rss/rice/scores.tsv"),a("step59/sensitivity/rice/scores.tsv"))
stopifnot(!anyDuplicated(scores,by=c(ids,"scenario")),nrow(contexts)==390,!anyDuplicated(contexts,by=ids))
tests <- c("Rep1","Rep2","sample_equal","type_equal","no_flag","known","min3","combined",
           "six_organs","six_Rep1","six_Rep2")
stopifnot(setequal(scores$scenario,c("full",tests)))
for (s in tests) {
  part <- scores[scenario==s,.(grouping,group,regulon,value=as.integer(rank))]
  setnames(part,"value",paste0("rank_",s))
  contexts <- merge(contexts,part,by=ids,all.x=TRUE)
}
ranks <- as.matrix(contexts[,paste0("rank_",tests[1:8]),with=FALSE])
contexts[,n_available:=rowSums(!is.na(ranks))]
for (k in c(5L,10L)) {
  keep <- rowSums(ranks<=k)==8L
  keep[contexts$rank>k] <- NA
  contexts[,(paste0("kept",k)):=keep]
}
stopifnot(contexts[kept10==TRUE,.N]==277,contexts[is.na(kept10),.N]==30)

# 用第 59 步按样本统计的 112 行还原第 57 步器官及类型覆盖。
comp <- a("step59/composition/rice/composition.tsv")
comp[,label:=ifelse(is_unknown_cell_type=="TRUE","Unknown",cell_type)]
group_sizes <- function(kind) {
  group_name <- if (kind=="organ") comp$organ else comp$label
  comp[,.(grouping=kind,organs=paste(sort(unique(organ),method="radix"),collapse="|"),
          samples=uniqueN(sample),cells=sum(as.integer(n_cells)),metacells=sum(as.integer(n_mc)),
          includes_flag_leaf=as.integer("Flag_Leaf" %in% organ)),by=.(group=group_name)]
}
sizes <- rbind(group_sizes("organ"),group_sizes("cell_type"))
stopifnot(nrow(sizes)==39,nrow(comp)==112)
contexts <- merge(contexts,sizes,by=c("grouping","group"))
mapping <- unique(x[,.(TF,regulon)])
stopifnot(nrow(mapping)==140,!anyDuplicated(mapping$TF),!anyDuplicated(mapping$regulon))
contexts <- merge(contexts,mapping,by="regulon")
setcolorder(contexts,c("TF","grouping","group","regulon"))
setorder(contexts,grouping,group,rank)
verify("contexts",contexts)

# 主模型直接读 16 个样本 ID 的拟合文件，模型边界不改变排名。
fit <- a("step58/fits/samples/rice/fits.tsv")[method=="bobyqa",.(regulon,status,boundary,sample=unit)]
pairs <- a("step58/pairs/rice/regulons.tsv")[,.(regulon,positive_mc,positive_pairs,spearman,
                                                centered_spearman,known_ge3_spearman)]
totals <- contexts[,.(n_top10=.N,n_retained=sum(kept10,na.rm=TRUE),
                      n_dropped=sum(!kept10,na.rm=TRUE),n_unavailable=sum(is.na(kept10))),by=regulon]
models <- merge(merge(fit,pairs,by="regulon"),totals,by="regulon",all.x=TRUE)
stopifnot(nrow(models)==140,!anyDuplicated(models$regulon),setequal(mapping$regulon,models$regulon))
models[is.na(n_top10),c("n_top10","n_unavailable"):=list(0L,0L)]
models[,n_evaluable:=n_top10-n_unavailable]
models[,pattern:=fcase(n_top10==0,"not_listed",n_evaluable==0,"unavailable",
                       n_retained==0,"none_retained",n_dropped==0,"all_comparable",default="mixed")]
models[n_evaluable==0,c("n_retained","n_dropped"):=list(NA_integer_,NA_integer_)]
x <- merge(x,models,by="regulon")

# 逐层重建优先级，用分组排名和交错排序核对同档轮次。验证展示顺序及 TF 内名次。
x[,binding:=fcase(stability_flag=="ALL_96","P1_ALL_96",stability_flag=="LIMITED_64","P1_LIMITED_64",
                  grade=="P1" & near50==1,"P1_NEAR50",grade=="P1","P1_OTHER",
                  grade=="P2" & near50==1,"P2_NEAR50",grade=="P2","P2_OTHER",
                  !is.na(grade),grade,default=NA_character_)]
x[is.na(binding),binding:=dap_status]
tiers <- c(P1_ALL_96=1,P1_LIMITED_64=2,P1_NEAR50=2,P1_OTHER=3,P2_NEAR50=4,P2_OTHER=5,
           P3=6,P4=7,SUMMIT_MULTI=8,SUMMIT_ONE=9,INTERVAL_ONLY=10,COLD_OVERLAP=10,
           NO_OVERLAP=11,NO_ASSAY=11,OUT_OF_SCOPE=11)
stopifnot(nrow(x)==19424,all(x$binding %in% names(tiers)))
x[,priority:=sprintf("%02d%s",tiers[binding],fcase(n_retained>0 & n_dropped==0,"A",
                                                   n_retained>0,"B",default="C"))]
x[,turn:=frankv(data.table(bp=as.numeric(max_bp),weight=-as.numeric(importance),gene=target),
                cols=c("bp","weight","gene"),ties.method="first",na.last=TRUE),by=.(TF,priority)]
setorder(x,priority,turn,TF)
x[,review_order:=.I]
x[,tf_rank:=seq_len(.N),by=TF]
cols <- c("review_order","priority","tf_rank","TF","target","regulon","binding","pattern",
          "n_retained","n_evaluable","n_unavailable","status","boundary","tf_bg_p1_pass",
          "tf_pos_p1_pass","grade","near50","fixed_near50","max_bp","included","evaluable",
          "hits","stability_flag","match_status","review_sequence","importance","in_gmt","source",
          "dap_status","chrom","motif_id","site_start0","site_end0","site_strand","supporting_gsms",
          "motif_grade","turn")
verify("ranked_edges",x[,..cols])
verify("robust",x[stability_flag=="ALL_96",..cols])

first <- x[tf_rank==1,.(TF,regulon,first_target=target,first_order=review_order,priority,binding,
                       tf_bg_p1_pass,tf_pos_p1_pass)]
n <- x[,.(edges=.N,assayed=sum(!dap_status %in% c("NO_ASSAY","OUT_OF_SCOPE")),
         supported=sum(!is.na(grade)),p1=sum(grade %in% "P1"),robust=sum(stability_flag %in% "ALL_96")),by=TF]
leaders <- merge(merge(first,n,by="TF"),models,by="regulon")
# 按原榜顺序拼接可回查的分组。空名单保留 NA，可比性由相应数量列区分。
contexts[,label:=paste0(grouping,"=",group)]
lists <- contexts[,.(retained_groups=paste(label[kept10 %in% TRUE],collapse="|"),
                     dropped_groups=paste(label[kept10 %in% FALSE],collapse="|"),
                     unavailable_groups=paste(label[is.na(kept10)],collapse="|")),by=regulon]
for (k in names(lists)[-1]) set(lists,which(lists[[k]]==""),k,NA_character_)
leaders <- merge(leaders,lists,by="regulon",all.x=TRUE)
setorder(leaders,first_order)
stopifnot(nrow(leaders)==140,sum(leaders$assayed)==1999,sum(leaders$supported)==628,
          sum(leaders$p1)==364,sum(leaders$robust>0)==7)
verify("by_tf",leaders[,.(TF,regulon,first_target,first_order,priority,binding,edges,assayed,
       supported,p1,robust,pattern,n_top10,n_retained,n_dropped,n_evaluable,n_unavailable,status,
       boundary,sample,positive_mc,positive_pairs,spearman,centered_spearman,known_ge3_spearman,
       tf_bg_p1_pass,tf_pos_p1_pass,retained_groups,dropped_groups,unavailable_groups)])
summary <- x[,.(edges=.N,TFs=uniqueN(TF),targets=uniqueN(target),regular=sum(status=="REGULAR"),
               boundary=sum(status=="BOUNDARY"),constant=sum(status=="CONSTANT")),by=.(priority,binding,pattern)]
setorder(summary,priority,binding,pattern)
verify("summary",summary)
cat("PASS 61 edges",nrow(x),"TFs",nrow(leaders),"robust",sum(leaders$robust),
    "01A",x[priority=="01A",.N],"01B",x[priority=="01B",.N],"contexts",nrow(contexts),"\n")

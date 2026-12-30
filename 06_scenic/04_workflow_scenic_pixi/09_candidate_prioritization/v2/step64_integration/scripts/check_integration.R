# 64A 独立复检。运行 check_integration.R rice。直接使用 50、58、59 的结果和 62A 两份样本。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)
args <- commandArgs(TRUE)
if (length(args)!=1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args)) stop("请输入运行名，例如 rice")
root <- "09_candidate_prioritization/v2"
s62 <- file.path(root,"step62_expression_support")
s63 <- file.path(root,"step63_robustness")
here <- file.path(root,"step64_integration")
out <- file.path(here,"evidence",args)
read_tab <- function(...) fread(file=file.path(...),sep="\t",quote="",na.strings="NA",showProgress=FALSE)
if (!dir.exists(out) || any(nzchar(Sys.readlink(c(here,dirname(out),out))))) stop("请检查结果目录")
verify <- function(name,ref) {
  p <- file.path(out,paste0(name,".tsv"))
  if (!file.exists(p) || nzchar(Sys.readlink(p))) stop("文件缺失或为链接 ",name)
  got <- read_tab(p)
  if (!identical(names(got),names(ref)) || nrow(got)!=nrow(ref)) stop(name," 列名或行数不符")
  for (k in names(ref)) {
    u <- got[[k]]
    v <- ref[[k]]
    if (is.numeric(v)) {
      u <- as.numeric(u)
      ok <- identical(is.na(u),is.na(v)) && all(abs(u-v)<2e-9,na.rm=TRUE)
    } else ok <- identical(as.character(u),as.character(v))
    if (!ok) stop(name," 行序、数值或缺失不符 ",k)
  }
  cat("OK",name,nrow(got),"rows\n")
}

# 以 61 的主键和顺序为索引，分开恢复结合、样本设计与转录因子层面的证据。
ranked <- read_tab(root,"step61_ranking/ranking",args,"ranked_edges.tsv")
setorder(ranked,review_order)
from_edges <- function(tab) {
  stopifnot(nrow(tab)==19424,!anyDuplicated(tab,by=c("TF","target")))
  idx <- tab[ranked,on=.(TF,target),which=TRUE]
  stopifnot(!anyNA(idx))
  tab[idx]
}
stopifnot(!anyDuplicated(ranked,by=c("TF","target")),identical(ranked$review_order,1:19424))
v <- from_edges(read_tab("07_validation/integration/rice/all_edges.tsv"))
case <- v$stability_flag %in% "ALL_96"
stopifnot(sum(case)==187,all(case==(ranked$binding=="P1_ALL_96")),all(v$TF!=v$target))
bind <- v$dap_status
bind[v$grade %in% c("P3","P4")] <- v$grade[v$grade %in% c("P3","P4")]
for (label in c("P1","P2")) {
  ii <- which(v$grade==label)
  bind[ii] <- paste0(label,ifelse(v$near50[ii]==1,"_NEAR50","_OTHER"))
}
bind[v$stability_flag %in% "LIMITED_64"] <- "P1_LIMITED_64"
bind[case] <- "P1_ALL_96"
stopifnot(identical(bind,ranked$binding))
x <- cbind(ranked[,.(review_order,priority,TF,target,regulon,tf_rank,binding)],
           v[,.(dap_grade=grade,source,dap_status,dap_match_status=match_status,near50,fixed_near50,max_bp,
                 included,evaluable,hits,stability_flag,chrom,site_start0,site_end0,site_strand,supporting_gsms,motif_id)])
motifs <- read_tab("02_database/motif_selection/selected_pairs.tsv")
site <- motifs[x,on=.(gene_id=TF,motif_id),which=TRUE]
stopifnot(all(is.na(site)==is.na(x$motif_id)))
x[,motif_link_grade:=motifs$grade[site]]
x[,motif_basis:=motifs$evidence_basis[site]]
x <- cbind(x,v[,.(importance,in_gmt,review_sequence)])
model <- read_tab("08_sample_audit/step58/review/rice/variance.tsv")
model <- model[match(x$regulon,regulon)]
stopifnot(all(model$regulon==x$regulon))
x[,model_status:=model$status]
x[,boundary:=model$boundary]
top <- read_tab("08_sample_audit/step59/review/rice/top10.tsv")
cols <- paste0("rank_",c("Rep1","Rep2","sample_equal","type_equal","no_flag","known","min3","combined"))
ranks <- as.matrix(top[,..cols])
top[,kept:=ifelse(complete.cases(ranks),rowSums(ranks<=10)==8,NA)]
stopifnot(identical(top$kept,top$kept10))
n <- top[,.(yes=sum(kept,na.rm=TRUE),can=sum(!is.na(kept)),miss=sum(is.na(kept))),by=regulon]
tot <- n[x,on="regulon",.(yes,can,miss)]
tot[is.na(can),c("yes","can","miss"):=0L]
x[,pattern:=with(tot,fcase(yes==can & can>0,"all_comparable",yes>0,"mixed",
                           can>0,"none_retained",miss>0,"unavailable",default="not_listed"))]
x[,n_retained:=ifelse(tot$can>0,tot$yes,NA_integer_)]
x[,n_evaluable:=tot$can]
x[,n_unavailable:=tot$miss]
bg <- read_tab("07_validation/enrichment/rice/permute/by_tf.tsv")[endpoint=="P1"]
bg <- bg[match(x$TF,TF)]
x[,tf_bg_p1_pass:=as.integer(bg$q_BH<.05 & bg$observed>bg$background_expected)]
x[,tf_pos_p1_pass:=v$tf_pos_p1_pass]

# 从全局表达和可比组数重新分 MAIN10 层，不使用 63B 的匹配文件。
z <- from_edges(read_tab(s62,"review",args,"all_edges.tsv"))
a <- from_edges(read_tab(s63,"sensitivity",args,"all_edges.tsv"))
x <- cbind(x,z[,.(pearson,spearman,within_organ_r,within_sample_r,within_sample_type_r)])
x[,eligible_10:=z$cell_type_comparable]
x[,eligible_15:=a$eligible_15]
x[,eligible_20:=a$eligible_20]
x[,base_groups:=z$cell_type_localized]
x[,strict_groups:=z$cell_type_sensitivity]
x <- cbind(x,a[,.(opposite_groups,strong_opposite_groups,settings_tested,settings_hit,hit_fraction,all_27)])
x[,expr_role:=ifelse(case,"focus","reference")]
pool <- x$TF %in% x$TF[case]
x[,expr_match_status:=fcase(!pool,"OTHER_TF",eligible_10==0,"UNAVAILABLE",default="MATCHED")]
idx <- which(x$expr_match_status=="MATCHED")
x[idx,expr_block:=paste(TF,floor(log2(z$mean_target[idx])),pmin(9,floor(z$target_pct[idx]/10)),
                         ceiling(eligible_10/5)-1,sep=":")]
x[idx,expr_n_focus:=sum(expr_role=="focus"),by=expr_block]
x[idx,expr_n_reference:=sum(expr_role=="reference"),by=expr_block]
x[expr_n_reference==0,expr_match_status:="NO_REFERENCE"]
x[expr_n_focus==0,expr_match_status:="NO_FOCUS"]
verify("all_edges",x)

# 直接检查 187 × 56 组的两份样本，逐组算方向、组内差值及可过的门槛数。
d <- read_tab(s62,"cell_type",args,"robust.tsv")
setorder(d,review_order,organ,cell_type)
stopifnot(nrow(d)==10472,!anyDuplicated(d,by=c("TF","target","organ","cell_type")))
meta <- read_tab("08_sample_audit/coverage/rice/replicates.tsv")
unknown <- meta[as.logical(is_unknown_cell_type),cell_type]
corr <- as.matrix(d[,.(Rep1_pearson,Rep1_spearman,Rep2_pearson,Rep2_spearman)])
delta <- as.matrix(d[,.(Rep1_delta_joint_pp,Rep1_equal_joint_pp,Rep2_delta_joint_pp,Rep2_equal_joint_pp)])
means <- as.matrix(d[,.(Rep1_delta_tf,Rep1_delta_target,Rep2_delta_tf,Rep2_delta_target)])
eps <- 1e-10
y <- d[,.(review_order,priority,TF,target,organ,cell_type,min_mc=pmin(Rep1_n_mc,Rep2_n_mc),
          min_other_mc=pmin(Rep1_other_mc,Rep2_other_mc),min_joint=pmin(Rep1_joint_n,Rep2_joint_n))]
ok <- d$Rep1_status=="OK" & d$Rep2_status=="OK"
can <- ok & !y$cell_type %in% unknown & y$min_other_mc>=10
small <- pmin(y$min_mc,y$min_other_mc)
y[,min_corr:=ifelse(can,apply(corr,1,min),NA_real_)]
y[,min_pp:=ifelse(can,apply(delta,1,min),NA_real_)]
signs <- ifelse(corr>eps,1L,ifelse(corr< -eps,-1L,0L))
v1 <- rowSums(signs[,1:2])
v2 <- rowSums(signs[,3:4])
same_pos <- v1+v2==4
opp <- v1*v2== -4
flag <- function(q) ifelse(can,as.integer(q),NA_integer_)
y[,base:=flag(same_pos & min_joint>=3 & apply(means,1,min)>eps & min_pp>eps)]
y[,strict:=flag(base==1 & min_corr>=.30 & min_pp>=10)]
y[,opposite:=flag(opp)]
y[,strong_opposite:=flag(opp & min_joint>=3 & apply(abs(corr),1,min)>=.30)]
nm <- (small>=10)+(small>=15)+(small>=20)
y[,settings_tested:=ifelse(can,nm*9L,0L)]
y[,settings_hit:=base*nm*((min_corr>=.2)+(min_corr>=.3)+(min_corr>=.4))*
                            ((min_pp>=5)+(min_pp>=10)+(min_pp>=15))]
y <- cbind(y,d[,.(Rep1_n_mc,Rep1_joint_n,Rep1_pearson,Rep1_spearman,Rep2_n_mc,Rep2_joint_n,Rep2_pearson,Rep2_spearman)])
y[,paired:=fcase(!ok,"UNAVAILABLE",same_pos,"BOTH_POS",v1+v2== -4,"BOTH_NEG",opp,"OPPOSITE",default="MIXED")]
top[,state:=fcase(is.na(kept),"UNAVAILABLE",kept,"KEPT",default="DROPPED")]
rss <- function(kind,label) {
  ids <- data.table(grouping=kind,group=label,regulon=paste0(y$TF,"(+)"))
  result <- top[ids,on=.(grouping,group,regulon),state]
  result[is.na(result)] <- "NOT_LISTED"
  result
}
y[,rss_organ:=rss("organ",organ)]
y[,rss_type:=rss("cell_type",ifelse(cell_type %in% unknown,"Unknown",cell_type))]
verify("robust_contexts",y)

p <- read_tab(s63,"permutation",args,"tests.tsv")
q <- read_tab(s63,"comparison",args,"contrasts.tsv")
idx <- q[p,on=.(design,setting,weighting),which=TRUE]
stopifnot(nrow(p)==16,!anyNA(idx),all(abs(p.adjust(p$p_two_sided,"holm")-p$p_holm)<1e-10))
cohort <- cbind(q[idx,.(design,setting,weighting,n_tf,n_focus,n_ref,focus_pct,ref_pct,diff_pp)],
                p[,.(blocks,permutations,null_lo_pp,null_hi_pp,p_two_sided,p_holm)])
verify("cohort_tests",cohort)
cat("PASS 64A",nrow(x),"edges",sum(case),"focus",nrow(y),"contexts",nrow(p),"tests\n")

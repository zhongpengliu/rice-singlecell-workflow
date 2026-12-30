# 64B 只读复检。运行 check_grades.R rice。由 50 的重点键和 63A 的逐设置表直接重建分档。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)
args <- commandArgs(TRUE)
if (length(args)!=1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args)) stop("请输入运行名，例如 rice")
root <- "09_candidate_prioritization/v2"
s62 <- file.path(root,"step62_expression_support")
s63 <- file.path(root,"step63_robustness")
here <- file.path(root,"step64_integration")
out <- file.path(here,"graded",args)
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

src <- file.path(here,"evidence",args)
x <- read_tab(src,"all_edges.tsv")
site <- read_tab("07_validation/integration/rice/robust_edges.tsv")
ids <- c("review_order","priority","TF","target")
core <- !is.na(site[x,on=.(TF,target),which=TRUE])
stopifnot(nrow(x)==19424L,identical(x$review_order,1:19424),!anyDuplicated(x,by=c("TF","target")),
          sum(core)==187L,all(core==(x$binding=="P1_ALL_96")))
con <- gzfile(file.path(s63,"sensitivity",args,"support.tsv.gz"),"rt")
support <- fread(text=paste(readLines(con),collapse="\n"),sep="\t",na.strings="NA")
close(con)
stopifnot(nrow(support)==28*19424,uniqueN(support$setting)==28,
          !anyDuplicated(support,by=c("review_order","setting")),
          all(x$TF[support$review_order]==support$TF),all(x$target[support$review_order]==support$target))
tab <- support[setting!="BASE",.(tested=sum(eligible_groups>0),passed=sum(hit_groups>0)),by=review_order]
setorder(tab,review_order)
outcome <- function(code) {
  part <- support[setting==code]
  setorder(part,review_order)
  stopifnot(nrow(part)==19424)
  part
}
base <- outcome("BASE")
strict <- outcome("M10_R30_D10")
tight <- outcome("M20_R40_D15")
stopifnot(all(base$eligible_groups==x$eligible_10),all(strict$hit_groups==x$strict_groups),
          all(tight$eligible_groups==x$eligible_20),all(tab$tested==x$settings_tested),
          all(tab$passed[tab$tested>0]==x$settings_hit[tab$tested>0]),
          all((tight$hit_groups>0)==(tab$passed==27)))
all27 <- ifelse(tight$eligible_groups>0,as.integer(tight$hit_groups>0),NA_integer_)
level <- fcase(tight$hit_groups>0,"ALL_27",strict$hit_groups>0,"STRICT",base$hit_groups>0,"BASE_ONLY",
               base$eligible_groups==0,"UNAVAILABLE",default="NO_HIT")

# 重点以试验稳定集合为边界。参考关系按原 P1–P4 或峰类别单列。
grade <- paste0("REF_",x$dap_status)
grade[x$dap_status %in% c("SUMMIT_MULTI","SUMMIT_ONE","INTERVAL_ONLY","COLD_OVERLAP")] <- "REF_PEAK"
grade[x$dap_grade %in% "P1"] <- "REF_P1"
grade[x$dap_grade %in% "P2"] <- "REF_P2"
grade[x$dap_grade %in% c("P3","P4")] <- "REF_P34"
codes <- c(ALL_27="G1",STRICT="G2",BASE_ONLY="G3",NO_HIT="G4",UNAVAILABLE="GU")
grade[core] <- unname(codes[level[core]])
old <- read_tab(s63,"comparison",args,"robust.tsv")
old <- old[x[core],on=.(TF,target)]
stopifnot(all(x$expr_match_status[core]==old$match_status),
          all(x$strong_opposite_groups[core]==old$strong_opposite_groups))
flag <- rep("REFERENCE",nrow(x))
flag[core] <- paste(ifelse(old$match_status=="MATCHED","MATCHED","NO_REF"),
                    ifelse(old$strong_opposite_groups>0,"STRONG","NO_STRONG"),sep="_")
flag[core & base$eligible_groups==0] <- "UNAVAILABLE"
result <- x[,..ids]
result[,final_grade:=grade]
result[,expression_level:=level]
result[,review_flag:=flag]
result <- cbind(result,x[,.(binding,dap_grade,dap_match_status,expr_match_status,model_status,pattern,
                  tf_bg_p1_pass,tf_pos_p1_pass,motif_link_grade,motif_basis,review_sequence)],
                data.table(eligible_10=base$eligible_groups,base_groups=base$hit_groups,
                  strict_groups=strict$hit_groups,settings_tested=tab$tested,
                  settings_hit=ifelse(tab$tested>0,tab$passed,NA_integer_),all_27=all27),
                x[,.(opposite_groups,strong_opposite_groups)])
verify("all_edges",result)

# 计算每个组合的双榜支持。只允许同一 TF、靶基因、器官、原始细胞类型同时满足。
g <- read_tab(src,"robust_contexts.tsv")
v <- read_tab(s62,"review",args,"robust_contexts.tsv")[cell_type!="ALL"]
w <- read_tab(s63,"sensitivity",args,"robust_contexts.tsv")
setorder(v,review_order,organ,cell_type)
setorder(w,review_order,organ,cell_type)
stopifnot(nrow(g)==10472,nrow(w)==10472,nrow(v)==10472)
for (id in c(ids,"organ","cell_type")) stopifnot(identical(v[[id]],w[[id]]),identical(g[[id]],w[[id]]))
picked <- v$sensitivity %in% 1
strict_rss <- picked & v$rss_organ=="KEPT" & v$rss_type=="KEPT"
every <- w$settings_hit %in% 27
strong <- w$strong_opposite %in% 1
r <- cbind(result[core],x[core,.(tf_rank,n_retained,n_evaluable,n_unavailable,boundary,
                                 expr_block,expr_n_reference,motif_id,max_bp,supporting_gsms)])
r[,strict_types:=old$strict_types]
r[,all_27_types:=old$all_27_types]
r[,strict_rss_types:=vapply(review_order,function(i) {
  ix <- which(v$review_order==i & strict_rss)
  if (base$eligible_groups[i]==0) return(NA_character_)
  if (!length(ix)) return("NONE")
  paste(paste(v$organ[ix],v$cell_type[ix],sep="="),collapse="|")
},character(1))]
r[,strong_opposite_types:=old$strong_opposite_types]
r[,rss_strict:=ifelse(eligible_10>0,as.integer(review_order %in% v$review_order[strict_rss]),NA_integer_)]
r[,rss_all_27:=ifelse(tight$eligible_groups[core]>0,
                     as.integer(review_order %in% v$review_order[strict_rss & every]),NA_integer_)]
r[,path:="NONE"]
r[rss_strict==1,path:="RSS"]
r[all_27==1,path:=ifelse(path=="RSS","BOTH","PARAMETER")]
r[,first_review:=as.integer((all_27 %in% 1 | rss_strict %in% 1) &
                             expr_match_status=="MATCHED" & strong_opposite_groups==0)]
verify("robust",r)
list_rows <- r[path!="NONE",.(review_order,priority,TF,target,final_grade,path,first_review,review_flag,
                    expr_n_reference,model_status,tf_bg_p1_pass,tf_pos_p1_pass,motif_basis,
                    all_27_types,strict_rss_types,strong_opposite_types)]
verify("review",list_rows)
g[,all_27_here:=as.integer(every)]
g[,rss_both_kept:=as.integer(strict_rss)]
g[,strong_in_same_organ:=as.integer(any(strong_opposite %in% 1)),by=.(TF,target,organ)]
g[,final_grade:=grade[review_order]]
g[,review_flag:=flag[review_order]]
verify("strict_contexts",g[picked==TRUE])

summary <- result[,.(edges=.N,TFs=uniqueN(TF),targets=uniqueN(target),comparable=sum(eligible_10>0),
          base=sum(base_groups>0),strict=sum(strict_groups>0),all_27=sum(all_27 %in% 1),
          strong_opposite=sum(strong_opposite_groups>0)),by=final_grade]
setorder(summary,final_grade)
verify("summary",summary)
tf <- result[,.(edges=.N),by=TF]
setorder(tf,TF)
tf[,focus:=as.integer(table(factor(r$TF,levels=TF)))]
for (k in c("G1","G2","G3","G4","GU")) {
  tf[,(k):=as.integer(table(factor(r$TF[r$final_grade==k],levels=TF)))]
}
tf[,matched_focus:=as.integer(table(factor(r$TF[r$expr_match_status=="MATCHED"],levels=TF)))]
tf[,strong_opposite:=as.integer(table(factor(r$TF[r$strong_opposite_groups>0],levels=TF)))]
tf[,strict_rss:=as.integer(table(factor(r$TF[r$rss_strict %in% 1],levels=TF)))]
tf[,first_review:=as.integer(table(factor(r$TF[r$first_review==1],levels=TF)))]
verify("by_tf",tf)
v[,every:=every]
v[,both:=strict_rss]
v[,strong:=strong]
per_group <- v[,.(comparable=sum(!is.na(localized)),base=sum(localized %in% 1),strict=sum(sensitivity %in% 1),
                  all_27=sum(every),strict_rss=sum(both),strong_opposite=sum(strong)),by=.(organ,cell_type)]
setorder(per_group,organ,cell_type)
verify("by_group",per_group)
cat("PASS 64B",nrow(result),"edges",nrow(r),"focus",nrow(list_rows),"review",sum(r$first_review),"first review\n")

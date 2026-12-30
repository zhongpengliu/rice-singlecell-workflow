# 63A 只读复检。运行 check_sensitivity.R rice，检查末行 PASS 63A。
# 用 62B 的方向和背景判定、57 的样本数重建网格，另从 62A 核查强反向。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)
args <- commandArgs(TRUE)
if (length(args)!=1 || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",args)) stop("请输入有效运行名，例如 rice")
root <- "09_candidate_prioritization/v2"
src <- file.path(root,"step62_expression_support")
here <- file.path(root,"step63_robustness")
read_tab <- function(...) fread(file=file.path(...),sep="\t",quote="",na.strings="NA")
verify <- function(got,want,label) {
  if (!identical(names(got),names(want)) || nrow(got)!=nrow(want)) stop(label," 列名或行数不符")
  for (field in names(want)) {
    u <- got[[field]]
    v <- want[[field]]
    if (is.numeric(v)) {
      u <- as.numeric(u)
      ok <- identical(is.na(u),is.na(v)) && all(abs(u-v)<2e-9,na.rm=TRUE)
    } else ok <- identical(as.character(u),as.character(v))
    if (!ok) stop(label," 行序或数值不符 ",field)
  }
}
read_block <- function(con,header,fields=NULL) {
  lines <- readLines(con,n=19424)
  if (length(lines)!=19424) stop("文件被截断")
  fread(text=paste(c(header,lines),collapse="\n"),select=fields,sep="\t",quote="",na.strings="NA")
}
finish <- function(con) {
  if (length(readLines(con,n=1))) stop("发现额外行")
  close(con)
}

out <- file.path(here,"sensitivity",args)
files <- file.path(out,c("all_edges.tsv","robust.tsv","robust_contexts.tsv","support.tsv.gz","by_setting.tsv"))
stopifnot(all(file.exists(files)),!any(nzchar(Sys.readlink(c(dirname(out),out,files)))))
edges <- read_tab(root,"step61_ranking/ranking",args,"ranked_edges.tsv")
setorder(edges,review_order)
ids <- c("review_order","priority","TF","target")
keys <- edges[,..ids]
stable <- read_tab("07_validation/integration/rice/robust_edges.tsv")
core <- !is.na(stable[keys,on=.(TF,target),which=TRUE])
stopifnot(nrow(keys)==19424,!anyDuplicated(keys,by=c("TF","target")),sum(core)==187,nrow(stable)==187,
          all(core==(edges$binding=="P1_ALL_96")),identical(keys$review_order,1:19424))
groups <- read_tab("08_sample_audit/coverage/rice/replicates.tsv")
groups[,rest1:=sum(n_metacells_Rep1)-n_metacells_Rep1,by=organ]
groups[,rest2:=sum(n_metacells_Rep2)-n_metacells_Rep2,by=organ]
setorder(groups,organ,cell_type)
small <- read_tab(files[3])
stopifnot(nrow(groups)==56,nrow(small)==10472)
grid <- CJ(m=c(10,15,20),r=c(20,30,40),p=c(5,10,15))
grid[,setting:=sprintf("M%d_R%d_D%d",m,r,p)]
grid <- rbind(data.table(m=10,r=0,p=0,setting="BASE"),grid)
used <- found <- matrix(0L,19424,28)
opp <- strong <- integer(19424)
ct <- gzfile(file.path(src,"review",args,"contexts.tsv.gz"),"rt")
raw <- gzfile(file.path(src,"cell_type",args,"all.tsv.gz"),"rt")
h1 <- readLines(ct,n=1)
h2 <- readLines(raw,n=1)
stopifnot(length(readLines(ct,n=8L*19424L))==8L*19424L)
fields <- c("TF","target","organ","cell_type","Rep1_pearson","Rep1_spearman","Rep2_pearson","Rep2_spearman")

for (b in seq_len(nrow(groups))) {
  meta <- groups[b]
  d <- read_block(ct,h1)
  s <- read_block(raw,h2,fields)
  verify(d[,..ids],keys,"62B")
  verify(s[,.(TF,target,organ,cell_type)],d[,.(TF,target,organ,cell_type)],"62A")
  stopifnot(all(d$organ==meta$organ),all(d$cell_type==meta$cell_type))
  size <- min(meta$n_metacells_Rep1,meta$n_metacells_Rep2)
  rest <- min(meta$rest1,meta$rest2)
  ok <- !is.na(d$localized)
  stopifnot(all(ok==(d$paired!="UNAVAILABLE" & !as.logical(meta$is_unknown_cell_type) & rest>=10)))
  gap <- pmin(d$min_delta_pp,d$min_equal_pp)
  mag <- do.call(pmin,lapply(s[,5:8,with=FALSE],abs))
  opposite <- ok & d$paired=="OPPOSITE"
  conflict <- opposite & d$min_joint>=3 & mag>=.30
  opp <- opp+opposite
  strong <- strong+conflict
  available <- successes <- integer(19424)
  for (k in 1:28) {
    can <- ok & min(size,rest)>=grid$m[k]
    test <- can & d$localized==1 & d$min_corr>=grid$r[k]/100 & gap>=grid$p[k]
    used[,k] <- used[,k]+can
    found[,k] <- found[,k]+test
    if (k>1) {
      available <- available+can
      successes <- successes+test
    }
    if (grid$setting[k]=="M10_R30_D10") stopifnot(all(test==(d$sensitivity %in% 1)))
  }
  want <- d[,.(review_order,priority,TF,target,organ,cell_type)]
  want[,min_mc:=size]
  want[,min_other_mc:=rest]
  want[,min_joint:=d$min_joint]
  want[,min_corr:=ifelse(ok,d$min_corr,NA_real_)]
  want[,min_pp:=ifelse(ok,gap,NA_real_)]
  want[,base:=as.numeric(d$localized)]
  want[,strict:=as.numeric(d$sensitivity)]
  want[,opposite:=ifelse(ok,as.numeric(opposite),NA_real_)]
  want[,strong_opposite:=ifelse(ok,as.numeric(conflict),NA_real_)]
  want[,settings_tested:=available]
  want[,settings_hit:=ifelse(ok,successes,NA_real_)]
  verify(small[(b-1)*187+1:187],want[core],paste("robust_contexts",b))
}
finish(ct)
finish(raw)

# 逐关系的设置分母是有可比组的设置数，不是所有组合的命中次数。
total <- rowSums(used[,-1]>0)
yes <- rowSums(found[,-1]>0)
ans <- copy(keys)
ans[,binding:=edges$binding]
ans[,eligible_10:=used[,1]]
ans[,eligible_15:=used[,11]]
ans[,eligible_20:=used[,20]]
ans[,base_groups:=found[,1]]
ans[,strict_groups:=found[,match("M10_R30_D10",grid$setting)]]
ans[,opposite_groups:=opp]
ans[,strong_opposite_groups:=strong]
ans[,settings_tested:=total]
ans[,settings_hit:=ifelse(total>0,yes,NA_real_)]
ans[,hit_fraction:=ifelse(total>0,yes/total,NA_real_)]
ans[,all_27:=ifelse(total==27,as.numeric(yes==27),NA_real_)]
verify(read_tab(files[1]),ans,"all_edges")
verify(read_tab(files[2]),ans[core],"robust")
parts <- list(all=rep(TRUE,19424),robust=core,remaining=!core,"01A"=keys$priority=="01A","01B"=keys$priority=="01B")
summary_rows <- list()
con <- gzfile(files[4],"rt")
h <- readLines(con,n=1)
for (j in 1:28) {
  want <- copy(keys)
  want[,setting:=grid$setting[j]]
  want[,eligible_groups:=used[,j]]
  want[,hit_groups:=found[,j]]
  want[,hit:=ifelse(eligible_groups==0,NA_real_,as.numeric(hit_groups>0))]
  verify(read_block(con,h),want,grid$setting[j])
  for (co in names(parts)) {
    z <- want[parts[[co]]]
    summary_rows[[length(summary_rows)+1]] <- data.table(
      setting=grid$setting[j],min_mc=grid$m[j],min_corr=grid$r[j]/100,min_pp=grid$p[j],
      cohort=co,edges=nrow(z),evaluable=sum(!is.na(z$hit)),supported=sum(z$hit,na.rm=TRUE),
      eligible_groups=sum(z$eligible_groups),hit_groups=sum(z$hit_groups))
  }
}
finish(con)
verify(read_tab(files[5]),rbindlist(summary_rows),"by_setting")
cat("PASS 63A",nrow(ans),"edges",sum(core),"focus",length(found),"setting rows",
    sum(ans$all_27[core],na.rm=TRUE),"all 27\n")

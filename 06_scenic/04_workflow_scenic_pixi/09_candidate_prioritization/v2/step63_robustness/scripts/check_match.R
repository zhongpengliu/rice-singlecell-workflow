# 63B 只读复检。运行 check_match.R rice，检查末行 PASS 63B。
# 不读处理脚本的中间变量。从第 62 步全局表和 63A 各设置分母复原每个匹配层。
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

out <- file.path(here,"matching",args)
files <- file.path(out,c("matches.tsv.gz","robust.tsv","blocks.tsv","by_tf.tsv","balance.tsv"))
stopifnot(all(file.exists(files)),!any(nzchar(Sys.readlink(c(dirname(out),out,files)))))
ed <- read_tab(root,"step61_ranking/ranking",args,"ranked_edges.tsv")
setorder(ed,review_order)
ids <- c("review_order","priority","TF","target")
keys <- ed[,..ids]
is_case <- ed$stability_flag=="ALL_96" & !is.na(ed$stability_flag)
tfs <- sort(unique(keys$TF[is_case]),method="radix")
pool_tf <- keys$TF %in% tfs
reused <- names(which(table(keys$target[pool_tf])>1))
stopifnot(nrow(keys)==19424L,sum(is_case)==187,length(tfs)==7,!anyDuplicated(keys,by=c("TF","target")))
con <- gzfile(file.path(src,"global",args,"all.tsv.gz"),"rt")
h <- readLines(con,n=1)
g <- read_block(con,h)
finish(con)
verify(g[,..ids],keys,"62A global")
access <- list()
con <- gzfile(file.path(here,"sensitivity",args,"support.tsv.gz"),"rt")
h <- readLines(con,n=1)
for (j in 1:28) {
  tab <- read_block(con,h)
  verify(tab[,..ids],keys,"63A support")
  if (tab$setting[1] %in% c("M10_R30_D10","M15_R30_D10","M20_R30_D10")) {
    access[[substr(tab$setting[1],2,3)]] <- tab$eligible_groups
  }
}
finish(con)
stopifnot(length(access)==3)
small <- read_tab(files[2])
stopifnot(nrow(small)==187*6)
con <- gzfile(files[1],"rt")
h <- readLines(con,n=1)
sizes <- checks <- strata <- list()
variants <- c("MAIN10","MAIN15","MAIN20","FINE10","NO_OVERLAP10","UNIQUE10")
for (b in seq_along(variants)) {
  method <- variants[b]
  minimum <- c(10,15,20,10,10,10)[b]
  width <- if (b==4) c(.5,5,3) else c(1,10,5)
  z <- cbind(data.table(design=method),keys,ed[,.(binding)])
  z[,role:=ifelse(is_case,"focus","reference")]
  z[,mean_target:=g$mean_target]
  z[,log2_mean:=log2(mean_target)]
  z[,target_pct:=100*g$target_n/g$n_mc]
  z[,eligible_groups:=access[[as.character(minimum)]]]
  z[,status:="MATCHED"]
  if (method=="UNIQUE10") z[target %in% reused,status:="SHARED_TARGET"]
  if (method=="NO_OVERLAP10") z[role=="reference" & binding!="NO_OVERLAP",status:="EXCLUDED_BINDING"]
  z[eligible_groups==0,status:="UNAVAILABLE"]
  z[!pool_tf,status:="OTHER_TF"]
  idx <- which(z$status=="MATCHED")
  z[,block:=NA_character_]
  z[idx,block:=paste(TF,floor(log2_mean/width[1]),pmin(floor(target_pct/width[2]),100/width[2]-1),
                     ceiling(eligible_groups/width[3])-1,sep=":")]
  z[idx,n_focus:=sum(role=="focus"),by=block]
  z[idx,n_reference:=sum(role=="reference"),by=block]
  z[n_focus==0,status:="NO_FOCUS"]
  z[n_reference==0,status:="NO_REFERENCE"]
  z[,weight:=NA_real_]
  z[status=="MATCHED",weight:=ifelse(role=="focus",1,n_focus/n_reference)]
  verify(read_block(con,h),z,method)
  verify(small[(b-1)*187+1:187],z[is_case],paste(method,"robust"))
  t <- z[status=="MATCHED",.(n_focus=sum(role=="focus"),n_reference=sum(role=="reference")),
         by=.(design,block,TF)]
  t[,reference_weight:=n_focus/n_reference]
  setorder(t,block)
  strata[[b]] <- t

  for (gene in c("ALL",tfs)) {
    sel <- if (gene=="ALL") pool_tf else z$TF==gene
    possible <- sel & !is.na(z$block)
    matched <- sel & z$status=="MATCHED"
    case <- matched & is_case
    ref <- matched & !is_case
    wt <- z$weight[ref]
    stopifnot(abs(sum(wt)-sum(case))<1e-9)
    sizes[[length(sizes)+1]] <- data.table(
      design=method,TF=gene,min_mc=minimum,log2_width=width[1],pct_width=width[2],group_width=width[3],
      focus_total=sum(sel & is_case),ref_total=sum(sel & !is_case),
      focus_pool=sum(possible & is_case),ref_pool=sum(possible & !is_case),
      focus_matched=sum(case),ref_matched=sum(ref),blocks=uniqueN(z$block[case]),
      ref_ess=if(length(wt)) sum(case)^2/sum(wt^2) else NA_real_,
      max_ref_weight=if(length(wt)) max(wt) else NA_real_)
    for (d in c("log2_mean","target_pct","eligible_groups")) {
      v <- z[[d]]
      x <- v[possible & is_case]
      y <- v[possible & !is_case]
      sd0 <- sqrt((mean((x-mean(x))^2)+mean((y-mean(y))^2))/2)
      left <- mean(v[case])
      # 逐层计算参考均值后按层内重点数加权。
      right <- if (any(ref)) {
        u <- z[ref,.(avg=mean(get(d)),count=n_focus[1]),by=block]
        sum(u$avg*u$count)/sum(u$count)
      } else NA_real_
      checks[[length(checks)+1]] <- data.table(
        design=method,TF=gene,feature=d,scale=sd0,before_focus=mean(x),before_ref=mean(y),
        before_smd=if(isTRUE(sd0>0)) (mean(x)-mean(y))/sd0 else NA_real_,
        after_focus=left,after_ref=right,after_smd=if(isTRUE(sd0>0)) (left-right)/sd0 else NA_real_)
    }
  }
}
finish(con)
verify(read_tab(files[3]),rbindlist(strata),"blocks")
verify(read_tab(files[4]),rbindlist(sizes),"by_tf")
verify(read_tab(files[5]),rbindlist(checks),"balance")
cat("PASS 63B",length(variants)*nrow(ed),"records",nrow(small),"focus rows",
    sizes[[1]]$focus_matched,"focus and",sizes[[1]]$ref_matched,"references in MAIN10\n")

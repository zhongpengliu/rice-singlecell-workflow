# 63C 只读复检。运行 check_compare.R rice，查看 PASS 63C。
# 按层重算未加权的参考均值，再给每条重点关系分配同层均值，不读取处理端的权重列。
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

a <- file.path(here,"sensitivity",args)
b <- file.path(here,"matching",args)
out <- file.path(here,"comparison",args)
files <- file.path(out,c("by_tf.tsv","contrasts.tsv","leave_one_tf.tsv","robust.tsv"))
stopifnot(all(file.exists(files)),!any(nzchar(Sys.readlink(c(dirname(out),out,files)))))
ids <- c("review_order","priority","TF","target")
index <- read_tab(root,"step61_ranking/ranking",args,"ranked_edges.tsv")
setorder(index,review_order)
keys <- index[,..ids]
core <- index$binding=="P1_ALL_96"
genes <- sort(unique(keys$TF[core]),method="radix")
stopifnot(nrow(keys)==19424L,sum(core)==187L,length(genes)==7L)
match_tables <- list()
con <- gzfile(file.path(b,"matches.tsv.gz"),"rt")
h <- readLines(con,n=1)
for (j in 1:6) {
  z <- read_block(con,h)
  verify(z[,..ids],keys,"matches")
  keep <- z$status=="MATCHED"
  counts <- table(z$block[keep],z$role[keep])
  stopifnot(all(counts>0),all((z$role=="focus")==core))
  match_tables[[z$design[1]]] <- z
}
finish(con)
focus <- read_tab(a,"robust.tsv")
verify(focus[,..ids],keys[core],"63A robust")
variants <- c("MAIN10","FINE10","NO_OVERLAP10","UNIQUE10")
info <- match_tables[["MAIN10"]][core]
focus[,match_status:=info$status]
focus[,block:=info$block]
focus[,n_reference:=info$n_reference]
for (nm in variants[-1]) focus[,(nm):=match_tables[[nm]]$status[core]]

# 先把每个匹配层还原成“重点值与同层参考均值”配对，再按两种权重汇总。
rates <- function(t,method) {
  if (!nrow(t)) return(as.list(rep(NA_real_,6)))
  if (method=="TF") t <- t[,lapply(.SD,mean),by=TF,.SDcols=c("yes","control","fraction","avg_fraction")]
  list(100*mean(t$yes),100*mean(t$control),100*mean(t$yes-t$control),
       100*mean(t$fraction),100*mean(t$avg_fraction),100*mean(t$fraction-t$avg_fraction))
}
cols <- c("focus_pct","ref_pct","diff_pp","focus_group_pct","ref_group_pct","group_diff_pp")
summary_row <- function(t,meta,method) {
  cbind(meta,data.table(weighting=method,n_tf=uniqueN(t$TF),n_focus=nrow(t),n_ref=sum(t$refs[!duplicated(t$block)])),
             as.data.table(setNames(rates(t,method),cols)))
}
per_tf <- combined <- drop_one <- list()
con <- gzfile(file.path(a,"support.tsv.gz"),"rt")
h <- readLines(con,n=1)
for (j in 1:28) {
  w <- read_block(con,h)
  verify(w[,..ids],keys,"support")
  key <- w$setting[1]
  main_check <- key %in% c("BASE","M10_R30_D10")
  chosen <- if (main_check) variants else paste0("MAIN",substr(key,2,3))
  for (nm in chosen) {
    d <- match_tables[[nm]]
    sel <- d$status=="MATCHED"
    stopifnot(all(w$eligible_groups[sel]>0),all(w$eligible_groups==d$eligible_groups))
    v <- w[sel,.(TF,yes=as.numeric(hit_groups>0),fraction=hit_groups/eligible_groups)]
    v[,block:=d$block[sel]]
    v[,case:=core[sel]]
    pool <- v[case==FALSE,.(control=mean(yes),avg_fraction=mean(fraction),refs=.N),by=block]
    pairs <- pool[v[case==TRUE],on="block"]
    stopifnot(!anyNA(pairs))
    if (nm=="MAIN10" && main_check) {
      field <- if (key=="BASE") "ref_base_pct" else "ref_strict_pct"
      focus[,(field):=100*pool$control[match(focus$block,pool$block)]]
    }
    meta <- data.table(design=nm,setting=key)
    for (gene in genes) {
      t <- pairs[TF==gene]
      per_tf[[length(per_tf)+1]] <- cbind(meta,data.table(TF=gene,n_focus=nrow(t),
        n_ref=sum(t$refs[!duplicated(t$block)])),as.data.table(setNames(rates(t,"edge"),cols)))
    }
    for (method in c("edge","TF")) {
      combined[[length(combined)+1]] <- summary_row(pairs,meta,method)
      if (nm=="MAIN10" && main_check) {
        for (gene in genes) {
          skip <- cbind(meta,data.table(omit_TF=gene))
          drop_one[[length(drop_one)+1]] <- summary_row(pairs[TF!=gene],skip,method)
        }
      }
    }
  }
}
finish(con)
verify(read_tab(files[1]),rbindlist(per_tf),"by_tf")
verify(read_tab(files[2]),rbindlist(combined),"contrasts")
verify(read_tab(files[3]),rbindlist(drop_one),"leave_one_tf")

ctx <- read_tab(a,"robust_contexts.tsv")
stopifnot(nrow(ctx)==10472,!anyDuplicated(ctx,by=c("TF","target","organ","cell_type")))
make_list <- function(hit,denom) {
  vapply(seq_len(nrow(focus)),function(i) {
    if (!denom[i]) return(NA_character_)
    z <- ctx[hit & review_order==focus$review_order[i]]
    if (!nrow(z)) return("NONE")
    paste(paste(z$organ,z$cell_type,sep="="),collapse="|")
  },character(1))
}
focus[,strict_types:=make_list(ctx$strict %in% 1,eligible_10)]
focus[,all_27_types:=make_list(ctx$settings_hit %in% 27,eligible_20)]
focus[,strong_opposite_types:=make_list(ctx$strong_opposite %in% 1,eligible_10)]
verify(read_tab(files[4]),focus,"robust")
cat("PASS 63C",length(combined),"comparisons",length(per_tf),"TF rows",
    length(drop_one),"leave-one-TF",nrow(focus),"focus\n")

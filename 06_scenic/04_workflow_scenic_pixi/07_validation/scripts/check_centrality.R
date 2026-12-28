# 48C 只读复检。直接从第 46 步和 48A 重选峰、复核位点。逐个候选峰顶算距离，不读 48B。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(scipen=999)
args <- commandArgs(TRUE)
read_tsv <- function(path) fread(path, sep="\t", header=TRUE, quote="", na.strings="NA",
                                 colClasses="character", showProgress=FALSE)
edge <- c("TF", "target")

# 按主键逐列比较。只允许浮点数最后几位有读写或求和误差。
compare <- function(name, want, ids, numeric_cols=character()) {
    got <- read_tsv(file.path(out, paste0(name, ".tsv")))
    want <- copy(want)
    if (!identical(names(got), names(want)) || nrow(got)!=nrow(want) ||
        anyDuplicated(got, by=ids) || anyDuplicated(want, by=ids)) stop(name, " 表头、行数或主键错误")
    for (k in ids) set(want, j=k, value=as.character(want[[k]]))
    setorderv(want, ids)
    setorderv(got, ids)
    for (k in names(want)) {
        x <- got[[k]]
        y <- want[[k]]
        ok <- is.na(x) & is.na(y)
        use <- !is.na(x) & !is.na(y)
        if (any(use) && k %in% numeric_cols) {
            z <- as.numeric(x[use])
            ok[use] <- is.finite(z) & abs(z-y[use])<=1e-9*abs(y[use])
        } else ok[use] <- x[use]==as.character(y[use])
        if (!isTRUE(all(ok))) stop(name, " 列 ", k, " 不符，排序后第 ", which(!ok | is.na(ok))[1], " 行")
    }
    cat(name, nrow(got), "OK\n")
}

if (length(args)!=3) stop("用法  check_centrality.R rice scan目录 centrality目录")
run <- args[1]
scan <- args[2]
out <- args[3]
get46 <- function(name) read_tsv(file.path("07_validation/evidence",run,name))
p <- get46("peak_pairs.tsv")[pair_grade %in% c("P1","P2")]
cols <- grep("^s[12]_(peak_row|start0|end0|summit0)$",names(p),value=TRUE)
p[, (cols) := lapply(.SD,as.integer),.SDcols=cols]
bed <- read_tsv("02_database/promoters/promoters.tsv")
bed <- bed[, .(chrom,target=gene_id,first=as.integer(start_1based),last=as.integer(end_1based))]
stopifnot(!anyDuplicated(bed$target))
setkey(bed,chrom,first,last)

# 1. 按最高等级、最小间距、最长共同区间、GSM 和行号选定每条边的一对峰。
p <- merge(p,bed,by="target")
p[, lo := pmax(first,s1_start0+1L,s2_start0+1L)]
p[, hi := pmin(last,s1_end0,s2_end0)]
p[, gap_bp := abs(s1_summit0-s2_summit0)]
p[, width := hi-lo+1L]
setorder(p,TF,target,pair_grade,gap_bp,-width,s1_gsm,s1_peak_row,s2_gsm,s2_peak_row)
a <- unique(p,by=edge)
a[, grade := pair_grade]
e <- get46("graded_edges.tsv")[grade %in% c("P1","P2")]
stopifnot(nrow(a)>0,fsetequal(a[,.(TF,target,grade)],e[,.(TF,target,grade)]),
          all(a$s1_plate!=a$s2_plate & a$width>a$gap_bp))
s <- read_tsv(file.path(scan,"sites.tsv"))
s <- s[, .(TF,target,chrom,begin=as.integer(start0)+1L,end=as.integer(end0))]
sites <- merge(a,s,by=c(edge,"chrom"))[begin>=lo & end<=hi, .(TF,target,mid=(begin+end)/2)]
# 用所有相交启动子扣除非唯一归属碱基，始终在 1-based 闭区间内计算。
other <- foverlaps(a[,.(chrom,lo,hi,id=.I,gene=target)],bed,by.x=c("chrom","lo","hi"))[target!=gene]
calc <- function(i) {
    r <- a[i]
    x <- seq.int(r$lo,r$hi)
    z <- other[id==i]
    for (k in seq_len(nrow(z))) x <- x[x<z$first[k] | x>z$last[k]]
    # 保留原先 s1 到 s2 的正负方向。每个位置直接算到所有共同位点的距离。
    delta <- r$s2_summit0-r$s1_summit0
    y <- x[(x+delta) %in% x]
    original <- match(r$s1_summit0+1L,y)
    stopifnot(!is.na(original))
    mid <- sites[TF==r$TF & target==r$target,mid]
    pass <- rep(FALSE,length(y))
    for (m in mid) pass <- pass | (abs(y-m)<=50 & abs(y+delta-m)<=50)
    list(length(mid),as.integer(pass[original]),length(y),sum(pass),mean(pass),as.integer(any(pass) && !all(pass)))
}
metrics <- rbindlist(lapply(seq_len(nrow(a)),calc))
setnames(metrics,c("shared_sites","near50","valid_positions","near_positions","chance","informative"))
a <- cbind(a[,.(TF,target,grade,s1_gsm,s1_peak_row,s2_gsm,s2_peak_row,chrom,left0=lo-1L,right0=hi,
                s1_summit0,s2_summit0,gap_bp)],metrics)
compare("anchors",a,edge,"chance")

# 2. 以未命中条数计算分布，取下尾。直接用 R 的 p.adjust 统一复核两套名单。
upper <- function(prob,n) {
    if (all(prob %in% c(0,1))) return(NA_real_)
    failures <- 1
    for (p in rev(prob)) failures <- c(0,failures*(1-p))+c(failures*p,0)
    min(1,sum(head(failures,length(prob)-n+1L)))
}
totals <- function(x) {
    expected <- sum(x$chance)
    observed <- sum(x$near50)
    data.table(edges=nrow(x), shared=sum(x$shared_sites>0), informative=sum(x$informative),
               near50=observed, expected=expected, fold=if(expected>0) observed/expected else NA_real_)
}
groups <- list(P1=a[grade=="P1"],"P1+P2"=a)
summary <- rbindlist(lapply(groups,totals),idcol="group")
by_tf <- rbindlist(lapply(groups,function(d) {
    if (!nrow(d)) return(NULL)
    d[,cbind(totals(.SD),p_upper=upper(chance,sum(near50))),by=TF]
}),idcol="group")
by_tf[, q_BH := p.adjust(p_upper,method="BH",n=sum(!is.na(p_upper)))]
compare("summary",summary,"group",c("expected","fold"))
compare("by_tf",by_tf,c("group","TF"),c("expected","fold","p_upper","q_BH"))
cat("PASS  48C  anchors",nrow(a),"tests",sum(!is.na(by_tf$p_upper)),"BH <= 0.05",sum(by_tf$q_BH<=0.05,na.rm=TRUE),"\n")

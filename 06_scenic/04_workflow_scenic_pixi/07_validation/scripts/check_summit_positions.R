# 48B 独立复检。用第 45 步的原峰交集、样本信号和已复检的 48A 位点重新配对。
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

if (length(args)!=3) stop("用法  check_summit_positions.R rice scan目录 position目录")
run <- args[1]
scan <- args[2]
out <- args[3]
get45 <- function(folder, name) read_tsv(file.path("07_validation", folder, run, name))
nums <- function(x,cols) x[, (cols) := lapply(.SD,as.numeric), .SDcols=cols]
pk <- c(edge,"gsm","peak_row")
pair <- c(edge,"s1_gsm","s1_peak_row","s2_gsm","s2_peak_row")
loc <- c("motif_id","site_start0","site_end0","site_strand")
dist <- c("d1_bp","d2_bp","max_bp")
near <- c("near25","near50","near100")

# 1. 从第 45 步重选两份信号合格的实验，重建全部峰对和最高等级，不用第 46 步的峰对表。
h <- get45("dap","hits.tsv")
s <- get45("signal","by_sample.tsv")
nums(h,c("peak_row","start0","end0","summit0","promoters_at_summit"))
nums(s,c("experiment_mean","control_median","control_max"))
s <- s[experiment_mean>control_median, .(TF,target,sample_id,plate,strong=experiment_mean>control_max)]
h <- merge(h[summit_inside=="1"],s,by=c(edge,"sample_id"))
setnames(h,"sample_id","gsm")
stopifnot(!anyDuplicated(h,by=pk),all(h$start0<=h$summit0 & h$summit0<h$end0))
side <- function(prefix) {
    a <- h[, .(TF,target,gsm,peak_row,plate,start0,end0,summit0,promoters_at_summit,strong)]
    setnames(a,3:ncol(a),paste0(prefix,names(a)[-(1:2)]))
    a
}
p <- merge(side("s1_"),side("s2_"),by=edge,allow.cartesian=TRUE)[s1_gsm<s2_gsm]
p[, cross_plate := as.integer(s1_plate!=s2_plate)]
p[, level := fcase(cross_plate==0,0L, s1_end0<=s2_start0 | s2_end0<=s1_start0,1L,
                    !between(s1_summit0,s2_start0,s2_end0-1) | !between(s2_summit0,s1_start0,s1_end0-1),2L,
                    s1_promoters_at_summit+s2_promoters_at_summit>2,3L,
                    !s1_strong | !s2_strong,4L,default=5L)]
grades <- c("P4","P4","P3","P3","P2","P1")
reasons <- c("SAME_PLATE_ONLY","NO_PEAK_OVERLAP","SUMMITS_NOT_RECIPROCAL",
             "PROMOTER_AMBIGUOUS","NOT_BOTH_ABOVE_MAX","BOTH_ABOVE_MAX")
p[, pair_grade := grades[level+1L]]
p[, grade := grades[max(level)+1L],by=edge]
p[, eligible := as.integer(cross_plate==1 & grade==pair_grade)]
edges <- p[, .(grade=grade[1],pairs=.N,eligible_pairs=sum(eligible),reason=reasons[max(level)+1L]),by=edge]
h <- merge(h,edges[, .(TF,target,grade)],by=edge)
u <- read_tsv(file.path(scan,"scans.tsv"))
a <- u[, .(motifs=.N,scannable=sum(attainable=="1" & as.numeric(valid_windows)>0),
           promoter_sites=sum(as.integer(sites))),by=edge]
stopifnot(fsetequal(edges[,..edge],a[,..edge]))
x <- read_tsv(file.path(scan,"sites.tsv"))
nums(x,c("start0","end0"))
setnames(x,c("start0","end0","strand"),loc[-1])
stopifnot(nrow(x)==sum(a$promoter_sites))

# 2. 在 1-based 闭区间中分别检查单峰、双峰完整包含。用位点首末碱基到峰顶的平均偏移。
v <- merge(h,x,by=c(edge,"chrom"),allow.cartesian=TRUE)[site_start0+1>=start0+1 & site_end0<=end0]
v[, signed_bp := ((site_start0-summit0)+(site_end0-summit0-1))/2]
v[, distance_bp := abs(signed_bp)]
setorderv(v,c(pk,"distance_bp",loc))
v[, sites := .N,by=pk]
one <- unique(v,by=pk)[,c(pk,"sites",loc,"signed_bp","distance_bp"),with=FALSE]
z <- merge(h,one,by=pk,all.x=TRUE)
z[is.na(sites), sites := 0L]
cols <- c(edge,"grade","gsm","plate","peak_row","chrom","start0","end0","summit0","sites",loc,"signed_bp","distance_bp")
compare("by_peak",z[,..cols],pk,c("signed_bp","distance_bp"))

w <- merge(p,x,by=edge,allow.cartesian=TRUE)
w <- w[site_start0+1>=pmax(s1_start0,s2_start0)+1 & site_end0<=pmin(s1_end0,s2_end0)]
w[, mid := (site_start0+1+site_end0)/2]
w[, c("d1_bp","d2_bp") := .(abs(mid-s1_summit0-1),abs(mid-s2_summit0-1))]
w[, max_bp := pmax(d1_bp,d2_bp)]
compare("shared_sites",w[,c(pair,loc,dist),with=FALSE],c(pair,"motif_id","site_start0"),dist)
ps <- w[, .(shared_sites=.N,closest_max_bp=if (.N) min(max_bp) else NA_real_),by=pair]
q <- merge(p,ps,by=pair,all.x=TRUE)
q[is.na(shared_sites), shared_sites := 0L]
for (k in c(25,50,100)) q[, (paste0("near",k)) := as.integer(shared_sites>0 & closest_max_bp<=k)]
compare("by_pair",q[,c(pair,"grade","pair_grade","cross_plate","eligible","shared_sites",near,"closest_max_bp"),
                    with=FALSE],pair,"closest_max_bp")

# 3. 每条关系重新选代表位点。分别统计在合格峰对中出现过的原峰和两峰共用同一位点的峰对。
sides <- function(prefix) {
    y <- p[eligible==1,c(edge,paste0(prefix,c("gsm","peak_row"))),with=FALSE]
    setnames(y,pk)
}
used <- unique(rbind(sides("s1_"),sides("s2_")))
ph <- merge(used,z,by=pk)[, .(peaks=.N,peak_hits=sum(sites>0)),by=edge]
summary <- q[, .(shared_pairs=sum(eligible==1 & shared_sites>0),
                 near25=max(near25*eligible),near50=max(near50*eligible),near100=max(near100*eligible)),by=edge]
w <- w[eligible==1]
w[, total := d1_bp+d2_bp]
setorderv(w,c(edge,"max_bp","total",loc,pair[-(1:2)]))
best <- unique(w,by=edge)[,c(pair,loc,dist),with=FALSE]
b <- merge(edges,a,by=edge)
b <- merge(b,unique(h[,.(TF,target,chrom)]),by=edge)
for (table in list(ph,summary,best)) b <- merge(b,table,by=edge,all.x=TRUE)
b[is.na(peaks), c("peaks","peak_hits") := .(0L,0L)]
b[, status := fcase(eligible_pairs==0,"NO_PAIR",scannable==0,"UNSCANNABLE",promoter_sites==0,"NO_SITE",
                    peak_hits==0,"PROMOTER_ONLY",shared_pairs==0,"PEAK_ONLY",near50==1,"SHARED_50",default="SHARED_FAR")]
b[, review_sequence := as.integer(chrom %in% c("ChrUn","ChrSy"))]
cols <- c(edge,"grade","chrom","motifs","scannable","promoter_sites","peaks","peak_hits","pairs","eligible_pairs",
          "shared_pairs",near,"status",pair[-(1:2)],loc,dist,"reason","review_sequence")
compare("by_edge",b[,..cols],edge,dist)
totals <- function(x) data.table(edges=nrow(x), eligible=sum(x$eligible_pairs>0),scannable=sum(x$scannable>0),
    promoter_hit=sum(x$promoter_sites>0),peak_hit=sum(x$peak_hits>0),shared=sum(x$shared_pairs>0),
    near25=sum(x$near25),near50=sum(x$near50),near100=sum(x$near100))
groups <- list(P1="P1",P2="P2",P3="P3",P4="P4","P1+P2"=c("P1","P2"),ALL=paste0("P",1:4))
by_grade <- rbindlist(lapply(groups,function(g) totals(b[grade %in% g])),idcol="group")
by_tf <- b[,totals(.SD),by=TF]
compare("by_grade",by_grade,"group")
compare("by_tf",by_tf,"TF")
cat("PASS  48B  edges",nrow(b),"peaks",nrow(z),"pairs",nrow(p),"near50",sum(b$near50),"\n")

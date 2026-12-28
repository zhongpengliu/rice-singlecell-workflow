# 49A 只读复检。由原始 MSU7 基因组和 .cb 复算三档位点，核对第 48 步。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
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

if (length(args)!=2) stop("用法  check_scan_thresholds.R rice 07_validation/robustness/rice/scan")
run <- args[1]
out <- args[2]
e <- read_tsv(file.path("07_validation/evidence", run, "graded_edges.tsv"))
members <- read_tsv(file.path("04_network/regulons", run, "members.tsv"))
stopifnot(nrow(e)>0, !anyDuplicated(e, by=edge), !anyDuplicated(members, by=edge),
          nrow(merge(e, members, by=c(edge,"motif_grade")))==nrow(e))
jobs <- e[, .(item=unlist(strsplit(motif_grade,",",fixed=TRUE))), by=edge]
jobs[, c("motif_id","motif_grade") := tstrsplit(item,":",fixed=TRUE)]
ids <- c(edge, "motif_id")
ann <- read_tsv("02_database/cistarget_filtered/motif_annotations.tbl")
ann <- ann[, .(TF=gene_name, motif_id=get("#motif_id"), motif_grade=sub("^grade=([ABC]) .*","\\1",description))]
stopifnot(!anyDuplicated(jobs, by=ids), !anyDuplicated(ann, by=c("TF","motif_id")),
          nrow(merge(jobs,ann,by=c("TF","motif_id","motif_grade")))==nrow(jobs))

# 1. 从原始染色体的正向重取序列，按 1-based 闭区间重算所有启动子的 AT、GC。
p <- read_tsv("02_database/promoters/promoters.tsv")
p <- p[, .(target=gene_id, chrom, start0=as.integer(start_1based)-1L, end0=as.integer(end_1based), strand)]
e[, c("start0","end0") := .(as.integer(start0), as.integer(end0))]
stopifnot(!anyDuplicated(p$target), nrow(merge(p,e,by=names(p)))==nrow(e))
f <- gzfile("01_reference/raw/msu7/osa1_r7.asm.fa.gz","rt")
lines <- readLines(f)
close(f)
headers <- which(startsWith(lines,">"))
chroms <- sub(" .*","",substring(lines[headers],2))
stopifnot(!anyDuplicated(chroms), all(p$chrom %in% chroms))
base_id <- rep(NA_integer_,256)
base_id[as.integer(charToRaw("ACGT"))+1L] <- 1:4
encode <- function(s) base_id[as.integer(charToRaw(s))+1L]
freq <- numeric(4)
seqs <- list()
for (i in seq_along(headers)) {
    part <- p[chrom==chroms[i]]
    if (!nrow(part)) next
    last <- if (i==length(headers)) length(lines) else headers[i+1]-1L
    ref <- toupper(paste0(lines[(headers[i]+1L):last],collapse=""))
    stopifnot(all(part$start0>=0 & part$start0<part$end0 & part$end0<=nchar(ref)))
    strings <- substring(ref, part$start0+1L, part$end0)
    for (s in strings) freq <- freq + tabulate(encode(s), nbins=4L)
    keep <- part$target %in% jobs$target
    seqs[part$target[keep]] <- lapply(strings[keep], encode)
}
at <- freq[1]+freq[4]
gc <- freq[2]+freq[3]
q <- c(at,gc,gc,at)/(2*sum(freq))
stopifnot(all(q>0), setequal(names(seqs),jobs$target))

# 2. 以最高分为原点，计算少得 0、1、2… 个分数单位的概率，累加得到上尾概率。
models <- list()
limits <- c(1e-3,1e-4,1e-5)
for (m in unique(jobs$motif_id)) {
    file <- file.path("02_database/clusterbuster/motifs",paste0(m,".cb"))
    stopifnot(identical(readLines(file, n=1L),paste0(">",m)))
    prob <- as.matrix(read.table(file,skip=1,header=FALSE))/1000
    stopifnot(ncol(prob)==4, all(prob>=0), all(abs(rowSums(prob)-1)<1e-12))
    w <- round(100 * log2(sweep(prob,2,q,"/")))
    top <- apply(w,1,max)
    mass <- 1
    for (j in seq_len(nrow(w))) {
        diff <- top[j]-w[j,]
        next_mass <- numeric(length(mass)+max(diff[is.finite(diff)]))
        for (k in which(is.finite(diff))) {
            idx <- seq_along(mass)+diff[k]
            next_mass[idx] <- next_mass[idx]+mass*q[k]
        }
        mass <- next_mass
    }
    tail_p <- cumsum(mass)
    models[[m]] <- list(w=w, top=sum(top), tail=tail_p)
}

# 3. 分别扫描原序列及其反向互补序列，再把后者翻回基因组位置。逐窗取尾概率。
score <- function(s,w,n) {
    v <- numeric(n)
    for (k in seq_len(nrow(w))) v <- v+w[k,s[seq_len(n)+k-1L]]
    v
}
jobs <- merge(jobs,p,by="target")
scans <- sites <- vector("list", nrow(jobs))
for (i in seq_len(nrow(jobs))) {
    r <- jobs[i]
    s <- seqs[[r$target]]
    model <- models[[r$motif_id]]
    w <- model$w
    n <- max(0L,length(s)-nrow(w)+1L)
    a <- score(s,w,n)
    b <- rev(score(5L-rev(s), w, n))
    best <- pmax(a,b)
    pv <- rep(NA_real_,n)
    ok <- which(is.finite(best))
    pv[ok] <- model$tail[model$top-best[ok]+1]
    ix <- which(pv<=1e-3)
    scans[[i]] <- list(r$TF,r$target,r$motif_id,r$motif_grade,n,sum(!is.na(best)),
                       model$tail[1], length(ix),sum(pv<=1e-4,na.rm=TRUE),sum(pv<=1e-5,na.rm=TRUE))
    if (length(ix)) {
        pos <- r$start0+ix-1L
        dir <- ifelse(a[ix]==b[ix],"both",ifelse(a[ix]>b[ix],"+","-"))
        sites[[i]] <- list(r$TF,r$target,r$motif_id,r$chrom,pos,pos+nrow(w),dir,best[ix],pv[ix])
    }
}
scans <- setnames(rbindlist(scans),c(ids,"motif_grade","windows","valid_windows","min_p",
                                    "sites_1e3","sites_1e4","sites_1e5"))
hit <- rbindlist(sites)
fields <- c(ids,"chrom","start0","end0","strand","score_int","p_site")
if (!nrow(hit)) {
    hit <- data.table(TF=character(),target=character(),motif_id=character(),chrom=character(),
                      start0=integer(),end0=integer(),strand=character(),score_int=integer(),p_site=numeric())
}
setnames(hit,fields)
summary <- rbindlist(lapply(1:3, function(i) {
    p <- limits[i]
    found <- hit[p_site<=p]
    data.table(p_limit=paste0("1e-",i+2L),
               attainable_motifs=uniqueN(scans[min_p<=p],by="motif_id"),
               evaluable_edges=uniqueN(scans[min_p<=p & valid_windows>0],by=edge),
               hit_scans=uniqueN(found,by=ids), edges_with_site=uniqueN(found,by=edge), sites=nrow(found))
}))
compare("scans",scans,ids,"min_p")
compare("sites",hit,c(ids,"start0"),"p_site")
compare("by_threshold",summary,"p_limit")
out <- file.path("07_validation/motif_position",run,"scan")
compare("sites",hit[p_site<=1e-4],c(ids,"start0"),"p_site")
cat("PASS  49A  edges",nrow(e),"motifs",length(models),"scans",nrow(scans),"sites",nrow(hit),"\n")

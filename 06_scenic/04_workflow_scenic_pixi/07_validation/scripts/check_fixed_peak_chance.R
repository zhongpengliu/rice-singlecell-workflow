# 49C 只读复检。用 1-based 闭区间枚举每对峰顶的位置，直接求两端到共同位点的距离。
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

if (length(args)!=4) stop("用法  check_fixed_peak_chance.R rice scan目录 grid目录 chance目录")
run <- args[1]
out <- args[4]
a <- read_tsv(file.path(args[3],"anchors.tsv"))
s <- read_tsv(file.path(args[2],"sites.tsv"))
bed <- read_tsv("02_database/promoters/promoters.tsv")
bed <- bed[,.(chrom,gene=gene_id,first=as.integer(start_1based),last=as.integer(end_1based))]
setkey(bed,chrom,first,last)
k <- c(edge,"rule")
stopifnot(!anyDuplicated(a,by=k),!anyDuplicated(bed$gene))
a[, id := .I]
a[, c("left","right","u","v") := .(as.integer(left0)+1L,as.integer(right0),
                                   as.integer(s1_summit0)+1L,as.integer(s2_summit0)+1L)]
# 1. 从两峰共同区间里减去与相邻启动子重叠的碱基。只约束两个峰顶的归属。
overlap <- foverlaps(a[,.(chrom,left,right,id,target)],bed,by.x=c("chrom","left","right"))
stopifnot(nrow(overlap[gene==target & left>=first & right<=last])==nrow(a))
other <- overlap[gene!=target]
s <- s[,.(TF,target,chrom,begin=as.integer(start0)+1L,end=as.integer(end0),pv=as.numeric(p_site))]
sites <- merge(a,s,by=c(edge,"chrom"),allow.cartesian=TRUE)[begin>=left & end<=right,
                                                         .(id,mid=(begin+end)/2,pv)]
limits <- c("1e-3","1e-4","1e-5")
radii <- c(25,50,100,200)

# 2. 保留原来两个样本的方向，实际峰顶包括在可枚举的位置内。
calc <- function(i) {
    r <- a[i]
    x <- seq.int(r$left,r$right)
    cut <- other[id==i]
    for (j in seq_len(nrow(cut))) x <- x[x<cut$first[j] | x>cut$last[j]]
    delta <- r$v-r$u
    x <- x[(x+delta) %in% x]
    observed <- match(r$u,x)
    stopifnot(!is.na(observed))
    one <- sites[id==i]
    rbindlist(lapply(limits,function(p) {
        mids <- one$mid[one$pv<=as.numeric(p)]
        best <- rep(Inf,length(x))
        for (mid in mids) best <- pmin(best,pmax(abs(x-mid),abs(x+delta-mid)))
        n <- vapply(radii,function(d) sum(best<=d),integer(1))
        data.table(id=i,p_limit=p,radius_bp=radii,shared_sites=length(mids),
                   hit=as.integer(best[observed]<=radii),valid_positions=length(x),
                   near_positions=n,chance=n/length(x),informative=as.integer(n>0 & n<length(x)))
    }))
}
rows <- rbindlist(lapply(seq_len(nrow(a)), calc))
rows <- merge(a[,.(id,TF,target,grade,chrom,rule)],rows,by="id")
rows[, id:=NULL]
compare("by_anchor",rows,c(k,"p_limit","radius_bp"),"chance")
# 校验原等级选峰条件下的所有位置计数。
old <- read_tsv(file.path("07_validation/motif_position",run,"centrality/anchors.tsv"))
old[, c("valid","near") := .(as.integer(valid_positions),as.integer(near_positions))]
base <- rows[p_limit=="1e-4" & radius_bp==50 & ((grade=="P1" & rule=="max") | (grade=="P2" & rule=="median"))]
z <- merge(base,old[,.(TF,target,valid,near)],by=edge)
stopifnot(nrow(z)==nrow(old),all(z$valid_positions==z$valid),all(z$near_positions==z$near))

# 3. 在每个范围汇总，不把一条关系的多个位点当成多个命中。
labels <- c("rule","scope","p_limit","radius_bp")
pool <- rbind(copy(rows)[,scope:="all"],copy(rows[!chrom %in% c("ChrUn","ChrSy")])[,scope:="main"])
totals <- function(t) {
    expect <- sum(t$chance)
    n <- sum(t$hit)
    data.table(eligible=nrow(t),shared=sum(t$shared_sites>0),informative=sum(t$informative),
               hits=n,expected=expect,fold=if(expect>0) n/expect else NA_real_)
}
by_tf <- pool[,totals(.SD),by=c(labels,"TF")]
summary <- pool[,totals(.SD),by=labels]
sets <- CJ(rule=c("max","median"),scope=c("all","main"),p_limit=limits,radius_bp=radii)
summary <- merge(sets,summary,by=labels,all.x=TRUE)
summary[is.na(eligible), c("eligible","shared","informative","hits","expected") := .(0,0,0,0,0)]
compare("summary",summary,labels,c("expected","fold"))
compare("by_tf",by_tf,c(labels,"TF"),c("expected","fold"))
cat("PASS  49C  anchor records",nrow(rows),"settings",nrow(summary),"\n")

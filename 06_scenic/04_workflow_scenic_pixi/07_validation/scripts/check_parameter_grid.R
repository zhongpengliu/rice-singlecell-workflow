# 49B 独立复检。由第 46 步的单峰坐标、板号、归属和信号重算条件，不按峰对等级筛选。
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

if (length(args)!=3) stop("用法  check_parameter_grid.R rice scan目录 grid目录")
run <- args[1]
scan <- args[2]
out <- args[3]
evidence <- file.path("07_validation/evidence", run)
e <- read_tsv(file.path(evidence,"graded_edges.tsv"))
p <- read_tsv(file.path(evidence,"peak_pairs.tsv"))
cols <- grep("^s[12]_(peak_row|start0|end0|summit0|promoters|mean|median|maximum)$",names(p),value=TRUE)
p[, (cols) := lapply(.SD,as.numeric),.SDcols=cols]
ids <- c("s1_gsm","s1_peak_row","s2_gsm","s2_peak_row")
stopifnot(!anyDuplicated(e,by=edge),!anyDuplicated(p,by=c(edge,ids)))
k <- c(edge,"rule")
base <- c(edge,"grade","chrom","rule")

# 1. 用两个方向的包含关系及独立的严格大于条件重筛。
p <- p[s1_plate!=s2_plate & s1_promoters==1 & s2_promoters==1 &
       between(s1_summit0,s2_start0,s2_end0-1) & between(s2_summit0,s1_start0,s1_end0-1)]
p <- rbind(p[s1_mean>s1_maximum & s2_mean>s2_maximum][,rule:="max"],
           p[s1_mean>s1_median & s2_mean>s2_median][,rule:="median"])
p <- merge(p,e[,.(TF,target,grade,chrom,lo=as.integer(start0),hi=as.integer(end0))],by=edge)
stopifnot(fsetequal(unique(p[rule=="max",..edge]),e[grade=="P1",..edge]),
          fsetequal(unique(p[rule=="median",..edge]),e[grade %in% c("P1","P2"),..edge]))
p[, left0 := pmax(lo,s1_start0,s2_start0)]
p[, right0 := pmin(hi,s1_end0,s2_end0)]
p[, c("width","gap") := .(right0-left0,abs(s2_summit0-s1_summit0))]
setorder(p,TF,target,rule,gap,-width,s1_gsm,s1_peak_row,s2_gsm,s2_peak_row)
p[, c("fixed","pairs") := .(seq_len(.N)==1L,.N),by=k]
anchors <- p[fixed==TRUE]
compare("anchors",anchors[,c(base,ids,"left0","right0","s1_summit0","s2_summit0"),with=FALSE],k)

# 2. 位点完整落入两峰交集，分别计算两倍的中心距离，最后再除以 2。
s <- read_tsv(file.path(scan,"sites.tsv"))
s <- s[,.(TF,target,chrom,a=as.integer(start0),b=as.integer(end0),pv=as.numeric(p_site))]
u <- read_tsv(file.path(scan,"scans.tsv"))
possible <- u[as.numeric(valid_windows)>0,.(min_p=min(as.numeric(min_p))),by=edge]
d <- merge(p,s,by=c(edge,"chrom"),allow.cartesian=TRUE)[a>=left0 & b<=right0]
d[, distance := pmax(abs(a+b-1-2*s1_summit0),abs(a+b-1-2*s2_summit0))/2]
limits <- c("1e-3","1e-4","1e-5")
radii <- c(25,50,100,200)
pool <- merge(anchors[,c(base,"pairs"),with=FALSE],possible,by=edge,all.x=TRUE)
pool[, id:=match(paste(TF,target),unique(paste(TF,target)))]
by_edge <- rbindlist(lapply(limits,function(cut) {
    hit <- d[pv<=as.numeric(cut)]
    any_dist <- hit[,.(any_bp=if(.N) min(distance) else NA_real_),by=k]
    first_dist <- hit[fixed==TRUE,.(fixed_bp=if(.N) min(distance) else NA_real_),by=k]
    w <- merge(merge(pool,any_dist,by=k,all.x=TRUE),first_dist,by=k,all.x=TRUE)
    w[, c("evaluable","p_limit") := .(as.integer(!is.na(min_p) & min_p<=as.numeric(cut)),cut)]
    w
}))
cols <- c(base,"p_limit","evaluable","pairs","any_bp","fixed_bp")
compare("by_edge",by_edge[,..cols],c(k,"p_limit"),c("any_bp","fixed_bp"))
prior <- file.path("07_validation/motif_position",run)
old <- read_tsv(file.path(prior,"position/by_edge.tsv"))
fixed <- read_tsv(file.path(prior,"centrality/anchors.tsv"))
ref <- by_edge[p_limit=="1e-4" & ((rule=="max" & grade=="P1") | (rule=="median" & grade=="P2"))]
test <- merge(ref,old[,.(TF,target,max_bp=as.numeric(max_bp))],by=edge)
stopifnot(nrow(test)==nrow(ref),identical(test$any_bp,test$max_bp))
chk <- merge(ref,fixed[,.(TF,target,near50)],by=edge)
stopifnot(nrow(chk)==nrow(fixed),all(chk$near50==as.integer(!is.na(chk$fixed_bp) & chk$fixed_bp<=50)))

# 3. 对每个设置生成包含、可评估、命中三个布尔向量。逐列计数，按行验证每条边。
edges <- unique(pool[,.(TF,target,grade,chrom,id)])
setorder(edges,id)
settings <- CJ(rule=c("max","median"),pair_mode=c("any","fixed"),scope=c("all","main"),
               p_limit=limits,radius_bp=radii)
labels <- names(settings)
inside <- can <- yes <- matrix(FALSE,nrow(edges),nrow(settings))
for (j in seq_len(nrow(settings))) {
    z <- settings[j]
    w <- by_edge[rule==z$rule & p_limit==z$p_limit]
    if (z$scope=="main") w <- w[!chrom %in% c("ChrUn","ChrSy")]
    inside[w$id,j] <- TRUE
    can[w$id,j] <- w$evaluable==1
    bp <- if (z$pair_mode=="any") w$any_bp else w$fixed_bp
    yes[w$id,j] <- !is.na(bp) & bp<=z$radius_bp
}
stopifnot(all(!yes | can))
percent <- function(x,n) ifelse(n>0,100*x/n,NA_real_)
g <- copy(settings)
g[, c("eligible","evaluable","hits") := .(colSums(inside),colSums(can),colSums(yes))]
g[, c("hit_pct","evaluable_pct") := .(percent(hits,eligible),percent(hits,evaluable))]
compare("grid",g,labels,c("hit_pct","evaluable_pct"))
baseline <- which(with(settings,rule=="max" & pair_mode=="any" & scope=="all" & p_limit=="1e-4" & radius_bp==50))
overlap <- rbindlist(lapply(seq_len(nrow(settings)),function(i) {
    z <- settings[i]
    self <- which(with(settings, rule==z$rule & pair_mode==z$pair_mode & scope==z$scope &
                      p_limit=="1e-4" & radius_bp==50))
    base_set <- yes[,c(baseline,self),drop=FALSE]
    both <- colSums(base_set & yes[,i])
    total <- colSums(base_set | yes[,i])
    n <- colSums(base_set)
    cbind(z,data.table(reference=c("primary","same_group"),base_hits=n,hits=sum(yes[,i]),common=both,
                        gained=colSums(!base_set & yes[,i]),lost=colSums(base_set & !yes[,i]),union=total,
                        retained_pct=percent(both,n),jaccard=ifelse(total>0,both/total,NA_real_)))
}))
compare("overlap",overlap,c(labels,"reference"),c("retained_pct","jaccard"))
st <- edges[,.(TF,target,grade,chrom,primary_hit=as.integer(yes[,baseline]),included=rowSums(inside),
               evaluable=rowSums(can),hits=rowSums(yes))]
st[, hit_pct_evaluable := percent(hits,evaluable)]
compare("stability",st,edge,"hit_pct_evaluable")
cat("PASS  49B  settings",nrow(g),"edges",nrow(st),"baseline",sum(yes[,baseline]),"\n")

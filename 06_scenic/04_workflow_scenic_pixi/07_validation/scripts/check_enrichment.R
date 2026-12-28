# 第 47C 步只读复检。用独立的逐列计数、尾概率递推和 BH 公式复算全部结果。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(TRUE)
if (length(args)!=4L) stop("用法  check_enrichment.R 匹配目录 打分目录 10000 结果目录")
B <- as.integer(args[3])
stopifnot(grepl("^[1-9][0-9]*$",args[3]), is.finite(B))
read_file <- function(i,name) fread(file.path(args[i],paste0(name,".tsv")),sep="\t",na.strings="NA")
compare <- function(name,expected,ids) {
    x <- read_file(4,name)
    y <- copy(expected)
    if (!setequal(names(x),names(y)) || anyDuplicated(names(x)) || nrow(x)!=nrow(y) ||
        anyDuplicated(x,by=ids) || anyDuplicated(y,by=ids)) stop(name, " 列、行数或主键不符")
    setorderv(x,ids)
    setorderv(y,ids)
    for (col in names(y)) {
        a <- x[[col]]
        b <- y[[col]]
        if (!identical(is.na(a),is.na(b)) || any(is.nan(a))) stop(name," 缺失值异常 ",col)
        i <- !is.na(b)
        if (is.numeric(b) && any(i)) {
            if (!is.numeric(a) || any(!is.finite(a[i])) ||
                any(abs(a[i]-b[i])>abs(b[i])*1e-10)) stop(name," 数值不符 ",col)
        } else if (any(as.character(a[i])!=as.character(b[i]))) stop(name," 字段不符 ",col)
    }
    cat(name,nrow(x),"OK\n")
}

# 1. 从匹配表按键查打分。四个终点必须从严格到宽松逐层包含。
m <- read_file(1,"matches")
g <- read_file(2,"by_gene")
stopifnot(!anyDuplicated(m,by=c("TF","gene")), !anyDuplicated(g,by=c("TF","gene")),
          nrow(g)==nrow(m), nrow(m)>0L)
setorder(m,TF,target,rank)
scores <- g[m, on=c("TF","gene"), .(summit_profiles,supporting_profiles,grade)]
stopifnot(!anyNA(scores), all(scores$grade %in% c("P1","P2","P3","P4","NONE")),
          all(scores$summit_profiles>=scores$supporting_profiles),
          all((scores$supporting_profiles>=2L)==(scores$grade!="NONE")))
g1 <- as.integer(scores$grade=="P1")
g2 <- g1+as.integer(scores$grade=="P2")
g3 <- g2+as.integer(scores$grade %in% c("P3","P4"))
g4 <- as.integer(scores$summit_profiles>1L)
stopifnot(all(g1<=g2 & g2<=g3 & g3<=g4))
x <- cbind(m,scores,data.table(P1=g1,expanded=g2,supported=g3,summit_multi=g4))
compare("pairs",x,c("TF","target","rank"))
measures <- c("P1","expanded","supported","summit_multi")
tfs <- unique(x$TF)

# 2. 固定匹配组后，每组命中概率是组内命中比例。递推达到第 j 个命中的概率。
tail_prob <- function(p,obs) {
    if (obs==0L) return(1)
    survivor <- c(1,rep(0,obs))
    for (v in p) survivor[-1L] <- (1-v)*survivor[-1L] + v*survivor[-length(survivor)]
    survivor[obs+1L]
}
RNGkind("Mersenne-Twister","Inversion","Rejection")
stats <- counts <- list()
for (i in seq_along(tfs)) {
    tf <- tfs[i]
    original <- x[TF==tf & rank==0L]
    z <- x[TF==tf & status=="MATCHED"]
    pos <- which(z$rank==0L)
    n <- length(pos)
    seed <- 47000L+i
    if (!n) {
        stats[[tf]] <- data.table(TF=tf,endpoint=measures,candidates=nrow(original),matched=0L,
            background=0L,observed_all=colSums(original[,..measures]),observed=0L,seed=seed,permutations=0L)
        next
    }
    sizes <- diff(c(pos,nrow(z)+1L))
    stopifnot(all(sizes>1L & sizes<=5L), all(z$controls==rep(sizes-1L,sizes)),
              all(z$target==rep(z$target[pos],sizes)), all(z$rank==sequence(sizes)-1L))
    set.seed(seed)
    # 按原候选的行号直接构造索引矩阵。每一行代表一次完整置换。
    pick <- vapply(seq_len(n),function(j) pos[j]-1L+sample.int(sizes[j],B,replace=TRUE),integer(B))
    dim(pick) <- c(B,n)
    null <- data.table(TF=tf,draw=seq_len(B))
    result <- list()
    for (metric in measures) {
        hit <- z[[metric]]
        y <- rowSums(matrix(hit[pick],nrow=B))
        set(null,j=metric,value=y)
        totals <- as.numeric(rowsum(matrix(hit,ncol=1L),rep(seq_len(n),sizes),reorder=FALSE))
        expect <- sum((totals-hit[pos])/(sizes-1L))
        obs <- sum(hit[pos])
        prob <- totals/sizes
        limits <- sort(y)[ceiling(c(.025,.975)*B)]
        result[[metric]] <- data.table(TF=tf,endpoint=metric,candidates=nrow(original),matched=n,
          background=nrow(z)-n,observed_all=sum(original[[metric]]),observed=obs,seed=seed,permutations=B,
          background_expected=expect,fold_background=if (expect>0) obs/expect else NA_real_,
          null_expected=sum(prob),null_mean=sum(y)/B,null_low=limits[1],null_high=limits[2],
          n_ge=B-sum(y<obs),p_empirical=(B-sum(y<obs)+1)/(B+1),p_exact=tail_prob(prob,obs))
    }
    stats[[tf]] <- rbindlist(result)
    counts[[tf]] <- null
}

# 3. 逐项手算 BH，零匹配的 TF 不计入校正分母。汇总不合并不同 TF 的 P 值。
bh <- function(p) {
    idx <- order(p,decreasing=TRUE)
    q <- cummin(p[idx]*length(p)/rev(seq_along(idx)))
    pmin(1,q[order(idx)])
}
stopifnot(length(counts)>0L)
compare("permutation_counts",rbindlist(counts),c("TF","draw"))
s <- rbindlist(stats,use.names=TRUE,fill=TRUE)
s[!is.na(p_empirical),q_BH := bh(p_empirical)]
s[!is.na(p_exact),q_exact_BH := bh(p_exact)]
compare("by_tf",s,c("TF","endpoint"))
total <- rbindlist(lapply(measures,function(metric) {
    a <- s[endpoint==metric]
    b <- a[!is.na(q_BH)]
    e <- sum(b$background_expected)
    v <- sum(b$observed)
    data.table(endpoint=metric,candidates=sum(a$candidates),matched=sum(b$matched),
        background=sum(b$background),observed_all=sum(a$observed_all),observed=v,background_expected=e,
        null_expected=sum(b$null_expected),tested_TFs=nrow(b),
        enriched_TFs=nrow(b[q_BH<.05 & observed>background_expected]),
        fold_background=if (e>0) v/e else NA_real_)
}))
compare("summary",total,"endpoint")
cat("PASS  47C  TF",length(counts),"tests",sum(!is.na(s$q_BH)),"permutations",B,"\n")

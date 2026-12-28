# 49D 只读复检。由 47A、47B 重建背景组，按 TF 汇总并独立复算每个排除场景。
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

if (length(args)!=4) stop("用法  check_leave_tf_out.R rice grid目录 chance目录 influence目录")
run <- args[1]
out <- args[4]
prior <- file.path("07_validation/enrichment",run)
m <- read_tsv(file.path(prior,"match/matches.tsv"))
s <- read_tsv(file.path(prior,"score/by_gene.tsv"))
f <- read_tsv(file.path(prior,"match/features.tsv"))
base <- read_tsv(file.path("07_validation/motif_position",run,"position/by_edge.tsv"))
x <- read_tsv(file.path(args[2],"by_edge.tsv"))
z <- read_tsv(file.path(args[3],"by_anchor.tsv"))
div <- function(a,b) ifelse(b>0,a/b,NA_real_)

# 1. 原始 48B 的 P1 名单决定前两名。所有设置一律排除同一批 TF。
keys <- c("TF","gene")
tfs <- sort(unique(m$TF),method="radix")
leaders <- base[grade=="P1" & near50=="1",.N,by=TF][order(-N,TF),head(TF,2)]
cases <- data.table(scenario=c("full",rep("leave_one",length(tfs))),excluded=c("-",tfs))
if (length(leaders)==2) cases <- rbind(cases,list("leave_top2",paste(leaders,collapse=",")))
omit <- strsplit(cases$excluded,",",fixed=TRUE)
both_scopes <- function(y) {
    rbind(copy(y)[,scope:="all"],copy(y[!chrom %in% c("ChrUn","ChrSy")])[,scope:="main"])
}

# 2. 从每个对照行取得 1/k 的权重。保留没有对照的候选，只在计算倍数时排除。
stopifnot(!anyDuplicated(m,by=keys),!anyDuplicated(s,by=keys),!anyDuplicated(f$gene))
g <- merge(merge(m,s,by=keys),f[,.(gene,chrom)],by="gene")
stopifnot(nrow(g)==nrow(m),all(g$TF %in% tfs))
g[, candidate := gene==target]
g[, n := sum(!candidate), by=edge]
stopifnot(all(g$candidate==(g$rank=="0")),all(g$n==as.integer(g$controls)))
g <- both_scopes(g)
g <- rbind(copy(g)[,c("rule","hit"):=.("max",grade=="P1")],
           copy(g)[,c("rule","hit"):=.("median",grade %in% c("P1","P2"))])
g[, w := 0.0]
g[candidate==FALSE,w:=as.integer(hit)/n]
keys_bg <- c("rule","scope")
rules <- c("max","median")
scopes <- c("all","main")
bg_grid <- CJ(rule=rules,scope=scopes)
fill <- function(labels,y,fields) {
    res <- merge(labels,y,by=names(labels),all.x=TRUE)
    for (k in fields) set(res, i=which(is.na(res[[k]])), j=k, value=0)
    res
}
bg <- rbindlist(lapply(seq_along(omit),function(i) {
    a <- g[!TF %in% omit[[i]],.(candidates=sum(candidate),matched=sum(candidate & n>0),
                                hits=sum(candidate & n>0 & hit),background_expected=sum(w)),by=keys_bg]
    a <- fill(bg_grid,a,c("candidates","matched","hits","background_expected"))
    a[, c("scenario","excluded","fold"):=.(cases$scenario[i],cases$excluded[i],div(hits,background_expected))]
}))
id <- c("scenario","excluded")
compare("background",bg[,c(keys_bg,id,"candidates","matched","hits","background_expected","fold"),with=FALSE],
        c(keys_bg,id),c("background_expected","fold"))

# 3. 任一峰对用最小距离判定，固定峰对用 49C 的逐条命中和可放置位置数重算。
group <- c("rule","pair_mode","scope","p_limit","radius_bp")
radii <- c(25,50,100,200)
grid <- CJ(rule=rules,pair_mode=c("any","fixed"),scope=scopes,p_limit=c("1e-3","1e-4","1e-5"),radius_bp=radii)
x[, any_bp := as.numeric(any_bp)]
multi <- rbindlist(lapply(radii,function(d) x[,.(TF,target,chrom,rule,p_limit,radius_bp=d,evaluable,
       pair_mode="any",hit=as.integer(!is.na(any_bp) & any_bp<=d),chance=NA_real_)]))
ids <- c(edge,"chrom","rule","p_limit")
fixed <- merge(z,x[,c(ids,"evaluable"),with=FALSE],by=ids)
stopifnot(nrow(fixed)==nrow(z),nrow(fixed)==nrow(multi),all(x$TF %in% tfs))
fixed <- fixed[,.(TF,target,chrom,rule,p_limit,radius_bp=as.numeric(radius_bp),evaluable,pair_mode="fixed",
                  hit=as.integer(hit),chance=as.numeric(near_positions)/as.numeric(valid_positions))]
pool <- both_scopes(rbind(multi,fixed))
pool[, evaluable:=as.integer(evaluable)]
by_tf <- pool[,.(eligible=.N,evaluable=sum(evaluable),hits=sum(hit),expected=sum(chance)),by=c(group,"TF")]
metrics <- c("eligible","evaluable","hits","hit_pct","evaluable_pct","expected","fold")
rates <- function(a) a[,c("hit_pct","evaluable_pct","fold"):=.(100*div(hits,eligible),100*div(hits,evaluable),
                                                              div(hits,expected))]
rates(by_tf)
compare("by_tf",by_tf[,c(group,"TF",metrics),with=FALSE],c(group,"TF"),metrics[4:7])
pos <- rbindlist(lapply(seq_along(omit),function(i) {
    keep <- by_tf[!TF %in% omit[[i]],.(eligible=sum(eligible),evaluable=sum(evaluable),
                                      hits=sum(hits),expected=sum(expected)),by=group]
    a <- fill(grid,keep,c("eligible","evaluable","hits","expected"))
    a[pair_mode=="any",expected:=NA_real_]
    a[, c("scenario","excluded"):=.(cases$scenario[i],cases$excluded[i])]
    rates(a)
}))
compare("position",pos[,c(group,id,metrics),with=FALSE],c(group,id),metrics[4:7])
cat("PASS  49D  TFs",length(tfs),"scenarios",nrow(cases),"combinations",nrow(pos),"\n")

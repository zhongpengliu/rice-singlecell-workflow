# 第 47C 步。每组内置换候选标签，按 TF 检验富集。正式运行 10000 次，先查 by_tf.tsv。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(TRUE)
if (length(args)!=4L) stop("用法  47_permute.R 匹配目录 打分目录 10000 新结果目录")
out <- args[4]
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out," 已存在，请复检或换目录。")
B <- as.integer(args[3])
if (!grepl("^[1-9][0-9]*$",args[3]) || is.na(B)) stop("置换次数须为正整数。")
RNGkind("Mersenne-Twister","Inversion","Rejection")
endpoints <- c("P1","expanded","supported","summit_multi")

# 1. 候选和背景按 TF、基因连接。rank=0 的行是原候选，其他行是对应背景。
m <- fread(file.path(args[1],"matches.tsv"),sep="\t")
s <- fread(file.path(args[2],"by_gene.tsv"),sep="\t")
keys <- c("TF","gene")
stopifnot(nrow(m)>0L, !anyDuplicated(m,by=keys), !anyDuplicated(s,by=keys),
          fsetequal(m[, ..keys],s[, ..keys]), all(m$gene!=m$TF),
          all(s$grade %in% c("NONE","P1","P2","P3","P4")),
          all(s$summit_profiles>=s$supporting_profiles & s$supporting_profiles>=0L),
          all((s$grade!="NONE")==(s$supporting_profiles>=2L)))
tab <- merge(m,s,by=keys)
setorder(tab,TF,target,rank)
ok <- tab[, .(valid=all(rank==seq_len(.N)-1L) && all(controls==.N-1L) &&
                    all((target==gene)==(rank==0L)) && all((status=="MATCHED")==(controls>0L))),
          by=.(TF,target)]
stopifnot(all(ok$valid))
tab[, P1 := as.integer(grade=="P1")]
tab[, expanded := as.integer(grade %in% c("P1","P2"))]
tab[, supported := as.integer(supporting_profiles>=2L)]
tab[, summit_multi := as.integer(summit_profiles>=2L)]

# 2. 每组恰好一个候选。在标签可交换的零假设下，每个位置包括原候选都等可能。
# 每组随机抽出一个位置，同一次置换的四个指标共用该位置；未匹配组不进检验。
ratio <- function(a,b) fifelse(b>0,a/b,NA_real_)
exact_tail <- function(prob, observed) {
    # 各组命中概率可不同。逐组累加 0 次、1 次……命中的概率，作无模拟误差的对照。
    mass <- 1
    for (p in prob) mass <- c(mass*(1-p),0)+c(0,mass*p)
    sum(mass[seq_along(mass)>observed])
}
all_stats <- draws <- list()
tfs <- unique(tab$TF)
for (i in seq_along(tfs)) {
    tf <- tfs[i]
    all_candidates <- tab[TF==tf & rank==0L, ..endpoints]
    sub <- tab[TF==tf & controls>0L]
    id <- split(seq_len(nrow(sub)),cumsum(sub$rank==0L))
    # split 使用的组名为整数，显式固定为表中候选的顺序。
    id <- id[order(as.integer(names(id)))]
    n <- length(id)
    seed <- 47000L+i
    if (!n) {
        all_stats[[tf]] <- data.table(TF=tf,endpoint=endpoints,candidates=nrow(all_candidates),
                         matched=0L,background=0L,observed_all=as.integer(colSums(all_candidates)),
                         observed=0L,seed=seed,permutations=0L)
        next
    }
    set.seed(seed)
    score <- as.matrix(sub[, ..endpoints])
    null <- matrix(0L,B,length(endpoints),dimnames=list(NULL,endpoints))
    prob <- control <- matrix(0,n,length(endpoints))
    for (j in seq_along(id)) {
        group <- score[id[[j]],,drop=FALSE]
        chosen <- sample.int(nrow(group),B,replace=TRUE)
        null <- null + group[chosen,,drop=FALSE]
        prob[j,] <- colMeans(group)
        control[j,] <- colMeans(group[-1,,drop=FALSE])
    }
    obs <- colSums(score[sub$rank==0L,,drop=FALSE])
    ge <- colSums(sweep(null,2,obs,">="))
    exact <- vapply(seq_along(endpoints),function(k) exact_tail(prob[,k],obs[k]),numeric(1))
    draws[[tf]] <- data.table(TF=tf,draw=seq_len(B),as.data.table(null))
    all_stats[[tf]] <- data.table(TF=tf,endpoint=endpoints,candidates=nrow(all_candidates),
          matched=n,background=nrow(sub)-n,observed_all=as.integer(colSums(all_candidates)),
          observed=as.integer(obs),seed=seed,permutations=B,
          background_expected=colSums(control),fold_background=ratio(obs,colSums(control)),
          null_expected=colSums(prob),null_mean=colMeans(null),
          null_low=apply(null,2,quantile,probs=0.025,type=1,names=FALSE),
          null_high=apply(null,2,quantile,probs=0.975,type=1,names=FALSE),
          n_ge=as.integer(ge),p_empirical=(ge+1)/(B+1),p_exact=exact)
}

# 3. 每种 P 值都在所有可检验 TF × 四个终点上一次性做 BH 校正。总计只作描述。
if (!length(draws)) stop("没有合格匹配组，不能置换。请查看 coverage.tsv。")
stats <- rbindlist(all_stats, use.names=TRUE, fill=TRUE)
stats[matched>0L, q_BH := p.adjust(p_empirical,method="BH")]
stats[matched>0L, q_exact_BH := p.adjust(p_exact,method="BH")]
summary_tab <- stats[, .(candidates=sum(candidates),matched=sum(matched),background=sum(background),
               observed_all=sum(observed_all),observed=sum(observed),
               background_expected=sum(background_expected,na.rm=TRUE),
               null_expected=sum(null_expected,na.rm=TRUE),tested_TFs=sum(matched>0L),
               enriched_TFs=sum(q_BH<0.05 & observed>background_expected,na.rm=TRUE)), by=endpoint]
summary_tab[, fold_background := ratio(observed,background_expected)]

if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("不能创建输出目录 ",out)
write_table <- function(x,file) fwrite(x,file.path(out,file),sep="\t",quote=FALSE,na="NA")
write_table(tab,"pairs.tsv")
write_table(rbindlist(draws),"permutation_counts.tsv")
write_table(stats,"by_tf.tsv")
write_table(summary_tab,"summary.tsv")
print(summary_tab)
cat("DONE  47C  TF",length(draws),"tests",sum(stats$matched>0L),"permutations",B,"\n")

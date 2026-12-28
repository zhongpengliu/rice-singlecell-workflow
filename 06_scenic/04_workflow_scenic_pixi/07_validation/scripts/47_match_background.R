# 第 47A 步。匹配前不读峰或信号。运行名对应第 27、28、42 步。完成后先查 coverage 和 balance。
suppressPackageStartupMessages({
    library(data.table)
    library(Matrix)
})
setDTthreads(1)
args <- commandArgs(TRUE)
if (length(args)!=2L) stop("用法  47_match_background.R rice 07_validation/enrichment/rice/match")
run <- args[1]
out <- args[2]
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请换目录。")
k <- 4L
# 每个特征的最大允许差。log2_mean 是 metacell 平均归一化表达值的 log2。
limits <- c(gc=0.05, detected=0.10, log2_mean=1, repeat_frac=0.10, shared_frac=0.15, usable_bp=125)
read_tab <- function(path) fread(path, sep="\t", quote="", header=TRUE, na.strings=NULL, showProgress=FALSE)

# 1. 在同一 TF 下确定完整候选集。至少两份实验且至少两个实验板才可检验 P1。
a <- read_tab("01_reference/tables/09_GSE299004_samples.tsv")
a[, TF := sub("\\.[0-9]+$", "", tf_transcript_id)]
stopifnot(!anyDuplicated(a$gsm), all(a$genotype=="Nipponbare"),
          all(a$tf_source_species=="Oryza_sativa_Nipponbare"), all(nzchar(a$plate_id)))
available <- a[, .(profiles=.N, plates=uniqueN(plate_id)), by=TF][profiles>=2 & plates>=2]
w <- read_tab(file.path("06_downstream/importance",run,"tf_target.tsv"))
stopifnot(!anyDuplicated(w, by=c("TF","target")), all(w$is_self==as.integer(w$TF==w$target)))
edges <- w[TF!=target & TF %in% available$TF, .(TF,target)]
if (!nrow(edges)) stop("没有具备跨板实验的 TF 候选。")

# 2. 对全部启动子计算重复区间并集和与其他启动子重叠的长度，最后才筛表达基因。
bed <- fread("02_database/promoters/promoters.bed", header=FALSE,
             col.names=c("chrom","start0","end0","gene","score","strand"))
stopifnot(!anyDuplicated(bed$gene), all(bed$start0>=0), all(bed$end0>bed$start0))
gff <- "01_reference/raw/msu7_repeats/osa1_r7.asm.repeat_masked.gff3.gz"
rmask <- read.delim(gff, header=FALSE, comment.char="#", quote="",
                    colClasses=c("character","NULL","character","integer","integer",rep("NULL",4)))
names(rmask) <- c("chrom","kind","left","right")
stopifnot(nrow(rmask)>0L, all(rmask$kind=="repeat_region"), all(rmask$left>=1L),
          all(rmask$left<=rmask$right), all(rmask$chrom %in% bed$chrom))
for (chr in unique(bed$chrom)) {
    ix <- which(bed$chrom==chr)
    r <- rmask[rmask$chrom==chr,]
    windows <- IRanges::IRanges(bed$start0[ix]+1L, bed$end0[ix])
    repeats <- IRanges::IRanges(r$left, r$right)
    width <- max(bed$end0[ix], r$right)
    covered <- IRanges::coverage(repeats, width=width)>0L
    shared <- IRanges::coverage(windows, width=width)>1L
    bed[ix, repeat_bp := as.integer(IRanges::viewSums(IRanges::Views(covered, windows)))]
    bed[ix, shared_bp := as.integer(IRanges::viewSums(IRanges::Views(shared, windows)))]
}
dna <- readLines("02_database/promoters/promoters.fa")
header <- startsWith(dna,">")
ids <- substring(dna[header],2L)
stopifnot(header[1L], !anyDuplicated(ids), setequal(ids, bed$gene))
# 同一启动子可跨多行，分别累加每行碱基数。GC 分母只计 A/C/G/T。
bases <- data.table(i=cumsum(header)[!header], line=toupper(dna[!header]))
bases[, c("width","real","gc") := list(nchar(line), nchar(gsub("[^ACGT]","",line)),
                                      nchar(gsub("[^GC]","",line)))]
bp <- bases[, .(gene=ids[i], length_bp=sum(width), usable_bp=sum(real), gc_bp=sum(gc)), by=i]
bed <- merge(bed, bp, by="gene")
stopifnot(nrow(bed)==length(ids), all(bed$length_bp==bed$end0-bed$start0))

# 3. 第 27 步通过过滤的基因是匹配全集。第 28 步矩阵的均值包含零。
filter <- read_tab(file.path("03_expression/gene_filter",run,"gene_filter.tsv"))
x <- readRDS(file.path("03_expression/normalized",run,"log1p_cp10k.rds"))
g <- filter[keep==TRUE]
stopifnot(!anyDuplicated(filter$gene_id), setequal(bed$gene,filter$gene_id),
          inherits(x,"dgCMatrix"), identical(rownames(x), g$gene_id), ncol(x)>0,
          all(is.finite(x@x) & x@x>0), all(tabulate(x@i+1L,nrow(x))==g$n_metacells_detected),
          all(c(edges$TF, edges$target) %in% g$gene_id))
f <- bed[match(g$gene_id, gene), .(gene,chrom,start0,end0,usable_bp,gc_bp,repeat_bp,shared_bp)]
f[, n_detected := g$n_metacells_detected]
f[, n_metacells := ncol(x)]
f[, mean_log1p := as.numeric(Matrix::rowMeans(x))]
if (any(f$usable_bp<=0 | f$mean_log1p<=0)) stop("存在无有效碱基或未检出的保留基因。")
setorder(f,gene)
f[, gc := gc_bp/usable_bp]
f[, detected := n_detected/n_metacells]
f[, log2_mean := log2(mean_log1p)]
f[, repeat_frac := repeat_bp/(end0-start0)]
f[, shared_frac := shared_bp/(end0-start0)]
f[, region := fifelse(chrom %in% c("ChrUn","ChrSy"),chrom,"Chr1-12")]

# 4. 超出任一上限、序列类别不同或与当前候选窗口相交的基因不进入其备选池。
# 先处理可选数少的候选。距离相同时按 MSU7 编号，背景在同一 TF 内不放回。
features <- names(limits)
z <- as.matrix(f[, ..features])
possible <- function(i,pool) {
    ok <- f$region[pool]==f$region[i] & (f$chrom[pool]!=f$chrom[i] |
          f$start0[pool]>=f$end0[i] | f$end0[pool]<=f$start0[i])
    idx <- pool[ok]
    for (j in seq_along(limits)) {
        idx <- idx[abs(z[idx,j]-z[i,j])<=limits[j]+1e-12]
    }
    diff <- sweep(z[idx,,drop=FALSE], 2, z[i,], "-")
    d2 <- round(rowSums(sweep(diff, 2, limits, "/")^2), 10)
    data.table(idx, d2)[order(d2,idx)]
}
groups <- balances <- coverage <- list()
for (tf in sort(unique(edges$TF),method="radix")) {
    cases <- which(f$gene %in% edges[TF==tf,target])
    pool <- which(f$gene!=tf & !seq_len(nrow(f)) %in% cases)
    if (!length(pool)) stop(tf," 没有可用非候选背景。")
    options <- lapply(cases, possible, pool=pool)
    sizes <- vapply(options,nrow,0L)
    used <- logical(nrow(f))
    sets <- vector("list",length(cases))
    for (j in order(sizes,cases)) {
        i <- cases[j]
        chosen <- head(options[[j]][!used[idx]], k)
        used[chosen$idx] <- TRUE
        n <- nrow(chosen)
        status <- if (n) "MATCHED" else if (sizes[j]==0L) "NO_MATCH" else "USED_UP"
        sets[[j]] <- data.table(TF=tf, target=f$gene[i], gene=f$gene[c(i,chosen$idx)],
                                rank=0:n, compatible=sizes[j], controls=n,
                                distance2=c(0,chosen$d2), status=status)
    }
    block <- rbindlist(sets)
    groups[[tf]] <- block
    rows <- block[rank==0L]
    coverage[[tf]] <- rows[, .(TF=tf, candidates=.N, pool=length(pool), matched=sum(controls>0L),
                                full=sum(controls==k), controls_used=sum(controls),
                                no_match=sum(status=="NO_MATCH"), used_up=sum(status=="USED_UP"))]

    # 每个目标权重相等。组内背景平分一个单位权重。标准差固定用匹配前两组方差的均值开方。
    ok <- block[controls>0L]
    case_id <- match(ok[rank==0,gene],f$gene)
    ctrl_id <- match(ok[rank>0,gene],f$gene)
    weight <- 1/ok[rank>0,controls]
    balances[[tf]] <- rbindlist(lapply(seq_along(features),function(j) {
        xj <- z[,j]
        before <- mean(xj[cases])
        all_bg <- mean(xj[pool])
        ref <- sqrt((var(xj[cases])+var(xj[pool]))/2)
        after <- if (length(case_id)) mean(xj[case_id]) else NA_real_
        bg <- if (length(ctrl_id)) weighted.mean(xj[ctrl_id],weight) else NA_real_
        gaps <- abs(xj[ctrl_id]-xj[match(ok[rank>0,target],f$gene)])
        data.table(TF=tf, feature=features[j], limit=limits[j], before_case=before, pool_mean=all_bg,
                   matched_case=after, matched_control=bg, reference_sd=ref,
                   smd_before=if (is.finite(ref) && ref>0) (before-all_bg)/ref else NA_real_,
                   smd_after=if (is.finite(ref) && ref>0) (after-bg)/ref else NA_real_,
                   max_gap=if (length(gaps)) max(gaps) else NA_real_)
    }))
}
matched <- rbindlist(groups)
summary_tf <- rbindlist(coverage)
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("不能创建输出目录 ",out)
write_table <- function(tab,name) fwrite(tab,file.path(out,name),sep="\t",quote=FALSE,na="NA")
write_table(f,"features.tsv")
write_table(matched,"matches.tsv")
write_table(summary_tf,"coverage.tsv")
write_table(rbindlist(balances),"balance.tsv")
cat("DONE  47A  TF", nrow(summary_tf), "candidates", nrow(edges),
    "matched", sum(summary_tf$matched), "controls", sum(summary_tf$controls_used), "\n")
print(summary_tf)

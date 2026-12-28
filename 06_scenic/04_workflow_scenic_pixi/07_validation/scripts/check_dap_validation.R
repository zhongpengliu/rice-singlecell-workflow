# 第 45 步只读复检。从第 34 步成员和第 18 步 BED 重建配对，用闭区间连接重新统计。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("用法  check_dap_validation.R rice 07_validation/dap/rice")
run <- args[1]
out <- args[2]
read_tsv <- function(path) fread(path, sep="\t", header=TRUE, quote="", na.strings=NULL,
                                 colClasses="character", showProgress=FALSE)
meta <- function(name) read_tsv(file.path("01_reference/tables", name))
read_out <- function(name) read_tsv(file.path(out, paste0(name, ".tsv")))

# 按主键排序后核对所有字段。概率按相对误差判断，不能把极小的 P 值当成零。
compare <- function(name, wanted, key, numeric_fields=character()) {
    got <- read_out(name)
    want <- copy(wanted)
    if (!identical(names(got), names(want)) || nrow(got) != nrow(want) ||
        anyDuplicated(got, by=key) || anyDuplicated(want, by=key)) stop(name, " 表头、行数或主键错误")
    for (k in key) set(want, j=k, value=as.character(want[[k]]))
    setorderv(want, key)
    setorderv(got, key)
    for (field in names(got)) {
        a <- got[[field]]
        b <- want[[field]]
        if (field %in% numeric_fields) {
            ok <- a == "NA" & is.na(b)
            present <- which(!is.na(b))
            value <- suppressWarnings(as.numeric(a[present]))
            ok[present] <- is.finite(value) & abs(value-b[present]) <= abs(b[present])*1e-9
        } else {
            ok <- a == fifelse(is.na(b), "NA", as.character(b))
        }
        if (!all(ok)) stop(name, " 的 ", field, " 不符，排序后行号 ", which(!ok)[1])
    }
    cat(name, nrow(got), "OK\n")
}

# 逐对检查第 34、42 步，不依赖已经输出的第 45 步清单。
members <- read_tsv(file.path("04_network/regulons", run, "members.tsv"))
weights <- read_tsv(file.path("06_downstream/importance", run, "tf_target.tsv"))
key <- c("TF", "target")
setorderv(members, key)
setorderv(weights, key)
stopifnot(nrow(members)>0, !anyDuplicated(members, by=key), nrow(members)==nrow(weights),
          all(members$is_self == as.integer(members$TF == members$target)))
for (field in c(key, "regulon", "motif_grade", "is_self")) {
    stopifnot(identical(members[[field]], weights[[field]]))
}
selected <- members$TF != members$target
importance <- as.numeric(weights$importance[selected])
stopifnot(all(is.finite(importance) & importance>0),
          all(abs(importance-as.numeric(members$weight[selected])) <= importance*1e-10 + 1e-12))
edges <- members[selected, .(TF, target, motif_grade)]
edges[, importance := weights$importance[selected]]

# 全部启动子保留在区间索引中，用于检查一个峰顶是否同时属于其他启动子。
bed <- fread("02_database/promoters/promoters.bed", header=FALSE,
             col.names=c("chrom","start0","end0","target","score","strand"))
tss <- fread("02_database/promoters/promoters.tsv", select=c("gene_id","tss_1based"))
bed[, tss1 := tss$tss_1based[match(target, tss$gene_id)]]
bed[, first := start0 + 1L]
setkey(bed, chrom, first, end0)
filter <- read_tsv(file.path("03_expression/gene_filter", run, "gene_filter.tsv"))
genes <- filter[keep=="TRUE", gene_id]
stopifnot(!anyDuplicated(bed$target), !anyDuplicated(filter$gene_id), !anyNA(bed$tss1),
          setequal(filter$gene_id, bed$target), all(filter$keep %in% c("TRUE","FALSE")),
          all(c(edges$TF, edges$target) %in% genes))
chr12 <- bed[chrom %in% paste0("Chr",1:12), target]
edges <- merge(edges, bed[,.(target, chrom, start0, end0, strand)], by="target", sort=FALSE)

# 实验清单从与主脚本不同的入口重建。用 10 步的逐样本对应表核对阴性对照。
a <- meta("09_GSE299004_samples.tsv")
ctrl <- meta("10_GSE299004_sample_controls.tsv")
m <- match(a$gsm, ctrl$sample_gsm)
stopifnot(!anyNA(m), !anyDuplicated(ctrl$sample_gsm), all(a$plate_id==ctrl$plate_id[m]),
          all(a$tf_transcript_id==ctrl$tf_transcript_id[m]), all(a$genotype=="Nipponbare"),
          all(a$tf_source_species=="Oryza_sativa_Nipponbare"))
multi <- a[, .(source="GSE299004", TF=sub("\\.[0-9]+$", "", tf_transcript_id), sample_id=gsm,
               plate=plate_id, controls=ctrl$control_gsms[m],
               peak_file=file.path("01_reference/raw/GSE299004/narrowPeak",
                                  paste0(gsm,"_",geo_title,"_peaks.narrowPeak.gz")))]
cold <- meta("14_rice_cold_regulome.tsv")[paper_source=="this_study" & dna_cultivar=="Nipponbare",
       .(source="Cold", TF=gene_id, sample_id=gene_id, plate="NA", controls="NA",
         peak_file=file.path("01_reference/raw/rice_cold_regulome/this_study",peak_file))]
# 以下 4 个编号来自第 17 步查证过的 RAP 或 JASPAR 对照。
wrky <- meta("12_GSE266156_samples.tsv")[role=="experiment" & dna_cultivar=="Nipponbare",
       .(source="GSE266156", TF="LOC_Os01g43650", sample_id=gsm, plate="NA", controls=control_gsm,
         peak_file=file.path("01_reference/raw/GSE266156",peak_file))]
ids <- c(OsBZIP42="LOC_Os05g41070", OsBZIP69="LOC_Os08g43600", OsBZIP77="LOC_Os09g36910")
bzip <- meta("13_GSE207402_samples.tsv")[role=="experiment" & dna_cultivar=="Nipponbare",
       .(source="GSE207402", TF=unname(ids[protein]), sample_id=gsm, plate="NA", controls=control_gsm,
         peak_file=file.path("01_reference/raw/GSE207402/experiments",peak_file))]
assays <- rbind(multi,wrky,bzip,cold)
stopifnot(nrow(multi)==56, nrow(cold)==20, nrow(wrky)==2, nrow(bzip)==3, !anyNA(assays$TF),
          uniqueN(assays$TF)==47, !anyDuplicated(assays$sample_id), all(file.exists(assays$peak_file)))
assays[, candidate_edges := sum(edges$TF == .BY$TF), by=TF]
compare("assays", assays, "sample_id")
edges[, source := assays$source[match(TF, assays$TF)]]
edges[is.na(source), source := "NA"]
edges[, profiles := sum(assays$TF == .BY$TF), by=TF]

edges[, `:=`(overlap_profiles=NA_integer_, summit_profiles=NA_integer_, shared_region=NA_integer_,
             unique_summit=NA_integer_, halo_overlap=NA_integer_, cold_bed_alt=NA_integer_,
             status=fifelse(source=="NA","NO_ASSAY","OUT_OF_SCOPE"))]
# XLS 与冷响应起点从 1 起算，narrowPeak 的起点先加 1。末端均按闭区间计算。
read_peaks <- function(path, study, sample) {
    x <- read.delim(path, header=study=="GSE266156", quote="", colClasses="character",
                    comment.char="", check.names=FALSE)
    p <- data.table(sample_id=sample, peak_row=seq_len(nrow(x)), chrom=sub("^chr","Chr",x[[1]]),
                    l=as.integer(x[[2]]), r=as.integer(x[[3]]), top=NA_integer_)
    if (study=="GSE266156") {
        p[, top := as.integer(x[[5]])]
        p <- p[10^(-as.numeric(x[[9]])) <= 0.05]
    } else if (study!="Cold") {
        p[, l := l+1L]
        offset <- as.integer(x[[10]])
        p[, top := fifelse(offset<0, NA_integer_, l+offset)]
    }
    p
}

join_promoters <- function(p) {
    pairs <- foverlaps(p, bed, by.x=c("chrom","l","r"), which=TRUE, nomatch=NULL)
    cbind(p[pairs$xid], bed[pairs$yid, .(target, first, end0, tss1, strand)])
}
halo <- character()
if ("GSE207402" %in% edges$source) {
    h <- meta("13_GSE207402_samples.tsv")[role=="control",peak_file]
    halo <- join_promoters(read_peaks(file.path("01_reference/raw/GSE207402/controls",h),
                                     "GSE207402","control"))$target
}
shared <- function(id, l, r) {
    # 至少两张不同的样本表，其启动子内的峰顶所属区间两两比较。
    contact <- outer(l, r, "<=")
    as.integer(any(contact & t(contact) & outer(id, id, "!=")))
}


hit_rows <- list()
summary_rows <- list()
for (id in unique(edges$TF)) {
    rows <- which(edges$TF==id)
    study <- edges$source[rows[1]]
    files <- assays[TF==id]
    pool <- switch(study, "NA"=character(), GSE299004=genes, intersect(genes,chr12))
    pool <- setdiff(pool, id)
    candidates <- intersect(pool, edges$target[rows])
    scored <- rows[edges$target[rows] %in% candidates]
    if (length(scored)) {
        edges[scored, `:=`(overlap_profiles=0L, status="NO_OVERLAP")]
        if (study=="Cold") {
            edges[scored, cold_bed_alt := 0L]
        } else {
            edges[scored, `:=`(summit_profiles=0L, shared_region=0L, unique_summit=0L)]
            if (study=="GSE207402") edges[scored, halo_overlap:=as.integer(target %in% halo)]
        }
    }
    positive <- character()
    if (nrow(files)) {
        p <- rbindlist(lapply(seq_len(nrow(files)), function(j)
            read_peaks(files$peak_file[j], study, files$sample_id[j])))
        h <- join_promoters(p)
        h[, inside := between(top, first, end0)]
        h[, n_prom := if (is.na(top[1])) NA_integer_ else sum(inside), by=.(sample_id,peak_row)]
        h <- h[target %in% pool]
        positive <- if (study=="Cold") unique(h$target) else unique(h[inside==TRUE,target])
        h <- h[target %in% candidates]
        if (nrow(h)) {
            hit_rows[[id]] <- h[, .(TF=id, target, sample_id, peak_row, chrom, start0=l-1L, end0=r,
                              overlap_bp=pmin(r,end0) - pmax(l,first) + 1L, summit0=top-1L,
                              summit_inside=as.integer(inside),
                              signed_distance=(top-tss1)*fifelse(strand=="+",1L,-1L),
                              promoters_at_summit=n_prom)]
            counts <- h[, .(n=uniqueN(sample_id), alt=as.integer(any(l<pmin(r,end0)))), by=target]
            idx <- rows[match(counts$target,edges$target[rows])]
            edges[idx, overlap_profiles := counts$n]
            if (study=="Cold") {
                edges[idx, `:=`(status="COLD_OVERLAP", cold_bed_alt=counts$alt)]
            } else {
                edges[idx, status := "INTERVAL_ONLY"]
                tops <- h[inside==TRUE]
                if (nrow(tops)) {
                    stat <- tops[, .(n=uniqueN(sample_id), alone=as.integer(any(n_prom==1L)),
                                      overlap=shared(sample_id,l,r)), by=target]
                    j <- rows[match(stat$target, edges$target[rows])]
                    edges[j, `:=`(summit_profiles=stat$n, unique_summit=stat$alone,
                                  shared_region=stat$overlap,
                                  status=fifelse(stat$n>1L,"SUMMIT_MULTI","SUMMIT_ONE"))]
                }
            }
        }
    }

    # 从第 27 步的非自身表达基因中剔除候选靶基因，重新计算背景、上尾概率及校正值。
    others <- setdiff(pool, candidates)
    n <- length(candidates)
    k <- sum(candidates %in% positive)
    b <- sum(others %in% positive)
    rate <- if (n) k/n else NA_real_
    other_rate <- if (length(others)) b/length(others) else NA_real_
    q <- if (n && length(others)) phyper(k-1, length(positive), length(pool)-length(positive),
                                          n, lower.tail=FALSE) else NA_real_
    tops_available <- n>0 && study!="Cold"
    summary_rows[[id]] <- data.table(TF=id, source=study, edges=length(rows), profiles=nrow(files),
        tested=n, hits=if (n) k else NA_integer_,
        multi=if (tops_available) sum(edges$summit_profiles[scored]>=2) else NA_integer_,
        shared_region=if (tops_available) sum(edges$shared_region[scored]) else NA_integer_,
        unique_summit=if (tops_available) sum(edges$unique_summit[scored]) else NA_integer_, rate=rate,
        other_genes=if (nrow(files)) length(others) else NA_integer_,
        other_hits=if (nrow(files)) b else NA_integer_, other_rate=other_rate,
        fold=if (n && b) rate/other_rate else NA_real_, p_greater=q)
}
summary_tf <- rbindlist(summary_rows)
summary_tf[, q_BH := NA_real_]
summary_tf[!is.na(p_greater),q_BH := p.adjust(p_greater, method="BH"),by=source]
compare("by_tf", summary_tf, "TF", c("rate","other_rate","fold","p_greater","q_BH"))
compare("edges", edges[, .(TF, target, importance, motif_grade, source, chrom, start0, end0, strand,
        profiles, overlap_profiles, summit_profiles, shared_region, unique_summit, halo_overlap,
        cold_bed_alt, status)], key)
hit_table <- rbindlist(hit_rows)
if (!length(hit_rows)) {
    hit_table <- data.table(TF=character(),target=character(),sample_id=character(),peak_row=integer(),
                      chrom=character(),start0=integer(),end0=integer(),overlap_bp=integer(),
                      summit0=integer(),summit_inside=integer(),signed_distance=integer(),
                      promoters_at_summit=integer())
}
compare("hits", hit_table, c("TF","target","sample_id","peak_row"))

totals <- rbindlist(lapply(c("GSE299004","GSE266156","GSE207402","Cold","NA"), function(study) {
    v <- edges[source==study]
    s <- v$status
    data.table(source=study, TFs=uniqueN(v$TF), edges=nrow(v),
        tested=sum(!s %in% c("NO_ASSAY","OUT_OF_SCOPE")), SUMMIT_MULTI=sum(s=="SUMMIT_MULTI"),
        SUMMIT_ONE=sum(s=="SUMMIT_ONE"), INTERVAL_ONLY=sum(s=="INTERVAL_ONLY"),
        COLD_OVERLAP=sum(s=="COLD_OVERLAP"), NO_OVERLAP=sum(s=="NO_OVERLAP"),
        OUT_OF_SCOPE=sum(s=="OUT_OF_SCOPE"), NO_ASSAY=sum(s=="NO_ASSAY"))
}))
compare("by_source", totals, "source")
cat("PASS  45  edges", nrow(edges), "tested", sum(totals$tested),
    "summits", sum(totals$SUMMIT_ONE + totals$SUMMIT_MULTI),
    "cold", sum(totals$COLD_OVERLAP), "peak-edge rows", nrow(hit_table), "\n")

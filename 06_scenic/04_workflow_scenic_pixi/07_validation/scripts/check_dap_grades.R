# 第 46 步只读复检。由第 42 步配对、原始峰和全部启动子重新判断，不读取第 45 步的峰命中表。
# 唯一复用的信号输入为第 45 步逐样本的全启动子均值。看末行 PASS  46。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("用法  check_dap_grades.R rice 07_validation/evidence/rice")
run <- args[1]
out <- args[2]
read_tsv <- function(path) fread(path, sep="\t", quote="", header=TRUE, na.strings=NULL,
                                 colClasses="character", showProgress=FALSE)
meta <- function(name) read_tsv(file.path("01_reference/tables", name))
edge <- c("TF", "target")
sample_key <- c(edge, "gsm")

# 1. 逐个恢复有同名 TF 实验的非自身关系和对应阴性对照。
w <- read_tsv(file.path("06_downstream/importance", run, "tf_target.tsv"))
a <- meta("09_GSE299004_samples.tsv")
n <- meta("10_GSE299004_controls.tsv")
m <- meta("10_GSE299004_sample_controls.tsv")
stopifnot(!anyDuplicated(w, by=edge), all(w$is_self==as.integer(w$TF==w$target)),
          !anyDuplicated(a$gsm), !anyDuplicated(n$gsm), !anyDuplicated(m$sample_gsm),
          all(a$genotype=="Nipponbare"), all(a$tf_source_species=="Oryza_sativa_Nipponbare"),
          all(n$genotype=="Nipponbare"), all(n$tf_id=="negative_control"))
a[, TF := sub("\\.[0-9]+$", "", tf_transcript_id)]
a[, controls := vapply(plate_id, function(id) paste(sort(n[plate_id==id, gsm]), collapse=","), "")]
i <- match(a$gsm, m$sample_gsm)
stopifnot(!anyNA(i), all(nzchar(a$controls)), all(a$plate_id==m$plate_id[i]),
          all(a$tf_transcript_id==m$tf_transcript_id[i]), all(a$controls==m$control_gsms[i]))
e <- w[TF!=target & TF %in% a$TF, .(TF, target, importance, motif_grade)]
a <- a[TF %in% e$TF]
expected <- merge(e[, ..edge], a[, .(TF, gsm, plate=plate_id, controls)], by="TF", allow.cartesian=TRUE)
s <- read_tsv(file.path("07_validation/signal", run, "by_sample.tsv"))
setnames(s, "sample_id", "gsm")
stopifnot(nrow(e)>0L, !anyDuplicated(s, by=sample_key), nrow(s)==nrow(expected),
          fsetequal(s[, names(expected), with=FALSE], expected))

# 2. 单碱基峰顶与所有启动子做 1 基闭区间连接。为每个原峰计数后才保留候选靶基因。
bed <- fread("02_database/promoters/promoters.bed", header=FALSE,
             col.names=c("chrom","start0","end0","target","score","strand"))
stopifnot(!anyDuplicated(bed$target), all(e$target %in% bed$target), all(bed$start0 < bed$end0))
bed[, first := start0+1L]
setkey(bed, chrom, first, end0)
read_summits <- function(j) {
    path <- file.path("01_reference/raw/GSE299004/narrowPeak",
                      paste0(a$gsm[j], "_", a$geo_title[j], "_peaks.narrowPeak.gz"))
    if (file.size(path)!=as.numeric(a$narrowPeak_bytes[j])) stop("峰文件大小不符 ", path)
    raw <- read.delim(path, header=FALSE, quote="", comment.char="", colClasses="character")
    p <- data.table(peak_row=seq_len(nrow(raw)), chrom=sub("^chr", "Chr", raw[[1]]),
                    start0=as.integer(raw[[2]]), end0=as.integer(raw[[3]]), offset=as.integer(raw[[10]]))
    stopifnot(all(p$start0>=0L), all(p$start0<p$end0), all(p$offset>=-1L),
              all(p$offset<p$end0-p$start0))
    p <- p[offset>=0L]
    p[, summit0 := start0+offset]
    p[, c("left", "right") := list(summit0+1L, summit0+1L)]
    ix <- foverlaps(p, bed, by.x=c("chrom","left","right"), which=TRUE, nomatch=NULL)
    h <- p[ix$xid, .(peak_row, start0, end0, summit0)]
    h[, target := bed$target[ix$yid]]
    h[, promoters := .N, by=peak_row]
    h[, c("TF", "gsm") := list(a$TF[j], a$gsm[j])]
    h[target %in% e[TF==a$TF[j], target]]
}
tops <- rbindlist(lapply(seq_len(nrow(a)), read_summits))

# 3. 从对照数值重算阈值。峰与实验信号必须属于同一 GSM，不采用上游的通过标志。
negative_values <- lapply(strsplit(s$control_means, ",", fixed=TRUE), as.numeric)
s[, mean := as.numeric(experiment_mean)]
stopifnot(all(lengths(negative_values)==lengths(strsplit(s$controls, ",", fixed=TRUE))),
          all(is.finite(unlist(negative_values))), all(unlist(negative_values)>=0),
          all(is.finite(s$mean)), all(s$mean>=0))
s[, median := vapply(negative_values, stats::median, 0.0)]
s[, maximum := vapply(negative_values, max, 0.0)]
profiles <- s[, .(profiles=.N), by=edge]
passed <- s[mean>median, .(TF, target, gsm, plate, mean, median, maximum)]
hit <- merge(tops, passed, by=sample_key)
support <- unique(hit, by=sample_key)[, .(supporting_gsms=paste(sort(gsm),collapse=","),
                 supporting_above_max=sum(mean>maximum), supporting_profiles=.N), by=edge][supporting_profiles>=2L]

# 4. 自连接生成不同样本的所有峰对。用闭区间端点和相互包含分别判断，按满足的层数计分。
side <- function(prefix) {
    d <- hit[, .(TF, target, gsm, plate, peak_row, start0, end0, summit0, promoters, mean, median, maximum)]
    setnames(d, 3:ncol(d), paste0(prefix, names(d)[-(1:2)]))
    d
}
p <- merge(side("s1_"), side("s2_"), by=edge, allow.cartesian=TRUE)[s1_gsm<s2_gsm]
p[, cross_plate := as.integer(s1_plate!=s2_plate)]
p[, overlap_bp := pmax(0L, pmin(s1_end0,s2_end0) - pmax(s1_start0+1L,s2_start0+1L) + 1L)]
p[, summit_gap_bp := abs(s1_summit0-s2_summit0)]
p[, reciprocal := as.integer(between(s1_summit0+1L,s2_start0+1L,s2_end0) &
                             between(s2_summit0+1L,s1_start0+1L,s1_end0))]
p[, both_unique := as.integer(s1_promoters+s2_promoters==2L)]
p[, both_above_max := as.integer(s1_mean>s1_maximum & s2_mean>s2_maximum)]
p[, level := fcase(cross_plate==0L, 0L, overlap_bp==0L, 1L, reciprocal==0L, 2L,
                   both_unique==0L, 3L, both_above_max==0L, 4L, default=5L)]
grades <- c("P4","P4","P3","P3","P2","P1")
reasons <- c("SAME_PLATE_ONLY","NO_PEAK_OVERLAP","SUMMITS_NOT_RECIPROCAL",
             "PROMOTER_AMBIGUOUS","NOT_BOTH_ABOVE_MAX","BOTH_ABOVE_MAX")
p[, pair_grade := grades[level+1L]]
best <- p[, .(best_level=max(0L, level), n_peaks=.N), by=.(TF,target,s1_gsm,s2_gsm)]
counts <- best[, .(grade=grades[max(0L, best_level)+1L], reason=reasons[max(0L, best_level)+1L],
                  peak_pairs=sum(n_peaks), cross_plate_pairs=sum(best_level>=1L),
                  overlap_pairs=sum(best_level>=2L), reciprocal_pairs=sum(best_level>=3L),
                  unique_pairs=sum(best_level>=4L), strict_pairs=sum(best_level==5L)), by=edge]
stopifnot(fsetequal(counts[, ..edge], support[, ..edge]))
b <- merge(e, bed, by="target")
b <- merge(b, profiles, by=edge)
b <- merge(b, support, by=edge)
b <- merge(b, counts, by=edge)
b[, review_sequence := as.integer(chrom %in% c("ChrSy","ChrUn"))]
fields <- c(edge,"grade","reason","chrom","start0","end0","strand","review_sequence","importance",
            "motif_grade","profiles","supporting_profiles","supporting_gsms","supporting_above_max","peak_pairs",
            "cross_plate_pairs","overlap_pairs","reciprocal_pairs","unique_pairs","strict_pairs")
b <- b[, ..fields]

# 5. 按主键比较六张表的所有字段，允许改变行序。只给浮点信号留出读写误差。
compare <- function(name, want, ids) {
    got <- read_tsv(file.path(out, paste0(name, ".tsv")))
    if (!identical(names(got), names(want)) || nrow(got)!=nrow(want) ||
        anyDuplicated(got, by=ids) || anyDuplicated(want, by=ids)) stop(name, " 表头、行数或主键错误")
    want <- copy(want)
    for (k in ids) set(want, j=k, value=as.character(want[[k]]))
    setorderv(want, ids)
    setorderv(got, ids)
    for (k in names(got)) {
        x <- got[[k]]
        y <- want[[k]]
        if (grepl("^s[12]_(mean|median|maximum)$", k)) {
            x <- as.numeric(x)
            ok <- is.finite(x) & abs(x-y)<=1e-12*abs(y)
        } else {
            ok <- as.character(x)==as.character(y)
        }
        if (!isTRUE(all(ok))) stop(name, " 的 ", k, " 不符，排序后行号 ", which(!ok | is.na(ok))[1])
    }
    cat(name, nrow(got), "OK\n")
}
pair_fields <- c(edge,"pair_grade","cross_plate","overlap_bp","summit_gap_bp","reciprocal",
                 "both_unique","both_above_max",grep("^s[12]_", names(p), value=TRUE))
compare("peak_pairs", p[, ..pair_fields], c(edge,"s1_gsm","s1_peak_row","s2_gsm","s2_peak_row"))
compare("graded_edges", b, edge)
compare("priority", b[grade=="P1"], edge)
compare("expanded", b[grade %in% c("P1","P2")], edge)
by_grade <- rbindlist(lapply(paste0("P",1:4), function(g) {
    keep <- b$grade==g
    data.table(grade=g, edges=sum(keep), TFs=uniqueN(b$TF[keep]), targets=uniqueN(b$target[keep]))
}))
compare("by_grade", by_grade, "grade")
all_edges <- merge(e, b[, .(TF,target,grade)], by=edge, all.x=TRUE)
by_tf <- all_edges[, .(tested=.N, eligible=sum(!is.na(grade)), P1=sum(grade %in% "P1"),
                       P2=sum(grade %in% "P2"), P3=sum(grade %in% "P3"), P4=sum(grade %in% "P4"),
                       expanded=sum(grade %in% c("P1","P2"))), by=TF]
coverage <- a[, .(profiles=.N, plates=uniqueN(plate_id)), by=TF]
compare("by_tf", merge(coverage, by_tf, by="TF"), "TF")
cat("PASS  46  assays", nrow(a), "tested", nrow(e), "eligible", nrow(b),
    "peak pairs", nrow(p), "P1", sum(by_tf$P1), "expanded", sum(by_tf$expanded), "\n")

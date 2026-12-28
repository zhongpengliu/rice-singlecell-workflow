# 第 50 步只读复检。由样本、峰对、匹配组及逐档距离重建八份名单和两张汇总。
# 在项目根目录运行，末行应有 PASS  50。无需重跑峰识别、网络推断或置换。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(warn=2)  # 发现残缺表格时停止，避免只校验已读入的部分
args <- commandArgs(TRUE)
if (length(args)!=2) stop("用法  check_evidence_integration.R rice 07_validation/integration/rice")
run <- args[1]
out <- args[2]
edge <- c("TF","target")
read_tsv <- function(path) fread(file=path,sep="\t",header=TRUE,quote="",na.strings="NA",
                                 colClasses="character",showProgress=FALSE)
input <- function(folder,file) read_tsv(file.path("07_validation",folder,run,file))

# 按主键对齐后逐列比较。原表中的权重、P 值及半碱基距离均应原样保留。
check <- function(name,want,ids=edge) {
    got <- read_tsv(file.path(out,paste0(name,".tsv")))
    if (!identical(names(got),names(want)) || nrow(got)!=nrow(want) ||
        anyDuplicated(got,by=ids) || anyDuplicated(want,by=ids)) stop(name," 表头、行数或主键错误")
    setorderv(got,ids)
    want <- copy(want)
    setorderv(want,ids)
    for (field in names(got)) {
        if (!identical(as.character(got[[field]]),as.character(want[[field]])))
            stop(name," 列不符 ",field)
    }
    cat(name,nrow(got),"OK\n")
}

# 1. 按基因号去掉自身项。以同一 TF 的原始样本数、逐样本信号和峰顶重新计算支持数。
m <- read_tsv(file.path("06_downstream/importance",run,"tf_target.tsv"))
stopifnot(!anyDuplicated(m,by=edge), all(as.integer(m$is_self)==(m$TF==m$target)))
x <- m[TF!=target,.(TF,target,regulon,weight,importance,in_gmt,motif_grade)]
d <- input("dap","edges.tsv")
stopifnot(!anyDuplicated(d,by=edge),fsetequal(d[,..edge],x[,..edge]))
x <- merge(x,d,by=c(edge,"importance","motif_grade"))
stopifnot(nrow(x)==nrow(d),nrow(x)>0)
setnames(x,"status","dap_status")
x[,review_sequence:=as.integer(chrom %in% c("ChrSy","ChrUn"))]
a <- input("dap","assays.tsv")
# 实验覆盖按清单和第 45 步适用范围重建。先按样本去重，冷响应只计区间。
h <- input("dap","hits.tsv")
n <- h[,.(over=uniqueN(sample_id),summits=uniqueN(sample_id[summit_inside %in% "1"])),by=edge]
assays <- a[,.(study=unique(source),sample_n=uniqueN(sample_id)),by=TF]
x <- merge(merge(x,assays,by="TF",all.x=TRUE),n,by=edge,all.x=TRUE)
x[is.na(over),c("over","summits"):=.(0L,0L)]
x[is.na(sample_n),sample_n:=0L]
x[,state:=fcase(is.na(study),"NO_ASSAY",study!="GSE299004" & !chrom %in% paste0("Chr",1:12),"OUT_OF_SCOPE",
                over==0,"NO_OVERLAP",study=="Cold","COLD_OVERLAP",
                summits>=2,"SUMMIT_MULTI",summits==1,"SUMMIT_ONE",default="INTERVAL_ONLY")]
stopifnot(identical(x$study,x$source),all(x$sample_n==as.integer(x$profiles)),all(x$state==x$dap_status))
plate <- a[source=="GSE299004",.(plates=uniqueN(plate)),by=TF]
cross <- x[source=="GSE299004" & TF %in% plate[plates>=2,TF],..edge]
s <- input("signal","by_sample.tsv")
stopifnot(!anyDuplicated(s,by=c(edge,"sample_id")))
s[, mid := as.numeric(experiment_mean)>as.numeric(control_median)]
s[, high := as.numeric(experiment_mean)>as.numeric(control_max)]
s[, good := summit=="1" & mid]
signal <- s[,.(n=.N,tops=sum(summit=="1"),above_median_profiles=sum(mid),
               above_max_profiles=sum(high),summit_above_median_profiles=sum(good),
               supporting_gsms=if (sum(good)>=2) paste(sort(sample_id[good],method="radix"),collapse=",") else NA_character_,
               supporting_above_max=if (sum(good)>=2) sum(summit=="1" & high) else NA_integer_),by=edge]
stopifnot(fsetequal(x[source=="GSE299004",..edge],signal[,..edge]))
x <- merge(x,signal,by=edge,all.x=TRUE)
stopifnot(x[!is.na(n),all(n==as.integer(profiles) & tops==as.integer(summit_profiles))])

# 2. 从同一对峰上满足的条件确定分级。第 47 步只用 gene 等于 target 的原候选。
pairs <- input("evidence","peak_pairs.tsv")
pairs[, across := s1_plate!=s2_plate]
pairs[, mutual := across & reciprocal=="1"]
pairs[, unique_pair := mutual & both_unique=="1"]
g <- pairs[,.(reason=fcase(any(unique_pair & both_above_max=="1"),"BOTH_ABOVE_MAX",
                           any(unique_pair),"NOT_BOTH_ABOVE_MAX",any(mutual),"PROMOTER_AMBIGUOUS",
                           any(across & as.integer(overlap_bp)>0),"SUMMITS_NOT_RECIPROCAL",
                           any(across),"NO_PEAK_OVERLAP",default="SAME_PLATE_ONLY")),by=edge]
g[,grade:=fcase(reason=="BOTH_ABOVE_MAX","P1",reason=="NOT_BOTH_ABOVE_MAX","P2",
                reason %in% c("PROMOTER_AMBIGUOUS","SUMMITS_NOT_RECIPROCAL"),"P3",default="P4")]
stopifnot(fsetequal(g[,..edge],signal[summit_above_median_profiles>=2,..edge]))
x <- merge(x,g,by=edge,all.x=TRUE)
groups <- input("enrichment","match/matches.tsv")
b <- groups[gene==target,.(TF,target,match_status=status,controls)]
stopifnot(!anyDuplicated(b,by=edge),fsetequal(b[,..edge],cross),
          all((as.integer(b$controls)>0)==(b$match_status=="MATCHED")))
x <- merge(x,b,by=edge,all.x=TRUE)

# 3. 从全部共同位点重选代表位点。先按最远距离，再按距离和、位点及峰号打破并列。
id <- c(edge,"s1_gsm","s1_peak_row","s2_gsm","s2_peak_row")
p <- input("motif_position","position/by_edge.tsv")
stopifnot(!anyDuplicated(p,by=edge),fsetequal(g[,..edge],p[,..edge]))
valid <- merge(pairs,g,by=edge)[across & pair_grade==grade,..id]
shared <- input("motif_position","position/shared_sites.tsv")
sites <- merge(shared,valid,by=id)
sites[,far:=pmax(as.numeric(d1_bp),as.numeric(d2_bp))]
sites[,total:=as.numeric(d1_bp)+as.numeric(d2_bp)]
sites[,c("start","end","row1","row2"):=lapply(.SD,as.integer),
      .SDcols=c("site_start0","site_end0","s1_peak_row","s2_peak_row")]
setorder(sites,TF,target,far,total,motif_id,start,end,site_strand,s1_gsm,row1,s2_gsm,row2)
best <- unique(sites,by=edge)
best[,max_bp:=sprintf("%.1f",far)]
info <- merge(p[,.(TF,target,eligible_pairs,scannable,promoter_sites,peak_hits)],best,by=edge,all.x=TRUE)
info[,near50:=as.integer(!is.na(far) & far<=50)]
info[,position_status:=fcase(eligible_pairs=="0","NO_PAIR",scannable=="0","UNSCANNABLE",
                             promoter_sites=="0","NO_SITE",peak_hits=="0","PROMOTER_ONLY",
                             is.na(far),"PEAK_ONLY",near50==1,"SHARED_50",default="SHARED_FAR")]
x <- merge(x,info,by=edge,all.x=TRUE)

# 4. 不读取 stability.tsv。每条距离分别比较四个半径，常规序列同时参加两种范围。
z <- input("robustness","grid/by_edge.tsv")
stopifnot(!anyDuplicated(z,by=c(edge,"rule","p_limit")),
          fsetequal(unique(z[,..edge]),g[grade %in% c("P1","P2"),..edge]))
z[,c("any_bp","fixed_bp"):=lapply(.SD,as.numeric),.SDcols=c("any_bp","fixed_bp")]
z[,copies:=ifelse(chrom %in% c("ChrUn","ChrSy"),1L,2L)]
z[,count:=0L]
for (bp in c(25,50,100,200)) {
    z[,count:=count+(!is.na(any_bp) & any_bp<=bp)+(!is.na(fixed_bp) & fixed_bp<=bp)]
}
grid <- z[,.(included=8L*sum(copies),evaluable=8L*sum(copies*as.integer(evaluable)),
             hits=sum(copies*count),strict_na=all(evaluable[p_limit=="1e-5"]=="0")),by=edge]
fixed <- z[p_limit=="1e-4" & ((grade=="P1" & rule=="max") | (grade=="P2" & rule=="median")),
           .(TF,target,fixed_near50=as.integer(!is.na(fixed_bp) & fixed_bp<=50))]
x <- merge(x,merge(grid,fixed,by=edge),by=edge,all.x=TRUE)
x[!is.na(included),primary_hit:=as.integer(grade=="P1" & near50==1)]
x[!is.na(included),stability_flag:="OTHER"]
x[primary_hit==1 & included==96 & evaluable==96 & hits==96,stability_flag:="ALL_96"]
x[primary_hit==1 & included==96 & evaluable==64 & hits==64 & strict_na,stability_flag:="LIMITED_64"]

# 5. 从两套完整的原始 P 值分别复算 BH。第 48 步在 q 等于 0.05 时也通过。
verify_bh <- function(tbl,p) {
    usable <- !is.na(p)
    stopifnot(identical(is.na(tbl$q_BH),!usable))
    adj <- p.adjust(as.numeric(p[usable]),"BH")
    stopifnot(all(abs(adj-as.numeric(tbl$q_BH[usable]))<=1e-10*adj))
}
bg <- input("enrichment","permute/by_tf.tsv")
ct <- input("motif_position","centrality/by_tf.tsv")
verify_bh(bg,bg$p_empirical)
verify_bh(ct,ct$p_upper)
bg <- bg[endpoint=="P1",.(TF,tf_bg_p1_fold=fold_background,tf_bg_p1_q_BH=q_BH)]
ct <- ct[group=="P1",.(TF,tf_pos_p1_fold=fold,tf_pos_p1_q_BH=q_BH,
                      tf_pos_p1_pass=as.integer(as.numeric(q_BH)<=0.05))]
stopifnot(!anyDuplicated(bg$TF),!anyDuplicated(ct$TF),setequal(bg$TF,cross$TF),setequal(ct$TF,g[grade=="P1",TF]))
stats <- merge(bg,ct,by="TF",all=TRUE)
x <- merge(x,stats,by="TF",all.x=TRUE)
stopifnot(nrow(x)==nrow(d),!anyDuplicated(x,by=edge))

# 6. 首先按列核验总表。每个子集都从上游重建的 x 提取，不能从待验收总表回抄。
columns <- c("TF","target","regulon","weight","importance","in_gmt","motif_grade",
             "source","chrom","start0","end0","strand","profiles","overlap_profiles","summit_profiles",
             "shared_region","unique_summit","dap_status","review_sequence","above_median_profiles",
             "above_max_profiles","summit_above_median_profiles","grade","reason","supporting_gsms",
             "supporting_above_max","match_status","controls","position_status","near50","max_bp",
             "motif_id","site_start0","site_end0","site_strand","s1_gsm","s1_peak_row","s2_gsm",
             "s2_peak_row","d1_bp","d2_bp","fixed_near50","included","evaluable","hits","primary_hit",
             "stability_flag","tf_bg_p1_fold","tf_bg_p1_q_BH","tf_pos_p1_fold","tf_pos_p1_q_BH","tf_pos_p1_pass")
x <- x[,..columns]
sets <- list(all=x,no_assay=x[dap_status=="NO_ASSAY"],out_of_scope=x[dap_status=="OUT_OF_SCOPE"],
             assayed=x[!dap_status %in% c("NO_ASSAY","OUT_OF_SCOPE")],
             no_overlap=x[dap_status=="NO_OVERLAP"],interval_only=x[dap_status=="INTERVAL_ONLY"],
             summit_one=x[dap_status=="SUMMIT_ONE"],summit_multi=x[dap_status=="SUMMIT_MULTI"],
             cold_overlap=x[dap_status=="COLD_OVERLAP"],cross_plate=x[!is.na(match_status)],
             matched=x[match_status=="MATCHED"],unmatched=x[match_status %in% c("NO_MATCH","USED_UP")],
             supported=x[!is.na(grade)],expanded=x[grade %in% c("P1","P2")],priority=x[grade=="P1"],
             motif_supported=x[grade=="P1" & near50==1],robust=x[stability_flag=="ALL_96"],
             limited=x[stability_flag=="LIMITED_64"])
by_tf <- unique(x[,.(TF,source)])
totals <- list()
for (name in names(sets)) {
    y <- sets[[name]]
    if (name %in% c("all","assayed","supported","expanded","priority","motif_supported","robust","limited"))
        check(paste0(name,"_edges"),y)
    totals[[name]] <- data.table(set=name,edges=nrow(y),TFs=uniqueN(y$TF),targets=uniqueN(y$target))
    by_tf[, (name) := tabulate(match(y$TF,TF),nbins=.N)]
}
check("by_tf",merge(by_tf,stats,by="TF",all.x=TRUE),"TF")
check("summary",rbindlist(totals),"set")
cat("PASS  50  TFs",nrow(by_tf),"edges",nrow(x),"robust",nrow(sets$robust),"limited",nrow(sets$limited),"\n")

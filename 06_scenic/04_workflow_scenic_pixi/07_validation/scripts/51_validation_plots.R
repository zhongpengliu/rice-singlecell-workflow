# 51A 只读第 47、49、50 步的同批结果，输出绘图数据、八张单图和九页 PDF。
# 从项目根目录执行。完成后先看 validation.pdf，再单独运行复检。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(TRUE)
demo <- length(args)==3 && args[3]=="--demo"
if (length(args)!=2 && !demo) stop("用法  51_validation_plots.R rice 07_validation/report/rice [--demo]")
run <- args[1]
out <- args[2]
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out," 已存在，请直接复检或换新目录。")
if (!capabilities("cairo") || !capabilities("png")) stop("请检查 Pixi 的 R 图形设备。")
# 52 步从教学目录调用本脚本。绘图函数始终取自脚本所在目录。
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
source(file.path(dirname(script), "validation_panels.R"))
if (run=="demo52" && !demo) stop("教学批次请在命令末尾加 --demo。")
if (demo) {
    figure_label <- cover_label <- "SIMULATED DATA     /     TRAINING ONLY"
    cover_subtitle <- "A worked example with synthetic promoters, peaks and signal tracks"
    cover_note <- "All observations are simulated. The numbers illustrate selection rules and have no biological interpretation."
}

# A、B 使用第 50 步的名单和覆盖统计。C、E 使用全部已分级关系，未找到共同位点的单列。
input <- function(folder,file) fread(file=file.path("07_validation",folder,run,file),sep="\t",
                                    quote="",na.strings="NA",header=TRUE,
                                    colClasses=if (file %in% c("grid/grid.tsv","influence/position.tsv"))
                                        list(character="p_limit") else NULL)
s <- input("integration","summary.tsv")
x <- input("integration","all_edges.tsv")
h <- input("integration","robust_edges.tsv")
stopifnot(!anyDuplicated(s$set),!anyDuplicated(x,by=c("TF","target")),all(x$TF!=x$target),
          nrow(x)==s[set=="all",edges],nrow(h)==s[set=="robust",edges],
          (!nrow(h) && !nrow(x[stability_flag=="ALL_96"])) || fsetequal(x[stability_flag=="ALL_96"],h))
select <- function(items) {
    rows <- s[match(items,set)]
    if (anyNA(rows)) stop("第 50 步汇总不完整。")
    rows
}
a <- select(c("all","assayed","supported","expanded","priority","motif_supported","robust","limited"))
b <- select(c("assayed","no_assay","out_of_scope","no_overlap","interval_only",
              "summit_one","summit_multi","cold_overlap"))
grades <- c("P1","P2","P3","P4")
counts <- rbindlist(lapply(grades,function(g) {
    y <- x[grade==g]
    data.table(grade=g,edges=nrow(y),TFs=uniqueN(y$TF),targets=uniqueN(y$target))
}))
distances <- rbindlist(lapply(c(grades,"ALL"),function(g) {
    v <- if (g=="ALL") x[!is.na(grade),max_bp] else x[grade==g,max_bp]
    # 区间右端包含。max_bp 是同一完整位点到两个峰顶的较远距离，保留半个碱基。
    n <- tabulate(cut(v,c(-Inf,10,25,50,100,200,Inf),labels=FALSE),nbins=6)
    data.table(grade=g,edges=length(v),le10=n[1],bp10_25=n[2],bp25_50=n[3],bp50_100=n[4],
               bp100_200=n[5],gt200=n[6],no_shared=sum(is.na(v)))
}))
stopifnot(sum(counts$edges)==a[set=="supported",edges], counts[grade=="P1",edges]==a[set=="priority",edges])

# D 展示原置换分布的分位数。F 保留 96 个组合，着色分母为纳入数。
d <- input("enrichment","permute/by_tf.tsv")[endpoint=="P1",
     .(TF,matched,observed,background_expected,null_low,null_high,fold_background,q_BH)]
setorder(d,TF)
f <- input("robustness","grid/grid.tsv")[,.(rule,pair_mode,scope,p_limit,radius_bp,eligible,evaluable,hits)]
stopifnot(nrow(f)==96L,setequal(f$p_limit,c("1e-3","1e-4","1e-5")),!anyDuplicated(f,by=names(f)[1:5]),all(f$hits<=f$evaluable & f$evaluable<=f$eligible),
          f[rule=="max" & pair_mode=="any" & scope=="all" & p_limit=="1e-4" & radius_bp==50,hits]
          ==a[set=="motif_supported",edges])

# G 分别取匹配背景和固定峰对的倍数。H 每行是一条真实关系，保留基因及代表位点。
bg <- input("robustness","influence/background.tsv")[rule=="max" & scope=="all",
      .(scenario,excluded,background_fold=fold)]
pos <- input("robustness","influence/position.tsv")[rule=="max" & scope=="all" &
       pair_mode=="fixed" & p_limit=="1e-4" & radius_bp==50,.(scenario,excluded,position_fold=fold)]
g <- merge(bg,pos,by=c("scenario","excluded"),sort=FALSE)
g <- g[order(match(scenario,c("full","leave_one","leave_top2")),excluded)]
stopifnot(nrow(g)==nrow(bg),nrow(g)==nrow(pos),!anyDuplicated(g$excluded),
          setequal(d$TF,g[scenario=="leave_one",excluded]))
h <- h[,.(TF,target,motif_id,chrom,site_start0,site_end0,max_bp,tf_pos_p1_pass)]
setorder(h,TF,target)
stopifnot(all(h[,uniqueN(tf_pos_p1_pass),by=TF]$V1==1L))
network <- h[,.(edges=.N,pass=tf_pos_p1_pass[1]),by=TF][order(-edges,TF)]

tables <- list(A_selection=a,B_coverage=b,C_grades=counts,D_enrichment=d,
               E_distance=distances,F_sensitivity=f,G_exclusion=g,H_network=h)
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("无法新建 ",out)
dir.create(file.path(out,"data"))
dir.create(file.path(out,"figures"))
for (name in names(tables)) {
    fwrite(tables[[name]],file.path(out,"data",paste0(name,".tsv")),sep="\t",quote=FALSE,na="NA")
}
# 图 H 每条辐线代表一个靶基因，按 TF 分组。完整基因名按同一顺序保留在 H_network.tsv。
tables$H_network <- network
draw_validation(tables,out)
cat("DONE  51A  figures",length(tables),"edges",nrow(x),"robust",nrow(h),"\n",file.path(out,"validation.pdf"),"\n")

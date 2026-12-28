# 第 51 步的绘图函数。本文件不读写输入，也不自动执行分析。
# 画布按 1000 × 700 排版。实际导出 10 × 7 英寸，单图与合订本共用同一绘制函数。
figure_label <- "RICE SCENIC     /     NIPPONBARE   MSU7"
cover_label <- "RICE SCENIC      /      NIPPONBARE   MSU7"
cover_subtitle <- "Promoter binding, motif position and stability in rice"
cover_note <- "These comparisons support in vitro binding. They do not establish in vivo regulation or its direction."
ink <- "#142E40"
muted <- "#4F6774"
teal <- "#007565"
navy <- "#265D8B"
rust <- "#B54F26"
pale <- "#EDF3F3"
line_col <- "#D6E1E3"
grade_col <- c(teal,navy,"#A96529","#79638F")
fmt <- function(n) format(n,big.mark=",",scientific=FALSE,trim=TRUE)
rate <- function(n,d) ifelse(d>0,n/d,NA_real_)
pct <- function(x) ifelse(is.na(x),"NA",sprintf("%.1f%%",100*x))
fold <- function(x) ifelse(is.na(x),"NA",sprintf("%.2fx",x))
txt <- function(x,y,s,size=16,col=ink,bold=FALSE,align=0) {
    face <- if (bold) 2 else 1
    # 不同机器的默认字体略有差别，长标题与图注须保留左右页边距。
    scale <- size*0.06
    if (length(s)==1 && align==0 && x<=49)
        scale <- scale * min(1,907/max(1,strwidth(s,cex=scale,font=face)))
    text(x,y,s,adj=c(align,0.5),col=col,font=face,cex=scale)
}
boxfill <- function(x,y,w,h,col) rect(x,y,x+w,y+h,col=col,border=NA)
rule <- function(x,y,x2,y2,col=line_col,lw=1) segments(x,y,x2,y2,col=col,lwd=lw,lend="butt")
dot <- function(x,y,r,col,border=NA,lw=1) {
    symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,fg=border,bg=col,lwd=lw,add=TRUE)
}
canvas <- function() {
    par(mar=rep(0,4),ps=12,family="sans",xaxs="i",yaxs="i")
    plot.new()
    plot.window(c(0,1000),c(700,0))
    boxfill(0,0,1000,700,"white")
}
heading <- function(id,title,subtitle) {
    canvas()
    txt(46,46,figure_label,13,teal,TRUE)
    txt(954,46,paste("FIGURE",id),14,muted,TRUE,1)
    txt(45,94,title,32,ink,TRUE)
    txt(47,133,subtitle,17,muted)
    rule(46,162,954,162)
}
note <- function(s) {
    rule(46,632,954,632)
    txt(46,663,s,14,muted)
}
# A. 条长为相对上一行保留的比例，绝对数量另列。
selection <- function(x) {
    heading("A","From network candidates to a stable subset",
            "Each row is a subset of the one above it. Bar lengths show retention at that step.")
    labs <- c("Non-self candidates","Comparable assay","Multi-sample support","P1 or P2","P1 only",
              "P1 within 50 bp","All 96 settings")
    y <- seq(232,562,by=55)
    v <- x$edges[1:7]
    p <- rate(v,c(v[1],v[1:6]))
    txt(81,191,"EVIDENCE",13,muted,TRUE)
    txt(c(384,489,616,953),191,c("EDGES","TFs","TARGETS","RETAINED"),13,muted,TRUE,1)
    rule(56,y[1],56,y[7],line_col,2)
    for (i in 1:7) {
        color <- if (i==7) teal else navy
        dot(56,y[i],5,if (i==7) teal else "white",color,2)
        txt(81,y[i],labs[i],17,if (i==7) teal else ink,i==7)
        txt(384,y[i],fmt(v[i]),19,color,TRUE,1)
        txt(c(489,616),y[i],fmt(c(x$TFs[i],x$targets[i])),16,ink,FALSE,1)
        boxfill(666,y[i]-6,197,12,pale)
        if (is.finite(p[i])) boxfill(666,y[i]-6,197*p[i],12,color)
        txt(953,y[i],if (i==1) "Base" else pct(p[i]),16,ink,i==7,1)
    }
    note(sprintf("P1 edges meeting 64 of 64 evaluable settings are listed separately (n = %s).",fmt(x$edges[8])))
}
# B. 上方是网络覆盖率，下方各项只以有可比实验的候选为分母。
coverage <- function(x) {
    n <- x$edges
    total <- sum(n[1:3])
    heading("B","Coverage of the DAP-seq experiments",
            "Only candidates with an assay for the same TF contribute to the five outcomes below.")
    txt(46,212,pct(n[1]/total),42,teal,TRUE)
    txt(265,206,paste(fmt(n[1]),"of",fmt(total),"candidate edges have a comparable assay"),20,ink,TRUE)
    txt(265,235,sprintf("%s without a matching assay     /     %s outside the assessed regions",fmt(n[2]),fmt(n[3])),15,muted)
    boxfill(46,265,908,17,"#DDE7EB")
    boxfill(46,265,908*n[1]/total,17,teal)
    if (n[3]>0) boxfill(954-908*n[3]/total,265,908*n[3]/total,17,rust)
    txt(46,329,"OUTCOME AMONG ASSAYED EDGES",13,muted,TRUE)
    txt(c(843,953),329,c("EDGES","SHARE"),13,muted,TRUE,1)
    ord <- c(7,6,5,8,4)
    labs <- c("Summit in multiple samples","Summit in one sample","Interval only","Cold-response interval","No overlap")
    cols <- c(teal,navy,"#618AAB",rust,"#788C99")
    for (i in 1:5) {
        y <- 372+(i-1)*52
        value <- n[ord[i]]
        txt(46,y,labs[i],17)
        boxfill(340,y-9,394,18,pale)
        if (n[1]>0) boxfill(340,y-9,394*value/n[1],18,cols[i])
        txt(843,y,fmt(value),18,ink,TRUE,1)
        txt(953,y,pct(rate(value,n[1])),17,muted,FALSE,1)
    }
    note("Cold-response intervals are pooled. A missing assay provides no evidence for or against binding.")
}
# C. 互斥等级。TF 和靶基因可能跨等级重复。
grades_plot <- function(x) {
    n <- sum(x$edges)
    heading("C","Strength of in vitro binding evidence",
            paste(fmt(n),"edges have a promoter summit and above-median signal in at least two samples."))
    desc <- c("Unique summits, both above maximum","Unique summits, median criterion only",
              "Overlapping peaks, unresolved pair","No overlapping cross-plate pair")
    txt(46,200,"GRADE   /   STRONGEST SUPPORT",13,muted,TRUE)
    txt(c(771,880,952),200,c("EDGES","SHARE","TFs"),13,muted,TRUE,1)
    for (i in 1:4) {
        y <- 259+(i-1)*97
        txt(46,y,x$grade[i],25,grade_col[i],TRUE)
        txt(113,y,desc[i],15)
        boxfill(469,y-11,230,22,pale)
        if (n>0) boxfill(469,y-11,230*x$edges[i]/n,22,grade_col[i])
        txt(771,y,fmt(x$edges[i]),20,ink,TRUE,1)
        txt(880,y,pct(rate(x$edges[i],n)),17,ink,FALSE,1)
        txt(952,y,x$TFs[i],17,ink,FALSE,1)
        if (i<4) rule(46,y+48,954,y+48)
    }
    note("Each edge appears once. P3 and P4 remain under review. DAP-seq grades and TF-motif grades are distinct.")
}
# D. 点为观察比例，线为组内置换零分布分位数。倍数使用另一分母，即仅背景期望。
enrichment <- function(x) {
    heading("D","P1 enrichment by transcription factor",
            "Observed P1 share and the middle 95% of permuted shares, using matched candidates only.")
    dot(52,193,5,teal)
    txt(69,193,"Observed",15)
    rule(190,193,232,193,"#8DA1AE",6)
    txt(245,193,"Permutation range",15)
    txt(952,193,"Fold = observed / background expectation",15,muted,FALSE,1)
    left <- 343
    width <- 372
    txt(46,241,"TF",13,muted,TRUE)
    txt(300,241,"P1 / MATCHED",13,muted,TRUE,1)
    txt(c(825,953),241,c("FOLD","BH q"),13,muted,TRUE,1)
    for (j in 0:4) {
        xx <- left+width*j/4
        txt(xx,241,paste0(j*25,"%"),13,muted,FALSE,0.5)
        rule(xx,260,xx,600)
    }
    for (i in seq_len(nrow(x))) {
        y <- 260+340*(i-0.5)/nrow(x)
        size <- min(16,260/nrow(x))
        r <- x[i]
        txt(46,y,r$TF,size)
        txt(300,y,sprintf("%d / %d",r$observed,r$matched),size,ink,FALSE,1)
        if (r$matched>0) {
            points <- left+width*c(r$null_low,r$null_high,r$observed)/r$matched
            rule(points[1],y,points[2],y,"#8DA1AE",6)
            rule(points[1:2],y-6,points[1:2],y+6,muted,1.5)
            dot(points[3],y,6,teal,"white",1)
        }
        txt(825,y,fold(r$fold_background),size,ink,TRUE,1)
        q <- r$q_BH
        txt(953,y,if (is.na(q)) "NA" else if (q<0.001) "<0.001" else sprintf("%.4f",q),size,ink,FALSE,1)
    }
    note("Ranges describe the permutation null. An expected background count of zero leaves the fold undefined.")
}
# E. 左侧展示互斥距离组的边数，右侧保留同一分母下各等级的近峰顶比例。
distance_plot <- function(x) {
    all <- x[grade=="ALL"]
    near <- x$le10+x$bp10_25+x$bp25_50
    heading("E","Distance from a shared motif to both summits",
            "For each edge, use the farther of the two distances to the same site. The cutoff includes 50 bp.")
    bar <- as.numeric(unlist(all[,3:9,with=FALSE]))
    labs <- c("0 to 10",">10 to 25",">25 to 50",">50 to 100",">100 to 200",">200","No shared site")
    txt(46,201,"DISTANCE (bp)",13,muted,TRUE)
    txt(510,201,"EDGES",13,muted,TRUE,1)
    for (i in 1:7) {
        y <- 250+(i-1)*54
        col <- if (i<=3) teal else if (i==7) rust else navy
        txt(46,y,labs[i],16)
        boxfill(211,y-10,232*bar[i]/max(1,bar),20,col)
        txt(510,y,fmt(bar[i]),17,col,TRUE,1)
    }
    rule(46,385,510,385,teal,1.4)
    rule(559,194,559,597)
    txt(608,201,"WITHIN 50 bp",13,muted,TRUE)
    txt(606,263,sprintf("%s / %s",fmt(near[5]),fmt(all$edges)),36,teal,TRUE)
    txt(608,306,"All grades, including missing sites",16,muted)
    for (i in 1:4) {
        y <- 374+59*(i-1)
        txt(608,y,x$grade[i],18,grade_col[i],TRUE)
        txt(823,y,paste(near[i],"/",x$edges[i]),17,ink,FALSE,1)
        txt(952,y,pct(rate(near[i],x$edges[i])),17,ink,TRUE,1)
    }
    note("Each bin includes its upper limit. Edges without a shared site remain in the denominator and have no distance.")
}
# F. 色阶对全部 96 个设置统一。数字是命中数，色深按纳入数归一。
sensitivity <- function(x) {
    heading("F","Sensitivity across 96 parameter settings",
            "Each cell gives the number of hits. Fill shows the share of eligible edges, including unscannable cases.")
    shades <- colorRampPalette(c("#F2F6F6","#C9E6DF","#79C1B3","#217E7A","#123950"))(101)
    for (i in 1:2) {
        y <- c(244,435)[i]
        rr <- c("max","median")[i]
        txt(46,y-44,c("Maximum","Median")[i],16,ink,TRUE)
        txt(46,y-18,"Site P",14,muted)
        limits <- c("1e-3","1e-4","1e-5")
        radii <- c(25,50,100,200)
        txt(46,y+c(18,55,92),limits,15,muted)
        for (j in 1:4) {
            start <- 139+207*(j-1)
            sc <- if (j<3) "all" else "main"
            mode <- c("any","fixed","any","fixed")[j]
            z <- x[rule==rr & scope==sc & pair_mode==mode]
            txt(start+92,y-45,paste(if (sc=="all") "All" else "Chr1-12",mode,paste0("n=",z$eligible[1]),sep=" / "),14,ink,TRUE,0.5)
            txt(start+23+46*(0:3),y-17,radii,13,muted,FALSE,0.5)
            for (k in 1:12) {
                xx <- start+46*(match(z$radius_bp[k],radii)-1)
                yy <- y+37*(match(z$p_limit[k],limits)-1)
                p <- rate(z$hits[k],z$eligible[k])
                bg <- if (is.na(p)) pale else shades[1+round(100*p)]
                boxfill(xx,yy,44,35,bg)
                txt(xx+22,yy+17,if (is.na(p)) "NA" else z$hits[k],15,
                    if (isTRUE(round(100*p)>=73)) "white" else "#000609",TRUE,0.5)
            }
        }
    }
    txt(46,592,"Hit share",14,muted,TRUE)
    boxfill(169+(0:100)*2,584,2.1,14,shades)
    txt(c(156,386),591,c("0","100%"),13,muted)
    txt(953,592,"Columns show the summit radius in bp.",15,muted,FALSE,1)
    note("Maximum and median refer to same-plate controls. The same edges recur across settings.")
}
# G. 左右模型有不同分母。每列自带数轴，1 表示实际与期望相同。
exclusion <- function(x) {
    heading("G","Influence of individual TFs on enrichment",
            "Rows omit one TF at a time, then the two largest contributors to the original P1 near-summit list.")
    txt(46,198,"TF OMITTED",13,muted,TRUE)
    size <- min(15.5,270/nrow(x))
    y <- 246+322*(seq_len(nrow(x))-0.5)/nrow(x)
    for (i in seq_len(nrow(x))) {
        lab <- switch(x$scenario[i],full="None",leave_top2="Top two",x$excluded[i])
        txt(46,y[i],lab,size,ink,x$scenario[i]!="leave_one")
    }
    for (k in 1:2) {
        left <- c(264,630)[k]
        values <- x[[c("background_fold","position_fold")[k]]]
        limit <- max(2,ceiling(max(c(1,values),na.rm=TRUE)*1.08))
        col <- c(teal,navy)[k]
        txt(left,198,c("Matched background","Fixed pair within 50 bp")[k],17,col,TRUE)
        at <- function(z) left+243*z/limit
        for (j in unique(c(0,1,ceiling(limit/2),limit))) {
            rule(at(j),246,at(j),568,if (j==1) muted else line_col)
            txt(at(j),229,paste0(j,"x"),13,muted,FALSE,0.5)
        }
        for (i in which(!is.na(values))) {
            rule(at(1),y[i],at(values[i]),y[i],col,1.8)
            dot(at(values[i]),y[i],5,if (x$scenario[i]=="leave_one") "white" else col,col,2)
        }
        txt(left+322,y,fold(values),size,col,TRUE,1)
    }
    pair <- x[scenario=="leave_top2",excluded]
    if (length(pair)) txt(46,599,paste("Top two omitted together",gsub(","," and ",pair),sep="   /   "),15,muted)
    note("Both axes show observed / expected. The original matched groups and threshold settings stay fixed.")
}
# H. 每个 TF 画一个星形子图。先画连线，再画两端，靶基因按编号从十二点顺时针排列。
network_plot <- function(x) {
    heading("H","TFs and their stable candidate targets",
            sprintf("%s edges across %s TFs passed every setting. Each spoke connects a TF to one candidate target.",
                    fmt(sum(x$edges)),fmt(nrow(x))))
    if (!nrow(x)) {
        txt(500,385,"No edges met all 96 settings.",21,muted,FALSE,0.5)
    } else {
        cols <- if (nrow(x)<=3) nrow(x) else max(3,ceiling(sqrt(2*nrow(x))))
        rows <- ceiling(nrow(x)/cols)
        # 首行少一格时留给较大的子图，让每行均匀填满。
        lens <- rep(nrow(x)%/%rows,rows)
        if (nrow(x)%%rows) lens[seq(rows-nrow(x)%%rows+1,rows)] <- lens[seq(rows-nrow(x)%%rows+1,rows)]+1
        ht <- 435/rows
        for (i in seq_len(nrow(x))) {
            row <- which(cumsum(lens)>=i)[1]
            index <- i-sum(lens[seq_len(row-1)])
            w <- 908/lens[row]
            cx <- 46+(index-0.5)*w
            cy <- 177+(row-0.5)*ht-16
            n <- x$edges[i]
            r <- min(w*0.42,ht*0.36)*(0.58+0.42*sqrt(n/max(x$edges)))
            col <- if (is.na(x$pass[i])) muted else if (x$pass[i]==1) teal else rust
            theta <- 2*pi*(seq_len(n)-1)/n
            xx <- cx+r*sin(theta)
            yy <- cy-r*cos(theta)
            rule(cx,cy,xx,yy,col,0.8)
            dot(xx,yy,min(3.2,2.55*r/n),col)
            dot(cx,cy,min(19,r*0.42),col)
            txt(cx,cy,n,min(16,r*0.42),"white",TRUE,0.5)
            txt(cx,cy+ht*0.45,x$TF[i],min(16,w/10.5),ink,TRUE,0.5)
            state <- if (is.na(x$pass[i])) "Unassessed" else if (x$pass[i]==1) "BH q ≤ 0.05" else "BH q > 0.05"
            txt(cx,cy+ht*0.45+19,state,min(13,ht*0.09),col,FALSE,0.5)
        }
    }
    note("Hub numbers count targets. The adjusted q refers to the P1 summit-position test for each TF.")
}
# 封面仅汇总本批统计。右侧一个点表示一条稳健关系，按 TF 总贡献从高到低排列。
overview <- function(z) {
    a <- z$A_selection
    g <- z$G_exclusion
    h <- z$H_network
    canvas()
    boxfill(0,0,1000,700,"#F4F7F5")
    txt(48,56,cover_label,14,teal,TRUE)
    txt(952,56,"VALIDATION     45 - 51",14,muted,TRUE,1)
    txt(46,123,"Evidence for candidate regulatory edges",39,ink,TRUE)
    txt(48,170,cover_subtitle,22,muted)
    rule(48,207,952,207)
    txt(46,300,fmt(a$edges[7]),105,teal,TRUE)
    txt(49,386,"edges passed all 96 settings",24,ink,TRUE)
    txt(49,432,sprintf("From %s P1 edges with a shared motif",fmt(a$edges[6])),18,muted)
    txt(49,461,"within 50 bp of both DAP-seq summits.",18,muted)
    if (nrow(h)) {
        n <- sum(h$edges)
        nx <- ceiling(sqrt(n*1.47))
        step <- min(21,382/nx,222/ceiling(n/nx))
        ids <- rep(seq_len(nrow(h)),h$edges)
        cols <- ifelse(is.na(h$pass),muted,ifelse(h$pass==1,teal,rust))
        dot(568+step*((seq_len(n)-1)%%nx),248+step*((seq_len(n)-1)%/%nx),0.346*step,cols[ids])
        txt(568,488,"Edges by the TF-level P1 position test",15,muted)
        txt(568,514,paste(sum(h$edges[h$pass==1],na.rm=TRUE),"at q ≤ 0.05"),14,teal,TRUE)
        txt(714,514,paste(sum(h$edges[h$pass==0],na.rm=TRUE),"at q > 0.05"),14,rust,TRUE)
        if (anyNA(h$pass)) txt(954,514,paste(sum(h$edges[is.na(h$pass)]),"untested"),14,muted,FALSE,1)
    }
    rule(48,536,952,536)
    txt(c(48,370,673),573,c("ASSAY COVERAGE","P1 VS BACKGROUND","P1 VS POSITION MODEL"),13,muted,TRUE)
    txt(c(48,370,673),615,c(paste(fmt(a$edges[2]),"/",fmt(a$edges[1])),
        fold(g[scenario=="full",background_fold]),fold(g[scenario=="full",position_fold])),27,ink,TRUE)
    txt(48,669,cover_note,15,muted)
}
# 合订本与各个矢量、位图单图共用绘图函数，避免不同格式采用不同的数据。
draw_validation <- function(tables,out) {
    draw <- list(selection,coverage,grades_plot,enrichment,distance_plot,sensitivity,exclusion,network_plot)
    cairo_pdf(file.path(out,"validation.pdf"),width=10,height=7,onefile=TRUE)
    overview(tables)
    for (i in seq_along(draw)) draw[[i]](tables[[i]])
    dev.off()
    for (i in seq_along(draw)) {
        path <- file.path(out,"figures",names(tables)[i])
        for (type in c("pdf","svg","png")) {
            name <- paste0(path,".",type)
            switch(type,pdf=cairo_pdf(name,width=10,height=7),svg=svg(name,width=10,height=7),
                   png=png(name,width=10,height=7,units="in",res=300,type="cairo"))
            draw[[i]](tables[[i]])
            dev.off()
        }
    }
}

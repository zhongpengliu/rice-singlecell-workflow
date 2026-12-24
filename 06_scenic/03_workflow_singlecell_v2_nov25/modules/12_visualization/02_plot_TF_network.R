# 功能：展示 ctx 筛选后的一个 regulon 的 TF—靶基因网络。
# 输入：config.yaml 指定的 regulon 汇总表和 TF–target 长表。
# 输出：网络 PDF/PNG、完整边表、GraphML；不会重跑或过滤 ctx。
# 图中所有边等宽，只表示集合成员关系，不表示调控强度或因果验证。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

library(yaml)
library(igraph)

config.file <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(config.file)
OUT <- cfg$outputs$network
if (file.exists(OUT)) stop("输出目录已存在，请为新一轮作图指定新目录：", OUT)
summary <- read.delim(cfg$inputs$summary, check.names = FALSE)
pairs <- read.delim(cfg$inputs$pairs, check.names = FALSE)
stopifnot(all(c("regulon", "TF", "n_members") %in% names(summary)),
          all(c("regulon", "TF", "target_gene") %in% names(pairs)), nrow(summary) > 0)

chosen <- cfg$parameters$network_regulon
if (is.null(chosen)) {
  # 自动选择仅用于给出一张可查看的结构图，不宣称这是最重要的调控因子。
  chosen <- summary$regulon[order(-summary$n_members, summary$regulon)][1]
}
info <- summary[summary$regulon == chosen, , drop = FALSE]
if (nrow(info) != 1) stop("请填写 summary 表中的完整 regulon 名称：", chosen)
edges <- unique(pairs[pairs$regulon == chosen, c("TF", "target_gene"), drop = FALSE])
stopifnot(nrow(edges) > 0, all(edges$TF == info$TF))

# 集合中若包含 TF 自身，保留在输出成员表中，但不将它画成自动调控证据。
draw.edges <- edges[edges$TF != edges$target_gene, , drop = FALSE]
if (!nrow(draw.edges)) stop("这个 regulon 没有可绘制的非自身靶基因。")
tf <- info$TF
targets <- sort(unique(draw.edges$target_gene))
graph <- graph_from_data_frame(draw.edges, directed = TRUE,
                              vertices = data.frame(name = c(tf, targets)))
theta <- seq(0, 2 * pi, length.out = length(targets) + 1)[-1]
layout <- rbind(c(0, 0), cbind(cos(theta), sin(theta)))
labels <- V(graph)$name
if (length(targets) > cfg$parameters$network_label_limit) {
  labels[-1] <- NA
}
dir.create(OUT, recursive = TRUE)
write.table(data.frame(regulon = chosen, edges), file.path(OUT, "selected_regulon_members.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(draw.edges, file.path(OUT, "plotted_TF_target_edges.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write_graph(graph, file.path(OUT, "TF_target_network.graphml"), format = "graphml")

for (extension in c("pdf", "png")) {
  file <- file.path(OUT, paste0("TF_target_network.", extension))
  if (extension == "pdf") pdf(file, width = 10, height = 10)
  else png(file, width = 3000, height = 3000, res = 300)
  par(mar = c(4, 2, 4, 2))
  plot(graph, layout = layout, vertex.label = labels,
       vertex.color = c("#D95F02", rep("#67A9CF", length(targets))),
       vertex.frame.color = NA, vertex.size = c(12, rep(3, length(targets))),
       vertex.label.cex = ifelse(seq_len(vcount(graph)) == 1, 0.95, 0.55),
       vertex.label.color = "#202020", vertex.label.dist = 0.6,
       edge.color = "#70809055", edge.width = 0.65, edge.arrow.size = 0.15,
       main = paste0(chosen, " | ", length(targets), " plotted targets"))
  mtext("Orange: TF | Blue: target genes | Membership only; edge width does not show strength.",
        side = 1, line = 1.6, cex = 0.7)
  if (length(targets) > cfg$parameters$network_label_limit) {
    mtext("Target labels hidden for readability; all targets retained in TSV and GraphML.",
          side = 1, line = 2.6, cex = 0.7)
  }
  dev.off()
}
cat("展示 regulon：", chosen, "\n完成：", OUT,
    "\n查看网络图、完整成员表；GraphML 可在 Cytoscape 中打开。\n")

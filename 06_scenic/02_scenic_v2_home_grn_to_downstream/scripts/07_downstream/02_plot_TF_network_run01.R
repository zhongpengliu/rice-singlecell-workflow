# 功能：展示 ctx 筛选后的一个 regulon 的 TF—靶基因网络（忠实移植 v1 02_plot_TF_network.R）。
# 输入：config 指定的 regulon 汇总表和 TF–target 长表。
# 输出：网络 PDF/PNG、完整边表、GraphML；不会重跑或过滤 ctx。
# 图中所有边等宽，只表示集合成员关系，不表示调控强度或因果验证。
# 默认 network_regulon 为 null：按 n_targets 降序、名称升序取第一个。不要写死示例 TF。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

library(yaml)
library(igraph)

cfg <- read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$network
if (file.exists(OUT)) stop("输出目录已存在，请为新一轮作图指定新目录：", OUT)
TMP <- paste0(OUT, ".tmp")
if (file.exists(TMP)) {
  message("removing leftover tmp dir: ", TMP)
  unlink(TMP, recursive = TRUE)
}

if (!file.exists(cfg$inputs$summary) || file.info(cfg$inputs$summary)$size == 0) {
  stop("07-2 汇总表不存在或为空：", cfg$inputs$summary)
}
if (!file.exists(cfg$inputs$pairs) || file.info(cfg$inputs$pairs)$size == 0) {
  stop("07-2 TF–target 长表不存在或为空：", cfg$inputs$pairs)
}
summary <- read.delim(cfg$inputs$summary, check.names = FALSE)
pairs <- read.delim(cfg$inputs$pairs, check.names = FALSE)
stopifnot(all(c("regulon", "TF", "n_targets") %in% names(summary)),
          all(c("regulon", "TF", "target_gene") %in% names(pairs)), nrow(summary) > 0)

chosen <- cfg$parameters$network_regulon
if (is.null(chosen)) {
  # 自动选择仅用于给出一张可查看的结构图，不宣称这是最重要的调控因子。
  chosen <- summary$regulon[order(-summary$n_targets, summary$regulon)][1]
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

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
dir.create(TMP, recursive = TRUE)
write.table(data.frame(regulon = chosen, edges), file.path(TMP, "selected_regulon_members.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(draw.edges, file.path(TMP, "plotted_TF_target_edges.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write_graph(graph, file.path(TMP, "TF_target_network.graphml"), format = "graphml")

for (extension in c("pdf", "png")) {
  file <- file.path(TMP, paste0("TF_target_network.", extension))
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

run_info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  network_regulon_config = if (is.null(cfg$parameters$network_regulon)) "null" else cfg$parameters$network_regulon,
  chosen_regulon = chosen,
  n_targets_in_summary = info$n_targets,
  n_member_rows = nrow(edges),
  n_plotted_targets = length(targets),
  network_label_limit = cfg$parameters$network_label_limit,
  host = Sys.info()[["nodename"]],
  summary = cfg$inputs$summary,
  summary_md5 = unname(tools::md5sum(cfg$inputs$summary)),
  pairs = cfg$inputs$pairs,
  pairs_md5 = unname(tools::md5sum(cfg$inputs$pairs)),
  stringsAsFactors = FALSE
)
write.table(run_info, file.path(TMP, "run_info.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

if (file.exists(OUT)) stop("输出目录在写入过程中已出现，拒绝覆盖：", OUT)
ok <- file.rename(TMP, OUT)
if (!isTRUE(ok)) stop("无法将临时目录改名为正式输出：", TMP, " -> ", OUT)
cat("展示 regulon：", chosen, "\n完成：", OUT,
    "\n查看网络图、完整成员表；GraphML 可在 Cytoscape 中打开。\n")

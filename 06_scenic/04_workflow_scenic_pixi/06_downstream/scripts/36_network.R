# 第 36 步。从完整调控子表绘制一个有向网络。可选参数为 TF 基因号。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (!length(args) %in% 2:3) stop("用法：36_network.R 第34步目录 输出目录 [TF]")
out <- args[2]
require_new(out)
info <- read_labels(file.path(args[1], "regulons.tsv"))
edges <- read_labels(file.path(args[1], "members.tsv"))
tf <- if (length(args) == 3) args[3] else info$TF[order(-as.integer(info$n_members), info$TF)[1]]
selected <- edges[edges$TF == tf, , drop = FALSE]
if (!nrow(selected) || nrow(selected) != as.integer(info$n_members[match(tf, info$TF)]) ||
    anyDuplicated(selected$target)) stop("TF 不存在或成员表和汇总表不符。")
# TF 本身可以是集合成员。画图时忽略自身项，避免把它解释为自调控。
links <- selected[selected$target != tf, c("TF", "target")]
n <- nrow(links)
if (!n) stop("没有可绘制的非自身成员。")
graph <- igraph::graph_from_data_frame(links, directed = TRUE)
theta <- 2 * pi * seq_len(n) / n
nodes <- data.frame(id = sort(links$target), x = cos(theta), y = sin(theta))
p <- ggplot(nodes, aes(x, y)) +
  geom_segment(aes(xend = x * 0.975, yend = y * 0.975), x = 0, y = 0,
               linewidth = 0.27, colour = "#81AAB3", arrow = grid::arrow(length = grid::unit(1, "mm"))) +
  geom_point(size = if (n > 100) 0.9 else 2.2, colour = "#126F78") +
  annotate("label", x = 0, y = 0, label = tf, fill = "#19384E", colour = "white", fontface = "bold") +
  coord_fixed(xlim = c(-1.48, 1.48), ylim = c(-1.24, 1.24), expand = FALSE) +
  labs(title = paste("Candidate targets of", tf),
       subtitle = sprintf("%d non-self members  |  Equal-width links indicate membership only", n),
       caption = "The full member list and directed graph are available in TSV and GraphML.") +
  paper() + theme(panel.grid.major = element_blank(), axis.text = element_blank(), axis.title = element_blank())
if (n <= 50)
  p <- p + geom_text(aes(x = x * 1.16, y = y * 1.16, label = id,
                         angle = ifelse(x < 0, theta * 180 / pi + 180, theta * 180 / pi)), size = 2.7)

save_result(out, function(d) {
  write_tsv(selected, file.path(d, "selected_members.tsv"))
  write_tsv(links, file.path(d, "edges.tsv"))
  igraph::write_graph(graph, file.path(d, "network.graphml"), format = "graphml")
  save_panel(p, d, "network", 10, 9)
  # 大集合另外标出权重最高的 20 条边。原图、GraphML 和成员表仍保留整个集合。
  if (n > 50) {
    top <- selected[selected$target != tf, ]
    top$weight <- as.numeric(top$weight)
    top <- top[order(-top$weight, top$target)[1:20], ]
    top$y <- 20:1
    detail <- ggplot(top) +
      geom_segment(aes(xend = 0.94, yend = y), x = 0, y = 10.5, colour = "#81AAB3",
                   arrow = grid::arrow(type = "closed", length = grid::unit(1.8, "mm"))) +
      annotate("label", x = 0, y = 10.5, label = tf, fill = "#19384E", colour = "white", fontface = "bold") +
      geom_point(aes(y = y), x = 0.97, colour = "#126F78", size = 1.8) +
      geom_text(aes(y = y, label = target), x = 1.03, hjust = 0, size = 3.4, colour = "#18354B") +
      geom_segment(aes(xend = 1.68 + 0.71 * weight / max(weight), y = y, yend = y),
                   x = 1.68, linewidth = 2.3, colour = "#126F78") +
      geom_text(aes(y = y, label = sprintf("%.3g", weight)), x = 2.70, hjust = 1, size = 3.4) +
      coord_cartesian(xlim = c(-0.22, 2.70), ylim = c(0.5, 20.5), expand = FALSE) +
      labs(title = paste("Highest-weight targets of", tf),
           subtitle = sprintf("20 of %d non-self members  |  Bars show GRNBoost2 importance", n),
           caption = "The complete network is in network.graphml. Candidate edges require independent validation.") +
      paper() + theme(panel.grid.major = element_blank(), axis.text = element_blank(), axis.title = element_blank())
    save_panel(detail, d, "network_top", 10.5, 8.5)
  }
})

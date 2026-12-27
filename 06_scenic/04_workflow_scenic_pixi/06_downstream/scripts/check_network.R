# 第 36 步。由完整成员表独立计数，读回 GraphML 核对端点和方向。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (!length(args) %in% 2:3) stop("用法：check_network.R 第34步目录 输出目录 [TF]")
out <- args[2]
all_edges <- read_labels(file.path(args[1], "members.tsv"))
counts <- table(all_edges$TF)
tf <- if (length(args) == 3) args[3] else sort(names(counts)[counts == max(counts)])[1]
wanted <- all_edges[all_edges$TF == tf, , drop = FALSE]
selected <- read_labels(file.path(out, "selected_members.tsv"))
rownames(wanted) <- NULL
stopifnot(identical(wanted, selected))
target <- sort(setdiff(wanted$target, tf))
e <- read_labels(file.path(out, "edges.tsv"))
graph <- igraph::read_graph(file.path(out, "network.graphml"), format = "graphml")
ends <- igraph::as_edgelist(graph, names = TRUE)
stopifnot(igraph::is_directed(graph), igraph::is_simple(graph), nrow(ends) > 0,
          igraph::vcount(graph) == length(target) + 1, all(ends[, 1] == tf),
          all(e$TF == tf), identical(sort(e$target), target), identical(sort(unname(ends[, 2])), target))
check_plots(out, "network")
if (length(target) > 50) check_plots(out, "network_top")
cat("PASS  36  TF", tf, " displayed", length(target), "\n")

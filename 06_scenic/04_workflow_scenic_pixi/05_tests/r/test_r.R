# 从项目根目录运行，唯一参数为新测试目录。只使用模拟矩阵和包内示例。
out <- commandArgs(trailingOnly = TRUE)[[1]]
lib <- normalizePath(".pixi/envs/r/lib/R/library", mustWork = TRUE)
extra <- normalizePath("tools/r/library", mustWork = TRUE)
stopifnot(normalizePath(R.home("library")) == lib, setequal(.libPaths(), c(extra, lib)))

# 核对包来源。SCopeLoomR 来自项目附加库，其余包来自 Pixi。
packages <- c("Seurat", "SeuratObject", "Matrix", "arrow", "hdf5r", "data.table",
              "jsonlite", "yaml", "ggplot2", "ggrepel", "pheatmap", "patchwork",
              "igraph", "uwot", "lme4", "philentropy", "rjson", "base64enc",
              "plyr", "rlist", "SingleCellExperiment", "SCopeLoomR")
cat(R.version.string, "\n")
for (pkg in packages) {
  expected <- if (pkg == "SCopeLoomR") extra else lib
  stopifnot(dirname(find.package(pkg)) == expected)
  if (!requireNamespace(pkg, quietly = TRUE)) stop("无法加载 R 包：", pkg)
  cat(pkg, as.character(packageVersion(pkg)), "\n")
}
stopifnot(packageVersion("SCopeLoomR") == "0.13.0",
          identical(dim(SCopeLoomR::sce), c(50L, 100L)))
if (!dir.create(out, recursive = TRUE)) stop("不能创建新目录：", out)

# Seurat v5 的 counts 层应与原始稀疏矩阵完全一致，标准化和 PCA 不应改变它。
set.seed(42)
counts <- matrix(rpois(120 * 48, lambda = 1.5), nrow = 120,
                 dimnames = list(sprintf("gene%03d", 1:120), sprintf("cell%02d", 1:48)))
obj <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(counts, sparse = TRUE))
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj <- Seurat::FindVariableFeatures(obj, nfeatures = 40, verbose = FALSE)
obj <- Seurat::ScaleData(obj, verbose = FALSE)
obj <- Seurat::RunPCA(obj, npcs = 5, seed.use = 42, verbose = FALSE)
saveRDS(obj, file.path(out, "toy.rds"))
obj <- readRDS(file.path(out, "toy.rds"))
rna <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
pc <- SeuratObject::Embeddings(obj, "pca")
stopifnot(inherits(obj[["RNA"]], "Assay5"), identical(dimnames(rna), dimnames(counts)),
          all(as.matrix(rna) == counts), identical(rownames(pc), colnames(counts)),
          ncol(pc) == 5, all(is.finite(pc)))

# 同一份原始计数写入两种格式。Feather 每行一个细胞，Loom 每列一个细胞。
tab <- data.frame(CellID = colnames(rna), t(as.matrix(rna)), row.names = NULL, check.names = FALSE)
feather <- file.path(out, "counts.feather")
arrow::write_feather(tab, feather, version = 2)
loaded <- as.data.frame(arrow::read_feather(feather))
stopifnot(identical(loaded, tab))
path <- file.path(out, "counts.loom")
loom <- SCopeLoomR::build_loom(file.name = path, dgem = as.matrix(rna), default.embedding = NULL)
loom$close()
h5 <- hdf5r::H5File$new(path, mode = "r")
restored <- SCopeLoomR::get_dgem(h5)
h5$close_all()
stopifnot(identical(dimnames(restored), dimnames(counts)), all(restored == counts))

# 小型统计和无桌面绘图测试，所有数值均来自模拟数据。
um <- uwot::umap(pc, n_neighbors = 5, n_threads = 1, n_epochs = 20, verbose = FALSE)
dat <- data.frame(group = factor(rep(1:8, each = 6)), y = rep(1:8, each = 6) + rnorm(48))
fit <- lme4::lmer(y ~ 1 + (1 | group), data = dat)
js <- philentropy::JSD(rbind(c(1, 0), c(0, 1)), unit = "log2", est.prob = "empirical")
net <- igraph::graph_from_edgelist(cbind(c("A", "A"), c("B", "C")), directed = TRUE)
stopifnot(identical(dim(um), c(48L, 2L)), all(is.finite(um)),
          all(is.finite(as.data.frame(lme4::VarCorr(fit))$vcov)),
          abs(js - 1) < 1e-6, igraph::ecount(net) == 2)
chart <- ggplot2::ggplot(as.data.frame(pc), ggplot2::aes(PC_1, PC_2)) +
  ggplot2::geom_point(colour = "#176B61", size = 2) +
  ggplot2::labs(title = "PCA of 48 simulated cells", x = "PC 1", y = "PC 2") +
  ggplot2::theme_classic()
png <- file.path(out, "pca.png")
grDevices::png(png, width = 800, height = 550, type = "cairo", res = 120)
print(chart)
invisible(grDevices::dev.off())
stopifnot(file.size(png) > 0)
cat("PASS  R 环境测试通过，120 个基因 × 48 个细胞，5 个主成分。结果目录：", out, "\n", sep = "")

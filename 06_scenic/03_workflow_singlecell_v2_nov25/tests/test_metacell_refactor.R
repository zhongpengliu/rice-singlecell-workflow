# 06结构重构前后行为差分：只使用小矩阵/小文件和明确的Seurat/PCA/loom mock。
# 参数：当前代码根、旧入口、旧核心、证据目录。绝不读取真实RDS或调用Seurat计算。
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1])
old_entry <- normalizePath(args[2])
old_core <- normalizePath(args[3])
evidence <- args[4]
dir.create(evidence, recursive = TRUE, showWarnings = FALSE)
stopifnot(requireNamespace("Matrix", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))

# 本轮依案例调整局部命名和代码位置，不再声称8个AST块或整个入口不变。
# 旧辅助文件可作为第5参数传入，确保比较的是上轮真实55行入口，而非混用新辅助函数。
old_helpers <- if (length(args) >= 5L) normalizePath(args[5]) else NULL
extraction <- list()

`[[.scenic_test_object` <- function(x, i, ...) {
  if (missing(i)) return(x$metadata)
  if (identical(i, "RNA")) return(list(layers = x$layers))
  unclass(x)[[i]]
}
dim.scenic_test_object <- function(x) dim(x$counts)

make_fixture <- function(case, home) {
  dir.create(home, recursive = TRUE)
  genes <- sprintf("LOC-Os01g%05d", seq(10, 120, 10))
  n <- if (case == "small_training") 20L else 80L
  map <- list()
  objects <- list()
  for (organ in c("Root", "Leaf")) {
    cells <- paste0(organ, "_cell", seq_len(n))
    samples <- paste0(organ, "_lib", rep(1:2, each = n / 2))
    types <- rep(c("A", "B"), length.out = n)
    x <- matrix(rep(1:3, length.out = length(genes) * n), length(genes), n,
      dimnames = list(genes, cells))
    # 局部两重复表达可保留；单层表达不足时排除；rankings缺失基因亦排除。
    x[2, ] <- if (organ == "Root") 2 else 0
    x[3, ] <- 0
    if (organ == "Root") x[3, samples == "Root_lib1" & types == "A"] <- 7
    if (case == "zero_depth" && organ == "Root")
      x[, samples == "Root_lib1" & types == "A"] <- 0
    if (case == "noninteger" && organ == "Root") x[1, 1] <- 1.5
    if (organ == "Leaf") x <- x[nrow(x):1, , drop = FALSE]
    if (case == "gene_mismatch" && organ == "Leaf") rownames(x)[1] <- "different_gene"
    object <- structure(list(counts = Matrix::Matrix(x, sparse = TRUE),
      metadata = data.frame(sample = samples, cell_type = types, row.names = cells),
      layers = if (case == "bad_layer" && organ == "Root") "counts.1" else "counts"),
      class = "scenic_test_object")
    objects[[organ]] <- object
    map[[organ]] <- data.frame(sample = paste0(organ, "_lib", 1:2), organ = organ,
      biological_replicate = paste0(organ, "_bio", 1:2),
      biological_independence_confirmed = if (case == "unconfirmed") "no" else "yes")
  }
  if (case == "missing_organ") objects$Leaf <- NULL
  mapping <- do.call(rbind, map)
  utils::write.table(mapping, file.path(home, "replicates.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  dir.create(file.path(home, "reference"))
  catalog <- if (case == "no_TF") "LOC-Os99g99999" else c(genes[1:3], "not_a_catalog_ID")
  writeLines(catalog, file.path(home, "reference/all_candidate_TF_list.txt"))
  p <- list(seed = 1, dims = if (case == "bad_dims") c(1, 999) else c(1, 2),
    target_cells = 30, min_cells = 10, min_gene_count = 1,
    min_detected_metacells = 5, min_local_metacells = 2,
    min_local_replicates = 2, min_tf_detected_metacells = 2)
  cfg <- list(project_root = home, parameters = list(metacells = p,
    organ_order = list("Root", "Leaf"), metadata_columns = list(sample = "sample", cell_type = "cell_type")),
    replicates = list(mapping = "replicates.tsv"), inputs = list(seurat_rds = "MOCK_RDS_NOT_READ",
      rankings = "MOCK_RANKINGS_NOT_READ", combined_reference = file.path(home, "reference")))
  list(cfg = cfg, objects = objects, genes = genes, ranking_genes = genes[-11])
}

run_entry <- function(entry, core, fixture, out, case) {
  e <- new.env(parent = globalenv())
  cfg <- fixture$cfg
  cfg$outputs <- list(metacells = out)
  calls <- list()
  record <- function(name, ...) calls[[length(calls) + 1L]] <<- list(name = name, args = list(...))
  e$library <- function(package, ...) invisible(NULL)
  e$commandArgs <- function(...) "MOCK_CONFIG_NOT_READ"
  e$read_workflow_config <- function(path) cfg
  e$source <- function(file, ...) {
    if (basename(file) == "config_utils.R") return(invisible(NULL))
    target <- switch(basename(file), makeMetaCells.R = core,
      metacell_workflow_helpers.R = if (identical(entry, old_entry) && !is.null(old_helpers)) old_helpers else file.path(root, "modules/06_metacells/metacell_workflow_helpers.R"),
      stop("Unexpected source: ", file))
    sys.source(target, envir = e)
  }
  e$readRDS <- function(file, ...) {
    record("readRDS_mock", file, rng_probe = sample.int(100, 1))
    fixture$objects
  }
  e$Layers <- function(x) x$layers
  e$`DefaultAssay<-` <- function(object, value) {
    record("DefaultAssay", value)
    object$default_assay <- value
    object
  }
  e$LayerData <- function(s, assay, layer) {
    record("LayerData", assay, layer)
    s$counts
  }
  e$NormalizeData <- function(s, assay, normalization.method, scale.factor, verbose) {
    record("NormalizeData", assay, normalization.method, scale.factor, verbose, rng_probe = runif(1))
    s
  }
  e$FindVariableFeatures <- function(s, assay, nfeatures, verbose) {
    record("FindVariableFeatures", assay, nfeatures, verbose)
    s$features <- rownames(s$counts)
    s
  }
  e$VariableFeatures <- function(s) s$features
  e$ScaleData <- function(s, assay, features, verbose) {
    record("ScaleData", assay, features, verbose)
    s
  }
  e$RunPCA <- function(s, assay, features, npcs, seed.use, verbose) {
    record("RunPCA_mock", assay, features, npcs, seed.use, verbose)
    set.seed(seed.use)
    s$embedding <- matrix(rnorm(ncol(s$counts) * npcs), ncol(s$counts), npcs,
      dimnames = list(colnames(s$counts), NULL))
    s
  }
  e$Embeddings <- function(s, reduction) {
    record("Embeddings", reduction)
    s$embedding
  }
  e$read.delim <- function(file, ...) {
    record("read.delim", basename(file))
    utils::read.delim(file, ...)
  }
  e$read_feather <- function(path) {
    record("read_feather_mock", path)
    x <- as.data.frame(matrix(numeric(), 0, length(fixture$ranking_genes)))
    names(x) <- fixture$ranking_genes
    x
  }
  e$readLines <- function(con, ...) {
    record("readLines", basename(con))
    base::readLines(con, ...)
  }
  e$saveRDS <- function(object, file, ...) {
    record("saveRDS", basename(file))
    base::saveRDS(object, file, ...)
  }
  e$write.table <- function(x, file, ...) {
    record("write.table", basename(file))
    utils::write.table(x, file, ...)
  }
  e$write.csv <- function(x, file, ...) {
    record("write.csv", basename(file))
    utils::write.csv(x, file, ...)
  }
  e$writeLines <- function(text, con, ...) {
    record("writeLines", basename(con))
    base::writeLines(text, con, ...)
  }
  e$build_loom <- function(file.name, dgem, default.embedding) {
    record("build_loom_mock", basename(file.name), dim(dgem), dimnames(dgem), default.embedding)
    base::saveRDS(dgem, file.name) # 测试payload，不是声称验证真实HDF5/loom。
    list(close = function() record("loom.close"))
  }
  if (case == "output_exists") dir.create(out, recursive = TRUE)
  error <- tryCatch({ sys.source(entry, envir = e); NULL }, error = function(x)
    list(message = conditionMessage(x), class = class(x)))
  list(error = error, calls = calls, rng = .Random.seed, files = list.files(out), out = out)
}

cases <- c("success", "small_training", "no_TF", "zero_depth", "bad_layer",
  "unconfirmed", "gene_mismatch", "missing_organ", "noninteger", "bad_dims", "output_exists")
expected_errors <- c(success = NA, small_training = "Insufficient training metacells",
  no_TF = "No expressed verified-catalog TF", zero_depth = "Zero-depth training group",
  bad_layer = "Single RNA counts layer required", unconfirmed = "Biological replicate not evidence-confirmed",
  gene_mismatch = "Gene sets differ", missing_organ = "Missing organ: Leaf",
  noninteger = "Raw integer counts required", bad_dims = "Insufficient RNA PCA dimension for configured dims",
  output_exists = "Output exists")
reports <- list()
for (case in cases) {
  home <- file.path(evidence, case)
  fixture <- make_fixture(case, file.path(home, "fixture"))
  old <- run_entry(old_entry, old_core, fixture, file.path(home, "old_output"), case)
  new <- run_entry(file.path(root, "modules/06_metacells/01_prepare_metacells.R"),
    file.path(root, "modules/06_metacells/makeMetaCells.R"), fixture, file.path(home, "new_output"), case)
  stopifnot(identical(old$error, new$error), identical(old$calls, new$calls),
    identical(old$rng, new$rng), identical(old$files, new$files))
  if (is.na(expected_errors[case])) stopifnot(is.null(new$error)) else
    stopifnot(identical(new$error$message, unname(expected_errors[case])))
  for (name in old$files) {
    a <- file.path(old$out, name)
    b <- file.path(new$out, name)
    if (grepl("\\.(rds|loom)$", name)) stopifnot(identical(base::readRDS(a), base::readRDS(b))) else
      stopifnot(identical(base::readLines(a), base::readLines(b)))
  }
  if (case == "success") {
    raw_all <- base::readRDS(file.path(new$out, "00_all_groups_raw_counts.rds"))
    raw_train <- base::readRDS(file.path(new$out, "00_training_raw_counts.rds"))
    comparison <- base::readRDS(file.path(new$out, "00_training_logCP10k_comparison_only.rds"))
    stopifnot(identical(rownames(raw_all), fixture$genes),
      fixture$genes[2] %in% rownames(raw_train), !fixture$genes[3] %in% rownames(raw_train),
      !fixture$genes[11] %in% rownames(raw_train),
      identical(base::readLines(file.path(new$out, "Rice_expressed_TFs.txt")), fixture$genes[1:2]),
      identical(base::readLines(file.path(new$out, "training_genes.txt")), rownames(raw_train)),
      identical(comparison, log1p(sweep(raw_train, 2, colSums(raw_all) / 10000, "/"))),
      identical(base::readRDS(file.path(new$out, "00-2.mc_mat_for_step1.loom")), raw_train))
  }
  if (case == "small_training") stopifnot(length(new$files) == 3)
  if (case == "zero_depth") stopifnot("00_training_raw_counts.rds" %in% new$files,
    !"00_training_logCP10k_comparison_only.rds" %in% new$files)
  reports[[case]] <- list(pass = TRUE, expected_error = expected_errors[case], output_files = new$files,
    identical_calls_and_write_order = TRUE, identical_rng = TRUE,
    identical_output_values = TRUE, equivalent_error_message_and_class = TRUE)
  cat("PASS REFACTOR", case, "FILES", length(new$files), "\n")
}
jsonlite::write_json(list(comparison_baseline_entry = old_entry, comparison_baseline_helpers = old_helpers, AST_equivalence_asserted = FALSE, cases = reports, compared_cases = length(cases),
  scope = "synthetic only; Seurat/PCA/arrow reading/loom interface mocked; actual grouping, filtering, TF and output values compared",
  unverified = c("real Seurat/PCA and RDS compatibility", "real loom/HDF5 writer", "biological replicate independence")),
  file.path(evidence, "behavior_comparison.json"), pretty = TRUE, auto_unbox = TRUE, na = "null")
cat("REFACTOR_BEHAVIOR_CASES", length(cases), "\n")

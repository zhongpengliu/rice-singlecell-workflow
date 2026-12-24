# 模块 14：读取统一 Python 单细胞 AUCell 的重复 × 细胞类型均值。
# 输出供 RStudio 阅读的合并表；不重读 RDS，也不独立跑 R AUCell。
args <- commandArgs(trailingOnly = TRUE)
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(args[1])

out <- cfg$outputs$rstudio
if (file.exists(out))
  stop("Output exists")
dir.create(out, recursive = TRUE)

rows <- list()
for (organ in unlist(cfg$parameters$organ_order)) {
  f <- file.path(
    cfg$outputs$cell_activity,
    organ,
    "replicate_cell_type_mean_AUC.tsv"
  )
  x <- read.delim(f, check.names = FALSE)
  x$organ <- organ
  rows[[organ]] <- x
}

x <- do.call(rbind, rows)
write.table(
  x,
  file.path(out, "replicate_cell_type_mean_AUC.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
writeLines(
  "Read unified Python cell-level scores. No independent R AUCell. Replicate means remain separate; no pseudo-replicated p-values.",
  file.path(out, "METHOD.txt")
)

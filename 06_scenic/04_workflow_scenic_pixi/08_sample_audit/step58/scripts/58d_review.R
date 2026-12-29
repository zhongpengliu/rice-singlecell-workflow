# 58D。汇总已单独复检的 58A–C。只读结果表，不拟合、不筛掉边界或恒定行。
source("06_downstream/scripts/io.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 58d_review.R 运行名")
root <- "08_sample_audit/step58"
out <- file.path(root, "review", run)
require_new(out)
p <- read.delim(file.path(root, "pairs", run, "regulons.tsv"))
b <- read.delim(file.path(root, "boundary", run, "boundary.tsv"))
stopifnot(nrow(p) == 140, !anyDuplicated(p$regulon), !anyDuplicated(b$regulon))
read_fit <- function(design, method) {
  f <- read.delim(file.path(root, "fits", design, run, "fits.tsv"), quote = "")
  z <- f[f$method == method, ]
  stopifnot(identical(z$regulon, p$regulon), all(z$design == design),
            all((z$status != "CONSTANT") == p$variable))
  z
}
old <- read_fit("labels", "default")
label <- read_fit("labels", "bobyqa")
initial <- read_fit("samples", "default")
main <- read_fit("samples", "bobyqa")
nested <- read_fit("nested", "bobyqa")
without <- read_fit("no_flag", "bobyqa")
stopifnot(setequal(b$regulon, main$regulon[main$status == "BOUNDARY"]),
          all(abs(b$delta_reml) < 1e-5), all(b$max_fraction_change < 1e-4))

# 两套默认拟合的每条警告都能追溯到同设计复拟和主结果。
warnings_for <- function(before, after) {
  i <- before$status == "WARNING"
  data.frame(regulon = before$regulon[i], design = before$design[i], max_grad = before$max_grad[i],
             default_unit = before$unit[i], refit_unit = after$unit[i], refit_status = after$status[i],
             refit_boundary = after$boundary[i], default_minus_refit_reml = before$reml[i] - after$reml[i],
             final_status = main$status[i], final_sample = main$unit[i], diagnostic = before$diagnostic[i])
}
issues <- rbind(warnings_for(old, label), warnings_for(initial, main))
tally <- function(f) {
  data.frame(design = f$design[1], method = f$method[1], n_mc = f$n_mc[1],
             type_term = f$type_term[1], unit_term = f$unit_term[1], units = f$units[1],
             regular = sum(f$status == "REGULAR"), boundary = sum(f$status == "BOUNDARY"),
             warning = sum(f$status == "WARNING"), constant = sum(f$status == "CONSTANT"))
}
counts <- do.call(rbind, lapply(list(old,label,initial,main,nested,without), tally))
result <- data.frame(regulon = p$regulon, status = main$status, boundary = main$boundary,
                     organ = main$organ, cell_type = main$cell_type, sample = main$unit, residual = main$residual,
                     old_status = old$status, old_boundary = old$boundary, labels_refit = label$status,
                     samples_default = initial$status, positive_mc = p$positive_mc,
                     positive_pairs = p$positive_pairs, spearman = p$spearman,
                     centered_spearman = p$centered_spearman, known_ge3_spearman = p$known_ge3_spearman)

# 比较样本项本身是否在边界。其他项也可能命中边界，不能用整体状态代替。
at_zero <- function(f) f$unit / f$residual < 1e-8
sensitivity <- data.frame(regulon = p$regulon, sample = main$unit, sample_zero = at_zero(main),
                          nested_sample = nested$unit, nested_zero = at_zero(nested),
                          nested_boundary = nested$boundary, no_flag_sample = without$unit,
                          no_flag_zero = at_zero(without), no_flag_boundary = without$boundary,
                          nested_change = nested$unit - main$unit, no_flag_change = without$unit - main$unit)
save_result(out, function(folder) {
  write_tsv(result, file.path(folder, "variance.tsv"))
  write_tsv(counts, file.path(folder, "counts.tsv"))
  write_tsv(issues, file.path(folder, "warnings.tsv"))
  write_tsv(sensitivity, file.path(folder, "sensitivity.tsv"))
})
print(counts)
cat("PASS 58D  review rows", nrow(result), "default warnings", nrow(issues), "\n")

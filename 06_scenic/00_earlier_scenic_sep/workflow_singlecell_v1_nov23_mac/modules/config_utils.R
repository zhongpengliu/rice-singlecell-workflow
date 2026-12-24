# R 和 Python 共用路径解析逻辑，避免换版本时读取不同的上游文件。
read_workflow_config <- function(path) {
  reader <- file.path(dirname(path), "modules", "config_utils.py")
  lines <- system2("python3", shQuote(c(reader, path, "--json")), stdout = TRUE)
  if (!is.null(attr(lines, "status"))) stop("无法读取配置：", path)
  jsonlite::fromJSON(paste(lines, collapse = "\n"), simplifyVector = FALSE)
}

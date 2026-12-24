# R 共用的配置桥接：由同一 Python 解析器生成路径及阶段产物定义。
# 输入配置路径，返回嵌套列表；此处不读表达矩阵、不运行任何分析。
read_workflow_config <- function(path) {
  root <- Sys.getenv("SCENIC_PROJECT_ROOT")
  if (!nzchar(root))
    stop("请通过 workflow.py 运行")
  reader <- file.path(root, "modules/config_utils.py")

  python <- Sys.getenv("SCENIC_PYTHON")
  if (!nzchar(python))
    stop("Missing SCENIC_PYTHON transaction interpreter")
  x <- system2(python, shQuote(c(reader, path, "--json")), stdout = TRUE)
  if (!is.null(attr(x, "status")))
    stop("配置解析失败")
  jsonlite::fromJSON(paste(x, collapse = "\n"), simplifyVector = FALSE)
}

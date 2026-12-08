# source_core.R - load een_core.R without modifying it.
# een_core.R calls library(genlasso) unconditionally; genlasso is not needed
# by the empirical scripts (Fused LASSO / Trend Filtering use ADMM there), so
# the call is made conditional in memory only. een_core.R itself is not
# modified and keeps its md5 (code_version).
source_core <- function(path = "een_core.R") {
  src <- readLines(path)
  src <- sub("library(genlasso)",
             "if (requireNamespace('genlasso', quietly = TRUE)) library(genlasso)",
             src, fixed = TRUE)
  eval(parse(text = src), envir = globalenv())
  invisible(TRUE)
}

# Compiles one or more .ilike files (compiled together) and prints OK, or the
# error with its file, line and column. Exits with status 1 on an error.
#   Rscript check_ilike.R model.ilike [other.ilike ...]
files = commandArgs(trailingOnly = TRUE)
if (length(files) == 0)
{
  cat("Usage: Rscript check_ilike.R model.ilike [other.ilike ...]\n")
  quit(status = 2)
}
if (!requireNamespace("ilike", quietly = TRUE))
{
  cat("ERROR: the ilike R package is not installed in this R.\n")
  quit(status = 1)
}
result = ilike::check_ilike_model(files)
cat(result, "\n")
quit(status = if (isTRUE(attr(result, "ok"))) 0 else 1)

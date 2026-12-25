# The data of a converted model (Stan, BUGS, PyMC) in a file beside it, for
# data too large to write as text (C3580). A function gives all the data of an
# ilike file, so the numbers become constants and the vectors and matrices are
# read together by one function in R.

# the sections of a converted file: values is a named list of numbers, vectors
# and matrices, and text writes a number as the converter does
data_file_sections <- function(values, data_file, overwrite, who, text)
{
  if ((length(data_file) != 1) || !is.character(data_file) || is.na(data_file) || !nzchar(data_file))
    stop(who, ": data_file is the name of a file to write the data to.")
  if (file.exists(data_file) && !overwrite)
    stop(who, ": ", data_file, " exists (use overwrite = TRUE to replace it).")
  large = vapply(values, function(x) length(x) > 1, logical(1))
  for (name in names(values)[large])
    if (any(!is.finite(values[[name]])))
      stop(who, ": the data ", name, " have missing or infinite values.")
  out = character(0)
  if (any(!large))
    out = c("constants {", paste0("  ", names(values)[!large], " = ", vapply(values[!large], function(x) text(as.numeric(x)), character(1))), "}")
  if (!any(large))
    return(out)
  arrays = lapply(values[large], function(x) if (is.matrix(x)) matrix(as.numeric(x), nrow(x), ncol(x)) else as.numeric(x))
  saveRDS(arrays, data_file)
  path = gsub("([\"\\\\])", "\\\\\\1", enc2utf8(normalizePath(data_file, winslash = "/")))
  c(out,
    "r {",
    "# the data, from the file that the converter wrote (if you move it, change its name here)",
    paste0("converted_data = function() readRDS(\"", path, "\")"),
    "}",
    "data {",
    paste0("  ", ifelse(vapply(arrays, is.matrix, logical(1)), "matrix ", "vector "), names(arrays)),
    "  data = r::converted_data()",
    "}")
}

# a number as the shortest text that reads back as the same number
converted_number <- function(v) vapply(v, function(u) { t = format(u, digits = 15); if (as.numeric(t) == u) t else sprintf("%.17g", u) }, character(1))

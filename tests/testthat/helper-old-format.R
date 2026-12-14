# (0.0.3.3) compile() refuses files in the old /***...***/ format. Some tests
# still write their algorithms (or whole recipes) in that format; they compile
# them with compile_old(), which does what compile() did for old files until
# 0.0.3.3 (L-8): the set is converted to the ilike language by
# convert_ilike_file() and the result compiled, or, where the converter
# refuses or warns, it is read by the old parser (a developer option). A model
# from extdata given with old-format files is taken from extdata/old_format,
# where the originals of the converted test models are kept. Files that are
# all in the language are compiled as they are. New tests should write their
# recipes in the language.
compile_old <- function(filenames, ...)
{
  texts = vapply(filenames, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
  if (all(vapply(texts, ilike:::is_ilike_language_text, logical(1))))
    return(ilike::compile(filenames, ...))
  extdata = normalizePath(system.file("extdata", package = "ilike"))
  originals = vapply(filenames, function(f) {
    old = file.path(extdata, "old_format", basename(f))
    if (normalizePath(dirname(f)) == extdata && file.exists(old)) old else f
  }, character(1))
  converted_file = file.path(tempfile("ilike_converted"), "recipe.ilike")
  dir.create(dirname(converted_file))
  converted = tryCatch({
    warned = FALSE
    withCallingHandlers(ilike::convert_ilike_file(unname(originals), converted_file),
                        warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
    !warned
  }, error = function(e) {
    if (grepl("^convert_ilike_file:", conditionMessage(e)))
      return(FALSE)
    stop(e)
  })
  if (converted)
    return(ilike::compile(converted_file, ...))
  old = options(ilike.old_format = "parse")
  on.exit(options(old), add = TRUE)
  ilike::compile(unname(originals), ...)
}

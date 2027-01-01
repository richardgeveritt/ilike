# (0.0.3.3) compile() refuses files in the old /***...***/ format. Some tests
# still write their algorithms (or whole recipes) in that format; they compile
# them with compile_old(): the set is converted to the ilike language by
# convert_ilike_file() and the result compiled. A model from extdata given with
# old-format files is taken from extdata/old_format, where the originals of the
# converted test models are kept. Files that are all in the language are
# compiled as they are. New tests should write their recipes in the language.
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
  converted = file.path(tempfile("ilike_converted"), "recipe.ilike")
  dir.create(dirname(converted))
  ilike::convert_ilike_file(unname(originals), converted)
  ilike::compile(converted, ...)
}

# The numbers that the old format's own parser gave for some recipes, kept when
# compile() lost its last way of reading such files (0.0.284.47): the first
# four values of a chain, the last one and the sum.
expect_stored_chain <- function(x, length, first, last, sum, ...)
{
  expect_length(x, length)
  expect_equal(c(head(x, 4), tail(x, 1), base::sum(x)), c(first, last, sum), tolerance = 1e-8, ...)
}

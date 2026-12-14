# Check that ilike files compile

Compiles a model, given as files or as the text of one file, and reports
the result in a short form meant for AI assistants and scripts: `"OK"`,
or the error with its file, line and column. The arguments of built-in
functions (moves, proposals, ...) are checked only when an algorithm
starts, so a file that compiles can still fail when it is run.

## Usage

``` r
check_ilike_model(
  files = NULL,
  text = NULL,
  directory = file.path(tempdir(), "ilike_check")
)
```

## Arguments

- files:

  The .ilike files to compile together.

- text:

  Instead of `files`, the text of one .ilike file. It is written to a
  file called `model.ilike` in `directory` and compiled there.

- directory:

  The folder in which `text` is written: files the model imports or
  reads by relative paths are looked for there.

## Value

A character string: `"OK: ..."` or `"ERROR: ..."`, with any warnings,
and the attribute `ok` (`TRUE` or `FALSE`).

## Examples

``` r
if (FALSE) { # \dontrun{
check_ilike_model(system.file("extdata", "lang_model_schools.ilike", package = "ilike"))
} # }
```

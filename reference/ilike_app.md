# An app for writing, running and looking at ilike models

Opens an app in the browser, running on your own machine, with three
tabs. *Model*: an editor for an .ilike file (one of yours, or one of the
examples installed with ilike), with a button that checks that it
compiles. *Run*: runs one of the file's algorithms, shows its progress,
and gives the R code that does the same. *Results*: plots and tables of
the run.

## Usage

``` r
ilike_app(
  file = NULL,
  directory = NULL,
  chat = NULL,
  documentation = c("core", "full", "none"),
  check_models = TRUE
)
```

## Arguments

- file:

  (optional) The .ilike file to open.

- directory:

  (optional) The folder to work in: its .ilike files are offered for
  opening, and files that a new model imports or reads by relative paths
  are looked for there. By default the folder of `file`, or the working
  directory.

- chat:

  (optional) The chat the assistant uses, as in
  [`ilike_assistant`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md):
  an ellmer chat object, a string such as
  `"anthropic/claude-sonnet-4-5"`, or NULL for the default. FALSE leaves
  the assistant out.

- documentation:

  (optional) How much of the book the assistant is given: `"core"`,
  `"full"` or `"none"`, as in
  [`ilike_assistant`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md).

- check_models:

  (optional) If TRUE, the assistant can compile the files it writes (in
  a separate R process), to check them. Such a file may contain code in
  C++ and R.

## Value

A Shiny app object, which starts when it is printed (as it is when
`ilike_app()` is typed at the console).

## Details

The algorithms are those of
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md),
[`SMC`](https://richardgeveritt.github.io/ilike/reference/SMC.md),
[`IS`](https://richardgeveritt.github.io/ilike/reference/IS.md), the
filters [`PF`](https://richardgeveritt.github.io/ilike/reference/PF.md),
[`KF`](https://richardgeveritt.github.io/ilike/reference/KF.md) and
[`EnKF`](https://richardgeveritt.github.io/ilike/reference/EnKF.md),
[`IENKI`](https://richardgeveritt.github.io/ilike/reference/IENKI.md),
[`Laplace`](https://richardgeveritt.github.io/ilike/reference/Laplace.md),
[`INLA`](https://richardgeveritt.github.io/ilike/reference/INLA.md) and
[`maximise`](https://richardgeveritt.github.io/ilike/reference/maximise.md).
The app chooses the one that a section of the file seems to be for;
choose another under *Run by* if it is not what you want.

Each check and each run happens in a separate R process, so a run can be
stopped, and a crash in a model's code does not end your R session. The
app runs whatever code is in the model file, as
[`compile`](https://richardgeveritt.github.io/ilike/reference/compile.md)
does, so open only files you trust. It is reached only from your own
machine.

*Assistant*, at the right of every tab, is the chat of
[`ilike_assistant`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md),
which here can also see what is in the app: the text in the editor, the
last check and the last run (a box in the panel turns this off). It can
propose a new version of the file, shown as a list of changes that you
accept or reject, and fill in the Run tab for you; it never changes your
file or starts a run itself. It needs the packages ellmer and shinychat
(version 0.5.0 or later) and your own account with a model's provider,
who is sent what the assistant reads and charges you for its use; see
[`ilike_assistant`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md).
Nothing is sent before you write to it, and the rest of the app works
without it.

The app needs the packages shiny, bslib and callr. With shinyAce the
editor has line numbers and colours; without it, it is a plain text box.
The table of an MCMC run comes from ggilike when it is installed. The
plots need ggmcmc (MCMC) and ggsmc (version 0.3.0 or later: the
algorithms with particles).

Results are written to a temporary folder, deleted at the next run and
when the app's page is closed, unless they are kept: give them a name on
the Run tab before the run, or on the Results tab after it. They are
then in a folder of that name beside the model file, which the `load_`
functions read; the Results tab shows the R code for it. The Results tab
also downloads the sample (or, for `KF`, the means and standard
deviations) and each table as a CSV file, and the whole result as an
.rds file, which [`readRDS()`](https://rdrr.io/r/base/readRDS.html)
reads: a list with `value` (what the function returned; NULL for
`MCMC`), `output` (the results as loaded; NULL when the run wrote none,
as with `INLA`), `algorithm` and `code`. For `INLA` and `maximise` there
is no folder to keep, so this file is the way to keep their results.

## Examples

``` r
if (FALSE) { # \dontrun{
ilike_app()
ilike_app("model.ilike")
} # }
```

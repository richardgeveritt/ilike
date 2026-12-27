# An app for writing, running and looking at ilike models

Opens an app in the browser, running on your own machine, with three
tabs. *Model*: an editor for an .ilike file (one of yours, or one of the
examples installed with ilike), with a button that checks that it
compiles. *Run*: runs one of the file's algorithms by
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md) or
[`SMC`](https://richardgeveritt.github.io/ilike/reference/SMC.md), shows
its progress, and gives the R code that does the same. *Results*: plots
and tables of the run.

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
The plots need ggmcmc (MCMC) and ggsmc (SMC, version 0.3.0 or later).

Results are written to a temporary folder, deleted when the app's page
is closed, unless a name for them is given on the Run tab.

## Examples

``` r
if (FALSE) { # \dontrun{
ilike_app()
ilike_app("model.ilike")
} # }
```

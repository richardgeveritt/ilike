# Write an algorithm as mathematics

Writes, in LaTeX or markdown, the algorithm that a call to
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md)
would run: its target, its settings, the steps of an iteration, and for
each move the proposal, the acceptance probability and the adaptation as
formulas. Put the function around the call, exactly as you would run it.

## Usage

``` r
write_algorithm(
  call,
  format = c("latex", "markdown"),
  file = NULL,
  overwrite = FALSE,
  symbols = list(),
  code = TRUE,
  max_values = 12,
  standalone = FALSE,
  strict = FALSE
)
```

## Arguments

- call:

  A call to `MCMC`, e.g. `MCMC("model.ilike", number_of_chains = 4)`.
  Its `results_name` is ignored.

- format:

  (optional) "latex" (default) or "markdown" (with the mathematics
  between dollar signs).

- file:

  (optional) A file to write the text to.

- overwrite:

  (optional) If TRUE, replace `file` if it exists. Default FALSE.

- symbols:

  (optional) A named list or vector giving the LaTeX symbols of some of
  the names in the file, as in
  [`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md).

- code:

  (optional) If TRUE (default), include the file's algorithm section,
  and the source of its code sections when the algorithm uses a function
  in them (only when the call names the file, not a compiled recipe).

- max_values:

  (optional) Vectors and matrices with more values than this are
  described by their size only (default 12).

- standalone:

  (optional) If TRUE, a LaTeX document that can be compiled on its own
  (with the amsmath, amssymb and textcomp packages); by default, text to
  include in a document. No effect for markdown.

- strict:

  (optional) If TRUE, stop if anything cannot be described, instead of
  listing it. Default FALSE.

## Value

The text (a character string, which prints as it is), invisibly if it is
written to a file. Its attribute "not_described" holds what is not
described.

## Details

The call is made (so the model is compiled if it needs to be) but
stopped just before the chains start: nothing is sampled or written, and
the state of R's random numbers is left as it was. The text is written
from what the chains would have been given, so settings come from the
file, the call and the defaults as they would in the run, and defaults
are marked as such.

Anything that cannot be described exactly is listed in a section "Not
described", so that nothing is left out without saying so. Described now
are `MCMC` with the Metropolis, Metropolis-Hastings, independent and
unadjusted moves whose proposals are random walks (`norm_rw`,
`mvnorm_rw`, `unif_rw`, `mvunif_rw`, `tnorm_rw`, `componentwise_rw`,
`pc_rw`), `mirror`, `pcn`, `langevin`, `barker`, `hmc`, `nuts`, the
built-in distributions, or functions of the file; moves on elements;
`gibbs`; the adaptation methods `am`, `rb_am`, `scaled_am`, `scale`,
`componentwise_am`, `pc_am`, `online_pc_am` and `dual_averaging`; and
changes of variable by logarithms and logits. The other algorithm
functions (`SMC`, `IS`, `PF`, ...) are not described yet.

The target's factors are named, not written out: use
[`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md)
for the model's equations.

## See also

[`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md)

## Examples

``` r
if (FALSE) { # \dontrun{
file = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
write_algorithm(MCMC(file, number_of_chains = 4), format = "markdown")
} # }
```

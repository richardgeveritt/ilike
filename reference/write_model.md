# Write a model as mathematics

Writes the model of an ilike file in LaTeX or markdown: its data,
constants and parameters, its statements as equations, and the functions
it uses. The model is read, not compiled or run, and it is written as in
the file (constants keep their names).

## Usage

``` r
write_model(
  filenames,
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

- filenames:

  An ilike file, or a vector of ilike files that make one model.

- format:

  (optional) "latex" (default) or "markdown" (with the mathematics
  between dollar signs).

- file:

  (optional) A file to write the text to.

- overwrite:

  (optional) If TRUE, replace `file` if it exists. Default FALSE.

- symbols:

  (optional) A named list or vector giving the LaTeX symbols of some of
  the names in the file, e.g. `list(prior_sd = "\\sigma_0")`. By default
  the names of Greek letters become those letters, a number or a word
  after an underscore becomes a subscript (`tau0`, `sigma_obs`), or a
  superscript in brackets when the variable is indexed, and other names
  are written upright.

- code:

  (optional) If TRUE (default), include the source of the file's code
  sections when a function in them is used by the model.

- max_values:

  (optional) Data and constants with more values than this are described
  by their size only (default 12).

- standalone:

  (optional) If TRUE, a LaTeX document that can be compiled on its own
  (with the amsmath, amssymb and textcomp packages); by default, text to
  include in a document. No effect for markdown.

- strict:

  (optional) If TRUE, stop if any statement cannot be written exactly,
  instead of listing it. Default FALSE.

## Value

The text (a character string, which prints as it is), invisibly if it is
written to a file. Its attribute "not_described" holds the statements
not written out.

## Details

Every statement is either written exactly or listed, with its source, in
a section "Not described", so that nothing is left out without saying
so. Written out now are the distributions of model statements (section
"Model statements" of the book), loops, deterministic nodes,
differential equations (`ode`, and `sde` for a state), terms
`factor name += ...` and losses, learning rates, the priors `iid`,
`rw1`, `rw2` and `ar1`, and priors and likelihoods given by functions,
which are named with their source in the file. State-space models are
written with their times (`time = ssm(...)`), transitions and
measurements, and so are the Gaussian data models. For a likelihood made
by simulation (`sbi`) the text says what it is an expectation or a
density of, and for one computed by a filter (`pf(inner)`, ...) the
imported model is written too. Variables that are integrated out
(`integrate`), `reparameterise`, surrogates, `pro`, spectral
likelihoods, the priors `besag` and `bym2`, partitions, and Ising and
Potts fields are written as well, and so are distributions known up to a
constant (`unnormalised(...)`, by a function or by a block of
statements), `multifidelity`, and the points of an integral that are
kept as a variable (`as = T`). How an estimate is computed is for
[`write_algorithm`](https://richardgeveritt.github.io/ilike/reference/write_algorithm.md).
The algorithm sections are not part of the model.

Normal distributions are written with their variance, although `norm`
takes a standard deviation in the file; the notation of each
distribution used is explained in the output.

## Examples

``` r
write_model(system.file("extdata", "lang_model_schools.ilike", package = "ilike"), format = "markdown")
#> ## Data
#> 
#> - $y$ (`y`): $\left(28, 8, -3, 7, -1, 1, 18, 12\right)$
#> - $s$ (`s`): $\left(15, 10, 16, 11, 9, 11, 10, 18\right)$
#> 
#> ## Constants
#> 
#> The values are those in the file; a run may be given others.
#> 
#> - $J$ (`J`): $8$
#> - $\tau$ (`tau`): $5$
#> 
#> ## Model
#> 
#> $$
#> \begin{aligned}
#>   \mu &\sim \mathcal{N}\left(0, 10^{2}\right) \\
#>   \theta_{j} &\sim \mathcal{N}\left(\mu, \tau^{2}\right), && j = 1, \ldots, J \\
#>   y_{j} &\sim \mathcal{N}\left(\theta_{j}, s_{j}^{2}\right), && j = 1, \ldots, J
#> \end{aligned}
#> $$
#> 
#> Observed: $y$. Unknown: $\mu$, $\theta$. The posterior density of the unknowns is proportional to the product of the densities of the variables with distributions.
#> 
#> ## Notation
#> 
#> - $\mathcal{N}(m, v)$ is the normal distribution with mean $m$ and variance $v$ (a covariance matrix for a vector).
```

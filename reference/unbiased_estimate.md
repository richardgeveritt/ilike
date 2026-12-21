# Unbiased estimates from unbiased MCMC

The unbiased estimate of the posterior expectation of a function of the
parameters, from the output of load_unbiased_mcmc_output: each pair's
estimate H (the sum over its stored states of the state's Weight times
the function's value there), their mean, its standard error (the pairs'
standard deviation over the square root of their number) and a
confidence interval from the central limit theorem over pairs. With
several pairs the interval is valid as their number grows.

## Usage

``` r
unbiased_estimate(
  output,
  parameter = NULL,
  dimension = 1,
  h = identity,
  level = 0.95,
  capped = "refuse"
)
```

## Arguments

- output:

  The output of load_unbiased_mcmc_output (or the folder unbiased_MCMC
  wrote).

- parameter:

  (optional) The name of the variable. Leave it out to give h as a
  function of the whole state.

- dimension:

  (optional) The element of the variable (default 1).

- h:

  (optional) With parameter: a function applied to the element's values
  (default: the identity, giving the posterior mean); it must act
  elementwise on a vector. Without parameter: a function of a state (a
  named list of the stored variables) returning one number.

- level:

  (optional) The confidence level of the interval (default 0.95).

- capped:

  (optional) When output is a folder: as in load_unbiased_mcmc_output,
  "refuse" (the default) or "truncate" for a run with pairs stopped at
  the cap.

## Value

A data frame with one row: Estimate, StandardError, Lower, Upper and
Pairs, with attributes per_pair (each pair's H) and truncated (TRUE for
the biased, truncated estimate). For a run with a budget, the estimate
is the average over workers of each worker's average of its kept pairs,
the standard error comes from the workers' spread, the data frame also
has Workers and StandardErrorLargeBudget, and the attribute per_worker
holds each worker's average. StandardError (from the workers' spread,
which gives the interval) suits many workers; StandardErrorLargeBudget
(from the pairs' spread and mean cost) suits few workers with budgets
large compared with a pair's cost.

## Details

The function is either h of one element of one variable (give parameter,
and dimension), or, with parameter left out, h of the whole state: then
h takes a named list with one entry per stored variable (its values in
the order of their Dimension; a matrix's elements column by column) and
returns one number, e.g. `h = function(s) s$a * s$b[2]`, or
`h = function(s) as.numeric(all(s$theta > 0))` for a probability.

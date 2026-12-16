# Choose the settings of unbiased MCMC from a pilot run

Runs pairs of coupled chains with lag 1 to their meeting times only
(burn_in = length = 0; nothing is written), and suggests the settings of
the guideline of Atchade and Jacob (2024, section 2.5): burn_in the
given quantile of tau - 1 (rounded up), lag = burn_in (at least 1) and
length = 10 burn_in. With these the estimator is nearly as efficient as
MCMC.

## Usage

``` r
tune_unbiased_MCMC(recipe, pairs = 100, quantile = 0.99, ...)
```

## Arguments

- recipe:

  A compiled ilike recipe, or an ilike file, or a vector of ilike files.

- pairs:

  (optional) The number of pairs of the pilot (default 100).

- quantile:

  (optional) The quantile of tau - 1 that sets burn_in (default 0.99).

- ...:

  Other arguments of unbiased_MCMC (such as algorithm, initial_values,
  seed, parallel or model_parameter_list); not burn_in, length, lag or
  results_name.

## Value

A list: burn_in, length and lag (the suggested settings), meeting_times
(the pilot's, as unbiased_MCMC returns them) and bounds (the total
variation bound of the pilot, from coupling_bounds).

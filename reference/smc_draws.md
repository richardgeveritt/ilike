# Equal-weight draws from the final generation of an SMC run.

Resamples the particles of the last target's last MCMC step (systematic
resampling, with R's random number generator, so `set.seed` makes it
reproducible) to `n` points with equal weights.

## Usage

``` r
smc_draws(results, n = 1, results_path = getwd())
```

## Arguments

- results:

  The results directory of an SMC run (`SMC_with_MCMC`, `SMC` or
  `continue_SMC`).

- n:

  The number of draws.

- results_path:

  (optional) The path containing the results directory (default: the
  working directory).

## Value

A list of `n` points, each a named list of the parameters' values (as
`evaluate_log` and `simulate_forecast` take them).

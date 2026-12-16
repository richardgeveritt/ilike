# Unbiased estimates from unbiased MCMC

The unbiased estimate of the posterior expectation of h(theta), for one
element of one variable, from the output of load_unbiased_mcmc_output:
each pair's estimate H (the sum over its atoms of Weight times
h(Value)), their mean, its standard error (the pairs' standard deviation
over the square root of their number) and a confidence interval from the
central limit theorem over pairs. With several pairs the interval is
valid as their number grows.

## Usage

``` r
unbiased_estimate(output, parameter, dimension = 1, h = identity, level = 0.95)
```

## Arguments

- output:

  The output of load_unbiased_mcmc_output (or the folder unbiased_MCMC
  wrote).

- parameter:

  The name of the variable.

- dimension:

  (optional) The element of the variable (default 1).

- h:

  (optional) A function applied to the element's values (default: the
  identity, giving the posterior mean); it must act elementwise on a
  vector.

- level:

  (optional) The confidence level of the interval (default 0.95).

## Value

A data frame with one row: Estimate, StandardError, Lower, Upper and
Pairs, with attribute per_pair (each pair's H).

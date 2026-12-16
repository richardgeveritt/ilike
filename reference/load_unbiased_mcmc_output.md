# Load the output of unbiased MCMC

Reads the chains written by unbiased_MCMC as the atoms of the unbiased
signed measure: each stored state of each chain with its weight. For one
pair the weights sum to one; some are negative (those of the bias
correction). The sum over a pair's atoms of Weight times h(Value) is the
unbiased estimate H of that pair (see unbiased_estimate).

## Usage

``` r
load_unbiased_mcmc_output(results_directory, nonzero = TRUE)
```

## Arguments

- results_directory:

  The folder unbiased_MCMC wrote (its results_name, in its
  results_path).

- nonzero:

  (optional) If TRUE (the default), keep only the atoms whose weight is
  not zero (the states before the burn-in, and the states of Y beyond
  the bias correction, have weight zero).

## Value

A data frame with columns Pair, Chain ("X" or "Y"), Time (0 is the
starting state), Weight, ParameterName, Dimension and Value, with
attributes burn_in, length, lag and meeting_times.

# Meeting times of unbiased MCMC

The meeting time of each pair of a run of unbiased_MCMC, and its cost.

## Usage

``` r
meeting_times(output)
```

## Arguments

- output:

  The output of load_unbiased_mcmc_output, or the folder unbiased_MCMC
  wrote.

## Value

A data frame with columns Pair, MeetingTime (NA for a pair stopped at
the cap), Met and Cost (the number of steps of one chain's kernel,
counting a coupled step as two), with attributes burn_in, length, lag
and cap. For a run with a budget, also Worker, and (from the folder)
Round and Kept.

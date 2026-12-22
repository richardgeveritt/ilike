# A bound on the bias of an SMC sampler or importance sampler

An upper bound on the total variation distance between the law of a
point drawn from the weighted sample of an SMC sampler (or a
self-normalised importance sampler) with N particles and the target,
from the distribution of its estimate of the normalising constant
(Biswas, Jacob and Vanetti 2019, section 4). Particle independent
Metropolis-Hastings with the sampler as its proposal, coupled with lag
L, gives the bound `E[(1 - alpha(Z))/(1 - (1 - alpha(Z))^L)]`, with
`alpha(z) = E[min(1, Z*/z)]` the chain's mean acceptance probability
from an estimate z, Z\* a new run's estimate, and Z the estimate after
L - 1 steps of the chain started from a run. It depends only on the law
of the estimate, which independent runs of the sampler give: run it R
times with different seeds (IS or SMC_with_MCMC, whose value is the
run's log estimate) and give their log estimates.

## Usage

``` r
smc_bias_bound(log_evidence, lag = 1, seed = 1)
```

## Arguments

- log_evidence:

  The log estimates of the normalising constant from independent runs of
  the sampler (at least 2).

- lag:

  (optional) The lag L (default 1); larger lags usually give tighter
  bounds.

- seed:

  (optional) With lag \> 1: the seed of the draws of the chain (default
  1).

## Value

A data frame with one row: Bound (an estimate of the bound, which can
exceed 1), TVBound (min(1, Bound)), StandardError and Runs.

## Details

alpha is estimated from the other runs (leave one out); with lag \> 1
the estimate after L - 1 steps is drawn by running that chain from each
run with the runs as its proposals (from seed, without changing R's own
random numbers). The result is an average over the runs, with its
standard error. The bound goes to 0 as the estimate's variance does, so
it is small when the sampler's log evidence has a small spread over
runs.

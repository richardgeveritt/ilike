# Convergence bounds from unbiased MCMC's meeting times

Upper bounds on how far the chain's distribution at time k is from the
posterior, from the meeting times of lagged coupled pairs (Biswas, Jacob
and Vanetti 2019; Atchade and Jacob 2024, section 3.1), for every k: the
total variation distance \|pi_k - pi\|*TV is at most the average over
pairs of max(0, ceiling((tau - L - k)/L)), and the 1-Wasserstein
distance (Euclidean, over the variables stored) is at most the average
over pairs of the sum over j \>= 1 with k + jL \< tau of \|X*(k + jL) -
Y\_(k + (j - 1)L)\|. Both are zero from max(tau) - L on. A larger lag
usually gives tighter bounds.

## Usage

``` r
coupling_bounds(output, k = NULL)
```

## Arguments

- output:

  The folder unbiased_MCMC wrote; or the output of
  load_unbiased_mcmc_output (loaded with nonzero = FALSE for the
  Wasserstein bound); or the data frame unbiased_MCMC returns (meeting
  times only: the total variation bound alone).

- k:

  (optional) The times at which to give the bounds (default: 0 to
  max(tau) - L).

## Value

A data frame with columns k, TV (the bound, which can exceed 1), TVBound
(min(1, TV)) and, when the chains are available, W1.

## Details

The bounds are estimates from the pairs run: with a multimodal target
and every chain started in one mode, the chains can meet quickly in that
mode and the bounds can be small and wrong. Start the chains spread out.

For a run with a budget (workers and budget in unbiased_MCMC), the
bounds come from each worker's first pair only: a worker's later pairs
were kept only when they ended within its budget, so their meeting times
are not a sample of the meeting time, while its first pair always ran to
its end.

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
coupling_bounds(output, k = NULL, metric = "euclidean")
```

## Arguments

- output:

  The folder unbiased_MCMC wrote; or the output of
  load_unbiased_mcmc_output (loaded with nonzero = FALSE for the
  Wasserstein bound); or the data frame unbiased_MCMC returns (meeting
  times only: the total variation bounds alone).

- k:

  (optional) The times at which to give the bounds (default: 0 to
  max(tau) - L).

- metric:

  (optional) The distance of the Wasserstein bound: "euclidean" (the
  default), "l1", or a function(x, y) of two numeric vectors.

## Value

A data frame with columns k, TV (the bound, which can exceed 1), TVBound
(min(1, TV)), TVStandardError, TVCraiuMeng, TVCraiuMengStandardError
and, when the chains are available, W1, W1StandardError, W2 and
W2StandardError.

## Details

The bounds are estimates from the pairs run: with a multimodal target
and every chain started in one mode, the chains can meet quickly in that
mode and the bounds can be small and wrong. Start the chains spread out.

For a run with a budget (workers and budget in unbiased_MCMC), the
bounds come from each worker's first pair only: a worker's later pairs
were kept only when they ended within its budget, so their meeting times
are not a sample of the meeting time, while its first pair always ran to
its end.

A second total variation bound, TVCraiuMeng, is that of Craiu and Meng
(2022, Theorem 2.1): with J = max(0, ceiling((tau - L - k)/L)), the sum
over j \>= 1 of min(P(J \>= j), P(J \<= j)), which is never more than TV
and is smaller when the meeting times are spread out (poor mixing, or
small k). It is estimated as in their Algorithm 2, with each pair's
median of J taken from the other pairs.

Each bound is an average over pairs, and comes with its Monte Carlo
standard error (the pairs' standard deviation over the square root of
their number; for TVCraiuMeng, that of the linearised estimator, an
approximation).

W2 is a bound on the 2-Wasserstein distance: each lagged pair (X\_(k +
jL), Y\_(k + (j - 1)L)) couples the chain's laws at times k + jL and k +
(j - 1)L, so by the triangle inequality W2(pi_k, pi) is at most the sum
over j \>= 1 of the square root of E\|X\_(k + jL) - Y\_(k + (j -
1)L)\|^2. Each expectation is the mean over the pairs, so the estimate
is a little low (Jensen's inequality) and consistent as the pairs grow;
its standard error is from the delta method. Since W1 \<= W2, it bounds
W1 too, though it can be larger than the W1 bound (the two are different
constructions).

The Wasserstein bound is over the stored variables only (store in
unbiased_MCMC), for the distance chosen by metric: "euclidean" (the
default), "l1" (the sum of the absolute differences, under which the
bound covers the mean of every stored element at once), or a function of
two states x and y (numeric vectors of the stored elements, in the same
order) returning their distance.

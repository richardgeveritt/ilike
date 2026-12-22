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
  capped = "refuse",
  method = "mean",
  g = NULL,
  p = 1 - 2^-1.5,
  groups = NULL,
  seed = 1,
  rao_blackwell = FALSE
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

  (optional) The confidence level of the interval (default 0.95). Two
  further estimates use the pairs' H as independent unbiased estimates
  (for a run with a budget, the workers' averages):

  With method = "median_of_means", the estimate is the median of the
  means of K = ceiling(8 log(1/(1 - level))) blocks of consecutive pairs
  (pairs beyond a whole number of blocks are left out), which is robust
  to heavy tails of H (Lugosi and Mendelson 2019; Deligiannidis, Jacob,
  Khribch and Wang 2024, section 6). The interval is the estimate plus
  or minus s sqrt(32 log(1/(1 - level))/n), with s the pairs' standard
  deviation and n the pairs used: their bound, with the unknown standard
  deviation estimated.

  With g, the estimate is unbiased for g of the expectation, `g(E[f])`,
  for a smooth function g (Wang and Wang 2022, Algorithm 1): h then
  returns the vector f (with parameter, one element), g takes that
  vector and returns one number, e.g. the ratio of two expectations with
  `h = function(s) c(s$a, s$b)` and `g = function(m) m[1]/m[2]`. A fixed
  number of groups is formed, group i of 2^N_i consecutive pairs, with
  N_i \>= 1 drawn from a geometric distribution with success probability
  p, independently of the pairs (from seed, without changing R's own
  random numbers); pairs after the last group are left out. A group's
  size has a heavy tail, so the groups can need more pairs than were
  run: the call then stops and says how many are needed. The sizes
  depend only on seed and groups, never on the run, so running that many
  pairs keeps the estimate unbiased (do not change seed or groups after
  seeing the results). Each group gives one unbiased estimate W =
  Delta_N/p_N + g(H_1), with Delta_N = g(mean of all) - (g(mean of the
  odd) + g(mean of the even))/2 and p_N = p (1 - p)^(N - 1); the
  estimate is their mean, with its standard error. The default p = 1 -
  2^-1.5 makes a group about 4.4 pairs on average. g must be smooth near
  the expectation (differentiable with a Holder continuous derivative)
  and H must have more than two moments; see the paper.

  With rao_blackwell = TRUE, for a path x kept by a particle filter
  (factor = pf(inner, particles = N, path = x), with x moved by pimh(x)
  or drawn by sample_path(x)), each stored state's h(x_t) is replaced by
  its expectation over the state's whole filter run, the sum over its
  particles of the weight of their ancestral path times h of their value
  at time t (Middleton, Deligiannidis, Doucet and Jacob 2019, section
  2.3). This is still unbiased, and much less variable for times near
  the end of the series, where the path drawn from a run is one of few.
  It needs the runs, so run unbiased_MCMC with write_factor_output =
  TRUE and give the folder; it is for a path that no other factor reads
  (as pimh requires).

- capped:

  (optional) When output is a folder: as in load_unbiased_mcmc_output,
  "refuse" (the default) or "truncate" for a run with pairs stopped at
  the cap.

- method:

  (optional) "mean" (the default) or "median_of_means".

- g:

  (optional) A function of the vector of expectations of h, returning
  one number: the estimate is then of `g(E[h])`.

- p:

  (optional) With g: the success probability of the geometric number of
  levels (default 1 - 2^-1.5).

- groups:

  (optional) With g: the number of groups (default: the number of pairs,
  or workers, over twice the expected size of a group, so that about
  half are used). Choose it before looking at the results.

- seed:

  (optional) With g: the seed of the draws of the groups' sizes (default
  1).

- rao_blackwell:

  (optional) If TRUE, for a path kept by a particle filter, each state's
  h(x_t) is replaced by its expectation over the state's filter run
  (give the folder, parameter and dimension; the run needs
  write_factor_output = TRUE). Also for a run under a budget (each
  round's runs; the estimate per worker, as without rao_blackwell).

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
large compared with a pair's cost. With method = "median_of_means", also
Blocks and Used (the pairs, or workers, in the blocks). With g, also
Groups and Used, and the attribute per_group (each group's W); per_pair
is then a matrix with one column per element of h.

## Details

The function is either h of one element of one variable (give parameter,
and dimension), or, with parameter left out, h of the whole state: then
h takes a named list with one entry per stored variable (its values in
the order of their Dimension; a matrix's elements column by column) and
returns one number, e.g. `h = function(s) s$a * s$b[2]`, or
`h = function(s) as.numeric(all(s$theta > 0))` for a probability.

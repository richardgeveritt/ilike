# The weighted posterior sample of a nested-sampling run

Nested sampling as SMC (sequence = nested_sampling(...); Salomone,
South, Drovandi, Kroese and Johansen 2025, Journal of the Royal
Statistical Society Series B 87, 1221-1238) keeps every particle that
falls below a new level, with the weight P W L (P the prior mass above
the previous level, W its normalised weight, L its likelihood), and the
final generation with P_T W L. Together they are a weighted sample from
the posterior, and the sum of the weights is the estimate of the
evidence. With L replaced by L^beta the same points give the tempered
posterior p(theta) L^beta / Z_beta and its evidence, for any beta
(accurate for beta at most 1; above 1 the weight sits in the few points
at the highest levels).

## Usage

``` r
nested_sampling_weights(result, beta = 1)
```

## Arguments

- result:

  The value returned by
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
  for a section with sequence = nested_sampling(...).

- beta:

  (optional) The power of the likelihood, or a vector of them. Default 1
  (the posterior).

## Value

A data frame with a column for each element of each variable, the log
likelihood, the step at which the point was kept, and the normalised
weight (a column "weight", or one per beta, "weight\_\<beta\>"), with
the attribute "log_evidence" (the estimate of log Z_beta for each beta).

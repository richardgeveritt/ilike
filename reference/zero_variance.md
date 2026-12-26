# Zero-variance estimates of posterior expectations from an MCMC run.

Replaces the plain average of f(theta) over a chain by the average of
f(theta) + a'z(theta), where z are control variates of expectation zero
under the posterior made from the gradient g of the log posterior (Mira,
Solgi & Imparato 2013; Baker, Fearnhead, Fox & Nemeth 2019, section 4).
With `degree = 1`, z = g; with `degree = 2`, also theta_j g_k + theta_k
g_j for j \< k and theta_j g_j + 1. The coefficients a are fitted by
least squares over the chain's points. The estimate is unbiased whatever
a is (in the limit of a long chain); fitted, it can be far less
variable: degree 1 gives the mean of a Gaussian posterior exactly,
degree 2 its second moments.

## Usage

``` r
zero_variance(
  results_directory,
  f = NULL,
  degree = 1,
  gradients = "exact",
  recipe = NULL,
  variables = NULL,
  burn_in = 0,
  sampler = "mcmc",
  algorithm = NULL
)
```

## Arguments

- results_directory:

  The folder in which the results of an MCMC run are stored.

- f:

  (optional) A function of a point (a named list of the parameters'
  values) returning a number or a numeric vector (default: every element
  of the variables used).

- degree:

  (optional) 1 or 2, the degree of the polynomial behind the control
  variates (default 1).

- gradients:

  (optional) "exact" (default) or "stored".

- recipe:

  (with exact gradients) The compiled model (the output of
  [`compile`](https://richardgeveritt.github.io/ilike/reference/compile.md))
  the run used.

- variables:

  (optional) The variables whose gradients make the control variates
  (default: every parameter, with exact gradients; the recorded
  variable, with stored ones).

- burn_in:

  (optional) The number of stored iterations of each chain to leave out
  (default 0).

- sampler:

  (optional) "mcmc" (default), or "smc" for the final generation of an
  SMC run: its particles with their weights, the coefficients fitted by
  weighted least squares, the estimates and variances weighted (exact
  gradients only).

- algorithm:

  (optional) For a recipe with several algorithm sections: the name of
  the one to use.

## Value

A data frame with one row per element of f's value: Element, Mean (the
plain average, weighted for SMC), ZeroVariance (the zero-variance
estimate) and Reduction (the residual variance of the corrected values
over that of the plain ones); for SMC also ESS, the generation's
effective sample size.

## Details

The gradients at the points are either computed exactly after the run
(`gradients = "exact"`, the default: one full gradient per stored point,
for any MCMC run; give the compiled model as `recipe`), or those a
Langevin move recorded during the run (`gradients = "stored"`: the move
given `zero_variance = true` records the point each step started from
and the gradient it used there, minibatch or control-variate estimates
included; free, and what stochastic gradient methods need for large
data). With stored gradients the points are those start points, and f is
a function of the move's variable only. When the move has a transform
(`transform = [log(s)]`, say), the control variates are made on the
move's scale, where the chain samples and the target's tails vanish,
from the gradient it used there, while f is evaluated at the variable
itself.

# The Laplace approximation of the posterior.

Approximates the posterior by a Gaussian at its mode, N(m, Sigma), with
Sigma the inverse of the negative Hessian of the log posterior there, on
the scale where each parameter is unconstrained (`transform = "auto"`:
log of a positive parameter, logit of one in an interval; the mode is
then that of the density on that scale, which includes the
log-Jacobian), and the log evidence log pi(m) + (d/2) log 2 pi + (1/2)
log\|Sigma\|. The mode is found by Newton's method with the model's
second derivatives (or differences of its gradient); if the algorithm
section has optimiser moves (`sgd`, `adam`, `newton`, `lbfgs`), they are
run first
([`maximise`](https://richardgeveritt.github.io/ilike/reference/maximise.md))
and Newton's method starts from where they end. Draws from the
approximation are written as importance sampling writes its points (load
them with `load_smc_output`): with `correct = TRUE` they are weighted by
pi/q, so that the output is exact in the limit and the evidence is the
importance sampling estimate; the weights' effective sample size shows
how good the approximation is. Models with estimated factors (particle
filters, ABC, synthetic likelihoods) are refused.

## Usage

``` r
Laplace(
  recipe,
  initial_values = NULL,
  results_name = "",
  results_path = getwd(),
  draws = 10000,
  correct = FALSE,
  transform = "auto",
  tolerance = 1e-08,
  max_iterations = 1000,
  algorithm = NULL,
  constants = list(),
  seed = 1,
  parallel = FALSE,
  grain_size = 1,
  derivatives = "exact",
  ...,
  model_parameter_list,
  algorithm_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- initial_values:

  (optional) A named list: where the search for the mode starts (needed
  unless the algorithm section has optimiser moves, which then start
  from their own initial values or the prior).

- results_name:

  (optional) A folder for the draws (none written when "").

- results_path:

  (optional) Where results_name is made (default: the working
  directory).

- draws:

  (optional) The number of draws from the approximation (default 10000;
  0: none).

- correct:

  (optional) TRUE: importance weights pi/q on the draws (default FALSE:
  equal weights).

- transform:

  (optional) "auto" (default) or "none" (the Gaussian on the model's
  scale).

- tolerance:

  (optional) Newton's method stops when the gradient's norm is below
  this (default 1e-8).

- max_iterations:

  (optional) The most iterations of Newton's method (default 1000).

- algorithm:

  (optional) The name of the algorithm section (needed when the recipe
  has several).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers (default 1).

- parallel:

  (optional) Draw and weight in parallel (default FALSE).

- grain_size:

  (optional) The chunk size for parallel runs.

- derivatives:

  (optional) "exact" (default: a factor without a gradient or second
  derivatives is refused) or "differences" (central differences where
  they are missing, asked for explicitly).

- ...:

  Other arguments of
  [`maximise`](https://richardgeveritt.github.io/ilike/reference/maximise.md),
  when the section has optimiser moves.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `mode` (on the model's scale, a named list); `covariance` (Sigma
mapped to the model's scale by the delta method, in the order of
`variables`); `mode_transformed` and `covariance_transformed` (the
Gaussian itself, on the transformed scale); `log_evidence` (the Laplace
approximation of the log marginal likelihood); `importance_log_evidence`
(with `correct = TRUE`, the importance sampling estimate); `log_target`
(at the mode, on the transformed scale); `iterations`, `gradient_norm`,
`converged`, `hessian_by_differences`, `search` ("newton", or "lbfgs"
when the Hessian is by differences of an exact gradient in more than 10
dimensions: the Hessian is then made once, at the mode), `transformed`,
`variables` and `scale` ("auto", "none", or "section": the section's
`transform`).
[`fit_proposal`](https://richardgeveritt.github.io/ilike/reference/fit_proposal.md)
makes an importance proposal of it.

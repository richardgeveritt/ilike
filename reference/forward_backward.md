# Smoothing and the most probable path of a hidden Markov model with a finite state.

For a model whose likelihood is `forward(inner, …)` or whose latent path
is held by `ssm(inner, path = x)`, with a state taking the values 1 to K
(`transition x = categorical(matrix = P)`), runs the forward algorithm
and its backward pass at given values of the parameters. It gives,
exactly, the filtering distributions p(x_t \| y_1..t), the smoothing
distributions p(x_t \| y_1..T), optionally the pairwise distributions
p(x_t = i, x\_(t+1) = j \| y_1..T), the most probable path (Viterbi) and
the log-likelihood.

## Usage

``` r
forward_backward(
  recipe,
  parameters = NULL,
  results_directory = NULL,
  burn_in = 0,
  factor = NULL,
  pairwise = FALSE,
  constants = list(),
  model_parameter_list,
  algorithm = NULL
)
```

## Arguments

- recipe:

  The compiled model (the output of
  [`compile`](https://richardgeveritt.github.io/ilike/reference/compile.md)),
  or the name of its file.

- parameters:

  (one point) A named list of the parameters' values.

- results_directory:

  (an MCMC run, instead of `parameters`) The folder in which its results
  are stored.

- burn_in:

  (with `results_directory`) The number of stored iterations of each
  chain to leave out (default 0).

- factor:

  (optional) The position of the finite-state factor among the model's
  factors, counting from 1; needed only when there are several.

- pairwise:

  (optional) TRUE to compute the pairwise distributions too (K x K x
  (T - 1) numbers; default FALSE).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm:

  (optional) For a recipe with several algorithm sections: the name of
  the one to use.

## Value

At one point, a list: `log_likelihood`; `filtering` and `smoothing`, T x
K matrices (row t, column k: the probability that x_t = k); `viterbi`,
the most probable path (values 1 to K); and with `pairwise = TRUE`,
`pairwise`, a K x K x (T - 1) array whose slice t is the joint
distribution of (x_t, x\_(t+1)). For an MCMC run, a list with
`smoothing` (and `pairwise`) averaged over its points, and `points`, the
number of points used.

## Details

Given an MCMC run instead (`results_directory`), it averages the
smoothing (and pairwise) distributions over the run's stored points
after the burn-in: the posterior probabilities p(x_t = k \| y), with the
parameters integrated out, estimated by averaging exact conditional
probabilities (a Rao-Blackwellised estimate). The run need not have
drawn any paths.

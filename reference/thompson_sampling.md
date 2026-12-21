# Thompson sampling, and expected Thompson sampling, from an SMC posterior.

Takes `n` equal-weight draws from the final generation of an SMC run
(`smc_draws`), calls `q` at each and averages the values it returns.
`q(parameters, ...)` returns one value per action (for instance the
action values of a policy found by value iteration on the model at those
parameters). With `n = 1` this is Thompson sampling: the action best for
one posterior draw. With `n > 1` it is expected Thompson sampling: the
action best on average over `n` draws. Playing the action, adding the
new data and continuing the run (`continue_SMC`) is left to the caller.

## Usage

``` r
thompson_sampling(results, q, n = 1, ..., results_path = getwd())
```

## Arguments

- results:

  The results directory of an SMC run.

- q:

  A function of a point (a named list of the parameters' values) and
  `...`, returning a numeric vector, one value per action (named, if the
  actions have names).

- n:

  (optional) The number of posterior draws (default 1).

- ...:

  Further arguments to `q` (for instance the current state).

- results_path:

  (optional) The path containing the results directory (default: the
  working directory).

## Value

A list: `action`, the index (or name) of the action with the largest
average value; `values`, the average values; `draws`, the points used.

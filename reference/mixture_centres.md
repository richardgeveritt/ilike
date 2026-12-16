# The states of MCMC chains, as the centres of a mixture of proposals.

Layered adaptive importance sampling: the states of one or more MCMC
chains (an upper layer, from
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md))
become the centres of the components of an importance proposal (the
lower layer), for example
`proposal = mixture(k in 1:K, mvnorm(theta, centres[k, ], S))` in an
algorithm section, with `centres` and `K` given to
[`compile`](https://richardgeveritt.github.io/ilike/reference/compile.md)
through `model_parameter_list`.

## Usage

``` r
mixture_centres(output, variable, burn_in = 0, thin = 1)
```

## Arguments

- output:

  The output of an MCMC run, as
  [`load_mcmc_output`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_output.md)
  gives it, or the directory of its results.

- variable:

  The name of the variable whose states are the centres.

- burn_in:

  (optional) The number of iterations of each chain to leave out at its
  start (default 0).

- thin:

  (optional) Keep every thin-th iteration after the burn-in (default 1).

## Value

A matrix with one row per kept state (chains in turn) and one column per
element of the variable.

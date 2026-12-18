# Load the per-iteration diagnostics of the hmc and nuts moves of an SMC run.

In SMC with MCMC moves, each move of an `hmc` or `nuts` kernel records
the same diagnostics as in MCMC (see
[`load_mcmc_diagnostics`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_diagnostics.md)),
for every particle at every SMC iteration. In ordinary SMC each particle
is the final state of its move, so its row is that of the move's last
transition (with waste-free chains, every stored state has its row).
After the run, `SMC_with_MCMC` warns when transitions in the moves of
the last generation (the ones that made the final sample) diverged,
counting every transition of those moves, not only the last; divergences
in earlier generations, while the tempered target and the tuning change,
are common and are not reported.

## Usage

``` r
load_smc_diagnostics(results_directory, target = NULL)
```

## Arguments

- results_directory:

  The folder in which the results are stored.

- target:

  (optional) The SMC iteration to read, numbered as the Target column of
  [`load_smc_output`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)
  (default: every iteration that holds diagnostics).

## Value

A data frame with one row per stored state of each particle's move (in
ordinary SMC only the final state, with Iteration 1; with waste-free
chains every state): Target, Particle, Iteration, then the diagnostics'
columns (for nuts tree_depth, leapfrog_steps, divergent (logical) and
accept_stat; for hmc leapfrog_steps, accept_stat, energy_error and
divergent).

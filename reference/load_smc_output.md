# Loading SMC output into R memory.

Loading SMC output into R memory.

## Usage

``` r
load_smc_output(
  results_directory,
  ggmcmc = FALSE,
  ggsmc = TRUE,
  ilike.output = TRUE,
  as.mcmc = FALSE,
  as.enk = FALSE,
  which.targets = NULL,
  directory_prefix = "ilike",
  external_log_weights = c(0),
  external_target_parameters = "",
  nesting_level = 0,
  factor = 1,
  wide = FALSE
)
```

## Arguments

- results_directory:

  The folder in which the results are stored.

- ggmcmc:

  (optional) Output in tidy format for plotting in ggmcmc package.

- ggsmc:

  (optional) Output in tidy format for plotting in ggsmc package.

- ilike.output:

  (optional) Output can be processed by ilike,output package (default is
  TRUE). Choosing TRUE for this argument is incompatiable with
  ggmcmc=TRUE, since the two packages require different formatting of
  the output.

- as.mcmc:

  (optional) Output treats particles as different MCMC chains.

- as.enk:

  (optional) Output treats particles as an ensemble. Not needed with
  nesting_level = 1, where the kind of the inner algorithm is found from
  its output.

- which.targets:

  (optional) The indices of the targets to output (defaults to all).

- directory_prefix:

  (optional; for nested output only) The first part of the name of the
  directory within results_directory that contains the results. (default
  is "ilike", giving a directory of results_directory/ilike_smc)

- external_log_weights:

  (optional; for nested output only) The weights of the importance
  points external to the current folder. (default is 1, to be used at
  the top level of nested output)

- external_target_parameters:

  (optional; for nested output only) The parameters of the target
  external to the current folder. (default is "", corresponding to no
  parameters)

- nesting_level:

  (optional; for nested output only) The level of nesting at which to
  extract points. (default is 0, representing the top level of nested
  output)

- factor:

  (optional; for nested output only) The factor from which to extract
  points. (default is 1)

- wide:

  (optional) If TRUE, return one row per point, with one column per
  scalar (named variable_dimension, e.g. theta_1) next to the index
  columns, instead of one row per scalar (default FALSE). Much faster
  for large outputs; ilike_pivot_longer converts it to the long format
  (needed by ggsmc).

## Value

A data frame containing the SMC output. For SMC with MCMC moves, each
row is a particle at its target: the final state of the move that moved
it there (with waste-free chains every state of a chain is a particle),
with its LogWeight; the weights of a target's rows are normalised to sum
to 1. With nesting_level = 1 and a Kalman filter as the factor, each
point is the mean of the filter's state, and the columns whose names
start with Covariance hold its covariance matrix.

With nesting_level = 1 and an inner SMC that chooses its own targets (or
stops early), the inner runs may have different numbers of targets:
Target counts each run's own, TargetParameters gives the value each run
had there, and the rows of a target are those of the outer points
(ExternalIndex) whose run reached it and stored it. A run's last target
is the largest Target of its ExternalIndex.

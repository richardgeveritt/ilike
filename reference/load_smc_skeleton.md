# Load the skeleton of the piecewise-deterministic moves of an SMC run.

In SMC with MCMC moves, a `zig_zag` or `bps` move given
`skeleton = true` records the corners of each particle's path, as in
MCMC (see
[`load_mcmc_skeleton`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_skeleton.md)),
at every SMC iteration that moves the particles. The time is counted
over the particle's runs of the move, and continues through resampling
(a particle's copies share their past).

## Usage

``` r
load_smc_skeleton(results_directory, variable = NULL, target = NULL)
```

## Arguments

- results_directory:

  The folder in which the results are stored.

- variable:

  (optional) The variable whose skeleton to read (default: the first
  recorded).

- target:

  (optional) The SMC iteration to read, numbered as the Target column of
  [`load_smc_output`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)
  (default: every iteration that holds a skeleton).

## Value

A data frame with one row per corner: Target, Particle, Iteration (the
move's stored iteration), Time, Kind ("start", "event" or "end"), then
the position x1, ..., xd and the velocity v1, ..., vd. For a move with a
`transform` the path is straight on the transformed scale, so x and v
are on that scale, and the columns lower1, ..., lowerd and upper1, ...,
upperd give the scale of each element: the log of its distance from a
finite limit, the logit between two, and the element itself with none
(`NaN`: a transform of the whole variable). Where the particles had
different weights while they moved (a step that did not resample),
LogWeight has them, and
[`skeleton_average`](https://richardgeveritt.github.io/ilike/reference/skeleton_average.md)
uses them.

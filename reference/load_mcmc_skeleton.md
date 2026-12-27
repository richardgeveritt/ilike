# Load the skeleton of the piecewise-deterministic moves of an MCMC run.

A `zig_zag` or `bps` move given `skeleton = true` records the corners of
its path: for every stored iteration, the start of its run, each event
(with the velocity after it) and the end. Between corners the path is a
straight line, so time averages along the path (for example the integral
of a function of the parameters divided by the time) can be computed
from these rows.

## Usage

``` r
load_mcmc_skeleton(results_directory, variable = NULL)
```

## Arguments

- results_directory:

  The folder in which the results are stored.

- variable:

  (optional) The variable whose skeleton to read (default: the first
  recorded).

## Value

A data frame with one row per corner: Chain, Iteration (the stored
iteration), Time (the process time, counted over the chain's runs of the
move), Kind ("start", "event" or "end"), then the position x1, ..., xd
and the velocity v1, ..., vd. For a move with a `transform` the path is
straight on the transformed scale, so x and v are on that scale, and the
columns lower1, ..., lowerd and upper1, ..., upperd give the scale of
each element: the log of its distance from a finite limit, the logit
between two, and the element itself with none (`NaN`: a transform of the
whole variable).

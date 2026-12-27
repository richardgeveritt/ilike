# Time averages along the skeleton of a piecewise-deterministic move.

The estimators that PDMP methods are usually given with: the integral of
a function of the position along the path, divided by the time the path
took. Between the corners that
[`load_mcmc_skeleton`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_skeleton.md)
and
[`load_smc_skeleton`](https://richardgeveritt.github.io/ilike/reference/load_smc_skeleton.md)
read, the path is the straight line x + v s, so with no function given
the averages of each coordinate and of its square are computed exactly;
a function is integrated along each piece by Gauss-Legendre quadrature,
which is exact for polynomials of degree up to 2 nodes - 1.

## Usage

``` r
skeleton_average(skeleton, f = NULL, by = NULL, nodes = 5)
```

## Arguments

- skeleton:

  The output of
  [`load_mcmc_skeleton`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_skeleton.md)
  or
  [`load_smc_skeleton`](https://richardgeveritt.github.io/ilike/reference/load_smc_skeleton.md).

- f:

  (optional) A function of the position (a numeric vector of length d),
  returning a number or a numeric vector.

- by:

  (optional) The columns whose groups are averaged separately (default:
  Chain for MCMC, Target for SMC; character(0) for one average over
  everything).

- nodes:

  (optional) The number of Gauss-Legendre nodes per piece, when f is
  given or the move has a transform (default 5).

## Value

Without f, a data frame with the group's columns, Dimension, Mean, SD
and Time (the total time averaged over); with f, a data frame with the
group's columns, Value (the element of f's value: 1, 2, ...), Average
and Time.

## Details

A piece is two consecutive corners of one run of the move (the same
chain, or target and particle, and iteration). The function sees only
the move's variable: within a sequence of moves (the Gibbs zig-zag), the
averages are those of the variables the PDMP moves, as in the Gibbs
zig-zag's estimators. To leave out a burn-in, subset the skeleton first
(for example by Iteration or Time).

For a move with a `transform` the averages, and the position that the
function sees, are on the model's scale; the path is not straight there,
so the averages without a function are by quadrature too.

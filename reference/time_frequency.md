# A time-frequency picture from a filter's particles

The posterior (filtering) mean of the spectral density at each time of a
particle filter whose state gives the spectrum (a model with
`factor obs = local_whittle(...)`): at time \\t\\, \\\sum_i W_t^i
f\_{\theta_t^i}(\omega)\\ over the particles \\\theta_t^i\\ and their
weights, on a grid of frequencies. The filter must have stored its
particles at every time (`PF(..., smc_iterations_to_store = ...)` at
least the number of times).

## Usage

``` r
time_frequency(
  results,
  spectrum,
  frequencies = pi * (1:64)/64,
  index = "i",
  results_path = getwd()
)
```

## Arguments

- results:

  The name of the results folder written by
  [`PF()`](https://richardgeveritt.github.io/ilike/reference/PF.md)
  (read with
  [`load_smc_output()`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)),
  or a data frame that function returned.

- spectrum:

  A function of one particle, given as a named list of its variables
  (vectors), returning its spectral density as a function of the
  frequency: for example `function(p) ar_spectrum(p$a, 1)` or
  `function(p) lorentzian(0.8, p$theta[1], 0.01, 0.04)` (see
  [spectra](https://richardgeveritt.github.io/ilike/reference/spectra.md));
  for several series, a function of the frequency returning the
  cross-spectral matrices as a p x p x (number of frequencies) array.

- frequencies:

  The frequencies, in radians per time step (by default the grid \\\pi
  k/64\\, k = 1..64, that `local_whittle` uses).

- index:

  The name of the time index in `ssm(index = ...)`, read from the stored
  output for the column `Index`.

- results_path:

  Where the results folder is, when `results` is its name (default: the
  working directory).

## Value

A data frame with one row per time and frequency: `Target` (the filter's
step), `Index` (the time index of `ssm(...)`, when recorded),
`Frequency` and `Mean` (the posterior mean of the spectral density). For
a picture, plot `log(Mean)` against `Index` and `Frequency`. For several
series (a `spectrum` returning a p x p x (number of frequencies) array,
as
[`sde_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
does with an `observe` of several rows), one row per time, frequency and
element of the cross-spectral matrix: `Row` and `Column` (which series),
`Mean` its real part and `Imaginary` its imaginary part (the
auto-spectra are the rows with `Row == Column`).

## See also

[spectra](https://richardgeveritt.github.io/ilike/reference/spectra.md),
[`load_smc_output()`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)

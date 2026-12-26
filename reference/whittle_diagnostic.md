# Whether the Whittle approximation is accurate for a model

Maybank, Bojak and Everitt's check: the Whittle likelihood drops the
covariances between the Fourier coefficients of the series, which are
bounded by \\\phi/n\\, with \\\phi = \sum_h \|h\|\\\|\gamma(h)\|\\ and
\\\gamma\\ the autocovariance; they found the Whittle and exact
posteriors close when this is below 1% of the largest value of the
spectrum (in the convention without \\2\pi\\). The ratio is large for
processes whose autocovariance decays slowly (near a unit root, or long
memory) or for short series. It checks the frequency-domain
approximation only: for a nonlinear SDE described by its linearisation,
the linearisation is a separate approximation.

## Usage

``` r
whittle_diagnostic(spectrum, n, threshold = 0.01, grid = 2^14)
```

## Arguments

- spectrum:

  A spectral density, a function of the frequency (as given by
  [`ar_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md),
  [`arma_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
  or
  [`sde_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)).

- n:

  The length of the series.

- threshold:

  The ratio below which the approximation is taken to be accurate (0.01,
  the paper's).

- grid:

  The number of frequencies used to compute the autocovariance.

## Value

A list: `phi`, `ratio` (\\\phi/(2\pi n \max f)\\) and `accurate`
(`ratio < threshold`).

## Details

Evaluate it at a few points of the posterior (its mean, or a sample):
the check depends on the parameters.

## See also

[spectra](https://richardgeveritt.github.io/ilike/reference/spectra.md)

## Examples

``` r
whittle_diagnostic(ar_spectrum(0.5, 1), n = 1000)$ratio   # small
#> [1] 0.001333333
whittle_diagnostic(ar_spectrum(0.99, 1), n = 100)$ratio   # large
#> [1] 0.9949749
```

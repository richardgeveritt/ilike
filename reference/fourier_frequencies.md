# The Fourier frequencies of the periodogram

The frequencies \\\omega_k = 2\pi k/n\\, \\k = 1, \ldots, \lfloor
(n-1)/2 \rfloor\\, in radians per time step, at which
[`periodogram()`](https://richardgeveritt.github.io/ilike/reference/periodogram.md)
gives its ordinates.

## Usage

``` r
fourier_frequencies(n)
```

## Arguments

- n:

  The length of the series.

## Value

A numeric vector.

## See also

[`periodogram()`](https://richardgeveritt.github.io/ilike/reference/periodogram.md)

## Examples

``` r
fourier_frequencies(10)
#> [1] 0.6283185 1.2566371 1.8849556 2.5132741
```

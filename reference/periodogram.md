# The periodogram of a series at the Fourier frequencies

The ordinates the Whittle likelihood compares with a spectral density:
\$\$I_k = \frac{1}{2\pi n}\left\|\sum\_{t=1}^n y_t e^{-i\omega_k
t}\right\|^2, \quad \omega_k = 2\pi k/n,\$\$ for \\k = 1, \ldots,
\lfloor (n-1)/2 \rfloor\\. The zero frequency (which depends only on the
mean) and the Nyquist frequency are left out, so that each ordinate is
approximately exponential with mean \\f(\omega_k)\\, the spectral
density on \\(-\pi, \pi\]\\ whose integral is the variance. For an AR(1)
with coefficient phi and innovation variance s2 it is s2/(2 pi (1 +
phi^2 - 2 phi cos w)). In a model file, `S ~ whittle(f)` then says that
S_k is exponential with mean f_k.

## Usage

``` r
periodogram(y)
```

## Arguments

- y:

  A numeric vector (the series, equally spaced in time).

## Value

A numeric vector of the ordinates, with their frequencies as the
attribute `"frequencies"` (also given by
[`fourier_frequencies()`](https://richardgeveritt.github.io/ilike/reference/fourier_frequencies.md)).

## See also

[`fourier_frequencies()`](https://richardgeveritt.github.io/ilike/reference/fourier_frequencies.md)

## Examples

``` r
y <- as.numeric(arima.sim(list(ar = 0.5), n = 200))
S <- periodogram(y)
head(attr(S, "frequencies"))
#> [1] 0.03141593 0.06283185 0.09424778 0.12566371 0.15707963 0.18849556
```

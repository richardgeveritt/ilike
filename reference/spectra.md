# Spectral densities as functions of the frequency

The spectral densities that the Whittle likelihood uses in model files
(`whittle(ar_spectrum(...))`, `local_whittle(spectrum = ...)`), as R
functions of the frequency \\\omega\\ in radians per time step, on
\\(-\pi, \pi\]\\ and integrating to the variance: for checking a model
([`whittle_diagnostic()`](https://richardgeveritt.github.io/ilike/reference/whittle_diagnostic.md)),
plotting a fitted spectrum, or drawing a time-frequency picture from a
filter's particles.

## Usage

``` r
ar_spectrum(phi, s2)

arma_spectrum(phi, theta, s2)

sde_spectrum(linear, diffusion, observe, noise = 0, time_step = 1)

lorentzian(a, mu, v, c = 0)
```

## Arguments

- phi, theta:

  The autoregressive and moving-average coefficients.

- s2:

  The innovation variance.

- linear, diffusion:

  The matrices A and \\\Sigma\\ of the SDE.

- observe:

  The row H giving the series from the state (a matrix of one row per
  series for several).

- noise:

  The measurement noise's variance (for several series, a number, one
  variance per series, or their covariance matrix).

- time_step:

  The time between observations.

- a, mu, v:

  The peaks' heights, locations and widths (one value per peak).

- c:

  The floor added to the peaks.

## Value

A function of a vector of frequencies, returning the density at each.

## Details

`ar_spectrum(phi, s2)` and `arma_spectrum(phi, theta, s2)`: the series
\\y_t = \sum_j \phi_j y\_{t-j} + \epsilon_t + \sum_j \theta_j
\epsilon\_{t-j}\\, innovations of variance `s2`.
`sde_spectrum(linear, diffusion, observe, noise, time_step)`: the series
\\y_k = H x(k \Delta) + e_k\\, `noise` the variance of \\e_k\\, where
\\dx = A x\\dt + \Sigma\\dW\\ (for a nonlinear SDE near a stable
equilibrium, A is the drift's Jacobian there), sampled every \\\Delta\\:
the exact spectrum of the sampled process (including aliasing), infinite
if it is not stationary. With `observe` a matrix of several rows (one
per series, one column per element of the state), several series are
observed, `noise` is a variance for each (a number, a vector, or a
covariance matrix), and the function returns the cross-spectral density
matrices, a complex array of p x p x (number of frequencies).

`lorentzian(a, mu, v, c)`: peaks \\c + \sum_j a_j / (1 + (\omega -
\mu_j)^2 / v_j)\\, as `lorentzian(...)` in `local_whittle`.

## See also

[`whittle_diagnostic()`](https://richardgeveritt.github.io/ilike/reference/whittle_diagnostic.md),
[`periodogram()`](https://richardgeveritt.github.io/ilike/reference/periodogram.md)

## Examples

``` r
f <- ar_spectrum(0.5, 1)
f(c(0, pi/2, pi))
#> [1] 0.63661977 0.12732395 0.07073553
# an Ornstein-Uhlenbeck process observed every 0.1 is an AR(1) with phi = exp(-0.1)
g <- sde_spectrum(-1, sqrt(2), 1, time_step = 0.1)
g(1) / ar_spectrum(exp(-0.1), 1 - exp(-0.2))(1)
#> [1] 1
```

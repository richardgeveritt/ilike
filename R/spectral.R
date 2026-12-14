# Spectral helpers for the Whittle likelihood (state-space.md Q13, WH):
# the periodogram ordinates that `S ~ whittle(f)` takes as data, and their
# frequencies.

#' The periodogram of a series at the Fourier frequencies
#'
#' The ordinates the Whittle likelihood compares with a spectral density:
#' \deqn{I_k = \frac{1}{2\pi n}\left|\sum_{t=1}^n y_t e^{-i\omega_k t}\right|^2,
#' \quad \omega_k = 2\pi k/n,}{I_k = |sum_t y_t exp(-i w_k t)|^2/(2 pi n), w_k = 2 pi k/n,}
#' for \eqn{k = 1, \ldots, \lfloor (n-1)/2 \rfloor}{k = 1, ..., floor((n-1)/2)}.
#' The zero frequency (which depends only on the mean) and the Nyquist
#' frequency are left out, so that each ordinate is approximately exponential
#' with mean \eqn{f(\omega_k)}{f(w_k)}, the spectral density on
#' \eqn{(-\pi, \pi]}{(-pi, pi]} whose integral is the variance. For an
#' AR(1) with coefficient phi and innovation variance s2 it is
#' s2/(2 pi (1 + phi^2 - 2 phi cos w)). In a model file, `S ~ whittle(f)`
#' then says that S_k is exponential with mean f_k.
#'
#' @param y A numeric vector (the series, equally spaced in time).
#' @return A numeric vector of the ordinates, with their frequencies as the
#'   attribute `"frequencies"` (also given by [fourier_frequencies()]).
#' @examples
#' y <- as.numeric(arima.sim(list(ar = 0.5), n = 200))
#' S <- periodogram(y)
#' head(attr(S, "frequencies"))
#' @seealso [fourier_frequencies()]
#' @export
periodogram = function(y)
{
  y = as.numeric(y)
  n = length(y)
  if (n < 3)
    stop("periodogram: the series has ", n, " values; at least 3 are needed.")
  if (any(!is.finite(y)))
    stop("periodogram: the series has missing or infinite values.")
  m = floor((n - 1)/2)
  I = (Mod(stats::fft(y))^2/(2*pi*n))[1 + seq_len(m)]
  attr(I, "frequencies") = fourier_frequencies(n)
  I
}

#' The Fourier frequencies of the periodogram
#'
#' The frequencies \eqn{\omega_k = 2\pi k/n}{w_k = 2 pi k/n},
#' \eqn{k = 1, \ldots, \lfloor (n-1)/2 \rfloor}{k = 1, ..., floor((n-1)/2)},
#' in radians per time step, at which [periodogram()] gives its ordinates.
#'
#' @param n The length of the series.
#' @return A numeric vector.
#' @examples
#' fourier_frequencies(10)
#' @seealso [periodogram()]
#' @export
fourier_frequencies = function(n)
{
  n = as.integer(n)
  if ((length(n) != 1) || is.na(n) || (n < 3))
    stop("fourier_frequencies: n is the length of the series, at least 3.")
  2*pi*seq_len(floor((n - 1)/2))/n
}

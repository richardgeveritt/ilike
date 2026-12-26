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

#' Spectral densities as functions of the frequency
#'
#' The spectral densities that the Whittle likelihood uses in model files
#' (`whittle(ar_spectrum(...))`, `local_whittle(spectrum = ...)`), as R functions
#' of the frequency \eqn{\omega}{w} in radians per time step, on
#' \eqn{(-\pi, \pi]}{(-pi, pi]} and integrating to the variance: for checking
#' a model ([whittle_diagnostic()]), plotting a fitted spectrum, or drawing a
#' time-frequency picture from a filter's particles.
#'
#' `ar_spectrum(phi, s2)` and `arma_spectrum(phi, theta, s2)`: the series
#' \eqn{y_t = \sum_j \phi_j y_{t-j} + \epsilon_t + \sum_j \theta_j \epsilon_{t-j}}{y_t = sum_j phi_j y_{t-j} + e_t + sum_j theta_j e_{t-j}},
#' innovations of variance `s2`. `sde_spectrum(linear, diffusion, observe,
#' noise, time_step)`: the series \eqn{y_k = H x(k \Delta) + e_k}{y_k = H x(k dt) + e_k}, `noise` the
#' variance of \eqn{e_k}{e_k}, where \eqn{dx = A x\,dt + \Sigma\,dW}{dx = A x dt + Sigma dW}
#' (for a nonlinear SDE near a stable equilibrium, A is the drift's Jacobian
#' there), sampled every \eqn{\Delta}{dt}: the exact spectrum of the sampled
#' process (including aliasing), infinite if it is not stationary. With
#' `observe` a matrix of several rows (one per series, one column per element
#' of the state), several series are observed, `noise` is a variance for each
#' (a number, a vector, or a covariance matrix), and the function returns
#' the cross-spectral density matrices, a complex array of p x p x (number of
#' frequencies).
#'
#' @param phi,theta The autoregressive and moving-average coefficients.
#' @param s2 The innovation variance.
#' @param linear,diffusion The matrices A and \eqn{\Sigma}{Sigma} of the SDE.
#' @param observe The row H giving the series from the state (a matrix of one
#'   row per series for several).
#' @param noise The measurement noise's variance (for several series, a
#'   number, one variance per series, or their covariance matrix).
#' @param time_step The time between observations.
#' @return A function of a vector of frequencies, returning the density at each.
#' @examples
#' f <- ar_spectrum(0.5, 1)
#' f(c(0, pi/2, pi))
#' # an Ornstein-Uhlenbeck process observed every 0.1 is an AR(1) with phi = exp(-0.1)
#' g <- sde_spectrum(-1, sqrt(2), 1, time_step = 0.1)
#' g(1) / ar_spectrum(exp(-0.1), 1 - exp(-0.2))(1)
#' @seealso [whittle_diagnostic()], [periodogram()]
#' @name spectra
NULL

#' @rdname spectra
#' @export
ar_spectrum = function(phi, s2)
  arma_spectrum(phi, numeric(0), s2)

#' @rdname spectra
#' @export
arma_spectrum = function(phi, theta, s2)
{
  phi = as.numeric(phi); theta = as.numeric(theta); s2 = as.numeric(s2)
  function(omega) sapply(omega, function(w)
    s2*Mod(1 + sum(theta*exp(-1i*seq_along(theta)*w)))^2/(2*pi*Mod(1 - sum(phi*exp(-1i*seq_along(phi)*w)))^2))
}

#' @rdname spectra
#' @export
sde_spectrum = function(linear, diffusion, observe, noise = 0, time_step = 1)
{
  A = as.matrix(linear); S = as.matrix(diffusion); H = as.matrix(observe); R = as.matrix(noise)
  # several series: observe has one row per series and one column per state element
  if ((nrow(H) > 1) && (ncol(H) == nrow(A)))
    return(function(omega) sampled_sde_spectrum_matrix_cpp(as.numeric(omega), A, S, H, R, as.numeric(time_step)))
  function(omega) as.numeric(sampled_sde_spectrum_cpp(as.numeric(omega), A, S, H, R, as.numeric(time_step)))
}

#' Whether the Whittle approximation is accurate for a model
#'
#' Maybank, Bojak and Everitt's check: the Whittle likelihood drops the
#' covariances between the Fourier coefficients of the series, which are
#' bounded by \eqn{\phi/n}{phi/n}, with \eqn{\phi = \sum_h |h|\,|\gamma(h)|}{phi = sum_h |h| |gamma(h)|}
#' and \eqn{\gamma}{gamma} the autocovariance; they found the Whittle and exact
#' posteriors close when this is below 1% of the largest value of the
#' spectrum (in the convention without \eqn{2\pi}{2 pi}). The ratio is large for
#' processes whose autocovariance decays slowly (near a unit root, or long
#' memory) or for short series. It checks the frequency-domain approximation
#' only: for a nonlinear SDE described by its linearisation, the
#' linearisation is a separate approximation.
#'
#' Evaluate it at a few points of the posterior (its mean, or a sample): the
#' check depends on the parameters.
#'
#' @param spectrum A spectral density, a function of the frequency (as given
#'   by [ar_spectrum()], [arma_spectrum()] or [sde_spectrum()]).
#' @param n The length of the series.
#' @param threshold The ratio below which the approximation is taken to be
#'   accurate (0.01, the paper's).
#' @param grid The number of frequencies used to compute the autocovariance.
#' @return A list: `phi`, `ratio` (\eqn{\phi/(2\pi n \max f)}{phi/(2 pi n max f)}) and `accurate`
#'   (`ratio < threshold`).
#' @examples
#' whittle_diagnostic(ar_spectrum(0.5, 1), n = 1000)$ratio   # small
#' whittle_diagnostic(ar_spectrum(0.99, 1), n = 100)$ratio   # large
#' @seealso [spectra]
#' @export
whittle_diagnostic = function(spectrum, n, threshold = 0.01, grid = 2^14)
{
  if (!is.function(spectrum))
    stop("whittle_diagnostic: spectrum is a function of the frequency, such as ar_spectrum(phi, s2).")
  # gamma(h) = int_{-pi}^{pi} f(w) e^{iwh} dw, by the rectangle rule on a periodic grid (one inverse FFT;
  # f is even, so f(2 pi - w) = f(w))
  w = 2*pi*(seq_len(grid) - 1)/grid
  f = spectrum(pmin(w, 2*pi - w))
  if (any(!is.finite(f)) || any(f < 0))
    stop("whittle_diagnostic: the spectrum is not finite and non-negative at every frequency (a process that is not stationary?).")
  h = seq_len(grid/2 - 1)
  gamma = (2*pi/grid)*Re(stats::fft(f, inverse = TRUE))[h + 1]
  phi = 2*sum(h*abs(gamma))
  ratio = phi/(2*pi*n*max(f))
  list(phi = phi, ratio = ratio, accurate = ratio < threshold)
}

#' @rdname spectra
#' @param a,mu,v The peaks' heights, locations and widths (one value per peak).
#' @param c The floor added to the peaks.
#' @details `lorentzian(a, mu, v, c)`: peaks
#'   \eqn{c + \sum_j a_j / (1 + (\omega - \mu_j)^2 / v_j)}{c + sum_j a_j/(1 + (w - mu_j)^2/v_j)},
#'   as `lorentzian(...)` in `local_whittle`.
#' @export
lorentzian = function(a, mu, v, c = 0)
{
  a = as.numeric(a); mu = as.numeric(mu); v = as.numeric(v)
  if ((length(a) != length(mu)) || (length(a) != length(v)))
    stop("lorentzian(a, mu, v, c): a, mu and v have one value per peak, so the same length.")
  function(omega) c + rowSums(matrix(sapply(seq_along(a), function(j) a[j]/(1 + (omega - mu[j])^2/v[j])), nrow = length(omega)))
}

#' A time-frequency picture from a filter's particles
#'
#' The posterior (filtering) mean of the spectral density at each time of a
#' particle filter whose state gives the spectrum (a model with
#' `factor obs = local_whittle(...)`): at time \eqn{t},
#' \eqn{\sum_i W_t^i f_{\theta_t^i}(\omega)}{sum_i W_t^i f(w; theta_t^i)} over the
#' particles \eqn{\theta_t^i}{theta_t^i} and their weights, on a grid of frequencies.
#' The filter must have stored its particles at every time
#' (`PF(..., smc_iterations_to_store = ...)` at least the number of times).
#'
#' @param results The name of the results folder written by [PF()] (read
#'   with [load_smc_output()]), or a data frame that function returned.
#' @param spectrum A function of one particle, given as a named list of its
#'   variables (vectors), returning its spectral density as a function of the
#'   frequency: for example `function(p) ar_spectrum(p$a, 1)` or
#'   `function(p) lorentzian(0.8, p$theta[1], 0.01, 0.04)` (see [spectra]); for
#'   several series, a function of the frequency returning the cross-spectral
#'   matrices as a p x p x (number of frequencies) array.
#' @param frequencies The frequencies, in radians per time step (by default
#'   the grid \eqn{\pi k/64}{pi k/64}, k = 1..64, that `local_whittle` uses).
#' @param index The name of the time index in `ssm(index = ...)`, read from the stored output for the column `Index`.
#' @param results_path Where the results folder is, when `results` is its name (default: the working directory).
#' @return A data frame with one row per time and frequency: `Target` (the
#'   filter's step), `Index` (the time index of `ssm(...)`, when recorded),
#'   `Frequency` and `Mean` (the posterior mean of the spectral density). For a
#'   picture, plot `log(Mean)` against `Index` and `Frequency`. For several
#'   series (a `spectrum` returning a p x p x (number of frequencies) array, as
#'   [sde_spectrum()] does with an `observe` of several rows), one row per time,
#'   frequency and element of the cross-spectral matrix: `Row` and `Column`
#'   (which series), `Mean` its real part and `Imaginary` its imaginary part
#'   (the auto-spectra are the rows with `Row == Column`).
#' @seealso [spectra], [load_smc_output()]
#' @export
time_frequency = function(results, spectrum, frequencies = pi*(1:64)/64, index = "i", results_path = getwd())
{
  if (!is.function(spectrum))
    stop("time_frequency: spectrum is a function of a particle (a named list of its variables) returning a spectral density, ",
         "e.g. function(p) ar_spectrum(p$a, 1).")
  # (the folder as given if it is there, else under results_path, as thompson_sampling() reads its results)
  o = if (is.character(results)) load_smc_output(if (dir.exists(results)) results else file.path(results_path, results)) else results
  needed = c("Target", "Particle", "LogWeight", "ParameterName", "Dimension", "Value")
  if (!is.data.frame(o) || !all(needed %in% names(o)))
    stop("time_frequency: results is the name of a particle filter's results folder, or the data frame load_smc_output() gives.")
  frequencies = as.numeric(frequencies)
  targets = sort(unique(o$Target))
  pieces = lapply(targets, function(t) {
    s = o[o$Target == t, ]
    # (each particle's final state, with its weight: the last stored iteration)
    if ("Iteration" %in% names(s))
      s = s[s$Iteration == max(s$Iteration), ]
    s = s[order(s$Particle, s$ParameterName, s$Dimension), ]
    particles = sort(unique(s$Particle))
    variables = unique(s$ParameterName)
    values = lapply(variables, function(v) {
      sv = s[s$ParameterName == v, ]
      matrix(sv$Value, nrow = length(particles), byrow = TRUE)
    })
    names(values) = variables
    lw = s$LogWeight[!duplicated(s$Particle)]
    w = exp(lw - max(lw))
    w = w/sum(w)
    # one series: a vector of values; several (a spectrum of p series, such as
    # sde_spectrum(...) with observe of several rows gives): a p x p x K array
    mean = NULL
    for (j in seq_along(particles))
      if (w[j] > 0)
      {
        f = spectrum(lapply(values, function(m) m[j, ]))
        if (!is.function(f))
          stop("time_frequency: spectrum(p) returns a function of the frequency (such as ar_spectrum(...) gives).")
        v = f(frequencies)
        v = if (length(dim(v)) == 3) v else as.numeric(v)
        if ((length(dim(v)) == 3) && (dim(v)[3] != length(frequencies)))
          stop("time_frequency: a spectrum of several series returns a p x p x (number of frequencies) array.")
        mean = if (is.null(mean)) w[j]*v else mean + w[j]*v
      }
    time_index = NA_real_
    if ("TargetParameters" %in% names(s))
    {
      found = regmatches(s$TargetParameters[1], regexpr(paste0("(^|;)", index, "=[^;]*"), s$TargetParameters[1]))
      if (length(found) == 1) time_index = as.numeric(sub(paste0("^;?", index, "="), "", found))
    }
    if (length(dim(mean)) != 3)
      return(data.frame(Target = t, Index = time_index, Frequency = frequencies, Mean = mean))
    # several series: one row per frequency and element (Row, Column) of the
    # cross-spectral matrix, its real part in Mean and its imaginary part in Imaginary
    p = dim(mean)[1]
    g = expand.grid(Row = 1:p, Column = 1:p, k = seq_along(frequencies))
    m = mean[cbind(g$Row, g$Column, g$k)]
    data.frame(Target = t, Index = time_index, Frequency = frequencies[g$k], Row = g$Row, Column = g$Column,
               Mean = Re(m), Imaginary = Im(m))
  })
  do.call(rbind, pieces)
}

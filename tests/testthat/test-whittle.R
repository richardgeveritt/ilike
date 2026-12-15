# (WH, dev/algorithms/state-space.md Q13) The Whittle likelihood in the language:
# y ~ whittle(ar_spectrum(phi, s2)) or whittle(arma_spectrum(phi, theta, s2)) for a series y, and
# S ~ whittle(f) or whittle(f, w) for periodogram ordinates S and the spectral density f at their
# frequencies; periodogram() and fourier_frequencies() in R.

whittle_vector = function(x) paste0("[", paste(format(x, digits = 17), collapse = ", "), "]")

whittle_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

# the ARMA spectral density s2 |theta(e^{-iw})|^2/(2 pi |phi(e^{-iw})|^2)
whittle_arma_f = function(phi, theta, s2)
  function(w) sapply(w, function(x) s2*Mod(1 + sum(theta*exp(-1i*seq_along(theta)*x)))^2/
                                     (2*pi*Mod(1 - sum(phi*exp(-1i*seq_along(phi)*x)))^2))

# the series form's value: -(n/2) log 2 pi - sum_k c_k [log 2 pi f_k + I_k/f_k], k = 1..floor(n/2),
# c_k = 1/2 at the Nyquist frequency of an even n
whittle_series_reference = function(y, f)
{
  n = length(y)
  k = seq_len(floor(n/2))
  I = (Mod(stats::fft(y))^2/(2*pi*n))[k + 1]
  fk = f(2*pi*k/n)
  c = ifelse(2*k == n, 0.5, 1)
  -n/2*log(2*pi) - sum(c*(log(2*pi*fk) + I/fk))
}

whittle_difference = function(g, x, h = 1e-6)
  sapply(seq_along(x), function(j) { e = replace(0*x, j, h); (g(x + e) - g(x - e))/(2*h) })

set.seed(7)
whittle_y = as.numeric(stats::arima.sim(list(ar = c(0.5, -0.3)), n = 40))

test_that("periodogram() and fourier_frequencies(): the ordinates at 2 pi k/n, k = 1..floor((n-1)/2)", {
  for (n in c(9, 10))
  {
    y = whittle_y[1:n]
    S = ilike::periodogram(y)
    m = floor((n - 1)/2)
    direct = sapply(1:m, function(k) Mod(sum(y*exp(-1i*(2*pi*k/n)*(1:n))))^2/(2*pi*n))
    expect_equal(as.numeric(S), direct, tolerance = 1e-12)
    expect_equal(attr(S, "frequencies"), 2*pi*(1:m)/n)
    expect_equal(ilike::fourier_frequencies(n), 2*pi*(1:m)/n)
  }
  expect_error(ilike::periodogram(c(1, 2)), "at least 3")
  expect_error(ilike::periodogram(c(1, NA, 2, 3)), "missing")
})

test_that("y ~ whittle(ar_spectrum(phi, s2)) and whittle(arma_spectrum(…)): the value and its gradient", {
  f = whittle_file(c(paste("data { y =", whittle_vector(whittle_y), "}"),
                     "model {", "  phi ~ mvnorm([0, 0], diag(2))", "  s2 ~ gamma(2, 1)",
                     "  y ~ whittle(ar_spectrum(phi, s2))", "}"))
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  P = list(phi = c(0.4, -0.2), s2 = 1.3)
  lik = function(phi, s2) whittle_series_reference(whittle_y, whittle_arma_f(phi, numeric(0), s2))
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P$phi, P$s2), tolerance = 1e-10)
  # the whole target: the priors add to it
  expect_equal(ilike::evaluate_log(r, parameters = P) - ilike::evaluate_log(r, parameters = P, index = 1L), lik(P$phi, P$s2),
               tolerance = 1e-10)
  g_phi = as.vector(ilike:::evaluate_gradient_log(r, P, "phi", index = 2L))
  expect_equal(g_phi, whittle_difference(function(x) lik(x, P$s2), P$phi), tolerance = 1e-6)
  g_s2 = as.vector(ilike:::evaluate_gradient_log(r, P, "s2", index = 2L))
  expect_equal(g_s2, whittle_difference(function(x) lik(P$phi, x), P$s2), tolerance = 1e-6)
  # an odd length (no Nyquist ordinate), and the ARMA form with scalar coefficients
  y = whittle_y[1:39]
  f2 = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                      "model {", "  phi ~ norm(0, 1)", "  theta ~ norm(0, 1)", "  s2 ~ gamma(2, 1)",
                      "  y ~ whittle(arma_spectrum(phi, theta, s2))", "}"))
  on.exit(unlink(f2), add = TRUE)
  r2 = ilike::compile(f2)
  Q = list(phi = 0.5, theta = 0.3, s2 = 0.8)
  lik2 = function(phi, theta, s2) whittle_series_reference(y, whittle_arma_f(phi, theta, s2))
  expect_equal(ilike::evaluate_log(r2, parameters = Q, index = 2L), lik2(Q$phi, Q$theta, Q$s2), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r2, Q, "theta", index = 2L)),
               whittle_difference(function(x) lik2(Q$phi, x, Q$s2), Q$theta), tolerance = 1e-6)
  # outside the support: a non-positive variance
  expect_equal(ilike::evaluate_log(r2, parameters = list(phi = 0.5, theta = 0.3, s2 = -1), index = 2L), -Inf)
})

test_that("S ~ whittle(f) and whittle(f, w): exponential ordinates with mean f, the gradient through f; refusals", {
  S = ilike::periodogram(whittle_y)
  w = attr(S, "frequencies")
  # a spectrum written as a vector expression (here noise of a known shape g plus white noise): value and gradient
  g = 1/(1.25 - cos(w))
  lines = c(paste("data { S =", whittle_vector(as.numeric(S)), "; g =", whittle_vector(g), "}"),
            "model {", "  s2 ~ gamma(2, 1)", "  c0 ~ gamma(2, 1)", "  S ~ whittle(s2 * g + c0)", "}")
  f = whittle_file(lines)
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  P = list(s2 = 1.1, c0 = 0.2)
  lik = function(s2, c0) { fk = s2*g + c0; sum(-log(fk) - as.numeric(S)/fk) }
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P$s2, P$c0), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "s2", index = 2L)),
               whittle_difference(function(x) lik(x, P$c0), P$s2), tolerance = 1e-6)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "c0", index = 2L)),
               whittle_difference(function(x) lik(P$s2, x), P$c0), tolerance = 1e-6)
  # a weight tempers the term
  f2 = whittle_file(sub("whittle(s2 * g + c0)", "whittle(s2 * g + c0, 0.5)", lines, fixed = TRUE))
  on.exit(unlink(f2), add = TRUE)
  expect_equal(ilike::evaluate_log(ilike::compile(f2), parameters = P, index = 2L), 0.5*lik(P$s2, P$c0), tolerance = 1e-10)
  # any spectral density from a C++ node (the value; no gradient through it)
  f3 = whittle_file(c(paste("data { S =", whittle_vector(as.numeric(S)), "; w =", whittle_vector(w), "}"),
                      "model {", "  phi ~ unif(-1, 1)", "  s2 ~ gamma(2, 1)", "  f <- cpp::ar1_spectrum(phi, s2, w)", "  S ~ whittle(f)", "}",
                      "cpp {", "arma::mat ar1_spectrum(const arma::mat &phi, const arma::mat &s2, const arma::mat &w) {",
                      "  return s2(0) / (2.0 * M_PI * (1.0 + phi(0) * phi(0) - 2.0 * phi(0) * arma::cos(w))); }", "}"))
  on.exit(unlink(f3), add = TRUE)
  r3 = ilike::compile(f3)
  Q = list(phi = 0.3, s2 = 1.1)
  fk = whittle_arma_f(Q$phi, numeric(0), Q$s2)(w)
  expect_equal(ilike::evaluate_log(r3, parameters = Q, index = 2L), sum(-log(fk) - as.numeric(S)/fk), tolerance = 1e-10)
  expect_error(ilike:::evaluate_gradient_log(r3, Q, "phi", index = 2L), "Gradients are not available")
  # a spectrum of the wrong length
  f4 = whittle_file(c(paste("data { S =", whittle_vector(as.numeric(S)), "; g =", whittle_vector(g[-1]), "}"),
                      "model {", "  s2 ~ gamma(2, 1)", "  S ~ whittle(s2 * g)", "}"))
  on.exit(unlink(f4), add = TRUE)
  expect_error(ilike::evaluate_log(ilike::compile(f4), parameters = list(s2 = 1), index = 2L), "lengths must be equal")
  # the target must be data; the spectrum's arguments
  f5 = whittle_file(c("data { y = [1, 2, 3, 4] }", "model {", "  s2 ~ gamma(2, 1)", "  z ~ whittle(ar_spectrum(0.5, s2))", "}"))
  on.exit(unlink(f5), add = TRUE)
  expect_error(ilike::compile(f5), "must be data")
  f6 = whittle_file(c("data { y = [1, 2, 3, 4] }", "model {", "  s2 ~ gamma(2, 1)", "  y ~ whittle(ar_spectrum(s2))", "}"))
  on.exit(unlink(f6), add = TRUE)
  expect_error(ilike::compile(f6), "ar_spectrum takes")
})

# One long run: on a stationary AR(2), the Whittle log-likelihood is within O(1) of the exact Gaussian
# log-likelihood (here per observation within 0.01), and the posterior under Whittle agrees with the exact
# maximum likelihood estimate.
test_that("on an AR(2), the Whittle likelihood approaches the exact Gaussian likelihood", {
  skip_on_cran()
  set.seed(11)
  n = 1000
  phi = c(0.6, -0.3)
  y = as.numeric(stats::arima.sim(list(ar = phi), n = n))
  exact = function(phi, s2)
  {
    rho = stats::ARMAacf(ar = phi, lag.max = n - 1)
    gamma0 = s2/(1 - sum(phi*rho[2:3]))
    L = chol(stats::toeplitz(gamma0*rho))
    z = backsolve(L, y, transpose = TRUE)
    -n/2*log(2*pi) - sum(log(diag(L))) - 0.5*sum(z^2)
  }
  f = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                     "model {", "  phi ~ mvnorm([0, 0], diag(2))", "  s2 ~ gamma(2, 1)",
                     "  y ~ whittle(ar_spectrum(phi, s2))", "}",
                     "algorithm mcmc {", "  move m1 = metropolis(mvnorm_rw(phi, diag(2), scale = 0.04))",
                     "  move m2 = metropolis(norm_rw(s2, 0.06))", "  termination = iterations(10000)", "}"))
  on.exit(unlink(c(f, "whittle_ar2"), recursive = TRUE), add = TRUE)
  r = ilike::compile(f)
  for (P in list(list(phi = phi, s2 = 1), list(phi = c(0.4, -0.1), s2 = 1.3)))
    expect_lt(abs(ilike::evaluate_log(r, parameters = P, index = 2L) - exact(P$phi, P$s2))/n, 0.01)
  ilike::MCMC(r, results_name = "whittle_ar2", seed = 3, initial_values = list(list(phi = c(0, 0), s2 = 1)))
  out = ilike::load_mcmc_output("whittle_ar2")
  out = out[out$Iteration > 2000, ]
  mle = stats::arima(y, order = c(2, 0, 0), include.mean = FALSE, method = "ML")
  expect_lt(abs(mean(out$Value[out$ParameterName == "phi" & out$Dimension == 1]) - mle$coef[1]), 0.03)
  expect_lt(abs(mean(out$Value[out$ParameterName == "phi" & out$Dimension == 2]) - mle$coef[2]), 0.03)
  expect_lt(abs(mean(out$Value[out$ParameterName == "s2"]) - mle$sigma2), 0.1)
})

# (WH stage 3) sde_spectrum: the spectrum of a linear SDE observed every dt (exact for the sampled process);
# whittle_diagnostic: Maybank, Bojak & Everitt's check phi/n against the spectrum's maximum.

# a 2-D stable SDE (a damped oscillator) observed through its first element with noise: the autocovariance
# of the sampled series, H e^{A dt h} P H' (+ R at h = 0), P the stationary covariance (A P + P A' + Q = 0)
whittle_oscillator = list(A = matrix(c(0, -2, 1, -0.5), 2, 2), S = diag(c(0.3, 0.7)), H = c(1, 0), R = 0.05, dt = 0.2)
whittle_oscillator_acv = function(m, lags)
{
  Q = m$S %*% t(m$S)
  d = nrow(m$A)
  P = matrix(-solve(kronecker(diag(d), m$A) + kronecker(m$A, diag(d)), as.vector(Q)), d, d)
  e = eigen(m$A)
  sapply(lags, function(h) {
    E = Re(e$vectors %*% diag(exp(e$values*m$dt*h)) %*% solve(e$vectors))
    as.numeric(t(m$H) %*% E %*% P %*% m$H) + (h == 0)*m$R
  })
}

test_that("sde_spectrum: an OU process is an AR(1); a 2-D SDE's spectrum gives its autocovariance; the diagnostic", {
  a = 1.3; s = 0.8; dt = 0.25
  phi = exp(-a*dt); s2 = s^2*(1 - exp(-2*a*dt))/(2*a)
  w = seq(0.01, pi, length = 50)
  expect_equal(ilike::sde_spectrum(-a, s, 1, time_step = dt)(w), ilike::ar_spectrum(phi, s2)(w), tolerance = 1e-10)
  expect_equal(ilike::sde_spectrum(-a, s, 1, noise = 0.3, time_step = dt)(w), ilike::ar_spectrum(phi, s2)(w) + 0.3/(2*pi), tolerance = 1e-10)
  # the 2-D oscillator: the autocovariance from the spectrum (an inverse FFT) against the closed form
  m = whittle_oscillator
  f = ilike::sde_spectrum(m$A, m$S, m$H, m$R, m$dt)
  N = 4096
  g = f(pmin(2*pi*(0:(N - 1))/N, 2*pi - 2*pi*(0:(N - 1))/N))
  acv = (2*pi/N)*Re(stats::fft(g, inverse = TRUE))[1:6]
  expect_equal(acv, whittle_oscillator_acv(m, 0:5), tolerance = 1e-8)
  # not stationary: infinite
  expect_true(all(is.infinite(ilike::sde_spectrum(0.1, 1, 1)(w))))
  # the diagnostic: for an AR(1), gamma(h) = phi^|h|/(1 - phi^2), so phi = 2 sum h phi^h/(1 - phi^2) =
  # 2 phi/((1 - phi)^2 (1 - phi^2)), and the largest value of the spectrum (without 2 pi) is 1/(1 - phi)^2
  d = ilike::whittle_diagnostic(ilike::ar_spectrum(0.5, 1), n = 1000)
  expect_equal(d$phi, 2*0.5/(0.25*0.75), tolerance = 1e-8)
  expect_equal(d$ratio, d$phi/(1000*4), tolerance = 1e-8)
  expect_true(d$accurate)
  expect_false(ilike::whittle_diagnostic(ilike::ar_spectrum(0.98, 1), n = 100)$accurate)
  expect_error(ilike::whittle_diagnostic(ilike::sde_spectrum(0.1, 1, 1), n = 100), "not stationary")
})

test_that("y ~ whittle(sde_spectrum(…)) and local_whittle(spectrum = sde_spectrum(…)): values, gradients by differences", {
  y = whittle_y
  f = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                     "model {", "  a ~ gamma(2, 1)", "  s ~ gamma(2, 1)",
                     "  y ~ whittle(sde_spectrum(linear = -a, diffusion = s, observe = 1, noise = 0.1, time_step = 0.5))", "}"))
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  lik = function(a, s) whittle_series_reference(y, function(w) ilike::sde_spectrum(-a, s, 1, 0.1, 0.5)(w))
  P = list(a = 1.2, s = 0.9)
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P$a, P$s), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "a", index = 2L)),
               whittle_difference(function(x) lik(x, P$s), P$a), tolerance = 1e-5)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "s", index = 2L)),
               whittle_difference(function(x) lik(P$a, x), P$s), tolerance = 1e-5)
  # an unstable drift: zero likelihood
  expect_equal(ilike::evaluate_log(r, parameters = list(a = -0.5, s = 0.9), index = 2L), -Inf)
  # a 2-D state, positional arguments, matrices from parameters
  f2 = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                      "model {", "  k ~ gamma(2, 1)", "  y ~ whittle(sde_spectrum([[0, 1], [-k, -0.5]], [[0.3, 0], [0, 0.7]], [1, 0], 0.05, 0.2))", "}"))
  on.exit(unlink(f2), add = TRUE)
  m = whittle_oscillator
  expect_equal(ilike::evaluate_log(ilike::compile(f2), parameters = list(k = 2), index = 2L),
               whittle_series_reference(y, ilike::sde_spectrum(m$A, m$S, m$H, m$R, m$dt)), tolerance = 1e-10)
  # missing arguments
  f3 = whittle_file(c(paste("data { y =", whittle_vector(y), "}"), "model {", "  s ~ gamma(2, 1)",
                      "  y ~ whittle(sde_spectrum(linear = -1, diffusion = s))", "}"))
  on.exit(unlink(f3), add = TRUE)
  expect_error(ilike::compile(f3), "are needed")
  # in a filter: the OU spectrum gives the AR(1) filter's log-likelihood exactly
  run = function(spectrum)
  {
    g = whittle_file(c(paste("data { y =", whittle_vector(y), "}"), "model {", "  b ~ norm(0, 0.3)",
                       "  transition b = linear_gaussian(1, 0.001)",
                       paste0("  factor obs = local_whittle(data = y, spectrum = ", spectrum, ", frequencies = 8, hop = 2)"),
                       "  time = ssm(index = i, first_index = 0, last_index = 19, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)",
                       "}"))
    on.exit(unlink(g), add = TRUE)
    suppressMessages(ilike::PF(ilike::compile(g), number_of_particles = 50, seed = 4))
  }
  # (the decay rate a = exp(b) on a log scale: with a < 0 the SDE is not stationary, its likelihood zero)
  expect_equal(run("sde_spectrum(-exp(b), 1, 1, 0, 0.5)"),
               run("ar_spectrum(exp(-0.5 * exp(b)), (1 - exp(-exp(b))) / (2 * exp(b)))"), tolerance = 1e-8)
})

# One long run: a damped oscillator observed with noise, 1000 values: the Whittle log-likelihood with the
# sampled SDE's spectrum is within 0.01 per observation of the exact Gaussian log-likelihood, at the truth
# and away from it. (Its error changes by only about 0.09 between k = 1.8 and 2.2, while whittle_diagnostic,
# with a ratio of 0.025, would ask for about 2500 values: the check is conservative here.)
test_that("on a linear SDE observed with noise, Whittle with sde_spectrum approaches the exact likelihood", {
  skip_on_cran()
  set.seed(5)
  n = 1000
  m = whittle_oscillator
  gamma = whittle_oscillator_acv(m, 0:(n - 1))
  y = as.numeric(t(chol(stats::toeplitz(gamma))) %*% rnorm(n))
  exact = function(k)
  {
    mk = m; mk$A[2, 1] = -k
    L = chol(stats::toeplitz(whittle_oscillator_acv(mk, 0:(n - 1))))
    z = backsolve(L, y, transpose = TRUE)
    -n/2*log(2*pi) - sum(log(diag(L))) - 0.5*sum(z^2)
  }
  f = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                     "model {", "  k ~ gamma(2, 1)", "  y ~ whittle(sde_spectrum([[0, 1], [-k, -0.5]], [[0.3, 0], [0, 0.7]], [1, 0], 0.05, 0.2))", "}"))
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  for (k in c(2, 3))
    expect_lt(abs(ilike::evaluate_log(r, parameters = list(k = k), index = 2L) - exact(k))/n, 0.01)
})

test_that("the FitzHugh-Nagumo example: the Whittle term of the linearisation, and I0 from the equilibrium", {
  r = ilike::compile(system.file("extdata", "lang_whittle_fitzhugh_nagumo.ilike", package = "ilike"))
  # at the paper's parameters the equilibrium is V* = 0 and the Jacobian [[5, -1], [6000, -40]]: stable
  expect_true(is.finite(ilike::evaluate_log(r, parameters = list(a = -5, b = 6000, Vs = 0))))
  # a = -50 makes the trace of J, -a - c, positive: not stable, so zero likelihood
  expect_equal(ilike::evaluate_log(r, parameters = list(a = -50, b = 6000, Vs = 0)), -Inf)
})

# (WH, mean) y ~ whittle(spectrum, mean = mu): the zero frequency kept, so the value is the time-domain Whittle
# approximation -(n/2) log 2 pi - (1/2) sum_{k=0}^{n-1} [log 2 pi f(w_k) + I_k/f(w_k)] of the series y - mu over
# all n Fourier frequencies.
whittle_full_reference = function(y, f, mu)
{
  n = length(y)
  w = 2*pi*(0:(n - 1))/n
  I = Mod(stats::fft(y - mu))^2/(2*pi*n)
  fk = f(pmin(w, 2*pi - w))
  -n/2*log(2*pi) - 0.5*sum(log(2*pi*fk) + I/fk)
}

test_that("y ~ whittle(spectrum, mean = mu): the full Whittle sum of y - mu; gradients in mu and the spectrum; refusals", {
  y = whittle_y + 0.7
  lines = function(statement) c(paste("data { y =", whittle_vector(y), "}"),
                                "model {", "  phi ~ mvnorm([0, 0], diag(2))", "  s2 ~ gamma(2, 1)", "  mu ~ norm(0, 1)", statement, "}")
  f = whittle_file(lines("  y ~ whittle(ar_spectrum(phi, s2), mean = mu)"))
  g = whittle_file(lines("  y ~ whittle(ar_spectrum(phi, s2), mu)"))
  on.exit(unlink(c(f, g)), add = TRUE)
  r = ilike::compile(f)
  P = list(phi = c(0.4, -0.2), s2 = 1.3, mu = 0.5)
  lik = function(phi, s2, mu) whittle_full_reference(y, ilike::ar_spectrum(phi, s2), mu)
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P$phi, P$s2, P$mu), tolerance = 1e-10)
  expect_equal(ilike::evaluate_log(ilike::compile(g), parameters = P, index = 2L), lik(P$phi, P$s2, P$mu), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "mu", index = 2L)),
               whittle_difference(function(x) lik(P$phi, P$s2, x), P$mu), tolerance = 1e-6)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "phi", index = 2L)),
               whittle_difference(function(x) lik(x, P$s2, P$mu), P$phi), tolerance = 1e-6)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "s2", index = 2L)),
               whittle_difference(function(x) lik(P$phi, x, P$mu), P$s2), tolerance = 1e-6)
  # the SDE spectrum, with a mean
  h = whittle_file(c(paste("data { y =", whittle_vector(y), "}"), "model {", "  a ~ gamma(2, 1)", "  mu ~ norm(0, 1)",
                     "  y ~ whittle(sde_spectrum(linear = -a, diffusion = 1, observe = 1, noise = 0.1, time_step = 0.5), mean = mu)", "}"))
  on.exit(unlink(h), add = TRUE)
  rh = ilike::compile(h)
  Q = list(a = 1.2, mu = 0.6)
  likh = function(a, mu) whittle_full_reference(y, ilike::sde_spectrum(-a, 1, 1, 0.1, 0.5), mu)
  expect_equal(ilike::evaluate_log(rh, parameters = Q, index = 2L), likh(Q$a, Q$mu), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(rh, Q, "mu", index = 2L)),
               whittle_difference(function(x) likh(Q$a, x), Q$mu), tolerance = 1e-6)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(rh, Q, "a", index = 2L)),
               whittle_difference(function(x) likh(x, Q$mu), Q$a), tolerance = 1e-5)
  # refusals
  k = whittle_file(lines("  y ~ whittle(ar_spectrum(phi, s2), centre = mu)"))
  on.exit(unlink(k), add = TRUE)
  expect_error(ilike::compile(k), "no argument called centre")
  S = ilike::periodogram(y)
  m = whittle_file(c(paste("data { S =", whittle_vector(as.numeric(S)), "}"), "model {", "  s2 ~ gamma(2, 1)",
                     "  S ~ whittle(s2 + 0 * S, mean = 1)", "}"))
  on.exit(unlink(m), add = TRUE)
  expect_error(ilike::compile(m), "periodogram form takes its arguments in order")
})

# (WH-A, WH-B) exact derivatives of whittle(sde_spectrum(…)) in every argument, and several series observed
# together (y an n x p matrix, observe p x d): -(n p/2) log 2 pi - sum_k c_k [log det 2 pi f_k + tr(f_k^-1 I_k)]
whittle_mv_reference = function(Y, fmat, mu = NULL)
{
  n = nrow(Y); p = ncol(Y)
  D = stats::mvfft(Y)
  k = seq_len(floor(n/2))
  c = ifelse(2*k == n, 0.5, 1)
  F = fmat(2*pi*k/n)
  term = function(P, d) sum(log(Re(eigen(P, symmetric = TRUE, only.values = TRUE)$values))) + Re(sum(Conj(d)*solve(P, d)))/n
  value = -n*p/2*log(2*pi) - sum(sapply(seq_along(k), function(j) c[j]*term(2*pi*F[, , j], D[k[j] + 1, ])))
  if (!is.null(mu))
    value = value - 0.5*term(2*pi*fmat(0)[, , 1], n*(colMeans(Y) - mu))
  value
}

test_that("whittle(sde_spectrum(…)): exact gradients in every argument; several series; a mean per series", {
  y = whittle_y
  f = whittle_file(c(paste("data { y =", whittle_vector(y), "}"),
                     "model {", "  k ~ gamma(2, 1)", "  c ~ gamma(2, 1)", "  s ~ gamma(2, 1)", "  h ~ norm(1, 1)", "  r ~ gamma(2, 1)", "  dt ~ gamma(2, 1)",
                     "  y ~ whittle(sde_spectrum([[0, 1], [-k, -c]], [[s, 0], [0, 0.7]], [h, 0.2], r, dt))", "}"))
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  P = list(k = 2, c = 0.5, s = 0.3, h = 1.1, r = 0.05, dt = 0.2)
  lik = function(Q) whittle_series_reference(y, ilike::sde_spectrum(matrix(c(0, -Q$k, 1, -Q$c), 2, 2), diag(c(Q$s, 0.7)), c(Q$h, 0.2), Q$r, Q$dt))
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P), tolerance = 1e-10)
  for (v in names(P))
    expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, v, index = 2L)),
                 whittle_difference(function(x) lik(replace(P, v, x)), P[[v]]), tolerance = 1e-6, label = v)
  # two series: both coordinates of the oscillator, with noise of variance r each
  set.seed(11)
  Y = matrix(rnorm(2*40), 40, 2) + cbind(y, c(0, diff(y)))
  g = whittle_file(c(paste("data { Y =", paste0("[", paste(apply(Y, 1, whittle_vector), collapse = ", "), "]"), "}"),
                     "model {", "  k ~ gamma(2, 1)", "  r ~ gamma(2, 1)", "  m1 ~ norm(0, 1)", "  m2 ~ norm(0, 1)",
                     "  Y ~ whittle(sde_spectrum([[0, 1], [-k, -0.5]], [[0.3, 0], [0, 0.7]], [[1, 0], [0, 1]], r, 0.2), mean = [m1, m2])", "}"))
  on.exit(unlink(g), add = TRUE)
  rg = ilike::compile(g)
  Q = list(k = 2, r = 0.4, m1 = 0.1, m2 = -0.2)
  mv = function(Q) whittle_mv_reference(Y, ilike::sde_spectrum(matrix(c(0, -Q$k, 1, -0.5), 2, 2), diag(c(0.3, 0.7)), diag(2), Q$r, 0.2),
                                        mu = c(Q$m1, Q$m2))
  expect_equal(ilike::evaluate_log(rg, parameters = Q, index = 2L), mv(Q), tolerance = 1e-10)
  for (v in names(Q))
    expect_equal(as.vector(ilike:::evaluate_gradient_log(rg, Q, v, index = 2L)),
                 whittle_difference(function(x) mv(replace(Q, v, x)), Q[[v]]), tolerance = 1e-6, label = v)
  # one series through the matrix code is the scalar form
  expect_equal(whittle_mv_reference(matrix(y), function(w) array(ilike::sde_spectrum(whittle_oscillator$A, whittle_oscillator$S, c(1, 0), 0.05, 0.2)(w),
                                                                    c(1, 1, length(w)))),
               whittle_series_reference(y, ilike::sde_spectrum(whittle_oscillator$A, whittle_oscillator$S, c(1, 0), 0.05, 0.2)), tolerance = 1e-10)
  # observe gives 2 series, the data have 1
  h = whittle_file(c(paste("data { y =", whittle_vector(y), "}"), "model {", "  k ~ gamma(2, 1)",
                     "  y ~ whittle(sde_spectrum([[0, 1], [-k, -0.5]], [[0.3, 0], [0, 0.7]], [[1, 0], [0, 1]], 0.1, 0.2))", "}"))
  on.exit(unlink(h), add = TRUE)
  expect_error(ilike::evaluate_log(ilike::compile(h), parameters = list(k = 2), index = 2L), "one per row of observe")
})

# One long run: both coordinates of the oscillator observed with noise, 500 times: the multivariate Whittle
# log-likelihood is within 0.01 per time of the exact Gaussian log-likelihood.
test_that("on two series from a linear SDE, the multivariate Whittle likelihood approaches the exact likelihood", {
  skip_on_cran()
  set.seed(6)
  n = 500
  A = whittle_oscillator$A; S = whittle_oscillator$S; dt = 0.2; R = 0.05
  e = eigen(A)
  Px = matrix(-solve(kronecker(diag(2), A) + kronecker(A, diag(2)), as.vector(S %*% t(S))), 2, 2)
  Gamma = function(h) Re(e$vectors %*% diag(exp(e$values*dt*h)) %*% solve(e$vectors)) %*% Px + (h == 0)*R*diag(2)
  # the covariance of (y_1', ..., y_n')' (y_t a row of two)
  C = matrix(0, 2*n, 2*n)
  for (i in 1:n) for (j in i:n) { G = Gamma(j - i); C[2*i - 1:0, 2*j - 1:0] = t(G); C[2*j - 1:0, 2*i - 1:0] = G }
  L = chol(C)
  Y = matrix(as.numeric(t(L) %*% rnorm(2*n)), n, 2, byrow = TRUE)
  exact = -n*log(2*pi) - sum(log(diag(L))) - 0.5*sum(backsolve(L, as.numeric(t(Y)), transpose = TRUE)^2)
  f = whittle_file(c(paste("data { Y =", paste0("[", paste(apply(Y, 1, whittle_vector), collapse = ", "), "]"), "}"),
                     "model {", "  k ~ gamma(2, 1)",
                     "  Y ~ whittle(sde_spectrum([[0, 1], [-k, -0.5]], [[0.3, 0], [0, 0.7]], [[1, 0], [0, 1]], 0.05, 0.2), mean = [0, 0])", "}"))
  on.exit(unlink(f), add = TRUE)
  expect_lt(abs(ilike::evaluate_log(ilike::compile(f), parameters = list(k = 2), index = 2L) - exact)/n, 0.01)
})

# (WH-C) a spectrum written element by element, read whole by whittle(f): value and gradient through the node
test_that("S ~ whittle(f) with f written element by element: value and gradient", {
  S = ilike::periodogram(whittle_y)
  w = attr(S, "frequencies")
  f = whittle_file(c(paste("data { S =", whittle_vector(as.numeric(S)), "; w =", whittle_vector(w), "}"),
                     "model {", "  phi ~ unif(-1, 1)", "  s2 ~ gamma(2, 1)",
                     paste0("  for (k in 1:", length(w), ") f[k] <- s2 / (6.283185307179586 * (1 + phi^2 - 2 * phi * cos(w[k])))"),
                     "  S ~ whittle(f)", "}"))
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  lik = function(phi, s2) { fk = whittle_arma_f(phi, numeric(0), s2)(w); sum(-log(fk) - as.numeric(S)/fk) }
  P = list(phi = 0.3, s2 = 1.1)
  expect_equal(ilike::evaluate_log(r, parameters = P, index = 2L), lik(P$phi, P$s2), tolerance = 1e-10)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "phi", index = 2L)),
               whittle_difference(function(x) lik(x, P$s2), P$phi), tolerance = 1e-6)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, P, "s2", index = 2L)),
               whittle_difference(function(x) lik(P$phi, x), P$s2), tolerance = 1e-6)
  # length(w) is known when compiling (folded), so it may be the loop's bound
  g = whittle_file(sub(paste0("1:", length(w)), "1:length(w)", readLines(f), fixed = TRUE))
  on.exit(unlink(g), add = TRUE)
  expect_equal(ilike::evaluate_log(ilike::compile(g), parameters = P, index = 2L), lik(P$phi, P$s2), tolerance = 1e-10)
})

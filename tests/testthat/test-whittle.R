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

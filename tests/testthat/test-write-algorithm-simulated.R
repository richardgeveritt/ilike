# write_algorithm() for likelihoods estimated from simulated data (ABC, synthetic likelihood, scoring rules): the
# estimates that the text describes are simulated here in R, and compared with the engine's at one value of the
# parameter. All the methods are factors of one model, which is compiled once.

sim_y = c(1.3, 0.2, 0.9, 1.7, 0.4)
sim_methods = c(
  euclid = "euclidean_uniform_abc(4, e1, 0.6, scale = [1, 2]), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries",
  lp = "lp_uniform_abc(4, e2, 4, p = 1), simulate = cpp::simulate_y, data = y",
  gauss = "gaussian_abc(3, e3, 0.4, scale = [1, 2]), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries",
  plain = "sl(8), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries",
  unbiased = "sl(12, unbiased = true), simulate = cpp::simulate_y, data = y",
  few = "sl(8, unbiased = true), simulate = cpp::simulate_y, data = y",
  wass = "wasserstein_abc(3, e4, 0.5, p = 2, kernel = gaussian), simulate = cpp::simulate_y, data = y",
  sorted = "wasserstein_abc(3, e5, 0.6, method = sort), simulate = cpp::simulate_y, data = y",
  blocks = "wasserstein_abc(3, e6, 0.8, lags = [0, 1], curve = 0.1, kernel = gaussian), simulate = cpp::simulate_y, data = y",
  swaps = "wasserstein_abc(3, e7, 0.6, method = swapping), simulate = cpp::simulate_y, data = y",
  mmdabc = "mmd_abc(3, e8, 0.4), simulate = cpp::simulate_y, data = y",
  energy = "energy_score(6, beta = 1.5), simulate = cpp::simulate_1, data = y, rate = 0.7",
  kernel = "kernel_score(6), simulate = cpp::simulate_1, data = y",
  mmdu = "mmd(6, bandwidth = 0.8), simulate = cpp::simulate_1, data = y",
  mmdv = "mmd(6, statistic = v), simulate = cpp::simulate_1, data = y",
  forecast = "energy_score(6), forecast = cpp::forecast_y, data = y, from = 2")
sim_code = c("cpp {",
  "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)", "{", "  arma::colvec y(5);", "  for (arma::uword i = 0; i < 5; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0);", "  return Data(\"y\", y);", "}",
  "Data simulate_1(RandomNumberGenerator &rng, const Parameters &parameters)", "{", "  return Data(\"y\", arma::colvec(1, arma::fill::value(rnorm(rng, parameters[\"theta\"][0], 1.0))));", "}",
  "Data forecast_y(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)", "{", "  return Data(\"y\", arma::colvec(1, arma::fill::value(parameters[\"theta\"][0] * data[\"y\"](t - 2) + rnorm(rng, 0.0, 1.0))));", "}",
  "Data summaries(const Data &data)", "{", "  arma::colvec s(2);", "  s[0] = arma::mean(arma::vectorise(data[\"y\"]));", "  s[1] = std::log(arma::var(arma::vectorise(data[\"y\"])));", "  return Data(\"y\", s);", "}", "}")
sim_model = function(methods)
  c(paste0("data { y = [", paste(sim_y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 3)", paste0("  factor ", names(methods), " = sbi(", methods, ")"), "}", sim_code)
sim_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}

# the estimates of the text, each a draw of log \hat{f} at theta
all_orders = function(n) if (n == 1) matrix(1) else do.call(rbind, lapply(1:n, function(k) { r = all_orders(n - 1); cbind(k, r + (r >= k)) }))
sim_estimates = function(theta)
{
  y = sim_y
  log_mean = function(v) if (all(v == -Inf)) -Inf else max(v) + log(mean(exp(v - max(v))))
  S = function(z) c(mean(z), log(var(z)))
  data_set = function() rnorm(5, theta, 1)
  volume = function(p, D) (2 * gamma(1 + 1 / p))^D / gamma(1 + D / p)
  sigma = c(1, 2)
  abc = function(M, K) log_mean(log(replicate(M, K(data_set()))))
  kappa = function(u, v, h) exp(-outer(u, v, "-")^2 / (2 * h^2))
  h = median(dist(y))
  simulated_normal = function(M, unbiased, S = identity)
  {
    s = t(replicate(M, S(data_set())))
    D = ncol(s)
    mu = colMeans(s)
    V = cov(s)
    d = S(y) - mu
    if (!unbiased) return(-D / 2 * log(2 * pi) - log(det(V)) / 2 - sum(d * solve(V, d)) / 2)
    log_c = function(nu) -D * nu / 2 * log(2) - D * (D - 1) / 4 * log(pi) - sum(lgamma((nu - 1:D + 1) / 2))
    B = (M - 1) * V
    inner = B - outer(d, d) / (1 - 1 / M)
    if (any(eigen(inner, TRUE)$values <= 0)) return(-Inf)
    -D / 2 * log(2 * pi) + log_c(M - 2) - log_c(M - 1) - D / 2 * log(1 - 1 / M) - (M - D - 2) / 2 * log(det(B)) + (M - D - 3) / 2 * log(det(inner))
  }
  orders = all_orders(4)
  block_distance = function(z)
  {
    cost = outer(1:4, 1:4, Vectorize(function(i, l) sqrt((z[i + 1] - y[l + 1])^2 + (z[i] - y[l])^2) + 0.1 * abs(i - l)))
    min(apply(orders, 1, function(o) mean(cost[cbind(1:4, o)])))
  }
  pairs = function(f) { z = rnorm(6, theta, 1); d = f(z, z); list(z = z, u = (sum(d) - sum(diag(d))) / 30, v = mean(d)) }
  energy = function(b) function(u, v) abs(outer(u, v, "-"))^b
  sorted = function(z) mean(abs(sort(z) - sort(y)))
  list(euclid = function() abc(4, function(z) (sqrt(sum(((S(z) - S(y)) / sigma)^2)) <= 0.6) / (volume(2, 2) * 0.6^2 * 2)),
       lp = function() abc(4, function(z) (sum(abs(z - y)) <= 4) / (volume(1, 5) * 4^5)),
       gauss = function() abc(3, function(z) prod(dnorm(S(z), S(y), 0.4 * sigma))),
       plain = function() simulated_normal(8, FALSE, S),
       unbiased = function() simulated_normal(12, TRUE),
       few = function() simulated_normal(8, FALSE),
       wass = function() abc(3, function(z) exp(-mean((sort(z) - sort(y))^2) / (2 * 0.5^2))),
       sorted = function() abc(3, function(z) sorted(z) <= 0.6),
       blocks = function() abc(3, function(z) exp(-block_distance(z)^2 / (2 * 0.8^2))),
       swaps = function() abc(3, function(z) sorted(z) <= 0.6),
       mmdabc = function() abc(3, function(z) mean(kappa(z, z, h)) + mean(kappa(y, y, h)) - 2 * mean(kappa(z, y, h)) <= 0.4^2),
       energy = function() { p = pairs(energy(1.5)); -0.7 * (2 / 6 * sum(energy(1.5)(p$z, y)) - 5 * p$u) },
       kernel = function() { p = pairs(function(u, v) kappa(u, v, h)); -(5 * p$u - 2 / 6 * sum(kappa(p$z, y, h))) },
       mmdu = function() { p = pairs(function(u, v) kappa(u, v, 0.8)); -5 * (p$u + (sum(kappa(y, y, 0.8)) - 5) / 20 - 2 / 30 * sum(kappa(p$z, y, 0.8))) },
       mmdv = function() { p = pairs(function(u, v) kappa(u, v, h)); -5 * (p$v + mean(kappa(y, y, h)) - 2 / 30 * sum(kappa(p$z, y, h))) },
       forecast = function() -sum(vapply(2:5, function(i) { z = rnorm(6, theta * y[i - 1], 1); 2 / 6 * sum(abs(z - y[i])) - sum(abs(outer(z, z, "-"))) / 30 }, 1)))
}

test_that("every method: what is written, and the distribution of its estimates", {
  skip_on_cran()
  sim_folder(sim_model(sim_methods), function(file)
  {
    text = ilike::write_algorithm(IS(file, number_of_importance_points = 10), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("\\prod_{i} \\sigma_{i}", "\\rho\\left(z\\right) &= \\sum_{i} \\left|z_{i} - y_{i}\\right|", "$\\sigma$, the scales: $\\left(1, 2\\right)$", "$M$, the number of simulations: $12$", "This needs $M > D + 3$",
                   "makes $\\rho$ smallest, so that $\\rho$ is the Wasserstein distance", "pairs the smallest simulated value", "$z_{i + 1}$, $z_{i}$", "+ \\lambda \\left|i - \\sigma\\left(i\\right)\\right|",
                   "along a Hilbert curve", "the median distance between two", "^{\\beta}", "$\\omega$, the learning rate: $0.7$", "\\frac{1}{6^{2}} \\sum_{j, l}", "from row 2 to the last", "a forecast of one row of the data"))
      expect_match(text, part, fixed = TRUE)
    r = ilike::compile(file)
    set.seed(5)
    written = sim_estimates(0.6)
    expect_equal(names(written), names(sim_methods))
    for (k in seq_along(written))
    {
      seen = vapply(1:400, function(seed) ilike::evaluate_log(r, parameters = list(theta = 0.6), index = k + 1, seed = seed), 1)
      simulated = replicate(2000, written[[k]]())
      finite = function(v) ifelse(v == -Inf, -1e4, round(v, 9))
      expect_gt(suppressWarnings(ks.test(finite(seen), finite(simulated)))$p.value, 1e-4, label = names(written)[k])
    }
  })
})

test_that("ABC-SMC: the kernel follows the sequence, on the same simulations", {
  skip_on_cran()
  sim_folder(c(sim_model(sim_methods["gauss"]), "algorithm g {", "  move m = metropolis(norm_rw(theta, 0.5))", "  sequence = parameter(e3, [Inf, 0.8, 0.4])", "}"), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 2000), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("the value of `e3` at the target $\\gamma_{t}$, given by the sequence", "For $\\epsilon = \\infty$ the kernel is 1.", "those of a particle are kept, and only the kernel is found again"))
      expect_match(text, part, fixed = TRUE)
    z = as.numeric(ilike::SMC(file, number_of_particles = 2000, seed = 1, results_name = "r", progress = FALSE))
    # (the evidence: the density of S(y) for S(z) + noise with standard deviations 0.4 sigma)
    set.seed(2)
    s = t(replicate(2e5, { v = rnorm(5, rnorm(1, 0, 3), 1); c(mean(v), log(var(v))) }))
    expect_lt(abs(z - log(mean(dnorm(s[, 1], mean(sim_y), 0.4) * dnorm(s[, 2], log(var(sim_y)), 0.8)))), 0.25)
  })
})

test_that("a generator with covariates, epsilon = 0 in ienki_abc, and what is listed", {
  skip_on_cran()
  shipped = function(name) system.file("extdata", paste0(name, ".ilike"), package = "ilike")
  sim_folder("", function(file)
  {
    text = ilike::write_algorithm(MCMC(shipped("lang_energy_score_covariates")), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("the generator of the file", "which is given the data's `x`", "with their noise held fixed", "\\sum_{i} \\left(\\frac{2}{20} \\sum_{j} \\left\\|z_{j, i} - y_{i}\\right\\|"))
      expect_match(text, part, fixed = TRUE)
  })
  methods = c(zero = "ienki_abc(number_of_points = 8, estimator = gaussian, tolerance_variable = e, epsilon = 0, shifter = stochastic, number_of_targets = 1), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries",
              run = "ienki_abc(number_of_points = 8, estimator = gaussian, tolerance_variable = e, epsilon = 0.5, shifter = stochastic, number_of_targets = 3), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries")
  sim_folder(sim_model(methods), function(file)
  {
    text = ilike::write_algorithm(IS(file, number_of_importance_points = 10), format = "markdown")
    expect_equal(attr(text, "not_described"), "factor run")
    expect_match(text, "Take the summaries to be normal", fixed = TRUE)
  })
})

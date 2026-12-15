# Generalised Bayes (GB1, dev/algorithms/generalised-bayes.md): learning rates
# (rate = w), losses (loss(…)) and scoring rules (sbi(energy_score | kernel_score
# | mmd(…), …)).

gb_file = function(model, cpp = character(0), data = "data { y = [0.3, 1.1, -0.4, 2.0] }")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(data, "model {", "  theta ~ norm(0, 3)", model, "}",
               if (length(cpp)) c("cpp {", cpp, "}")), f)
  f
}

# a "simulator" that returns theta itself, so that every simulation is theta
# and each score is a closed form of theta and y
gb_point_simulator = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
                       "{ arma::colvec y(1); y(0) = parameters[\"theta\"][0]; return Data(\"y\", y); }")
gb_normal_simulator = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
                        "{ arma::colvec y(1); y(0) = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", y); }")
gb_y = c(0.3, 1.1, -0.4, 2.0)

gb_score = function(method, theta, rate = NULL, simulator = gb_point_simulator, seed = 1)
{
  rate_text = if (is.null(rate)) "" else paste0(", rate = ", rate)
  recipe = ilike::compile(gb_file(paste0("  factor s = sbi(", method, ", simulate = cpp::simulate_y, data = y", rate_text, ")"),
                                  simulator))
  ilike::evaluate_log(recipe, parameters = list(theta = theta), index = 2, seed = seed)
}

test_that("the scoring rules' values: energy, kernel and mmd at simulations equal to theta, against R", {
  theta = 0.7
  k = function(a, b, h) exp(-(a - b)^2 / (2 * h^2))
  n = length(gb_y)
  # energy score (beta = 1, then 1.5): the simulations' term is 0
  expect_equal(gb_score("energy_score(5)", theta), -2 * sum(abs(theta - gb_y)), tolerance = 1e-12)
  expect_equal(gb_score("energy_score(5, beta = 1.5)", theta, rate = 0.5),
               -0.5 * 2 * sum(abs(theta - gb_y)^1.5), tolerance = 1e-12)
  # kernel score: k(theta, theta) = 1
  expect_equal(gb_score("kernel_score(5, bandwidth = 1.5)", theta),
               -(n - 2 * sum(k(theta, gb_y, 1.5))), tolerance = 1e-12)
  # the bandwidth by the median distance between observations
  h = median(as.vector(dist(gb_y)))
  expect_equal(gb_score("kernel_score(5)", theta), -(n - 2 * sum(k(theta, gb_y, h))), tolerance = 1e-12)
  # mmd: n * MMD^2, U- and V-statistics
  K = outer(gb_y, gb_y, k, h = 1.5)
  yy_u = (sum(K) - n) / (n * (n - 1)); yy_v = sum(K) / n^2
  xy = mean(k(theta, gb_y, 1.5))
  expect_equal(gb_score("mmd(5, bandwidth = 1.5)", theta), -n * (1 + yy_u - 2 * xy), tolerance = 1e-12)
  expect_equal(gb_score("mmd(5, bandwidth = 1.5, statistic = v)", theta, rate = 2),
               -2 * n * (1 + yy_v - 2 * xy), tolerance = 1e-12)
})

test_that("with random simulations, rate scales the estimate, and mmd is the kernel score plus a constant", {
  a = gb_score("energy_score(50)", 0.4, simulator = gb_normal_simulator, seed = 3)
  b = gb_score("energy_score(50)", 0.4, rate = 0.25, simulator = gb_normal_simulator, seed = 3)
  expect_equal(b, 0.25 * a, tolerance = 1e-12)
  kernel = gb_score("kernel_score(50, bandwidth = 1.5)", 0.4, simulator = gb_normal_simulator, seed = 3)
  mmd = gb_score("mmd(50, bandwidth = 1.5)", 0.4, simulator = gb_normal_simulator, seed = 3)
  n = length(gb_y)
  K = outer(gb_y, gb_y, function(a, b) exp(-(a - b)^2 / (2 * 1.5^2)))
  expect_equal(kernel - mmd, n * (sum(K) - n) / (n * (n - 1)), tolerance = 1e-10)
})

test_that("losses: loss(…) terms with rate g = w, loss(cpp::f, rate = w) and density(…, rate = w)", {
  cpp = c("double sq(const Parameters &parameters, const Data &data)",
          "{ return arma::accu(arma::square(data[\"y\"] - parameters[\"theta\"][0])); }",
          "arma::mat grad_sq(const std::string &variable, const Parameters &parameters, const Data &data)",
          "{ return arma::mat(1, 1, arma::fill::value(-2.0 * arma::accu(data[\"y\"] - parameters[\"theta\"][0]))); }",
          "double loglik(const Parameters &parameters, const Data &data)",
          "{ double total = 0.0; for (double v : data[\"y\"]) total += dnorm(v, parameters[\"theta\"][0], 1.0); return total; }")
  theta = 0.7
  recipe = ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  rate g = 2",
                                    "  for (i in 1:4) factor u += loss((y[i] - theta)^2)",
                                    "  factor h = loss(cpp::sq, gradient = cpp::grad_sq, rate = 3)",
                                    "  factor d = density(log = cpp::loglik, rate = 0.5)"), cpp))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = theta), index = 2), -2 * sum(abs(gb_y - theta)), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = theta), index = 3), -sum((gb_y - theta)^2), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = theta), index = 4), -3 * sum((gb_y - theta)^2), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = theta), index = 5),
               0.5 * sum(dnorm(gb_y, theta, 1, log = TRUE)), tolerance = 1e-12)
  # the gradient is scaled too (-3 times the user's)
  gradient = ilike::compile(gb_file("  factor h = loss(cpp::sq, gradient = cpp::grad_sq, rate = 3)", cpp))
  checked = ilike::check_gradient(gradient, list(theta = theta))
  expect_true(all(checked$error < 1e-5))
})

test_that("learning rates and losses are refused where they do not apply", {
  expect_error(ilike::compile(gb_file("  prior p = density(log = cpp::f, rate = 2)", "double f(const Parameters &p) { return 0.0; }")),
               "a prior has no learning rate")
  expect_error(ilike::compile(gb_file("  factor s = sbi(sl(10), simulate = cpp::simulate_y, data = y, rate = 2)", gb_point_simulator)),
               "a learning rate is for a scoring rule")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) y[i] ~ norm(theta, 1)", "  rate y = 0.5"))),
               "not available yet")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  factor g += -theta^2"))),
               "mixes loss")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  rate q = 2"))),
               "not a factor made of model statements")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  rate g = -1"))),
               "not negative")
  # a simulator giving two elements for one-column data
  two = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
          "{ arma::colvec y(2); y.fill(parameters[\"theta\"][0]); return Data(\"y\", y); }")
  recipe = ilike::compile(gb_file("  factor s = sbi(energy_score(5), simulate = cpp::simulate_y, data = y)", two))
  expect_error(ilike::evaluate_log(recipe, parameters = list(theta = 0), index = 2), "each simulation is one observation")
})

test_that("the energy-score posterior by pseudo-marginal MCMC agrees with the exact one by quadrature", {
  skip_on_cran()
  recipe = ilike::compile(system.file("extdata", "lang_energy_score.ilike", package = "ilike"))
  unlink("gb_energy", recursive = TRUE)
  ilike::MCMC(recipe, algorithm = "mcmc", results_name = "gb_energy", seed = 1, initial_values = list(list(theta = 2)))
  o = ilike::load_mcmc_output("gb_energy")
  theta = o$Value[o$ParameterName == "theta"]
  theta = theta[-(1:1000)]
  # the energy score (beta = 1) of N(theta, 1) at y, in closed form:
  # 2 E|X - y| - E|X - X'| = 2 (2 phi(z) + z (2 Phi(z) - 1)) - 2 / sqrt(pi), z = y - theta
  y = c(1.2, 2.8, 1.9, 2.4, 0.7, 2.1, 3.3, 1.5, 2.6, 8.0)
  score = function(t) { z = y - t; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-2, 6, length = 4001)
  log_post = dnorm(grid, 0, 3, log = TRUE) - sapply(grid, score)
  p = exp(log_post - max(log_post)); p = p / sum(p)
  m = sum(grid * p); s = sqrt(sum((grid - m)^2 * p))
  expect_equal(mean(theta), m, tolerance = 0.05)
  expect_equal(sd(theta), s, tolerance = 0.15)
})

# --- the learning rate's calibration (calibrate_rate) ---

gb_rate_file = function(extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6, -0.2, 0.7, 1.3, 0.5] }",
               "constants { int n = 10 }",
               "model {",
               "  theta ~ norm(0, 2)",
               "  for (i in 1:n) factor sq += loss((y[i] - theta)^2)",
               "  for (i in 1:n) y[i] ~ norm(theta, 0.5)",
               extra,
               "}"), f)
  f
}

test_that("calibrate_rate, reference: the squared loss against a normal likelihood gives 1 / (2 sd^2) exactly", {
  recipe = ilike::compile(gb_rate_file())
  expect_identical(recipe$factor_names, c("model_prior", "sq", "y"))
  r = ilike::calibrate_rate(recipe, "sq", method = "reference", reference = "y", pairs = 20)
  expect_equal(r$rate, 1 / (2 * 0.5^2), tolerance = 1e-8)
  expect_equal(r$ratios, rep(2, 20), tolerance = 1e-8)
  # a loss compiled with rate 3 (current_rate = 3): the same rate for the loss itself
  rated = ilike::compile(gb_rate_file("  rate sq = 3"))
  expect_equal(ilike::calibrate_rate(rated, 2, method = "reference", reference = 3, pairs = 5, current_rate = 3)$rate,
               2, tolerance = 1e-8)
  expect_error(ilike::calibrate_rate(recipe, "nope", method = "reference", reference = "y"), "no factor called nope")
  expect_error(ilike::calibrate_rate(recipe, "sq", method = "reference"), "give the reference factor")
  expect_error(ilike::calibrate_rate(recipe, "sq", method = "unit_information"), "number of observations")
})

test_that("calibrate_rate, unit information: the squared loss under a normal prior gives 1 / (2 s^2) (Bissiri et al.)", {
  skip_on_cran()
  recipe = ilike::compile(gb_rate_file())
  y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6, -0.2, 0.7, 1.3, 0.5)
  r = ilike::calibrate_rate(recipe, "sq", method = "unit_information", observations = 10, pairs = 4000)
  # the prior's information E[log pi(0) - log pi(theta)] = 1/2 for any normal prior; the unit loss is s^2
  expect_equal(r$prior_information, 0.5, tolerance = 0.05)
  expect_equal(r$minimiser$theta, mean(y), tolerance = 1e-4)
  expect_equal(r$unit_loss, var(y), tolerance = 1e-6)
  expect_equal(r$rate, 1 / (2 * var(y)), tolerance = 0.05)
})

# --- tuning the learning rate by its predictions (tune_rate) ---

test_that("the predictive score of weighted particles: energy and mmd against R, with simulations equal to theta", {
  recipe = ilike::compile(gb_file(c("  factor e = sbi(energy_score(5), simulate = cpp::simulate_y, data = y)",
                                    "  factor k = sbi(mmd(5, bandwidth = 1.5), simulate = cpp::simulate_y, data = y)"),
                                  gb_point_simulator))
  prepared = ilike:::prepare_recipe(recipe, NULL, list())
  particles = list(list(theta = 0), list(theta = 1), list(theta = 3))
  log_weights = log(c(0.2, 0.3, 0.5))
  test = list(y = c(0.5, 2))
  x = c(0, 0, 1, 1, 3, 3); v = rep(c(0.2, 0.3, 0.5) / 2, each = 2)
  D = abs(outer(x, x, "-"))
  energy = sum(sapply(test$y, function(y) 2 * sum(v * abs(x - y)))) - 2 * sum(outer(v, v) * D) / (1 - sum(v^2))
  expect_equal(ilike:::do_predictive_score(prepared$recipe, prepared$model_parameter_list, particles, log_weights,
                                           2L, 2, test, 1), energy, tolerance = 1e-12)
  K = exp(-D^2 / (2 * 1.5^2)); k = function(a, b) exp(-(a - b)^2 / (2 * 1.5^2))
  xx = (sum(outer(v, v) * K) - sum(v^2)) / (1 - sum(v^2))
  yy = k(0.5, 2)  # (the test observations' own term, U-statistic)
  xy = sum(sapply(test$y, function(y) sum(v * k(x, y))))
  expect_equal(ilike:::do_predictive_score(prepared$recipe, prepared$model_parameter_list, particles, log_weights,
                                           3L, 2, test, 1), 2 * (xx + yy - 2 * xy / 2), tolerance = 1e-12)
  expect_error(ilike:::do_predictive_score(prepared$recipe, prepared$model_parameter_list, particles, log_weights,
                                           1L, 2, test, 1), "not a scoring rule")
})

test_that("data_override replaces a data variable for a run", {
  recipe = ilike::compile(gb_file("  for (i in 1:4) factor g += loss(abs(y[i] - theta))"))
  recipe$data_override = list(y = c(1, 2, 3, 4))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0.5), index = 2), -sum(abs(c(1, 2, 3, 4) - 0.5)),
               tolerance = 1e-12)
})

gb_power_file = function(factors = "[lik]")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.0] }",
               "model {", "  theta ~ norm(0, 2)", "  factor lik = density(log = cpp::ll)", "}",
               "algorithm smc {",
               "  move m = metropolis(norm_rw(theta, 0.5), smc_adapt = gaussian())",
               paste0("  sequence = annealing(power, [0, 1], factors = ", factors, ")"),
               "  target = cess(0.9)", "  particles = 2000", "}",
               "cpp {",
               "double ll(const Parameters &parameters, const Data &data)",
               "{ double total = 0.0; for (double v : data[\"y\"]) total += dnorm(v, parameters[\"theta\"][0], 1.0); return total; }",
               "}"), f)
  f
}

test_that("tune_rate refuses a section that does not anneal the loss alone", {
  recipe = ilike::compile(gb_power_file("[theta, lik]"))
  expect_error(ilike::tune_rate(recipe, "lik", rates = 1, test = list(y = 0), algorithm = "smc", score = "log"),
               "the loss factor alone")
  expect_error(ilike::tune_rate(recipe, "lik", rates = 1, test = list(y = 0), algorithm = "nope"), "no algorithm section")
})

test_that("tune_rate: power posteriors of a normal model and their log predictive scores, against the exact ones", {
  skip_on_cran()
  recipe = ilike::compile(gb_power_file())
  train = c(1.9, 0.8, 2.6, 1.4, 2.2, 1.1, 3.0, 1.7, 2.4, 0.6)
  test = c(1.5, 2.8, 0.9, 2.1)
  rates = c(0.25, 1, 4)
  tuned = ilike::tune_rate(recipe, "lik", rates = rates, test = list(y = test), train = list(y = train),
                           algorithm = "smc", score = "log", seed = 2)
  precision = rates * length(train) + 1 / 4
  m = rates * sum(train) / precision; s = 1 / sqrt(precision)
  exact = sapply(seq_along(rates), function(j) -sum(dnorm(test, m[j], sqrt(1 + s[j]^2), log = TRUE)))
  expect_equal(tuned$scores$mean_theta, m, tolerance = 0.03)
  expect_equal(tuned$scores$sd_theta, s, tolerance = 0.1)
  expect_equal(tuned$scores$score, exact, tolerance = 0.02)
  expect_identical(tuned$rate, rates[which.min(exact)])
})

# --- information matching (calibrate_rate(method = "information")) ---

test_that("calibrate_rate, information: the squared loss gives 1 / (2 s_n^2), by terms and by data rows", {
  y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6, -0.2, 0.7, 1.3, 0.5)
  s2 = mean((y - mean(y))^2)
  terms = ilike::calibrate_rate(ilike::compile(gb_rate_file()), "sq", method = "information", pairs = 20)
  expect_equal(terms$minimiser$theta, mean(y), tolerance = 1e-5)
  expect_equal(terms$rate, 1 / (2 * s2), tolerance = 1e-5)
  cpp = c("double sq(const Parameters &parameters, const Data &data)",
          "{ return arma::accu(arma::square(data[\"y\"] - parameters[\"theta\"][0])); }")
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6, -0.2, 0.7, 1.3, 0.5] }", "model {", "  theta ~ norm(0, 2)",
               "  factor sq = loss(cpp::sq)", "}", "cpp {", cpp, "}"), f)
  recipe = ilike::compile(f)
  rows = ilike::calibrate_rate(recipe, "sq", method = "information", data = list(y = y), pairs = 20)
  expect_equal(rows$rate, 1 / (2 * s2), tolerance = 1e-5)
  expect_error(ilike::calibrate_rate(recipe, "sq", method = "information", pairs = 20), "give its data")
})

test_that("calibrate_rate, information: a regression with the squared loss, against J and I in R", {
  x = c(-1.2, -0.5, 0.1, 0.4, 0.9, 1.3, 1.8, 2.2); y = c(-0.8, 0.3, 0.2, 1.4, 1.1, 2.6, 2.4, 3.9)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { x = [", paste(x, collapse = ", "), "]; y = [", paste(y, collapse = ", "), "] }"),
               "constants { int n = 8 }", "model {", "  a ~ norm(0, 5)", "  b ~ norm(0, 5)",
               "  for (i in 1:n) factor sq += loss((y[i] - a - b * x[i])^2)", "}"), f)
  r = ilike::calibrate_rate(ilike::compile(f), "sq", method = "information", pairs = 20)
  X = cbind(1, x); fit = lm(y ~ x); e = residuals(fit)
  J = 2 * crossprod(X) / 8; I = 4 * crossprod(X * e) / 8
  expect_equal(unname(c(r$minimiser$a, r$minimiser$b)), unname(coef(fit)), tolerance = 1e-4)
  expect_equal(unname(r$J), unname(J), tolerance = 1e-4)
  expect_equal(unname(r$I), unname(I), tolerance = 1e-4)
  expect_equal(r$rate, sum(diag(J %*% solve(I) %*% J)) / sum(diag(J)), tolerance = 1e-4)
})

test_that("calibrate_rate, information: the energy score from simulations against its closed-form derivatives", {
  skip_on_cran()
  y = c(1.2, 2.8, 1.9, 2.4, 0.7, 2.1, 3.3, 1.5, 2.6, 8.0)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1.2, 2.8, 1.9, 2.4, 0.7, 2.1, 3.3, 1.5, 2.6, 8.0] }", "model {", "  theta ~ norm(0, 3)",
               "  factor score = sbi(energy_score(2000), simulate = cpp::simulate_y, data = y)", "}",
               "cpp {", gb_normal_simulator, "}"), f)
  r = ilike::calibrate_rate(ilike::compile(f), "score", method = "information", data = list(y = y), step = 0.05, pairs = 20)
  # the energy score of N(theta, 1): S = 2 (2 phi(z) + z (2 Phi(z) - 1)) - 2/sqrt(pi), z = y - theta;
  # dS/dtheta = -2 (2 Phi(z) - 1), d2S/dtheta2 = 4 phi(z)
  total = function(t) { z = y - t; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  theta = optimize(total, c(0, 5))$minimum
  z = y - theta
  J = mean(4 * dnorm(z)); I = mean((2 * (2 * pnorm(z) - 1))^2)
  expect_equal(r$minimiser$theta, theta, tolerance = 0.05)
  expect_equal(r$rate, J / I, tolerance = 0.15)
})

# --- coverage calibration (calibrate_rate(method = "coverage")) ---

test_that("the credible ellipsoid of a weighted posterior sample", {
  x = qnorm(ppoints(20000))
  posterior = list(points = lapply(x, function(v) list(theta = v)), log_weights = rep(-log(20000), 20000))
  expect_true(ilike:::rate_in_region(posterior, 1.9, 0.95))
  expect_false(ilike:::rate_in_region(posterior, 2.0, 0.95))
  # weights: the posterior N(1, 0.5^2) by weighting N(0, 1) draws
  w = dnorm(x, 1, 0.5, log = TRUE) - dnorm(x, log = TRUE)
  weighted = list(points = posterior$points, log_weights = w - log(sum(exp(w))))
  expect_true(ilike:::rate_in_region(weighted, 1 + 0.5 * 1.9, 0.95))
  expect_false(ilike:::rate_in_region(weighted, 1 + 0.5 * 2.05, 0.95))
})

gb_coverage_file = function(y)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"),
               paste0("constants { int n = ", length(y), " }"),
               "model {", "  theta ~ norm(0, 10)", "  for (i in 1:n) factor g += loss(0.5 * (y[i] - theta)^2)", "}",
               "algorithm smc {",
               "  move m = metropolis(norm_rw(theta, 0.3), smc_adapt = gaussian())",
               "  sequence = annealing(power, [0, 1], factors = [g])",
               "  target = cess(0.9)", "  particles = 500", "}"), f)
  f
}

test_that("calibrate_rate, coverage: refusals", {
  y = c(0.3, 1.1, -0.4, 2.0, 0.9)
  recipe = ilike::compile(gb_coverage_file(y))
  expect_error(ilike::calibrate_rate(recipe, "g", method = "coverage", algorithm = "smc", rates = c(0.5, 1)), "give the data")
  expect_error(ilike::calibrate_rate(recipe, "g", method = "coverage", algorithm = "smc", rates = 1, data = list(y = y)),
               "two or more positive rates")
  expect_error(ilike::calibrate_rate(recipe, "g", method = "coverage", algorithm = "nope", rates = c(0.5, 1), data = list(y = y)),
               "no algorithm section")
})

test_that("calibrate_rate, coverage: a normal mean with the wrong scale gets w = 1/s^2 (Syring and Martin)", {
  skip_on_cran()
  set.seed(5)
  y = round(rnorm(30, 1, 2), 3)
  recipe = ilike::compile(gb_coverage_file(y))
  # the loss is a N(theta, 1) log likelihood, but the data's sd is about 2: the posterior at rate w has sd
  # 1/sqrt(w n) and the minimiser (the mean) varies with sd s/sqrt(n), so calibrated credible sets need w = 1/s^2
  r = ilike::calibrate_rate(recipe, "g", method = "coverage", algorithm = "smc", data = list(y = y),
                            rates = c(0.08, 0.12, 0.16, 0.2, 0.25, 0.3, 0.4, 0.6), bootstraps = 150)
  expect_equal(r$minimiser$theta, mean(y), tolerance = 1e-4)
  expect_true(all(diff(r$coverage$coverage) <= 0.05))
  expect_equal(r$rate, 1 / mean((y - mean(y))^2), tolerance = 0.2)
})

# --- gradients of scoring rules through a generator (sbi(…, generator = …, noise = …)) ---

gb_generator_cpp = c(
  "template <class T>",
  "std::vector<T> generate_y(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ return std::vector<T>(1, parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(0)); }",
  "arma::colvec draw_u(RandomNumberGenerator &rng)",
  "{ return arma::colvec(1, arma::fill::value(rnorm(rng, 0.0, 1.0))); }")

gb_generator_file = function(rule)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6] }", "model {", "  mu ~ norm(0, 3)", "  ls ~ norm(0, 1)",
               paste0("  factor s = sbi(", rule, ", generator = cpp::generate_y, noise = cpp::draw_u, data = y, rate = 0.7)"),
               "}", "cpp {", gb_generator_cpp, "}"), f)
  f
}

test_that("the exact gradient of a scoring rule's estimate through its generator, against finite differences", {
  for (rule in c("energy_score(30, beta = 1.5)", "kernel_score(30, bandwidth = 1.2)", "mmd(30, statistic = v)"))
  {
    recipe = ilike::compile(gb_generator_file(rule))
    checked = ilike::check_gradient(recipe, list(mu = 0.5, ls = 0.2), index = 3)
    expect_true(all(checked$error < 1e-5), label = rule)
    expect_true(all(abs(checked$gradient) > 1e-3), label = rule)
  }
})

test_that("a generator is refused where it does not apply", {
  expect_error(ilike::compile(gb_file("  factor s = sbi(sl(10), generator = cpp::generate_y, noise = cpp::draw_u, data = y)",
                                      gb_generator_cpp)), "a generator is for a scoring rule")
  expect_error(ilike::compile(gb_file("  factor s = sbi(energy_score(10), generator = cpp::generate_y, data = y)",
                                      gb_generator_cpp)), "both the generator and its noise")
  # without a generator, the gradient is refused with a pointer to zeroth_order
  recipe = ilike::compile(gb_file("  factor s = sbi(energy_score(10), simulate = cpp::simulate_y, data = y)", gb_normal_simulator))
  expect_error(ilike::check_gradient(recipe, list(theta = 0.5), index = 2), "zeroth_order")
})

test_that("stochastic-gradient Langevin on the energy-score posterior agrees with the exact one", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1.2, 2.8, 1.9, 2.4, 0.7, 2.1, 3.3, 1.5, 2.6, 8.0] }", "model {", "  theta ~ norm(0, 3)",
               "  factor score = sbi(energy_score(200), generator = cpp::generate_y, noise = cpp::draw_u, data = y)", "}",
               "algorithm sgld {", "  move m = unadjusted(langevin(theta, cov = 1, scale = 0.02))", "  termination = iterations(40000)", "}",
               "cpp {",
               "template <class T>",
               "std::vector<T> generate_y(const ParametersT<T> &parameters, const arma::colvec &u)",
               "{ return std::vector<T>(1, parameters[\"theta\"][0] + u(0)); }",
               "arma::colvec draw_u(RandomNumberGenerator &rng)",
               "{ return arma::colvec(1, arma::fill::value(rnorm(rng, 0.0, 1.0))); }",
               "}"), f)
  unlink("gb_sgld", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "gb_sgld", seed = 1, initial_values = list(list(theta = 2)))
  o = ilike::load_mcmc_output("gb_sgld")
  theta = o$Value[o$ParameterName == "theta"][-(1:2000)]
  y = c(1.2, 2.8, 1.9, 2.4, 0.7, 2.1, 3.3, 1.5, 2.6, 8.0)
  score = function(t) { z = y - t; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-2, 6, length = 4001)
  log_post = dnorm(grid, 0, 3, log = TRUE) - sapply(grid, score)
  p = exp(log_post - max(log_post)); p = p / sum(p)
  m = sum(grid * p); s = sqrt(sum((grid - m)^2 * p))
  expect_equal(mean(theta), m, tolerance = 0.05)
  expect_equal(sd(theta), s, tolerance = 0.1)
})

# --- prequential scoring rules (sbi(…, forecast = …)) ---

gb_ar_y = c(0.2, 0.9, 0.1, -0.6, 0.3, 1.4, 1.1, 0.2, -0.3, 0.5)

gb_forecast_file = function(rule, forecast, extra = character(0), y = gb_ar_y, from = 2)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               paste0("  factor s = sbi(", rule, ", forecast = cpp::forecast_y, data = y, from = ", from, ")"), "}",
               extra, "cpp {",
               "Data forecast_y(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               "{", "  arma::colvec y(1);", paste0("  y(0) = ", forecast, ";"), "  return Data(\"y\", y);", "}", "}"), f)
  f
}

test_that("a prequential scoring rule's value: forecasts equal to the mean, against R", {
  point = "parameters[\"phi\"][0] * data[\"y\"](t - 2)"
  phi = 0.4
  y = gb_ar_y; n = length(y); mean_forecast = phi * y[-n]
  energy = ilike::compile(gb_forecast_file("energy_score(5)", point))
  expect_equal(ilike::evaluate_log(energy, parameters = list(phi = phi), index = 2),
               -2 * sum(abs(y[-1] - mean_forecast)), tolerance = 1e-12)
  kernel = ilike::compile(gb_forecast_file("kernel_score(5, bandwidth = 0.8)", point, from = 3))
  k = function(a, b) exp(-(a - b)^2 / (2 * 0.8^2))
  expect_equal(ilike::evaluate_log(kernel, parameters = list(phi = phi), index = 2),
               -sum(1 - 2 * k(mean_forecast[-1], y[-(1:2)])), tolerance = 1e-12)
})

test_that("prequential scoring rules are refused where they do not apply", {
  point = "parameters[\"phi\"][0] * data[\"y\"](t - 2)"
  expect_error(ilike::compile(gb_forecast_file("mmd(5)", point)), "energy_score")
  expect_error(ilike::compile(gb_forecast_file("energy_score(5)", point, from = 0)), "whole number from 1")
  recipe = ilike::compile(gb_forecast_file("energy_score(5)", point, from = 11))
  expect_error(ilike::evaluate_log(recipe, parameters = list(phi = 0.4), index = 2), "is not a row of y")
  # data tempering takes the terms in time order
  random = ilike::compile(gb_forecast_file("energy_score(5)", point,
    c("algorithm smc {", "  move m = metropolis(norm_rw(phi, 0.2))", "  sequence = data(fraction, [0, 0.5, 1], factors = [s])",
      "  particles = 20", "}")))
  expect_error(ilike::SMC_with_MCMC(random, results_name = "gb_random_order", seed = 1), "time order")
  unlink("gb_random_order", recursive = TRUE)
})

test_that("SMC over the data on a prequential energy-score posterior agrees with the exact one", {
  skip_on_cran()
  set.seed(7)
  y = numeric(30); for (t in 2:30) y[t] = 0.6 * y[t - 1] + rnorm(1)
  y = round(y, 3)
  noisy = "parameters[\"phi\"][0] * data[\"y\"](t - 2) + rnorm(rng, 0.0, 1.0)"
  recipe = ilike::compile(gb_forecast_file("energy_score(50)", noisy,
    c("algorithm smc {", "  move m = metropolis(norm_rw(phi, 0.1), smc_adapt = gaussian())",
      "  sequence = data(fraction, [0, 0.25, 0.5, 0.75, 1], factors = [s], order = given)",
      "  target = cess(0.9)", "  particles = 500", "}"), y = y))
  unlink("gb_prequential", recursive = TRUE)
  ilike::SMC_with_MCMC(recipe, results_name = "gb_prequential", seed = 1)
  o = ilike::load_smc_output("gb_prequential")
  last = o[o$Target == max(o$Target) & o$ParameterName == "phi", ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  m_smc = sum(w * last$Value); s_smc = sqrt(sum(w * (last$Value - m_smc)^2))
  # the exact prequential energy score: one-step forecasts N(phi y[t-1], 1)
  score = function(p) { z = y[-1] - p * y[-30]; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-1, 2, length = 3001)
  log_post = dnorm(grid, 0, 1, log = TRUE) - sapply(grid, score)
  p = exp(log_post - max(log_post)); p = p / sum(p)
  m = sum(grid * p); s = sqrt(sum((grid - m)^2 * p))
  expect_equal(m_smc, m, tolerance = 0.05)
  expect_equal(s_smc, s, tolerance = 0.15)
})

# --- predictively oriented posteriors (factor f = pro(lik, copies = m, rate = w)) ---

gb_pro_y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6)

gb_pro_file = function(model, extra = character(0), cpp = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(gb_pro_y, collapse = ", "), "] }"), "constants { int n = 6 }",
               "model {", model, "}", extra, if (length(cpp)) c("cpp {", cpp, "}")), f)
  f
}

test_that("pro with the log score: one copy is the usual posterior; three copies score the mixture, against R", {
  y = gb_pro_y
  plain = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)")))
  one = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 1)")))
  expect_identical(one$factor_names, c("model_prior", "f"))
  expect_equal(ilike::evaluate_log(one, parameters = list(mu = 0.7)), ilike::evaluate_log(plain, parameters = list(mu = 0.7)),
               tolerance = 1e-12)
  three = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)",
                                       "  factor f = pro(y, copies = 3, rate = 0.5)")))
  mu = c(-0.2, 0.8, 1.5)
  mixture = sum(sapply(y, function(v) log(mean(dnorm(v, mu, 1)))))
  expect_equal(ilike::evaluate_log(three, parameters = list(mu = mu), index = 2), 0.5 * mixture, tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(three, parameters = list(mu = mu), index = 1), sum(dnorm(mu, 0, 2, log = TRUE)),
               tolerance = 1e-12)
})

test_that("pro with a scoring rule: the pooled simulations of the copies, against R", {
  point = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
            "{ arma::colvec y(1); y(0) = parameters[\"mu\"][0]; return Data(\"y\", y); }")
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  factor s = sbi(energy_score(3), simulate = cpp::simulate_y, data = y)",
                                        "  factor f = pro(s, copies = 2, rate = 2)"), cpp = point))
  mu = c(0.1, 1.2)
  x = rep(mu, each = 3); y = gb_pro_y; n = length(y)
  # the mixture's pairwise term, stratified over the copies: within-copy pairs (here 0) averaged over
  # M(M - 1), between-copy pairs over M^2, each weighted 1/2^2: |mu1 - mu2| / 2
  xx = abs(mu[1] - mu[2]) / 2
  loss = sum(sapply(y, function(v) 2 * mean(abs(x - v)))) - n * xx
  expect_equal(ilike::evaluate_log(recipe, parameters = list(mu = mu), index = 2), -2 * loss, tolerance = 1e-12)
})

test_that("pro is refused where it does not apply", {
  lik = c("  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2)")
  expect_error(ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", lik), c("parameters { real mu }"))), "parameters section")
  expect_error(ilike::compile(gb_pro_file(c("  prior p = density(log = cpp::lp, simulate = cpp::sp)", lik),
                                          cpp = c("double lp(const Parameters &p) { return 0.0; }",
                                                  "Parameters sp(RandomNumberGenerator &rng) { return Parameters(\"mu\", 0.0); }"))),
               "written as statements")
  expect_error(ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) factor g += -abs(y[i] - mu)",
                                            "  factor f = pro(g, copies = 2)"))), "not terms added")
  expect_error(ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  factor f = pro(nope, copies = 2)"))), "not a factor of the model")
  expect_error(ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", lik[1], "  factor f = pro(y, copies = 1.5)"))), "whole number")
})

test_that("pro with the log score and two copies: MCMC against the target by two-dimensional quadrature", {
  skip_on_cran()
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2)"),
                                      c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw(mu, 0.25 * diag(2)))",
                                        "  termination = iterations(40000)", "}")))
  unlink("gb_pro", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_pro", seed = 1, initial_values = list(list(mu = c(0.5, 1))))
  o = ilike::load_mcmc_output("gb_pro")
  pooled = o$Value[o$ParameterName == "mu" & o$Iteration > 2000]
  y = gb_pro_y
  g = seq(-4, 6, length = 401)
  log_q = outer(g, g, function(a, b) dnorm(a, 0, 2, log = TRUE) + dnorm(b, 0, 2, log = TRUE) +
                  rowSums(sapply(y, function(v) log((dnorm(v, a, 1) + dnorm(v, b, 1)) / 2))))
  q = exp(log_q - max(log_q)); q = q / sum(q)
  marginal = rowSums(q)  # (the copies are exchangeable: the pooled marginal is either copy's)
  m = sum(g * marginal); s = sqrt(sum((g - m)^2 * marginal))
  expect_equal(mean(pooled), m, tolerance = 0.05)
  expect_equal(sd(pooled), s, tolerance = 0.1)
})

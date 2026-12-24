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
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  factor g += -theta^2"))),
               "mixes loss")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) factor g += loss(abs(y[i] - theta))", "  rate q = 2"))),
               "not a factor made of model statements .* or a likelihood")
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
  on.exit(unlink("gb_energy", recursive = TRUE), add = TRUE)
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
  expect_equal(ilike:::do_predictive_score(prepared$recipe, prepared$constants, particles, log_weights,
                                           2L, 2, test, 1), energy, tolerance = 1e-12)
  K = exp(-D^2 / (2 * 1.5^2)); k = function(a, b) exp(-(a - b)^2 / (2 * 1.5^2))
  xx = (sum(outer(v, v) * K) - sum(v^2)) / (1 - sum(v^2))
  yy = k(0.5, 2)  # (the test observations' own term, U-statistic)
  xy = sum(sapply(test$y, function(y) sum(v * k(x, y))))
  expect_equal(ilike:::do_predictive_score(prepared$recipe, prepared$constants, particles, log_weights,
                                           3L, 2, test, 1), 2 * (xx + yy - 2 * xy / 2), tolerance = 1e-12)
  expect_error(ilike:::do_predictive_score(prepared$recipe, prepared$constants, particles, log_weights,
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
  # (a synthetic likelihood takes a generator since abc.md QM-A recommendation 2, and every sbi kind that
  # simulates data, the ABC and Wasserstein ones included, since GB-19 S1)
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
  on.exit(unlink("gb_sgld", recursive = TRUE), add = TRUE)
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
  # (GB4-M) data tempering takes the terms in a random order too: each conditions on observed rows only
  random = ilike::compile(gb_forecast_file("energy_score(5)", point,
    c("algorithm smc {", "  move m = metropolis(norm_rw(phi, 0.2))", "  sequence = data(fraction, [0, 0.5, 1], factors = [s])",
      "  particles = 20", "}")))
  on.exit(unlink("gb_random_order", recursive = TRUE), add = TRUE)
  expect_true(is.finite(suppressMessages(ilike::SMC_with_MCMC(random, results_name = "gb_random_order", seed = 1))))
})

# (generalised-bayes.md RL1) rows = r: a prequential rule scores only the rows listed in the data variable r
gb_rows_file = function(rows, factor_rows = "rows = r", extra = character(0), y = gb_ar_y)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]"), paste0("  r = [", paste(rows, collapse = ", "), "] }"),
               "model {", "  phi ~ norm(0, 1)",
               paste0("  factor s = sbi(energy_score(5), forecast = cpp::forecast_y, data = y, ", factor_rows, ")"), "}", extra,
               "cpp {", "Data forecast_y(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               "{", "  arma::colvec y(1);", "  y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2);", "  return Data(\"y\", y);", "}",
               "}"), f)
  f
}

test_that("rows = r scores the rows listed: equal to from = k for k..T, and to the listed rows' terms, against R", {
  phi = 0.4; y = gb_ar_y; n = length(y)
  term = function(t) 2 * abs(y[t] - phi * y[t - 1])
  point = "parameters[\"phi\"][0] * data[\"y\"](t - 2)"
  from3 = ilike::evaluate_log(ilike::compile(gb_forecast_file("energy_score(5)", point, from = 3)), parameters = list(phi = phi), index = 2)
  rows3 = ilike::evaluate_log(ilike::compile(gb_rows_file(3:n)), parameters = list(phi = phi), index = 2)
  expect_equal(rows3, from3, tolerance = 1e-12)
  # two episodes stacked, rows 1-5 and 6-10: row 6 starts the second, so it is not scored
  listed = c(2:5, 7:10)
  expect_equal(ilike::evaluate_log(ilike::compile(gb_rows_file(listed)), parameters = list(phi = phi), index = 2),
               -sum(sapply(listed, term)), tolerance = 1e-12)
})

test_that("rows = r is refused where it does not apply", {
  expect_error(ilike::compile(gb_rows_file(2:10, "rows = r, from = 2")), "not both")
  expect_error(ilike::compile(gb_rows_file(2:10, "rows = [2, 3]")), "data variable")
  for (bad in list(c(2, 4, 3), c(2, 2, 3), c(0, 2), c(2, 11), c(2.5, 3)))
    expect_error(ilike::evaluate_log(ilike::compile(gb_rows_file(bad)), parameters = list(phi = 0.4), index = 2), "rows = r")
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.2, 0.9, 0.1]", "  r = [2, 3] }", "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(5), simulate = cpp::sim, data = y, rows = r)", "}", "cpp {",
               "Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ return Data(\"y\", arma::colvec(1, arma::fill::value(parameters[\"phi\"][0]))); }", "}"), f)
  expect_error(ilike::compile(f), "one row at a time")
})

# (generalised-bayes.md RL3) smc_draws, simulate_forecast and thompson_sampling
test_that("smc_draws resamples the final generation; simulate_forecast and thompson_sampling, against R", {
  on.exit(unlink("gb_draws", recursive = TRUE), add = TRUE)
  f = gb_rows_file(c(2:5, 7:10), extra = c("algorithm smc {", "  move m = metropolis(norm_rw(phi, 0.2))",
                                         "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)",
                                         "  particles = 30", "}"))
  recipe = ilike::compile(f)
  unlink("gb_draws", recursive = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "gb_draws", seed = 1))
  o = ilike::load_smc_output("gb_draws")
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]), ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  set.seed(2)
  draws = ilike::smc_draws("gb_draws", 1000)
  expect_length(draws, 1000)
  expect_identical(names(draws[[1]]), "phi")
  # systematic resampling: each particle drawn floor(n w) or ceiling(n w)
  # times, so a value held by several particles (resampled, then not moved) is
  # drawn between the sums of theirs
  phis = sapply(draws, function(p) p$phi)
  values = unique(last$Value)
  counts = sapply(values, function(v) sum(phis == v))
  low = sapply(values, function(v) sum(floor(1000 * w[last$Value == v])))
  high = sapply(values, function(v) sum(ceiling(1000 * w[last$Value == v])))
  expect_true(all(counts >= low & counts <= high))
  # the forecast of row 11 (beyond the data) from row 10, at each point: phi y[10] (point forecasts)
  x = ilike::simulate_forecast(recipe, list(phi = 0.4), t = 11, n = 2)
  expect_equal(x, matrix(0.4 * gb_ar_y[10], 2, 1), tolerance = 1e-12)
  several = ilike::simulate_forecast(recipe, draws[1:3], t = 4, data = list(y = gb_ar_y * 2))
  expect_equal(unlist(several), sapply(draws[1:3], function(p) p$phi) * 2 * gb_ar_y[3], tolerance = 1e-12)
  expect_error(ilike::simulate_forecast(recipe, list(phi = 0.4), t = 0), "whole number from 1")
  expect_error(ilike::simulate_forecast(recipe, list(phi = 0.4), t = 3, factor = 1), "not a scoring rule")
  # thompson_sampling averages q over smc_draws' points
  q = function(p, scale) c(up = scale * p$phi, down = -scale * p$phi)
  set.seed(3); ts = ilike::thompson_sampling("gb_draws", q, n = 40, scale = 2)
  set.seed(3); phi = sapply(ilike::smc_draws("gb_draws", 40), function(p) p$phi)
  expect_equal(unname(ts$values), c(2 * mean(phi), -2 * mean(phi)), tolerance = 1e-12)
  expect_identical(ts$action, if (mean(phi) > 0) "up" else "down")
  expect_length(ilike::thompson_sampling("gb_draws", q, scale = 1)$draws, 1)
  calls = 0
  uneven = function(p) { calls <<- calls + 1; if (calls == 1) 1 else c(1, 2) }
  expect_error(ilike::thompson_sampling("gb_draws", uneven, n = 2), "one value per action")
})

# (generalised-bayes.md GB4-M) one route for simulators given the data: a forecast is a simulator drawing one row at a
# time, f(rng, parameters, data, t), and with noise a generator h(parameters, u, data, t); a whole data set given the
# data needs no covariates; from = k for both
gb_route_cpp = c(
  "Data point_t(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
  "{ arma::colvec y(1); y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2); return Data(\"y\", y); }",
  "Data point_all(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
  "{ arma::colvec y = arma::vectorise(data[\"y\"]), x(y.n_elem); x(0) = 0.0; for (arma::uword i = 1; i < y.n_elem; ++i) x(i) = parameters[\"phi\"][0] * y(i - 1); return Data(\"y\", x); }",
  "Data noisy_t(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
  "{ arma::colvec u = arma::colvec(rnorm(rng, 1)); arma::colvec y(1); y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2) + u(0); return Data(\"y\", y); }",
  "template <class T> std::vector<T> gen_t(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data, int t)",
  "{ return std::vector<T>(1, parameters[\"phi\"][0] * data[\"y\"](t - 2) + u(0)); }",
  "arma::mat J_t(const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t)",
  "{ return arma::mat(1, 1, arma::fill::value(data[\"y\"](t - 2))); }",
  "template <class T> std::vector<T> gen_all(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data)",
  "{ arma::colvec y = arma::vectorise(data[\"y\"]); std::vector<T> x(y.n_elem); x[0] = T(u(0)); for (arma::uword i = 1; i < y.n_elem; ++i) x[i] = parameters[\"phi\"][0] * y(i - 1) + u(i); return x; }")
gb_route_r = c("r {",
  "point_r = function(parameters, data, t) as.numeric(parameters$phi) * as.vector(data$y)[t - 1]",
  "gen_r = function(parameters, u, data, t) as.numeric(parameters$phi) * as.vector(data$y)[t - 1] + u",
  "J_r = function(variable, parameters, u, data, t) matrix(as.vector(data$y)[t - 1], 1, 1)", "}")
gb_route_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(gb_ar_y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               paste0("  factor s = sbi(", factor, ")"), "}", extra, "cpp {", gb_route_cpp, "}"), f)
  f
}

test_that("forecasts are simulators given the data: one row at a time or whole data sets, generators, gradients", {
  p = list(phi = 0.4)
  ev = function(factor, extra = character(0)) ilike::evaluate_log(ilike::compile(gb_route_file(factor, extra)), parameters = p, index = 2, seed = 3)
  y = gb_ar_y; n = length(y)
  exact = -2 * sum(abs(y[-1] - 0.4 * y[-n]))
  # forecast = f is a simulator drawing one row at a time; a whole data set given the data, scored from row 2, is the same
  expect_equal(ev("energy_score(5), forecast = cpp::point_t, data = y, from = 2"), exact, tolerance = 1e-12)
  expect_equal(ev("energy_score(5), simulate = cpp::point_t, data = y, from = 2"), exact, tolerance = 1e-12)
  expect_equal(ev("energy_score(5), simulate = cpp::point_all, data = y, from = 2"), exact, tolerance = 1e-12)
  expect_equal(ev("energy_score(5), simulate = r::point_r(parameters, data, t), data = y, from = 2", gb_route_r), exact, tolerance = 1e-12)
  # a forecast written as a generator (forecast = h, noise = …, or generator = h) is the forecast with the same normals
  noisy = ev("energy_score(20), forecast = cpp::noisy_t, data = y, from = 2")
  expect_equal(ev("energy_score(20), forecast = cpp::gen_t, noise = normal(1), data = y, from = 2"), noisy, tolerance = 1e-12)
  expect_equal(ev("energy_score(20), generator = cpp::gen_t, noise = normal(1), data = y, from = 2"), noisy, tolerance = 1e-12)
  expect_equal(ev("energy_score(20), forecast = r::gen_r(parameters, u, data, t), noise = normal(1), data = y, from = 2", gb_route_r),
               noisy, tolerance = 1e-12)
  # gradients: automatic differentiation of each row, the user's row Jacobian in C++ and in R, and a whole data set's
  g = function(factor, extra = character(0)) ilike::check_gradient(ilike::compile(gb_route_file(factor, extra)), p, index = 2)
  auto = g("energy_score(20), forecast = cpp::gen_t, noise = normal(1), data = y, from = 2")
  expect_true(all(auto$error < 1e-6)); expect_true(all(abs(auto$gradient) > 1e-3))
  expect_equal(g("energy_score(20), forecast = cpp::gen_t, noise = normal(1), gradient = cpp::J_t, data = y, from = 2")$gradient,
               auto$gradient, tolerance = 1e-10)
  expect_equal(g("energy_score(20), forecast = r::gen_r(parameters, u, data, t), noise = normal(1), gradient = r::J_r(variable, parameters, u, data, t), data = y, from = 2",
                 gb_route_r)$gradient, auto$gradient, tolerance = 1e-10)
  whole = g("kernel_score(20, bandwidth = 1), generator = cpp::gen_all, noise = normal(1), data = y, from = 2")
  expect_true(all(whole$error < 1e-6)); expect_true(all(abs(whole$gradient) > 1e-3))
  # refused: covariates or quasi-random noise with a simulator drawing one row at a time, from for sl, a forecast of one argument too few
  refused = function(factor, message) expect_error(ilike::compile(gb_route_file(factor)), message)
  refused("energy_score(5), forecast = cpp::point_t, data = y, covariates = y", "needs no covariates")
  refused("energy_score(20), forecast = cpp::gen_t, noise = normal(1), data = y, random_numbers = rqmc", "quasi-random")
  refused("sl(20), simulate = cpp::point_all, data = y, from = 2", "the first row scored")
  refused("energy_score(5), forecast = cpp::point_all, data = y", "draws one row")
})

test_that("under SMC over the data, a forecast's rows are drawn when they enter", {
  # (GB4-L) 20 particles, 3 forecasts, rows 2 to 9, the sequence [0, 0.5, 1] with one move after each step: rows 6 to 9
  # are drawn only when they enter at 1 (20 particles x 3, and the setup's one), not for every proposal before
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.2, 0.9, 0.1, -0.6, 0.3, 1.4, 1.1, 0.2, -0.3] }", "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(3), forecast = cpp::fy, data = y, from = 2)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(phi, 0.3))", "  termination = iterations(1)",
               "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}", "cpp {",
               "Data fy(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               "{ arma::colvec y(1); y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2) + rnorm(rng, 0.0, 1.0); Rcpp::Rcout << \"ilike-forecast \" << t << \" \" << y(0) << std::endl; return Data(\"y\", y); }",
               "}"), f)
  on.exit(unlink("gb_rows_in", recursive = TRUE), add = TRUE)
  unlink("gb_rows_in", recursive = TRUE)
  out = capture.output(z <- suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "gb_rows_in", seed = 1)))
  drawn = do.call(rbind, strsplit(sub("ilike-forecast ", "", out[grepl("ilike-forecast", out)]), " "))
  rows = table(as.integer(drawn[, 1]))
  expect_equal(as.vector(rows[as.character(6:9)]), rep(61, 4))
  expect_true(all(rows[as.character(2:5)] > 61))
  # each particle's forecasts of a row drawn late have random numbers of their own: distinct but for the copies a
  # resampling made, which share their state (as when every row is drawn at once); with one seed for every particle
  # there would be 4
  expect_gt(length(unique(drawn[drawn[, 1] == "9", 2])), 30)
  expect_true(is.finite(z))
})

test_that("a forecast generator under SMC over the data, its rows drawn as they enter: Langevin moves against the exact posterior", {
  skip_on_cran()
  set.seed(7)
  y = numeric(30); for (t in 2:30) y[t] = 0.6 * y[t - 1] + rnorm(1)
  y = round(y, 3)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(50), forecast = cpp::gen_t, noise = normal(1), data = y, from = 2)", "}",
               "algorithm smc {", "  move m = metropolis_hastings(langevin(phi, [[0.02]], 1), smc_adapt = gaussian())",
               "  sequence = data(fraction, [0, 0.25, 0.5, 0.75, 1], factors = [s])", "  target = cess(0.9)", "  particles = 500", "}",
               "cpp {", gb_route_cpp, "}"), f)
  on.exit(unlink("gb_rows_langevin", recursive = TRUE), add = TRUE)
  unlink("gb_rows_langevin", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(f), results_name = "gb_rows_langevin", seed = 1)
  o = ilike::load_smc_output("gb_rows_langevin")
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "phi", ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  m_smc = sum(w * last$Value); s_smc = sqrt(sum(w * (last$Value - m_smc)^2))
  score = function(p) { z = y[-1] - p * y[-30]; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-1, 2, length = 3001)
  log_post = dnorm(grid, 0, 1, log = TRUE) - sapply(grid, score)
  q = exp(log_post - max(log_post)); q = q / sum(q)
  m = sum(grid * q); s = sqrt(sum((grid - m)^2 * q))
  expect_equal(m_smc, m, tolerance = 0.05)
  expect_equal(s_smc, s, tolerance = 0.15)
})

test_that("a prequential energy score written as a generator: Langevin moves against the exact posterior", {
  skip_on_cran()
  set.seed(7)
  y = numeric(30); for (t in 2:30) y[t] = 0.6 * y[t - 1] + rnorm(1)
  y = round(y, 3)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(50), forecast = cpp::gen_t, noise = normal(1), data = y, from = 2)", "}",
               "algorithm mcmc {", "  move m = metropolis_hastings(langevin(phi, [[0.02]], 1))", "  termination = iterations(20000)", "}",
               "cpp {", gb_route_cpp, "}"), f)
  on.exit(unlink("gb_route_langevin", recursive = TRUE), add = TRUE)
  unlink("gb_route_langevin", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "gb_route_langevin", seed = 1, initial_values = list(list(phi = 0.5)))
  o = ilike::load_mcmc_output("gb_route_langevin")
  v = o$Value[o$Iteration > 1000]
  score = function(p) { z = y[-1] - p * y[-30]; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-1, 2, length = 3001)
  log_post = dnorm(grid, 0, 1, log = TRUE) - sapply(grid, score)
  q = exp(log_post - max(log_post)); q = q / sum(q)
  m = sum(grid * q); s = sqrt(sum((grid - m)^2 * q))
  expect_equal(mean(v), m, tolerance = 0.05)
  expect_equal(sd(v), s, tolerance = 0.15)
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
  on.exit(unlink("gb_prequential", recursive = TRUE), add = TRUE)
  unlink("gb_prequential", recursive = TRUE)
  ilike::SMC_with_MCMC(recipe, results_name = "gb_prequential", seed = 1)
  o = ilike::load_smc_output("gb_prequential")
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "phi", ]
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
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, rate = 1)"),
                                      c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw(mu, 0.25 * diag(2)))",
                                        "  termination = iterations(40000)", "}")))
  on.exit(unlink("gb_pro", recursive = TRUE), add = TRUE)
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

# --- the exact route: debias = block_poisson(…) for scoring rules ---

gb_debias_file = function(debias, iterations = 300, points = 20, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1.2, 2.8, 1.9, 2.4, 0.7] }", "model {", "  theta ~ norm(0, 3)",
               paste0("  factor score = sbi(energy_score(", points, "), simulate = cpp::simulate_y, data = y", debias, ")"), "}",
               "algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 0.5))", paste0("  termination = iterations(", iterations, ")"), "}",
               extra, "cpp {", gb_normal_simulator, "}"), f)
  f
}

test_that("a debiased scoring rule: signs recorded, and the refusals", {
  on.exit(unlink("gb_debias_signs", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(gb_debias_file(", debias = block_poisson(blocks = 10)"))
  unlink("gb_debias_signs", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_debias_signs", seed = 1, initial_values = list(list(theta = 2)))
  o = ilike::load_mcmc_output("gb_debias_signs")
  expect_true("Sign" %in% names(o))
  expect_true(all(o$Sign %in% c(-1, 1)))
  expect_error(ilike::compile(gb_file("  factor s = sbi(sl(10), simulate = cpp::simulate_y, data = y, debias = block_poisson())",
                                      gb_normal_simulator)), "debiasing is for a scoring rule")
  expect_error(ilike::compile(gb_debias_file(", debias = block_poisson(pilots = 0)")), "at least 1")
  expect_error(ilike::compile(gb_debias_file(", debias = block_poisson(correlated = 1)")), "correlated = true | false", fixed = TRUE)
  expect_error(ilike::compile(gb_debias_file(", debias = roulette()")), "block_poisson")
})

test_that("debiased energy score: signed pseudo-marginal MCMC and importance sampling against the exact posterior and evidence", {
  skip_on_cran()
  on.exit(unlink(c("gb_debias_mcmc", "gb_debias_plain", "gb_debias_is"), recursive = TRUE), add = TRUE)
  y = c(1.2, 2.8, 1.9, 2.4, 0.7)
  score = function(t) { z = y - t; sum(2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi)) }
  grid = seq(-4, 8, length = 6001); h = grid[2] - grid[1]
  log_post = dnorm(grid, 0, 3, log = TRUE) - sapply(grid, score)
  evidence = sum(exp(log_post)) * h
  p = exp(log_post - max(log_post)); p = p / sum(p)
  m = sum(grid * p); s = sqrt(sum((grid - m)^2 * p))
  # signed pseudo-marginal MCMC, 20 simulations per estimate
  unlink("gb_debias_mcmc", recursive = TRUE)
  ilike::MCMC(ilike::compile(gb_debias_file(", debias = block_poisson(blocks = 20)", iterations = 20000)),
              results_name = "gb_debias_mcmc", seed = 1, initial_values = list(list(theta = 2)))
  o = ilike::load_mcmc_output("gb_debias_mcmc")
  b = o[o$ParameterName == "theta" & o$Iteration > 1000, ]
  signed_m = sum(b$Sign * b$Value) / sum(b$Sign)
  signed_s = sqrt(sum(b$Sign * (b$Value - signed_m)^2) / sum(b$Sign))
  expect_equal(signed_m, m, tolerance = 0.05)
  expect_equal(signed_s, s, tolerance = 0.1)
  # importance sampling from the prior: the signed evidence is unbiased
  is_recipe = ilike::compile(gb_debias_file(", debias = block_poisson(blocks = 20, correlated = false)",
                                            extra = c("algorithm is {", "  importance_points = 4000", "}")))
  z = suppressMessages(ilike::IS(is_recipe, algorithm = "is", results_name = "gb_debias_is", seed = 2))
  # (on the log scale: expect_equal's tolerance does not compare numbers this small relatively)
  expect_lt(abs(as.numeric(z) - log(evidence)), 0.1)
})

# --- discrepancies between data sets, and ABC on them (wasserstein_abc, mmd_abc) ---

gb_permutations = function(n) { if (n == 1) return(matrix(1)); p = gb_permutations(n - 1)
  do.call(rbind, lapply(1:n, function(k) cbind(k, ifelse(p >= k, p + 1, p)))) }
gb_brute_wasserstein = function(x, y, p = 1, curve = -1) {
  x = as.matrix(x); y = as.matrix(y); n = nrow(x)
  cost = outer(1:n, 1:n, Vectorize(function(i, j) (sqrt(sum((x[i, ] - y[j, ])^2)) + if (curve >= 0) curve * abs(i - j) else 0)^p))
  perms = gb_permutations(n)
  best = min(apply(perms, 1, function(s) sum(cost[cbind(1:n, s)])))
  (best / n)^(1 / p)
}
gb_d = function(x, y, kind = "wasserstein", p = 1, method = "exact", lags = integer(0), curve = -1, bandwidth = -1)
  ilike:::do_discrepancy(as.matrix(x), as.matrix(y), kind, p, method, as.integer(lags), curve, bandwidth)

test_that("Wasserstein distances and the MMD between data sets, against R", {
  set.seed(3)
  x = rnorm(6); y = rnorm(6, 1)
  expect_equal(gb_d(x, y, method = "sort"), mean(abs(sort(x) - sort(y))), tolerance = 1e-12)
  expect_equal(gb_d(x, y, method = "exact"), mean(abs(sort(x) - sort(y))), tolerance = 1e-12)
  expect_equal(gb_d(x, y, p = 2, method = "sort"), sqrt(mean((sort(x) - sort(y))^2)), tolerance = 1e-12)
  X = matrix(rnorm(12), 6); Y = matrix(rnorm(12, 0.5), 6)
  exact = gb_d(X, Y)
  expect_equal(exact, gb_brute_wasserstein(X, Y), tolerance = 1e-10)
  expect_equal(gb_d(X, Y, p = 2), gb_brute_wasserstein(X, Y, 2), tolerance = 1e-10)
  hilbert = gb_d(X, Y, method = "hilbert"); swapping = gb_d(X, Y, method = "swapping")
  expect_true(hilbert >= exact - 1e-12)
  expect_true(swapping >= exact - 1e-12 && swapping <= hilbert + 1e-12)
  # time series: a delay embedding (lags 0, 1) and curve matching
  s = cumsum(rnorm(7)); t = cumsum(rnorm(7))
  expect_equal(gb_d(s, t, lags = c(0, 1)), gb_brute_wasserstein(cbind(s[2:7], s[1:6]), cbind(t[2:7], t[1:6])), tolerance = 1e-10)
  expect_equal(gb_d(s[1:6], t[1:6], curve = 0.3), gb_brute_wasserstein(s[1:6], t[1:6], curve = 0.3), tolerance = 1e-10)
  # the MMD (V-statistic, Gaussian kernel)
  k = function(a, b) exp(-as.matrix(dist(rbind(a, b)))^2 / (2 * 0.8^2))
  K = k(X, Y); nx = 6
  mmd2 = mean(K[1:nx, 1:nx]) + mean(K[-(1:nx), -(1:nx)]) - 2 * mean(K[1:nx, -(1:nx)])
  expect_equal(gb_d(X, Y, kind = "mmd", bandwidth = 0.8), sqrt(mmd2), tolerance = 1e-12)
  # refusals
  expect_error(gb_d(X, Y, method = "sort"), "one-dimensional")
  expect_error(gb_d(x, y[1:5]), "rows")
  expect_error(gb_d(x, y, method = "nope"), "exact, sort, hilbert or swapping|sort, hilbert, swapping or exact")
})

gb_wabc_file = function(extra)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.8, 1.9, 1.1, 2.6, 0.4, 1.5, 2.2, 1.0, 1.7, 0.9] }", "model {", "  theta ~ norm(0, 2)",
               paste0("  factor sim = sbi(wasserstein_abc(number_of_points = 1, tolerance_variable = epsilon, tolerance = 0.4, method = sort",
                      extra, "), simulate = cpp::simulate_y, data = y)"), "}",
               "algorithm abc_smc {", "  move = metropolis(norm_rw(theta, 0.5), smc_adapt = gaussian(2.38))",
               "  termination = iterations(5)", "  sequence = parameter(epsilon, [Inf, 0.4])", "  target = cess(0.5)",
               "  particles = 2000", "}",
               "cpp {", "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec y(10); for (arma::uword i = 0; i < 10; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", y); }",
               "}"), f)
  f
}

test_that("wasserstein_abc refuses summaries", {
  f = gb_wabc_file("")
  lines = readLines(f)
  lines = sub("data = y)", "data = y, summaries = cpp::summaries)", lines, fixed = TRUE)
  lines = c(lines[-length(lines)], "Data summaries(const Data &data) { return data; }", "}")
  writeLines(lines, f)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "gb_wabc_refused", seed = 1), "takes no summaries")
  unlink("gb_wabc_refused", recursive = TRUE)
})

test_that("ABC-SMC with the Wasserstein distance agrees with rejection ABC at the same tolerance", {
  skip_on_cran()
  on.exit(unlink("gb_wabc", recursive = TRUE), add = TRUE)
  y = c(0.8, 1.9, 1.1, 2.6, 0.4, 1.5, 2.2, 1.0, 1.7, 0.9)
  unlink("gb_wabc", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(gb_wabc_file("")), results_name = "gb_wabc", seed = 1)
  o = ilike::load_smc_output("gb_wabc")
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "theta", ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  m = sum(w * last$Value); s = sqrt(sum(w * (last$Value - m)^2))
  # rejection ABC: the prior's draws whose simulated data are within W_1 = 0.4 of y
  set.seed(1)
  theta = rnorm(200000, 0, 2)
  sorted_y = sort(y)
  keep = vapply(theta, function(t) mean(abs(sort(rnorm(10, t, 1)) - sorted_y)) <= 0.4, logical(1))
  expect_gt(sum(keep), 1000)
  expect_equal(m, mean(theta[keep]), tolerance = 0.05)
  expect_equal(s, sd(theta[keep]), tolerance = 0.1)
})


# --- a learning rate on a likelihood written with ~ (rate y = w) ---

test_that("rate y = w on a likelihood written with ~: values and gradients scaled, and the refusals", {
  recipe = ilike::compile(gb_file(c("  for (i in 1:4) y[i] ~ norm(theta, 1)", "  rate y = 0.5")))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0.7), index = 2),
               0.5 * sum(dnorm(gb_y, 0.7, 1, log = TRUE)), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0.7), index = 1), dnorm(0.7, 0, 3, log = TRUE), tolerance = 1e-12)
  checked = ilike::check_gradient(recipe, list(theta = 0.7))
  expect_true(all(checked$error < 1e-5))
  expect_error(ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  rate y = 0.5",
                                            "  factor f = pro(y, copies = 2)"))), "give the learning rate to pro")
  expect_error(ilike::compile(gb_file(c("  for (i in 1:4) y[i] ~ norm(theta, 1)", "  rate y = 0.5", "  rate y = 2"))), "once|twice|already")
})

test_that("rate y = w: the power posterior of a normal mean by Langevin moves, against the exact one", {
  skip_on_cran()
  on.exit(unlink("gb_rate_tilde", recursive = TRUE), add = TRUE)
  f = gb_file(c("  for (i in 1:4) y[i] ~ norm(theta, 1)", "  rate y = 0.3"))
  writeLines(c(readLines(f), "algorithm mcmc {", "  move m = metropolis_hastings(langevin(theta, cov = 1, scale = 0.8))", "  termination = iterations(20000)", "}"), f)
  unlink("gb_rate_tilde", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "gb_rate_tilde", seed = 1)
  o = ilike::load_mcmc_output("gb_rate_tilde")
  theta = o$Value[o$ParameterName == "theta" & o$Iteration > 1000]
  precision = 1 / 9 + 0.3 * 4
  expect_equal(mean(theta), 0.3 * sum(gb_y) / precision, tolerance = 0.05)
  expect_equal(sd(theta), 1 / sqrt(precision), tolerance = 0.05)
})

# --- pro with vector parameters ---

gb_pro_x = c(-1, -0.5, 0, 0.5, 1, 1.5)
gb_pro_vector_file = function(model, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(gb_pro_y, collapse = ", "), "]"),
               paste0("       x = [", paste(gb_pro_x, collapse = ", "), "] }"), "constants { int n = 6 }",
               "model {", model, "}", extra), f)
  f
}
gb_pro_mixture = function(b) # b: one row per copy, (intercept, slope)
  sum(sapply(seq_along(gb_pro_y), function(i) log(mean(dnorm(gb_pro_y[i], b[, 1] + b[, 2] * gb_pro_x[i], 1)))))

test_that("pro with vector parameters: by elements, whole, and through a node, against R", {
  b = rbind(c(0.2, 0.5), c(1.0, -0.3), c(0.6, 1.1))
  lik = "  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], 1)"
  elements = ilike::compile(gb_pro_vector_file(c("  for (k in 1:2) b[k] ~ norm(0, 2)", lik, "  factor f = pro(y, copies = 3, rate = 0.5)")))
  expect_equal(ilike::evaluate_log(elements, parameters = list(b = b), index = 2), 0.5 * gb_pro_mixture(b), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(elements, parameters = list(b = b), index = 1), sum(dnorm(b, 0, 2, log = TRUE)), tolerance = 1e-12)
  whole = ilike::compile(gb_pro_vector_file(c("  b ~ mvnorm([0, 0], [[4, 0], [0, 4]])", lik, "  factor f = pro(y, copies = 3, rate = 1)")))
  expect_equal(ilike::evaluate_log(whole, parameters = list(b = b), index = 2), gb_pro_mixture(b), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(whole, parameters = list(b = b), index = 1), sum(dnorm(b, 0, 2, log = TRUE)), tolerance = 1e-12)
  # a scalar copied beside a vector, and a node read by the likelihood
  node = ilike::compile(gb_pro_vector_file(c("  a ~ norm(0, 2)", "  for (k in 1:1) c[k] ~ norm(0, 2)",
                                             "  for (i in 1:n) m[i] <- a + c[1] * x[i]", "  for (i in 1:n) y[i] ~ norm(m[i], 1)",
                                             "  factor f = pro(y, copies = 3, rate = 1)")))
  expect_equal(ilike::evaluate_log(node, parameters = list(a = b[, 1], c = matrix(b[, 2], 3, 1)), index = 2), gb_pro_mixture(b),
               tolerance = 1e-12)
})

# (GB-15) a copied distribution reading a node that reads copied parameters:
# each copy's distribution reads the node computed at that copy (the node is
# copied per copy), so the model is the one with the node's expression
# written in the distribution, exactly
test_that("pro: copied priors reading nodes of copied parameters are the priors with the nodes written in", {
  lik = c("  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], 1)", "  factor f = pro(y, copies = 3, rate = 0.5)")
  point = list(t = c(0.7, 1.9, 1.2), b = rbind(c(0.2, 0.5), c(1.0, -0.3), c(0.6, 1.1)))
  # a scalar node read by a vector's elements, through a second node
  with_nodes = ilike::compile(gb_pro_vector_file(c("  t ~ gamma(2, 1)", "  v <- 1 / t", "  s <- sqrt(v)",
                                                   "  for (k in 1:2) b[k] ~ norm(0, s)", lik)))
  written_in = ilike::compile(gb_pro_vector_file(c("  t ~ gamma(2, 1)", "  for (k in 1:2) b[k] ~ norm(0, sqrt(1 / t))", lik)))
  for (index in 1:2)
    expect_identical(ilike::evaluate_log(with_nodes, parameters = point, index = index),
                     ilike::evaluate_log(written_in, parameters = point, index = index))
  expect_equal(ilike::evaluate_log(with_nodes, parameters = point, index = 1),
               sum(dgamma(point$t, 2, 1, log = TRUE)) + sum(dnorm(point$b, 0, sqrt(1 / point$t), log = TRUE)), tolerance = 1e-12)
  # a node by its elements, read by the likelihood too
  by_elements = ilike::compile(gb_pro_vector_file(c("  t ~ gamma(2, 1)", "  for (k in 1:2) s[k] <- k / t", "  for (k in 1:2) b[k] ~ norm(0, s[k])",
                                                    "  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], s[1])",
                                                    "  factor f = pro(y, copies = 3, rate = 0.5)")))
  written = ilike::compile(gb_pro_vector_file(c("  t ~ gamma(2, 1)", "  for (k in 1:2) b[k] ~ norm(0, k / t)",
                                                "  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], 1 / t)",
                                                "  factor f = pro(y, copies = 3, rate = 0.5)")))
  for (index in 1:2)
    expect_equal(ilike::evaluate_log(by_elements, parameters = point, index = index),
                 ilike::evaluate_log(written, parameters = point, index = index), tolerance = 1e-12)
})

gb_pro_node_smc = function(prior, particles)
  c("algorithm smc {", "  move m1 = metropolis(mvnorm_rw(mu, 0.2 * diag(2)))", "  move m2 = metropolis(mvnorm_rw(t, 0.2 * diag(2)))",
    "  termination = iterations(5)", "  sequence = annealing(power, [0, 1], factors = [f])", "  target = cess(0.9)",
    paste0("  particles = ", particles), "}")
gb_pro_node_model = c("  t ~ gamma(2, 1)", "  s <- 1 / sqrt(t)", "  mu ~ norm(0, s)", "  for (i in 1:n) y[i] ~ norm(mu, 1)",
                      "  factor f = pro(y, copies = 2, rate = 1)")

test_that("pro with copied nodes: an SMC from the prior is the one with the nodes written in", {
  written = sub("  mu ~ norm(0, s)", "  mu ~ norm(0, 1 / sqrt(t))", gb_pro_node_model[-2], fixed = TRUE)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(gb_pro_file(gb_pro_node_model, gb_pro_node_smc(particles = 100))), seed = 1))
  z2 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(gb_pro_file(written, gb_pro_node_smc(particles = 100))), seed = 1))
  expect_identical(as.numeric(z1), as.numeric(z2))
})

test_that("pro with copied nodes in the priors: SMC against importance sampling in R", {
  skip_on_cran()
  on.exit(unlink("gb_pro_node", recursive = TRUE), add = TRUE)
  unlink("gb_pro_node", recursive = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(gb_pro_file(gb_pro_node_model, gb_pro_node_smc(particles = 4000))),
                                            results_name = "gb_pro_node", seed = 1))
  o = ilike::load_smc_output("gb_pro_node")
  o = o[o$Target == max(o$Target), ]
  o = o[o$Iteration == max(o$Iteration) & o$ParameterName == "mu", ]
  w = exp(o$LogWeight - max(o$LogWeight)); w = w / sum(w)
  # t_j ~ gamma(2, 1), mu_j | t_j ~ N(0, 1 / sqrt(t_j)), weighted by the mixture's likelihood (rate 1)
  set.seed(1)
  N = 400000
  t = matrix(rgamma(2 * N, 2, 1), N, 2)
  mu = matrix(rnorm(2 * N, 0, 1 / sqrt(t)), N, 2)
  log_l = rowSums(sapply(gb_pro_y, function(v) log((dnorm(v, mu[, 1], 1) + dnorm(v, mu[, 2], 1)) / 2)))
  m = max(log_l); iw = exp(log_l - m)
  exact_z = m + log(mean(iw))
  iw = iw / sum(iw)
  exact_mean = sum(iw * (mu[, 1] + mu[, 2]) / 2)
  exact_sd = sqrt(sum(iw * (mu[, 1]^2 + mu[, 2]^2) / 2) - exact_mean^2)
  expect_lt(abs(as.numeric(z) - exact_z), 0.1)
  # (one row per particle and copy: the weights over the rows pool the two copies)
  expect_equal(sum(w * o$Value), exact_mean, tolerance = 0.05)
  expect_equal(sqrt(sum(w * o$Value^2) - sum(w * o$Value)^2), exact_sd, tolerance = 0.05)
})

test_that("pro with vector parameters: the refusals", {
  lik = c("  for (i in 1:n) y[i] ~ norm(B[1, 1] + B[1, 2] * x[i], 1)", "  factor f = pro(y, copies = 2)")
  # (GB-17) a matrix is copied as B_1, B_2: a move naming B is refused, naming the copies
  expect_error(ilike::compile(gb_pro_vector_file(c("  for (j in 1:2) for (k in 1:2) B[j, k] ~ norm(0, 2)", lik),
                                                 c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw(B, 0.3 * diag(8)))",
                                                   "  termination = iterations(10)", "}"))), "B_1 and B_2")
  # (GB-15) a node read by a copied distribution, written whole from a whole copied vector
  expect_error(ilike::compile(gb_pro_vector_file(c("  b ~ mvnorm([0, 0], [[4, 0], [0, 4]])", "  s <- exp(b)", "  for (k in 1:2) c[k] ~ norm(0, s[k])",
                                                   "  for (i in 1:n) y[i] ~ norm(b[1] + c[2] * x[i], 1)", "  factor f = pro(y, copies = 2)"))),
               "whole vector")
  expect_error(ilike::compile(gb_pro_vector_file(c("  for (k in 1:2) { b[k] ~ norm(0, 2)", "  z[k] ~ norm(0, 1) }",
                                                   "  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], 1)", "  factor f = pro(y, copies = 2)"))),
               NA) # (both are copied: allowed)
  expect_error(ilike::compile(gb_pro_vector_file(c("  for (k in 1:2) { b[k] ~ norm(0, 2)", "  w[k] <- 2 * b[k] }",
                                                   "  for (i in 1:n) y[i] ~ norm(w[1] + w[2] * x[i], 1)", "  factor f = pro(y, copies = 2)"))),
               "loops of their own")
})

test_that("pro with a vector parameter and two copies: MCMC against importance sampling in R", {
  skip_on_cran()
  on.exit(unlink("gb_pro_vector", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(gb_pro_vector_file(c("  for (k in 1:2) b[k] ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(b[1] + b[2] * x[i], 1)",
                                               "  factor f = pro(y, copies = 2, rate = 1)"),
                                             c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw(b, 0.3 * diag(4)))",
                                               "  termination = iterations(200000)", "}")))
  unlink("gb_pro_vector", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_pro_vector", seed = 1, initial_values = list(list(b = rbind(c(0.5, 0.5), c(1, 0)))))
  o = ilike::load_mcmc_output("gb_pro_vector")
  o = o[o$Iteration > 5000 & o$ParameterName == "b", ]
  # the copies are exchangeable: pooled over them, the intercepts and the slopes (b[j, 1] and b[j, 2])
  intercept = o$Value[o$Dimension %in% c(1, 2)]
  slope = o$Value[o$Dimension %in% c(3, 4)]
  set.seed(1)
  N = 400000
  draws = matrix(rnorm(4 * N, 0, 2), N, 4) # (b11, b21, b12, b22): column-major, as the output's dimensions
  log_w = rowSums(sapply(seq_along(gb_pro_y), function(i)
    log((dnorm(gb_pro_y[i], draws[, 1] + draws[, 3] * gb_pro_x[i], 1) + dnorm(gb_pro_y[i], draws[, 2] + draws[, 4] * gb_pro_x[i], 1)) / 2)))
  w = exp(log_w - max(log_w)); w = w / sum(w)
  m_intercept = sum(w * draws[, 1]); m_slope = sum(w * draws[, 3])
  s_intercept = sqrt(sum(w * (draws[, 1] - m_intercept)^2)); s_slope = sqrt(sum(w * (draws[, 3] - m_slope)^2))
  # (the copies swap places slowly, so the chain's means are compared in units of the posterior sd)
  expect_lt(abs(mean(intercept) - m_intercept), 0.1 * s_intercept)
  expect_lt(abs(mean(slope) - m_slope), 0.1 * s_slope)
  expect_equal(sd(intercept), s_intercept, tolerance = 0.1)
  expect_equal(sd(slope), s_slope, tolerance = 0.1)
})

# (GB-17) matrix parameters: each copy is a parameter of its own, B_1 ... B_m, with B's priors written once per copy
# (by elements, by rows, or whole), and the likelihood reading B as each copy's matrix in turn
gb_pro_matrices = list(matrix(c(0.2, 0.3, 0.5, -0.1), 2), matrix(c(1.0, 0.4, -0.3, 0.2), 2), matrix(c(0.6, -0.2, 1.1, 0.7), 2))

test_that("pro with matrix parameters: by elements, by rows, whole, beside a copied scalar, and gradients, against R", {
  B = gb_pro_matrices
  p = list(B_1 = B[[1]], B_2 = B[[2]], B_3 = B[[3]])
  b = t(sapply(B, function(m) m[1, ]))
  lik = "  for (i in 1:n) y[i] ~ norm(B[1, 1] + B[1, 2] * x[i], 1)"
  elements = ilike::compile(gb_pro_vector_file(c("  for (j in 1:2) for (k in 1:2) B[j, k] ~ norm(0, 2)", lik,
                                                 "  factor f = pro(y, copies = 3, rate = 0.5)")))
  expect_equal(ilike::evaluate_log(elements, parameters = p, index = 2), 0.5 * gb_pro_mixture(b), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(elements, parameters = p, index = 1), sum(dnorm(unlist(B), 0, 2, log = TRUE)), tolerance = 1e-12)
  rows = ilike::compile(gb_pro_vector_file(c("  for (j in 1:2) B[j, ] ~ mvnorm([0, 0], [[4, 0], [0, 4]])", lik,
                                             "  factor f = pro(y, copies = 3, rate = 1)")))
  expect_equal(ilike::evaluate_log(rows, parameters = p, index = 2), gb_pro_mixture(b), tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(rows, parameters = p, index = 1), sum(dnorm(unlist(B), 0, 2, log = TRUE)), tolerance = 1e-12)
  # a copied scalar read by the matrix's prior: copy k's prior reads mu's copy k
  mixed = ilike::compile(gb_pro_vector_file(c("  mu ~ norm(0, 2)", "  for (j in 1:2) for (k in 1:2) B[j, k] ~ norm(mu, 1)", lik,
                                              "  factor f = pro(y, copies = 3, rate = 1)")))
  mu = c(0.1, -0.4, 0.7)
  expect_equal(ilike::evaluate_log(mixed, parameters = c(p, list(mu = mu)), index = 1),
               sum(dnorm(mu, 0, 2, log = TRUE)) + sum(sapply(1:3, function(k) sum(dnorm(B[[k]], mu[k], 1, log = TRUE)))), tolerance = 1e-12)
  # whole, by wishart
  S = list(S_1 = matrix(c(2, 0.3, 0.3, 1), 2), S_2 = matrix(c(1, -0.2, -0.2, 0.5), 2))
  whole = ilike::compile(gb_pro_vector_file(c("  S ~ wishart(3, [[1, 0], [0, 1]])", "  for (i in 1:n) y[i] ~ norm(0, 1 / sqrt(S[1, 1]))",
                                              "  factor f = pro(y, copies = 2, rate = 1)")))
  expect_equal(ilike::evaluate_log(whole, parameters = S, index = 2),
               sum(sapply(gb_pro_y, function(v) log(mean(c(dnorm(v, 0, 1 / sqrt(2)), dnorm(v, 0, 1)))))), tolerance = 1e-12)
  # the gradient with respect to each copy (B's second row is not read: no gradient there)
  checked = ilike::check_gradient(elements, p, index = 2)
  expect_true(all(checked$error < 1e-6))
  # a scoring rule through a generator reading the matrix
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6] }", "model {", "  for (j in 1:2) for (k in 1:2) B[j, k] ~ norm(0, 2)",
               "  factor s = sbi(energy_score(20), generator = cpp::generate_b, noise = cpp::draw_u, data = y)",
               "  factor f = pro(s, copies = 2, rate = 0.7)", "}", "cpp {", "template <class T>",
               "std::vector<T> generate_b(const ParametersT<T> &parameters, const arma::colvec &u)",
               "{ return std::vector<T>(1, parameters[\"B\"](0, 0) + exp(parameters[\"B\"](1, 1)) * u(0)); }",
               "arma::colvec draw_u(RandomNumberGenerator &rng)", "{ return arma::colvec(1, arma::fill::value(rnorm(rng, 0.0, 1.0))); }", "}"), f)
  rule = ilike::compile(f)
  checked = ilike::check_gradient(rule, list(B_1 = B[[1]], B_2 = B[[2]]), index = 2)
  expect_true(all(checked$error < 1e-5))
})

test_that("pro with a matrix parameter and two copies: MCMC against importance sampling in R", {
  skip_on_cran()
  on.exit(unlink("gb_pro_matrix", recursive = TRUE), add = TRUE)
  # the vector test's model, with the coefficients as a 1 x 2 matrix written by rows
  recipe = ilike::compile(gb_pro_vector_file(c("  B[1, ] ~ mvnorm([0, 0], [[4, 0], [0, 4]])",
                                               "  for (i in 1:n) y[i] ~ norm(B[1, 1] + B[1, 2] * x[i], 1)",
                                               "  factor f = pro(y, copies = 2, rate = 1)"),
                                             c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw([B_1, B_2], 0.3 * diag(4)))",
                                               "  termination = iterations(200000)", "}")))
  unlink("gb_pro_matrix", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_pro_matrix", seed = 1,
              initial_values = list(list(B_1 = matrix(c(0.5, 0.5), 1), B_2 = matrix(c(1, 0), 1))))
  o = ilike::load_mcmc_output("gb_pro_matrix")
  expect_setequal(unique(o$ParameterName), c("B_1", "B_2"))
  o = o[o$Iteration > 5000, ]
  intercept = o$Value[o$Dimension == 1]
  slope = o$Value[o$Dimension == 2]
  set.seed(1)
  N = 400000
  draws = matrix(rnorm(4 * N, 0, 2), N, 4)
  log_w = rowSums(sapply(seq_along(gb_pro_y), function(i)
    log((dnorm(gb_pro_y[i], draws[, 1] + draws[, 3] * gb_pro_x[i], 1) + dnorm(gb_pro_y[i], draws[, 2] + draws[, 4] * gb_pro_x[i], 1)) / 2)))
  w = exp(log_w - max(log_w)); w = w / sum(w)
  m_intercept = sum(w * draws[, 1]); m_slope = sum(w * draws[, 3])
  s_intercept = sqrt(sum(w * (draws[, 1] - m_intercept)^2)); s_slope = sqrt(sum(w * (draws[, 3] - m_slope)^2))
  expect_lt(abs(mean(intercept) - m_intercept), 0.1 * s_intercept)
  expect_lt(abs(mean(slope) - m_slope), 0.1 * s_slope)
  expect_equal(sd(intercept), s_intercept, tolerance = 0.1)
  expect_equal(sd(slope), s_slope, tolerance = 0.1)
})

# --- gradients of pro factors ---

test_that("pro gradients: the log score (scalars, a vector, a node) and a scoring rule through its generator, against finite differences", {
  three = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)",
                                       "  factor f = pro(y, copies = 3, rate = 0.5)")))
  checked = ilike::check_gradient(three, list(mu = c(-0.2, 0.8, 1.5)), index = 2)
  expect_true(all(checked$error < 1e-5))
  expect_true(all(abs(checked$gradient) > 1e-3))
  b = rbind(c(0.2, 0.5), c(1.0, -0.3), c(0.6, 1.1))
  vector = ilike::compile(gb_pro_vector_file(c("  for (k in 1:2) b[k] ~ norm(0, 2)", "  for (i in 1:n) m[i] <- b[1] + b[2] * x[i]",
                                               "  for (i in 1:n) y[i] ~ norm(m[i], 1)", "  factor f = pro(y, copies = 3)")))
  checked = ilike::check_gradient(vector, list(b = b), index = 2)
  expect_true(all(checked$error < 1e-5))
  # the responsibilities: a copy far from every observation gets (almost) no gradient
  far = ilike::check_gradient(three, list(mu = c(0.5, 1.0, 40)), index = 2)
  expect_lt(abs(far$gradient[3]), 1e-10)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6] }", "model {", "  mu ~ norm(0, 3)", "  ls ~ norm(0, 1)",
               "  factor s = sbi(energy_score(20), generator = cpp::generate_y, noise = cpp::draw_u, data = y)",
               "  factor f = pro(s, copies = 2, rate = 0.7)", "}", "cpp {", gb_generator_cpp, "}"), f)
  rule = ilike::compile(f)
  checked = ilike::check_gradient(rule, list(mu = c(0.5, 1.2), ls = c(0.2, -0.1)), index = 2)
  expect_true(all(checked$error < 1e-5))
  expect_true(all(abs(checked$gradient) > 1e-3))
})

# (GB-18) the generator's Jacobian given by the user, gradient = J(variable, parameters, u), in C++ or another
# language (the generator then too): the same estimate and gradient as automatic differentiation of a template
gb_user_head = c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6] }", "model {", "  mu ~ norm(0, 3)", "  ls ~ norm(0, 1)")
gb_user_cpp = c("std::vector<double> hp(const Parameters &parameters, const arma::colvec &u)",
                "{ return std::vector<double>(1, parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(0)); }",
                "arma::mat J(const std::string &variable, const Parameters &parameters, const arma::colvec &u)",
                "{ if (variable == \"mu\") return arma::mat(1, 1, arma::fill::ones); return arma::mat(1, 1, arma::fill::value(exp(parameters[\"ls\"][0]) * u(0))); }")
gb_user_r = c("r {", "hr = function(parameters, u) parameters$mu + exp(parameters$ls) * u",
              "Jr = function(variable, parameters, u) if (variable == \"mu\") matrix(1, 1, 1) else matrix(exp(parameters$ls) * u, 1, 1)", "}")
gb_user_template = c("template <class T>", "std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u)",
                     "{ return std::vector<T>(1, parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(0)); }")
gb_user_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(gb_user_head, factor, "}", extra), f)
  f
}

test_that("a scoring rule with the generator's Jacobian given by the user: C++ and R, against automatic differentiation", {
  rule = "  factor s = sbi(energy_score(20), "
  auto = ilike::compile(gb_user_file(paste0(rule, "generator = cpp::h, noise = normal(1), data = y)"), c("cpp {", gb_user_template, "}")))
  named = ilike::compile(gb_user_file(paste0(rule, "generator = cpp::h, noise = normal(1), gradient = autodiff, data = y)"),
                                      c("cpp {", gb_user_template, "}")))
  cpp = ilike::compile(gb_user_file(paste0(rule, "generator = cpp::hp, noise = normal(1), gradient = cpp::J, data = y)"),
                                    c("cpp {", gb_user_cpp, "}")))
  r = ilike::compile(gb_user_file(paste0(rule, "generator = r::hr(parameters, u), noise = normal(1), gradient = r::Jr(variable, parameters, u), data = y)"),
                                  gb_user_r))
  p = list(mu = 0.5, ls = 0.2)
  values = sapply(list(auto, named, cpp, r), function(x) ilike::evaluate_log(x, parameters = p, index = 3, seed = 3))
  expect_equal(values, rep(values[1], 4), tolerance = 1e-12)
  gradients = lapply(list(auto, named, cpp, r), function(x) ilike::check_gradient(x, p, index = 3))
  for (k in 2:4)
    expect_equal(gradients[[k]]$gradient, gradients[[1]]$gradient, tolerance = 1e-12)
  expect_true(all(gradients[[3]]$error < 1e-6))
  expect_true(all(abs(gradients[[3]]$gradient) > 1e-3))
  # a plain generator without its Jacobian: no gradient, and a gradient move says what to give
  plain = ilike::compile(gb_user_file(paste0(rule, "generator = cpp::hp, noise = normal(1), data = y)"), c("cpp {", gb_user_cpp, "}")))
  expect_equal(ilike::evaluate_log(plain, parameters = p, index = 3, seed = 3), values[1], tolerance = 1e-12)
  expect_error(ilike::check_gradient(plain, p, index = 3), "gradient = J")
  # refusals
  expect_error(ilike::compile(gb_user_file(paste0(rule, "simulate = cpp::s, gradient = cpp::J, data = y)"), c("cpp {", gb_user_cpp, "}"))),
               "needs one")
  expect_error(ilike::compile(gb_user_file(paste0(rule, "generator = r::hr(parameters, u), noise = normal(1), gradient = autodiff, data = y)"), gb_user_r)),
               "template")
  expect_error(ilike::compile(gb_user_file(paste0(rule, "generator = cpp::hp, noise = normal(1), gradient = autodiff, data = y)"),
                                           c("cpp {", gb_user_cpp, "}"))), "template")
  # (a synthetic likelihood and a Gaussian-kernel ABC likelihood take a gradient since GB-19 S2; a uniform kernel does not)
  expect_error(ilike::compile(gb_user_file("  factor s = sbi(euclidean_uniform_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 1), generator = cpp::hp, noise = normal(1), gradient = cpp::J, data = y)",
                                           c("cpp {", gb_user_cpp, "}"))), "uniform kernel")
})

test_that("the user's Jacobian in R and Python: Langevin moves as with automatic differentiation, and Python's estimate and gradient", {
  skip_on_cran()
  rule = "  factor s = sbi(energy_score(20), "
  alg = c("algorithm mala {", "  move m = metropolis_hastings(langevin([mu, ls], cov = diag(2), scale = 0.3))", "  termination = iterations(200)", "}")
  run = function(file, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    unlink(name, recursive = TRUE)
    ilike::MCMC(ilike::compile(file), results_name = name, seed = 1, initial_values = list(list(mu = 0.5, ls = 0.2)))
    ilike::load_mcmc_output(name)$Value
  }
  auto = run(gb_user_file(paste0(rule, "generator = cpp::h, noise = normal(1), data = y)"), c(alg, "cpp {", gb_user_template, "}")), "gb_user_a")
  r = run(gb_user_file(paste0(rule, "generator = r::hr(parameters, u), noise = normal(1), gradient = r::Jr(variable, parameters, u), data = y)"),
          c(alg, gb_user_r)), "gb_user_r")
  # (the same chain, up to the rounding of exp in R and in C++)
  expect_equal(r, auto, tolerance = 1e-12)
  expect_gt(length(unique(auto)), 50)
  skip_if_not(reticulate::py_available(initialize = TRUE) && reticulate::py_module_available("numpy"))
  python = ilike::compile(gb_user_file(paste0(rule, "generator = py::hp(parameters, u), noise = normal(1), gradient = py::Jp(variable, parameters, u), data = y)"),
                                       c("py {", "import numpy", "def hp(parameters, u):", "    u = numpy.atleast_1d(u)",
                                         "    return numpy.array([numpy.asarray(parameters['mu']).item() + numpy.exp(numpy.asarray(parameters['ls']).item()) * u[0]])",
                                         "def Jp(variable, parameters, u):", "    u = numpy.atleast_1d(u)", "    if variable == 'mu':",
                                         "        return numpy.ones((1, 1))",
                                         "    return numpy.array([[numpy.exp(numpy.asarray(parameters['ls']).item()) * u[0]]])", "}")))
  cpp = ilike::compile(gb_user_file(paste0(rule, "generator = cpp::hp, noise = normal(1), gradient = cpp::J, data = y)"), c("cpp {", gb_user_cpp, "}")))
  p = list(mu = 0.5, ls = 0.2)
  expect_equal(ilike::evaluate_log(python, parameters = p, index = 3, seed = 3), ilike::evaluate_log(cpp, parameters = p, index = 3, seed = 3),
               tolerance = 1e-12)
  expect_equal(ilike::check_gradient(python, p, index = 3)$gradient, ilike::check_gradient(cpp, p, index = 3)$gradient, tolerance = 1e-12)
})

# (GB-19 S1) generators for every sbi kind, several data variables returned by name, and summaries: each the same
# estimate as the simulator drawing the same normals (ilike's generator gives the noise in the same order)
gb_gen_data = c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6]; z = [0.5, 0.2, -0.1, 1.4, 1.1, 0.8] }", "model {", "  mu ~ norm(0, 3)")
gb_gen_cpp = c("cpp {",
  "template <class T> std::vector<T> gy(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::vector<T> x(6); for (int i = 0; i < 6; ++i) x[i] = parameters[\"mu\"][0] + u(i); return x; }",
  "Data sy(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ arma::colvec x(6); for (int i = 0; i < 6; ++i) x(i) = parameters[\"mu\"][0] + rnorm(rng, 0.0, 1.0); return Data(\"y\", x); }",
  "template <class T> std::map<std::string, std::vector<T>> gyz(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::map<std::string, std::vector<T>> x; x[\"y\"] = std::vector<T>(1, parameters[\"mu\"][0] + u(0)); x[\"z\"] = std::vector<T>(1, 0.5 * parameters[\"mu\"][0] + u(1)); return x; }",
  "Data syz(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ Data out; out[\"y\"] = arma::colvec(1, arma::fill::value(parameters[\"mu\"][0] + rnorm(rng, 0.0, 1.0))); out[\"z\"] = arma::colvec(1, arma::fill::value(0.5 * parameters[\"mu\"][0] + rnorm(rng, 0.0, 1.0))); return out; }",
  "template <class T> std::map<std::string, std::vector<T>> gwz(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::map<std::string, std::vector<T>> x; x[\"y\"] = std::vector<T>(6); x[\"z\"] = std::vector<T>(6); for (int i = 0; i < 6; ++i) { x[\"y\"][i] = parameters[\"mu\"][0] + u(i); x[\"z\"][i] = 0.5 * parameters[\"mu\"][0] + u(6 + i); } return x; }",
  "Data swz(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ arma::colvec y(6), z(6); for (int i = 0; i < 6; ++i) y(i) = parameters[\"mu\"][0] + rnorm(rng, 0.0, 1.0); for (int i = 0; i < 6; ++i) z(i) = 0.5 * parameters[\"mu\"][0] + rnorm(rng, 0.0, 1.0); Data out; out[\"y\"] = y; out[\"z\"] = z; return out; }",
  "Data summ(const Data &data)",
  "{ arma::colvec s(2); s(0) = arma::mean(arma::vectorise(data[\"y\"])); s(1) = arma::stddev(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }",
  "Data summrow(const Data &data)",
  "{ arma::rowvec s(2); s(0) = arma::mean(arma::vectorise(data[\"y\"])); s(1) = arma::stddev(arma::vectorise(data[\"y\"])); Data out; out[\"y\"] = arma::mat(s); return out; }", "}")
gb_gen_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(gb_gen_data, factor, "}", extra, gb_gen_cpp,
               "r {", "hr = function(parameters, u) list(y = parameters$mu + u[1], z = 0.5 * parameters$mu + u[2])", "}"), f)
  f
}

test_that("generators for every sbi kind, with several data variables by name and with summaries: the simulator's estimate", {
  ev = function(factor) ilike::evaluate_log(ilike::compile(gb_gen_file(factor)), parameters = list(mu = 0.4), index = 2, seed = 5)
  same = function(generator, simulator) expect_equal(ev(generator), ev(simulator), tolerance = 1e-12)
  abc = "euclidean_uniform_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 1.5)"
  gabc = "gaussian_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.7)"
  for (kind in c(abc, gabc, "sl(20)"))
    same(paste0("  factor s = sbi(", kind, ", generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::summ)"),
         paste0("  factor s = sbi(", kind, ", simulate = cpp::sy, data = y, summaries = cpp::summ)"))
  for (kind in c("wasserstein_abc(20, tolerance_variable = epsilon, tolerance = 2, kernel = gaussian)",
                 "mmd_abc(20, tolerance_variable = epsilon, tolerance = 1, kernel = gaussian)"))
    same(paste0("  factor s = sbi(", kind, ", generator = cpp::gwz, noise = normal(12), data = [y, z])"),
         paste0("  factor s = sbi(", kind, ", simulate = cpp::swz, data = [y, z])"))
  same("  factor s = sbi(energy_score(20), generator = cpp::gyz, noise = normal(2), data = [y, z])",
       "  factor s = sbi(energy_score(20), simulate = cpp::syz, data = [y, z])")
  same("  factor s = sbi(energy_score(20), generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::summrow)",
       "  factor s = sbi(energy_score(20), simulate = cpp::sy, data = y, summaries = cpp::summrow)")
  # in R, the variables as a named list
  same("  factor s = sbi(energy_score(20), generator = r::hr(parameters, u), noise = normal(2), data = [y, z])",
       "  factor s = sbi(energy_score(20), simulate = cpp::syz, data = [y, z])")
  # the gradient through a generator of several variables
  checked = ilike::check_gradient(ilike::compile(gb_gen_file("  factor s = sbi(energy_score(20), generator = cpp::gyz, noise = normal(2), data = [y, z])")),
                                  list(mu = 0.4), index = 2)
  expect_true(all(checked$error < 1e-6))
  # refusals: a gradient through summaries, or of an ABC likelihood; several variables not by name
  expect_error(ilike::compile(gb_gen_file("  factor s = sbi(energy_score(20), generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::summrow, gradient = autodiff)")),
               "through summaries")
  expect_error(ilike::compile(gb_gen_file(paste0("  factor s = sbi(", abc, ", generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::summ, gradient = autodiff)"))),
               "uniform kernel")
  expect_error(ev("  factor s = sbi(energy_score(20), generator = cpp::gy, noise = normal(6), data = [y, z])"), "by name")
})

test_that("a generator of two variables: Langevin moves with its gradient against Metropolis moves on the simulator", {
  skip_on_cran()
  run = function(factor, move, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    unlink(name, recursive = TRUE)
    r = ilike::compile(gb_gen_file(factor, c("algorithm mcmc {", paste0("  move m = ", move), "  termination = iterations(30000)", "}")))
    ilike::MCMC(r, results_name = name, seed = 1, initial_values = list(list(mu = 0.5)))
    o = ilike::load_mcmc_output(name)
    o$Value[o$Iteration > 2000]
  }
  langevin = run("  factor s = sbi(energy_score(20), generator = cpp::gyz, noise = normal(2), data = [y, z])",
                 "metropolis_hastings(langevin(mu, cov = 1, scale = 0.4))", "gb_gen_langevin")
  metropolis = run("  factor s = sbi(energy_score(20), simulate = cpp::syz, data = [y, z])", "metropolis(norm_rw(mu, 0.4))", "gb_gen_metropolis")
  # (the same pseudo-marginal target, by two different moves)
  expect_lt(abs(mean(langevin) - mean(metropolis)), 0.1 * sd(metropolis))
  expect_equal(sd(langevin), sd(metropolis), tolerance = 0.1)
})

# (GB-19 S2) gradients through summaries (their Jacobian by automatic differentiation of a template summary
# function, or given, in C++ or R) for a scoring rule and a synthetic likelihood, and a synthetic likelihood's own
gb_sum_data = c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6] }", "model {", "  mu ~ norm(0, 3)", "  ls ~ norm(0, 1)")
gb_sum_cpp = c("cpp {",
  "template <class T> std::vector<T> gy(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::vector<T> x(6); for (int i = 0; i < 6; ++i) x[i] = parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(i); return x; }",
  "template <class T> std::vector<T> st(const std::vector<T> &x)",
  "{ T m = 0.0; for (size_t i = 0; i < x.size(); ++i) m += x[i]; m /= double(x.size()); T v = 0.0; for (size_t i = 0; i < x.size(); ++i) v += (x[i] - m) * (x[i] - m); v /= double(x.size() - 1); std::vector<T> s(2); s[0] = m; s[1] = v; return s; }",
  "Data sd(const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"y\"]); arma::rowvec s(2); s(0) = arma::mean(x); s(1) = arma::var(x); Data out; out[\"y\"] = arma::mat(s); return out; }",
  "arma::mat Js(const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"y\"]); double n = x.n_elem; double m = arma::mean(x); arma::mat J(2, x.n_elem); for (arma::uword i = 0; i < x.n_elem; ++i) { J(0, i) = 1.0 / n; J(1, i) = 2.0 * (x(i) - m) / (n - 1.0); } return J; }", "}")
gb_sum_r = c("r {", "Jr = function(data) { x = as.vector(data$y); n = length(x); rbind(rep(1 / n, n), 2 * (x - mean(x)) / (n - 1)) }", "}")
gb_sum_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(gb_sum_data, factor, "}", extra, gb_sum_cpp, gb_sum_r), f)
  f
}

test_that("gradients through summaries and of a synthetic likelihood, against finite differences", {
  p = list(mu = 0.4, ls = -0.2)
  gradient = function(factor) ilike::check_gradient(ilike::compile(gb_sum_file(factor)), p, index = 3)
  gen = "generator = cpp::gy, noise = normal(6), data = y"
  for (rule in c("energy_score(20)", "sl(20)"))
  {
    template = gradient(paste0("  factor s = sbi(", rule, ", ", gen, ", summaries = cpp::st)"))
    given = gradient(paste0("  factor s = sbi(", rule, ", ", gen, ", summaries = cpp::sd, summaries_gradient = cpp::Js)"))
    in_r = gradient(paste0("  factor s = sbi(", rule, ", ", gen, ", summaries = cpp::sd, summaries_gradient = r::Jr(data))"))
    expect_true(all(template$error < 1e-8))
    expect_true(all(abs(template$gradient) > 1e-3))
    expect_equal(given$gradient, template$gradient, tolerance = 1e-10)
    expect_equal(in_r$gradient, template$gradient, tolerance = 1e-10)
  }
  # a synthetic likelihood of the simulations themselves
  raw = gradient(paste0("  factor s = sbi(sl(20), ", gen, ")"))
  expect_true(all(raw$error < 1e-8))
  # refusals: summaries without their Jacobian; summaries_gradient without summaries; a template summary of two variables;
  # the unbiased synthetic likelihood
  expect_error(ilike::compile(gb_sum_file(paste0("  factor s = sbi(sl(20), ", gen, ", summaries = cpp::sd, gradient = autodiff)"))),
               "needs their Jacobian")
  expect_error(ilike::compile(gb_sum_file(paste0("  factor s = sbi(sl(20), ", gen, ", summaries_gradient = cpp::Js)"))), "needs summaries")
  expect_error(gradient(paste0("  factor s = sbi(sl(20, unbiased = TRUE), ", gen, ", summaries = cpp::st)")), "unbiased")
})

test_that("a synthetic likelihood through template summaries: Langevin moves with its gradient against Metropolis moves", {
  skip_on_cran()
  run = function(move, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    unlink(name, recursive = TRUE)
    r = ilike::compile(gb_sum_file("  factor s = sbi(sl(100), generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::st)",
                                   c("algorithm mcmc {", paste0("  move m = ", move), "  termination = iterations(100000)", "}")))
    ilike::MCMC(r, results_name = name, seed = 1, initial_values = list(list(mu = 0.8, ls = 0)))
    o = ilike::load_mcmc_output(name)
    o[o$Iteration > 5000, ]
  }
  langevin = run("metropolis_hastings(langevin([mu, ls], cov = diag(2), scale = 0.35))", "gb_sum_langevin")
  metropolis = run("metropolis(mvnorm_rw([mu, ls], 0.1 * diag(2)))", "gb_sum_metropolis")
  for (v in c("mu", "ls"))
  {
    a = langevin$Value[langevin$ParameterName == v]; b = metropolis$Value[metropolis$ParameterName == v]
    # (the same pseudo-marginal target, by two different moves; pseudo-marginal chains mix slowly, so 100,000
    # iterations: with 30,000 and m = 30 the sds still differed by a quarter)
    expect_lt(abs(mean(a) - mean(b)), 0.15 * sd(b))
    expect_equal(sd(a), sd(b), tolerance = 0.15)
  }
})

# (GB-19 S2, second part) ABC likelihoods with a Gaussian kernel: log mean_j K(s_j), its gradient the kernel-weighted
# mean of d log K / d s_j through each simulation's Jacobian; for the Wasserstein distance with the assignment held
# fixed, for the MMD in closed form, both through a lag embedding
gb_abc_data = c("data { y = [0.3, 1.1, -0.4, 2.0, 0.9, 1.6]; z = [0.5, 0.2, -0.1, 1.4, 1.1, 0.8] }", "model {", "  mu ~ norm(0, 3)", "  ls ~ norm(0, 1)")
gb_abc_cpp = c("cpp {",
  "template <class T> std::vector<T> gy(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::vector<T> x(6); for (int i = 0; i < 6; ++i) x[i] = parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(i); return x; }",
  "template <class T> std::map<std::string, std::vector<T>> gwz(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ std::map<std::string, std::vector<T>> x; x[\"y\"] = std::vector<T>(6); x[\"z\"] = std::vector<T>(6); for (int i = 0; i < 6; ++i) { x[\"y\"][i] = parameters[\"mu\"][0] + exp(parameters[\"ls\"][0]) * u(i); x[\"z\"][i] = 0.5 * parameters[\"mu\"][0] + u(6 + i); } return x; }",
  "template <class T> std::vector<T> st(const std::vector<T> &x)",
  "{ T m = 0.0; for (size_t i = 0; i < x.size(); ++i) m += x[i]; m /= double(x.size()); T v = 0.0; for (size_t i = 0; i < x.size(); ++i) v += (x[i] - m) * (x[i] - m); v /= double(x.size() - 1); std::vector<T> s(2); s[0] = m; s[1] = v; return s; }", "}")
gb_abc_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(gb_abc_data, factor, "}", extra, gb_abc_cpp), f)
  f
}

test_that("Gaussian-kernel ABC gradients (summaries, Wasserstein, MMD) against finite differences; a uniform kernel has none", {
  p = list(mu = 0.4, ls = -0.2)
  check = function(factor)
  {
    g = ilike::check_gradient(ilike::compile(gb_abc_file(factor)), p, index = 3)
    expect_true(all(g$error < 1e-8))
    expect_true(all(abs(g$gradient) > 1e-3))
  }
  check("  factor s = sbi(gaussian_abc(number_of_points = 30, tolerance_variable = epsilon, tolerance = 0.8), generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::st)")
  for (settings in c("", ", method = sort", ", p = 2, lags = [0, 1]"))
    check(paste0("  factor s = sbi(wasserstein_abc(30, tolerance_variable = epsilon, tolerance = 1", settings, ", kernel = gaussian), generator = cpp::gy, noise = normal(6), data = y)"))
  check("  factor s = sbi(wasserstein_abc(30, tolerance_variable = epsilon, tolerance = 1, kernel = gaussian), generator = cpp::gwz, noise = normal(12), data = [y, z])")
  check("  factor s = sbi(mmd_abc(30, tolerance_variable = epsilon, tolerance = 0.5, kernel = gaussian), generator = cpp::gy, noise = normal(6), data = y)")
  expect_error(ilike::compile(gb_abc_file("  factor s = sbi(wasserstein_abc(30, tolerance_variable = epsilon, tolerance = 1), generator = cpp::gy, noise = normal(6), data = y, gradient = autodiff)")),
               "uniform kernel")
})

test_that("Gaussian-kernel ABC through summaries: Langevin moves with its gradient against Metropolis moves", {
  skip_on_cran()
  run = function(move, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    unlink(name, recursive = TRUE)
    r = ilike::compile(gb_abc_file("  factor s = sbi(gaussian_abc(number_of_points = 100, tolerance_variable = epsilon, tolerance = 0.5), generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::st)",
                                   c("algorithm mcmc {", paste0("  move m = ", move), "  termination = iterations(100000)", "}")))
    ilike::MCMC(r, results_name = name, seed = 1, initial_values = list(list(mu = 0.8, ls = 0)))
    o = ilike::load_mcmc_output(name)
    o[o$Iteration > 5000, ]
  }
  langevin = run("metropolis_hastings(langevin([mu, ls], cov = diag(2), scale = 0.3))", "gb_abc_langevin")
  metropolis = run("metropolis(mvnorm_rw([mu, ls], 0.1 * diag(2)))", "gb_abc_metropolis")
  for (v in c("mu", "ls"))
  {
    a = langevin$Value[langevin$ParameterName == v]; b = metropolis$Value[metropolis$ParameterName == v]
    # (the same pseudo-marginal target, by two different moves)
    expect_lt(abs(mean(a) - mean(b)), 0.15 * sd(b))
    expect_equal(sd(a), sd(b), tolerance = 0.15)
  }
})

test_that("pro with the log score and two copies: Langevin moves against the target by two-dimensional quadrature", {
  skip_on_cran()
  on.exit(unlink("gb_pro_langevin", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, rate = 1)"),
                                      c("algorithm mcmc {", "  move m = metropolis_hastings(langevin(mu, cov = diag(2), scale = 0.5))",
                                        "  termination = iterations(40000)", "}")))
  unlink("gb_pro_langevin", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_pro_langevin", seed = 1, initial_values = list(list(mu = c(0.5, 1))))
  o = ilike::load_mcmc_output("gb_pro_langevin")
  pooled = o$Value[o$ParameterName == "mu" & o$Iteration > 2000]
  y = gb_pro_y
  g = seq(-4, 6, length = 401)
  log_q = outer(g, g, function(a, b) dnorm(a, 0, 2, log = TRUE) + dnorm(b, 0, 2, log = TRUE) +
                  rowSums(sapply(y, function(v) log((dnorm(v, a, 1) + dnorm(v, b, 1)) / 2))))
  q = exp(log_q - max(log_q)); q = q / sum(q)
  marginal = rowSums(q)
  m = sum(g * marginal); s = sqrt(sum((g - m)^2 * marginal))
  expect_lt(abs(mean(pooled) - m), 0.1 * s)
  expect_equal(sd(pooled), s, tolerance = 0.1)
})

# --- data tempering of pro factors and of scoring rules ---

gb_tempered_section = function(particles = 300, order = "given")
  c("algorithm smc {", "  move = metropolis(mvnorm_rw(mu, 0.3 * diag(2)), smc_adapt = gaussian(2.38))", "  termination = iterations(3)",
    paste0("  sequence = data(fraction, [0, 0.25, 0.5, 0.75, 1], order = ", order, ")"), paste0("  particles = ", particles), "}")

test_that("data tempering with pro: one copy is the plain likelihood's run exactly; refusals", {
  on.exit(unlink(c("gb_tp1", "gb_tp2", "gb_tp3"), recursive = TRUE), add = TRUE)
  section = c("algorithm smc {", "  move = metropolis(norm_rw(mu, 0.5))", "  termination = iterations(2)",
              "  sequence = data(fraction, [0, 0.5, 1])", "  particles = 50", "}")
  plain = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)"), section))
  one = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 1)"), section))
  z_plain = ilike::SMC_with_MCMC(plain, results_name = "gb_tp1", seed = 1)
  z_one = ilike::SMC_with_MCMC(one, results_name = "gb_tp2", seed = 1)
  expect_equal(as.numeric(z_one), as.numeric(z_plain), tolerance = 1e-10)
  # a debiased rule is not tempered
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1.2, 2.8, 1.9] }", "model {", "  theta ~ norm(0, 3)",
               "  factor score = sbi(energy_score(10), simulate = cpp::simulate_y, data = y, debias = block_poisson())", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(theta, 0.5))", "  termination = iterations(2)",
               "  sequence = data(fraction, [0, 1])", "  particles = 20", "}", "cpp {", gb_normal_simulator, "}"), f)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "gb_tp3", seed = 1), "debiased")
})

gb_pro_quadrature = function(log_score)
{
  g = seq(-4, 6, length = 301)
  log_q = outer(g, g, function(a, b) dnorm(a, 0, 2, log = TRUE) + dnorm(b, 0, 2, log = TRUE) + log_score(a, b))
  top = max(log_q); q = exp(log_q - top)
  evidence = log(sum(q) * (g[2] - g[1])^2) + top
  q = q / sum(q); marginal = rowSums(q)
  m = sum(g * marginal)
  list(mean = m, sd = sqrt(sum((g - m)^2 * marginal)), log_evidence = evidence)
}

test_that("SMC over the data on pro posteriors (log score; energy score with point simulations) agrees with quadrature", {
  skip_on_cran()
  on.exit(unlink("gb_pro_tempered", recursive = TRUE), add = TRUE)
  y = gb_pro_y
  pooled = function() {
    o = ilike::load_smc_output("gb_pro_tempered")
    last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "mu", ]
    w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
    m = sum(w * last$Value); list(mean = m, sd = sqrt(sum(w * (last$Value - m)^2)))
  }
  # the log score, two copies, random order
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, rate = 1)"),
                                      gb_tempered_section(4000, "random")))
  unlink("gb_pro_tempered", recursive = TRUE)
  z = ilike::SMC_with_MCMC(recipe, results_name = "gb_pro_tempered", seed = 1)
  exact = gb_pro_quadrature(function(a, b) rowSums(sapply(y, function(v) log((dnorm(v, a, 1) + dnorm(v, b, 1)) / 2))))
  run = pooled()
  expect_lt(abs(run$mean - exact$mean), 0.1 * exact$sd)
  expect_equal(run$sd, exact$sd, tolerance = 0.1)
  expect_lt(abs(as.numeric(z) - exact$log_evidence), 0.15)
  # the energy score with simulations equal to the copy's mu: the mixture's simulations are mu_1 (M times) and
  # mu_2 (M times); the loss is sum_i (|mu_1 - y_i| + |mu_2 - y_i|) - n |mu_1 - mu_2| / 2, rate 0.5, given order
  point = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
            "{ arma::colvec y(1); y(0) = parameters[\"mu\"][0]; return Data(\"y\", y); }")
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  factor s = sbi(energy_score(4), simulate = cpp::simulate_y, data = y)",
                                        "  factor f = pro(s, copies = 2, rate = 0.5)"), gb_tempered_section(4000), cpp = point))
  unlink("gb_pro_tempered", recursive = TRUE)
  z = ilike::SMC_with_MCMC(recipe, results_name = "gb_pro_tempered", seed = 1)
  exact = gb_pro_quadrature(function(a, b)
    -0.5 * (rowSums(sapply(y, function(v) abs(a - v) + abs(b - v))) - length(y) * abs(a - b) / 2))
  run = pooled()
  expect_lt(abs(run$mean - exact$mean), 0.1 * exact$sd)
  expect_equal(run$sd, exact$sd, tolerance = 0.1)
  expect_lt(abs(as.numeric(z) - exact$log_evidence), 0.15)
})

# --- the learning rate of pro factors along a sequence (annealing; tune_rate) ---

gb_pro_rates_file = function(likelihood, particles = 2000, cpp = character(0), iterations = 3)
  gb_pro_file(c("  mu ~ norm(0, 2)", likelihood, "  factor f = pro(s, copies = 2)"),
              c("algorithm rates {", "  move = metropolis(mvnorm_rw(mu, 0.3 * diag(2)), smc_adapt = gaussian(2.38))",
                paste0("  termination = iterations(", iterations, ")"), "  sequence = annealing(power, [0, 1], factors = [f])",
                paste0("  particles = ", particles), "}"), cpp = cpp)

test_that("tune_rate's log score needs a statement likelihood to loop over length(y); then it is the mixture's, against R", {
  f = gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) s[i] ~ norm(mu, 1)", "  factor f = pro(s, copies = 2)"),
                  c("algorithm rates {", "  move = metropolis(mvnorm_rw(mu, 0.3 * diag(2)))", "  termination = iterations(1)",
                    "  sequence = annealing(power, [0, 1], factors = [f])", "  particles = 20", "}"))
  writeLines(sub("data { y = ", "data { s = ", readLines(f), fixed = TRUE), f)
  expect_error(ilike::tune_rate(f, "f", rates = c(0.5, 1), test = list(s = c(0.1, 0.2)), algorithm = "rates", score = "log"),
               "length\\(y\\)")
  # with the loop over length(s), read at run time: the score is minus the log of the mixture over particles and copies
  writeLines(sub("for (i in 1:n)", "for (i in 1:length(s))", readLines(f), fixed = TRUE), f)
  test = c(0.1, 0.9, 2.2)
  tuned = ilike::tune_rate(f, "f", rates = c(0.5, 1), test = list(s = test), algorithm = "rates", score = "log")
  # (GB20-4) each rate's k-hat, as the SMC output records it
  expect_true(is.numeric(tuned$scores$khat) && length(tuned$scores$khat) == 2)
  for (j in 1:2)
  {
    posterior = tuned$posteriors[[j]]
    w = exp(posterior$log_weights)
    mu = sapply(posterior$points, function(p) p$mu) # (2 x particles)
    expected = -sum(sapply(test, function(v) log(sum(w * colMeans(dnorm(v, mu, 1))))))
    expect_equal(tuned$scores$score[j], expected, tolerance = 1e-8)
  }
})

test_that("tune_rate on a pro scoring rule: each rate's posterior agrees with quadrature", {
  skip_on_cran()
  # simulations equal to the copy's mu: the target at rate w is the prior times
  # exp{-w (sum_i (|mu_1 - y_i| + |mu_2 - y_i|) - n |mu_1 - mu_2| / 2)}
  point = c("Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
            "{ arma::colvec y(1); y(0) = parameters[\"mu\"][0]; return Data(\"y\", y); }")
  f = gb_pro_rates_file("  factor s = sbi(energy_score(4), simulate = cpp::simulate_y, data = y)", 4000, point, iterations = 10)
  # (each rate's posterior is the generation reweighted to it, before that target's moves: rates close together)
  tuned = ilike::tune_rate(f, "f", rates = c(0.3, 0.6, 0.9, 1.2, 1.5), test = list(y = c(0.5, 1.4, -0.2)), algorithm = "rates",
                           points = 4)
  expect_true(all(is.finite(tuned$scores$score)))
  y = gb_pro_y
  for (j in c(1, 5))
  {
    w = c(0.3, 0.6, 0.9, 1.2, 1.5)[j]
    exact = gb_pro_quadrature(function(a, b) -w * (rowSums(sapply(y, function(v) abs(a - v) + abs(b - v))) - length(y) * abs(a - b) / 2))
    posterior = tuned$posteriors[[j]]
    values = sapply(posterior$points, function(p) p$mu) # (2 x particles: the copies)
    weights = exp(posterior$log_weights)
    m = sum(weights * colMeans(values))
    s = sqrt(sum(weights * colMeans((values - m)^2)))
    expect_lt(abs(m - exact$mean), 0.1 * exact$sd)
    expect_equal(s, exact$sd, tolerance = 0.1)
  }
})

# --- the default rate of pro factors, and calibrating it through the diagonal (all copies equal) ---

test_that("pro without rate has rate = copies; calibrate_rate through the diagonal: the log score is m times Bayes", {
  y = gb_pro_y
  three = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 3)")))
  mu = c(-0.2, 0.8, 1.5)
  expect_equal(ilike::evaluate_log(three, parameters = list(mu = mu), index = 2),
               3 * sum(sapply(y, function(v) log(mean(dnorm(v, mu, 1))))), tolerance = 1e-12)
  # the reference rule with the model's own likelihood (a model without pro) as reference: m exactly
  plain = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)")))
  # (calibrate_rate warns that its rules have no stated meaning for PrO)
  expect_warning(matched <- ilike::calibrate_rate(three, "f", method = "reference", reference = "y", reference_recipe = plain, pairs = 20),
                 "predictively oriented")
  expect_equal(matched$rate, 3, tolerance = 1e-10)
  expect_equal(matched$gibbs_rate, 1, tolerance = 1e-10)
  # information and unit information: the diagonal's losses are the likelihood's, so the Gibbs rate is the plain
  # model's own (compiled as a rate-1 loss: the same likelihood with rate y = 1)
  plain_rated = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  rate y = 1")))
  pro_result = suppressWarnings(ilike::calibrate_rate(three, "f", method = "information", minimiser = list(mu = mean(y))))
  plain_result = ilike::calibrate_rate(plain_rated, "y", method = "information", minimiser = list(mu = mean(y)))
  expect_equal(pro_result$gibbs_rate, plain_result$rate, tolerance = 1e-6)
  expect_equal(pro_result$rate, 3 * plain_result$rate, tolerance = 1e-6)
  # unit information: the loss at the minimiser is the likelihood's exactly; the prior's term is a Monte Carlo
  # average over prior draws (E log{pi(0) / pi(mu)} = 1/2 for N(0, 2^2)), each copy's prior counted once
  pro_result = suppressWarnings(ilike::calibrate_rate(three, "f", method = "unit_information", observations = length(y),
                                                      minimiser = list(mu = mean(y)), pairs = 2000))
  plain_result = ilike::calibrate_rate(plain_rated, "y", method = "unit_information", observations = length(y),
                                       minimiser = list(mu = mean(y)), pairs = 20)
  expect_equal(pro_result$unit_loss, plain_result$unit_loss, tolerance = 1e-10)
  expect_equal(pro_result$prior_information, 0.5, tolerance = 0.1)
  expect_equal(pro_result$rate, 3 * pro_result$prior_information / pro_result$unit_loss, tolerance = 1e-10)
  expect_error(ilike::calibrate_rate(three, "f", method = "coverage", data = list(y = y), rates = c(1, 2)), "not for a pro")
})

test_that("pro with its default rate (copies): MCMC against quadrature", {
  skip_on_cran()
  on.exit(unlink("gb_pro_default", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(gb_pro_file(c("  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2)"),
                                      c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw(mu, 0.2 * diag(2)))",
                                        "  termination = iterations(60000)", "}")))
  unlink("gb_pro_default", recursive = TRUE)
  ilike::MCMC(recipe, results_name = "gb_pro_default", seed = 1, initial_values = list(list(mu = c(0.5, 1))))
  o = ilike::load_mcmc_output("gb_pro_default")
  pooled = o$Value[o$ParameterName == "mu" & o$Iteration > 2000]
  y = gb_pro_y
  exact = gb_pro_quadrature(function(a, b) 2 * rowSums(sapply(y, function(v) log((dnorm(v, a, 1) + dnorm(v, b, 1)) / 2))))
  expect_lt(abs(mean(pooled) - exact$mean), 0.1 * exact$sd)
  expect_equal(sd(pooled), exact$sd, tolerance = 0.1)
})


# --- gibbs on a likelihood with a learning rate: the conditional is fitted from the factors' values, which carry it ---

test_that("gibbs with rate y = w: a normal mean and a gamma precision against their exact power posteriors", {
  skip_on_cran()
  on.exit(unlink(c("gb_gibbs_mean", "gb_gibbs_precision"), recursive = TRUE), add = TRUE)
  f = gb_file(c("  for (i in 1:4) y[i] ~ norm(theta, 1)", "  rate y = 0.3"))
  writeLines(c(readLines(f), "algorithm mcmc {", "  move m = gibbs(theta)", "  termination = iterations(20000)", "}"), f)
  unlink("gb_gibbs_mean", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "gb_gibbs_mean", seed = 1)
  o = ilike::load_mcmc_output("gb_gibbs_mean")
  theta = o$Value[o$ParameterName == "theta" & o$Iteration > 100]
  precision = 1 / 9 + 0.3 * 4
  expect_equal(mean(theta), 0.3 * sum(gb_y) / precision, tolerance = 0.05)
  expect_equal(sd(theta), 1 / sqrt(precision), tolerance = 0.05)
  # tau ~ gamma(2, 1), y_i ~ N(0.5, 1/sqrt(tau)), rate 0.4: tau | y ~ gamma(2 + 0.4 n/2, 1 + 0.4 sum (y - 0.5)^2 / 2)
  g = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0] }", "model {", "  tau ~ gamma(2, 1)", "  for (i in 1:4) y[i] ~ norm(0.5, 1 / sqrt(tau))",
               "  rate y = 0.4", "}", "algorithm mcmc {", "  move m = gibbs(tau)", "  termination = iterations(20000)", "}"), g)
  unlink("gb_gibbs_precision", recursive = TRUE)
  ilike::MCMC(ilike::compile(g), results_name = "gb_gibbs_precision", seed = 1)
  o = ilike::load_mcmc_output("gb_gibbs_precision")
  tau = o$Value[o$ParameterName == "tau" & o$Iteration > 100]
  shape = 2 + 0.4 * 4 / 2; rate = 1 + 0.4 * sum((gb_y - 0.5)^2) / 2
  expect_equal(mean(tau), shape / rate, tolerance = 0.05)
  expect_equal(sd(tau), sqrt(shape) / rate, tolerance = 0.05)
})

# --- tune_rate with K-fold cross-validation ---

gb_cv_y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6, 0.2, 1.4)
gb_cv_file = function(particles = 2000)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0] }", "model {", "  mu ~ norm(0, 2)", "  for (i in 1:length(y)) y[i] ~ norm(mu, 1)", "  rate y = 1", "}",
               "algorithm rates {", "  move = metropolis(norm_rw(mu, 0.5), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 1], factors = [y])", paste0("  particles = ", particles), "}"), f)
  f
}

test_that("tune_rate with folds: refusals, and the total is the sum of the folds' runs", {
  f = gb_cv_file(100)
  expect_error(ilike::tune_rate(f, "y", rates = c(0.5, 1), test = list(y = 1), algorithm = "rates", folds = 2,
                                data = list(y = gb_cv_y)), "not test or train")
  expect_error(ilike::tune_rate(f, "y", rates = c(0.5, 1), algorithm = "rates", folds = 9, data = list(y = gb_cv_y)), "from 2 to")
  cv = ilike::tune_rate(f, "y", rates = c(0.5, 1), algorithm = "rates", folds = 2, data = list(y = gb_cv_y), score = "log", seed = 4)
  expect_equal(sort(unique(cv$assignment)), 1:2)
  by_hand = 0
  for (k in 1:2)
  {
    held = which(cv$assignment == k)
    by_hand = by_hand + ilike::tune_rate(f, "y", rates = c(0.5, 1), test = list(y = gb_cv_y[held]), algorithm = "rates",
                                         train = list(y = gb_cv_y[-held]), score = "log", seed = 4 + 1000 * k)$scores$score
  }
  expect_equal(cv$scores$score, by_hand, tolerance = 1e-12)
})

test_that("tune_rate with contiguous and forward folds: blocks in order, and the forward total is its runs' sum", {
  f = gb_cv_file(100)
  expect_error(ilike::tune_rate(f, "y", rates = c(0.5, 1), test = list(y = 1), algorithm = "rates", split = "forward"),
               "give folds as well")
  cv = ilike::tune_rate(f, "y", rates = c(0.5, 1), algorithm = "rates", folds = 3, data = list(y = gb_cv_y), score = "log",
                        seed = 4, split = "forward")
  # 8 rows in 3 blocks of consecutive rows; block 1 is only fitted to
  expect_equal(cv$assignment, c(1, 1, 2, 2, 2, 3, 3, 3))
  expect_length(cv$folds, 2)
  by_hand = 0
  for (k in 2:3)
    by_hand = by_hand + ilike::tune_rate(f, "y", rates = c(0.5, 1), test = list(y = gb_cv_y[cv$assignment == k]), algorithm = "rates",
                                         train = list(y = gb_cv_y[cv$assignment < k]), score = "log", seed = 4 + 1000 * k)$scores$score
  expect_equal(cv$scores$score, by_hand, tolerance = 1e-12)
  contiguous = ilike::tune_rate(f, "y", rates = c(0.5, 1), algorithm = "rates", folds = 3, data = list(y = gb_cv_y), score = "log",
                                seed = 4, split = "contiguous")
  expect_equal(contiguous$assignment, cv$assignment)
  expect_length(contiguous$folds, 3)
  # block 3 is fitted to blocks 1 and 2 either way: the same run
  expect_equal(contiguous$folds[[3]]$score, cv$folds[[2]]$score, tolerance = 1e-12)
})

test_that("tune_rate with forward folds: the log score of a normal mean against its closed form", {
  skip_on_cran()
  rates = c(0.2, 1, 5)
  cv = ilike::tune_rate(gb_cv_file(), "y", rates = rates, algorithm = "rates", folds = 4, data = list(y = gb_cv_y), score = "log",
                        seed = 3, split = "forward")
  # block k (k = 2, 3, 4) is predicted by mu | blocks before it, at rate w as in the test below
  exact = sapply(rates, function(w) sum(sapply(2:4, function(k) {
    past = cv$assignment < k
    precision = 1 / 4 + w * sum(past)
    m = w * sum(gb_cv_y[past]) / precision
    -sum(dnorm(gb_cv_y[cv$assignment == k], m, sqrt(1 / precision + 1), log = TRUE))
  })))
  expect_equal(cv$scores$score, exact, tolerance = 0.02)
})

test_that("tune_rate with folds: the log score of a normal mean against its closed form", {
  skip_on_cran()
  rates = c(0.2, 1, 5)
  cv = ilike::tune_rate(gb_cv_file(), "y", rates = rates, algorithm = "rates", folds = 4, data = list(y = gb_cv_y), score = "log",
                        seed = 2)
  # at rate w, mu | train ~ N(m, s^2) with precision 1/4 + w n_train and mean w sum(train) / precision; each held-out
  # y is then N(m, s^2 + 1)
  exact = sapply(rates, function(w) sum(sapply(1:4, function(k) {
    held = cv$assignment == k
    precision = 1 / 4 + w * sum(!held)
    m = w * sum(gb_cv_y[!held]) / precision
    -sum(dnorm(gb_cv_y[held], m, sqrt(1 / precision + 1), log = TRUE))
  })))
  expect_equal(cv$scores$score, exact, tolerance = 0.02)
})

# (GB-19 S3) covariates: sbi(..., covariates = x), the simulator given the data draws a whole data set at the
# observed covariates; a scoring rule scores each row against its own simulations; the discrepancies compare
# (covariate, response) rows
gb_cov_data = c("data { x = [0.1, 0.5, 0.9, 1.3, 1.7, 2.1]; y = [0.4, 1.0, 1.9, 2.2, 3.1, 3.6] }", "model {", "  a ~ norm(0, 3)", "  b ~ norm(0, 3)")
gb_cov_cpp = c("cpp {",
  "Data sim(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]); arma::colvec u = arma::colvec(rnorm(rng, x.n_elem)); Data out; out[\"y\"] = parameters[\"a\"][0] + parameters[\"b\"][0] * x + 0.5 * u; return out; }",
  "template <class T> std::vector<T> gen(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]); std::vector<T> y(x.n_elem); for (arma::uword i = 0; i < x.n_elem; ++i) y[i] = parameters[\"a\"][0] + parameters[\"b\"][0] * x(i) + 0.5 * u(i); return y; }",
  "arma::mat J(const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]); if (variable == \"a\") return arma::ones(x.n_elem, 1); return arma::mat(x); }",
  # (four simulations in turn, whatever the first: z = -1.5, -0.5, 0.5, 1.5, for a check in R)
  "Data det(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
  "{ static int j = 0; double z = double(j % 4) - 1.5; ++j; arma::colvec x = arma::vectorise(data[\"x\"]); arma::colvec y(x.n_elem); for (arma::uword i = 0; i < x.n_elem; ++i) y(i) = parameters[\"a\"][0] + parameters[\"b\"][0] * x(i) + z * (1.0 + 0.1 * i); Data out; out[\"y\"] = y; return out; }",
  # (the old form, x written in: for the (covariate, response) rows of a discrepancy)
  "Data simxy(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ arma::colvec x = {0.1, 0.5, 0.9, 1.3, 1.7, 2.1}; arma::colvec u = arma::colvec(rnorm(rng, x.n_elem)); Data out; out[\"x\"] = x; out[\"y\"] = parameters[\"a\"][0] + parameters[\"b\"][0] * x + 0.5 * u; return out; }",
  # (summaries reading the covariates: the least-squares line and the residuals' sd, under the name data = y gives)
  "Data ols(const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]), y = arma::vectorise(data[\"y\"]); double mx = arma::mean(x), my = arma::mean(y); double b = arma::dot(x - mx, y - my) / arma::dot(x - mx, x - mx); arma::colvec r = y - my - b * (x - mx); arma::rowvec s = {my - b * mx, b, arma::stddev(r)}; Data out; out[\"y\"] = arma::mat(s); return out; }",
  # (their Jacobian in y, one column per element of y: d(intercept, slope, sd)/dy)
  "arma::mat Jols(const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]), y = arma::vectorise(data[\"y\"]); double n = x.n_elem, mx = arma::mean(x), my = arma::mean(y); arma::colvec dx = x - mx; double sxx = arma::dot(dx, dx), b = arma::dot(dx, y - my) / sxx; arma::colvec r = y - my - b * dx; double sd = arma::stddev(r); arma::mat J(3, x.n_elem); J.row(1) = (dx / sxx).t(); J.row(0) = 1.0 / n - mx * J.row(1); J.row(2) = (r / ((n - 1.0) * sd)).t(); return J; }",
  # (no noise: the line itself, for pro's copies)
  "Data line(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]); Data out; out[\"y\"] = parameters[\"a\"][0] + parameters[\"b\"][0] * x; return out; }",
  "Data old(RandomNumberGenerator &rng, const Parameters &parameters) { Data out; out[\"y\"] = arma::zeros(6); return out; }", "}")
gb_cov_file = function(factor, extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(gb_cov_data, factor, "}", extra, gb_cov_cpp), f)
  f
}

test_that("covariates: each row scored against its simulations (against R); simulators and generators given the data agree", {
  ev = function(factor, seed = 5) ilike::evaluate_log(ilike::compile(gb_cov_file(factor)), parameters = list(a = 0.3, b = 1.4), index = 3, seed = seed)
  # the energy and kernel scores, row by row, of four known simulations
  x = c(0.1, 0.5, 0.9, 1.3, 1.7, 2.1); y = c(0.4, 1.0, 1.9, 2.2, 3.1, 3.6)
  s = sapply(c(-1.5, -0.5, 0.5, 1.5), function(z) 0.3 + 1.4 * x + z * (1 + 0.1 * (0:5)))
  pairs = function(f) sapply(1:6, function(i) { d = outer(s[i, ], s[i, ], f); sum(d) - sum(diag(d)) }) / 12
  energy = sum(2 * rowMeans(abs(s - y)) - pairs(function(p, q) abs(p - q)))
  k = function(p, q) exp(-0.5 * (p - q)^2)
  kernel = sum(pairs(k) - 2 * rowMeans(k(s, y)))
  expect_equal(ev("  factor s = sbi(energy_score(4), simulate = cpp::det, data = y, covariates = x)"), -energy, tolerance = 1e-12)
  expect_equal(ev("  factor s = sbi(kernel_score(4, bandwidth = 1), simulate = cpp::det, data = y, covariates = x)"), -kernel, tolerance = 1e-12)
  # a generator given the data is the simulator given it, with the same noise (normal(1): one standard normal per row)
  same = function(kind, extra = "") expect_equal(ev(paste0("  factor s = sbi(", kind, ", generator = cpp::gen, noise = normal(1), data = y, covariates = x", extra, ")")),
                                                 ev(paste0("  factor s = sbi(", kind, ", simulate = cpp::sim, data = y, covariates = x", extra, ")")), tolerance = 1e-12)
  same("energy_score(20)")
  same("sl(20)", ", summaries = cpp::ols")
  same("gaussian_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.7)", ", summaries = cpp::ols")
  # a discrepancy compares (covariate, response) rows: as with x simulated alongside y
  for (kind in c("wasserstein_abc(20, tolerance_variable = epsilon, tolerance = 2, kernel = gaussian)",
                 "mmd_abc(20, tolerance_variable = epsilon, tolerance = 1, kernel = gaussian)"))
    expect_equal(ev(paste0("  factor s = sbi(", kind, ", simulate = cpp::sim, data = y, covariates = x)")),
                 ev(paste0("  factor s = sbi(", kind, ", simulate = cpp::simxy, data = [x, y])")), tolerance = 1e-12)
  # the gradient of the scoring rule, row by row: automatic differentiation, and the user's Jacobian given the data
  p = list(a = 0.3, b = 1.4)
  auto = ilike::check_gradient(ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), generator = cpp::gen, noise = normal(1), data = y, covariates = x)")), p, index = 3)
  given = ilike::check_gradient(ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), generator = cpp::gen, noise = normal(1), data = y, covariates = x, gradient = cpp::J)")), p, index = 3)
  expect_true(all(auto$error < 1e-6))
  expect_true(all(abs(auto$gradient) > 1e-3))
  expect_equal(given$gradient, auto$gradient, tolerance = 1e-10)
})

test_that("covariates: the refusals", {
  refused = function(factor, message) expect_error(ilike::compile(gb_cov_file(factor)), message)
  refused("  factor s = sbi(mmd(20), simulate = cpp::sim, data = y, covariates = x)", "kernel_score")
  refused("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = y, covariates = x, summaries = cpp::ols)", "takes no summaries")
  refused("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = y, covariates = a)", "not a data variable")
  refused("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = [x, y], covariates = x)", "in data too")
  refused("  factor s = sbi(energy_score(20), simulate = cpp::old, data = y, covariates = x)", "given the data")
  refused("  factor s = sbi(euclidean_uniform_abc(20, tolerance_variable = epsilon, tolerance = 1), generator = cpp::gen, noise = normal(1), data = y, covariates = x, gradient = autodiff)", "uniform kernel")
  refused("  factor s = sbi(sl(20), generator = cpp::gen, noise = normal(1), data = y, covariates = x, summaries = cpp::ols, gradient = autodiff)", "needs their Jacobian")
})

test_that("covariates: gradients of sl and the Gaussian-kernel ABC likelihoods match finite differences", {
  p = list(a = 0.3, b = 1.4)
  grad = function(kind, extra = "", generator = "noise = normal(1)")
    ilike::check_gradient(ilike::compile(gb_cov_file(paste0("  factor s = sbi(", kind, ", generator = cpp::gen, ", generator,
                                                           ", data = y, covariates = x", extra, ")"))), p, index = 3)
  checked = function(g)
  {
    expect_true(all(g$error < 1e-6))
    expect_true(all(abs(g$gradient) > 1e-3))
  }
  # sl on the responses themselves, and on summaries reading the covariates (their Jacobian given)
  checked(grad("sl(20)"))
  with_summaries = grad("sl(20)", ", summaries = cpp::ols, summaries_gradient = cpp::Jols")
  checked(with_summaries)
  # the user's Jacobian of the generator gives automatic differentiation's
  expect_equal(grad("sl(20)", ", summaries = cpp::ols, summaries_gradient = cpp::Jols, gradient = cpp::J")$gradient,
               with_summaries$gradient, tolerance = 1e-10)
  checked(grad("gaussian_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.7)", ", summaries = cpp::ols, summaries_gradient = cpp::Jols"))
  # the discrepancies compare (covariate, response) rows: the covariates' part of the kernel's derivative is dropped
  checked(grad("wasserstein_abc(20, tolerance_variable = epsilon, tolerance = 2, kernel = gaussian)"))
  checked(grad("mmd_abc(20, tolerance_variable = epsilon, tolerance = 1, kernel = gaussian)"))
})

gb_cov_r = c("r {",
  "line_r = function(parameters, data) list(y = as.numeric(parameters$a) + as.numeric(parameters$b) * as.vector(data$x))",
  "gen_r = function(parameters, u, data) as.numeric(parameters$a) + as.numeric(parameters$b) * as.vector(data$x) + 0.5 * u",
  "J_r = function(variable, parameters, u, data) if (variable == 'a') matrix(1, length(data$x), 1) else matrix(as.vector(data$x), ncol = 1)",
  "Jols_r = function(data) { x = as.vector(data$x); y = as.vector(data$y); n = length(x); dx = x - mean(x); sxx = sum(dx^2)",
  "  b = sum(dx * (y - mean(y))) / sxx; r = y - mean(y) - b * dx; rbind(1 / n - mean(x) * dx / sxx, dx / sxx, r / ((n - 1) * sd(r))) }",
  "ols_r = function(data) { x = as.vector(data$x); y = as.vector(data$y); f = lm.fit(cbind(1, x), y); list(y = c(f$coefficients, sd(f$residuals))) }", "}")

test_that("covariates: simulators, generators and Jacobians in R or Python given the data give the C++ functions' values and gradients", {
  p = list(a = 0.3, b = 1.4)
  recipe = function(factor) ilike::compile(gb_cov_file(paste0("  factor s = sbi(", factor, ", data = y, covariates = x)"), gb_cov_r))
  ev = function(factor) ilike::evaluate_log(recipe(factor), parameters = p, index = 3, seed = 5)
  expect_equal(ev("energy_score(4), simulate = r::line_r(parameters, data)"), ev("energy_score(4), simulate = cpp::line"), tolerance = 1e-12)
  # (summaries in R read the simulation's covariates too)
  expect_equal(ev("sl(20), simulate = cpp::sim, summaries = r::ols_r(data)"), ev("sl(20), simulate = cpp::sim, summaries = cpp::ols"), tolerance = 1e-12)
  # (the generator's normals are ilike's, normal(1) one per row, so the same in R and in C++)
  for (kind in c("energy_score(20)", "sl(20), summaries = cpp::ols", "gaussian_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.7), summaries = cpp::ols"))
    expect_equal(ev(paste0(kind, ", generator = r::gen_r(parameters, u, data), noise = normal(1)")),
                 ev(paste0(kind, ", generator = cpp::gen, noise = normal(1)")), tolerance = 1e-12)
  g = function(factor) ilike::check_gradient(recipe(factor), p, index = 3)$gradient
  expect_equal(g("energy_score(20), generator = r::gen_r(parameters, u, data), noise = normal(1), gradient = r::J_r(variable, parameters, u, data)"),
               g("energy_score(20), generator = cpp::gen, noise = normal(1)"), tolerance = 1e-10)
  expect_equal(g("sl(20), generator = r::gen_r(parameters, u, data), noise = normal(1), gradient = r::J_r(variable, parameters, u, data), summaries = cpp::ols, summaries_gradient = r::Jols_r(data)"),
               g("sl(20), generator = cpp::gen, noise = normal(1), summaries = cpp::ols, summaries_gradient = cpp::Jols"), tolerance = 1e-10)
  skip_if_not(reticulate::py_available(initialize = TRUE) && reticulate::py_module_available("numpy"))
  python = ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), generator = py::gen_p(parameters, u, data), noise = normal(1), data = y, covariates = x)",
                                      c("py {", "import numpy", "def gen_p(parameters, u, data):",
                                        "    x = numpy.asarray(data['x']).flatten()",
                                        "    return numpy.asarray(parameters['a']).item() + numpy.asarray(parameters['b']).item() * x + 0.5 * numpy.atleast_1d(u)", "}")))
  expect_equal(ilike::evaluate_log(python, parameters = p, index = 3, seed = 5), ev("energy_score(20), generator = cpp::gen, noise = normal(1)"), tolerance = 1e-12)
})

# (generalised-bayes.md GB-21) gradient = autodiff(reverse): each simulation's vector-Jacobian product in one reverse
# sweep, instead of the Jacobian; the same gradients as forward mode, wherever a generator's gradient is taken
test_that("reverse-mode generators give forward mode's gradients: scoring rules, sl through summaries, ABC, covariates, forecasts", {
  same = function(forward, reverse, file, p, index)
    expect_equal(ilike::check_gradient(ilike::compile(file(reverse)), p, index = index)$gradient,
                 ilike::check_gradient(ilike::compile(file(forward)), p, index = index)$gradient, tolerance = 1e-10)
  rev = function(f) sub("noise = normal\\(([0-9]+)\\)", "noise = normal(\\1), gradient = autodiff(reverse)", f)
  # a generator of a whole data set's summaries (sl and the energy score through template summaries)
  for (rule in c("energy_score(20)", "sl(20)"))
  {
    f = paste0("  factor s = sbi(", rule, ", generator = cpp::gy, noise = normal(6), data = y, summaries = cpp::st)")
    same(f, rev(f), gb_sum_file, list(mu = 0.4, ls = -0.2), 3)
  }
  # with covariates: the energy score row by row, sl on summaries with their Jacobian given, Gaussian and Wasserstein ABC
  p = list(a = 0.3, b = 1.4)
  for (kind in c("energy_score(20)", "sl(20), summaries = cpp::ols, summaries_gradient = cpp::Jols",
                 "gaussian_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.7), summaries = cpp::ols, summaries_gradient = cpp::Jols",
                 "wasserstein_abc(20, tolerance_variable = epsilon, tolerance = 2, kernel = gaussian)"))
  {
    f = paste0("  factor s = sbi(", kind, ", generator = cpp::gen, noise = normal(1), data = y, covariates = x)")
    same(f, rev(f), gb_cov_file, p, 3)
  }
  # a forecast drawn one row at a time
  f = "energy_score(20), forecast = cpp::gen_t, noise = normal(1), data = y, from = 2"
  same(f, rev(f), gb_route_file, list(phi = 0.4), 2)
  # (a generator that is not a template cannot be differentiated)
  expect_error(ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = y, covariates = x, gradient = autodiff(reverse))")),
               "gradient")
})

# (generalised-bayes.md RL4) a neural-network forecast (lang_prequential_network.ilike: one hidden layer, 25 weights in
# one vector parameter, episodes scored with rows = r): the reverse-mode gradient of the energy score against finite
# differences and against forward mode. The fit itself (SMC with the thermostat on these gradients, and on zeroth-order
# ones) is in the book; its sampler's statistical check is the MDP test in test-continue-smc.R.
test_that("a neural-network forecast: reverse-mode gradients of its 25 weights match finite differences and forward mode", {
  # (the file as it stands, its SMC section included: evaluation takes none of the SMC's settings, C1661)
  file = system.file("extdata", "lang_prequential_network.ilike", package = "ilike")
  lines = readLines(file)
  copy = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); ilike::compile(f) }
  set.seed(4); p = list(w = rnorm(25))
  reverse = ilike::check_gradient(file, p, index = 2)
  expect_length(reverse$gradient, 25)
  expect_true(all(reverse$error < 1e-6)); expect_true(all(abs(reverse$gradient) > 1e-3))
  forward = sub(", gradient = autodiff(reverse)", "", lines, fixed = TRUE)
  expect_equal(ilike::check_gradient(copy(forward), p, index = 2)$gradient, reverse$gradient, tolerance = 1e-10)
})

# (generalised-bayes.md GB-22) a generator's noise drawn by a function in R or Python, which ilike calls with seed (drawn
# from the run's stream for each draw) and seeds its own generator with
gb_noise_r = c("r {",
  "draw_r = function(seed) { set.seed(seed); rnorm(1) }",
  "draw_c = function(seed, data) { set.seed(seed); rnorm(length(data$x)) }",
  "draw_t = function(seed, data, t) { set.seed(seed); rnorm(1) }", "}")

test_that("a generator's noise drawn in R or Python, seeded from the run: repeatable, with exact gradients", {
  # a plain generator, one with covariates, and a forecast one row at a time, each with noise drawn in R
  user = ilike::compile(gb_user_file("  factor s = sbi(energy_score(20), generator = cpp::h, noise = r::draw_r(seed), data = y)",
                                     c("cpp {", gb_user_template, "}", gb_noise_r)))
  covariates = ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), generator = cpp::gen, noise = r::draw_c(seed, data), data = y, covariates = x)",
                                          gb_noise_r))
  forecast = ilike::compile(gb_route_file("energy_score(20), forecast = cpp::gen_t, noise = r::draw_t(seed, data, t), data = y, from = 2", gb_noise_r))
  for (case in list(list(r = user, p = list(mu = 0.5, ls = 0.2), index = 3), list(r = covariates, p = list(a = 0.3, b = 1.4), index = 3),
                    list(r = forecast, p = list(phi = 0.4), index = 2)))
  {
    # (the same seed, the same draws: the estimate repeats; another seed, other draws)
    one = ilike::evaluate_log(case$r, parameters = case$p, index = case$index, seed = 5)
    expect_identical(ilike::evaluate_log(case$r, parameters = case$p, index = case$index, seed = 5), one)
    expect_false(identical(ilike::evaluate_log(case$r, parameters = case$p, index = case$index, seed = 6), one))
    g = ilike::check_gradient(case$r, case$p, index = case$index)
    expect_true(all(g$error < 1e-6))
  }
  # an SMC over the data, whose forecasts' rows are drawn as they enter (each row from its own seed): run twice, the same
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(gb_ar_y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(5), forecast = cpp::gen_t, noise = r::draw_t(seed, data, t), data = y, from = 2)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(phi, 0.3))", "  termination = iterations(1)",
               "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}",
               "cpp {", gb_route_cpp, "}", gb_noise_r), f)
  on.exit(unlink(c("gb_noise_a", "gb_noise_b"), recursive = TRUE), add = TRUE)
  r = ilike::compile(f)
  za = suppressMessages(ilike::SMC_with_MCMC(r, results_name = "gb_noise_a", seed = 3))
  zb = suppressMessages(ilike::SMC_with_MCMC(r, results_name = "gb_noise_b", seed = 3))
  expect_identical(as.numeric(za), as.numeric(zb))
  skip_if_not(reticulate::py_available(initialize = TRUE) && reticulate::py_module_available("numpy"))
  python = ilike::compile(gb_user_file("  factor s = sbi(energy_score(20), generator = cpp::h, noise = py::draw_p(seed), data = y)",
                                       c("cpp {", gb_user_template, "}", "py {", "import numpy",
                                         "def draw_p(seed):", "    return numpy.random.default_rng(seed).normal(size = 1)", "}")))
  p = list(mu = 0.5, ls = 0.2)
  expect_identical(ilike::evaluate_log(python, parameters = p, index = 3, seed = 5), ilike::evaluate_log(python, parameters = p, index = 3, seed = 5))
  expect_true(all(ilike::check_gradient(python, p, index = 3)$error < 1e-6))
})

test_that("covariates: quasi-random noise, pro's copies and the predictive score at test covariates", {
  x = c(0.1, 0.5, 0.9, 1.3, 1.7, 2.1); y = c(0.4, 1.0, 1.9, 2.2, 3.1, 3.6)
  pairs = function(s, f) sapply(seq_len(nrow(s)), function(i) { d = outer(s[i, ], s[i, ], f); sum(d) - sum(diag(d)) }) / (ncol(s) * (ncol(s) - 1))
  energy = function(s, y) sum(2 * rowMeans(abs(s - y)) - pairs(s, function(p, q) abs(p - q)))
  # random_numbers = rqmc: d normals per row from the quasi-random points; the estimate varies less over seeds
  values = function(extra) sapply(1:30, function(seed) ilike::evaluate_log(ilike::compile(gb_cov_file(
    paste0("  factor s = sbi(energy_score(16), generator = cpp::gen, noise = normal(1), data = y, covariates = x", extra, ")"))),
    parameters = list(a = 0.3, b = 1.4), index = 3, seed = seed))
  quasi = values(", random_numbers = rqmc"); independent = values("")
  expect_true(all(is.finite(quasi)))
  expect_lt(sd(quasi), 0.7 * sd(independent))
  # pro(…): each copy draws whole data sets at the covariates; row i is scored against the copies' pooled draws
  recipe = ilike::compile(gb_cov_file(c("  factor s = sbi(energy_score(3), simulate = cpp::line, data = y, covariates = x)",
                                        "  factor f = pro(s, copies = 2, rate = 2)")))
  a = c(0.3, 0.6); b = c(1.4, 1.0)
  l1 = a[1] + b[1] * x; l2 = a[2] + b[2] * x
  # (the pairs stratified over the copies, as without covariates: within a copy 0, between copies |l1 - l2| / 2)
  loss = sum(sapply(1:6, function(i) 2 * mean(abs(c(rep(l1[i], 3), rep(l2[i], 3)) - y[i])) - abs(l1[i] - l2[i]) / 2))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(a = a, b = b), index = 2), -2 * loss, tolerance = 1e-12)
  # the predictive score of test rows: each particle's simulations at the test covariates, row t against y_t
  recipe = ilike::compile(gb_cov_file("  factor s = sbi(energy_score(4), simulate = cpp::det, data = y, covariates = x)"))
  prepared = ilike:::prepare_recipe(recipe, NULL, list())
  test = list(x = c(0.3, 1.0, 2.5), y = c(0.7, 1.5, 4.0))
  particles = list(list(a = 0.3, b = 1.4), list(a = 0.1, b = 1.6))
  score = ilike:::do_predictive_score(prepared$recipe, prepared$constants, particles, log(c(0.5, 0.5)), 3, 4, test, 1)
  # (det's four simulations are the four values of z in some order, whatever they follow)
  sims = do.call(cbind, lapply(particles, function(p) sapply(c(-1.5, -0.5, 0.5, 1.5), function(z) p$a + p$b * test$x + z * (1 + 0.1 * (0:2)))))
  expect_equal(score, energy(sims, test$y), tolerance = 1e-12)
})

test_that("covariates: tune_rate and calibrate_rate take the covariates' rows with the responses'", {
  r = ilike::compile(gb_cov_file("  factor s = sbi(energy_score(10), simulate = cpp::sim, data = y, covariates = x)",
                                 c("algorithm smc {", "  move = metropolis(mvnorm_rw([a, b], 0.05 * diag(2)))", "  termination = iterations(2)",
                                   "  sequence = annealing(power, [0, 0.5, 1], factors = [s])", "  particles = 50", "}")))
  scores = ilike::tune_rate(r, "s", rates = c(0.5, 1), test = list(y = c(0.6, 2.9), x = c(0.2, 1.9)), algorithm = "smc", points = 10)$scores
  expect_true(all(is.finite(scores$score)))
  expect_error(ilike::tune_rate(r, "s", rates = c(0.5, 1), test = list(y = c(0.6, 2.9)), algorithm = "smc"), "missing: x")
  expect_error(ilike::tune_rate(r, "s", rates = c(0.5, 1), algorithm = "smc", folds = 2, data = list(y = c(0.4, 1.0, 1.9, 2.2))), "missing: x")
  expect_error(ilike::calibrate_rate(r, "s", method = "coverage", data = list(y = c(0.4, 1.0, 1.9, 2.2)), algorithm = "smc", rates = c(0.5, 2)),
               "missing: x")
})

test_that("covariates: a debiased energy score, signed MCMC against the exact posterior on a grid", {
  skip_on_cran()
  on.exit(unlink("gb_cov_debias", recursive = TRUE), add = TRUE)
  x = c(0.1, 0.5, 0.9, 1.3, 1.7, 2.1); y = c(0.4, 1.0, 1.9, 2.2, 3.1, 3.6)
  # the energy score of N(a + b x_i, 0.5^2) at y_i, summed over rows: 2 E|X - y| - E|X - X'|
  score = function(a, b) { z = (y - a - b * x) / 0.5; sum(0.5 * (2 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 / sqrt(pi))) }
  g = seq(-2.5, 3, length = 221); h = seq(-0.5, 3.5, length = 161)
  lp = outer(g, h, Vectorize(function(a, b) dnorm(a, 0, 3, log = TRUE) + dnorm(b, 0, 3, log = TRUE) - score(a, b)))
  q = exp(lp - max(lp)); q = q / sum(q)
  ma = sum(g * rowSums(q)); mb = sum(h * colSums(q))
  sa = sqrt(sum((g - ma)^2 * rowSums(q))); sb = sqrt(sum((h - mb)^2 * colSums(q)))
  unlink("gb_cov_debias", recursive = TRUE)
  r = ilike::compile(gb_cov_file("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = y, covariates = x, debias = block_poisson(blocks = 20))",
                                 c("algorithm mcmc {", "  move m = metropolis(mvnorm_rw([a, b], [[0.17, -0.1], [-0.1, 0.1]]))",
                                   "  termination = iterations(30000)", "}")))
  ilike::MCMC(r, results_name = "gb_cov_debias", seed = 1, initial_values = list(list(a = 0.3, b = 1.4)))
  o = ilike::load_mcmc_output("gb_cov_debias")
  for (v in c("a", "b"))
  {
    k = o[o$ParameterName == v & o$Iteration > 2000, ]
    m = sum(k$Sign * k$Value) / sum(k$Sign)
    expect_equal(m, if (v == "a") ma else mb, tolerance = 0.1 * (if (v == "a") sa else sb) / abs(if (v == "a") ma else mb))
    expect_equal(sqrt(sum(k$Sign * (k$Value - m)^2) / sum(k$Sign)), if (v == "a") sa else sb, tolerance = 0.1)
  }
})

test_that("covariates: a regression by the energy score and by sl, Langevin moves with their gradients against Metropolis moves", {
  skip_on_cran()
  run = function(factor, move, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    unlink(name, recursive = TRUE)
    r = ilike::compile(gb_cov_file(factor, c("algorithm mcmc {", paste0("  move m = ", move), "  termination = iterations(30000)", "}")))
    ilike::MCMC(r, results_name = name, seed = 1, initial_values = list(list(a = 0.3, b = 1.4)))
    o = ilike::load_mcmc_output(name)
    o[o$Iteration > 2000, ]
  }
  compare = function(langevin, metropolis)
    for (v in c("a", "b"))
    {
      l = langevin$Value[langevin$ParameterName == v]; m = metropolis$Value[metropolis$ParameterName == v]
      # (the same pseudo-marginal target, by two different moves)
      expect_lt(abs(mean(l) - mean(m)), 0.15 * sd(m))
      expect_equal(sd(l), sd(m), tolerance = 0.15)
    }
  compare(run("  factor s = sbi(energy_score(20), generator = cpp::gen, noise = normal(1), data = y, covariates = x)",
              "metropolis_hastings(langevin([a, b], cov = diag(2), scale = 0.3))", "gb_cov_langevin"),
          run("  factor s = sbi(energy_score(20), simulate = cpp::sim, data = y, covariates = x)",
              "metropolis(mvnorm_rw([a, b], 0.05 * diag(2)))", "gb_cov_metropolis"))
  # a synthetic likelihood of summaries reading the covariates, through their Jacobian
  # (a proposal shaped like the posterior: with diag(2) the pseudo-marginal chain sticks, its effective sample size a few hundred)
  compare(run("  factor s = sbi(sl(20), generator = cpp::gen, noise = normal(1), data = y, covariates = x, summaries = cpp::ols, summaries_gradient = cpp::Jols)",
              "metropolis_hastings(langevin([a, b], cov = [[0.17, -0.1], [-0.1, 0.1]], scale = 1.2))", "gb_cov_sl_langevin"),
          run("  factor s = sbi(sl(20), simulate = cpp::sim, data = y, covariates = x, summaries = cpp::ols)",
              "metropolis(mvnorm_rw([a, b], 0.05 * diag(2)))", "gb_cov_sl_metropolis"))
})

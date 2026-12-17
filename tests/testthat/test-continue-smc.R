# continue_SMC: an SMC over the data continued when new observations arrive (RL2 of the RL design,
# dev/algorithms/generalised-bayes.md; engine.md item 17, S2-a for the data's sizes at run time)

continue_y = c(0.9, 1.1, 0.4, 1.7, 0.2, 1.3, 0.8, 2.1, 1.5, 0.6, 1.0, 1.9, 0.3, 1.2, 1.4)

continue_file = function(y, order = "given", likelihood = "  for (i in 1:length(y)) y[i] ~ norm(mu, 1)", particles = 2000)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", likelihood, "}",
               "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.5), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               paste0("  sequence = data(fraction, [0, 1], order = ", order, ")"), "  target = cess(0.9)",
               paste0("  particles = ", particles), "}"), f)
  f
}

# the log density of y under y = mu 1 + e, mu ~ N(0, tau2), e ~ N(0, I)
mvtnorm_free_log_evidence = function(y, tau2)
{
  n = length(y)
  S = diag(n) + tau2 * matrix(1, n, n)
  -0.5 * (n * log(2 * pi) + as.numeric(determinant(S, logarithm = TRUE)$modulus) + sum(y * solve(S, y)))
}

test_that("continue_SMC refuses what it cannot continue", {
  on.exit(unlink(c("cs_first", "cs_bad"), recursive = TRUE), add = TRUE)
  f = continue_file(continue_y[1:5], particles = 50)
  unlink("cs_first", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(f), results_name = "cs_first", seed = 1)
  expect_error(ilike::continue_SMC("cs_first", list(y = 1), f), "results_name")
  expect_error(ilike::continue_SMC("cs_first", list(y = 1), continue_file(continue_y[1:5], order = "random", particles = 50),
                                   results_name = "cs_bad"), "order = given")
  expect_error(ilike::continue_SMC("cs_first", list(z = 1), f, results_name = "cs_bad"), "not a data variable")
  # a model that fixes the data's size when compiling (the loop reads a parameter by its index)
  fixed = continue_file(continue_y[1:5], particles = 50,
                        likelihood = c("  for (i in 1:length(y)) e[i] ~ norm(0, 0.1)", "  for (i in 1:length(y)) y[i] ~ norm(mu + e[i], 1)"))
  expect_error(ilike::continue_SMC("cs_first", list(y = 1), fixed, results_name = "cs_bad"), "same size")
})

test_that("continue_SMC in two steps agrees with the exact posterior and evidence of all the data", {
  skip_on_cran()
  on.exit(unlink(c("cs_a", "cs_b", "cs_c"), recursive = TRUE), add = TRUE)
  y = continue_y
  f = continue_file(y[1:5])
  unlink(c("cs_a", "cs_b", "cs_c"), recursive = TRUE)
  z1 = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "cs_a", seed = 1)
  z2 = ilike::continue_SMC("cs_a", list(y = y[6:10]), f, results_name = "cs_b", seed = 2)
  expect_equal(attr(z2, "start"), 0.5)
  z3 = ilike::continue_SMC("cs_b", list(y = y[11:15]), f, results_name = "cs_c", seed = 3)
  expect_equal(attr(z3, "start"), 2 / 3)
  # the exact posterior and evidence: mu ~ N(0, 2^2), y_i ~ N(mu, 1)
  n = length(y)
  precision = 1 / 4 + n
  m = sum(y) / precision
  s = 1 / sqrt(precision)
  log_evidence = mvtnorm_free_log_evidence(y, 4)
  o = ilike::load_smc_output("cs_c")
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "mu", ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  pm = sum(w * last$Value); ps = sqrt(sum(w * (last$Value - pm)^2))
  expect_lt(abs(pm - m), 0.1 * s)
  expect_equal(ps, s, tolerance = 0.1)
  expect_lt(abs(attr(z3, "log_evidence") - log_evidence), 0.1)
  # each step's estimate is log p(new | old)
  expect_equal(attr(z3, "log_evidence"), as.numeric(z1) + as.numeric(z2) + as.numeric(z3), tolerance = 1e-10)
})

# --- a prequential scoring rule: the old rows' term estimates are kept with the stored run ---

continue_ar = c(0, 0.37, 0.893, 0.098, -1.087, 0.276, 0.565, 2.163, 1.297, 0.39, 1.122, -0.394, 0.282, 0.548, -0.297, 0.86)

continue_prequential_file = function(y, noise, particles = 2000)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(20), forecast = cpp::forecast_y, data = y, from = 2)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(phi, 0.2), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               "  sequence = data(fraction, [0, 1], factors = [s], order = given)", "  target = cess(0.9)",
               paste0("  particles = ", particles), "}", "cpp {",
               "Data forecast_y(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               paste0("{ arma::colvec y(1); y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2) + ", noise, " * rnorm(rng, 0.0, 1.0); ",
                      "return Data(\"y\", y); }"), "}"), f)
  f
}

continue_final = function(results, name)
{
  o = ilike::load_smc_output(results)
  last = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == name, ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  m = sum(w * last$Value)
  c(mean = m, sd = sqrt(sum(w * (last$Value - m)^2)))
}

test_that("a prequential factor writes its terms with each generation", {
  on.exit(unlink("cs_pq", recursive = TRUE), add = TRUE)
  unlink("cs_pq", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(continue_prequential_file(continue_ar[1:8], 1, particles = 50)), results_name = "cs_pq", seed = 1)
  iterations = list.files(file.path("cs_pq", "ilike_smc"), pattern = "^iteration[0-9]+$")
  final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
  h = hdf5r::H5File$new(file.path("cs_pq", "ilike_smc", final, "factor2_density", "output.h5"), mode = "r")
  terms = t(h[["term_losses"]]$read())
  h$close_all()
  # one row per particle: the data enter along the sequence, so the earlier
  # MCMC steps could not be weighted without new terms, and only each
  # particle's final state is written (dev/algorithms/smc.md WS); at the last
  # target every term is computed
  expect_equal(dim(terms), c(50, 7))
  expect_true(all(is.finite(terms)))
})

test_that("continuing a prequential posterior: exact forecasts against quadrature; noisy ones against one long run", {
  skip_on_cran()
  on.exit(unlink(c("cs_pa", "cs_pb", "cs_pall"), recursive = TRUE), add = TRUE)
  y = continue_ar
  # forecasts without noise: the rule's estimate is 2 |phi y[t - 1] - y[t]| for each t >= 2
  exact_file = continue_prequential_file(y[1:8], 0)
  unlink(c("cs_pa", "cs_pb"), recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(exact_file), results_name = "cs_pa", seed = 1)
  z = ilike::continue_SMC("cs_pa", list(y = y[9:16]), exact_file, results_name = "cs_pb", seed = 2)
  expect_equal(attr(z, "start"), 7 / 15)
  g = seq(-4, 4, length = 4001)
  log_q = dnorm(g, 0, 1, log = TRUE) - sapply(g, function(phi) sum(2 * abs(phi * y[1:15] - y[2:16])))
  top = max(log_q); q = exp(log_q - top)
  log_evidence = log(sum(q) * (g[2] - g[1])) + top
  q = q / sum(q); m = sum(g * q); s = sqrt(sum((g - m)^2 * q))
  run = continue_final("cs_pb", "phi")
  expect_lt(abs(run[["mean"]] - m), 0.1 * s)
  expect_equal(run[["sd"]], s, tolerance = 0.1)
  expect_lt(abs(attr(z, "log_evidence") - log_evidence), 0.1)
  # noisy forecasts (the pseudo-marginal target): continued against one long run over all the data
  noisy = continue_prequential_file(y[1:8], 1)
  unlink(c("cs_pa", "cs_pb", "cs_pall"), recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(noisy), results_name = "cs_pa", seed = 1)
  z = ilike::continue_SMC("cs_pa", list(y = y[9:16]), noisy, results_name = "cs_pb", seed = 2)
  z_all = ilike::SMC_with_MCMC(ilike::compile(continue_prequential_file(y, 1)), results_name = "cs_pall", seed = 3)
  continued = continue_final("cs_pb", "phi"); all = continue_final("cs_pall", "phi")
  expect_lt(abs(continued[["mean"]] - all[["mean"]]), 0.15 * all[["sd"]])
  expect_equal(continued[["sd"]], all[["sd"]], tolerance = 0.15)
  expect_lt(abs(attr(z, "log_evidence") - as.numeric(z_all)), 0.3)
})

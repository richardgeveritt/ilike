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
  on.exit(unlink(c("cs_first", "cs_bad", "cs_bad_rows", "cs_bad_order"), recursive = TRUE), add = TRUE)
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
  # a recipe whose data are not the run's: more rows, or the same rows in another order
  expect_named(ilike:::read_values_in_core(file.path("cs_first", "ilike_smc", "output.h5"), "data_record"), "y")
  expect_error(ilike::continue_SMC("cs_first", list(y = 1), continue_file(continue_y[1:6], particles = 50), results_name = "cs_bad_rows"),
               "not those of the run continued")
  expect_error(ilike::continue_SMC("cs_first", list(y = 1), continue_file(rev(continue_y[1:5]), particles = 50),
                                   results_name = "cs_bad_order"), "not those of the run continued")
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
  skip_if_not_installed("hdf5r")
  on.exit(unlink("cs_pq", recursive = TRUE), add = TRUE)
  unlink("cs_pq", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(continue_prequential_file(continue_ar[1:8], 1, particles = 50)), results_name = "cs_pq", seed = 1)
  iterations = list.files(file.path("cs_pq", "ilike_smc"), pattern = "^iteration[0-9]+$")
  final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
  h = hdf5r::H5File$new(file.path("cs_pq", "ilike_smc", final, "factor2_density", "output.h5"), mode = "r")
  terms = t(h[["term_losses"]]$read())
  seeds = t(h[["row_seeds"]]$read())
  h$close_all()
  # one row per particle: each particle is its chain's final state (dev/algorithms/smc.md WP). Each record holds the
  # terms of the rows wholly in at its particle's last move (GB4-R); the rows the last step took in after it (or held in
  # part there) are not stored, and a continuation draws them again from the particle's seed, which every record keeps
  expect_equal(dim(terms), c(50, 7))
  expect_true(all(is.finite(terms[, 1])))
  expect_true(all(apply(terms, 1, function(r) all(is.finite(r[cumsum(!is.finite(r)) == 0])))))
  expect_equal(dim(seeds), c(50, 2))
  expect_true(all(is.finite(seeds)))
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

# (generalised-bayes.md RL1) a small Markov decision process, s[t + 1] = s[t] + theta a[t] + N(0, 0.5^2), in episodes of
# ten steps stacked; rows = scored leaves out each episode's first state. Two episodes, then the third by continue_SMC,
# with the moves of generalised Bayesian reinforcement learning: unadjusted adaptive Langevin with zeroth-order gradients
continue_mdp_s = c(0, -1.14, -2.398, -3.175, -3.142, -2.122, -1.645, -2.17, -2.844, -3.365, 0, -0.723, 0.221, 0.09, 0.249,
                   0.946, 1.622, 2.608, 2.014, 1.443, 0, 0.841, 1.68, 2.178, 1.92, 2.007, 2.201, 2.315, 2.825, 2.223)
continue_mdp_a = c(1, -1, -1, 1, 1, 1, -1, -1, -1, -1, -1, 1, 1, 1, 1, 1, 1, -1, -1, 1, 1, 1, 1, -1, 1, 1, 1, 1, -1, -1)
continue_mdp_file = function(n)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { s = [", paste(continue_mdp_s[1:n], collapse = ", "), "]"),
               paste0("  a = [", paste(continue_mdp_a[1:n], collapse = ", "), "]"),
               paste0("  scored = [", paste(setdiff(2:n, c(11, 21)), collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 1)",
               "  factor f = sbi(energy_score(50), forecast = cpp::forecast_s, data = s, rows = scored)", "}", "algorithm smc {",
               paste0("  move m = unadjusted(adaptive_langevin(theta, step = 0.5, gradient = zeroth_order(mu = 1e-4, repeats = 4, ",
                      "common = true)), smc_adapt = gaussian())"),
               "  termination = iterations(5)", "  sequence = data(fraction, [0, 0.5, 1], factors = [f], order = given)",
               "  target = cess(0.9)", "  particles = 300", "}", "cpp {",
               "Data forecast_s(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               "{ arma::colvec s(1); s(0) = data[\"s\"](t - 2) + parameters[\"theta\"][0] * data[\"a\"](t - 2) + rnorm(rng, 0.0, 0.5); return Data(\"s\", s); }",
               "}"), f)
  f
}

test_that("an MDP's episodes with rows = scored: thermostat and zeroth-order moves, continued, against quadrature", {
  skip_on_cran()
  on.exit(unlink(c("cs_mdp20", "cs_mdp30"), recursive = TRUE), add = TRUE)
  unlink(c("cs_mdp20", "cs_mdp30"), recursive = TRUE)
  # the exact prequential energy-score posterior: the forecasts are N(s[t - 1] + theta a[t - 1], 0.5^2)
  exact = function(n)
  {
    rows = setdiff(2:n, c(11, 21)); s = continue_mdp_s; a = continue_mdp_a
    score = function(theta) { z = (s[rows] - s[rows - 1] - theta * a[rows - 1]) / 0.5
                              sum(2 * 0.5 * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)) - 2 * 0.5 / sqrt(pi)) }
    g = seq(-2, 3, length = 5001); log_q = dnorm(g, 0, 1, log = TRUE) - sapply(g, score)
    q = exp(log_q - max(log_q)); q = q / sum(q); m = sum(g * q)
    c(mean = m, sd = sqrt(sum((g - m)^2 * q)))
  }
  f20 = continue_mdp_file(20)
  ilike::SMC_with_MCMC(ilike::compile(f20), results_name = "cs_mdp20", seed = 1)
  z = ilike::continue_SMC("cs_mdp20", list(s = continue_mdp_s[21:30], a = continue_mdp_a[21:30], scored = 22:30), f20,
                          results_name = "cs_mdp30", seed = 11)
  expect_equal(attr(z, "start"), 18 / 27)
  for (n in c(20, 30))
  {
    run = continue_final(paste0("cs_mdp", n), "theta"); e = exact(n)
    expect_lt(abs(run[["mean"]] - e[["mean"]]), 0.15 * e[["sd"]])
    expect_equal(run[["sd"]], e[["sd"]], tolerance = 0.15)
  }
  # the rows scored must be given with the new rows
  expect_error(ilike::continue_SMC("cs_mdp20", list(s = continue_mdp_s[21:30], a = continue_mdp_a[21:30]), f20,
                                   results_name = "cs_mdp_bad"), "scored")
})

# (generalised-bayes.md GB4-R) a forecast written as a generator, continued with Langevin moves: the old rows' forecasts are
# drawn again from each particle's stored draw seed, so the gradient comes from the forecasts that gave the stored terms
continue_generator_file = function(y, scale = 1, particles = 1000)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(20), forecast = cpp::h, noise = normal(1), data = y, from = 2)", "}",
               "algorithm smc {", "  move = metropolis_hastings(langevin(phi, [[0.05]], 1))", "  termination = iterations(5)",
               "  sequence = data(fraction, [0, 1], factors = [s], order = given)", "  target = cess(0.9)",
               paste0("  particles = ", particles), "}", "cpp {",
               "template <class T> std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data, int t)",
               paste0("{ return std::vector<T>(1, parameters[\"phi\"][0] * data[\"y\"](t - 2) + ", scale, " * u(0)); }"), "}"), f)
  f
}

test_that("a forecast factor continues without drawing its old rows again: their terms and gradient are kept", {
  skip_if_not_installed("hdf5r")
  on.exit(unlink(c("cs_g1", "cs_g2", "cs_k1", "cs_k2"), recursive = TRUE), add = TRUE)
  unlink(c("cs_g1", "cs_g2", "cs_k1", "cs_k2"), recursive = TRUE)
  # a generator with Langevin moves: each record keeps its seed and the gradient of its rows wholly in
  r = ilike::compile(continue_generator_file(continue_ar[1:8], particles = 50))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_g1", seed = 1))
  its = list.files(file.path("cs_g1", "ilike_smc"), "^iteration"); final = its[which.max(as.integer(sub("iteration", "", its)))]
  h = hdf5r::H5File$new(file.path("cs_g1", "ilike_smc", final, "factor2_density", "output.h5"), mode = "r")
  seeds = t(h[["row_seeds"]]$read()); gradients = h[["row_gradients"]]$read(); h$close_all()
  expect_equal(ncol(seeds), 2)
  expect_true(all(is.finite(seeds)))
  expect_true(any(is.finite(gradients)))
  z = suppressMessages(ilike::continue_SMC("cs_g1", list(y = continue_ar[9:12]), r, results_name = "cs_g2", seed = 2))
  expect_true(is.finite(attr(z, "log_evidence")))
  # a fixed schedule whose last step takes in rows 6 to 8 with no move after: those rows have no stored terms, and the
  # restart draws exactly them again from the seeds (20 particles x 3 forecasts x 3 rows), not the rows kept
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(continue_ar[1:8], collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)",
               "  factor s = sbi(energy_score(3), forecast = cpp::fy, data = y, from = 2)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(phi, 0.3))", "  termination = iterations(2)",
               "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}", "cpp {",
               "Data fy(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)",
               "{ Rcpp::Rcout << \"ilike-forecast \" << t << std::endl; arma::colvec y(1); y(0) = parameters[\"phi\"][0] * data[\"y\"](t - 2) + rnorm(rng, 0.0, 1.0); return Data(\"y\", y); }",
               "}"), f)
  k = ilike::compile(f)
  invisible(capture.output(suppressMessages(ilike::SMC_with_MCMC(k, results_name = "cs_k1", seed = 1))))
  # (one step to the end of the new rows and no move: the restart's draws and the new rows' only)
  out = capture.output(z <- suppressMessages(ilike::continue_SMC("cs_k1", list(y = continue_ar[9:10]), k, results_name = "cs_k2",
                                                                    seed = 2, schedule = c(7 / 9, 1))))
  rows = table(as.integer(sub("ilike-forecast ", "", out[grepl("ilike-forecast", out)])))
  # (the estimator's setup draws one simulation of every row in each run)
  # (at 0.5 of the 7 rows, rows 2 to 4 are wholly in at the last move and row 5 half in: rows 5 to 8 are drawn again)
  expect_equal(as.vector(rows[as.character(2:4)]), rep(1, 3))
  expect_equal(as.vector(rows[as.character(5:8)]), rep(61, 4))
  expect_true(is.finite(z))
})

test_that("a variable without gradient moves does not cost the stored gradient of the others", {
  skip_if_not_installed("hdf5r")
  # phi moved by Langevin (its gradient kept with each record), b by a random walk (no gradient: missing in the
  # record). The restart keeps phi's stored gradient, so the kept rows are not drawn again: the generator runs at
  # double (the simulator; its Jacobian runs at Dual) only for the setup's one simulation of them. (A record keeps the
  # gradient of its state's last gradient computation, so the Langevin move comes last in each sweep: a random-walk
  # move accepted after it would leave the new state without one, and that particle's old rows would be drawn again)
  on.exit(unlink(c("cs_v1", "cs_v2"), recursive = TRUE), add = TRUE)
  unlink(c("cs_v1", "cs_v2"), recursive = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(continue_ar[1:8], collapse = ", "), "] }"), "model {", "  phi ~ norm(0, 1)", "  b ~ norm(0, 1)",
               "  factor s = sbi(energy_score(5), forecast = cpp::h, noise = normal(1), data = y, from = 2)", "}",
               "algorithm smc {", "  move m1 = metropolis(norm_rw(b, 0.5))", "  move m2 = metropolis_hastings(langevin(phi, [[0.05]], 1))",
               "  termination = iterations(2)", "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}",
               "cpp {", "template <class T> std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data, int t)",
               "{ if constexpr (std::is_same<T, double>::value) Rcpp::Rcout << \"ilike-forecast \" << t << std::endl;",
               "  return std::vector<T>(1, parameters[\"phi\"][0] * data[\"y\"](t - 2) + u(0)); }", "}"), f)
  r = ilike::compile(f)
  invisible(capture.output(suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_v1", seed = 1))))
  its = list.files(file.path("cs_v1", "ilike_smc"), "^iteration"); final = its[which.max(as.integer(sub("iteration", "", its)))]
  # (the priors of phi and b are factors 1 and 2)
  h = hdf5r::H5File$new(file.path("cs_v1", "ilike_smc", final, "factor3_density", "output.h5"), mode = "r")
  gradients = t(h[["row_gradients"]]$read()); h$close_all()
  # (one column each for phi and b; b's always missing)
  expect_equal(ncol(gradients), 2)
  expect_true(all(is.nan(gradients[, 2]) | is.na(gradients[, 2])))
  expect_true(any(is.finite(gradients[, 1])))
  out = capture.output(z <- suppressMessages(ilike::continue_SMC("cs_v1", list(y = continue_ar[9:10]), r, results_name = "cs_v2",
                                                                    seed = 2, schedule = c(7 / 9, 1))))
  rows = table(as.integer(sub("ilike-forecast ", "", out[grepl("ilike-forecast", out)])))
  # (rows 2 to 4 are wholly in at the last move, at 0.5 of the 7 rows: only the setup draws them)
  expect_equal(as.vector(rows[as.character(2:4)]), rep(1, 3))
  expect_true(is.finite(z))
})

test_that("a forecast generator continued with Langevin moves agrees with one run over all the data", {
  skip_on_cran()
  on.exit(unlink(c("cs_ga", "cs_gb", "cs_gall"), recursive = TRUE), add = TRUE)
  unlink(c("cs_ga", "cs_gb", "cs_gall"), recursive = TRUE)
  y = continue_ar
  r = ilike::compile(continue_generator_file(y[1:8]))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_ga", seed = 1))
  z = suppressMessages(ilike::continue_SMC("cs_ga", list(y = y[9:16]), r, results_name = "cs_gb", seed = 2))
  z_all = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(continue_generator_file(y)), results_name = "cs_gall", seed = 3))
  continued = continue_final("cs_gb", "phi"); all = continue_final("cs_gall", "phi")
  expect_lt(abs(continued[["mean"]] - all[["mean"]]), 0.15 * all[["sd"]])
  expect_equal(continued[["sd"]], all[["sd"]], tolerance = 0.15)
  expect_lt(abs(attr(z, "log_evidence") - as.numeric(z_all)), 0.3)
})

# (generalised-bayes.md GB-16) simulation-based likelihoods: with store_output = TRUE each estimator writes its
# simulations for the final generation only, and continue_SMC makes each particle's estimate again from them, so
# the continuation starts from the stored run's state (each particle with its own simulations). continue_sbi_model
# writes y (taken in by the data sequence) and z (fixed, six values) for a normal mean, with the factor of the case:
# es, mmd and gen (an energy score through a generator) on y; sl and abc on z, outside the sequence, beside an exact
# factor on y
continue_sbi_cpp = c(
  "Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ arma::colvec y(1); y(0) = rnorm(rng, parameters[\"mu\"][0], 1.0); return Data(\"y\", y); }",
  "Data simz(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{ arma::colvec z(6); for (int i = 0; i < 6; ++i) z(i) = rnorm(rng, parameters[\"mu\"][0], 1.0); return Data(\"z\", z); }",
  "Data summ(const Data &data)",
  "{ arma::colvec s(2); s(0) = arma::mean(data[\"z\"].col(0)); s(1) = arma::stddev(data[\"z\"].col(0)); return Data(\"z\", s); }",
  "template <class T>", "std::vector<T> generate_y(const ParametersT<T> &parameters, const arma::colvec &u)",
  "{ return std::vector<T>(1, parameters[\"mu\"][0] + u(0)); }",
  "arma::colvec draw_u(RandomNumberGenerator &rng)", "{ return arma::colvec(1, arma::fill::value(rnorm(rng, 0.0, 1.0))); }",
  # (generalised-bayes.md GB-19 S3b4) a regression through the origin, y_i ~ N(mu x_i, 1), simulated at the covariates
  "Data simx(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
  "{ arma::colvec x = arma::vectorise(data[\"x\"]); arma::colvec y(x.n_elem); for (arma::uword i = 0; i < x.n_elem; ++i) y(i) = rnorm(rng, parameters[\"mu\"][0] * x(i), 1.0); return Data(\"y\", y); }")
continue_sbi_z = c(0.562, 1.193, 0.072, 0.913, 1.638, 0.405)
continue_sbi_x = c(0.4, 1.3, -0.2, 0.9, 1.8, 0.1, -0.7, 1.1, 0.6, 1.5, -0.4, 0.3, 2.0, 0.8, -1.0, 1.2)

continue_sbi_model = function(case, y, particles = 1000, store = "TRUE")
{
  keep = paste0("store_output = ", store)
  factor = switch(case,
    es = paste0("  factor s = sbi(energy_score(10, ", keep, "), simulate = cpp::sim, data = y)"),
    mmd = paste0("  factor s = sbi(mmd(10, bandwidth = 1, ", keep, "), simulate = cpp::sim, data = y)"),
    ks = paste0("  factor s = sbi(kernel_score(10, ", keep, "), simulate = cpp::sim, data = y)"),
    gen = paste0("  factor s = sbi(energy_score(10, ", keep, "), generator = cpp::generate_y, noise = cpp::draw_u, data = y)"),
    cov = paste0("  factor s = sbi(energy_score(10, ", keep, "), simulate = cpp::simx, data = y, covariates = x)"),
    sl = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
           paste0("  factor g = sbi(sl(20, ", keep, "), simulate = cpp::simz, data = z, summaries = cpp::summ)")),
    abc = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
            paste0("  factor g = sbi(euclidean_uniform_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 1.5, ",
                   keep, "), simulate = cpp::simz, data = z, summaries = cpp::summ)")),
    # (generalised-bayes.md GB-16c) estimates that keep only their values, outside the sequence: continued by the exchange step
    wass = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
             "  factor g = sbi(wasserstein_abc(20, tolerance_variable = epsilon, tolerance = 1.5, kernel = gaussian), simulate = cpp::simz, data = z)"),
    mmdabc = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
               "  factor g = sbi(mmd_abc(20, tolerance_variable = epsilon, tolerance = 1, kernel = gaussian), simulate = cpp::simz, data = z)"),
    is = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2", "  w ~ norm(mu, 1)", "  integrate w with is(points = 20)",
           "  for (i in 1:6) z[i] ~ norm(w, 1)"),
    sav = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2", "  beta ~ unif(0, 1)",
            "  x ~ ising(beta, nb, nn, normaliser = sav(points = 1, at = 0.3))"))
  f = tempfile(fileext = ".ilike")
  covariates = if (case == "cov") paste0("; x = [", paste(continue_sbi_x[seq_along(y)], collapse = ", "), "]") else ""
  if (case == "sav")
    covariates = paste0("; ", lattice(3)$data, "; x = [1, 1, 0, 1, 0, 0, 1, 0, 0]")
  move = if (case == "sav") "  move = metropolis(mvnorm_rw([mu, beta], [[0.16, 0], [0, 0.04]]), smc_adapt = gaussian(2.38))"
         else "  move = metropolis(norm_rw(mu, 0.4), smc_adapt = gaussian(2.38))"
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]; z = [", paste(continue_sbi_z, collapse = ", "), "]", covariates, " }"),
               "model {", "  mu ~ norm(0, 3)", factor, "}",
               "algorithm smc {", move, "  termination = iterations(5)",
               paste0("  sequence = data(fraction, [", paste(format((0:length(y))/length(y), digits = 15), collapse = ", "),
                      "], factors = [s], order = given)"),
               paste0("  particles = ", particles), "}", "cpp {", continue_sbi_cpp, "}"), f)
  ilike::compile(f)
}

continue_sbi_file = function(results, factor_folder, dataset = NULL)
{
  its = list.files(file.path(results, "ilike_smc"), "^iteration")
  sapply(its[order(as.integer(sub("iteration", "", its)))], function(it) {
    file = file.path(results, "ilike_smc", it, factor_folder, "output.h5")
    if (!file.exists(file))
      return(NA)
    skip_if_not_installed("hdf5r")
    h = hdf5r::H5File$new(file, mode = "r"); on.exit(h$close_all())
    if (is.null(dataset)) length(h[["log_likelihood"]]$read()) else if (dataset %in% names(h)) prod(h[[dataset]]$dims) else 0
  })
}

test_that("simulation-based likelihoods: store_output = TRUE writes the final generation's simulations, and continue_SMC needs it", {
  names = c("cs_sbi_es", "cs_sbi_es2", "cs_sbi_gen", "cs_sbi_abc", "cs_sbi_abc2", "cs_sbi_no", "cs_sbi_ks", "cs_sbi_c")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)
  unlink(names, recursive = TRUE)
  y = c(0.3, 1.1, -0.4, 2.0)
  # an energy score: its simulations (10 per particle, 20 particles) only in the final generation's file
  r = continue_sbi_model("es", y, particles = 20)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_sbi_es", seed = 1))
  sims = continue_sbi_file("cs_sbi_es", "factor2_density", "simulations")
  expect_equal(unname(sims), c(rep(0, length(sims) - 1), 10 * 20))
  # through a generator: its noise too (the gradient of a restored estimate is its own)
  suppressMessages(ilike::SMC_with_MCMC(continue_sbi_model("gen", y, particles = 20), results_name = "cs_sbi_gen", seed = 1))
  expect_equal(unname(tail(continue_sbi_file("cs_sbi_gen", "factor2_density", "noise"), 1)), 10 * 20)
  # ABC: each particle's estimate is written in every generation; its simulated summaries (20 of 2) only in the last
  a = continue_sbi_model("abc", y, particles = 20)
  suppressMessages(ilike::SMC_with_MCMC(a, results_name = "cs_sbi_abc", seed = 1))
  expect_true(all(continue_sbi_file("cs_sbi_abc", "factor3_smc") == 20))
  sims = continue_sbi_file("cs_sbi_abc", "factor3_smc", "simulations")
  expect_equal(unname(sims), c(rep(0, length(sims) - 1), 20 * 2 * 20))
  # with store_output = FALSE only the estimates are written (for ABC too); continue_SMC then starts from the stored
  # run's previous point of the sequence, by the exchange step (GB-16b), and says so
  suppressMessages(ilike::SMC_with_MCMC(continue_sbi_model("abc", y, particles = 20, store = "FALSE"), results_name = "cs_sbi_no", seed = 1))
  expect_true(all(continue_sbi_file("cs_sbi_no", "factor3_smc") == 20))
  expect_true(all(continue_sbi_file("cs_sbi_no", "factor3_smc", "simulations") == 0))
  expect_warning(z <- ilike::continue_SMC("cs_sbi_no", list(y = 0.8), continue_sbi_model("abc", y, particles = 20, store = "FALSE"),
                                          results_name = "cs_sbi_c", seed = 2), "much larger result files")
  expect_true(is.finite(attr(z, "log_evidence")))
  # the continuation's own run keeps its simulations (continue_SMC(..., store_output = TRUE), the default)
  expect_gt(tail(continue_sbi_file("cs_sbi_c", "factor3_smc", "simulations"), 1), 0)
  # a kernel score with the median bandwidth (which moves with new rows) is refused
  k = continue_sbi_model("ks", y, particles = 20)
  suppressMessages(ilike::SMC_with_MCMC(k, results_name = "cs_sbi_ks", seed = 1))
  expect_error(ilike::continue_SMC("cs_sbi_ks", list(y = 0.8), k, results_name = "cs_sbi_c"), "bandwidth")
  # the energy score and ABC continue
  z = suppressMessages(ilike::continue_SMC("cs_sbi_es", list(y = c(0.8, 1.4)), r, results_name = "cs_sbi_es2", seed = 2))
  expect_true(is.finite(z))
  z = suppressMessages(ilike::continue_SMC("cs_sbi_abc", list(y = c(0.8, 1.4)), a, results_name = "cs_sbi_abc2", seed = 2))
  expect_true(is.finite(z))
})

# (GB-16 follow-up) the continuation's first generation draws no simulations for a restored factor: with one step
# to the end (no moves at the last target), the simulator is called once only, by the estimator's setup (which
# draws one simulation to learn the simulated variables, in every run); before, each particle simulated afresh
test_that("Wasserstein and MMD ABC, is(...) and sav(...) estimates outside the sequence continue by the exchange step", {
  names = c("cs_e1", "cs_e2")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)
  y = c(0.3, 1.1, -0.4, 2.0)
  for (case in c("wass", "mmdabc", "is", "sav"))
  {
    unlink(names, recursive = TRUE)
    r = continue_sbi_model(case, y, particles = 30)
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_e1", seed = 1))
    expect_warning(z <- suppressMessages(ilike::continue_SMC("cs_e1", list(y = c(0.8, 1.4)), r, results_name = "cs_e2", seed = 2)),
                   "kept only its estimates")
    expect_true(is.finite(attr(z, "log_evidence")))
  }
})

# (generalised-bayes.md GB-16b) a filter in the data sequence beside a factor that kept only its estimates: a run with a
# filter keeps rich generations, whose records are at the final target, so the continuation starts where the run ended
# (the filters restored as usual) and only the estimates take the exchange step
continue_filter_files = function(y, particles = 50)
{
  d = tempfile(); dir.create(d)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
               "  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = 1)",
               "  time = ssm(index = i, first_index = 0, last_index = length(y) - 1, time = t, initial_time = 0,",
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", "cpp {",
               "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }",
               "}", "algorithm kalman {", "}"), file.path(d, "inner.ilike"))
  writeLines(c("import \"inner.ilike\" as inner",
               paste0("data { y = [", paste(y, collapse = ", "), "]; z = [", paste(continue_sbi_z, collapse = ", "), "] }"),
               "model {", "  a ~ unif(-1, 1)", "  factor filter = kf(inner)",
               "  factor g = sbi(sl(20), simulate = cpp::simza, data = z, summaries = cpp::summ)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(2)",
               paste0("  sequence = data(fraction, [", paste(format((0:length(y))/length(y), digits = 15), collapse = ", "), "], factors = [filter])"),
               paste0("  particles = ", particles), "}", "cpp {",
               "Data simza(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec z(6); for (int i = 0; i < 6; ++i) z(i) = rnorm(rng, parameters[\"a\"][0], 1.0); return Data(\"z\", z); }",
               "Data summ(const Data &data)",
               "{ arma::colvec s(2); s(0) = arma::mean(data[\"z\"].col(0)); s(1) = arma::stddev(data[\"z\"].col(0)); return Data(\"z\", s); }",
               "}"), file.path(d, "outer.ilike"))
  ilike::compile(file.path(d, "outer.ilike"))
}
continue_filter_y = c(0.31, -0.42, 0.95, 0.12, -0.67, 0.58, 1.21, 0.44, -0.15, 0.72, 0.03, -0.88, 0.51, 0.97, 0.26, -0.34)

test_that("a filter in the sequence beside an estimate kept alone continues where the run ended", {
  on.exit(unlink(c("cs_f1", "cs_f2"), recursive = TRUE), add = TRUE)
  unlink(c("cs_f1", "cs_f2"), recursive = TRUE)
  r = continue_filter_files(continue_filter_y[1:6])
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_f1", seed = 1))
  expect_warning(z <- suppressMessages(ilike::continue_SMC("cs_f1", list(y = continue_filter_y[7:8]), r, results_name = "cs_f2", seed = 2)),
                 "starts where that run ended")
  expect_true(is.finite(attr(z, "log_evidence")))
})

test_that("a filter beside an estimate kept alone, continued, agrees with one run over all the data", {
  skip_on_cran()
  on.exit(unlink(c("cs_fa", "cs_fb", "cs_fall"), recursive = TRUE), add = TRUE)
  unlink(c("cs_fa", "cs_fb", "cs_fall"), recursive = TRUE)
  y = continue_filter_y
  r = continue_filter_files(y[1:8], particles = 1000)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_fa", seed = 1))
  z = suppressWarnings(suppressMessages(ilike::continue_SMC("cs_fa", list(y = y[9:16]), r, results_name = "cs_fb", seed = 2)))
  all = suppressMessages(ilike::SMC_with_MCMC(continue_filter_files(y, particles = 1000), results_name = "cs_fall", seed = 3))
  continued = continue_final("cs_fb", "a"); one = continue_final("cs_fall", "a")
  expect_lt(abs(attr(z, "log_evidence") - as.numeric(all)), 0.3)
  expect_lt(abs(continued[["mean"]] - one[["mean"]]), 0.1 * one[["sd"]])
  expect_equal(continued[["sd"]], one[["sd"]], tolerance = 0.1)
})

test_that("a continuation draws no simulations for a factor it restores", {
  on.exit(unlink(c("cs_sbi_k1", "cs_sbi_k2"), recursive = TRUE), add = TRUE)
  unlink(c("cs_sbi_k1", "cs_sbi_k2"), recursive = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0] }", "model {", "  mu ~ norm(0, 3)",
               "  factor s = sbi(energy_score(5, store_output = TRUE), simulate = cpp::sim, data = y)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.5))", "  termination = iterations(1)",
               "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}", "cpp {",
               "Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ Rcpp::Rcout << \"ilike-test-simulation\" << std::endl; arma::colvec y(1); y(0) = rnorm(rng, parameters[\"mu\"][0], 1.0); return Data(\"y\", y); }",
               "}"), f)
  r = ilike::compile(f)
  invisible(capture.output(suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_sbi_k1", seed = 1))))
  out = capture.output(z <- suppressMessages(ilike::continue_SMC("cs_sbi_k1", list(y = c(0.8, 1.4)), r, results_name = "cs_sbi_k2",
                                                                    seed = 2, schedule = c(4/6, 1))))
  expect_equal(sum(grepl("ilike-test-simulation", out)), 1)
  expect_true(is.finite(z))
})

test_that("a scoring rule with covariates continues with new simulations of all the rows; a factor outside the sequence whose covariates grow is refused", {
  on.exit(unlink(c("cs_cov_1", "cs_cov_2"), recursive = TRUE), add = TRUE)
  unlink(c("cs_cov_1", "cs_cov_2"), recursive = TRUE)
  y = c(0.3, 1.1, -0.4, 2.0)
  r = continue_sbi_model("cov", y, particles = 20)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_cov_1", seed = 1))
  z = suppressMessages(ilike::continue_SMC("cs_cov_1", list(y = c(0.8, 1.4), x = continue_sbi_x[5:6]), r, results_name = "cs_cov_2", seed = 2))
  expect_true(is.finite(z))
  expect_true(is.finite(attr(z, "log_evidence")))
  # (outside the sequence, its stored simulations are of the old covariates)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0]; x = [0.4, 1.3, -0.2, 0.9] }", "model {", "  mu ~ norm(0, 3)",
               "  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
               "  factor g = sbi(sl(20, store_output = TRUE), simulate = cpp::simx, data = y, covariates = x)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.4))", "  termination = iterations(1)",
               "  sequence = data(fraction, [0, 0.5, 1], factors = [s], order = given)", "  particles = 20", "}",
               "cpp {", continue_sbi_cpp, "}"), f)
  r = ilike::compile(f)
  unlink(c("cs_cov_1", "cs_cov_2"), recursive = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_cov_1", seed = 1))
  expect_error(ilike::continue_SMC("cs_cov_1", list(y = c(0.8, 1.4), x = c(0.5, 0.7)), r, results_name = "cs_cov_2", seed = 2),
               "covariates, which grow")
})

test_that("continuing simulation-based likelihoods: two parts against one run over all the data (the same pseudo-marginal target)", {
  skip_on_cran()
  set.seed(11)
  y = round(rnorm(16, 0.7, 1), 3)
  # (store_output = TRUE: restored exactly; FALSE: from the previous point of the sequence, by the exchange step)
  for (case in c("es", "mmd", "sl", "abc", "cov", "es-false", "mmd-false", "sl-false", "abc-false", "wass", "mmdabc", "is", "sav"))
  {
    store = if (grepl("-false$", case)) "FALSE" else "TRUE"
    case = sub("-false$", "", case)
    on.exit(unlink(c("cs_sbi_all", "cs_sbi_1", "cs_sbi_2"), recursive = TRUE), add = TRUE)
    unlink(c("cs_sbi_all", "cs_sbi_1", "cs_sbi_2"), recursive = TRUE)
    all = suppressMessages(ilike::SMC_with_MCMC(continue_sbi_model(case, y), results_name = "cs_sbi_all", seed = 1))
    r = continue_sbi_model(case, y[1:8], store = store)
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_sbi_1", seed = 2))
    # (with covariates the new rows are drawn anew at the restart for all the rows, the particles weighted by the exchange)
    new = if (case == "cov") list(y = y[9:16], x = continue_sbi_x[9:16]) else list(y = y[9:16])
    z = suppressWarnings(suppressMessages(ilike::continue_SMC("cs_sbi_1", new, r, results_name = "cs_sbi_2", seed = 3)))
    continued = continue_final("cs_sbi_2", "mu"); one = continue_final("cs_sbi_all", "mu")
    # (for the MMD, the total includes the move of the stored evidence to all the data's observation term)
    # (C1990) tolerances from the spread of these runs over seeds: for es, cov
    # and sl, four seeds each, the evidence differed by up to 0.34, the means
    # by up to 0.2 sd and the sds by up to 18% (0.1 sd and 10% failed one
    # seed of four before C1970's change of random numbers, and one after)
    expect_lt(abs(attr(z, "log_evidence") - as.numeric(all)), 0.4)
    expect_lt(abs(continued[["mean"]] - one[["mean"]]), 0.25 * one[["sd"]])
    expect_equal(continued[["sd"]], one[["sd"]], tolerance = 0.2)
  }
})

# the evidence of all the data, from a run on part of them continued with the
# rest, is that of one run on all of them (mean over seeds: the estimates of
# both are unbiased on the evidence's own scale)
test_that("continue_SMC beside an estimated factor gives the evidence of one run on all the data", {
  skip_on_cran()
  names = c("cs_ev1", "cs_ev2")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)
  y = c(0.3, 1.1, -0.4, 2.0); more = c(0.8, 1.4)
  for (case in c("es", "mmd", "sl", "abc", "wass", "mmdabc", "is", "sav"))
  {
    part = continue_sbi_model(case, y, particles = 1000)
    whole = continue_sbi_model(case, c(y, more), particles = 1000)
    continued = vapply(1:4, function(seed) {
      unlink(names, recursive = TRUE)
      suppressMessages(ilike::SMC_with_MCMC(part, results_name = "cs_ev1", seed = seed))
      as.numeric(attr(suppressWarnings(suppressMessages(ilike::continue_SMC("cs_ev1", list(y = more), part, results_name = "cs_ev2", seed = 10 + seed))), "log_evidence"))
    }, 1)
    once = vapply(1:4, function(seed) as.numeric(suppressMessages(ilike::SMC_with_MCMC(whole, seed = seed))), 1)
    expect_lt(abs(mean(continued) - mean(once)), max(0.1, 4*sqrt((var(continued) + var(once))/4)), label = case)
    expect_lt(sd(continued), 0.35, label = paste(case, "spread"))
  }
})

test_that("a prequential posterior of one term is continued", {
  on.exit(unlink(c("cs_one", "cs_two"), recursive = TRUE), add = TRUE)
  unlink(c("cs_one", "cs_two"), recursive = TRUE)
  f = continue_prequential_file(continue_ar[1:2], 0, particles = 100) # (from = 2: one row is scored)
  first = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "cs_one", seed = 1)
  more = ilike::continue_SMC("cs_one", list(y = continue_ar[3:6]), f, results_name = "cs_two", seed = 2)
  expect_equal(attr(more, "start"), 1/5)
  expect_equal(attr(more, "log_evidence"), as.numeric(first) + as.numeric(more))
})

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
  expect_true(file.exists(file.path("cs_first", "ilike_data_record.rds")))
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
  on.exit(unlink("cs_pq", recursive = TRUE), add = TRUE)
  unlink("cs_pq", recursive = TRUE)
  ilike::SMC_with_MCMC(ilike::compile(continue_prequential_file(continue_ar[1:8], 1, particles = 50)), results_name = "cs_pq", seed = 1)
  iterations = list.files(file.path("cs_pq", "ilike_smc"), pattern = "^iteration[0-9]+$")
  final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
  h = hdf5r::H5File$new(file.path("cs_pq", "ilike_smc", final, "factor2_density", "output.h5"), mode = "r")
  terms = t(h[["term_losses"]]$read())
  h$close_all()
  # one row per particle: each particle is its chain's final state
  # (dev/algorithms/smc.md WP); at the last target every term is computed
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
  "arma::colvec draw_u(RandomNumberGenerator &rng)", "{ return arma::colvec(1, arma::fill::value(rnorm(rng, 0.0, 1.0))); }")
continue_sbi_z = c(0.562, 1.193, 0.072, 0.913, 1.638, 0.405)

continue_sbi_model = function(case, y, particles = 1000, store = "TRUE")
{
  keep = paste0("store_output = ", store)
  factor = switch(case,
    es = paste0("  factor s = sbi(energy_score(10, ", keep, "), simulate = cpp::sim, data = y)"),
    mmd = paste0("  factor s = sbi(mmd(10, bandwidth = 1, ", keep, "), simulate = cpp::sim, data = y)"),
    ks = paste0("  factor s = sbi(kernel_score(10, ", keep, "), simulate = cpp::sim, data = y)"),
    gen = paste0("  factor s = sbi(energy_score(10, ", keep, "), generator = cpp::generate_y, noise = cpp::draw_u, data = y)"),
    sl = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
           paste0("  factor g = sbi(sl(20, ", keep, "), simulate = cpp::simz, data = z, summaries = cpp::summ)")),
    abc = c("  for (i in 1:length(y)) factor s += -0.5 * (y[i] - mu)^2",
            paste0("  factor g = sbi(euclidean_uniform_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 1.5, ",
                   keep, "), simulate = cpp::simz, data = z, summaries = cpp::summ)")))
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]; z = [", paste(continue_sbi_z, collapse = ", "), "] }"),
               "model {", "  mu ~ norm(0, 3)", factor, "}",
               "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.4), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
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
  # with store_output = FALSE only the estimates are written (for ABC too), and continue_SMC refuses, naming the setting
  suppressMessages(ilike::SMC_with_MCMC(continue_sbi_model("abc", y, particles = 20, store = "FALSE"), results_name = "cs_sbi_no", seed = 1))
  expect_true(all(continue_sbi_file("cs_sbi_no", "factor3_smc") == 20))
  expect_true(all(continue_sbi_file("cs_sbi_no", "factor3_smc", "simulations") == 0))
  expect_error(ilike::continue_SMC("cs_sbi_no", list(y = 0.8), continue_sbi_model("abc", y, particles = 20, store = "FALSE"),
                                   results_name = "cs_sbi_c"), "store_output = TRUE")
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

test_that("continuing simulation-based likelihoods: two parts against one run over all the data (the same pseudo-marginal target)", {
  skip_on_cran()
  set.seed(11)
  y = round(rnorm(16, 0.7, 1), 3)
  for (case in c("es", "mmd", "sl", "abc"))
  {
    on.exit(unlink(c("cs_sbi_all", "cs_sbi_1", "cs_sbi_2"), recursive = TRUE), add = TRUE)
    unlink(c("cs_sbi_all", "cs_sbi_1", "cs_sbi_2"), recursive = TRUE)
    all = suppressMessages(ilike::SMC_with_MCMC(continue_sbi_model(case, y), results_name = "cs_sbi_all", seed = 1))
    r = continue_sbi_model(case, y[1:8])
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "cs_sbi_1", seed = 2))
    z = suppressMessages(ilike::continue_SMC("cs_sbi_1", list(y = y[9:16]), r, results_name = "cs_sbi_2", seed = 3))
    continued = continue_final("cs_sbi_2", "mu"); one = continue_final("cs_sbi_all", "mu")
    # (for the MMD, the total includes the move of the stored evidence to all the data's observation term)
    expect_lt(abs(attr(z, "log_evidence") - as.numeric(all)), 0.3)
    expect_lt(abs(continued[["mean"]] - one[["mean"]]), 0.1 * one[["sd"]])
    expect_equal(continued[["sd"]], one[["sd"]], tolerance = 0.1)
  }
})

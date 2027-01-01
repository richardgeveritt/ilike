# SampleStore (dev/plan.md C90): the compact store of points behind MCMC
# output. Checked against the existing Parameters functions.

test_that("SampleStore stores, selects and rebuilds points like Parameters", {
  r = ilike:::sample_store_check()
  expect_equal(r$size, 5)
  # (C2310) wide points (1,000 extra columns): room for the three asked for, not for 16; then it grows
  expect_equal(r$wide_bytes, 3*8*(1000 + 7))
  expect_equal(r$wide_last, 0:4)
  # columns of the chosen variables in the chosen order, as get_rowvec gives them
  expect_equal(r$matrix, r$expected)
  # fill_transposed writes the transpose from the given column on
  expect_equal(r$transposed[, 3:7], t(r$expected))
  expect_equal(r$transposed[, c(1, 2, 8)], matrix(0, 7, 3))
  # a point rebuilt with its shapes and its non-matrix variable
  expect_equal(r$theta3, r$expected_theta3)
  expect_equal(dim(r$theta3), c(2, 3))
  expect_equal(r$sigma3, matrix(-3, 1, 1))
  expect_identical(r$label3, "point3")
  expect_equal(r$extras, cbind(0:4, 100 + 0:4))
  expect_true(r$compatible_same)
  expect_false(r$compatible_wrong_size)
  expect_false(r$compatible_missing)
  # copies are independent
  expect_equal(r$copy_cleared_size, 0)
  expect_equal(r$original_size_after_copy_cleared, 5)
})

test_that("MCMC with thin stores every thin-th iteration of the same chain", {
  on.exit(unlink(c("thin_1", "thin_10"), recursive = TRUE), add = TRUE)
  files = system.file("extdata", c("test_gaussian_posterior.ilike", "test_m_proposal_norm_rw.ilike"), package = "ilike")
  recipe = ilike::compile(files)
  ilike::MCMC(recipe, results_name = "thin_1", seed = 3, initial_values = list(list(theta = 1)))
  ilike::MCMC(recipe, results_name = "thin_10", seed = 3, initial_values = list(list(theta = 1)), thin = 10)
  all = ilike::load_mcmc_output("thin_1"); thinned = ilike::load_mcmc_output("thin_10")
  expect_equal(nrow(thinned), nrow(all)/10)
  # thinning does not change the random numbers: iterations 10, 20, ... of the full chain
  expect_equal(thinned$Value, all$Value[seq(10, nrow(all), by = 10)])
  expect_error(ilike::MCMC(recipe, initial_values = list(list(theta = 1)), thin = 0), "positive whole number")
  # (C415) a thin equal to the number of iterations stores the last one; a larger one stores
  # nothing, so nothing is written, with a warning saying why
  on.exit(unlink(c("thin_all", "thin_more"), recursive = TRUE), add = TRUE)
  ilike::MCMC(recipe, results_name = "thin_all", seed = 3, initial_values = list(list(theta = 1)), thin = nrow(all))
  expect_equal(ilike::load_mcmc_output("thin_all")$Value, all$Value[nrow(all)])
  expect_warning(ilike::MCMC(recipe, results_name = "thin_more", seed = 3, initial_values = list(list(theta = 1)), thin = nrow(all) + 1),
                 paste0("no iteration was stored, so no output was written: thin = ", nrow(all) + 1, " is larger than the number of iterations"), fixed = TRUE)
  expect_length(list.files("thin_more", recursive = TRUE), 0)
  # (IF3, C420) burn_in: the first iterations are run but not stored, and thinning
  # counts after them (iterations 95 + 10, 95 + 20, ... of the same chain); the
  # loader records the settings
  on.exit(unlink(c("burn_in", "burn_in_more", "chains_all", "chains_burn_in"), recursive = TRUE), add = TRUE)
  ilike::MCMC(recipe, results_name = "burn_in", seed = 3, initial_values = list(list(theta = 1)), thin = 10, burn_in = 95)
  burnt = ilike::load_mcmc_output("burn_in")
  expect_equal(burnt$Value, all$Value[seq(105, nrow(all), by = 10)])
  expect_identical(c(attr(burnt, "burn_in"), attr(burnt, "thin")), c(95L, 10L))
  expect_identical(c(attr(all, "burn_in"), attr(all, "thin")), c(0L, 1L))
  expect_identical(attr(ilike::load_mcmc_output("burn_in", ggmcmc = TRUE), "nBurnin"), 95L)
  expect_error(ilike::MCMC(recipe, initial_values = list(list(theta = 1)), burn_in = -1), "burn_in must be a whole number")
  expect_warning(ilike::MCMC(recipe, results_name = "burn_in_more", seed = 3, initial_values = list(list(theta = 1)), burn_in = nrow(all)),
                 paste0("burn_in + thin = ", nrow(all), " + 1 is more than the number of iterations"), fixed = TRUE)
  expect_length(list.files("burn_in_more", recursive = TRUE), 0)
  # several chains (run side by side, each storing its own rows)
  starts = list(list(theta = 1), list(theta = -1))
  ilike::MCMC(recipe, results_name = "chains_all", seed = 3, initial_values = starts)
  ilike::MCMC(recipe, results_name = "chains_burn_in", seed = 3, initial_values = starts, burn_in = 1000, thin = 3)
  full = ilike::load_mcmc_output("chains_all"); part = ilike::load_mcmc_output("chains_burn_in")
  for (chain in 1:2)
  {
    values = full$Value[full$Chain == chain]
    expect_equal(part$Value[part$Chain == chain], values[seq(1003, length(values), by = 3)])
  }
})

# (IF4, C421) store = c(...) (or store = [..] in an algorithm section): only
# the chosen variables are written, in the run's order; weights and
# likelihoods are always written. The random numbers are unchanged, so the
# values are those of a run that stores everything.
test_that("store chooses the variables written by MCMC, IS and SMC", {
  out = c("st_all", "st_some", "st_file", "st_is_all", "st_is_some", "st_smc_all", "st_smc_some")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  moves = c("  move a = metropolis(norm_rw(s, 0.3))", "  move c = metropolis(norm_rw(m, 0.3))",
            "  move d = metropolis(mvnorm_rw(b, [[0.1, 0], [0, 0.1]]))", "  termination = iterations(100)")
  writeLines(c("data { y = [0.5, 1.2] }", "model {", "  s ~ gamma(2, 1)", "  m ~ norm(0, 1)",
               "  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  for (i in 1:2) y[i] ~ norm(m + b[i], s)", "}",
               "algorithm mcmc {", moves, "}", "algorithm mcmc_file {", moves, "  store = [b, s]", "}"), f)
  recipe = ilike::compile(f)
  start = list(list(s = 1, m = 0, b = c(0, 0)))
  ilike::MCMC(recipe, results_name = "st_all", seed = 1, initial_values = start, algorithm = "mcmc")
  ilike::MCMC(recipe, results_name = "st_some", seed = 1, initial_values = start, algorithm = "mcmc", store = c("b", "s"))
  ilike::MCMC(recipe, results_name = "st_file", seed = 1, initial_values = start, algorithm = "mcmc_file")
  all = ilike::load_mcmc_output("st_all"); some = ilike::load_mcmc_output("st_some")
  expect_identical(unique(some$ParameterName), c("s", "b"))
  expect_identical(some$Value, all$Value[all$ParameterName %in% c("b", "s")])
  expect_identical(ilike::load_mcmc_output("st_file")$Value, some$Value)
  expect_identical(names(ilike::load_mcmc_output("st_some", wide = TRUE)), c("ExternalIndex", "Time", "Iteration", "Chain", "s_1", "b_1", "b_2"))
  expect_error(ilike::MCMC(recipe, results_name = "", initial_values = start, algorithm = "mcmc", store = c("b", "q")),
               "store: q is not a variable of the run \\(its variables: s, m, b\\)")
  ilike::IS(recipe, results_name = "st_is_all", seed = 1, number_of_importance_points = 50, algorithm = "mcmc")
  ilike::IS(recipe, results_name = "st_is_some", seed = 1, number_of_importance_points = 50, algorithm = "mcmc", store = "m")
  x = ilike::load_smc_output("st_is_all"); y = ilike::load_smc_output("st_is_some")
  expect_identical(y$Value, x$Value[x$ParameterName == "m"])
  expect_identical(unique(y$LogWeight), unique(x$LogWeight))
  ilike::SMC_with_MCMC(recipe, results_name = "st_smc_all", seed = 1, number_of_particles = 50, algorithm = "mcmc")
  ilike::SMC_with_MCMC(recipe, results_name = "st_smc_some", seed = 1, number_of_particles = 50, algorithm = "mcmc", store = "s")
  x = ilike::load_smc_output("st_smc_all"); y = ilike::load_smc_output("st_smc_some")
  expect_identical(y$Value, x$Value[x$ParameterName == "s"])
  # a variable padded to an indicator's largest value needs the indicator too
  padded = recipe
  padded$padded_variables = "b"
  padded$padded_indicators = "s"
  expect_error(ilike::MCMC(padded, results_name = "", initial_values = start, algorithm = "mcmc", store = "b"), "so s must be stored too")
  expect_error(ilike::MCMC(recipe, results_name = "", initial_values = start, algorithm = "mcmc", store = 3), "store is a vector of the names")
})

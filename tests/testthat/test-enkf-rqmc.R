# Randomised quasi-Monte Carlo in the ensemble Kalman filter
# (dev/algorithms/kalman.md QM-2, QM-4): at each step the members' standard
# normals are the points of a scrambled Sobol' point set, one per member.

test_that("the ensemble Kalman filter with quasi-random numbers: repeatable, the default unchanged, and the refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  r = ilike::compile(rqmc_ar1_file(d))
  run = function(...) ilike::EnKF(r, number_of_ensemble_members = 64, ...)
  a = run(seed = 1, random_numbers = "rqmc")
  expect_true(is.finite(a))
  expect_identical(run(seed = 1, random_numbers = "rqmc"), a)
  expect_false(identical(run(seed = 2, random_numbers = "rqmc"), a))
  expect_false(identical(run(seed = 1), a))
  expect_identical(run(seed = 1, random_numbers = "independent"), run(seed = 1))
  shifted = run(seed = 1, random_numbers = "rqmc", scramble = "shift")
  expect_true(is.finite(shifted))
  expect_false(identical(shifted, a))
  expect_error(run(seed = 1, random_numbers = "sobol"), "independent (the default) or rqmc", fixed = TRUE)
  expect_error(run(seed = 1, random_numbers = "rqmc", scramble = "random"), "owen (the default) or shift", fixed = TRUE)
  expect_error(run(seed = 1, random_numbers = "rqmc", estimator = "unbiased_gaussian"),
               "cannot use estimator = unbiased_gaussian", fixed = TRUE)
  # a uniform prior on the state is not drawn from standard normals
  u = ilike::compile(rqmc_ar1_file(d, prior = "unif(-1, 1)"))
  expect_error(ilike::EnKF(u, number_of_ensemble_members = 64, seed = 1, random_numbers = "rqmc"),
               "needs every draw of the inner model to be a built-in Gaussian", fixed = TRUE)
})

test_that("enkf(…, random_numbers = rqmc) in the language, and its refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(c(d, "enkf_rqmc_chain"), recursive = TRUE), add = TRUE)
  inner = readLines(rqmc_ar1_file(d, n = 20))
  y = inner[1]
  inner = sub("matrix = 0.7", "matrix = cpp::transition_matrix", inner[-1], fixed = TRUE)
  writeLines(c(inner, "cpp {", "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }", "}"),
             file.path(d, "inner.ilike"))
  outer = function(filter) {
    f = file.path(d, "outer.ilike")
    writeLines(c("import \"inner.ilike\" as inner", y, "model {", "  a ~ unif(-1, 1)", paste0("  factor filter = ", filter), "}",
                 "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(50)", "}"), f)
    f
  }
  m = ilike::compile(outer("enkf(inner, ensemble_members = 16, shifter = stochastic, random_numbers = rqmc(scramble = shift))"))
  ilike::MCMC(m, results_name = "enkf_rqmc_chain", seed = 1, initial_values = list(list(a = 0.5)))
  chain = ilike::load_mcmc_output("enkf_rqmc_chain")
  expect_true(all(is.finite(chain$Value)))
  expect_error(ilike::compile(outer("enkf(inner, ensemble_members = 16, shifter = stochastic, random_numbers = rqmc(scramble = halton))")),
               "rqmc(scramble = s): s is owen", fixed = TRUE)
  m = ilike::compile(outer("enkf(inner, ensemble_members = 16, shifter = stochastic, random_numbers = rqmc, correlated = true)"))
  expect_error(ilike::MCMC(m, seed = 1, initial_values = list(list(a = 0.5))), "cannot also carry its random numbers", fixed = TRUE)
})

test_that("quasi-random numbers make the ensemble Kalman filter's estimate less variable", {
  skip_on_cran()
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  r = ilike::compile(rqmc_ar1_file(d))
  plain = sapply(1:200, function(s) ilike::EnKF(r, number_of_ensemble_members = 64, seed = s))
  rqmc = sapply(1:200, function(s) ilike::EnKF(r, number_of_ensemble_members = 64, seed = s, random_numbers = "rqmc"))
  # (measured: variances 0.084 and 0.353, a quarter; the means -82.36 and
  # -82.42 against the Kalman filter's -82.34)
  expect_lt(var(rqmc), 0.5 * var(plain))
  expect_lt(abs(mean(rqmc) - ilike::KF(r)), 0.1)
})

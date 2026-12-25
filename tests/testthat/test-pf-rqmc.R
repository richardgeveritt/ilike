# Sequential quasi-Monte Carlo in the particle filter (Gerber & Chopin;
# dev/algorithms/state-space.md QM-S): at each step the particles are sorted
# along the Hilbert curve, and their ancestors and moves come from the points
# of a scrambled Sobol' point set (the first coordinate chooses the ancestor,
# the others are the move's normals).

test_that("the particle filter with quasi-random numbers: repeatable, the default unchanged, and the refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  r = ilike::compile(rqmc_ar1_file(d))
  run = function(...) ilike::PF(r, number_of_particles = 64, ...)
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
  expect_error(run(seed = 1, random_numbers = "rqmc", parallel = TRUE), "parallel = TRUE is not available", fixed = TRUE)
  # a uniform prior on the state is not drawn from standard normals
  u = ilike::compile(rqmc_ar1_file(d, prior = "unif(-1, 1)"))
  expect_error(ilike::PF(u, number_of_particles = 64, seed = 1, random_numbers = "rqmc"),
               "needs every draw of the particles to be a built-in Gaussian", fixed = TRUE)
})

test_that("pf(…, random_numbers = rqmc) in the language, and its refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(c(d, "pf_rqmc_chain"), recursive = TRUE), add = TRUE)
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
  m = ilike::compile(outer("pf(inner, particles = 16, random_numbers = rqmc(scramble = shift))"))
  ilike::MCMC(m, results_name = "pf_rqmc_chain", seed = 1, initial_values = list(list(a = 0.5)))
  chain = ilike::load_mcmc_output("pf_rqmc_chain")
  expect_true(all(is.finite(chain$Value)))
  expect_error(ilike::compile(outer("pf(inner, particles = 16, random_numbers = rqmc(scramble = halton))")),
               "rqmc(scramble = s): s is owen", fixed = TRUE)
  m = ilike::compile(outer("pf(inner, particles = 16, random_numbers = rqmc, correlated = crank_nicolson(sd = 0.1))"))
  expect_error(ilike::MCMC(m, seed = 1, initial_values = list(list(a = 0.5))), "cannot also carry its random numbers", fixed = TRUE)
  m = ilike::compile(outer("pf(inner, particles = 16, random_numbers = rqmc, parallel = true)"))
  expect_error(ilike::MCMC(m, seed = 1, initial_values = list(list(a = 0.5))), "parallel = TRUE is not available", fixed = TRUE)
})

test_that("quasi-random numbers make the particle filter's estimate less variable, and keep it unbiased", {
  skip_on_cran()
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  r = ilike::compile(rqmc_ar1_file(d))
  plain = sapply(1:200, function(s) ilike::PF(r, number_of_particles = 64, seed = s))
  rqmc = sapply(1:200, function(s) ilike::PF(r, number_of_particles = 64, seed = s, random_numbers = "rqmc"))
  expect_lt(var(rqmc), 0.5 * var(plain))
  # unbiased for the likelihood (not its log): the mean of the estimate over
  # the Kalman filter's likelihood is 1 within its standard error
  ratio = exp(rqmc - ilike::KF(r))
  expect_lt(abs(mean(ratio) - 1), 3 * sd(ratio) / sqrt(length(ratio)))
})

test_that("a state's prior stays built-in beside a data statement, so SQMC runs on a statement-written measurement", {
  # (2026-12-19) the state's prior was generated code once any statement was
  # (a data statement), and its draws could not take quasi-random numbers
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines(c("data { vector y }", "model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = 0.7, covariance = 0.5)",
               "  y ~ norm(x, 1)", "  time = ssm(index = i, first_index = 0, last_index = 4, time = t, initial_time = 0,",
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"), file.path(d, "inner.ilike"))
  f = file.path(d, "outer.ilike")
  writeLines(c("import \"inner.ilike\" as inner", "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)",
               "  factor f = pf(inner, particles = 32, random_numbers = rqmc)", "}"), f)
  r = ilike::compile(f)
  inner = r$factor[[2]]$algorithmic_likelihood$model
  expect_true(any(sapply(inner$factor, function(e) "prior" %in% names(e))))
  a = ilike::evaluate_log(r, parameters = list(a = 0.5), seed = 1)
  expect_true(is.finite(a))
  expect_identical(ilike::evaluate_log(r, parameters = list(a = 0.5), seed = 1), a)
})

test_that("the estimates of different points have different quasi-random numbers, in IS()", {
  skip_on_cran()
  y = c(0.5, 1.0, 0.2, -0.3, 0.8)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(c(paste0("import \"", system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), "\" as inner"), "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0.6999999, 0.7000001)",
               "  factor f = pf(inner, particles = 4, random_numbers = rqmc)", "}", "algorithm g { seed = 1 }"), "m.ilike")
  # the exact likelihood at a = 0.7, which the average of many independent estimates has to approach
  S = matrix(0, 5, 5)
  v = 1
  for (t in 1:5) { if (t > 1) v = 0.49 * v + 0.5; for (s in t:5) S[t, s] = S[s, t] = 0.7^(s - t) * v }
  S = S + diag(5)
  exact = -0.5 * (5 * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(y * solve(S, y)))
  for (seed in 1:3)
  {
    suppressMessages(ilike::IS("m.ilike", number_of_importance_points = 5000, seed = seed, results_name = paste0("r", seed), progress = FALSE))
    o = ilike::load_smc_output(paste0("r", seed))
    s = o$LogWeight
    expect_lt(max(abs(acf(s, plot = FALSE, lag.max = 3)$acf[2:4])), 5 / sqrt(5000))
    expect_lt(abs(o$NormalisingConstant[1] - exact), 5 * sd(exp(s)) / mean(exp(s)) / sqrt(5000))
  }
})

# (dev/algorithms/kalman.md QM-12) non-Gaussian data in the ensemble Kalman
# filter through a latent Gaussian observation (Katzfuss, Stroud & Wikle
# 2020): the inner file's Gaussian measurement factor has data w that are not
# data, and the data z have a statement reading w (z ~ pois(exp(1 + w))).
# Each step's density is a Monte Carlo integral against the filter's
# predictive of w, and the update Gibbs sweeps of pseudo-observations (GEnKF).

enkf_latent_files = function(d, n = 30)
{
  set.seed(5); x = numeric(n); x[1] = rnorm(1)
  for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  w = x + rnorm(n, 0, 0.5); z = rpois(n, exp(1 + w))
  time = c(paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
           "             time_difference = dt, time_step = 1, predictions_per_update = 1)")
  writeLines(c("data { vector z }", "model {", "  x ~ norm(0, 1)",
               "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
               "  factor obs = linear_gaussian(data = w, state = x, matrix = 1, covariance = 0.25)",
               "  z ~ pois(exp(1 + w))", time, "}", "cpp {",
               "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }", "}"),
             file.path(d, "inner.ilike"))
  # the same model with w in the state, (x, w), for a particle filter (exact)
  writeLines(c("data { vector z }", "model {", "  x ~ mvnorm([0, 0], [[1, 1], [1, 1.25]])",
               "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = [[0.5, 0.5], [0.5, 0.75]])",
               "  z ~ pois(exp(1 + x[2]))", time, "}", "cpp {",
               "arma::mat transition_matrix(const Parameters &parameters) { double a = parameters[\"a\"][0]; arma::mat A(2, 2, arma::fill::zeros); A(0, 0) = a; A(1, 0) = a; return A; }", "}"),
             file.path(d, "inner_pf.ilike"))
  function(factor, inner = "inner.ilike") {
    f = tempfile(tmpdir = d, fileext = ".ilike")
    writeLines(c(paste0("import \"", inner, "\" as inner"), paste0("data { z = [", paste(z, collapse = ", "), "] }"),
                 "model {", "  a ~ unif(-1, 1)", paste0("  factor filter = ", factor), "}"), f)
    f
  }
}

test_that("enkf with a latent Gaussian observation: repeatable, and the refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = enkf_latent_files(d, n = 10)
  r = ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic)"))
  a = ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 1)
  expect_true(is.finite(a))
  expect_identical(ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 1), a)
  expect_false(identical(ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 2), a))
  expect_false(identical(ilike::evaluate_log(ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, sweeps = 1)")),
                                             parameters = list(a = 0.7), seed = 1), a))
  # the latent integral's draws: quasi-random by default, independent on request
  expect_false(identical(ilike::evaluate_log(ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, latent_random_numbers = independent)")),
                                             parameters = list(a = 0.7), seed = 1), a))
  expect_error(ilike::evaluate_log(ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, latent_random_numbers = sobol)")),
                                   parameters = list(a = 0.7), seed = 1), "rqmc (the default: quasi-random draws) or independent", fixed = TRUE)
  expect_error(ilike::evaluate_log(ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = sqrt)")), parameters = list(a = 0.7), seed = 1),
               "needs the stochastic shifter", fixed = TRUE)
  # quasi-random members (since 2026-12-19): repeatable
  q = ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, random_numbers = rqmc)"))
  expect_identical(ilike::evaluate_log(q, parameters = list(a = 0.7), seed = 1), ilike::evaluate_log(q, parameters = list(a = 0.7), seed = 1))
  expect_error(ilike::evaluate_log(ilike::compile(outer("pf(inner, particles = 20)")), parameters = list(a = 0.7), seed = 1),
               "such a model is filtered by enkf(…) only", fixed = TRUE)
})

test_that("enkf with a latent Gaussian observation: close to the exact likelihood", {
  skip_on_cran() # a particle filter with 20,000 particles and ensembles of 800
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = enkf_latent_files(d)
  exact = ilike::compile(outer("pf(inner, particles = 20000)", "inner_pf.ilike"))
  approximate = ilike::compile(outer("enkf(inner, ensemble_members = 800, shifter = stochastic, latent_draws = 10000)"))
  for (a in c(0.3, 0.9)) {
    l = mean(sapply(1:2, function(s) ilike::evaluate_log(exact, parameters = list(a = a), seed = s)))
    e = mean(sapply(1:3, function(s) ilike::evaluate_log(approximate, parameters = list(a = a), seed = s)))
    # (measured at a = 0.3: exact -89.1, the ensemble filter -89.7, sd 0.26)
    expect_lt(abs(e - l), 1.2)
  }
})

test_that("enkf with a latent Gaussian observation: quasi-random draws make the estimate less variable", {
  skip_on_cran() # 40 runs with 200 members
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = enkf_latent_files(d)
  spread = function(numbers) {
    r = ilike::compile(outer(paste0("enkf(inner, ensemble_members = 200, shifter = stochastic, latent_random_numbers = ", numbers, ")")))
    var(sapply(1:20, function(s) ilike::evaluate_log(r, parameters = list(a = 0.3), seed = s)))
  }
  # (measured: sd 1.58 with independent draws, 0.67 quasi-random, 100 draws)
  expect_lt(spread("rqmc"), spread("independent") / 2)
})

test_that("enkf with a latent Gaussian observation: the exact likelihood when the data model is Gaussian", {
  skip_on_cran() # ensembles of 500
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  g = enkf_latent_gaussian(d)
  f = file.path(d, "outer_gaussian.ilike")
  writeLines(c("import \"inner_gaussian.ilike\" as inner", paste0("data { z = [", paste(g$z, collapse = ", "), "] }"), "model {", "  a ~ unif(-1, 1)",
               "  factor f = enkf(inner, ensemble_members = 500, shifter = stochastic)", "}"), f)
  r = ilike::compile(f)
  e = mean(sapply(1:3, function(s) ilike::evaluate_log(r, parameters = list(a = 0.5), seed = s))) - log(0.5)
  # (measured: -34.89 against -34.91; before the pseudo-observations started
  # from resampled draws, 5 sweeps from the prior's had not converged: -37.5)
  expect_lt(abs(e - g$log_likelihood), 0.4)
})

test_that("enkf with a latent Gaussian observation and correlated = crank_nicolson: runs, and more proposals accepted", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = enkf_latent_files(d, n = 10)
  r = ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, correlated = crank_nicolson(sd = 0.1))"))
  a = ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 1)
  expect_true(is.finite(a))
  expect_identical(ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 1), a)
  # member seeds too (since 2026-12-19: the latent step's seed is one more member's)
  q = ilike::compile(outer("enkf(inner, ensemble_members = 20, shifter = stochastic, correlated = true)"))
  expect_true(is.finite(ilike::evaluate_log(q, parameters = list(a = 0.7), seed = 1)))
  skip_on_cran() # two runs of 3,000 iterations
  outer = enkf_latent_files(d)
  old = setwd(d); on.exit(setwd(old), add = TRUE)
  run = function(extra) {
    f = outer(paste0("enkf(inner, ensemble_members = 50, shifter = stochastic", extra, ")"))
    writeLines(c(readLines(f), "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.15))", "  termination = iterations(3000)", "}"), f)
    unlink("latent_cn", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "latent_cn", seed = 1, initial_values = list(list(a = 0.5)))
    o = ilike::load_mcmc_output("latent_cn")
    o$Value[(o$ParameterName == "a") & (o$Iteration > 300)]
  }
  plain = run("")
  correlated = run(", correlated = crank_nicolson(sd = 0.1)")
  expect_gt(mean(diff(correlated) != 0), 1.2 * mean(diff(plain) != 0))
  expect_lt(abs(mean(correlated) - mean(plain)), 0.1)
})

test_that("enkf with a latent Gaussian observation and quasi-random members: less variable", {
  skip_on_cran() # 40 runs with 64 members
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = enkf_latent_files(d)
  spread = function(numbers) {
    r = ilike::compile(outer(paste0("enkf(inner, ensemble_members = 64, shifter = stochastic, random_numbers = ", numbers, ")")))
    var(sapply(1:20, function(s) ilike::evaluate_log(r, parameters = list(a = 0.3), seed = s)))
  }
  # (measured: sd 1.04 with independent members, 0.37 quasi-random)
  expect_lt(spread("rqmc"), spread("independent") / 3)
})

test_that("enkf with a latent Gaussian observation: the unbiased Gaussian estimate, member seeds, and SMC^2", {
  skip_on_cran() # 300 estimates, two PMMH runs and two SMC^2 runs
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  g = enkf_latent_gaussian(d)
  gfile = function(factor, algorithm = character(0)) {
    f = file.path(d, "g.ilike")
    writeLines(c("import \"inner_gaussian.ilike\" as inner", paste0("data { z = [", paste(g$z, collapse = ", "), "] }"), "model {",
                 "  a ~ unif(-1, 1)", paste0("  factor f = ", factor), "}", algorithm), f)
    ilike::compile(f)
  }
  # the unbiased estimate: the mean of the estimates over the exact likelihood is
  # close to 1. Over 20 steps it is not exactly 1, by about 3/members (C2570,
  # measured: 1.29 with 15 members, se 0.12; 1.10 with 30, 0.04; 1.03 with 100,
  # 0.02). With 30 members 300 estimates are too few: 2 of 16 such means were
  # more than 3 standard errors away, as a few large values carry them.
  r = gfile("enkf(inner, ensemble_members = 100, shifter = stochastic, estimator = unbiased_gaussian)")
  w = exp(sapply(1:300, function(s) ilike::evaluate_log(r, parameters = list(a = 0.5), seed = s)) - log(0.5) - g$log_likelihood)
  expect_lt(abs(mean(w) - 1), 3 * sd(w) / sqrt(length(w)))
  # SMC^2 (whole observations, and annealed): a does not enter the likelihood,
  # so the evidence is the exact likelihood (measured -34.76 to -34.84, exact -34.91)
  for (sequence in c(paste0("data(fraction, [", paste((0:20)/20, collapse = ", "), "], factors = [f], anneal = false)"),
                     "data(fraction, [0, 1], factors = [f], anneal = true)")) {
    r = gfile("enkf(inner, ensemble_members = 100, shifter = stochastic)",
              c("algorithm smc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(2)", paste0("  sequence = ", sequence),
                if (grepl("anneal = true", sequence)) "  target = cess(0.9)", "  particles = 200", "}"))
    unlink("enkf_latent_nested", recursive = TRUE)
    expect_lt(abs(as.numeric(ilike::SMC_with_MCMC(r, results_name = "enkf_latent_nested", seed = 1)) - g$log_likelihood), 0.4)
    # (C2270) the stored ensembles, updated by the last observation (the last
    # time's smoothed law is its filtered one)
    n = ilike::load_smc_output("enkf_latent_nested", nesting_level = 1, factor = 2, wide = TRUE)
    unlink("enkf_latent_nested", recursive = TRUE)
    n = n[n$ExternalTarget == max(n$ExternalTarget), ]; w = exp(n$LogWeight - max(n$LogWeight)); x = n[[grep("^x", names(n))]]
    m = sum(w*x)/sum(w)
    expect_lt(abs(m - g$smoothed_mean[g$n]), 0.05)
    expect_lt(abs(sum(w*(x - m)^2)/sum(w)/g$smoothed_variance[g$n] - 1), 0.1)
  }
  # member seeds in PMMH: more proposals accepted (measured 0.48 and 0.62)
  outer = enkf_latent_files(d)
  old = setwd(d); on.exit(setwd(old), add = TRUE)
  run = function(extra) {
    f = outer(paste0("enkf(inner, ensemble_members = 50, shifter = stochastic", extra, ")"))
    writeLines(c(readLines(f), "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.1))", "  termination = iterations(3000)", "}"), f)
    unlink("latent_seeds", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "latent_seeds", seed = 1, initial_values = list(list(a = 0.5)))
    o = ilike::load_mcmc_output("latent_seeds")
    o$Value[(o$ParameterName == "a") & (o$Iteration > 300)]
  }
  expect_gt(mean(diff(run(", correlated = true, refresh = 5")) != 0), 1.15 * mean(diff(run("")) != 0))
})

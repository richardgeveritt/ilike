# Delayed acceptance (dev/algorithms/mcmc-kernels.md DA; Christen & Fox 2005;
# Golightly, Henderson & Sherlock 2015): a move's screen = [...] stages before
# its own factors, with surrogate factors outside the target.

da_lines = function(algorithm, extra_model = character(0))
{
  c("data { y = [0.8, -0.4, 1.5, 0.3, 1.1] }",
    "model {", "  theta ~ norm(0, 1)", "  factor lik = cpp::lik",
    "  surrogate same = cpp::lik_copy", "  surrogate wide = cpp::lik_wide", extra_model, "}",
    "cpp {",
    "double lik(const Parameters &parameters, const Data &data)",
    "{ double s = 0.0; arma::mat y = data[\"y\"]; for (arma::uword i = 0; i < y.n_elem; ++i) s += dnorm(y[i], parameters[\"theta\"][0], 1.0); return s; }",
    "double lik_copy(const Parameters &parameters, const Data &data)",
    "{ double s = 0.0; arma::mat y = data[\"y\"]; for (arma::uword i = 0; i < y.n_elem; ++i) s += dnorm(y[i], parameters[\"theta\"][0], 1.0); return s; }",
    "double lik_wide(const Parameters &parameters, const Data &data)",
    "{ double s = 0.0; arma::mat y = data[\"y\"]; for (arma::uword i = 0; i < y.n_elem; ++i) s += dnorm(y[i], parameters[\"theta\"][0] + 0.3, 2.0); return s; }",
    "}", algorithm)
}

da_run = function(move, name, iterations, extra_algorithm = character(0), extra_model = character(0))
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_lines(c("algorithm mcmc {", paste0("  move m = ", move), extra_algorithm,
                        paste0("  termination = iterations(", iterations, ")"), "}"), extra_model), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = 0)))
  o = ilike::load_mcmc_output(name)
  # (a move with no screen writes no diagnostics)
  diagnostics = if (grepl("screen", move)) ilike::load_mcmc_diagnostics(name) else NULL
  list(theta = o$Value[o$ParameterName == "theta"], diagnostics = diagnostics)
}

test_that("a screen with a surrogate equal to the likelihood gives the plain move's chain", {
  # stage 1 has the plain move's ratio and uniform; stage 2's ratio is 0, so it
  # draws no uniform and passes
  plain = da_run("metropolis(norm_rw(theta, 1))", "da_plain", 300)
  screened = da_run("metropolis(norm_rw(theta, 1), screen = [same])", "da_same", 300)
  expect_identical(screened$theta, plain$theta)
  plain = da_run("independent_mh(norm(theta, 0.5, 1))", "da_imh_plain", 300)
  screened = da_run("independent_mh(norm(theta, 0.5, 1), screen = [same])", "da_imh_same", 300)
  expect_identical(screened$theta, plain$theta)
})

test_that("a screened move records the stages each proposal passed", {
  x = da_run("metropolis(norm_rw(theta, 2), screen = [wide])", "da_stages", 300)
  passed = x$diagnostics$stages_passed
  expect_true(all(passed %in% c(0, 1, 2)))
  # (the chain with its starting value 0 first, if that is not stored)
  theta = if (length(x$theta) == length(passed)) c(0, x$theta) else x$theta
  expect_identical(diff(theta) != 0, passed == 2)
  # some proposals pass the screen and are then rejected
  expect_gt(sum(passed == 1), 0)
})

test_that("surrogates and screens are refused where they do not apply", {
  expect_error(da_run("metropolis(norm_rw(theta, 1), factors = [theta, wide])", "da_refused", 5), "surrogate")
  expect_error(da_run("metropolis(norm_rw(theta, 1), screen = [wide], factors = [theta, wide])", "da_refused", 5), "surrogate")
  expect_error(da_run("unadjusted(langevin(theta, 0.1), screen = [wide])", "da_refused", 5), "screen")
  expect_error(da_run("metropolis(norm_rw(theta, 1), screen_prior = false)", "da_refused", 5), "screen")
  # an unadjusted move would leave the surrogates out of date
  expect_error(da_run("metropolis(norm_rw(theta, 1), screen = [wide])", "da_refused", 5,
                      c("  move m2 = unadjusted(norm_rw(theta, 0.1))", "  sweep = deterministic(m, m2)")), "unadjusted")
  # only MCMC() uses surrogates, for now
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(da_lines(c("algorithm is {", "  importance_points = 50", "}")), f)
  expect_error(ilike::IS(ilike::compile(f), seed = 1), "surrogate")
})

test_that("a sweep with a screened move and a plain one keeps the surrogate's value up to date", {
  # the plain move has the surrogate as a cut factor (evaluated after it is
  # accepted); the screened move's chain then has the exact posterior's mean
  skip_on_cran()
  x = da_run("metropolis(norm_rw(theta, 2), screen = [wide])", "da_sweep", 20000,
             c("  move m2 = metropolis(norm_rw(theta, 0.3))", "  sweep = deterministic(m, m2)"))
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  expect_equal(mean(x$theta), sum(y)/6, tolerance = 0.05)
  expect_equal(sd(x$theta), sqrt(1/6), tolerance = 0.05)
})

# daPMMH (Golightly, Henderson & Sherlock): a particle filter's likelihood
# screened by a cheap one: a Kalman filter on a model with the wrong
# measurement variance, and a particle filter with 20 particles (an estimate
# at both stages); the posterior against the one from the exact Kalman filter
test_that("delayed-acceptance PMMH has the exact posterior, with an exact or an estimated surrogate", {
  skip_on_cran()
  set.seed(4); n = 50; x = numeric(n); x[1] = rnorm(1)
  for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(n), 3)
  d = tempfile(); dir.create(d)
  on.exit(unlink(c(d, "da_pf_kf", "da_pf_pf", "da_kf"), recursive = TRUE), add = TRUE)
  inner = function(covariance, algorithm) c("model {", "  x ~ norm(0, 1)",
    "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
    paste0("  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = ", covariance, ")"),
    paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
    "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", "cpp {",
    "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }",
    "}", algorithm)
  writeLines(inner(1, c("algorithm filter {", "  particles = 200", "}")), file.path(d, "inner.ilike"))
  writeLines(inner(2, c("algorithm kalman {", "}")), file.path(d, "wrong.ilike"))
  writeLines(inner(1, c("algorithm kalman {", "}")), file.path(d, "exact.ilike"))
  outer = function(factor, surrogate, screen) c("import \"inner.ilike\" as inner", "import \"wrong.ilike\" as wrong",
    "import \"exact.ilike\" as exact", paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  a ~ unif(-1, 1)",
    paste0("  factor filter = ", factor), if (!is.null(surrogate)) paste0("  surrogate cheap = ", surrogate), "}",
    "algorithm mcmc {", paste0("  move m = metropolis(norm_rw(a, 0.3)", screen, ")"), "  termination = iterations(4000)", "}")
  writeLines(outer("pf(inner)", "kf(wrong)", ", screen = [cheap]"), file.path(d, "pf_kf.ilike"))
  writeLines(outer("pf(inner)", "pf(inner, particles = 20)", ", screen = [cheap]"), file.path(d, "pf_pf.ilike"))
  writeLines(outer("kf(exact)", NULL, ""), file.path(d, "kf.ilike"))
  a = function(name, file)
  {
    ilike::MCMC(ilike::compile(file.path(d, file)), results_name = name, seed = 1, initial_values = list(list(a = 0.5)))
    o = ilike::load_mcmc_output(name)
    o$Value[o$ParameterName == "a"][-(1:200)]
  }
  a_kf = a("da_kf", "kf.ilike")
  for (case in c("pf_kf", "pf_pf"))
  {
    a_da = a(paste0("da_", case), paste0(case, ".ilike"))
    expect_equal(mean(a_da), mean(a_kf), tolerance = 0.05, label = case)
    expect_equal(sd(a_da), sd(a_kf), tolerance = 0.15, label = case)
    # the expensive filter ran only for the proposals that passed the screen
    passed = ilike::load_mcmc_diagnostics(paste0("da_", case))$stages_passed
    expect_lt(mean(passed >= 1), 0.9, label = case)
  }
})

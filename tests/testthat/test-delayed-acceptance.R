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
    "algorithm mcmc {", paste0("  move m = metropolis(norm_rw(a, 0.3)", screen, ")"), "  termination = iterations(12000)", "}")
  writeLines(outer("pf(inner)", "kf(wrong)", ", screen = [cheap]"), file.path(d, "pf_kf.ilike"))
  writeLines(outer("pf(inner)", "pf(inner, particles = 20)", ", screen = [cheap]"), file.path(d, "pf_pf.ilike"))
  writeLines(outer("kf(exact)", NULL, ""), file.path(d, "kf.ilike"))
  a = function(name, file)
  {
    ilike::MCMC(ilike::compile(file.path(d, file)), results_name = name, seed = 1, initial_values = list(list(a = 0.5)))
    o = ilike::load_mcmc_output(name)
    o$Value[o$ParameterName == "a"][-(1:1000)]
  }
  a_kf = a("da_kf", "kf.ilike")
  for (case in c("pf_kf", "pf_pf"))
  {
    a_da = a(paste0("da_", case), paste0(case, ".ilike"))
    expect_equal(mean(a_da), mean(a_kf), tolerance = 0.05, label = case)
    # (7%: an error the size of a zero-valued surrogate's bias, 9%, shows)
    expect_equal(sd(a_da), sd(a_kf), tolerance = 0.07, label = case)
    # the expensive filter ran only for the proposals that passed the screen
    passed = ilike::load_mcmc_diagnostics(paste0("da_", case))$stages_passed
    expect_lt(mean(passed >= 1), 0.9, label = case)
  }
})

# (DA2) an exchange move with a screen: stage 1 the prior and a cheap
# surrogate of beta, stage 2 the factors with the exchange step's term (drawn
# only for proposals that pass the screen); a Potts model on a 3 x 3 lattice
# with 3 states, whose posterior is known by enumeration
da_exchange_run = function(name, iterations, screen = ", screen = [approx]")
{
  g = lattice(3)
  y = c(1, 1, 2, 1, 1, 2, 3, 3, 2)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { ", g$data, "; x = [", paste(y, collapse = ", "), "] }"), "model {", "  beta ~ unif(0, 3)",
               "  x ~ potts(beta, 3, nb, nn)", "  surrogate approx = cpp::approx", "}", "cpp {",
               "double approx(const Parameters &parameters, const Data &data) { return dnorm(parameters[\"beta\"][0], 0.8, 0.6); }",
               "}", "algorithm mcmc {",
               paste0("  move b = exchange(norm_rw(beta, 1), simulate = exact, transform = auto", screen, ")"),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(beta = 0.5)))
  o = ilike::load_mcmc_output(name)
  list(beta = o$Value[o$ParameterName == "beta"], passed = ilike::load_mcmc_diagnostics(name)$stages_passed)
}

test_that("an exchange move takes a screen, and records the stages each proposal passed", {
  x = da_exchange_run("da_exchange_short", 300)
  expect_true(all(x$passed %in% c(0, 1, 2)))
  beta = if (length(x$beta) == length(x$passed)) c(0.5, x$beta) else x$beta
  expect_identical(diff(beta) != 0, x$passed == 2)
  expect_gt(sum(x$passed == 0), 0)
  expect_gt(sum(x$passed == 1), 0)
  # a move whose step makes the new state has no stage before it
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(da_lines(c("algorithm mcmc {", "  move m = multiple_try(norm_rw(theta, 1), tries = 3, screen = [wide])",
                        "  termination = iterations(5)", "}")), f)
  expect_error(ilike::compile(f), "screen")
})

test_that("an exchange move with a screen has the posterior", {
  skip_on_cran()
  x = da_exchange_run("da_exchange_long", 20000)
  g = lattice(3); e = unnormalised_edges(g)
  y = c(1, 1, 2, 1, 1, 2, 3, 3, 2); ay = sum(y[e[, 1]] == y[e[, 2]])
  states = as.matrix(expand.grid(rep(list(1:3), 9))); A = apply(states, 1, function(s) sum(s[e[, 1]] == s[e[, 2]]))
  grid = seq(0.001, 2.999, by = 0.002)
  lp = sapply(grid, function(b) { a = b * A; b * ay - (max(a) + log(sum(exp(a - max(a))))) })
  w = exp(lp - max(lp)); probs = c(0.1, 0.25, 0.5, 0.75, 0.9)
  exact = sapply(probs, function(q) grid[which(cumsum(w/sum(w)) >= q)[1]])
  expect_lt(max(abs(quantile(x$beta, probs) - exact)), 0.1)
  # the exchange step's simulation ran only for proposals that passed the screen
  expect_lt(mean(x$passed >= 1), 0.9)
})

# (DA2) gradient = […]: the proposal's gradient from the screen's factors (a
# Langevin proposal whose drift is the surrogate's); the likelihood and the
# surrogates with their gradients
da_gradient_run = function(move, name, iterations)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  g = function(fn, shift, s) c(paste0("double ", fn, "(const Parameters &parameters, const Data &data)"),
    paste0("{ double v = 0.0; arma::mat y = data[\"y\"]; for (arma::uword i = 0; i < y.n_elem; ++i) v += dnorm(y[i], parameters[\"theta\"][0] + ", shift, ", ", s, "); return v; }"),
    paste0("arma::mat g_", fn, "(const std::string &variable, const Parameters &parameters, const Data &data)"),
    paste0("{ arma::mat y = data[\"y\"]; arma::mat d(1, 1); d(0, 0) = arma::accu(y - parameters[\"theta\"][0] - ", shift, ")/(", s, "*", s, "); return d; }"))
  writeLines(c("data { y = [0.8, -0.4, 1.5, 0.3, 1.1] }", "model {", "  theta ~ norm(0, 1)",
               "  factor lik = density(log = cpp::lik, gradient = cpp::g_lik)",
               "  surrogate same = density(log = cpp::same, gradient = cpp::g_same)",
               "  surrogate wide = density(log = cpp::wide, gradient = cpp::g_wide)", "}",
               "cpp {", g("lik", 0, 1), g("same", 0, 1), g("wide", 0.3, 2), "}",
               "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = 0)))
  o = ilike::load_mcmc_output(name)
  o$Value[o$ParameterName == "theta"]
}

test_that("gradient = […] takes the proposal's gradient from the screen's factors", {
  # the same gradient as the move's own factors, and a second stage of ratio 0
  plain = da_gradient_run("metropolis_hastings(langevin(theta, cov = 1, scale = 0.5))", "da_grad_plain", 300)
  screened = da_gradient_run("metropolis_hastings(langevin(theta, cov = 1, scale = 0.5), screen = [same], gradient = [theta, same])", "da_grad_same", 300)
  expect_identical(screened, plain)
  # a gradient from the cheap surrogate gives another chain
  wide = da_gradient_run("metropolis_hastings(langevin(theta, cov = 1, scale = 0.5), screen = [wide], gradient = [theta, wide])", "da_grad_wide", 300)
  expect_false(identical(wide, plain))
  expect_error(da_gradient_run("metropolis_hastings(langevin(theta, cov = 1, scale = 0.5), gradient = [theta, wide])", "da_grad_refused", 5), "screen")
})

test_that("a Langevin move with its drift from a surrogate has the posterior", {
  skip_on_cran()
  theta = da_gradient_run("metropolis_hastings(langevin(theta, cov = 1, scale = 0.5), screen = [wide], gradient = [theta, wide])", "da_grad_long", 20000)
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  expect_equal(mean(theta), sum(y)/6, tolerance = 0.05)
  expect_equal(sd(theta), sqrt(1/6), tolerance = 0.05)
})

# (DA2) SMC with MCMC moves: the sampler evaluates the surrogates in its first
# generation and the screened moves keep them up to date; the surrogate is
# not annealed (stage 1 is the prior times the surrogate at every power)
da_smc_run = function(name, particles, sequence = "annealing(power, [0, 0.05, 0.2, 0.5, 1])")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_lines(c("algorithm smc {", "  move m = metropolis(norm_rw(theta, 1), screen = [wide])", "  termination = iterations(5)",
                        paste0("  sequence = ", sequence), "}")), f)
  unlink(name, recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1)
  o = ilike::load_smc_output(name)
  last = o[(o$Target == max(o$Target)) & (o$ParameterName == "theta"), ]
  last = last[last$Iteration == max(last$Iteration), ]
  list(z = z, mean = sum(last$Value * exp(last$LogWeight - max(last$LogWeight))) / sum(exp(last$LogWeight - max(last$LogWeight))))
}

test_that("SMC with MCMC moves takes screened moves", {
  x = da_smc_run("da_smc_short", 50)
  expect_true(is.finite(x$z))
  # a sequence cannot change a surrogate
  expect_error(da_smc_run("da_smc_refused", 50, "annealing(power, [0, 0.5, 1], factors = [lik, wide])"), "surrogate")
})

test_that("SMC with screened moves has the evidence and the posterior", {
  skip_on_cran()
  x = da_smc_run("da_smc_long", 2000)
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  S = diag(5) + 1
  exact = -0.5 * (5 * log(2 * pi) + log(det(S)) + sum(y * solve(S, y)))
  expect_equal(as.numeric(x$z), exact, tolerance = 0.02)
  expect_equal(x$mean, sum(y)/6, tolerance = 0.05)
})

# (DA2) surrogate s = … for lik: annealed with lik, so the first stage has the
# power of the factor the surrogate approximates; its values are brought to
# each new power before the moves
da_smc_for_z = function(move, name)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  # (a second, screened move in every run: with surrogates the generations
  # are whole, and a run without them would move flat generations, whose
  # random numbers are drawn in another order)
  writeLines(da_lines(c("algorithm smc {", paste0("  move m = ", move), "  move m2 = metropolis(norm_rw(theta, 0.5), screen = [wide])",
                        "  sweep = deterministic(m, m2)", "  termination = iterations(3)",
                        "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"),
                      c("  surrogate same_for = cpp::lik_copy for lik", "  surrogate wide_for = cpp::lik_wide for lik")), f)
  unlink(name, recursive = TRUE)
  as.numeric(ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = 100, results_name = name, seed = 1))
}

test_that("a surrogate for a factor is annealed with it", {
  # equal to the likelihood and annealed with it: the first stage is the plain
  # move's ratio at every power and the second's is 0, so the same run
  plain = da_smc_for_z("metropolis(norm_rw(theta, 1))", "da_for_plain")
  screened = da_smc_for_z("metropolis(norm_rw(theta, 1), screen = [same_for])", "da_for_same")
  expect_identical(screened, plain)
  # without "for lik" it is not annealed, and the run differs
  unannealed = da_smc_for_z("metropolis(norm_rw(theta, 1), screen = [same])", "da_for_unannealed")
  expect_false(identical(unannealed, plain))
  # for must name a factor of the target
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(da_lines(c("algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 1), screen = [bad])", "  termination = iterations(5)", "}"),
                      "  surrogate bad = cpp::lik_copy for wide"), f)
  expect_error(ilike::compile(f), "surrogate")
})

test_that("SMC with a screen annealed with its factor has the evidence", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "da_for_long"), recursive = TRUE), add = TRUE)
  writeLines(da_lines(c("algorithm smc {", "  move m = metropolis(norm_rw(theta, 1), screen = [wide_for])", "  termination = iterations(5)",
                        "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"),
                      "  surrogate wide_for = cpp::lik_wide for lik"), f)
  z = as.numeric(ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = 2000, results_name = "da_for_long", seed = 1))
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  S = diag(5) + 1
  expect_equal(z, -0.5 * (5 * log(2 * pi) + log(det(S)) + sum(y * solve(S, y))), tolerance = 0.02)
})

# (DA3) two-level simulation-based factors by common random numbers:
# sbi(…, seeds = s) makes the factor's simulations start from the random
# numbers of the surrogate s's, so a full simulator that draws the first part
# with the same calls continues the cheap one
da_seeds_run = function(name, iterations, full_n, seeds = TRUE, points = c(10, 10), screen = TRUE)
{
  y = c(0.6, 1.4, 0.2, 1.1)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(y[1:full_n], collapse = ", "), "]"), "  y1 = [0.6, 1.4] }", "model {", "  theta ~ norm(0, 2)",
               paste0("  surrogate first = sbi(euclidean_uniform_abc(number_of_points = ", points[1],
                      ", tolerance_variable = e1, tolerance = 1.5), simulate = cpp::sim_first, data = y1)"),
               paste0("  factor lik = sbi(euclidean_uniform_abc(number_of_points = ", points[2],
                      ", tolerance_variable = e2, tolerance = 1.5), simulate = cpp::sim_full, data = y",
                      if (seeds) ", seeds = first" else "", ")"), "}",
               "cpp {",
               "Data sim_first(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec x(2); for (arma::uword i = 0; i < 2; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y1\", x); }",
               "Data sim_full(RandomNumberGenerator &rng, const Parameters &parameters)",
               paste0("{ arma::colvec x(", full_n, "); for (arma::uword i = 0; i < ", full_n,
                      "; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", x); }"), "}",
               "algorithm mcmc {", paste0("  move m = metropolis(norm_rw(theta, 1.5)", if (screen) ", screen = [first]" else "", ")"),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = 0.8)))
  o = ilike::load_mcmc_output(name)
  list(theta = o$Value[o$ParameterName == "theta"],
       passed = if (screen) ilike::load_mcmc_diagnostics(name)$stages_passed else NULL)
}

test_that("seeds = s gives a factor the random numbers of the surrogate s", {
  # the full simulator the same as the cheap one: with common seeds both
  # levels give the same estimate at every point, so a proposal that passes
  # the screen always passes the second stage; independent, it need not
  coupled = da_seeds_run("da_seeds_same", 300, 2)
  expect_false(any(coupled$passed == 1))
  expect_gt(sum(coupled$passed == 2), 0)
  independent = da_seeds_run("da_seeds_independent", 300, 2, seeds = FALSE)
  expect_gt(sum(independent$passed == 1), 0)
  # the two factors simulate the same number of points
  expect_error(da_seeds_run("da_seeds_refused", 5, 4, points = c(10, 20)), "same number of points")
})

test_that("delayed acceptance with a continued simulation has the ABC posterior", {
  skip_on_cran()
  x = da_seeds_run("da_seeds_long", 30000, 4)
  y = c(0.6, 1.4, 0.2, 1.1)
  grid = seq(-3, 4, by = 0.001)
  w = dnorm(grid, 0, 2) * sapply(grid, function(t) pchisq(1.5^2, df = 4, ncp = sum((y - t)^2)))
  w = w / sum(w)
  m = sum(w * grid)
  expect_equal(mean(x$theta), m, tolerance = 0.05)
  expect_equal(sd(x$theta), sqrt(sum(w * (grid - m)^2)), tolerance = 0.1)
  expect_lt(mean(x$passed >= 1), 0.9)
})

# (DA4) delayed-acceptance ABC-SMC (Everitt & Rowińska): a screened move
# whose cheap tolerance eps1 is chosen before each step by a pilot so that A
# particles are expected to pass the first stage (smc_adapt = pass(eps1, A)),
# with the expensive tolerance eps2 the SMC sequence
da_abc_lines = function(move, algorithm = "smc", sequence = "parameter(eps2, [3, 1, 0.5, 0.3, 0.2])")
{
  c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }", "model {", "  theta ~ norm(0, 3)",
    "  factor sim = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = eps2, tolerance = 3), simulate = cpp::sim, data = y, summaries = cpp::mean_of)",
    "  surrogate cheap = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = eps1, tolerance = 1), simulate = cpp::sim_cheap, data = y, summaries = cpp::mean_of)",
    "}", "cpp {",
    "Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
    "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", x); }",
    "Data sim_cheap(RandomNumberGenerator &rng, const Parameters &parameters)",
    "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0] + 0.2, 1.5); return Data(\"y\", x); }",
    "Data mean_of(const Data &data) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }", "}",
    paste0("algorithm ", algorithm, " {"), paste0("  move m = ", move), "  termination = iterations(5)",
    if (algorithm == "smc") paste0("  sequence = ", sequence), "}")
}

da_abc_run = function(name, particles, move = "metropolis(norm_rw(theta, 0.5), screen = [cheap], smc_adapt = [gaussian(2.38), pass(eps1, 200)])")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_abc_lines(move), f)
  unlink(name, recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1)
  o = ilike::load_smc_output(name)
  last = o[(o$Target == max(o$Target)) & (o$ParameterName == "theta"), ]
  last = last[last$Iteration == max(last$Iteration), ]
  w = exp(last$LogWeight - max(last$LogWeight)); w = w / sum(w)
  m = sum(w * last$Value)
  targets = unique(o[, c("Target", "TargetParameters")])
  eps1 = as.numeric(sub(".*eps1=([^;]*);.*", "\\1", targets$TargetParameters[targets$Target > min(targets$Target)]))
  list(z = as.numeric(z), mean = m, var = sum(w * (last$Value - m)^2), eps1 = eps1)
}

test_that("smc_adapt = pass(eps1, A) chooses a screen's tolerance in SMC", {
  x = da_abc_run("da_pass_short", 100, "metropolis(norm_rw(theta, 0.5), screen = [cheap], smc_adapt = pass(eps1, 30))")
  expect_true(is.finite(x$z))
  # the tolerance chosen at each step is in the output (TargetParameters);
  # at the first step too, which read the priors unevaluated before they were
  # evaluated first (the bisection then stopped at its cap, about 1e12)
  expect_true(all(is.finite(x$eps1)))
  expect_true(all(x$eps1 < 100))
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # without a screen
  writeLines(da_abc_lines("metropolis(norm_rw(theta, 0.5), smc_adapt = pass(eps1, 30))"), f)
  expect_error(ilike::compile(f), "screen")
  # in MCMC(): no population
  writeLines(da_abc_lines("metropolis(norm_rw(theta, 0.5), screen = [cheap], smc_adapt = pass(eps1, 30))", algorithm = "mcmc"), f)
  expect_error(ilike::MCMC(ilike::compile(f), seed = 1, initial_values = list(list(theta = 0.9))), "pass")
})

test_that("delayed-acceptance ABC-SMC with a piloted screen has the ABC posterior", {
  skip_on_cran()
  x = da_abc_run("da_pass_long", 1000)
  ybar = mean(c(1.3, 0.2, 0.9, 1.7, 0.4))
  lik = function(t) pnorm((ybar + 0.2 - t) / sqrt(0.2)) - pnorm((ybar - 0.2 - t) / sqrt(0.2))
  f = function(t) dnorm(t, 0, 3) * lik(t)
  Z = integrate(f, -Inf, Inf)$value
  m = integrate(function(t) t * f(t), -Inf, Inf)$value / Z
  v = integrate(function(t) (t - m)^2 * f(t), -Inf, Inf)$value / Z
  expect_equal(x$mean, m, tolerance = 0.1)
  expect_equal(x$var, v, tolerance = 0.15)
})

# (DA4) target = unique(U): the next target chosen so that the step's
# resampling keeps U distinct particles, predicted exactly from the uniforms
# the resampling then uses
da_unique_run = function(name, particles, U, iterations = 2)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  # (a likelihood sharp against the prior, so that several steps are needed)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.05)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(theta, 0.05))", paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 1])", paste0("  target = unique(", U, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1)
  o = ilike::load_smc_output(name)
  o = o[o$ParameterName == "theta", ]
  list(z = as.numeric(z), distinct = sapply(sort(unique(o$Target)), function(t) length(unique(o$AncestorIndex[o$Target == t]))))
}

test_that("target = unique(U) keeps U distinct particles at each resampling", {
  x = da_unique_run("da_unique_short", 40, 25)
  # every step but the last (which may end at the final target with more)
  # that resampled keeps exactly 25
  inner = head(x$distinct[-1], -1)
  expect_gt(length(inner), 0)
  expect_true(all(inner[inner < 40] == 25))
  expect_true(any(inner == 25))
  expect_error(da_unique_run("da_unique_refused", 40, 50), "unique")
})

test_that("SMC with target = unique(U) has the evidence", {
  skip_on_cran()
  x = da_unique_run("da_unique_long", 2000, 1000, iterations = 5)
  expect_equal(x$z, dnorm(1, 0, sqrt(1 + 0.05^2), log = TRUE), tolerance = 0.02)
})

# (DA4) initial_points = A: the first generation is A points from the
# importance proposal, each copied N/A times
da_initial_run = function(name, particles, A, iterations = 3)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(theta, 0.5))", paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 0.3, 1])", paste0("  initial_points = ", A), "}"), f)
  unlink(name, recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1)
  o = ilike::load_smc_output(name)
  o = o[o$ParameterName == "theta", ]
  list(z = as.numeric(z), first = o$Value[o$Target == min(o$Target)])
}

test_that("initial_points = A makes the first generation from A points, each copied", {
  x = da_initial_run("da_initial_short", 40, 10)
  expect_length(x$first, 40)
  expect_equal(length(unique(x$first)), 10)
  expect_true(all(table(x$first) == 4))
  expect_error(da_initial_run("da_initial_refused", 40, 7), "divide")
})

test_that("SMC from copied initial points has the evidence", {
  skip_on_cran()
  x = da_initial_run("da_initial_long", 4000, 1000, iterations = 10)
  expect_equal(x$z, dnorm(1, 0, sqrt(1.25), log = TRUE), tolerance = 0.02)
})

# (DA4) multifidelity ABC (Prescott & Baker): the cheap simulation's ABC value
# corrected by the expensive one's with probability eta1 (cheap accepts) or
# eta2 (cheap rejects): unbiased, signed when eta1 < 1; with IS from the prior
# (the paper's algorithm) against the ABC posterior by quadrature
da_mf_lines = function(continuation, extra = character(0))
{
  c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }", "model {", "  theta ~ norm(0, 3)",
    "  factor mf = multifidelity(",
    "    low = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e1, tolerance = 0.3), simulate = cpp::sim_cheap, data = y, summaries = cpp::mean_of),",
    "    high = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e2, tolerance = 0.3), simulate = cpp::sim, data = y, summaries = cpp::mean_of),",
    paste0("    continuation = ", continuation, extra, ")"), "}", "cpp {",
    "Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
    "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", x); }",
    "Data sim_cheap(RandomNumberGenerator &rng, const Parameters &parameters)",
    "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0] + 0.2, 1.2); return Data(\"y\", x); }",
    "Data mean_of(const Data &data) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }", "}")
}

da_mf_run = function(name, points, continuation)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_mf_lines(continuation), f)
  unlink(name, recursive = TRUE)
  notes = character(0)
  z = withCallingHandlers(ilike::IS(ilike::compile(f), number_of_importance_points = points, results_name = name, seed = 1),
                          message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") })
  o = ilike::load_smc_output(name)
  o = o[o$ParameterName == "theta", ]
  sgn = if ("Sign" %in% names(o)) o$Sign else rep(1, nrow(o))
  w = sgn * exp(o$LogWeight - max(o$LogWeight))
  list(z = z, mean = sum(w * o$Value) / sum(w), signed = "Sign" %in% names(o), negative = any(sgn < 0),
       notes = notes[grepl("^multifidelity:", notes)])
}

test_that("multifidelity(…) combines a cheap and an expensive simulation", {
  x = da_mf_run("da_mf_short", 2000, "[0.3, 0.1]")
  expect_true(is.finite(x$mean))
  expect_true(x$signed)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(da_mf_lines("[0, 0.1]"), f)
  expect_error(ilike::compile(f), "continuation")
})

test_that("multifidelity IS has the ABC posterior", {
  skip_on_cran()
  x = da_mf_run("da_mf_long", 200000, "[0.3, 0.1]")
  ybar = mean(c(1.3, 0.2, 0.9, 1.7, 0.4))
  lik = function(t) pnorm((ybar + 0.3 - t) / sqrt(0.2)) - pnorm((ybar - 0.3 - t) / sqrt(0.2))
  g = function(t) dnorm(t, 0, 3) * lik(t)
  m = integrate(function(t) t * g(t), -Inf, Inf)$value / integrate(g, -Inf, Inf)$value
  # (the signed estimate's spread: with 50,000 points six seeds gave
  # 0.82-0.93 around 0.878, sd about 0.047; with 200,000 about 0.024)
  expect_equal(x$mean, m, tolerance = 0.1)
})

# (DA4) continuation = optimal(pilot, cost, floor, adapt): the paper's
# optimum after a burn-in at continuation 1, then fixed
test_that("continuation = optimal(…) chooses the paper's optimum from the rates seen", {
  x = da_mf_run("da_mf_optimal", 3000, "optimal(pilot = 1000, cost = [1, 20])")
  expect_length(x$notes, 1)
  numbers = as.numeric(regmatches(x$notes, gregexpr("-?[0-9.]+(e-?[0-9]+)?", x$notes))[[1]])
  # after N points, (tp, fp, fn), then [eta1, eta2]
  r = numbers[2:4]; eta = numbers[5:6]
  phi = function(e1, e2) (r[1] - r[2] + r[2]/e1 + r[3]/e2) * (1 + 20*e1 + 20*e2)
  grid = seq(0.01, 1, by = 0.001)
  best = min(outer(grid, grid, phi))
  expect_lte(phi(eta[1], eta[2]), best * (1 + 1e-3))
  expect_true(is.finite(x$mean))
  expect_warning(da_mf_run("da_mf_adapt", 600, "optimal(pilot = 200, cost = [1, 20], adapt = true)"), "consistent")
})

test_that("multifidelity IS with the optimal continuation has the ABC posterior", {
  skip_on_cran()
  x = da_mf_run("da_mf_optimal_long", 200000, "optimal(pilot = 2000, cost = [1, 20])")
  ybar = mean(c(1.3, 0.2, 0.9, 1.7, 0.4))
  lik = function(t) pnorm((ybar + 0.3 - t) / sqrt(0.2)) - pnorm((ybar - 0.3 - t) / sqrt(0.2))
  g = function(t) dnorm(t, 0, 3) * lik(t)
  m = integrate(function(t) t * g(t), -Inf, Inf)$value / integrate(g, -Inf, Inf)$value
  # (the signed estimate's spread: with 50,000 points six seeds gave
  # 0.82-0.93 around 0.878, sd about 0.047; with 200,000 about 0.024)
  expect_equal(x$mean, m, tolerance = 0.1)
})

# (DA4) pass(eps1, A, reuse = true): Everitt & Rowińska's rule, the trials
# chosen from are the particles' first moves (not exact given the
# population; the paper reports the bias small)
test_that("pass(…, reuse = true) makes the trials the first moves", {
  x = da_abc_run("da_reuse_short", 100, "metropolis(norm_rw(theta, 0.5), screen = [cheap], smc_adapt = pass(eps1, 30, reuse = true))")
  expect_true(is.finite(x$z))
})

test_that("delayed-acceptance ABC-SMC with the paper's tolerance rule is close to the ABC posterior", {
  skip_on_cran()
  x = da_abc_run("da_reuse_long", 1000, "metropolis(norm_rw(theta, 0.5), screen = [cheap], smc_adapt = [gaussian(2.38), pass(eps1, 200, reuse = true)])")
  ybar = mean(c(1.3, 0.2, 0.9, 1.7, 0.4))
  lik = function(t) pnorm((ybar + 0.2 - t) / sqrt(0.2)) - pnorm((ybar - 0.2 - t) / sqrt(0.2))
  f = function(t) dnorm(t, 0, 3) * lik(t)
  Z = integrate(f, -Inf, Inf)$value
  m = integrate(function(t) t * f(t), -Inf, Inf)$value / Z
  expect_equal(x$mean, m, tolerance = 0.1)
})

# (DA5) surrogate s = fitted(lik, variables = [theta]): a quadratic fitted to
# the population's values of lik before each step's moves (exact given the
# population); here log lik is quadratic in theta, so the fit is close to it
da_fitted_run = function(name, particles, extra = "  surrogate fit = fitted(lik, variables = [theta])", screen = "[fit]")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_lines(c("algorithm smc {", paste0("  move m = metropolis(norm_rw(theta, 1), screen = ", screen, ")"),
                        "  termination = iterations(5)", "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), extra), f)
  unlink(name, recursive = TRUE)
  as.numeric(ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1))
}

test_that("fitted(lik, variables) surrogates run, and are refused where they do not apply", {
  expect_true(is.finite(da_fitted_run("da_fitted_short", 100)))
  expect_error(da_fitted_run("da_fitted_refused", 50, "  factor bad = fitted(lik, variables = [theta])", "[wide]"), "surrogate")
  expect_error(da_fitted_run("da_fitted_refused", 50, "  surrogate fit = fitted(lik, variables = [nothing])"), "nothing")
})

test_that("SMC with a fitted surrogate has the evidence", {
  skip_on_cran()
  z = da_fitted_run("da_fitted_long", 2000)
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  S = diag(5) + 1
  expect_equal(z, -0.5 * (5 * log(2 * pi) + log(det(S)) + sum(y * solve(S, y))), tolerance = 0.02)
})

# (DA5b) in MCMC(), a fitted surrogate is refit along each chain from its
# states (at iterations 2^k), during burn-in only when there is one, so the
# stored chain's kernel is fixed
da_fitted_mcmc = function(name, iterations, burn_in)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(da_lines(c("algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 1), screen = [fit])",
                        paste0("  termination = iterations(", iterations, ")"), paste0("  burn_in = ", burn_in), "}"),
                      "  surrogate fit = fitted(lik, variables = [theta])"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = 0)))
  o = ilike::load_mcmc_output(name)
  list(theta = o$Value[o$ParameterName == "theta"], passed = ilike::load_mcmc_diagnostics(name)$stages_passed)
}

test_that("in MCMC(), a fitted surrogate is refit along the chain during burn-in", {
  x = da_fitted_mcmc("da_fitted_mcmc_short", 2000, 500)
  # log lik is quadratic in theta: after burn-in the fit is close to it, so
  # a proposal that passes the screen is rarely rejected at the second stage
  passed = x$passed[x$passed >= 1]
  expect_gt(length(passed), 0)
  expect_lt(mean(passed == 1), 0.05)
})

test_that("MCMC with a surrogate fitted along the chain has the posterior", {
  skip_on_cran()
  x = da_fitted_mcmc("da_fitted_mcmc_long", 20000, 1000)
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  expect_equal(mean(x$theta), sum(y)/6, tolerance = 0.05)
  expect_equal(sd(x$theta), sqrt(1/6), tolerance = 0.05)
})

# (DA6) refresh = true: the screen's surrogates drawn again at the current
# point before each proposal (an exact Gibbs step on their random numbers)
test_that("refresh = true draws nothing more for a deterministic surrogate, and needs a screen", {
  plain = da_run("metropolis(norm_rw(theta, 2), screen = [wide])", "da_refresh_plain", 300)
  refreshed = da_run("metropolis(norm_rw(theta, 2), screen = [wide], refresh = true)", "da_refresh_same", 300)
  expect_identical(refreshed$theta, plain$theta)
  expect_error(da_run("metropolis(norm_rw(theta, 2), refresh = true)", "da_refresh_refused", 5), "screen")
})

test_that("MCMC with an ABC surrogate refreshed by default has the posterior", {
  # an exact target (the normal likelihood) screened by an ABC estimate of it,
  # which is 0 when no simulated point is within the tolerance. Without
  # refresh, a chain started where the surrogate is positive never reaches the
  # states where it is 0, so it targets the posterior reweighted by
  # P(surrogate > 0 | theta) (sd 0.373 against 0.408 here); refresh draws the
  # surrogate again at the current point and makes it exact
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "da_refresh_long"), recursive = TRUE), add = TRUE)
  # (refresh left at its default in MCMC(): TRUE for an estimated surrogate)
  l = da_lines(c("algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 1), screen = [abc])",
                 "  termination = iterations(50000)", "}"),
               "  surrogate abc = sbi(euclidean_uniform_abc(number_of_points = 5, tolerance_variable = e1, tolerance = 0.5), simulate = cpp::sim, data = y, summaries = cpp::mean_of)")
  l = append(l, c("Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
                  "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", x); }",
                  "Data mean_of(const Data &data) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }"),
             after = which(l == "cpp {"))
  writeLines(l, f)
  unlink("da_refresh_long", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "da_refresh_long", seed = 1, initial_values = list(list(theta = 0)))
  o = ilike::load_mcmc_output("da_refresh_long")
  theta = o$Value[o$ParameterName == "theta"]
  y = c(0.8, -0.4, 1.5, 0.3, 1.1)
  expect_equal(mean(theta), sum(y)/6, tolerance = 0.05)
  expect_equal(sd(theta), sqrt(1/6), tolerance = 0.05)
})

test_that("in MCMC(), refresh = false with an estimated surrogate warns", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "da_refresh_off"), recursive = TRUE), add = TRUE)
  l = da_lines(c("algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 1), screen = [abc], refresh = false)",
                 "  termination = iterations(50)", "}"),
               "  surrogate abc = sbi(euclidean_uniform_abc(number_of_points = 5, tolerance_variable = e1, tolerance = 0.5), simulate = cpp::sim, data = y, summaries = cpp::mean_of)")
  l = append(l, c("Data sim(RandomNumberGenerator &rng, const Parameters &parameters)",
                  "{ arma::colvec x(5); for (arma::uword i = 0; i < 5; ++i) x[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", x); }",
                  "Data mean_of(const Data &data) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }"),
             after = which(l == "cpp {"))
  writeLines(l, f)
  unlink("da_refresh_off", recursive = TRUE)
  expect_warning(ilike::MCMC(ilike::compile(f), results_name = "da_refresh_off", seed = 1, initial_values = list(list(theta = 0.5))),
                 "refresh")
})

# (DA4) continuation = optimal(…, adapt = steps): in SMC, the continuation
# probabilities chosen again before each step's moves from every evaluation
# so far (fixed within a step: exact, as smc_adapt)
da_mf_smc = function(name, particles)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(da_mf_lines("optimal(pilot = 200, cost = [1, 20], adapt = steps)"),
               "algorithm smc {", "  move m = metropolis(norm_rw(theta, 1))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])", "}"), f)
  unlink(name, recursive = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = particles, results_name = name, seed = 1))
  o = ilike::load_smc_output(name)
  last = o[(o$Target == max(o$Target)) & (o$ParameterName == "theta"), ]
  last = last[last$Iteration == max(last$Iteration), ]
  sgn = if ("Sign" %in% names(last)) last$Sign else rep(1, nrow(last))
  w = sgn * exp(last$LogWeight - max(last$LogWeight))
  list(z = as.numeric(z), mean = sum(w * last$Value) / sum(w))
}

test_that("optimal(…, adapt = steps) runs in SMC", {
  x = da_mf_smc("da_mf_steps_short", 300)
  expect_true(is.finite(x$mean))
})

test_that("SMC with multifidelity continuation adapted between steps has the ABC posterior", {
  skip_on_cran()
  x = da_mf_smc("da_mf_steps_long", 5000)
  ybar = mean(c(1.3, 0.2, 0.9, 1.7, 0.4))
  lik = function(t) pnorm((ybar + 0.3 - t) / sqrt(0.2)) - pnorm((ybar - 0.3 - t) / sqrt(0.2))
  g = function(t) dnorm(t, 0, 3) * lik(t)
  m = integrate(function(t) t * g(t), -Inf, Inf)$value / integrate(g, -Inf, Inf)$value
  expect_equal(x$mean, m, tolerance = 0.1)
})

# (C5280) the tries of multiple_try(..., parallel = true) are evaluated on worker
# threads, where R may not be called: the note of optimal(...) is not given there
# (it may be, once, if the last point of the pilot is evaluated on the main thread)
test_that("optimal(…) gives its note as a message, and never from a worker thread", {
  run = function(parallel)
  {
    f = tempfile(fileext = ".ilike")
    results = tempfile("da_mf_tries")
    on.exit(unlink(c(f, results), recursive = TRUE), add = TRUE)
    writeLines(c(da_mf_lines("optimal(pilot = 100, cost = [1, 20])"), "algorithm mcmc {",
                 paste0("  move m = multiple_try(norm_rw(theta, 1), tries = 8", if (parallel) ", parallel = true", ")"),
                 "  termination = iterations(100)", "}"), f)
    recipe = suppressMessages(ilike::compile(f))
    notes = character(0)
    printed = utils::capture.output(withCallingHandlers(
      ilike::MCMC(recipe, seed = 1, results_name = basename(results), results_path = dirname(results), initial_values = list(list(theta = 1))),
      message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") }))
    c(notes = sum(grepl("^multifidelity:", notes)), printed = sum(grepl("multifidelity:", printed)))
  }
  expect_equal(run(FALSE), c(notes = 1, printed = 0))
  several = run(TRUE)
  expect_lte(several[["notes"]], 1)
  expect_equal(several[["printed"]], 0)
})

# (DA4) multifidelity with common_seeds = true (the high level's simulation
# from the low one's seeds) and with levels other than sbi(…)
da_mf_custom = function(name, low, high, extra = "", points = 3000)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  l = da_mf_lines("[0.3, 0.1]")
  i = grep("^  factor mf = multifidelity\\(", l)
  l = c(l[seq_len(i - 1)], "  factor mf = multifidelity(", paste0("    low = ", low, ","), paste0("    high = ", high, ","),
        paste0("    continuation = [0.3, 0.1]", extra, ")"), l[(i + 4):length(l)])
  l = append(l, "double lik_cheap(const Parameters &parameters, const Data &data) { return dnorm(1.0, parameters[\"theta\"][0], 1.0); }",
             after = which(l == "cpp {"))
  writeLines(l, f)
  unlink(name, recursive = TRUE)
  suppressMessages(ilike::IS(ilike::compile(f), number_of_importance_points = points, results_name = name, seed = 1))
  o = ilike::load_smc_output(name)
  o[o$ParameterName == "theta", ]
}

test_that("multifidelity(…, common_seeds = true) continues the low simulation, and levels may be functions", {
  same = "sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e1, tolerance = 0.3), simulate = cpp::sim, data = y, summaries = cpp::mean_of)"
  same2 = sub("e1", "e2", same)
  # the same simulation at both levels: with common seeds the high value is
  # the low one whenever it is drawn, so the estimate is never negative
  coupled = da_mf_custom("da_mf_coupled", same, same2, ", common_seeds = true")
  expect_true(all(coupled$Sign >= 0))
  independent = da_mf_custom("da_mf_independent", same, same2)
  expect_true(any(independent$Sign < 0))
  # a level that is a function
  fn = da_mf_custom("da_mf_function", "density(log = cpp::lik_cheap)", same2)
  expect_true(all(is.finite(fn$Value)))
})

# (C3410) the pilot of pass(eps, A) is made from the particles that are moved (after resampling), so that A of them
# are expected to pass; before, from the particles before resampling, whatever their weights
test_that("pass(eps, A): A of the particles that are moved are expected to pass the first stage", {
  skip_on_cran()
  # theta ~ N(0, 1); the cheap simulation x ~ N(theta, 0.6^2), accepted within eps of 0.9
  f = tempfile(fileext = ".ilike")
  d = tempfile(); dir.create(d)
  on.exit(unlink(c(f, d), recursive = TRUE), add = TRUE)
  passing = function(x, epsilon)
  {
    grid = seq(-8, 8, length.out = 641)
    near = function(t) pnorm(0.9 + epsilon, t, 0.6) - pnorm(0.9 - epsilon, t, 0.6)
    sum(vapply(split(x, cut(x, 400)), function(b) if (length(b) == 0) 0 else { m = mean(b); length(b)*sum(dnorm(grid, m)*near(grid)*(1 - near(m) + near(m)*pmin(1, exp(0.5*(m^2 - grid^2)))))*0.025 }, 1))
  }
  for (reuse in c("", ", reuse = true"))
  {
    writeLines(c("data { y = [0.8, 1.6, 0.3] }", "cpp {", "double l(const Parameters &p, const Data &d) { return -0.5*arma::accu(arma::square(d[\"y\"] - p[\"theta\"][0])); }",
                 "Data sim(RandomNumberGenerator &rng, const Parameters &p) { arma::colvec x(1); x[0] = rnorm(rng, p[\"theta\"][0], 0.6); return Data(\"y\", x); }",
                 "Data mean_of(const Data &d) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(d[\"y\"])); return Data(\"y\", s); }", "}", "model {", "  theta ~ norm(0, 1)", "  factor lik = cpp::l",
                 "  surrogate s = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e1, tolerance = 1), simulate = cpp::sim, data = y, summaries = cpp::mean_of)", "}",
                 "algorithm a {", paste0("  move m = metropolis(norm_rw(theta, 1), screen = [s], smc_adapt = pass(e1, 5000", reuse, "))"), "  sequence = annealing(p, [0, 0.4, 1])", "}"), f)
    name = paste0("r", nchar(reuse))
    z = suppressMessages(ilike::SMC(f, number_of_particles = 20000, seed = 3, results_name = name, results_path = d, smc_iterations_to_store = 10))
    o = ilike::load_smc_output(file.path(d, name), wide = TRUE)
    epsilon = as.numeric(sub(".*e1=([^;]*);.*", "\\1", o$TargetParameters[o$Target == 2][1]))
    before = o$theta_1[o$Target == 1]
    x = before[o$AncestorIndex[o$Target == 2]]
    # (copies of a particle share its simulation: more variable than 5000 independent trials)
    expect_lt(abs(passing(x, epsilon) - 5000), 6*sqrt(5000))
    expect_gt(abs(passing(before, epsilon) - 5000), 600)
    # the target after the moves: N(0.4*2.7/2.2, 1/2.2)
    after = o$theta_1[o$Target == 2]
    expect_lt(abs(mean(after) - 1.08/2.2), if (nzchar(reuse)) 0.05 else 0.03)
    expect_equal(as.numeric(z), -0.5*log(4) - 0.5*sum(c(0.8, 1.6, 0.3)^2) + 0.5*2.7^2/4, tolerance = 0.03)
  }
})

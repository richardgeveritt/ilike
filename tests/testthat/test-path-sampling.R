# Path sampling for the log evidence (dev/algorithms/path-sampling.md; Gelman & Meng 1998; Rischard, Jacob &
# Pillai 2018): path_sampling(method = "unbiased" | "mcmc" | "smc"). The model: mu ~ N(0, 3^2), y_i ~ N(mu, 1)
# and z_i ~ N(mu, 1), whose evidences are exact (y given mu's prior is N(0, I + 9 11')).

ps_y = c(1.3, 0.2, 0.9, 1.7, 0.4)
ps_z = c(-0.5, 0.3, 0.1)
ps_log_z = function(d) { S = diag(length(d)) + 9*matrix(1, length(d), length(d))
                         -0.5*(length(d)*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(d*solve(S, d))) }
ps_recipe = local({
  cached = NULL
  function()
  {
    if (is.null(cached))
    {
      f = tempfile(fileext = ".ilike")
      on.exit(unlink(f), add = TRUE)
      move = "  move m = metropolis(norm_rw(mu, 0.8))"
      writeLines(c(paste0("data { y = [", paste(ps_y, collapse = ", "), "]"), paste0("  z = [", paste(ps_z, collapse = ", "), "] }"),
                   "model {", "  mu ~ norm(0, 3)", "  for (i in 1:5) y[i] ~ norm(mu, 1)", "  for (i in 1:3) z[i] ~ norm(mu, 1)", "}",
                   # from the prior with z's likelihood to the posterior given both: the evidence of y given z
                   "algorithm u {", move, "  sequence = annealing(power, [0, 1], factors = [y])",
                   "  estimator = unbiased(burn_in = 5, length = 50, lag = 5)", "}",
                   # from p(mu) p(z | mu) to p(mu) p(y | mu): log Z_y - log Z_z
                   "algorithm swap {", move, "  sequence = annealing(power, [0, 1], factors = [y], from = [z])",
                   "  estimator = unbiased(burn_in = 5, length = 50, lag = 5)", "}",
                   "algorithm grid {", move, "  sequence = annealing(power, [0, 1], factors = [y])", "  termination = iterations(5000)", "}",
                   "algorithm grid_swap {", move, "  sequence = annealing(power, [0, 1], factors = [y], from = [z])",
                   "  termination = iterations(5000)", "}",
                   "algorithm smc {", move, "  sequence = annealing(power, (0:30/30)^5, factors = [y])", "  particles = 1000", "}",
                   "algorithm plain {", move, "  estimator = unbiased(burn_in = 5, length = 50, lag = 5)", "}"), f)
      cached <<- suppressMessages(ilike::compile(f))
    }
    cached
  }
})
# the evidence of y given z's likelihood in the target: log of the integral of p(mu) p(z | mu) p(y | mu) over that of p(mu) p(z | mu)
ps_exact_u = ps_log_z(c(ps_y, ps_z)) - ps_log_z(ps_z)
ps_exact_swap = ps_log_z(ps_y) - ps_log_z(ps_z)

test_that("path_sampling returns an estimate with each pair's power, and refuses what it cannot use", {
  e = ilike::path_sampling(ps_recipe(), algorithm = "u", pairs = 20, seed = 1)
  expect_identical(names(e), c("Estimate", "StandardError", "Lower", "Upper", "Pairs"))
  per_pair = attr(e, "per_pair")
  expect_identical(nrow(per_pair), 20L)
  expect_true(all((per_pair$Power >= 0) & (per_pair$Power <= 1)))
  expect_equal(e$Estimate, mean(per_pair$H/per_pair$Density))
  expect_equal(e$StandardError, sd(per_pair$H/per_pair$Density)/sqrt(20))
  # R's own random numbers are not changed
  set.seed(9); u = runif(1); set.seed(9)
  ilike::path_sampling(ps_recipe(), algorithm = "u", pairs = 4, seed = 2)
  expect_identical(runif(1), u)
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "plain", pairs = 4), "annealing")
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "u", method = "other"), "method")
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "u", pairs = 1), "pairs")
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "grid", method = "mcmc", grid = c(0.2, 1)), "grid")
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "u", results_name = "x"), "set by path_sampling")
})

test_that("path_sampling's three methods give the exact log evidence", {
  skip_on_cran()
  # unbiased: within its standard error, along the prior-to-posterior path and between two models (from = [...])
  for (case in list(list("u", ps_exact_u), list("swap", ps_exact_swap)))
  {
    e = ilike::path_sampling(ps_recipe(), algorithm = case[[1]], pairs = 2000, seed = 3)
    expect_lt(abs(e$Estimate - case[[2]]), 4*e$StandardError, label = case[[1]])
  }
  e = ilike::path_sampling(ps_recipe(), algorithm = "u", pairs = 2000, seed = 4, powers = "tuned")
  expect_lt(abs(e$Estimate - ps_exact_u), 4*e$StandardError)
  expect_identical(nrow(attr(e, "pilot")), 11L)
  # power posteriors on a grid: close (a discretisation and an MCMC error, no standard error)
  e = ilike::path_sampling(ps_recipe(), algorithm = "grid", method = "mcmc", seed = 3)
  expect_lt(abs(e$Estimate - ps_exact_u), 0.05)
  e = ilike::path_sampling(ps_recipe(), algorithm = "grid_swap", method = "mcmc", grid = seq(0, 1, by = 0.05), seed = 3)
  expect_lt(abs(e$Estimate - ps_exact_swap), 0.1)
  # SMC's path estimator
  e = suppressMessages(ilike::path_sampling(ps_recipe(), algorithm = "smc", method = "smc", seed = 3))
  expect_lt(abs(e$Estimate - ps_exact_u), 0.2)
})

test_that("bridge_sampling gives the log evidence from posterior draws and a fitted normal", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(ps_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 3)", "  for (i in 1:5) y[i] ~ norm(mu, 1)", "}",
               "algorithm mc {", "  move m = metropolis(norm_rw(mu, 0.8))", "  termination = iterations(2000)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  e = ilike::bridge_sampling(r, algorithm = "mc", seed = 1)
  expect_identical(names(e), c("Estimate", "StandardError", "Iterations", "Draws"))
  expect_identical(e$Draws, 900L)
  expect_lt(abs(e$Estimate - ps_log_z(ps_y)), 0.05)
  expect_equal(as.numeric(attr(e, "proposal")$mean), 0.88, tolerance = 0.1)
  # from given draws (load_mcmc_output's form), the same estimate as from the run
  folder = tempfile("bridge")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(r, algorithm = "mc", results_name = basename(folder), results_path = dirname(folder), seed = 1))
  o = ilike::load_mcmc_output(folder)
  given = ilike::bridge_sampling(r, algorithm = "mc", samples = o[o$Iteration > 200, ], seed = 1)
  expect_equal(given$Estimate, e$Estimate)
  # R's own random numbers are not changed; refusals
  set.seed(9); u = runif(1); set.seed(9)
  ilike::bridge_sampling(r, algorithm = "mc", samples = o[o$Iteration > 200, ], seed = 3)
  expect_identical(runif(1), u)
  expect_error(ilike::bridge_sampling(r, algorithm = "mc", samples = data.frame(x = 1)), "load_mcmc_output")
  expect_error(ilike::bridge_sampling(r, algorithm = "mc", samples = o[o$Iteration <= 10, ]), "at least 20")
})

test_that("bridge_sampling is accurate in several dimensions, within its standard error", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  y3 = c(0.8, -0.4, 1.5)
  writeLines(c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}",
               "algorithm mc {", "  move m = metropolis(mvnorm_rw(theta, [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))", "  termination = iterations(20000)", "}"), f)
  e = ilike::bridge_sampling(suppressMessages(ilike::compile(f)), algorithm = "mc", seed = 2)
  exact = sum(dnorm(y3, 0, sqrt(1.25), log = TRUE))
  expect_lt(abs(e$Estimate - exact), max(5*e$StandardError, 0.005))
})

test_that("bridge_sampling maps bounded parameters to the real line, with the Jacobian", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { k = 7 }", "model {", "  p ~ beta(2, 2)", "  s ~ gamma(2, 1)", "  q ~ dirichlet([1, 1, 1])", "  m ~ norm(0, 1)",
               "  k ~ binom(10, p)", "}", "algorithm mc {", "  move m = metropolis(norm_rw(p, 0.15))", "  termination = iterations(2000)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  supports = r$variable_supports
  expect_identical(supports$p$kind, "logit")
  expect_identical(supports$s$kind, "log")
  expect_identical(supports$q$kind, "simplex")
  expect_null(supports$m)
  # a simplex parameter is refused (from draws given as samples, so no run is needed)
  draws = data.frame(Chain = 1, Iteration = rep(1:30, each = 3), ParameterName = "q", Dimension = rep(1:3, 30),
                     Value = rep(c(0.2, 0.3, 0.5), 30))
  expect_error(ilike::bridge_sampling(r, algorithm = "mc", samples = draws), "simplex")
})

test_that("bridge_sampling with mapped bounded parameters gives the exact log evidence", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # a normal with an unknown precision (the evidence a multivariate t), and a beta-binomial
  y = c(1.3, 0.2, -0.9, 1.7, 0.4)
  exact_tau = 2*log(1) - lgamma(2) + lgamma(2 + 5/2) - (2 + 5/2)*log(1 + sum(y^2)/2) - 5/2*log(2*pi)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  tau ~ gamma(2, 1)",
               "  for (i in 1:5) y[i] ~ norm(0, 1/sqrt(tau))", "}",
               "algorithm mc {", "  move m = metropolis(norm_rw(tau, 0.4))", "  termination = iterations(20000)", "}"), f)
  e = ilike::bridge_sampling(suppressMessages(ilike::compile(f)), algorithm = "mc", seed = 1)
  expect_identical(unname(attr(e, "transforms")), "lower")
  expect_lt(abs(e$Estimate - exact_tau), max(5*e$StandardError, 0.01))
  exact_p = lchoose(10, 7) + lbeta(9, 5) - lbeta(2, 2)
  writeLines(c("data { k = 7 }", "model {", "  p ~ beta(2, 2)", "  k ~ binom(10, p)", "}",
               "algorithm mc {", "  move m = metropolis(norm_rw(p, 0.15))", "  termination = iterations(20000)", "}"), f)
  mapped = ilike::bridge_sampling(suppressMessages(ilike::compile(f)), algorithm = "mc", seed = 1)
  own = ilike::bridge_sampling(suppressMessages(ilike::compile(f)), algorithm = "mc", seed = 1, transform = FALSE)
  expect_lt(abs(mapped$Estimate - exact_p), max(5*mapped$StandardError, 0.005))
  expect_lt(abs(own$Estimate - exact_p), max(5*own$StandardError, 0.01))
  # the map makes the normal fit better: a smaller error
  expect_lt(mapped$StandardError, own$StandardError)
})

test_that("bridge_sampling along the annealing path sums its bridges, and refuses what it cannot use", {
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", grid = c(0, 0.25, 1), seed = 1)
  bridges = attr(e, "bridges")
  expect_identical(bridges$From, c(0, 0.25))
  expect_identical(bridges$To, c(0.25, 1))
  expect_equal(e$Estimate, sum(bridges$LogRatio))
  expect_true(is.finite(e$StandardError) && (e$StandardError > 0))
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "other"), "bridge")
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", sampler = "other"), "sampler")
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "plain", bridge = "path"), "annealing")
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", grid = c(0.2, 1)), "grid")
})

test_that("bridge_sampling along the annealing path gives the exact log evidence, from MCMC and from SMC", {
  skip_on_cran()
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", seed = 2)
  expect_lt(abs(e$Estimate - ps_exact_u), 0.05)
  # between two models: the log ratio of their evidences
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "grid_swap", bridge = "path", seed = 2)
  expect_lt(abs(e$Estimate - ps_exact_swap), 0.05)
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "smc", bridge = "path", sampler = "smc", seed = 2)
  expect_identical(attr(e, "sampler"), "smc")
  expect_lt(abs(e$Estimate - ps_exact_u), 0.2)
})

# (path-sampling.md PS-6) paths along a model parameter: the noise s of
# y_i ~ N(mu, s^2), the factors of y read s, along sequence = parameter(s, ...);
# log z(s) is exact (y given mu's prior is N(0, s^2 I + 9 11'))
ps_log_z_s = function(s) { S = s^2*diag(length(ps_y)) + 9
                           -0.5*(length(ps_y)*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(ps_y*solve(S, ps_y))) }
ps_parameter_recipe = local({
  cached = NULL
  function()
  {
    if (is.null(cached))
    {
      f = tempfile(fileext = ".ilike")
      on.exit(unlink(f), add = TRUE)
      move = "  move m = metropolis(norm_rw(mu, 0.8))"
      writeLines(c(paste0("data { y = [", paste(ps_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 3)",
                   "  for (i in 1:5) y[i] ~ norm(mu, s)", "}",
                   "algorithm g {", move, "  sequence = parameter(s, (20:4)/4, factors = [y])", "  termination = iterations(2000)", "}",
                   "algorithm smc {", move, "  sequence = parameter(s, (20:4)/4, factors = [y])", "  particles = 500", "}",
                   # (PS-10) unbiased MCMC, each pair holding its own s
                   "algorithm u {", move, "  sequence = parameter(s, (20:4)/4, factors = [y])",
                   "  estimator = unbiased(burn_in = 50, length = 200, lag = 50)", "}"), f)
      cached <<- suppressMessages(ilike::compile(f))
    }
    cached
  }
})

test_that("bridges and path sampling along a model parameter give a curve, and refuse what they cannot use", {
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", grid = c(5, 3, 1), seed = 1)
  curve = attr(e, "curve")
  expect_identical(curve$Value, c(5, 3, 1))
  expect_equal(curve$LogRatio[3], e$Estimate)
  expect_identical(curve$LogRatio[1], 0)
  p = ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "mcmc", grid = c(5, 3, 1), seed = 1)
  expect_identical(attr(p, "per_value")$Value, c(5, 3, 1))
  expect_equal(attr(p, "curve")$LogRatio[3], p$Estimate)
  # (on this coarse grid the two agree roughly; each is checked against the exact curve below)
  expect_lt(abs(p$Estimate - e$Estimate), 0.5)
  expect_error(ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", pairs = 4), "unbiased")
  expect_error(ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", grid = 5), "grid")
})

test_that("bridges and path sampling along a model parameter follow the exact marginal likelihood curve", {
  skip_on_cran()
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", seed = 2)
  curve = attr(e, "curve")
  exact = vapply(curve$Value, ps_log_z_s, numeric(1)) - ps_log_z_s(curve$Value[1])
  expect_lt(max(abs(curve$LogRatio - exact)), 0.06)
  expect_lt(abs(e$Estimate - exact[length(exact)]), max(4*e$StandardError, 0.03))
  p = ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "mcmc", grid = seq(5, 1, by = -0.1), seed = 2)
  expect_lt(abs(p$Estimate - (ps_log_z_s(1) - ps_log_z_s(5))), 0.05)
  # along one SMC run (its first stored generation is the sequence's second value)
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "smc", bridge = "path", sampler = "smc", seed = 2)
  first = attr(e, "curve")$Value[1]
  expect_lt(abs(e$Estimate - (ps_log_z_s(1) - ps_log_z_s(first))), 0.15)
  p = ilike::path_sampling(ps_parameter_recipe(), algorithm = "smc", method = "smc", seed = 2)
  expect_lt(abs(p$Estimate - (ps_log_z_s(1) - ps_log_z_s(first))), 0.2)
})

# (path-sampling.md PS-7) a prior that reads the path parameter: mu ~ N(0, s^2),
# y_i ~ N(mu, 1), along sequence = parameter(s, ...); log p(y | s) is exact (y
# is N(0, I + s^2 11')). The prior is drawn given the sequence's value of s,
# changes along the sequence (it stays in the SMC weights), and is added to
# the sequence's factors.
ps_log_z_prior = function(s) { S = diag(length(ps_y)) + s^2
                               -0.5*(length(ps_y)*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(ps_y*solve(S, ps_y))) }
ps_prior_lines = function(iterations = 2000, particles = 1000)
  c(paste0("data { y = [", paste(ps_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, s)", "  for (i in 1:5) y[i] ~ norm(mu, 1)", "}",
    "algorithm smc {", "  move m = metropolis(norm_rw(mu, 0.8))", "  sequence = parameter(s, (20:1)/4, factors = [y])",
    paste0("  particles = ", particles), "}",
    "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.8))", "  sequence = parameter(s, (20:1)/4)",
    paste0("  termination = iterations(", iterations, ")"), "}")
ps_prior_recipe = local({
  cached = list()
  function(iterations = 2000, particles = 1000)
  {
    key = paste(iterations, particles)
    if (is.null(cached[[key]]))
    {
      f = tempfile(fileext = ".ilike")
      on.exit(unlink(f), add = TRUE)
      writeLines(ps_prior_lines(iterations, particles), f)
      cached[[key]] <<- suppressMessages(ilike::compile(f))
    }
    cached[[key]]
  }
})
ps_smc_curve = function(recipe, seed)
{
  folder = tempfile("ps_prior_")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "smc", results_name = basename(folder), results_path = dirname(folder), seed = seed))
  o = ilike::load_smc_output(folder, ggsmc = FALSE, as.mcmc = FALSE)
  data.frame(s = as.numeric(sub("s=([^;]*);", "\\1", tapply(o$TargetParameters, o$Target, function(x) x[1]))),
             log_z = as.numeric(tapply(o$NormalisingConstant, o$Target, function(x) x[1])))
}

test_that("a prior may read the path parameter: drawn given it, in the sequence's factors and weights", {
  r = ps_prior_recipe(particles = 300)
  # the prior's factor (1) added to the sequence's factors = [y] (2)
  sequences = ilike:::get_smc_sequences(ilike:::prepare_recipe(r, "smc", list())$recipe, list())
  expect_setequal(as.numeric(sequences$sequences[[1]]$arguments$factors), c(1, 2))
  # the evidence along s, from SMC's own estimate (the prior changes along the
  # sequence): its shape from the first value on, and loosely its level (the
  # first weights, from the prior at s = 4.75 to a much narrower posterior,
  # have few effective particles)
  curve = ps_smc_curve(r, 1)
  exact = vapply(curve$s, ps_log_z_prior, numeric(1))
  first = which.max(curve$s)
  expect_lt(max(abs((curve$log_z - curve$log_z[first]) - (exact - exact[first]))), 0.3)
  expect_lt(abs(curve$log_z[first] - exact[first]), 0.6)
  # the prior is drawn given s: without it, refused; with it fixed, the prior at that s
  prior_only = r
  prior_only$algorithms = list()
  expect_error(suppressMessages(ilike::IS(prior_only, number_of_importance_points = 10)), "the prior reads s")
  # an algorithm without the sequence has no value for s
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(ps_prior_lines(), "algorithm plain {", "  move m = metropolis(norm_rw(mu, 0.8))", "  termination = iterations(100)", "}"), f)
  expect_error(suppressMessages(ilike::compile(f)), "the prior reads s")
})

test_that("with a prior that reads the path parameter, SMC, bridges and path sampling give the exact curve", {
  skip_on_cran()
  curve = ps_smc_curve(ps_prior_recipe(), 2)
  exact = vapply(curve$s, ps_log_z_prior, numeric(1))
  first = which.max(curve$s)
  expect_lt(max(abs((curve$log_z - curve$log_z[first]) - (exact - exact[first]))), 0.1)
  expect_lt(abs(curve$log_z[first] - exact[first]), 0.3)
  e = ilike::bridge_sampling(ps_prior_recipe(), algorithm = "smc", bridge = "path", sampler = "smc", seed = 2)
  first = attr(e, "curve")$Value[1]
  expect_lt(abs(e$Estimate - (ps_log_z_prior(0.25) - ps_log_z_prior(first))), 0.1)
  e = ilike::bridge_sampling(ps_prior_recipe(iterations = 20000), algorithm = "g", bridge = "path", seed = 2)
  expect_lt(abs(e$Estimate - (ps_log_z_prior(0.25) - ps_log_z_prior(5))), 0.05)
  p = ilike::path_sampling(ps_prior_recipe(), algorithm = "g", method = "mcmc", grid = seq(5, 0.25, by = -0.05), seed = 2)
  expect_lt(abs(p$Estimate - (ps_log_z_prior(0.25) - ps_log_z_prior(5))), 0.05)
})

# (path-sampling.md PS-8) a sequence's factors = [...] that leaves out a factor
# reading its variable gives the wrong targets: compile() warns (it did not
# refuse such a file before, so it still compiles)
test_that("compile warns when factors = [...] of a parameter sequence leaves out a factor that reads its variable", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  write = function(factors)
    writeLines(c("data { y = [1.3, 0.2, 0.9]", "  z = [0.4, 1.1] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:3) y[i] ~ norm(mu, s)",
                 "  for (i in 1:2) z[i] ~ norm(mu, s)", "}", "algorithm smc {", "  move m = metropolis(norm_rw(mu, 0.8))",
                 paste0("  sequence = parameter(s, (20:4)/4", factors, ")"), "  particles = 200", "}"), f)
  write(", factors = [y]")
  expect_warning(suppressMessages(ilike::compile(f)), "factor z reads s but is not in")
  write(", factors = [y, z]")
  expect_no_warning(suppressMessages(ilike::compile(f)))
  write("")
  expect_no_warning(suppressMessages(ilike::compile(f)))
})

# (path-sampling.md PS-9) grid = "tuned" (points of equal thermodynamic length,
# from a pilot run) and path sampling's estimate from the bridges' own draws
test_that("bridges along the path: tuned points from a pilot, and path sampling from the same draws", {
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", grid = "tuned", pilot = 0.05, seed = 1)
  grid = attr(e, "grid")
  expect_identical(length(grid), 21L)
  expect_identical(c(grid[1], grid[21]), c(0, 1))
  expect_false(is.unsorted(grid, strictly = TRUE))
  expect_true(is.data.frame(attr(e, "pilot")))
  expect_true(is.finite(attr(e, "path_sampling")$Estimate))
  expect_identical(attr(e, "per_point")$Value, grid)
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "smc", bridge = "path", sampler = "smc", grid = "tuned"), "sampler")
  expect_error(ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", grid = "tuned", pilot = 2), "pilot")
})

test_that("bridges on tuned points, and path sampling from the bridges' draws, give the exact log evidence", {
  skip_on_cran()
  e = ilike::bridge_sampling(ps_recipe(), algorithm = "grid", bridge = "path", grid = "tuned", seed = 3)
  expect_lt(abs(e$Estimate - ps_exact_u), 0.06)
  expect_lt(abs(attr(e, "path_sampling")$Estimate - ps_exact_u), 0.05)
  # along a parameter: the gradient in s at the draws
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", seed = 3)
  expect_lt(abs(attr(e, "path_sampling")$Estimate - (ps_log_z_s(1) - ps_log_z_s(5))), 0.08)
})

# (path-sampling.md PS-10) the unbiased method along a model parameter: each
# pair holds its own s, from a density on the interval of the sequence's values
test_that("path_sampling's unbiased method along a parameter gives each pair's value and estimate, and refuses what it cannot use", {
  e = ilike::path_sampling(ps_parameter_recipe(), algorithm = "u", pairs = 10, seed = 1)
  per_pair = attr(e, "per_pair")
  expect_identical(nrow(per_pair), 10L)
  expect_true(all(per_pair$Value >= 1 & per_pair$Value <= 5))
  expect_equal(per_pair$Density, rep(1/4, 10))
  # the estimate is the average over pairs of H/q, with the sign of the path (s from 5 to 1)
  expect_equal(e$Estimate, mean(-per_pair$H/per_pair$Density))
  # unbiased_MCMC with such a section: s in initial_values, the same for both chains of a pair
  start = list(mu = 0.5, s = 2)
  expect_error(suppressMessages(ilike::unbiased_MCMC(ps_parameter_recipe(), algorithm = "u", pairs = 1, initial_values = list(list(mu = 0.5)))),
               "give s in initial_values")
  expect_error(suppressMessages(ilike::unbiased_MCMC(ps_parameter_recipe(), algorithm = "u", pairs = 1,
                                                     initial_values = list(start, list(mu = 0.5, s = 3)))), "different values of s")
})

test_that("path_sampling's unbiased method along a parameter is unbiased for the exact log marginal likelihood difference", {
  skip_on_cran()
  e = ilike::path_sampling(ps_parameter_recipe(), algorithm = "u", pairs = 1000, seed = 2, powers = "tuned")
  expect_lt(abs(e$Estimate - (ps_log_z_s(1) - ps_log_z_s(5))), 4*e$StandardError)
  expect_lt(e$StandardError, 0.05)
})

# (path-sampling.md PS-11) a prior of a variable integrated out that reads s:
# exact in closed form (conjugate); refused with importance sampling or SMC
# (their draws would not follow s); and the factors that read s must be exact
# for the bridges and path sampling along a parameter
ps_integrated_file = function(prior_sd, likelihood_sd, how, f)
  writeLines(c("data { y = [[1.05, 1.82, 2.22], [2.22, 2.84, 1.28]] }", "model {", "  mu ~ norm(0, 3)",
               paste0("  for (i in 1:2) u[i] ~ norm(mu, ", prior_sd, ")"),
               paste0("  for (i in 1:2) for (j in 1:3) y[i, j] ~ norm(u[i], ", likelihood_sd, ")"), paste0("  integrate u with ", how), "}",
               "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.5))", "  sequence = parameter(s, (20:2)/4)", "  termination = iterations(300)", "}"), f)

test_that("an integrated variable's prior may read s in closed form; estimated factors are refused along a parameter path", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  y = c(1.05, 1.82, 2.22, 2.22, 2.84, 1.28)
  B = outer(rep(1:2, each = 3), rep(1:2, each = 3), "==")*1
  ps_integrated_file("s", "1", "conjugate", f)
  r = suppressMessages(ilike::compile(f))
  S = diag(6) + 4*B
  expect_equal(as.numeric(ilike::evaluate_log(r, parameters = list(mu = 0.5, s = 2), algorithm = "g")),
               dnorm(0.5, 0, 3, log = TRUE) - 0.5*(6*log(2*pi) + as.numeric(determinant(S)$modulus) + sum((y - 0.5)*solve(S, y - 0.5))))
  expect_true(is.finite(ilike::bridge_sampling(r, algorithm = "g", bridge = "path", grid = c(5, 3, 1), seed = 1)$Estimate))
  ps_integrated_file("s", "1", "is(points = 16)", f)
  expect_error(suppressMessages(ilike::compile(f)), "integrated out by importance sampling or SMC")
  ps_integrated_file("1", "s", "is(points = 16)", f)
  r = suppressMessages(ilike::compile(f))
  expect_error(ilike::bridge_sampling(r, algorithm = "g", bridge = "path", grid = c(5, 3, 1)), "must be exact")
  expect_error(ilike::path_sampling(r, algorithm = "g", method = "mcmc", grid = c(5, 3, 1)), "must be exact")
})

# (path-sampling.md PS-12) simulated tempering: one chain over (theta, the
# point of the path), the section's moves on theta and a random walk between
# neighbouring points, a pseudo-prior from a pilot's bridges, and the
# Rao-Blackwellised estimate (bridges from the same draws as a second)
test_that("path_sampling with method = \"tempering\" runs one chain over the path, along an annealing path and a parameter", {
  e = ilike::path_sampling(ps_recipe(), algorithm = "grid", method = "tempering", grid = (0:6/6)^3, pilot = 0.05, seed = 1)
  expect_true(is.finite(e$Estimate) && is.finite(e$StandardError))
  visits = attr(e, "visits")
  expect_identical(visits$Value, (0:6/6)^3)
  expect_true(all(visits$Visits > 0))
  expect_identical(attr(e, "curve")$LogRatio[1], 0)
  e = ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "tempering", grid = c(5, 3, 2, 1), pilot = 0.05, seed = 1)
  expect_true(is.finite(e$Estimate))
  expect_error(ilike::path_sampling(ps_recipe(), algorithm = "grid", method = "tempering", grid = c(0.1, 1)), "from 0 to 1")
})

test_that("simulated tempering gives the exact log evidence, along an annealing path and a parameter", {
  skip_on_cran()
  e = ilike::path_sampling(ps_recipe(), algorithm = "grid", method = "tempering", seed = 2)
  expect_lt(abs(e$Estimate - ps_exact_u), max(4*e$StandardError, 0.1))
  e = ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "tempering", seed = 2)
  expect_lt(abs(e$Estimate - (ps_log_z_s(1) - ps_log_z_s(5))), max(4*e$StandardError, 0.1))
})

# (path-sampling.md PS-13 to PS-16) bridges on the tempering chain; the cdf of a
# parameter path (Gelman and Meng (16)-(17)); the run-time check of a
# parameter sequence's factors; the pseudo-prior refined in rounds
test_that("bridges on the tempering chain, the cdf along a parameter, rounds, and the factors check", {
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", sampler = "tempering", grid = c(5, 3, 2, 1),
                             pilot = 0.05, seed = 1)
  expect_identical(attr(e, "sampler"), "tempering")
  expect_true(is.finite(e$Estimate) && is.finite(attr(e, "rao_blackwellised")$Estimate))
  cdf = attr(e, "cdf")
  expect_identical(cdf$Value, c(1, 2, 3, 5))
  expect_identical(cdf$Probability[c(1, 4)], c(0, 1))
  expect_false(is.unsorted(cdf$Probability))
  p = ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "tempering", grid = c(5, 3, 2, 1), pilot = 0.05,
                           rounds = 2, seed = 1)
  expect_identical(attr(p, "rounds"), 2)
  expect_error(ilike::path_sampling(ps_parameter_recipe(), algorithm = "g", method = "tempering", rounds = 0), "rounds")
  # a factor written in C++ that reads s but is left out of factors: compile cannot see it, SMC_with_MCMC warns
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "ps_check"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [1.3, 0.2, 0.9] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:3) y[i] ~ norm(mu, s)", "  factor zf = cpp::zlik", "}",
               "cpp {", "double zlik(const Parameters &p, const Data &d) { return dnorm(0.4, p[\"mu\"][0], p[\"s\"][0]); }", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(mu, 0.8))", "  sequence = parameter(s, (20:4)/4, factors = [y])", "  particles = 50", "}"), f)
  r = suppressMessages(ilike::compile(f))
  unlink("ps_check", recursive = TRUE)
  expect_warning(suppressMessages(ilike::SMC_with_MCMC(r, results_name = "ps_check", seed = 1)), "factor zf changes with s")
})

test_that("the cdf along a parameter matches the exact posterior cdf under a flat prior", {
  skip_on_cran()
  e = ilike::bridge_sampling(ps_parameter_recipe(), algorithm = "g", bridge = "path", seed = 3)
  cdf = attr(e, "cdf")
  fine = seq(1, 5, length.out = 4001)
  density = exp(vapply(fine, ps_log_z_s, numeric(1)) - ps_log_z_s(1))
  exact = cumsum(density)/sum(density)
  expect_lt(max(abs(cdf$Probability - stats::approx(fine, exact, cdf$Value)$y)), 0.02)
})

# (C3610) a normalising constant that is not known, or is estimated: the evidence was wrong, with a small standard error
test_that("bridge_sampling refuses an unknown or an estimated normalising constant, except where it cancels", {
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  model = function(normaliser, factors = NULL)
    writeLines(c("data { x = [1, 1, 0, 1]; y = [0.4]; nb = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]; nn = [3, 3, 3, 3] }", "model {", "  beta ~ unif(0, 1)",
                 paste0("  x ~ ising(beta, nb, nn", normaliser, ")"), "  y ~ norm(beta, 1)", "}", "algorithm g {", "  move m = exchange(norm_rw(beta, 0.5))",
                 if (!is.null(factors)) paste0("  sequence = annealing(p, [0, 0.5, 1], factors = [", factors, "])"), "  termination = iterations(1500)", "}"), "m.ilike")
  sav = ", normaliser = sav(at = 0.3)"
  run = function(...) suppressWarnings(suppressMessages(ilike::bridge_sampling("m.ilike", ..., initial_values = if (list(...)$bridge == "path") list(list(beta = 0.5)) else NULL)))
  model("")
  expect_error(run(bridge = "normal"), "is not known", fixed = TRUE)
  expect_error(suppressMessages(ilike::write_algorithm(bridge_sampling("m.ilike"))), "is not known", fixed = TRUE)
  model(sav)
  expect_error(run(bridge = "normal"), "is estimated", fixed = TRUE)
  model("", "x, x_potential")
  expect_error(run(bridge = "path"), "is not known", fixed = TRUE)
  model(sav, "x, x_potential")
  expect_error(run(bridge = "path"), "is estimated", fixed = TRUE)
  # (the same kind of distribution written as a block)
  for (normaliser in c("", ", normaliser = sav(at = 0.3)"))
  {
    writeLines(c("data { x = [1, 1, 0, 1] }", "model {", "  beta ~ unif(0, 1)", paste0("  x ~ unnormalised(simulate = sweeps(10)", normaliser, ") {"), "    for (i in 1:4) x[i] ~ bern(0.5)",
                 "    for (i in 1:3) log += beta * (2 * x[i] - 1) * (2 * x[i + 1] - 1)", "  }", "}", "algorithm g {", "  move m = exchange(norm_rw(beta, 0.5))", "  termination = iterations(50)", "}"), "m.ilike")
    expect_error(run(bridge = "normal"), if (nzchar(normaliser)) "is estimated" else "is not known", fixed = TRUE)
  }
  # a path that changes only y's factor: log p(y | x), with p(beta | x) proportional to 1 / Z(beta) (x's statistic is 0)
  b = seq(0.0005, 0.9995, by = 0.001)
  s = 2 * as.matrix(expand.grid(rep(list(0:1), 4))) - 1
  Z = colMeans(exp(outer((rowSums(s)^2 - 4) / 2, b)))
  exact = log(sum(dnorm(0.4, b, 1) / Z) / sum(1 / Z))
  model("", "y")
  expect_equal(run(bridge = "path")$Estimate, exact, tolerance = 0.01)
})

# (C3620) likelihoods that are estimates: -9.0 against -7.1, with a standard error of 0.02, in one example
test_that("bridge_sampling refuses likelihoods that are estimates, and takes exact ones", {
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  shipped = function(name) system.file("extdata", paste0(name, ".ilike"), package = "ilike")
  for (name in c("lang_algorithmic_pf", "lang_algorithmic_enkf", "lang_sbi_sl", "test_sbi_gaussian_abc", "lang_energy_score", "lang_abc_smc"))
    expect_error(suppressWarnings(suppressMessages(ilike::bridge_sampling(shipped(name), algorithm = if (name %in% c("lang_abc_smc", "lang_energy_score")) "mcmc" else NULL))), "is an estimate, whose value changes", fixed = TRUE, label = name)
  model = function(method) writeLines(c("data { y = [0.3, 1.4, -0.6, 2.0] }", "model {", "  mu ~ norm(0, 2)", "  for (i in 1:4) u[i] ~ norm(mu, 1)", "  for (i in 1:4) y[i] ~ norm(u[i], 0.5)",
                                        paste0("  integrate u with ", method), "}", "algorithm g {", "  move m = metropolis(norm_rw(mu, 1))", "  termination = iterations(3000)", "}"), "m.ilike")
  for (method in c("is(points = 10)", "is(points = 10, by = element)", "smc(particles = 10, kernel = norm_rw(u, 0.5), sequence = annealing(p, [0, 1]))"))
  {
    model(method)
    expect_error(suppressMessages(ilike::bridge_sampling("m.ilike")), "is an estimate, whose value changes", fixed = TRUE, label = method)
  }
  expect_error(suppressMessages(ilike::write_algorithm(bridge_sampling("m.ilike"))), "is an estimate", fixed = TRUE)
  # (here the Laplace approximation is exact)
  model("laplace()")
  y = c(0.3, 1.4, -0.6, 2)
  V = diag(1.25, 4) + 4
  exact = -2 * log(2 * pi) - 0.5 * as.numeric(determinant(V)$modulus) - 0.5 * sum(y * solve(V, y))
  expect_equal(suppressMessages(ilike::bridge_sampling("m.ilike"))$Estimate, exact, tolerance = 0.005)
})

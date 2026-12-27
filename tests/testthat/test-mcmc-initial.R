# MCMC without initial values (dev/plan.md 3.3): each chain starts at an
# independent draw from the recipe's is_proposal, or from the prior if it has
# none. test_gaussian_posterior.ilike: prior N(1, 1), posterior N(1, 1/2).

initial_run <- function(extra_lines, number_of_chains, iterations, sd, seed = 1)
{
  algorithm = tempfile(fileext = ".ilike")
  writeLines(c(sprintf("/***m_proposal,ilike::norm_rw(theta,%s)***/", sd), "",
               sprintf("/***mcmc_termination,ilike::iterations(%d)***/", iterations), "",
               extra_lines), algorithm)
  recipe = suppressMessages(compile_old(c(system.file("extdata", "test_gaussian_posterior.ilike", package = "ilike"),
                                             algorithm)))
  results = basename(tempfile("initial"))
  on.exit(unlink(results, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(recipe, results_name = results, seed = seed, number_of_chains = number_of_chains))
  ilike::load_mcmc_output(results)
}

test_that("without initial values, chains start at independent draws from the prior or the is_proposal", {
  skip_on_cran()
  # a random walk with a huge step almost never accepts: after one iteration
  # the chains are (almost all) still at their starting points
  o = initial_run("", 500, 1, 1000)
  x = o$Value[o$Iteration == 1]
  expect_equal(length(unique(x)), 500)
  expect_equal(mean(x), 1, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.15)

  o = initial_run("/***is_proposal,ilike::norm(theta,10,0.1)***/", 500, 1, 1000)
  x = o$Value[o$Iteration == 1]
  near = x[abs(x - 10) < 1]
  expect_gt(length(near), 490)
  expect_equal(mean(near), 10, tolerance = 0.01)
  expect_equal(sd(near), 0.1, tolerance = 0.15)
})

test_that("chains started from the prior sample the posterior", {
  skip_on_cran()
  o = initial_run("", 4, 5000, 1, seed = 2)
  expect_equal(sort(unique(o$Chain)), 1:4)
  v = o$Value[o$Iteration > 1000]
  expect_equal(mean(v), 1, tolerance = 0.1)
  expect_equal(var(v), 0.5, tolerance = 0.1)
})

# (C364) A chain started at a point of zero target (outside the prior's
# support, or with an estimate of zero) accepts any proposal of positive
# target, as exact Metropolis-Hastings does (the ratio is +inf); it used to
# reject every proposal there and stay at its start. Metropolis and
# Metropolis-Hastings here; early rejection in test-early-rejection.R.
test_that("chains started at a point of zero target move to positive target", {
  f = tempfile(fileext = ".ilike")
  results = basename(tempfile("zero_start"))
  on.exit(unlink(c(f, results), recursive = TRUE), add = TRUE)
  for (move in c("metropolis", "metropolis_hastings"))
  {
    writeLines(c("data { y = 0.3 }", "model {", "  theta ~ unif(0, 1)", "  y ~ norm(theta, 1)", "}",
                 "algorithm mcmc {", paste0("  move m = ", move, "(norm_rw(theta, 0.5))"), "  termination = iterations(300)", "}"), f)
    ilike::MCMC(suppressMessages(compile_old(f)), results_name = results, seed = 1, initial_values = list(list(theta = 2)))
    theta = ilike::load_mcmc_output(results)
    theta = theta$Value[theta$ParameterName == "theta"]
    unlink(results, recursive = TRUE)
    moved = which(theta != 2)[1]
    expect_false(is.na(moved))
    expect_true(all(theta[moved:length(theta)] > 0 & theta[moved:length(theta)] < 1))
  }
})

# (C370) The steps that make the new state themselves (annealed moves, with
# and without bridges; averaged moves on a latent variable and on a
# state-space path; birth-death moves, plain, annealed and with points = N)
# also leave a start of zero target: from such a point any rule for the next
# state leaves the target invariant (it puts no mass there), so they make the
# move without a path and accept a new state of positive target. They used to
# stay at the start. Only the move under test changes the offending variable.
test_that("annealed, averaged and birth-death moves started at a point of zero target move to positive target", {
  dir = tempfile("zero_steps"); dir.create(dir)
  results = basename(tempfile("zero_steps"))
  on.exit(unlink(c(dir, results), recursive = TRUE), add = TRUE)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  first_moved = function(lines, init, name) {
    writeLines(lines, f)
    unlink(results, recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(compile_old(f)), results_name = results, seed = 1, initial_values = list(init)))
    o = ilike::load_mcmc_output(results)
    v = o$Value[o$ParameterName == name]
    list(v = v, moved = which(v != v[1])[1])
  }
  # theta ~ U(0, 4), z[t] ~ N(theta, 1), y[t] ~ N(z[t], 1), started at theta = 4.5
  T = 5; y = c(1.2, 2.1, 0.7, 1.9, 1.4)
  latent = function(move, others = character(0))
    c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ unif(0, 4)",
      paste0("  for (t in 1:", T, ") z[t] ~ norm(theta, 1)"), paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)"), "}",
      "algorithm mcmc {", others, paste0("  move m = ", move), "  termination = iterations(300)", "}")
  kernel = paste0("  for (t in 1:", T, ") move g = metropolis(norm_rw(z[t], 1))")
  for (case in list(list("annealed(norm_rw(theta, 0.3), bridges = 0, kernel = g)", kernel),
                    list("annealed(norm_rw(theta, 0.3), bridges = 3, kernel = g)", kernel),
                    list("averaged(norm_rw(theta, 0.3), latent = z, points = 3)", character(0))))
  {
    r = first_moved(latent(case[[1]], case[[2]]), list(theta = 4.5, z = rep(1.5, T)), "theta")
    expect_false(is.na(r$moved), info = case[[1]])
    expect_true(all(r$v[r$moved:length(r$v)] > 0 & r$v[r$moved:length(r$v)] < 4), info = case[[1]])
  }
  # a ~ U(0, 1) and the path x of a linear-Gaussian model, started at a = 1.2
  r = first_moved(c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)",
                    "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {", "  move m = averaged(norm_rw(a, 0.3), latent = x, points = 5)",
                    "  termination = iterations(300)", "}"), list(a = 1.2, x = matrix(0, 5, 1)), "a")
  expect_false(is.na(r$moved))
  expect_true(all(r$v[r$moved:length(r$v)] > 0 & r$v[r$moved:length(r$v)] < 1))
  # mu[j] ~ U(-3, 3), started with k = 2 and mu[2] = 5; only the jump can remove mu[2]
  for (move in c("birth_death(k, [mu])", "birth_death(k, [mu], bridges = 2, kernel = w)", "birth_death(k, [mu], points = 3)"))
  {
    lines = c("data { y = [[0.4, 1.1, 0.3], [1.2, 0.2, -0.1], [0.9, 0.8, 0.5], [0.6, 0.3, 0.2]] }", "model {",
              "  k ~ categorical([0.4, 0.3, 0.3])", "  for (j in 1:k) mu[j] ~ unif(-3, 3)", "  for (j in 1:k) for (i in 1:4) y[i, j] ~ norm(mu[j], 1)", "}",
              "algorithm mcmc {", "  for (j in 1:1) move w = metropolis(norm_rw(mu[j], 0.7))", paste0("  move bd = ", move),
              "  termination = iterations(300)", "}")
    r = first_moved(lines, list(k = 2, mu = c(0, 5, 0)), "k")
    expect_false(is.na(r$moved), info = move)
  }
})

# (C3480) a start on the limit of a parameter that is moved on a transformed
# scale (log(0) is infinite): no move could leave it, and nuts stopped later
# with an error about variances
test_that("a start on a limit that no move could leave is refused, naming the parameter", {
  f = tempfile(fileext = ".ilike")
  results = basename(tempfile("limit_start"))
  on.exit(unlink(c(f, results), recursive = TRUE), add = TRUE)
  run = function(prior, moves, init)
  {
    unlink(results, recursive = TRUE)
    writeLines(c("data { y = 0.7 }", "model {", prior, "}", "algorithm mcmc {", moves, "  termination = iterations(60)", "}"), f)
    suppressMessages(suppressWarnings(ilike::MCMC(ilike::compile(f), results_name = results, seed = 1, initial_values = init)))
    ilike::load_mcmc_output(results)
  }
  scale = "  tau ~ halft(3, 36)\n  y ~ norm(0, tau)"
  nuts = "  move m = nuts(tau, step = 0.1, adapt = dual_averaging(until = iterations(40), mass = diagonal))"
  expect_error(run(scale, nuts, list(list(tau = 1), list(tau = 0))),
               "initial_values (chain 2): tau = 0, but it has to start strictly inside its limits (above 0)", fixed = TRUE)
  expect_gt(length(unique(run(scale, nuts, list(list(tau = 0.01)))$Value)), 5)
  # an element of a vector, with two limits
  expect_error(run("  for (i in 1:3) p[i] ~ unif(0, 2)\n  y ~ norm(p[1] + p[2] + p[3], 1)", "  move m = nuts(p, step = 0.1)", list(list(p = c(1, 2, 0.5)))),
               "p[2] = 2, but it has to start strictly inside its limits (between 0 and 2)", fixed = TRUE)
  expect_error(run("  p ~ dirichlet([1, 1, 1])\n  y ~ norm(p[1], 1)", "  move m = nuts(p, step = 0.1)", list(list(p = c(0.5, 0.5, 0)))),
               "initial_values (chain 1): p, but it has to start strictly inside its limits (positive numbers that sum to 1)", fixed = TRUE)
  # a move on the parameter's own scale can leave the limit, alone or beside another
  walk = "  move w = metropolis(norm_rw(tau, 0.5))"
  for (moves in list(walk, c(nuts, walk)))
    expect_gt(length(unique(run(scale, moves, list(list(tau = 0)))$Value)), 5)
})

# Under a uniform ABC kernel the likelihood is exactly 0 far from the data: a
# chain started there rejects every proposal, and two such chains count as
# having met, with an estimate equal to the start and a standard error of 0.
test_that("MCMC and unbiased_MCMC warn when a chain ends at a point of zero density", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 3)",
               "  factor f = sbi(euclidean_uniform_abc(number_of_points = 5, tolerance_variable = epsilon, tolerance = 0.5), simulate = cpp::sim, data = y)", "}",
               "algorithm m {", "  move m = metropolis(norm_rw(theta, 1))", "  termination = iterations(20)", "}",
               "algorithm u {", "  move m = metropolis(norm_rw(theta, 1))", "}", "cpp {", "Data sim(RandomNumberGenerator &rng, const Parameters &p) {",
               "  return Data(\"y\", arma::mat(1, 1, arma::fill::value(rnorm(rng, p[\"theta\"][0], 1.0)))); }", "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  start = function(...) lapply(c(...), function(v) list(theta = v))
  chains = function(...) suppressMessages(ilike::MCMC(recipe, algorithm = "m", number_of_chains = 2, seed = 1, initial_values = start(...)))
  pairs = function(...) suppressMessages(ilike::unbiased_MCMC(recipe, algorithm = "u", pairs = 2, length = 10, lag = 2, seed = 1, initial_values = start(...)))
  expect_warning(chains(60, 1), "1 of 2 chains ended at a point where the target's density is zero", fixed = TRUE)
  expect_warning(pairs(60), "2 of 2 pairs ended at a point where the target's density is zero", fixed = TRUE)
  expect_no_warning(chains(1, 1))
  expect_no_warning(pairs(1))
})

# the same where the chains are kept as plain numbers, for statements only
test_that("the warning on zero density with a model of statements", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 0.3 }", "model {", "  theta ~ unif(0, 1)", "  y ~ norm(theta, 1)", "}", "algorithm a {", "  move m = metropolis(norm_rw(theta, 0.01))",
               "  termination = iterations(20)", "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  run = function(start) suppressMessages(ilike::MCMC(recipe, seed = 1, initial_values = list(list(theta = start))))
  expect_warning(run(20), "1 of 1 chain ended at a point where the target's density is zero", fixed = TRUE)
  expect_no_warning(run(0.4))
})

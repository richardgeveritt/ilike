# Hamiltonian Monte Carlo as a proposal (dev/plan.md 3.18 stage H1, C208):
# metropolis_hastings(hmc(…)) and unadjusted(hmc(…)), with the gradients of
# model statements.

test_that("HMC targets the posterior, with and without a mass matrix", {
  skip_on_cran()
  model = hmc_smooth()
  identity = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.2, steps = 10))", "hmc_identity")
  expect_posterior(model, identity$theta)
  expect_gt(mean(diff(identity$theta[, 1]) != 0), 0.9)
  mass = hmc_run(model, paste0("metropolis_hastings(hmc(theta, step = 0.5, length = 2.5, mass = ", model$covariance, "))"),
                 "hmc_mass")
  expect_posterior(model, mass$theta)
})

test_that("HMC with one leapfrog step is the Langevin proposal", {
  skip_on_cran()
  # (eps C L^-T z = eps L z with C = L L': the same random numbers)
  model = hmc_smooth()
  one = hmc_run(model, paste0("metropolis_hastings(hmc(theta, step = 0.9, steps = 1, mass = ", model$covariance, "))"),
                "hmc_one", 300)
  langevin = hmc_run(model, paste0("metropolis_hastings(langevin(theta, ", model$covariance, ", 0.81))"), "hmc_langevin", 300)
  expect_equal(one$theta, langevin$theta, tolerance = 1e-12)
})

test_that("unadjusted HMC, and adaptation of the step size to the target 0.8", {
  skip_on_cran()
  model = hmc_smooth()
  unadjusted = hmc_run(model, "unadjusted(hmc(theta, step = 0.05, steps = 10))", "hmc_unadjusted")
  expect_posterior(model, unadjusted$theta)
  adapted = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.1, steps = 10), adapt = scaled_am())", "hmc_adapted", 6000)
  expect_equal(mean(diff(adapted$theta[-(1:2000), 1]) != 0), 0.8, tolerance = 0.05)
  expect_posterior(model, adapted$theta, burn = 2000)
})

test_that("HMC moves a list of variables as their stacked vector", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hmc_list"), recursive = TRUE), add = TRUE)
  run = function(named)
  {
    x = if (named) c("a", "v[1]", "v[2]") else paste0("theta[", 1:3, "]")
    writeLines(c("data { y = [0.5, -1.2, 2.0] }", "model {", paste0("  ", x, " ~ norm(0, 1)"),
                 paste0("  y[1] ~ norm(", x[1], " + ", x[2], ", 1)"), paste0("  y[2] ~ norm(", x[3], ", 0.5)"),
                 paste0("  y[3] ~ norm(", x[1], " - ", x[3], ", 1)"), "}", "algorithm mcmc {",
                 paste0("  move m = metropolis_hastings(hmc(", if (named) "[a, v]" else "theta", ", step = 0.3, steps = 5))"),
                 "  termination = iterations(1000)", "}"), f)
    unlink("hmc_list", recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = "hmc_list", seed = 2,
                initial_values = list(if (named) list(a = 0, v = c(0, 0)) else list(theta = rep(0, 3))))
    matrix(ilike::load_mcmc_output("hmc_list")$Value, ncol = 3, byrow = TRUE)
  }
  expect_identical(run(TRUE), run(FALSE))
})

test_that("SMC with HMC moves gives the evidence", {
  skip_on_cran()
  y = c(1.2, 0.4, 2.1, 1.7, 0.9)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hmc_smc"), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 10)",
               "  for (i in 1:5) y[i] ~ norm(mu, 1)", "}", "algorithm smc {", "  move m = metropolis_hastings(hmc(mu, step = 0.3, steps = 5))",
               "  termination = iterations(5)", "  sequence = annealing(power, [0, 0.001, 0.01, 0.1, 0.4, 1])", "}"), f)
  z = sapply(1:3, function(s) { unlink("hmc_smc", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hmc_smc", number_of_particles = 2000, seed = s) })
  S = diag(5) + 100
  expect_lt(abs(mean(z) - c(-0.5*determinant(2*pi*S)$modulus - 0.5*t(y) %*% solve(S, y))), 0.1)
})

test_that("HMC is refused where it cannot be used", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hmc_refused"), recursive = TRUE), add = TRUE)
  run = function(move)
  {
    writeLines(c("data { y = [1, 2] }", "model {", "  for (k in 1:2) theta[k] ~ norm(0, 1)",
                 "  for (k in 1:2) y[k] ~ norm(theta[k], 1)", "}", "algorithm mcmc {", paste0("  move m = ", move),
                 "  termination = iterations(10)", "}"), f)
    unlink("hmc_refused", recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = "hmc_refused", seed = 1, initial_values = list(list(theta = c(0, 0))))
  }
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1))"), "give the number of leapfrog steps (steps = L) or the trajectory length", fixed = TRUE)
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1, steps = 2, length = 1))"), "one of them", fixed = TRUE)
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1, steps = 2, mass = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]))"),
               "The proposal's mass (covariance) for theta is 3 x 3, but theta has 2 element(s).", fixed = TRUE)
  expect_error(run("metropolis(hmc(theta, step = 0.1, steps = 2))"), "cannot be used as a Metropolis proposal", fixed = TRUE)
  # (C430) jitter and max_steps
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1, steps = 2, max_steps = 5))"), "max_steps caps the number of leapfrog steps that length gives", fixed = TRUE)
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1, steps = 2, jitter = 1))"), "jitter is in [0, 1)", fixed = TRUE)
})

# (C430, owner 2026-12-04: the HMC baseline of the active-subspace papers)
# hmc(…, jitter = j): each trajectory's step drawn uniformly from
# [step (1 - j), step (1 + j)] (Stan's stepsize_jitter); max_steps caps the L
# that length gives
test_that("hmc's max_steps caps the steps from length, and jitter = 0 changes nothing", {
  model = hmc_smooth()
  capped = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.1, length = 10, max_steps = 3))", "hmc_capped", iterations = 200)
  three = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.1, steps = 3))", "hmc_three", iterations = 200)
  expect_identical(capped$theta, three$theta)
  zero = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.1, steps = 3, jitter = 0))", "hmc_zero", iterations = 200)
  expect_identical(zero$theta, three$theta)
  jittered = hmc_run(model, "metropolis_hastings(hmc(theta, step = 0.1, steps = 3, jitter = 0.2))", "hmc_jittered", iterations = 200)
  expect_false(identical(jittered$theta, three$theta))
})

test_that("hmc with a jittered step targets the posterior", {
  skip_on_cran()
  model = hmc_smooth()
  jittered = hmc_run(model, paste0("metropolis_hastings(hmc(theta, step = 0.5, length = 1.5, max_steps = 100, jitter = 0.2, mass = ",
                                   model$covariance, "))"), "hmc_jitter_posterior")
  expect_posterior(model, jittered$theta)
})

# hmc(…, chances = c) (C518; dev/algorithms/mcmc-kernels.md E4; Campos & Sanz-Serna 2015; 2012.14881 section 6.3)
xc_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
xc_run = function(move, name, iterations)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(xc_lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  suppressWarnings(ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0, 0)))))
  o = ilike::load_mcmc_output(name)
  sapply(1:3, function(k) o$Value[o$Dimension == k])
}

test_that("hmc with extra chances: chances = 0 is hmc, and extra chances accept short trajectories more often", {
  expect_identical(xc_run("metropolis_hastings(hmc(theta, step = 0.8, steps = 3, chances = 0))", "xc_zero", 200),
                   xc_run("metropolis_hastings(hmc(theta, step = 0.8, steps = 3))", "xc_plain", 200))
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  plain = xc_run("metropolis_hastings(hmc(theta, step = 0.7, steps = 1))", "xc_short", 3000)
  extra = xc_run("metropolis_hastings(hmc(theta, step = 0.7, steps = 1, chances = 3))", "xc_short_extra", 3000)
  # (about 0.46 and 0.85: one leapfrog step's energy error oscillates along the continuation)
  expect_gt(moved(extra), moved(plain) + 0.2)
  expect_error(xc_run("metropolis_hastings(hmc(theta, step = 0.7, steps = 1, chances = 3), adapt = scale())", "xc_refused", 5),
               "decide acceptance themselves")
})

test_that("hmc with extra chances has the exact posterior", {
  skip_on_cran()
  x = xc_run("metropolis_hastings(hmc(theta, step = 0.85, steps = 2, chances = 3))", "xc_exact", 20000)
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
})

# hmc(…, sampling = multinomial) (dev/algorithms/unbiased-mcmc.md UM-25; Betancourt 2017; Xu et al. 2021): L steps
# split at random between forward and backward, and a point of the trajectory chosen by its joint density
test_that("multinomial hmc always moves to a point of its trajectory, and is refused with chances or acceptance adaptation", {
  x = xc_run("metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial))", "xm_short", 300)
  # (the start is one of the six points: the chain stays only when it is chosen)
  expect_gt(mean(rowSums(abs(diff(x))) > 0), 0.5)
  expect_error(xc_run("metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial, chances = 2))", "xm_refused", 5),
               "chances")
  expect_error(xc_run("metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial), adapt = scale())", "xm_refused", 5),
               "decide acceptance themselves")
  expect_error(xc_run("metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = other))", "xm_refused", 5), "end or multinomial")
})

test_that("multinomial hmc has the exact posterior, with large steps too", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (move in c("metropolis_hastings(hmc(theta, step = 0.2, steps = 8, sampling = multinomial))",
                 "metropolis_hastings(hmc(theta, step = 0.8, steps = 4, sampling = multinomial))"))
  {
    x = xc_run(move, "xm_exact", 20000)
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = move)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = move)
  }
})

# Tuning MCMC kernels in SMC from the particles' squared jumps (dev/plan.md
# 3.19, C211): smc_adapt = esjd(…), Fearnhead & Taylor (2013) and Buchholz,
# Chopin & Jacob (2021).

esjd_problem = function()
{
  # tempering N(0, I) to a shifted, correlated normal in dimension 10
  d = 10
  set.seed(3)
  m = seq(-1, 1, length = d)
  A = matrix(rnorm(d*d), d)/sqrt(d)
  C = crossprod(A) + diag(d)*0.3
  text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(signif(r, 8), collapse = ", "), "]")), collapse = ", "), "]")
  vector = function(v) paste0("[", paste(signif(v, 8), collapse = ", "), "]")
  S = C + diag(d)
  list(identity = text(diag(d)),
       exact = -0.5*d*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(m*solve(S, m)),
       lines = function(move) c(paste0("data { y = ", vector(m), " }"), "model {",
                                paste0("  theta ~ mvnorm(", vector(rep(0, d)), ", ", text(diag(d)), ")"),
                                paste0("  y ~ mvnorm(theta, ", text(C), ")"), "}", "algorithm smc {", paste0("  move mv = ", move),
                                "  termination = iterations(10)",
                                "  sequence = annealing(power, [0, 0.0005, 0.002, 0.008, 0.03, 0.07, 0.15, 0.3, 0.5, 0.75, 1])", "}"))
}

esjd_run = function(lines, name, particles = 1000)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(lines, f)
  unlink(name, recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = particles, seed = 1)
  tuning = tryCatch(ilike::load_smc_tuning(name), error = function(e) NULL)
  list(z = z, tuning = tuning)
}

test_that("a fixed esjd value is the kernel with that setting", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "esjd_fixed"), recursive = TRUE), add = TRUE)
  model = function(move) c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
                           "algorithm smc {", paste0("  move m = ", move), "  termination = iterations(3)",
                           "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}")
  run = function(move) { writeLines(model(move), f); unlink("esjd_fixed", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "esjd_fixed", number_of_particles = 200, seed = 2) }
  expect_identical(run("metropolis(norm_rw(theta, 0.5))"),
                   run("metropolis(norm_rw(theta, 1), smc_adapt = esjd(scale = [0.5, 0.5]))"))
  # (C439) langevin: the multiplier in its density's precision too (it used the
  # base scale there, so the move was not exact with esjd)
  expect_identical(run("metropolis_hastings(langevin(theta, 1, 0.25))"),
                   run("metropolis_hastings(langevin(theta, 1, 1), smc_adapt = esjd(scale = [0.5, 0.5]))"))
  expect_error(ilike::load_smc_tuning("esjd_fixed_none"), "no tuning values")
})

test_that("esjd tunes a random walk's step towards the optimum and keeps the evidence", {
  skip_on_cran()
  problem = esjd_problem()
  r = esjd_run(problem$lines(paste0("metropolis(mvnorm_rw(theta, ", problem$identity, ", 1), ",
                                    "smc_adapt = [gaussian(), esjd(scale = [0.1, 3])])")), "esjd_rw")
  expect_lt(abs(r$z - problem$exact), 0.2)
  # the multiplier of the particles' covariance settles near 2.38/sqrt(d) = 0.75
  final = tail(r$tuning$scale.q50, 1)
  expect_gt(final, 0.5)
  expect_lt(final, 1.1)
  expect_equal(r$tuning$step, seq_len(nrow(r$tuning)))
})

test_that("esjd tunes hmc and nuts and keeps the evidence", {
  skip_on_cran()
  problem = esjd_problem()
  h = esjd_run(problem$lines("metropolis_hastings(hmc(theta, step = 0.1, steps = 5), smc_adapt = esjd(step = [0.01, 1], steps = [1, 20]))"),
               "esjd_hmc")
  expect_lt(abs(h$z - problem$exact), 0.2)
  expect_true(all(c("step.q50", "steps.q50") %in% names(h$tuning)))
  # (esjd tries a range of steps per particle; a few of the largest diverge, which
  # SMC_with_MCMC warns of for the last generation)
  n = suppressWarnings(esjd_run(problem$lines("nuts(theta, step = 0.1, smc_adapt = esjd(step = [0.01, 1]))"), "esjd_nuts"))
  expect_lt(abs(n$z - problem$exact), 0.2)
  # (nuts has no number of steps to tune: it stays at 1)
  expect_true(all(n$tuning$steps.mean == 1))
})

test_that("gaussian() sets the inverse mass matrix of hmc and nuts from the particles, and keeps the evidence", {
  # (3.18 H6) the particles' covariance as M^-1, the usual choice for HMC in SMC
  skip_on_cran()
  problem = esjd_problem()
  h = esjd_run(problem$lines("metropolis_hastings(hmc(theta, step = 0.3, steps = 5), smc_adapt = gaussian())"), "gaussian_hmc")
  expect_lt(abs(h$z - problem$exact), 0.2)
  n = esjd_run(problem$lines("nuts(theta, step = 0.3, smc_adapt = gaussian())"), "gaussian_nuts")
  expect_lt(abs(n$z - problem$exact), 0.2)
  # (C497) the step from the dimension: eps = 1.2 * 10^(-1/4) = 0.67
  # (C2110) with jitter: 5 steps of 0.67 make a trajectory of 3.37, about
  # half an oscillation of this Gaussian target in the metric of a mass set
  # from the particles, so without jitter each move nearly reflects the
  # particle through the mean, the population contracts (by about 6%) and the
  # evidence comes out about 0.28 too high; jitter = 0.5 gives errors of
  # -0.07 to 0.01 over seeds 1 to 5
  s = esjd_run(problem$lines("metropolis_hastings(hmc(theta, step = 0.01, steps = 5, jitter = 0.5), smc_adapt = gaussian(step_scale = 1.2))"), "gaussian_step_scale")
  expect_lt(abs(s$z - problem$exact), 0.2)
})

test_that("gaussian(step_scale = c) sets the step of hmc and nuts to c d^(-1/4), and is refused elsewhere", {
  # (C497) with d = 1 the step is c itself: the run of the kernel with step c
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "step_scale"), recursive = TRUE), add = TRUE)
  run = function(move) {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
                 "algorithm smc {", paste0("  move m = ", move), "  termination = iterations(3)",
                 "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
    unlink("step_scale", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "step_scale", number_of_particles = 100, seed = 2)
  }
  expect_identical(run("metropolis_hastings(hmc(theta, step = 0.01, steps = 3), smc_adapt = gaussian(step_scale = 0.4))"),
                   run("metropolis_hastings(hmc(theta, step = 0.4, steps = 3), smc_adapt = gaussian())"))
  expect_identical(run("nuts(theta, step = 0.01, smc_adapt = gaussian(step_scale = 0.4))"),
                   run("nuts(theta, step = 0.4, smc_adapt = gaussian())"))
  expect_error(run("metropolis(norm_rw(theta, 1), smc_adapt = gaussian(step_scale = 1))"), "hmc and ilike::nuts only")
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.4, steps = 3), smc_adapt = gaussian(c = 1, step_scale = 1))"), "not both")
})

test_that("esjd is refused where it cannot be used", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "esjd_refused"), recursive = TRUE), add = TRUE)
  run = function(move, extra = character(0))
  {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}", "algorithm smc {",
                 paste0("  move m = ", move), "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.5, 1])", extra, "}"), f)
    unlink("esjd_refused", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "esjd_refused", number_of_particles = 50, seed = 1)
  }
  expect_error(run("metropolis(unif_rw(theta, 1), smc_adapt = esjd(scale = [0.5, 2]))"), "esjd is available for", fixed = TRUE)
  expect_error(run("metropolis_hastings(hmc(theta, step = 0.1, steps = 2), smc_adapt = esjd(scale = [0.5, 2]))"),
               "hmc and nuts are tuned by step", fixed = TRUE)
  expect_error(run("metropolis(norm_rw(theta, 1), smc_adapt = esjd(step = [0.5, 2]))"), "tuned by scale", fixed = TRUE)
  expect_error(run("metropolis(norm_rw(theta, 1), smc_adapt = esjd(scale = [2, 1]))"), "0 < lower <= upper", fixed = TRUE)
})

test_that("pretune tunes hmc from trial moves and keeps the evidence", {
  # (dev/plan.md 3.19 stage S3, C223)
  skip_on_cran()
  problem = esjd_problem()
  r = esjd_run(problem$lines("metropolis_hastings(hmc(theta, step = 0.1, steps = 5), smc_adapt = pretune(max_steps = 20))"),
               "esjd_pretune")
  expect_lt(abs(r$z - problem$exact), 0.2)
  expect_true(all(c("step.q50", "steps.q50", "step_max", "steps_max") %in% names(r$tuning)))
  # eps* follows the targets as they narrow along the tempering
  expect_lt(tail(r$tuning$step_max, 1), r$tuning$step_max[1])
  expect_true(all(r$tuning$steps.q50 >= 1 & r$tuning$steps.q50 <= 25))
  # the rule for L_max can be changed: with steps_change = 0 it stays as given
  r = esjd_run(problem$lines("metropolis_hastings(hmc(theta, step = 0.1, steps = 5), smc_adapt = pretune(max_steps = 12, steps_change = 0))"),
               "esjd_pretune", particles = 300)
  expect_true(all(r$tuning$steps_max == 12))
  expect_true(all(r$tuning$steps.q90 <= 12))
})

test_that("pretune is refused where it cannot be used", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "esjd_pretune_refused"), recursive = TRUE), add = TRUE)
  run = function(move)
  {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}", "algorithm smc {",
                 paste0("  move m = ", move), "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.5, 1])", "}"), f)
    unlink("esjd_pretune_refused", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "esjd_pretune_refused", number_of_particles = 50, seed = 1)
  }
  expect_error(run("nuts(theta, step = 0.1, smc_adapt = pretune())"), "for nuts, use smc_adapt = esjd", fixed = TRUE)
  expect_error(run("metropolis(norm_rw(theta, 1), smc_adapt = pretune())"), "pretune is available for ilike::hmc", fixed = TRUE)
})

test_that("choose learns which proposal moves the particles best, and keeps the evidence", {
  # (dev/plan.md 3.19 stage S4, C224)
  skip_on_cran()
  problem = esjd_problem()
  # a random walk that barely moves against one that moves well: the second takes over
  # (the share left on the first is about change = 0.1)
  r = esjd_run(problem$lines(paste0("metropolis_hastings(choose([mvnorm_rw(theta, ", problem$identity, ", 0.000001), ",
                                    "mvnorm_rw(theta, ", problem$identity, ", 0.1)]))")), "esjd_choose")
  expect_lt(abs(r$z - problem$exact), 0.2)
  expect_gt(tail(r$tuning$kernel2.share, 1), 0.8)
  # a random walk tuned by esjd against hmc (cost 11): each proposal's own tuning alongside the choice
  r = esjd_run(problem$lines(paste0("metropolis_hastings(choose([mvnorm_rw(theta, ", problem$identity, ", 0.1), ",
                                    "hmc(theta, step = 0.15, steps = 10)], smc_adapt = [esjd(scale = [0.1, 3]), none]))")),
               "esjd_choose")
  expect_lt(abs(r$z - problem$exact), 0.2)
  expect_equal(sort(unique(r$tuning$tuner)), 1:2)
  expect_true(all(c("kernel1.share", "kernel2.share", "scale.q50") %in% names(r$tuning)))
})

test_that("choose is refused where it cannot be used", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "esjd_choose_refused"), recursive = TRUE), add = TRUE)
  model = function(move, algorithm = "smc")
    c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  b ~ norm(0, 1)", "  y ~ norm(theta + b, 1)", "}",
      paste0("algorithm ", algorithm, " {"), paste0("  move m = ", move), "  termination = iterations(2)",
      if (algorithm == "smc") "  sequence = annealing(power, [0, 0.5, 1])", "}")
  compile_only = function(move) { writeLines(model(move), f); ilike::compile(f) }
  expect_error(compile_only("metropolis(choose([norm_rw(theta, 1), norm_rw(theta, 0.1)]))"), "goes in metropolis_hastings", fixed = TRUE)
  expect_error(compile_only("metropolis_hastings(choose([norm_rw(theta, 1), norm_rw(b, 0.1)]))"), "move the same variables", fixed = TRUE)
  expect_error(compile_only("metropolis_hastings(choose([norm_rw(theta, 1), norm_rw(theta, 0.1)]), smc_adapt = esjd(scale = [0.5, 2]))"),
               "give each proposal's smc_adapt inside it", fixed = TRUE)
  expect_error(compile_only("metropolis_hastings(choose([norm_rw(theta, 1), norm_rw(theta, 0.1)], cost = [1]))"),
               "a positive number per proposal", fixed = TRUE)
  # outside SMC no particle carries a choice
  writeLines(model("metropolis_hastings(choose([norm_rw(theta, 1), norm_rw(theta, 0.1)]))", "mcmc"), f)
  unlink("esjd_choose_refused", recursive = TRUE)
  expect_error(ilike::MCMC(ilike::compile(f), results_name = "esjd_choose_refused", initial_values = list(list(theta = 0, b = 0))),
               "used in SMC_with_MCMC", fixed = TRUE)
})

test_that("esjd tunes moves on elements, one multiplier of every element's step per particle", {
  # (C226)
  skip_on_cran()
  problem = esjd_problem()
  lines = problem$lines("X")
  lines[grep("move mv = X", lines)] = "  for (k in 1:10) move mv = metropolis(norm_rw(theta[k], 0.3), smc_adapt = esjd(scale = [0.1, 10]))"
  r = esjd_run(lines, "esjd_elements")
  expect_lt(abs(r$z - problem$exact), 0.2)
  # the step given (0.3) is too small: the multiplier grows
  expect_gt(tail(r$tuning$scale.q50, 1), 2)
})

test_that("esjd is refused for moves that would not read its values", {
  # (before, it was accepted there and changed nothing)
  f = tempfile(fileext = ".ilike"); name = "esjd_not_read"
  on.exit(unlink(c(f, paste0(name, c(1:2, 5))), recursive = TRUE), add = TRUE); run = 0
  recipe = function(move)
  {
    writeLines(c("data { y = [0.5, 1] }", "model {", "  for (i in 1:2) t[i] ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ norm(t[i], 1)", "}", "algorithm smc {", paste("  move m =", move), "  sequence = annealing(power, [0, 1])", "}"), f)
    suppressMessages(ilike::compile(f))
  }
  for (case in list(c("unadjusted(sghmc(t, step = 0.1, friction = 1)", "does not tune ilike::sghmc or ilike::adaptive_langevin", "sghmc"), c("unadjusted(adaptive_langevin(t, step = 0.1)", "smc_adapt = gaussian()", "adaptive_langevin")))
  {
    run = run + 1
    r = recipe(paste0(case[1], ", smc_adapt = esjd(scale = [0.5, 2]))"))
    expect_error(ilike::SMC(r, number_of_particles = 20, results_name = paste0(name, run), seed = 1), case[2], fixed = TRUE)
    expect_error(ilike::write_algorithm(ilike::SMC(r, number_of_particles = 20)), paste("esjd is not for", case[3]), fixed = TRUE)
  }
  # (gaussian(), which the message names, is taken)
  expect_true(is.finite(ilike::SMC(recipe("unadjusted(sghmc(t, step = 0.1, friction = 1), smc_adapt = gaussian())"), number_of_particles = 20, results_name = paste0(name, 5), seed = 1)))
})

test_that("esjd multiplies the steps of componentwise_rw and pc_rw", {
  f = tempfile(fileext = ".ilike"); run = 0
  on.exit(unlink(c(f, paste0("esjd_components", 1:20)), recursive = TRUE), add = TRUE)
  go = function(move, particles = 200, iterations = 3)
  {
    writeLines(c("data { y = [0.5, 1] }", "model {", "  t ~ mvnorm([0, 0], [[1, 0.5], [0.5, 2]])", "  for (i in 1:2) y[i] ~ norm(t[i], 1)", "}", "algorithm smc {", paste0("  move m = metropolis(", move, ")"),
                 paste0("  termination = iterations(", iterations, ")"), "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), f)
    run <<- run + 1; name = paste0("esjd_components", run)
    z = ilike::SMC(suppressMessages(ilike::compile(f)), number_of_particles = particles, results_name = name, seed = 1)
    list(z = as.numeric(z), values = ilike::load_smc_output(name)$Value, tuning = tryCatch(ilike::load_smc_tuning(name), error = function(e) NULL))
  }
  for (kernel in c("componentwise_rw", "pc_rw"))
  {
    at = function(scale, esjd = "") go(paste0(kernel, "(t, [[1, 0.5], [0.5, 2]], ", scale, ")", esjd))
    plain = at(1)
    expect_equal(at(1, ", smc_adapt = esjd(scale = [1, 1])")$values, plain$values, tolerance = 1e-12)
    # (a multiplier of the step: the scale is the variance's)
    expect_equal(at(1, ", smc_adapt = esjd(scale = [0.4, 0.4])")$values, at(0.16)$values, tolerance = 1e-10)
    expect_false(isTRUE(all.equal(at(0.16)$values, plain$values)))
    tuned = go(paste0(kernel, "(t, [[1, 0.5], [0.5, 2]]), smc_adapt = [gaussian(), esjd(scale = [0.05, 4])]"), 4000, 5)
    # (one direction at a time: the best step is about 2.4 standard deviations)
    expect_gt(tail(tuned$tuning$scale.q50, 1), 1.4)
    S = matrix(c(2, 0.5, 0.5, 3), 2); y = c(0.5, 1)
    expect_lt(abs(tuned$z + 0.5 * (2 * log(2 * pi) + log(det(S)) + sum(y * solve(S, y)))), 0.06)
  }
})

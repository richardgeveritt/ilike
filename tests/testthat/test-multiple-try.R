# move m = multiple_try(q, tries = n) (C516; dev/algorithms/mcmc-kernels.md E1; Liu, Liang & Wong 2000):
# n tries from a symmetric q, one chosen in proportion to the target, n - 1 reference points from it.

mtm_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
              "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
mtm_run = function(move, name, iterations)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(mtm_lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output(name)
  sapply(1:3, function(k) o$Value[o$Dimension == k])
}
mtm_q = "mvnorm_rw(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])"
mtm_langevin = "langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3)"

test_that("multiple_try moves more often than metropolis with the same proposal", {
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  plain = mtm_run(paste0("metropolis(", mtm_q, ")"), "mtm_plain", 2000)
  tried = mtm_run(paste0("multiple_try(", mtm_q, ", tries = 5)"), "mtm_tried", 2000)
  # (about 0.14 and 0.45)
  expect_gt(moved(tried), moved(plain) + 0.15)
})

test_that("multiple_try is refused where it does not apply", {
  run = function(move) mtm_run(move, "mtm_refused", 5)
  # (C542: a proposal that is not symmetric is allowed with a density, not hmc; and not with the adaptive form)
  expect_error(run("multiple_try(hmc(theta, step = 0.1, steps = 3), tries = 5)"), "needs a density")
  expect_error(run(paste0("multiple_try(", mtm_langevin, ", threshold = 2, max_tries = 5)")), "give tries = n")
  expect_error(run(paste0("multiple_try(", mtm_q, ", tries = 1)")), "at least 2")
  expect_error(run(paste0("multiple_try(", mtm_q, ")")), "number of tries")
  expect_error(run(paste0("multiple_try(", mtm_q, ", tries = 5, transform = auto)")), "transform")
})

test_that("multiple_try has the exact posterior", {
  skip_on_cran()
  x = mtm_run(paste0("multiple_try(", mtm_q, ", tries = 5)"), "mtm_exact", 20000)
  # (theta_j | y_j ~ N(4 y_j / 5, 1/5))
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
})

# (C542, mcmc-kernels.md L2) a proposal that is not symmetric: weights pi(y) q(y, x), the ratio the whole acceptance ratio
test_that("multiple_try with a Langevin proposal has the exact posterior and moves more often than MALA", {
  skip_on_cran()
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  x = mtm_run(paste0("multiple_try(", mtm_langevin, ", tries = 5)"), "mtm_asym", 20000)
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
  mala = mtm_run(paste0("metropolis_hastings(", mtm_langevin, ")"), "mtm_mala", 20000)
  # (moved 0.86 against 0.72, expected squared jump 1.01 against 0.79)
  expect_gt(moved(x), moved(mala))
  expect_gt(mean(rowSums(diff(x)^2)), mean(rowSums(diff(mala)^2)))
})

# multiple_try(q, threshold = c, max_tries = N) (C519; mcmc-kernels.md E2): the number of tries chosen by a
# stopping rule (2012.14881 section 5.2), with the ratio derived in full (checked exact by enumeration,
# dev/checks/stopping_time_mtm_enumeration.R)
test_that("adaptive multiple_try moves more often than metropolis, and is refused where it does not apply", {
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  plain = mtm_run(paste0("metropolis(", mtm_q, ")"), "amtm_plain", 2000)
  adaptive = mtm_run(paste0("multiple_try(", mtm_q, ", threshold = 5, max_tries = 10)"), "amtm_adaptive", 2000)
  # (about 0.14 and 0.49)
  expect_gt(moved(adaptive), moved(plain) + 0.15)
  run = function(move) mtm_run(move, "amtm_refused", 5)
  expect_error(run(paste0("multiple_try(", mtm_q, ", tries = 5, threshold = 2, max_tries = 10)")), "not both")
  expect_error(run(paste0("multiple_try(", mtm_q, ", threshold = 2)")), "max_tries")
  expect_error(run(paste0("multiple_try(", mtm_q, ", tries = 5, max_tries = 10)")), "max_tries goes with threshold")
  expect_error(run(paste0("multiple_try(", mtm_q, ", threshold = 0, max_tries = 10)")), "positive number")
})

test_that("adaptive multiple_try has the exact posterior", {
  skip_on_cran()
  x = mtm_run(paste0("multiple_try(", mtm_q, ", threshold = 5, max_tries = 10)"), "amtm_exact", 20000)
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
})

# (C545, mcmc-kernels.md F2) parallel = true: each try and reference point on its own stream, so the chain is the same
# whatever the number of threads
test_that("multiple_try with parallel tries gives the same chain with 1 and 4 threads, and the posterior", {
  chain = function(threads) {
    old = Sys.getenv("RCPP_PARALLEL_NUM_THREADS")
    on.exit(Sys.setenv(RCPP_PARALLEL_NUM_THREADS = old), add = TRUE)
    Sys.setenv(RCPP_PARALLEL_NUM_THREADS = threads)
    mtm_run(paste0("multiple_try(", mtm_q, ", tries = 5, parallel = true)"), "mtm_parallel", 300)
  }
  expect_identical(chain(1), chain(4))
  expect_error(mtm_run(paste0("multiple_try(", mtm_q, ", threshold = 2, max_tries = 5, parallel = true)"), "mtm_parallel", 5), "fixed number of tries")
  skip_on_cran()
  x = mtm_run(paste0("multiple_try(", mtm_q, ", tries = 5, parallel = true)"), "mtm_parallel_long", 20000)
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
})

# (C5290) the tries are evaluated by several threads, which share an estimate's random numbers (the same seed then gave
# different chains) and may not call R (which crashed): refused when the moves are built, before anything runs; without
# parallel = true both run
test_that("multiple_try with parallel tries is refused with an estimated likelihood or a function in R", {
  run = function(lines, parallel)
  {
    f = tempfile(fileext = ".ilike")
    results = tempfile("mtm_threads")
    on.exit(unlink(c(f, results), recursive = TRUE), add = TRUE)
    writeLines(c(lines, "algorithm mcmc {", paste0("  move m = multiple_try(norm_rw(theta, 1), tries = 3", if (parallel) ", parallel = true", ")"),
                 "  termination = iterations(20)", "}"), f)
    ilike::MCMC(ilike::compile(f), results_name = basename(results), results_path = dirname(results), seed = 1,
                initial_values = list(list(theta = 1)))
    o = ilike::load_mcmc_output(results)
    o$Value[o$ParameterName == "theta"]
  }
  estimated = c("data { y = [1.3, 0.2, 0.9] }", "model {", "  theta ~ norm(0, 3)",
                "  for (i in 1:3) u[i] ~ norm(theta, 1)", "  for (i in 1:3) y[i] ~ norm(u[i], 1)",
                "  integrate u with is(points = 5)", "}")
  in_r = c("data { y = [1.3, 0.2, 0.9] }", "r {", "ll = function(parameters, data) sum(dnorm(data$y, parameters$theta, 1, log = TRUE))", "}",
           "model {", "  theta ~ norm(0, 3)", "  factor f = density(log = r::ll)", "}")
  expect_error(run(estimated, TRUE), "random numbers that the threads would share")
  expect_error(run(in_r, TRUE), "cannot be called from several threads")
  expect_identical(run(estimated, FALSE), run(estimated, FALSE))
  expect_length(run(in_r, FALSE), 20)
})

# (C545, F2) pseudo-marginal multiple-try (Andrieu et al. 2020, section 5.3): each try and reference point with a
# fresh estimate, the current point's kept; a random-effects model whose likelihood is estimated by importance
# sampling with few points (noisy), against its exact posterior
test_that("pseudo-marginal multiple_try has the exact posterior", {
  skip_on_cran()
  set.seed(2); G = 10; J = 3
  u = rnorm(G, 1, 1); Y = round(matrix(rnorm(G * J, rep(u, J), 1), G, J), 3)
  S = diag(J) + 1; Si = solve(S); ld = as.numeric(determinant(S)$modulus)
  lp = function(mu) dnorm(mu, 0, 10, log = TRUE) +
    sum(apply(Y, 1, function(y) { d = y - mu; -0.5 * (J * log(2 * pi) + ld + sum(d * (Si %*% d))) }))
  grid = seq(-1, 3, length = 4001); l = sapply(grid, lp); w = exp(l - max(l)); w = w/sum(w)
  m = sum(grid*w); s = sqrt(sum(grid^2*w) - m^2)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "mtm_pm"), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { y = [", paste0("[", apply(Y, 1, paste, collapse = ", "), "]", collapse = ", "), "] }"),
               "model {", "  mu ~ norm(0, 10)", paste0("  for (i in 1:", G, ") u[i] ~ norm(mu, 1)"),
               paste0("  for (i in 1:", G, ") for (j in 1:", J, ") y[i, j] ~ norm(u[i], 1)"), "  integrate u with is(points = 20, by = element)", "}",
               "algorithm mcmc {", "  move m = multiple_try(norm_rw(mu, 0.5), tries = 4)", "  termination = iterations(20000)", "}"), f)
  unlink("mtm_pm", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "mtm_pm", seed = 1, initial_values = list(list(mu = 1)))
  o = ilike::load_mcmc_output("mtm_pm")
  x = o$Value[o$ParameterName == "mu"][-(1:1000)]
  expect_lt(abs(mean(x) - m)/s, 0.1)
  expect_lt(abs(sd(x)/s - 1), 0.1)
})

# Combinations of adaptors on one move, each against an exact value: several chain adaptors on MALA,
# score_fit with esjd, gaussian with pretune, low_rank with nuts, and choose([...]) on constrained variables.

# ---- helpers shared by the tests below --------------------------------------

# a model file from lines, compiled (the file is removed: the recipe holds all that is needed)
a_recipe = function(lines)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(lines, f)
  suppressMessages(ilike::compile(f))
}

# SMC with MCMC moves: the log evidence, the last target's weighted means and sds of every
# parameter element (named as load_smc_output(wide = TRUE) names them), the particles and the tuning table
a_smc = function(recipe, algorithm, particles, seed, parameters)
{
  directory = tempfile("a_smc_")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  log_z = suppressWarnings(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = algorithm, number_of_particles = particles, seed = seed,
                                                                 results_path = directory, results_name = "run")))
  o = ilike::load_smc_output(file.path(directory, "run"), wide = TRUE)
  o = o[o$Target == max(o$Target), ]
  o = o[o$Iteration == max(o$Iteration), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  w = w/sum(w)
  x = as.matrix(o[parameters])
  m = colSums(w*x)
  list(log_z = as.numeric(log_z), mean = m, sd = sqrt(colSums(w*x^2) - m^2), values = x,
       tuning = tryCatch(ilike::load_smc_tuning(file.path(directory, "run")), error = function(e) NULL))
}

# the 2-d conjugate model of lang_smc_backward.ilike: theta ~ N(0, I_2), y_i ~ N(theta[1] + theta[2], 1).
# Exact: the posterior is N(V (sum y, sum y)', V) with V = (I + 5 J)^-1, the evidence that of y ~ N(0, I_5 + 2 J).
a_conj_y = c(1.2, 0.4, 2.1, 1.5, 0.9)
a_conj_exact = function()
{
  V = solve(diag(2) + 5*matrix(1, 2, 2))
  C = diag(5) + 2
  list(mean = drop(V %*% rep(sum(a_conj_y), 2)), sd = sqrt(diag(V)),
       log_z = -2.5*log(2*pi) - 0.5*as.numeric(determinant(C)$modulus) - 0.5*sum(a_conj_y*solve(C, a_conj_y)))
}
a_conj_lines = c("data { y = [1.2, 0.4, 2.1, 1.5, 0.9] }", "model {", "  theta ~ mvnorm([0, 0], diag(2))", "  for (i in 1:5) y[i] ~ norm(theta[1] + theta[2], 1)", "}",
                 # MALA with two adaptors on the one move: the step (throughout) and a diagonal mass (over a warm-up)
                 "algorithm mala {",
                 "  move m = metropolis_hastings(langevin(theta, diag(2), 0.1), adapt = [scale(), precondition(until = iterations(1000))])",
                 "  termination = iterations(30000)", "}",
                 # SMC with hmc: the mass from the particles (gaussian) and the step and steps from trial moves (pretune)
                 "algorithm pretuned {",
                 "  move m = metropolis_hastings(hmc(theta, step = 0.2, steps = 5), smc_adapt = [gaussian(), pretune(max_steps = 10)])",
                 "  termination = iterations(3)", "  sequence = annealing(power, [0, 0.01, 0.05, 0.2, 0.5, 1])", "}")

# a linear-Gaussian hierarchy: v ~ N(0, 1), x_j | v ~ N(0.3 v, 1.5^2), y_j ~ N(x_j, 1), so y ~ N(0, 0.09 J + 3.25 I)
a_hier_y = c(0.4, -1.1, 0.7)
a_hier_log_z = function()
{
  C = 0.09*matrix(1, 3, 3) + 3.25*diag(3)
  -1.5*log(2*pi) - 0.5*as.numeric(determinant(C)$modulus) - 0.5*sum(a_hier_y*solve(C, a_hier_y))
}
a_hier_section = function(name, adaptors)
  c(paste0("algorithm ", name, " {"),
    paste0("  move m = metropolis_hastings(hmc([v, x], step = 0.3, steps = 8, metric = hierarchical(upper = [v], lower = [x], features = [1, v])), smc_adapt = ", adaptors, ")"),
    "  termination = iterations(5)", "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])", "}")
a_hier_lines = c("data { y = [0.4, -1.1, 0.7] }", "model {", "  v ~ norm(0, 1)", "  for (j in 1:3) x[j] ~ norm(0.3 * v, 1.5)", "  for (j in 1:3) y[j] ~ norm(x[j], 1)", "}",
                 a_hier_section("both", "[score_fit(), esjd(step = [0.05, 1])]"),
                 a_hier_section("esjd_only", "esjd(step = [0.05, 1])"),
                 a_hier_section("fit_only", "score_fit()"))

# the 6-d linear-Gaussian model of the active-subspace tests: theta_j ~ N(0.3, 2), y1 ~ N(1'theta, 0.1^2),
# y2 ~ N(h'theta, 2^2); a subspace of one direction, and nuts with the low-rank-plus-prior mass from it
a_lg_exact = function()
{
  m0 = rep(0.3, 6); S = diag(2, 6); H = rbind(rep(1, 6), c(1, -1, 0.5, 0, 2, -0.5)); R = diag(c(0.01, 4)); y = c(1.5, 0.4)
  V = solve(solve(S) + t(H) %*% solve(R) %*% H); m = V %*% (solve(S) %*% m0 + t(H) %*% solve(R) %*% y)
  C = H %*% S %*% t(H) + R; r = y - drop(H %*% m0)
  list(mean = drop(m), sd = sqrt(diag(V)), log_z = -0.5*(2*log(2*pi) + as.numeric(determinant(C)$modulus) + drop(t(r) %*% solve(C) %*% r)))
}
a_lg_lines = c("constants { vector one = [1, 1, 1, 1, 1, 1]; vector h = [1, -1, 0.5, 0, 2, -0.5] }",
               "data { y1 = 1.5; y2 = 0.4 }", "model {", "  for (j in 1:6) theta[j] ~ norm(0.3, 1.4142135623730951)",
               "  g1 <- t(one) %*% theta", "  y1 ~ norm(g1[1], 0.1)", "  g2 <- t(h) %*% theta", "  y2 ~ norm(g2[1], 2)", "}",
               "algorithm smc {", "  subspace s = active_subspace(theta, k = 1, estimate = adaptive)",
               "  move m = nuts(theta, step = 0.4, smc_adapt = low_rank(s))", "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 0.003, 0.01, 0.03, 0.1, 0.3, 1])", "  resampling = ess(0.5)", "}")

# two constrained parameters with exact answers: p ~ beta(2, 2), s ~ gamma(2, 1), k = 7 ~ binom(10, p), n = 3 ~ pois(s).
# p | k ~ Beta(9, 5), s | n ~ Gamma(5, 2); the evidence is beta-binomial times negative binomial.
a_ps_exact = list(log_z = lchoose(10, 7) + lbeta(9, 5) - lbeta(2, 2) + lgamma(5) - lgamma(2) - lgamma(4) + 5*log(0.5),
                  p_mean = 9/14, s_mean = 2.5)
a_ps_section = function(name, transform)
  c(paste0("algorithm ", name, " {"),
    paste0("  move m = metropolis_hastings(choose([mvnorm_rw([p, s], [[1, 0], [0, 1]], 0.01), mvnorm_rw([p, s], [[1, 0], [0, 1]], 0.5)])", transform, ")"),
    "  termination = iterations(30)", "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])", "}")
a_ps_model = c("data { k = 7; n = 3 }", "model {", "  p ~ beta(2, 2)", "  s ~ gamma(2, 1)", "  k ~ binom(10, p)", "  n ~ pois(s)", "}")


test_that("adapt = [scale(), precondition(...)] on MALA has the exact posterior", {
  skip_on_cran() # (a chain of 30,000 iterations)
  exact = a_conj_exact()
  directory = tempfile("a_mala_")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(a_recipe(a_conj_lines), algorithm = "mala", results_path = directory, results_name = "run", seed = 1,
                               initial_values = list(list(theta = c(0, 0)))))
  o = ilike::load_mcmc_output(file.path(directory, "run"))
  o = o[o$Iteration > 3000, ]
  x = sapply(1:2, function(k) o$Value[o$Dimension == k])
  # (over 12 seeds: each mean has sd 0.023, each sd 0.008; the sum theta[1] + theta[2], the direction the
  # data inform, mean sd 0.0024 and sd sd 0.0037)
  expect_lt(max(abs(colMeans(x) - exact$mean)), 0.1)
  expect_equal(apply(x, 2, sd), exact$sd, tolerance = 0.05)
  expect_equal(mean(rowSums(x)), sum(exact$mean), tolerance = 0.012)
  expect_equal(sd(rowSums(x)), sqrt(2/11), tolerance = 0.04)
  # both adaptors acted and were recorded: the step, and the mass learnt over the warm-up, then fixed
  final = ilike::load_mcmc_adaptation(file.path(directory, "run"))$final
  expect_true(any(grepl("scale$", final$Parameter)))
  expect_equal(sum(grepl("^mass", final$Parameter)), 2)
  expect_true(all(final$Value[grepl("^mass", final$Parameter)] > 0))
})

test_that("smc_adapt = [score_fit(), esjd(...)]: both parts act", {
  # (short runs: 50 particles)
  recipe = a_recipe(a_hier_lines)
  P = c("v_1", "x_1", "x_2", "x_3")
  both = a_smc(recipe, "both", 50, 1, P)
  # esjd wrote its table of steps; score_fit alone writes none
  expect_true(all(c("step.q50", "steps.q50") %in% names(both$tuning)))
  expect_null(a_smc(recipe, "fit_only", 50, 1, P)$tuning)
  # the particles differ from those of each adaptor alone (the same seed), so neither part is ignored
  expect_false(isTRUE(all.equal(both$values, a_smc(recipe, "esjd_only", 50, 1, P)$values)))
  expect_false(isTRUE(all.equal(both$values, a_smc(recipe, "fit_only", 50, 1, P)$values)))
})

test_that("smc_adapt = [score_fit(), esjd(...)] keeps the evidence", {
  skip_on_cran() # (1000 particles, 4 steps of 5 hmc iterations)
  z = a_smc(a_recipe(a_hier_lines), "both", 1000, 1, c("v_1", "x_1", "x_2", "x_3"))
  # (the sd of the log evidence over 12 seeds: 0.021)
  expect_lt(abs(z$log_z - a_hier_log_z()), 0.1)
})

test_that("smc_adapt = [gaussian(), pretune(...)] on hmc keeps the evidence and the posterior", {
  skip_on_cran() # (1000 particles, 5 steps of 3 hmc iterations and their trial moves)
  exact = a_conj_exact()
  z = a_smc(a_recipe(a_conj_lines), "pretuned", 1000, 1, c("theta_1", "theta_2"))
  # (over 12 seeds: the log evidence has sd 0.024, each mean 0.027)
  expect_lt(abs(z$log_z - exact$log_z), 0.1)
  expect_lt(max(abs(z$mean - exact$mean)), 0.12)
  # pretune's limits are in the table, so it ran
  expect_true(all(c("step_max", "steps_max") %in% names(z$tuning)))
})

test_that("nuts with smc_adapt = low_rank(s) has the exact posterior and evidence", {
  skip_on_cran() # (three runs of 2000 particles)
  exact = a_lg_exact()
  recipe = a_recipe(a_lg_lines)
  runs = lapply(1:3, function(seed) a_smc(recipe, "smc", 2000, seed, paste0("theta_", 1:6)))
  m = rowMeans(sapply(runs, `[[`, "mean"))
  s = rowMeans(sapply(runs, `[[`, "sd"))
  # (one run, over 12 seeds: the log evidence has sd 0.053, a mean's error in posterior sds 0.03, an sd's
  # ratio to the exact one 0.025; the averages of three runs have these over sqrt(3))
  expect_lt(max(abs(m - exact$mean)/exact$sd), 0.08)
  expect_equal(unname(s), exact$sd, tolerance = 0.07)
  expect_lt(abs(mean(sapply(runs, `[[`, "log_z")) - exact$log_z), 0.13)
})

test_that("choose([...]) on two constrained variables, with no transform, has the exact posterior and evidence", {
  skip_on_cran() # (1000 particles, 4 steps of 30 iterations)
  z = a_smc(a_recipe(c(a_ps_model, a_ps_section("plain", ""))), "plain", 1000, 1, c("p_1", "s_1"))
  # (over 12 seeds: the log evidence has sd 0.027, the mean of p 0.003, the mean of s 0.04)
  expect_lt(abs(z$log_z - a_ps_exact$log_z), 0.11)
  expect_lt(abs(z$mean[["p_1"]] - a_ps_exact$p_mean), 0.013)
  expect_lt(abs(z$mean[["s_1"]] - a_ps_exact$s_mean), 0.17)
  expect_true(all(c("kernel1.share", "kernel2.share") %in% names(z$tuning)))
})

# choose([...]) with transform = ...: each proposal inside is given the transform. The same model and
# tolerances as the test just above. With the transform on the wrapper only (a fault found by the audit),
# the particles followed the target times the transform's Jacobian: p ~ Beta(10, 6) (mean 0.625),
# s ~ Gamma(6, 2) (mean 3; measured 2.89 to 2.98) and a log evidence 0.2 too high (-4.07), each far
# outside these limits.

test_that("choose([...]) with transform = auto has the exact posterior and evidence", {
  skip_on_cran() # (1000 particles, 4 steps of 30 iterations)
  z = a_smc(a_recipe(c(a_ps_model, a_ps_section("auto", ", transform = auto"))), "auto", 1000, 1, c("p_1", "s_1"))
  expect_lt(abs(z$log_z - a_ps_exact$log_z), 0.11)
  expect_lt(abs(z$mean[["p_1"]] - a_ps_exact$p_mean), 0.013)
  expect_lt(abs(z$mean[["s_1"]] - a_ps_exact$s_mean), 0.17)
  # the walks are on the transformed scale, so no particle leaves the support
  expect_true(all(z$values[, "p_1"] > 0 & z$values[, "p_1"] < 1 & z$values[, "s_1"] > 0))
})

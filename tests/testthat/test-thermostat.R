# move m = unadjusted(adaptive_langevin(x, step = h, …)) (C531; dev/algorithms/mcmc-kernels.md Q4;
# Leimkuhler & Shang 2016): Langevin dynamics whose friction xi adapts to dissipate a noisy gradient's noise.

th_lines = c("model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "}")
th_run = function(move, name, iterations, diagnostics = FALSE)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(th_lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output(name)
  x = sapply(1:3, function(k) o$Value[o$Dimension == k])
  if (diagnostics)
    return(list(x = x, d = ilike::load_mcmc_diagnostics(name)))
  x
}
# the variance of theta after a burn-in, averaged over its 3 coordinates (exactly 1)
th_var = function(x) mean(apply(x[-(1:1000), , drop = FALSE], 2, var))

test_that("adaptive_langevin is a proposal of unadjusted moves, with xi and the temperature as diagnostics", {
  r = th_run("unadjusted(adaptive_langevin(theta, step = 0.2))", "th_diagnostics", 300, diagnostics = TRUE)
  expect_equal(names(r$d), c("Chain", "Iteration", "xi", "temperature"))
  # xi moves, and is kept from one iteration to the next (it changes by O(step) per iteration)
  expect_gt(sd(r$d$xi), 0)
  expect_lt(max(abs(diff(r$d$xi))), 0.5)
  expect_error(th_run("metropolis_hastings(adaptive_langevin(theta, step = 0.2))", "th_refused", 5), "adaptive_langevin")
  expect_error(th_run("unadjusted(adaptive_langevin(theta, step = 0.2, integrator = euler))", "th_refused", 5), "badodab or pad")
})

test_that("the thermostat dissipates a noisy gradient's noise, and badodab's bias is far below pad's", {
  skip_on_cran()
  # gradient noise s = 3 at h = 0.1: xi settles at (s^2 h + sigma^2)/2 = 0.95 and the variance stays 1;
  # with the thermostat frozen (mu huge, xi = sigma^2/2) the variance is (s^2 h + sigma^2)/sigma^2 = 1.9
  r = th_run("unadjusted(adaptive_langevin(theta, step = 0.1, gradient_noise = 3))", "th_noise", 60000, diagnostics = TRUE)
  expect_lt(abs(th_var(r$x) - 1), 0.06)
  expect_lt(abs(mean(r$d$xi[-(1:1000)]) - 0.95), 0.05)
  frozen = th_run("unadjusted(adaptive_langevin(theta, step = 0.1, gradient_noise = 3, mu = 1e12))", "th_frozen", 60000)
  expect_gt(th_var(frozen), 1.6)
  # exact gradients: badodab is second order with a small constant, pad first order
  # (measured with 1e5 iterations: badodab 1.005 and 1.003, pad 0.888 and 0.951, at h = 0.4 and 0.2)
  bad = th_var(th_run("unadjusted(adaptive_langevin(theta, step = 0.4))", "th_badodab", 60000))
  pad = th_var(th_run("unadjusted(adaptive_langevin(theta, step = 0.4, integrator = pad))", "th_pad", 60000))
  pad_half = th_var(th_run("unadjusted(adaptive_langevin(theta, step = 0.2, integrator = pad))", "th_pad_half", 60000))
  expect_lt(abs(bad - 1), 0.04)
  expect_gt(1 - pad, 0.07)
  expect_lt(abs((1 - pad_half)/(1 - pad) - 0.5), 0.2)
})

# (C532, Q4 T2) subsample = m: each likelihood plate's gradient from a minibatch of m of its terms.
# A plate with two statements (y[1:500] with sd 1, y[501:1000] with sd 2), so that the terms of both are drawn;
# theta's posterior is normal: precision 1/100 + 500 + 500/4, mean (sum(y[1:500]) + sum(y[501:1000])/4)/precision.
th_y = local({ set.seed(7); c(rnorm(500, 0.3, 1), rnorm(500, 0.3, 2)) })
th_precision = 1/100 + 500 + 500/4
th_mean = (sum(th_y[1:500]) + sum(th_y[501:1000])/4)/th_precision
th_big = c(paste0("data { y = [", paste(format(th_y, digits = 15), collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
           "  for (j in 1:500) y[j] ~ norm(theta, 1)", "  for (j in 501:1000) y[j] ~ norm(theta, 2)", "}")
th_big_run = function(move, name, iterations, diagnostics = FALSE)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(th_big, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = th_mean)))
  x = ilike::load_mcmc_output(name)$Value
  if (diagnostics)
    return(list(x = x, d = ilike::load_mcmc_diagnostics(name)))
  x
}
th_v = 1/th_precision # (the posterior variance, about 0.0016)

test_that("subsample = m: only in unadjusted moves; m >= n is the exact gradient; a minibatch raises xi", {
  expect_error(th_big_run(paste0("metropolis_hastings(langevin(theta, [[", th_v, "]], 0.5, subsample = 50))"), "th_refused", 5),
               "unadjusted moves only")
  exact = th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]]))"), "th_exact", 300)
  all_terms = th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]], subsample = 1000))"), "th_all", 300)
  expect_equal(all_terms, exact)
  # the minibatch noise is dissipated by a larger friction than the exact gradient's
  noisy = th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]], subsample = 50))"), "th_noisy", 2000, TRUE)
  quiet = th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]]))"), "th_quiet", 2000, TRUE)
  expect_gt(mean(noisy$d$xi[-(1:500)]), mean(quiet$d$xi[-(1:500)]) + 0.3)
})

test_that("with minibatches the thermostat has the posterior, and SGLD's is too wide", {
  skip_on_cran()
  x = th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]], subsample = 50))"), "th_minibatch", 40000)[-(1:1000)]
  expect_lt(abs(mean(x) - th_mean)/sqrt(th_v), 0.1)
  expect_lt(abs(var(x)/th_v - 1), 0.1)
  sgld = th_big_run(paste0("unadjusted(langevin(theta, [[", th_v, "]], 0.1, subsample = 50))"), "th_sgld", 40000)[-(1:1000)]
  expect_lt(abs(mean(sgld) - th_mean)/sqrt(th_v), 0.2)
  expect_gt(var(sgld)/th_v, 1.3)
})

# (C533, Q4 T3) adapt = control_variate(until = iterations(n)): control variates centred where the warm-up settled
test_that("control_variate: refused where it does not apply; it brings the thermostat's xi back towards the exact gradient's", {
  th_cv = function(proposal_extra, move_extra, iterations = 5)
    th_big_run(paste0("unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]]", proposal_extra, ")", move_extra, ")"),
               "th_cv", iterations, TRUE)
  expect_error(th_cv("", ", adapt = control_variate(until = iterations(4))"), "goes with subsample")
  expect_error(th_cv(", subsample = 50", ", adapt = control_variate()"), "needs until = iterations")
  expect_error(th_cv(", subsample = 50", ", adapt = scale()"), "precondition\\(…\\) for unadjusted moves") # (C571: precondition also allowed there)
  expect_error(th_big_run("metropolis(norm_rw(theta, 0.03), adapt = control_variate(until = iterations(4)))", "th_cv_refused", 5), "applies to")
  # after a warm-up of 500 iterations the estimate is centred near the posterior mean: xi falls from about 1.46
  # (plain minibatches) towards about 0.48 (the exact gradient)
  r = th_cv(", subsample = 50", ", adapt = control_variate(until = iterations(500))", 2500)
  expect_lt(mean(r$d$xi[-(1:1000)]), 0.8)
})

test_that("SGLD with control variates has the posterior's variance where plain SGLD's is too wide", {
  skip_on_cran()
  cv = th_big_run(paste0("unadjusted(langevin(theta, [[", th_v, "]], 0.1, subsample = 50), adapt = control_variate(until = iterations(1000)))"),
                  "th_sgld_cv", 41000)[-(1:1000)]
  expect_lt(abs(mean(cv) - th_mean)/sqrt(th_v), 0.15)
  expect_lt(abs(var(cv)/th_v - 1), 0.15)
})

# (V, C569) adapt = control_variate(centre = start): the centre is the chain's starting point (where an optimiser ended),
# with no warm-up. maximise() with minibatch sgd, then MCMC from its Polyak average.
test_that("control_variate(centre = start): centred from the start, no warm-up; after maximise(); refusals", {
  th_start = function(move_extra, iterations, init = th_mean) {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(c(f, "th_cv_start"), recursive = TRUE), add = TRUE)
    writeLines(c(th_big, "algorithm mcmc {",
                 paste0("  move m = unadjusted(adaptive_langevin(theta, step = 0.1, mass = [[", th_v, "]], subsample = 50)", move_extra, ")"),
                 paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("th_cv_start", recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = "th_cv_start", seed = 1, initial_values = list(list(theta = init)))
    ilike::load_mcmc_diagnostics("th_cv_start")
  }
  # centred from the start: xi near the exact gradient's (about 0.48) without a warm-up, where plain minibatches give 1.46
  d = th_start(", adapt = control_variate(centre = start)", 2000)
  expect_lt(mean(d$xi[-(1:1000)]), 0.8)
  expect_error(th_start(", adapt = control_variate(centre = start, until = iterations(10))", 5), "until does not apply")
  expect_error(th_start(", adapt = control_variate(centre = middle)", 5), "centre is mean")
  skip_on_cran()
  # SGLD-CV from where minibatch sgd ended, started far away (measured: maximise's average 0.3168, posterior mean 0.3204
  # (sd 0.04); then variance ratio 1.009, mean error 0.009 sd, as at the exact mean; centre = mean with a warm-up of
  # 1000 iterations 1.011 and 0.015)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "th_cv_after"), recursive = TRUE), add = TRUE)
  writeLines(c(th_big, "algorithm find {", "  move m = sgd(theta, rate = 0.0005, decay = 0.6, subsample = 50)", "  termination = iterations(2000)", "}",
               "algorithm sample {", paste0("  move m = unadjusted(langevin(theta, [[", th_v, "]], 0.1, subsample = 50), adapt = control_variate(centre = start))"),
               "  termination = iterations(40000)", "}"), f)
  r = ilike::compile(f)
  m = ilike::maximise(r, algorithm = "find", initial_values = list(list(theta = 5)))
  expect_lt(abs(m$average[[1]]$theta - th_mean)/sqrt(th_v), 0.5)
  unlink("th_cv_after", recursive = TRUE)
  ilike::MCMC(r, algorithm = "sample", results_name = "th_cv_after", seed = 1, initial_values = m$average)
  x = ilike::load_mcmc_output("th_cv_after")$Value
  expect_lt(abs(mean(x) - th_mean)/sqrt(th_v), 0.15)
  expect_lt(abs(var(x)/th_v - 1), 0.15)
})

# (P, C571) adapt = precondition(until = iterations(n), source = gradients | draws): a diagonal mass learnt over the
# warm-up and fixed: Var(x)/(-Cov(x, g)) (Stein's identity: the variance at stationarity, the local curvature before)
# or the draws' variances; adapt = [a, b] gives one move several adaptors.
test_that("precondition: the mass learnt from gradients; MALA and the thermostat; several adaptors; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "th_pc"), recursive = TRUE), add = TRUE)
  run = function(move, iterations, extra = character(0)) {
    writeLines(c("model {", "  theta[1] ~ norm(0, 1)", "  theta[2] ~ norm(0, 100)", "}", extra, "algorithm a {", paste0("  move m = ", move),
                 paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("th_pc", recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = "th_pc", seed = 1, initial_values = list(list(theta = c(0, 0))))
    list(x = ilike::load_mcmc_output("th_pc"), a = ilike::load_mcmc_adaptation("th_pc"))
  }
  # sds 1 and 100: plain SGLD at a step for the narrow coordinate leaves the wide one nearly still (measured: its
  # variance 4% of the posterior's, ESS 11 of 20000); the slope of the gradient on the position gives the mass
  # (1, 10000) however little the warm-up moved, then the variance ratio 1.12 (SGLD's bias at this step: 1.17 for the
  # narrow coordinate) and ESS 3235; source = draws, from that unmixed warm-up, 0.82 and ESS 44
  r = run("unadjusted(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = precondition(until = iterations(500)))", 600)
  mass = r$a$final$Value[match(c("mass_theta_1", "mass_theta_2"), r$a$final$Parameter)]
  expect_equal(mass, c(1, 10000), tolerance = 1e-6)
  expect_equal(r$a$final$Value[r$a$final$Parameter == "precondition.adaptation_stopped_at"], 500)
  r = run("unadjusted(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = precondition(source = draws, until = iterations(500)))", 600)
  expect_true(all(r$a$final$Value[grepl("^mass", r$a$final$Parameter)] > 0))
  # the refusals
  expect_error(run("unadjusted(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = precondition())", 5), "needs until = iterations")
  expect_error(run("unadjusted(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = precondition(source = moments, until = iterations(5)))", 5), "source is gradients")
  expect_error(run("metropolis(norm_rw(theta, 1), adapt = precondition(until = iterations(5)))", 5), "applies to")
  expect_error(run("unadjusted(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = [precondition(until = iterations(5)), scale()])", 5), "for unadjusted moves")
  skip_on_cran()
  # MALA and the thermostat with the learnt mass (measured: variance ratios 0.995 and 1.006, ESS 7121 and 4492)
  for (move in c("metropolis_hastings(langevin(theta, [[1, 0], [0, 1]], 1), adapt = precondition(until = iterations(2000)))",
                 "unadjusted(adaptive_langevin(theta, step = 0.5), adapt = precondition(until = iterations(2000)))"))
  {
    x = run(move, 22000)$x
    x = x[x$Iteration > 2000, ]
    expect_lt(abs(var(x$Value[x$Dimension == 2])/1e4 - 1), 0.1)
  }
  # minibatches with control variates and the preconditioner together, from a mass 8 times too small (measured:
  # the mass learnt 0.00162 against the posterior variance 0.0016; ESS 1118 against 138 with control variates alone)
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(g, "th_pc_both"), recursive = TRUE), add = TRUE)
  writeLines(c(th_big, "algorithm a {", "  move m = unadjusted(langevin(theta, [[0.0002]], 0.1, subsample = 50), adapt = [control_variate(centre = start), precondition(until = iterations(1000))])",
               "  termination = iterations(41000)", "}"), g)
  unlink("th_pc_both", recursive = TRUE)
  ilike::MCMC(ilike::compile(g), results_name = "th_pc_both", seed = 1, initial_values = list(list(theta = th_mean)))
  x = ilike::load_mcmc_output("th_pc_both")$Value[-(1:1000)]
  expect_lt(abs(mean(x) - th_mean)/sqrt(th_v), 0.15)
  expect_lt(abs(var(x)/th_v - 1), 0.15)
  a = ilike::load_mcmc_adaptation("th_pc_both")$final
  expect_equal(a$Value[a$Parameter == "mass_theta_1"], th_v, tolerance = 0.1)
})

# (P, C571; the owner's guard and non-Gaussian check, 2026-12-13) a coordinate the warm-up never moved keeps its mass;
# on a heavy-tailed posterior the slope estimate is the local curvature before mixing and the variance after
test_that("precondition: a coordinate the warm-up did not move keeps its mass; a heavy-tailed posterior", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "th_pc_t"), recursive = TRUE), add = TRUE)
  run = function(move, iterations) {
    writeLines(c("model {", "  theta[1] ~ norm(0, 1)", "  theta[2] ~ t(5, 0, 10)", "}", "algorithm a {", paste0("  move m = ", move),
                 paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("th_pc_t", recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = "th_pc_t", seed = 1, initial_values = list(list(theta = c(0, 0))))
    a = ilike::load_mcmc_adaptation("th_pc_t")$final
    list(x = ilike::load_mcmc_output("th_pc_t"), mass = a$Value[match(c("mass_theta_1", "mass_theta_2"), a$Parameter)])
  }
  # MALA with a step so large that every proposal is rejected: no coordinate moves, so the mass stays (1, 1)
  r = run("metropolis_hastings(langevin(theta, [[1, 0], [0, 1]], 1000000), adapt = precondition(until = iterations(200)))", 300)
  expect_equal(r$mass, c(1, 1))
  skip_on_cran()
  # t on 5 degrees of freedom with scale 10: variance 166.7, curvature at the mode 1/83.3. Measured with MALA: after a
  # warm-up of 20,000 the mass 151 (Stein's identity: the variance), variance 162, ESS 13,145 of 60,000; after 500,
  # 369 (the tails flatten the gradient, and few points), variance 165, ESS 26,469; without it ESS 48
  r = run("metropolis_hastings(langevin(theta, [[1, 0], [0, 1]], 1), adapt = precondition(until = iterations(20000)))", 80000)
  expect_equal(r$mass[2], 500/3, tolerance = 0.2)
  x = r$x[(r$x$Iteration > 20000) & (r$x$Dimension == 2), "Value"]
  expect_equal(var(x), 500/3, tolerance = 0.15)
})

# (L2, C577) precondition(dense = true): M = (-Cov(x, g))^-1 Var(x), Sigma itself for a Gaussian
test_that("precondition(dense = true): the full mass on a correlated Gaussian", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "th_pc_dense"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  theta ~ mvnorm([0, 0], [[1, 0.99], [0.99, 1]])", "}", "algorithm a {",
               "  move m = metropolis_hastings(langevin(theta, [[1, 0], [0, 1]], 0.5), adapt = precondition(dense = true, until = iterations(500)))",
               "  termination = iterations(600)", "}"), f)
  unlink("th_pc_dense", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "th_pc_dense", seed = 1, initial_values = list(list(theta = c(0, 0))))
  a = ilike::load_mcmc_adaptation("th_pc_dense")$final
  # (measured: exactly (1, 1, 0.99); then the ESS along the ridge 3304 of 20,000 against 40 with the diagonal mass)
  expect_equal(a$Value[match(c("mass_theta_1", "mass_theta_2", "mass_theta_1_2"), a$Parameter)], c(1, 1, 0.99), tolerance = 1e-6)
})

# (C588, SH) move m = unadjusted(sghmc(x, step = h, friction = C, noise = B, integrator = baoab | euler)) (Chen, Fox &
# Guestrin 2014): the thermostat's kernel with the friction fixed at C and the added noise 2 (C - B)
test_that("sghmc: the noise compensated by B; uncompensated, the variance is inflated; baoab against euler; refusals", {
  r = th_run("unadjusted(sghmc(theta, step = 0.2, friction = 1))", "sh_short", 300, diagnostics = TRUE)
  expect_true(all(r$d$xi == 1)) # (the friction is fixed)
  expect_error(th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = 2))", "sh_refused", 5), "below the friction C")
  expect_error(th_run("unadjusted(sghmc(theta, step = 0.1, integrator = pad))", "sh_refused", 5), "baoab or euler")
  expect_error(th_run("metropolis_hastings(sghmc(theta, step = 0.1))", "sh_refused", 5), "sghmc")
  skip_on_cran()
  # gradient noise s = 3 at h = 0.1: B = h s^2/2 = 0.45 restores the variance 1; with B = 0 it is (2C + h s^2)/(2C) = 1.45
  # (measured: 0.981 and 1.424; exact gradients, baoab 1.006 and 1.010, euler 1.057 and 1.021 at h = 0.4 and 0.2)
  expect_lt(abs(th_var(th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = 0.45, gradient_noise = 3))", "sh_b", 60000)) - 1), 0.06)
  expect_gt(th_var(th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, gradient_noise = 3))", "sh_no_b", 60000)), 1.3)
  baoab = th_var(th_run("unadjusted(sghmc(theta, step = 0.4, friction = 1))", "sh_baoab", 60000))
  euler = th_var(th_run("unadjusted(sghmc(theta, step = 0.4, friction = 1, integrator = euler))", "sh_euler", 60000))
  expect_lt(abs(baoab - 1), 0.03)
  expect_gt(euler - 1, 0.03)
})

# (C589) sghmc(…, noise = estimate): B estimated as the run goes, from two independent half-minibatches at each step
test_that("sghmc(noise = estimate): the running estimate of B, as a diagnostic; the posterior with minibatches", {
  r = th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = estimate, gradient_noise = 3))", "sh_est_short", 300, diagnostics = TRUE)
  expect_true("noise" %in% names(r$d))
  expect_error(th_run("unadjusted(sghmc(theta, step = 0.1, noise = guess))", "sh_refused", 5), "noise = estimate")
  skip_on_cran()
  # gradient noise s = 3 at h = 0.1 (B = 0.45) (measured: B 0.4514 after 60,000 iterations, variance 0.980)
  r = th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = estimate, gradient_noise = 3))", "sh_est", 60000, diagnostics = TRUE)
  expect_equal(tail(r$d$noise, 1), 0.45, tolerance = 0.05)
  expect_lt(abs(th_var(r$x) - 1), 0.06)
  # minibatches of 50 of 1000 terms (measured, 40,000 iterations: the variance 1.88 times the posterior's with B = 0,
  # 0.977 times with noise = estimate, B 0.959)
  x = th_big_run(paste0("unadjusted(sghmc(theta, step = 0.1, friction = 1, mass = [[", th_v, "]], subsample = 50, noise = estimate))"), "sh_big", 40000)
  expect_lt(abs(var(x[-(1:1000)])/th_v - 1), 0.1)
  expect_lt(abs(mean(x[-(1:1000)]) - th_mean)/sqrt(th_v), 0.1)
})

# (Z6, dev/algorithms/optimisation.md) sghmc(…, noise = estimate) with gradient = zeroth_order(…, repeats = b):
# B from the spread of the b directions' estimates. Here g = -theta (d = 3) and the central Gaussian estimate
# is (g'u) u: element i has variance |g|^2 + g_i^2, so B = (h/2) (4/3) E|g|^2 / b = 0.05 * (4/3) * 3/4 = 0.05.
test_that("sghmc(noise = estimate) with a zeroth-order gradient: B from the directions' spread", {
  r = th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = estimate, gradient = zeroth_order(mu = 0.1, repeats = 4, factors = all)))",
             "sh_zo_short", 300, diagnostics = TRUE)
  expect_gt(tail(r$d$noise, 1), 0)
  skip_on_cran()
  r = th_run("unadjusted(sghmc(theta, step = 0.1, friction = 1, noise = estimate, gradient = zeroth_order(mu = 0.1, repeats = 4, factors = all)))",
             "sh_zo", 40000, diagnostics = TRUE)
  expect_equal(tail(r$d$noise, 1), 0.05, tolerance = 0.1)
  expect_lt(abs(th_var(r$x) - 1), 0.08)
})

# (TE, dev/algorithms/optimisation.md) minibatches on a transformed scale: sghmc's two half-minibatches (noise = estimate)
# are each mapped by the transform's gradient map. y[j] ~ N(0, s), s ~ gamma(2, 1), on log(s): the posterior of s has mean
# 1.7954 and sd 0.4250 (quadrature); measured 1.7967, 0.4288
test_that("sghmc(noise = estimate) with minibatches on log(s) targets the posterior", {
  skip_on_cran()
  y = local({ set.seed(3); round(rnorm(10, 1.5, 1), 4) })
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "te_sghmc"), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 1)", "  for (j in 1:10) y[j] ~ norm(0, s)", "}",
               "algorithm a {", "  move m = unadjusted(sghmc(s, step = 0.02, friction = 1, noise = estimate, subsample = 4), transform = [log(s)])",
               "  termination = iterations(100000)", "}"), f)
  unlink("te_sghmc", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "te_sghmc", seed = 1, initial_values = list(list(s = 1)))
  x = ilike::load_mcmc_output("te_sghmc")$Value[-(1:2000)]
  expect_lt(abs(mean(x) - 1.7954), 0.03)
  expect_lt(abs(sd(x) - 0.4250), 0.03)
})

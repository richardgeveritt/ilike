# Hug and Hop (Ludkin & Sherlock, arXiv:1907.13570; dev/algorithms/mcmc-kernels.md
# V1): hug(…), hmc's kernel with bounce steps (C498).

# a Gaussian N(0, S) in dimension d, as a prior with no data; theta starts at x0
hug_gaussian_run = function(S, move, name, x0, iterations = 300)
{
  d = nrow(S)
  text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(signif(r, 10), collapse = ", "), "]")), collapse = ", "), "]")
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("model {", paste0("  theta ~ mvnorm([", paste(rep(0, d), collapse = ", "), "], ", text(S), ")"), "}",
               "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = x0)))
  o = ilike::load_mcmc_output(name)
  sapply(1:d, function(k) o$Value[o$Dimension == k])
}

test_that("hug follows a contour of the target: x' S^-1 x stays nearly constant, and almost every proposal is accepted", {
  # (the paper's Section 2.6: on such a target hug alone is not ergodic)
  d = 8
  set.seed(1)
  A = matrix(rnorm(d*d), d)/sqrt(d)
  S = crossprod(A) + diag(d)*0.5
  x0 = seq(-1, 1, length = d)
  level = function(theta) apply(theta, 1, function(x) sum(x*solve(S, x)))
  # isotropic velocity: the contours of N(0, S) are ellipsoids, the reflections plain
  theta = hug_gaussian_run(S, "metropolis_hastings(hug(theta, step = 0.05, steps = 10))", "hug_contour", x0)
  expect_lt(max(abs(level(theta) - sum(x0*solve(S, x0)))), 0.05)
  expect_gt(mean(rowSums(abs(diff(theta))) > 0), 0.95)
  # preconditioned by mass = S: reflections in S's metric, larger steps
  text = paste0("[", paste(apply(S, 1, function(r) paste0("[", paste(signif(r, 10), collapse = ", "), "]")), collapse = ", "), "]")
  theta = hug_gaussian_run(S, paste0("metropolis_hastings(hug(theta, step = 0.2, steps = 10, mass = ", text, "))"), "hug_contour", x0)
  expect_lt(max(abs(level(theta) - sum(x0*solve(S, x0)))), 0.05)
  expect_gt(mean(rowSums(abs(diff(theta))) > 0), 0.95)
  # and it moves far along the contour
  expect_gt(max(abs(theta[nrow(theta), ] - x0)), 0.5)
})

test_that("hug's options: length and steps, jitter = 0, and its refusals", {
  S = diag(3)
  run = function(move) hug_gaussian_run(S, move, "hug_options", c(1, 0.5, -0.2), iterations = 50)
  expect_identical(run("metropolis_hastings(hug(theta, step = 0.1, length = 0.5))"),
                   run("metropolis_hastings(hug(theta, step = 0.1, steps = 5))"))
  expect_identical(run("metropolis_hastings(hug(theta, step = 0.1, steps = 5, jitter = 0))"),
                   run("metropolis_hastings(hug(theta, step = 0.1, steps = 5))"))
  expect_false(identical(run("metropolis_hastings(hug(theta, step = 0.1, steps = 5, jitter = 0.2))"),
                         run("metropolis_hastings(hug(theta, step = 0.1, steps = 5))")))
  # hug is not hmc: the same settings give another chain
  expect_false(identical(run("metropolis_hastings(hug(theta, step = 0.1, steps = 5))"),
                         run("metropolis_hastings(hmc(theta, step = 0.1, steps = 5))")))
  expect_error(run("unadjusted(hug(theta, step = 0.1, steps = 5))"))
  expect_error(run("metropolis(hug(theta, step = 0.1, steps = 5))"))
  expect_error(run("metropolis_hastings(hug(theta, step = 0.1, steps = 5, length = 1))"), "one of them")
})

test_that("hug with a random walk targets the posterior; dual averaging tunes hug's step", {
  # (hug alone keeps to a contour: a second move changes the level, as Hop will)
  skip_on_cran()
  model = hmc_smooth()
  both = hmc_run(model, paste0("metropolis_hastings(hug(theta, step = 0.3, steps = 8, jitter = 0.2, mass = ", model$covariance, "))\n",
                               "  move m2 = metropolis(mvnorm_rw(theta, ", model$covariance, ", 0.5))"), "hug_rw", iterations = 6000)
  expect_posterior(model, both$theta)
  adapted = hmc_run(model, paste0("metropolis_hastings(hug(theta, step = 0.01, steps = 8), adapt = dual_averaging(until = iterations(1000)))\n",
                                  "  move m2 = metropolis(mvnorm_rw(theta, ", model$covariance, ", 0.5))"), "hug_dual", iterations = 4000)
  expect_posterior(model, adapted$theta)
})

test_that("hug is refused by pretune and gaussian(step_scale)", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hug_refused"), recursive = TRUE), add = TRUE)
  run = function(move) {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
                 "algorithm smc {", paste0("  move m = ", move), "  termination = iterations(2)",
                 "  sequence = annealing(power, [0, 0.5, 1])", "}"), f)
    unlink("hug_refused", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hug_refused", number_of_particles = 50, seed = 1)
  }
  expect_error(run("metropolis_hastings(hug(theta, step = 0.1, steps = 3), smc_adapt = pretune(max_steps = 10))"), "not ilike::hug")
  expect_error(run("metropolis_hastings(hug(theta, step = 0.1, steps = 3), smc_adapt = gaussian(step_scale = 1))"), "hmc and ilike::nuts only")
  # gaussian() and esjd are available
  expect_true(is.finite(run("metropolis_hastings(hug(theta, step = 0.1, steps = 3), smc_adapt = [gaussian(), esjd(step = [0.05, 0.5])])")))
})

# hop(…) (C499): the Gaussian jump between contours

test_that("hop's refusals", {
  S = diag(3)
  run = function(move) hug_gaussian_run(S, move, "hop_refused", c(1, 0.5, -0.2), iterations = 20)
  expect_error(run("metropolis(hop(theta, lambda = 1, kappa = 0.5))"))
  expect_error(run("unadjusted(hop(theta, lambda = 1, kappa = 0.5))"))
  # am adapts its Sigma, scaled_am its Sigma and lambda (C500)
  expect_equal(ncol(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5), adapt = am())")), 3)
  expect_equal(ncol(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5), adapt = scaled_am())")), 3)
})

test_that("hop targets the posterior, alone and with hug", {
  skip_on_cran()
  model = hmc_smooth()
  alone = hmc_run(model, paste0("metropolis_hastings(hop(theta, lambda = 2, kappa = 0.5, cov = ", model$covariance, "))"),
                  "hop_alone", iterations = 20000)
  expect_posterior(model, alone$theta, burn = 2000)
  both = hmc_run(model, paste0("metropolis_hastings(hug(theta, step = 0.3, steps = 8, jitter = 0.2, mass = ", model$covariance, "))\n",
                               "  move m2 = metropolis_hastings(hop(theta, lambda = 2, kappa = 0.5, cov = ", model$covariance, "))"),
                 "hug_and_hop", iterations = 6000)
  expect_posterior(model, both$theta)
})

test_that("hop reaches and samples a light-tailed target from far in the tail", {
  # (the paper's Theorem 3: hop is geometrically ergodic on exp(-|x|^4/4))
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hop_light"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  theta ~ norm(0, 100)", "  factor light += -0.25 * theta^4", "}",
               "algorithm mcmc {", "  move m = metropolis_hastings(hop(theta, lambda = 2, kappa = 0.5))",
               "  termination = iterations(20000)", "}"), f)
  unlink("hop_light", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "hop_light", seed = 1, initial_values = list(list(theta = 6)))
  theta = ilike::load_mcmc_output("hop_light")$Value
  density = function(x) exp(-0.25*x^4 - 0.5*(x/100)^2)
  z = integrate(density, -Inf, Inf)$value
  second = integrate(function(x) x^2*density(x), -Inf, Inf)$value/z
  # it leaves the tail within the burn-in: from log pi = -324 at theta = 6, each
  # accepted step changes log pi by about lambda (Theorem 2's scaling), so a few
  # hundred steps (482 with this seed)
  expect_lt(min(which(abs(theta) < 2)), 2000)
  expect_lt(abs(mean(theta[-(1:2000)])), 0.05)
  expect_equal(mean(theta[-(1:2000)]^2), second, tolerance = 0.05)
})

test_that("SMC with hug and hop moves gives the evidence", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hug_hop_smc"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
               "algorithm smc {", "  move m1 = metropolis_hastings(hug(theta, step = 0.2, steps = 5))",
               "  move m2 = metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), f)
  unlink("hug_hop_smc", recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hug_hop_smc", number_of_particles = 2000, seed = 1)
  expect_lt(abs(z - dnorm(1, 0, sqrt(1.25), log = TRUE)), 0.05)
})

test_that("scale() tunes hop's lambda towards 0.4 * 2 Phi(-kappa/2) by default, and the posterior is kept", {
  # (C500: lambda is hop's scale; the paper's Cauchit study puts the best
  # lambda where the rate is a third to a half of the plateau 2 Phi(-kappa/2))
  skip_on_cran()
  model = hmc_smooth()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hop_scale"), recursive = TRUE), add = TRUE)
  writeLines(c(model$lines[seq_len(grep("^algorithm", model$lines) - 1)], "algorithm mcmc {",
               paste0("  move m = metropolis_hastings(hop(theta, lambda = 0.5, kappa = 0.5, cov = ", model$covariance, "), adapt = scale())"),
               "  termination = iterations(20000)", "}"), f)
  unlink("hop_scale", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "hop_scale", seed = 1, initial_values = list(list(theta = rep(0, model$K))))
  o = ilike::load_mcmc_output("hop_scale")
  theta = sapply(1:model$K, function(k) o$Value[o$Dimension == k])
  expect_posterior(model, theta, burn = 2000)
  accepted = mean(rowSums(abs(diff(theta[-(1:5000), ]))) > 0)
  expect_equal(accepted, 0.4*2*pnorm(-0.25), tolerance = 0.15)
  # lambda moved away from its start
  final = ilike::load_mcmc_adaptation("hop_scale")$final
  expect_gt(abs(sqrt(final$Value[final$Parameter == "theta.scale"]) - 0.5), 0.1)
})

test_that("esjd(scale) tunes hop's lambda per particle in SMC, and gaussian(c) is refused for hop", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hop_esjd"), recursive = TRUE), add = TRUE)
  run = function(move, particles = 50) {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
                 "algorithm smc {", paste0("  move m = ", move), "  termination = iterations(5)",
                 "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), f)
    unlink("hop_esjd", recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hop_esjd", number_of_particles = particles, seed = 1)
  }
  expect_error(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5), smc_adapt = gaussian(c = 1))"), "hop's lambda")
  # a fixed multiplier m is hop with lambda m
  expect_identical(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5), smc_adapt = esjd(scale = [2, 2]))"),
                   run("metropolis_hastings(hop(theta, lambda = 2, kappa = 0.5))"))
  skip_on_cran()
  z = run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5), smc_adapt = esjd(scale = [0.2, 5]))", particles = 2000)
  expect_lt(abs(z - dnorm(1, 0, sqrt(1.25), log = TRUE)), 0.05)
})

# metric = hessian (C504): HugHess and HopHess, Sigma(x) from the Hessian

hessian_run = function(lines, move, name, start, iterations = 300)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(start))
  o = ilike::load_mcmc_output(name)
  d = max(o$Dimension)
  sapply(1:d, function(k) o$Value[o$Dimension == k])
}

test_that("hug with metric = hessian follows a contour of a badly scaled normal, with large steps", {
  # theta[k] ~ N(0, s_k^2), s from 0.1 to 10: Sigma(x) = diag(s^2), the reflections in its metric
  s = c(0.1, 0.5, 2, 10)
  lines = c(paste0("data { sd = [", paste(s, collapse = ", "), "] }"), "model {", "  for (k in 1:4) theta[k] ~ norm(0, sd[k])", "}")
  x0 = c(0.05, -0.4, 1, 6)
  theta = hessian_run(lines, "metropolis_hastings(hug(theta, step = 0.3, steps = 10, metric = hessian))", "hug_hess", list(theta = x0))
  level = function(th) apply(th, 1, function(x) sum((x/s)^2))
  expect_lt(max(abs(level(theta) - sum((x0/s)^2))), 0.02)
  expect_gt(mean(rowSums(abs(diff(theta))) > 0), 0.95)
  expect_gt(abs(theta[nrow(theta), 4] - x0[4]), 1)
})

test_that("hug and hop with metric = hessian target a banana-shaped posterior, whose Hessian changes sign", {
  skip_on_cran()
  # theta[1] ~ N(0, 1), theta[2] ~ N(theta[1]^2, 0.5^2): E theta[2] = 1, Var theta[2] = 0.25 + 2
  lines = c("model {", "  theta[1] ~ norm(0, 1)", "  theta[2] ~ norm(theta[1]^2, 0.5)", "}")
  # (Sigma(x) changes fast where the Hessian changes sign, so some trajectories' log q terms are large:
  # counted as divergent, about 5% here, and warned of)
  # (2026-12-11, nightly CI on ubuntu: var(theta[2]) 2.62 against 2.25 +- 12%. Monte Carlo error, not bias: the
  # effective sample size is about 1,000, and over 12 seeds var(theta[2]) was 2.20 +- 0.27 (sd), so 12% was one sd;
  # each platform's floating point gives the fixed seed a different chain. 150,000-iteration runs agree with the
  # exact moments (var(theta[2]) 2.218 +- 0.033). Hence a symmetric start, half the iterations, and statistics with
  # small variance: theta[2] - theta[1]^2 is exactly N(0, 0.25), independent of theta[1]; over 20 seeds at this length
  # the sds were 0.054 (mean theta[1]), 0.068 (var theta[1]), 0.016 and 0.0097 (the residual's mean and variance);
  # the bounds are about 3.7-3.9 sds)
  theta = suppressWarnings(hessian_run(lines, paste0("metropolis_hastings(hug(theta, step = 0.25, steps = 6, jitter = 0.2, metric = hessian))\n",
                                    "  move m2 = metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5, metric = hessian))"),
                      "hughop_hess", list(theta = c(0, 0)), iterations = 15000))
  theta = theta[-(1:1000), ]
  residual = theta[, 2] - theta[, 1]^2
  expect_lt(abs(mean(theta[, 1])), 0.2)
  expect_equal(var(theta[, 1]), 1, tolerance = 0.25)
  expect_lt(abs(mean(residual)), 0.06)
  expect_equal(var(residual), 0.25, tolerance = 0.15)
})

test_that("metric = hessian on the log scale: the transform's second-order chain rule", {
  skip_on_cran()
  # s ~ gamma(1, 1) times s^2 e^-s: gamma(3, 2), mean 1.5, variance 0.75 (as statements, so with
  # generated second derivatives; hug moves on log s by default, transform = auto)
  lines = c("model {", "  s ~ gamma(1, 1)", "  factor f += 2 * log(s) - s", "}")
  hop = hessian_run(lines, "metropolis_hastings(hop(s, lambda = 1, kappa = 0.5, metric = hessian), transform = [log(s)])",
                    "hop_hess_log", list(s = 1), iterations = 20000)[-(1:1000), 1]
  expect_equal(mean(hop), 1.5, tolerance = 0.05)
  expect_equal(var(hop), 0.75, tolerance = 0.1)
  both = hessian_run(lines, paste0("metropolis_hastings(hug(s, step = 0.3, steps = 5, metric = hessian))\n",
                                   "  move m2 = metropolis_hastings(hop(s, lambda = 1, kappa = 0.5, metric = hessian), transform = [log(s)])"),
                     "hughop_hess_log", list(s = 1), iterations = 20000)[-(1:1000), 1]
  expect_equal(mean(both), 1.5, tolerance = 0.05)
  expect_equal(var(both), 0.75, tolerance = 0.1)
})

test_that("SMC with hug and hop with metric = hessian gives the evidence (annealed Hessians)", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hess_smc"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
               "algorithm smc {", "  move m1 = metropolis_hastings(hug(theta, step = 0.3, steps = 5, metric = hessian))",
               "  move m2 = metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5, metric = hessian))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), f)
  unlink("hess_smc", recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hess_smc", number_of_particles = 2000, seed = 1)
  expect_lt(abs(z - dnorm(1, 0, sqrt(1.25), log = TRUE)), 0.05)
})

test_that("metric = hessian is refused where it cannot be used", {
  lines = c("model {", "  for (k in 1:2) theta[k] ~ norm(0, 1)", "}")
  run = function(move) hessian_run(lines, move, "hess_refused", list(theta = c(0.1, 0.2)), iterations = 5)
  expect_error(run("metropolis_hastings(hug(theta, step = 0.1, steps = 3, metric = hessian, mass = [[1, 0], [0, 1]]))"), "give no mass")
  expect_error(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5, metric = hessian, cov = [[1, 0], [0, 1]]))"), "give no cov")
  expect_error(run("metropolis_hastings(hop(theta, lambda = 1, kappa = 0.5, metric = hessian), adapt = am())"), "no covariance to adapt")
  expect_error(run("metropolis_hastings(hug(theta, step = 0.1, steps = 3, metric = other))"), "metric is global or hessian")
  # (a model with no second derivatives: an mvnorm covariance that reads a parameter)
  mv = c("data { obs = [0.4, -0.3] }", "model {", "  theta ~ mvnorm([0, 0], [[1, 0.5], [0.5, 1]])", "  s ~ gamma(2, 1)",
         "  obs ~ mvnorm(theta, [[s, 0], [0, s]])", "}")
  expect_error(hessian_run(mv, "metropolis_hastings(hug(theta, step = 0.1, steps = 3, metric = hessian))", "hess_refused",
                           list(theta = c(0.1, 0.2), s = 1.5), iterations = 5), "Second derivatives")
  # (C506: mvnorm statements, and a built-in Gaussian prior, now have them)
  mv = c("model {", "  theta ~ mvnorm([0, 0], [[1, 0.5], [0.5, 1]])", "}")
  expect_equal(dim(hessian_run(mv, "metropolis_hastings(hug(theta, step = 0.1, steps = 3, metric = hessian))", "hess_mvnorm",
                               list(theta = c(0.1, 0.2)), iterations = 5)), c(5, 2))
})

# (C542, mcmc-kernels.md L4) extra chances for hug, as hmc's (C518): after a rejected trajectory, more bounces from
# its end against the same uniform
test_that("hug with extra chances targets the posterior and accepts more often; refused with metric = hessian", {
  model = hmc_smooth()
  expect_error(hmc_run(model, "metropolis_hastings(hug(theta, step = 0.3, steps = 4, metric = hessian, chances = 2))", "hug_chances", iterations = 5),
               "not available")
  skip_on_cran()
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  rw = paste0("\n  move m2 = metropolis(mvnorm_rw(theta, ", model$covariance, ", 0.5))")
  plain = hmc_run(model, paste0("metropolis_hastings(hug(theta, step = 0.6, steps = 8, mass = ", model$covariance, "))", rw), "hug_plain", iterations = 6000)
  more = hmc_run(model, paste0("metropolis_hastings(hug(theta, step = 0.6, steps = 8, mass = ", model$covariance, ", chances = 3))", rw), "hug_more", iterations = 6000)
  expect_posterior(model, more$theta)
  expect_gt(moved(more$theta), moved(plain$theta) - 0.01)
})

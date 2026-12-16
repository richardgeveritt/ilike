# pgd(…, weights = ratio) (ML4, dev/algorithms/optimisation.md; SMCs-LVM, arXiv-2501.15896v2): the population is
# reweighted by p_theta'(x, y)/p_theta(x, y) when theta moves, each step shortened so that the conditional ESS of
# the whole increment stays at least cess (default 0.5), optionally with the likelihood annealed alongside
# (sequence = annealing(power, …), held at power 1 once there). The first particles are drawn from the prior with
# theta given (theta_0), and the SMC's running normalising-constant estimate, with log p(theta_0) added, is then
# log p(y | theta) + log p(theta) at each step's theta (ML4b).

# x[j] ~ N(mu, 1), y[j] ~ N(x[j], 1), mu ~ N(0, 10^2): y[j] ~ N(mu, 2)
ratio_y = c(0.5, -1.2, 2.3, 0.1, 1.7)
ratio_exact = sum(ratio_y)/2/(length(ratio_y)/2 + 1/100)
ratio_log_objective = function(mu) sum(dnorm(ratio_y, mu, sqrt(2), log = TRUE)) + dnorm(mu, 0, 10, log = TRUE)
ratio_file = function(section_lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 10)", "  for (j in 1:5) x[j] ~ norm(mu, 1)",
               "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}", "algorithm fit {", section_lines, "}"), f)
  f
}

test_that("pgd weights = ratio: short runs, with and without annealing; refusals", {
  gibbs = "  for (j in 1:5) move m = gibbs(x[j])"
  r = ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 15, weights = ratio)", "  particles = 20")))
  expect_equal(r$algorithms$fit$pgd$weights, "ratio")
  expect_equal(r$algorithms$fit$pgd$cess, 0.5)
  a = ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_equal(names(a$path), c("step", "gain", "mu", "log_evidence", "fraction"))
  expect_equal(nrow(a$path), 16)
  # each step is at most the gain's (rate 1), shortened by the cap
  expect_true(all(a$path$gain[-1] <= 1 & a$path$gain[-1] >= 0))
  # from mu = -3 the first step (EM's size) would leave the conditional ESS below half: it is shortened
  expect_lt(a$path$gain[2], 1)
  expect_equal(a$path$gain[-1], a$path$fraction[-1])
  expect_true(all(is.finite(a$path$log_evidence)))
  expect_equal(a$objective, a$path$log_evidence[16])
  expect_identical(ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)$path, a$path)

  # annealed alongside: the power column, reaching 1 and staying there
  s = ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 15, weights = ratio(cess = 0.3), information = 0)",
                                  "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  particles = 20")))
  expect_true(isTRUE(s$algorithms$fit$pgd$own_sequence))
  b = ilike::maximise(s, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_equal(names(b$path), c("step", "gain", "mu", "log_evidence", "fraction", "power"))
  expect_equal(nrow(b$path), 16)
  expect_true(all(diff(b$path$power) >= 0))
  expect_equal(b$path$power[16], 1)
  expect_null(b$standard_errors)
  # too few steps for the annealing to reach power 1: a warning
  w = ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 2, weights = ratio, information = 0)",
                                  "  sequence = annealing(power, [0, 1])", "  target = cess(0.999)", "  particles = 20")))
  expect_warning(ilike::maximise(w, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1), "tempered likelihood")

  # the example file compiles
  example = ilike::compile(system.file("extdata", "lang_pgd_ratio.ilike", package = "ilike"))
  expect_equal(example$algorithms$continuation$pgd$weights, "ratio")
  expect_equal(example$algorithms$local$pgd$weights, "none")

  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 5, weights = ratio, noise = true)"))),
               "noise = true is not available with weights = ratio")
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 5, weights = ratio(cess = 1))"))),
               "c is a number between 0 and 1")
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 5, weights = all)"))),
               "weights = none")
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 5)", "  sequence = annealing(power, [0, 1])"))),
               "with weights = ratio, sequence = annealing")
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 5, weights = ratio)", "  target = cess(0.9)"))),
               "which is not given")
  # (ML4c) saem with ratio weights and annealing: the gain column stays the averaging's, the fraction column shows
  # the cap
  v = ilike::compile(ratio_file(c(gibbs, "  move t = saem(mu, iterations = 15, burnin = 10, weights = ratio, information = 0)",
                                  "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  particles = 20")))
  expect_equal(v$algorithms$fit$saem$weights, "ratio")
  d = suppressWarnings(ilike::maximise(v, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1))
  expect_equal(names(d$path), c("step", "gain", "mu", "log_evidence", "fraction", "power"))
  expect_equal(d$path$gain[2:11], rep(1, 10))
  expect_true(all(d$path$fraction[-1] >= 0 & d$path$fraction[-1] <= 1))
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = saem(mu, iterations = 5)", "  sequence = annealing(power, [0, 1])"))),
               "with weights = ratio, sequence = annealing")
  expect_error(ilike::compile(ratio_file(c(gibbs, "  move t = saem(mu, iterations = 5, weights = all)"))), "saem: weights = none")
})

test_that("pgd weights = ratio: the mode, and the log objective along the path", {
  skip_on_cran()
  gibbs = "  for (j in 1:5) move m = gibbs(x[j])"
  r = ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 300, decay = 0.3, weights = ratio)",
                                  "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  particles = 200")))
  a = ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_lt(abs(a$average[[1]]$mu - ratio_exact), 0.03)
  expect_lt(abs(a$standard_errors[["mu"]] - 1/sqrt(length(ratio_y)/2 + 1/100)), 0.05)
  # the running estimate against log p(y | mu) + log p(mu), with annealing from mu = -3, at every row at power 1
  # (over seeds 1-2 within 0.03 at N = 2000; at N = 200 it is 0.2 to 0.4 low, the product estimator's bias). Without
  # annealing the first generation is one importance step from p(x | mu = -3) to the posterior, whose log-weights
  # have a standard deviation of about 8 here: the estimate was still about 2 low at N = 10000 (a constant along the
  # path), so that case is not checked
  u = ilike::compile(ratio_file(c(gibbs, "  move t = pgd(mu, iterations = 40, decay = 0.3, weights = ratio, information = 0)",
                                  "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  particles = 2000")))
  b = ilike::maximise(u, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  at_one = which(b$path$power == 1)
  gap = b$path$log_evidence[at_one] - sapply(b$path$mu[at_one], ratio_log_objective)
  expect_gt(diff(range(b$path$mu)), 3)
  expect_lt(max(abs(gap)), 0.1)
  expect_lt(abs(b$objective - ratio_log_objective(b$path$mu[nrow(b$path)])), 0.1)
})

test_that("pgd weights = ratio with annealing finds the highest of several maxima (Gaetan & Yao's example)", {
  skip_on_cran()
  file = system.file("extdata", "lang_pgd_ratio.ilike", package = "ilike")
  y = c(-20, 1, 2, 3)
  log_objective = function(theta) sum(-(0.525 + 0.5)*log(0.025 + (y - theta)^2/2)) + dnorm(theta, 0, 100, log = TRUE)
  best = optimize(log_objective, c(1.5, 2.5), maximum = TRUE, tol = 1e-10)$maximum
  local = optimize(log_objective, c(0.8, 1.4), maximum = TRUE, tol = 1e-10)$maximum
  r = ilike::compile(file)
  a = ilike::maximise(r, algorithm = "continuation", initial_values = list(list(theta = 0)), seed = 1)
  expect_lt(abs(a$average[[1]]$theta - best), 0.02)
  # without the reweighting and the annealing (as EM) the steps end at the local maximum
  b = ilike::maximise(r, algorithm = "local", initial_values = list(list(theta = 0)), seed = 1)
  expect_lt(abs(b$average[[1]]$theta - local), 0.05)
  # SAEM, the same: annealed with ratio weights it finds the highest maximum, plain it stops at the local one
  s1 = ilike::maximise(r, algorithm = "saem_continuation", initial_values = list(list(theta = 0)), seed = 1)
  expect_lt(abs(s1$average[[1]]$theta - best), 0.02)
  s2 = ilike::maximise(r, algorithm = "saem_local", initial_values = list(list(theta = 0)), seed = 1)
  expect_lt(abs(s2$average[[1]]$theta - local), 0.05)
})

# (C896) objective = likelihood with ratio weights: the weights' change with mu's prior is taken off at each step,
# so the running estimate is log p(y | mu) (no constant added). On a tight prior, mu ~ N(0, 0.5^2), so that the
# prior's part is large along the path (log p(mu = -3) = -18); with seeds 1-2 the gap at the rows at power 1 was
# within 0.035 for pgd and saem, and the objective -8.19 to -8.24 against log p(y | 0.68) = -8.22
test_that("pgd weights = ratio with objective = likelihood: the log likelihood along the path", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 0.5)", "  for (j in 1:5) x[j] ~ norm(mu, 1)",
               "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}", "algorithm fit {", "  for (j in 1:5) move m = gibbs(x[j])",
               "  move t = pgd(mu, iterations = 40, decay = 0.3, weights = ratio, information = 0, objective = likelihood)",
               "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  particles = 2000", "}"), f)
  b = ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  at_one = which(b$path$power == 1)
  gap = b$path$log_evidence[at_one] - sapply(b$path$mu[at_one], function(mu) sum(dnorm(ratio_y, mu, sqrt(2), log = TRUE)))
  expect_gt(diff(range(b$path$mu[at_one])), 0.5)
  expect_lt(max(abs(gap)), 0.1)
  expect_equal(b$objective, sum(dnorm(ratio_y, mean(ratio_y), sqrt(2), log = TRUE)), tolerance = 0.01)
})

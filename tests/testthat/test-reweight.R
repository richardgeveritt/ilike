# reweight() and leave_out(): reusing a posterior sample by importance weighting, with k-hat as the guard
# (dev/algorithms/generalised-bayes.md GB-20). Most tests use exact draws from a conjugate posterior, given as a
# Markov chain's loaded output, so no sampler runs and the answers are known.

rw_y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6, 0.2, 1.4)
rw_file = function(y = rw_y, rate = 1, algorithms = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)",
               "  for (i in 1:length(y)) y[i] ~ norm(mu, 1)", paste0("  rate y = ", rate), "}", algorithms), f)
  f
}
# the power posterior of mu ~ N(0, 2^2), y_i ~ N(mu, 1), the likelihood to the power w and the prior to alpha
rw_exact = function(y, w = 1, alpha = 1)
{
  precision = w * length(y) + alpha / 4
  list(mean = w * sum(y) / precision, sd = 1 / sqrt(precision))
}
# draws given as a Markov chain's output in the long format
rw_chain = function(mu)
  data.frame(ExternalIndex = 1, Time = 0, Iteration = seq_along(mu), Chain = 1, ParameterName = "mu", Dimension = 1, Value = mu)
rw_draws = function(n = 4000, y = rw_y, w = 1, seed = 1)
{
  set.seed(seed)
  e = rw_exact(y, w)
  rnorm(n, e$mean, e$sd)
}

test_that("reweight: refusals, and no change gives the sample back", {
  f = rw_file()
  sample = rw_chain(rw_draws(200))
  expect_error(ilike::reweight(sample, f, list(rate = 0.5)), "needs the factor")
  expect_error(ilike::reweight(sample, f, list(rate = -1), factor = "y"), "positive")
  expect_error(ilike::reweight(sample, f, list(power = 2)), "change is")
  expect_error(ilike::reweight(sample, f, list(rate = 0.5), factor = "nope"), "reweight: no factor called")
  expect_error(ilike::reweight(data.frame(a = 1), f, list(prior_power = 2)), "long format")
  same = ilike::reweight(sample, f, list(rate = 1), factor = "y")
  expect_true(is.na(same$cases$khat))
  expect_true(same$cases$reliable)
  expect_equal(as.numeric(same$log_weights), rep(-log(200), 200), tolerance = 1e-12)
  # a function of the point is the same change as the rate's, written by hand
  by_hand = ilike::reweight(sample, f, function(p) -0.5 * sum(dnorm(rw_y, p$mu, 1, log = TRUE)))
  half = ilike::reweight(sample, f, list(rate = 0.5), factor = "y")
  expect_equal(by_hand$log_weights[, 1], half$log_weights[, 1], tolerance = 1e-10)
  expect_equal(by_hand$cases$khat, half$cases$khat, tolerance = 1e-10)
})

test_that("reweight: rates, prior powers and added data against the exact posteriors; a far rate is flagged", {
  f = rw_file()
  sample = rw_chain(rw_draws())
  rates = c(0.7, 1.4, 40, 0.05, 20000)
  out = ilike::reweight(sample, f, list(rate = rates), factor = "y")
  # near rates, and a much larger one (rate 40: the new posterior is narrower and inside the sample, so the weights
  # are bounded, k-hat is below 0, and the estimates hold)
  for (j in 1:3)
  {
    e = rw_exact(rw_y, rates[j])
    expect_equal(out$cases$mean_mu[j], e$mean, tolerance = 0.03)
    expect_equal(out$cases$sd_mu[j], e$sd, tolerance = 0.05)
  }
  # a much smaller rate: the new posterior is wider than the sample, the weights' tail is heavy (k-hat above 0.7) and
  # the estimates are wrong; and a rate so large that a few points carry the weight
  expect_identical(out$cases$reliable, c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_gt(out$cases$khat[4], 0.7)
  expect_gt(abs(out$cases$sd_mu[4] - rw_exact(rw_y, 0.05)$sd), 0.3)
  expect_lt(out$cases$ess[5], 100)
  # the factor's compiled rate is read: from rate 2, the factor's value is halved to reach rate 1
  doubled = ilike::reweight(rw_chain(rw_draws(w = 2)), rw_file(rate = 2), list(rate = 1), factor = "y")
  expect_equal(doubled$cases$mean_mu, rw_exact(rw_y)$mean, tolerance = 0.03)
  # the prior to a power (strong data: a weak prior matters little)
  powered = ilike::reweight(sample, f, list(prior_power = c(0.5, 4)))
  for (j in 1:2)
    expect_equal(powered$cases$mean_mu[j], rw_exact(rw_y, alpha = c(0.5, 4)[j])$mean, tolerance = 0.03)
  # two observations added
  added = ilike::reweight(sample, f, list(add = list(y = c(1.8, 0.5))), factor = "y")
  e = rw_exact(c(rw_y, 1.8, 0.5))
  expect_equal(added$cases$mean_mu, e$mean, tolerance = 0.03)
  expect_equal(added$cases$sd_mu, e$sd, tolerance = 0.05)
  # smoothing keeps the raw weights' k-hat
  smoothed = ilike::reweight(sample, f, list(rate = rates), factor = "y", smoothing = "pareto")
  expect_identical(smoothed$cases$khat, out$cases$khat)
  expect_equal(smoothed$cases$mean_mu[1:2], out$cases$mean_mu[1:2], tolerance = 0.02)
})

test_that("reweight: a weighted sample keeps its weights", {
  f = rw_file()
  e = rw_exact(rw_y)
  set.seed(2)
  mu = rnorm(4000, e$mean, 2 * e$sd)
  log_w = dnorm(mu, e$mean, e$sd, log = TRUE) - dnorm(mu, e$mean, 2 * e$sd, log = TRUE)
  sample = data.frame(ExternalIndex = 1, Target = 1, Iteration = 1, Particle = seq_along(mu), LogWeight = log_w,
                      ParameterName = "mu", Dimension = 1, Value = mu)
  out = ilike::reweight(sample, f, list(rate = 0.7), factor = "y")
  expect_equal(out$cases$mean_mu, rw_exact(rw_y, 0.7)$mean, tolerance = 0.03)
  expect_equal(out$cases$sd_mu, rw_exact(rw_y, 0.7)$sd, tolerance = 0.05)
  expect_true(out$cases$reliable)
})

test_that("leave_out: one row and folds against the exact predictives; an outlier is flagged", {
  y = c(rw_y, 9)
  f = rw_file(y)
  sample = rw_chain(rw_draws(y = y))
  exact_row = function(keep, i) { e = rw_exact(y[keep]); dnorm(y[i], e$mean, sqrt(1 + e$sd^2), log = TRUE) }
  out = ilike::leave_out(sample, f, "y")
  exact = sapply(seq_along(y), function(i) exact_row(-i, i))
  ordinary = seq_along(rw_y)
  expect_equal(out$pointwise$elpd[ordinary], exact[ordinary], tolerance = 0.02)
  expect_true(all(out$pointwise$reliable[ordinary]))
  expect_identical(out$unreliable, length(y))
  expect_equal(out$elpd, sum(out$pointwise$elpd))
  # the terms of the statements and the factor at one row at a time agree
  rows = ilike::leave_out(sample, f, "y", data = list(y = y))
  expect_equal(rows$pointwise$elpd, out$pointwise$elpd, tolerance = 1e-10)
  # folds on the data without the outlier
  g = rw_file()
  plain = rw_chain(rw_draws())
  cv = ilike::leave_out(plain, g, "y", folds = 4, split = "contiguous")
  expect_equal(cv$assignment, rep(1:4, each = 2))
  exact_fold = sapply(1:4, function(k) { held = which(cv$assignment == k); e = rw_exact(rw_y[-held])
    sum(dnorm(rw_y[held], e$mean, sqrt(1 + e$sd^2), log = TRUE)) })
  expect_equal(cv$pointwise$elpd, exact_fold, tolerance = 0.03)
  expect_error(ilike::leave_out(plain, g, "y", folds = 2, split = "forward"), "tune_rate")
  expect_error(ilike::leave_out(plain, g, "y", folds = 9), "from 2 to")
  expect_error(ilike::leave_out(plain, g, "y", split = "contiguous"), "give folds as well")
})

test_that("leave_out on a pro factor: the mixture over the copies, against R", {
  f = tempfile(fileext = ".ilike")
  y = c(0.1, 0.9, 2.2, -0.3)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)",
               "  for (i in 1:length(y)) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, rate = 3)", "}"), f)
  set.seed(3)
  mu = matrix(rnorm(400, 0.8, 0.6), 2)
  sample = data.frame(ExternalIndex = 1, Time = 0, Iteration = rep(1:200, each = 2), Chain = 1, ParameterName = "mu",
                      Dimension = rep(1:2, 200), Value = as.numeric(mu))
  # the pro factor's terms are each observation's rate x log mixture; one row at a time gives the same
  out = ilike::leave_out(sample, f, "f")
  rows = ilike::leave_out(sample, f, "f", data = list(y = y))
  expect_equal(rows$pointwise$elpd, out$pointwise$elpd, tolerance = 1e-10)
  log_mix = sapply(y, function(v) log(colMeans(dnorm(v, mu, 1))))   # 200 x 4
  expected = sapply(seq_along(y), function(i) {
    lw = -3 * log_mix[, i]; w = exp(lw - max(lw)); w = w / sum(w)
    log(sum(w * exp(log_mix[, i])))
  })
  expect_equal(out$pointwise$elpd, expected, tolerance = 1e-8)
})

test_that("reweight and leave_out read a run's output folder: MCMC and SMC", {
  skip_on_cran()
  f = rw_file(algorithms = c("algorithm mcmc {", "  move = metropolis(norm_rw(mu, 0.6))", "  termination = iterations(20000)", "}",
                             "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.5), smc_adapt = gaussian(2.38))",
                             "  sequence = annealing(power, [0, 1], factors = [y])", "  particles = 4000", "}"))
  r = ilike::compile(f)
  folder = file.path(tempdir(), "rw_mcmc")
  unlink(folder, recursive = TRUE)
  ilike::MCMC(r, algorithm = "mcmc", results_name = "rw_mcmc", results_path = tempdir(), seed = 1, progress = FALSE)
  chain = ilike::reweight(folder, r, list(rate = 0.7), factor = "y", burn_in = 500)
  e = rw_exact(rw_y, 0.7)
  expect_equal(chain$cases$mean_mu, e$mean, tolerance = 0.05)
  expect_equal(chain$cases$sd_mu, e$sd, tolerance = 0.08)
  expect_true(chain$cases$reliable)
  folder = file.path(tempdir(), "rw_smc")
  unlink(folder, recursive = TRUE)
  suppressMessages(utils::capture.output(
    ilike::SMC_with_MCMC(r, algorithm = "smc", results_name = "rw_smc", results_path = tempdir(), seed = 1, progress = FALSE)))
  particles = ilike::reweight(folder, r, list(rate = 0.7), factor = "y")
  expect_equal(particles$cases$mean_mu, e$mean, tolerance = 0.05)
  expect_equal(particles$cases$sd_mu, e$sd, tolerance = 0.08)
  loo = ilike::leave_out(folder, r, "y")
  exact = sapply(seq_along(rw_y), function(i) { x = rw_exact(rw_y[-i]); dnorm(rw_y[i], x$mean, sqrt(1 + x$sd^2), log = TRUE) })
  expect_equal(loo$pointwise$elpd, exact, tolerance = 0.03)
})

# An estimated likelihood is estimated again at each point with the same random
# numbers, whose errors do not average out: a wrong posterior was called reliable
# (mean 1.01, sd 0.51 for 1.14, 0.62, with 100 points). A scoring rule's error
# falls with its simulations, so it stays, with a message.
test_that("reweight and leave_out refuse an estimate of a likelihood; prior_power, an exact integral and scoring rules stay", {
  file = function(integrate) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 1.5 }", "model {", "  mu ~ norm(0, 1)", integrate, "  u ~ norm(0.5*mu, 1)", "  y ~ norm(u, 0.5)", "}"), f)
    f
  }
  set.seed(1)
  # the posterior: precision 1 + 0.25/1.25, mean (0.5*1.5/1.25)/1.2
  sample = rw_chain(rnorm(2000, 0.5, sqrt(1/1.2)))
  estimated = suppressMessages(ilike::compile(file("  integrate u with is(points = 5)")))
  expect_error(ilike::reweight(sample, estimated, list(rate = 2), factor = "u"), "is an estimate of a likelihood", fixed = TRUE)
  expect_error(ilike::leave_out(sample, estimated, "u", data = list(y = 1.5)), "is an estimate of a likelihood", fixed = TRUE)
  expect_error(ilike::reweight(sample, estimated, list(prior_power = 2)), NA)
  exact = suppressMessages(ilike::compile(file("  integrate u with laplace()")))
  z = ilike::reweight(sample, exact, list(rate = 2), factor = "u")$cases
  # at rate 2: precision 1.4, mean (2*0.5*1.5/1.25)/1.4
  expect_equal(z$mean_mu, 1.2/1.4, tolerance = 0.05)
  expect_equal(z$sd_mu, 1/sqrt(1.4), tolerance = 0.05)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  mu ~ norm(0, 1)", "  factor s = sbi(energy_score(10), simulate = cpp::sim, data = y)", "}", "cpp {",
               "Data sim(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", arma::mat(1, 1, arma::fill::value(rnorm(rng, p[\"mu\"][0], 1.0)))); }", "}"), f)
  expect_message(ilike::reweight(sample, ilike::compile(f), list(rate = 2), factor = "s"), "is computed by simulation", fixed = TRUE)
})

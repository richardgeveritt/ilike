# (dev/algorithms/smc.md P7) the Pareto k-hat diagnostic of importance
# weights (Vehtari et al., "Pareto smoothed importance sampling", JMLR 2024):
# the C++ fit against an R transcription of the paper's reference code,
# against weights with a known tail, and as load_smc_output's ParetoK column.

# The paper's reference code (Zhang & Stephens' estimator with the weakly
# informative prior), written out in R as a check on the C++.
pareto_k_reference = function(log_weights)
{
  lw = log_weights[is.finite(log_weights)]
  S = length(lw)
  M = ceiling(min(0.2*S, 3*sqrt(S)))
  lw = sort(lw, decreasing = TRUE)
  x = sort(exp(lw[1:M] - lw[1]) - exp(lw[M + 1] - lw[1]))
  n = length(x)
  m = 30 + floor(sqrt(n))
  x_star = x[floor(n/4 + 0.5)]
  theta = 1/x[n] + (1 - sqrt(m/(seq_len(m) - 0.5)))/3/x_star
  l_theta = n*vapply(theta, function(t) { k = mean(log1p(-t*x)); log(-t/k) - k - 1 }, numeric(1))
  w = exp(l_theta - max(l_theta))
  theta_hat = sum(theta*w)/sum(w)
  k = mean(log1p(-theta_hat*x))
  (n*k + 0.5*10)/(n + 10)
}

test_that("Pareto k-hat: the C++ fit agrees with the reference code", {
  set.seed(1)
  cases = list(rnorm(37), rnorm(100, sd = 2), -log(runif(1000))*0.6, rlnorm(500), rt(4000, 3))
  for (lw in cases)
    expect_equal(ilike:::do_pareto_k_hat(lw), pareto_k_reference(lw), tolerance = 1e-10)
  # weights of zero (log -inf) are left out
  lw = c(cases[[2]], rep(-Inf, 20))
  expect_equal(ilike:::do_pareto_k_hat(lw), pareto_k_reference(cases[[2]]), tolerance = 1e-10)
  # the scale of the weights does not matter
  expect_equal(ilike:::do_pareto_k_hat(cases[[3]] + 50), ilike:::do_pareto_k_hat(cases[[3]]), tolerance = 1e-10)
})

test_that("Pareto k-hat: the tail index of exact Pareto weights, and the edge cases", {
  set.seed(2)
  # w = U^(-k) has a Pareto tail with shape k. One fit's standard error is
  # about (1 + k)/sqrt(M), M = 425 tail weights of 20,000 (0.08 at k = 0.7):
  # the mean of 20 fits is within 4 standard errors of k
  for (k in c(0.3, 0.7, 1.2))
  {
    fits = replicate(20, ilike:::do_pareto_k_hat(-k*log(runif(20000))))
    expect_lt(abs(mean(fits) - k), 4*(1 + k)/sqrt(425*20))
  }
  # bounded weights: a negative shape
  expect_lt(ilike:::do_pareto_k_hat(log(runif(20000))), 0)
  # equal weights have no tail; too few weights, NaN or +inf give NaN
  expect_equal(ilike:::do_pareto_k_hat(rep(-3, 100)), -Inf)
  expect_true(is.nan(ilike:::do_pareto_k_hat(rnorm(10))))
  expect_true(is.nan(ilike:::do_pareto_k_hat(c(rnorm(100), NaN))))
  expect_true(is.nan(ilike:::do_pareto_k_hat(c(rnorm(100), Inf))))
})

test_that("Pareto k-hat: load_smc_output's ParetoK column flags a proposal with too light a tail", {
  # prior N(0, 1) as the proposal; the tilt makes the target N(0, 5), so the
  # weights exp(0.4 x^2) have a Pareto tail with shape 0.8
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_heavy", "pareto_light"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  factor tilt += 0.4 * x^2", "}"), f)
  unlink("pareto_heavy", recursive = TRUE)
  ilike::IS(ilike::compile(f), results_name = "pareto_heavy", number_of_importance_points = 4000, seed = 1)
  o = ilike::load_smc_output("pareto_heavy", wide = TRUE)
  expect_true("ParetoK" %in% names(o))
  expect_equal(length(unique(o$ParetoK)), 1)
  expect_gt(o$ParetoK[1], 0.7)
  # a bounded likelihood: a light tail
  unlink("pareto_light", recursive = TRUE)
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(g), add = TRUE)
  writeLines(c("data {", "  y = 1", "}", "model {", "  x ~ norm(0, 1)", "  y ~ norm(x, 1)", "}"), g)
  ilike::IS(ilike::compile(g), results_name = "pareto_light", number_of_importance_points = 4000, seed = 1)
  o = ilike::load_smc_output("pareto_light", wide = TRUE)
  expect_lt(o$ParetoK[1], 0.5)
  # the long format keeps it as an index column
  expect_true("ParetoK" %in% names(ilike::ilike_pivot_longer(o)))
})

# (dev/algorithms/smc.md P7, stage 2) khat(c) as the SMC's criteria
pareto_smc_model = function(target, resampling, particles)
{
  set.seed(3)
  y = round(rnorm(20, 1.5, 1), 3)
  c("data {", paste0("  y = [", paste(y, collapse = ", "), "]"), "}",
    "model {", "  theta ~ norm(0, 10)", "  for (i in 1:20) y[i] ~ norm(theta, 1)", "}",
    "algorithm smc {", "  move m = metropolis(norm_rw(theta, 0.3), smc_adapt = gaussian(2.38))",
    "  termination = iterations(5)", "  sequence = annealing(power, [0, 1])",
    paste0("  target = ", target), paste0("  resampling = ", resampling), paste0("  particles = ", particles), "}")
}

test_that("khat(c): the next target is where the weights' k-hat is c, and the evidence is right", {
  # k-hat reads the weights accumulated since the last resampling, so the
  # target criterion is paired with resampling at every step: without it the
  # weights already sit at k-hat c after a step and the schedule stalls (the
  # owner's open question in dev/algorithms/smc.md P7: incremental weights,
  # as the CESS reads them, instead).
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_smc"), recursive = TRUE), add = TRUE)
  lines = pareto_smc_model("khat(0.5)", "ess(1)", 500)
  writeLines(lines, f)
  unlink("pareto_smc", recursive = TRUE)
  log_z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_smc", seed = 1)
  o = ilike::load_smc_output("pareto_smc", wide = TRUE)
  k = tapply(o$ParetoK, o$Target, function(x) x[1])
  n = length(k)
  # (the prior generation is not stored) every target before the last
  # (power 1) has k-hat 0.5, up to the bisection; at seed 1 there are two
  # (power 0.17, then 1, whose bounded Gaussian increment has k-hat -1.9)
  expect_gt(n, 1)
  expect_lt(max(abs(k[1:(n - 1)] - 0.5)), 0.01)
  expect_lte(k[n], 0.5 + 0.01)
  # the exact log evidence: y ~ N(0, I + 100 J); over seeds 1-5 the error
  # had sd 0.12, so 0.5 is about 4 sd
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", lines[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  expect_lt(abs(as.numeric(log_z) - exact), 0.5)
})

test_that("khat(c) needs at least 25 particles", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(pareto_smc_model("cess(0.5)", "khat(0.7)", 20), f)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(f), seed = 1), "khat\\(...\\) needs at least 25 particles")
})

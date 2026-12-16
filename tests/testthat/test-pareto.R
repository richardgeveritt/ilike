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
  # w = U^(-k) has a Pareto tail with shape k
  for (k in c(0.3, 0.7, 1.2))
    expect_equal(ilike:::do_pareto_k_hat(-k*log(runif(20000))), k, tolerance = 0.15)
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
  ilike::IS(ilike::compile(system.file("extdata", "lang_gaussian_posterior.ilike", package = "ilike")),
            results_name = "pareto_light", number_of_importance_points = 4000, seed = 1)
  o = ilike::load_smc_output("pareto_light", wide = TRUE)
  expect_lt(o$ParetoK[1], 0.5)
  # the long format keeps it as an index column
  expect_true("ParetoK" %in% names(ilike::ilike_pivot_longer(o)))
})

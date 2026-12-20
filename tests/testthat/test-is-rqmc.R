# (dev/algorithms/abc.md QM-A1) integrate u with is(…, random_numbers = rqmc):
# u's draw written by the lowering as a transform of standard normals, which
# the estimator takes from randomised Sobol' points. A Gaussian random-effects
# model, u_i ~ N(mu, 1), y_ij ~ N(u_i, 1), whose likelihood is exact.

rqmc_random_effects = function(G = 10, J = 3)
{
  set.seed(2); u = rnorm(G, 1, 1); Y = round(matrix(rnorm(G * J, rep(u, J), 1), G, J), 3)
  S = diag(J) + 1; Si = solve(S); ld = as.numeric(determinant(S)$modulus)
  lp = function(mu) dnorm(mu, 0, 10, log = TRUE) +
    sum(apply(Y, 1, function(y) { d = y - mu; -0.5 * (J * log(2 * pi) + ld + sum(d * (Si %*% d))) }))
  model = function(is, u_statement = "u[i] ~ norm(mu, 1)", algorithm = character(0))
    c(paste0("data { y = [", paste0("[", apply(Y, 1, paste, collapse = ", "), "]", collapse = ", "), "] }"),
      "model {", "  mu ~ norm(0, 10)", paste0("  for (i in 1:", G, ") ", u_statement),
      paste0("  for (i in 1:", G, ") for (j in 1:", J, ") y[i, j] ~ norm(u[i], 1)"), paste0("  integrate u with ", is), "}", algorithm)
  list(model = model, lp = lp)
}

test_that("quasi-random importance points: repeatable, the default unchanged, and the refusals", {
  re = rqmc_random_effects()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  at = list(mu = 1.1)
  for (by in c("whole", "element")) {
    writeLines(re$model(paste0("is(points = 32, by = ", by, ", random_numbers = rqmc)")), f)
    r = ilike::compile(f)
    a = ilike::evaluate_log(r, parameters = at, seed = 1)
    expect_identical(ilike::evaluate_log(r, parameters = at, seed = 1), a)
    expect_false(identical(ilike::evaluate_log(r, parameters = at, seed = 2), a))
    expect_equal(a, re$lp(1.1), tolerance = 0.05)
    writeLines(re$model(paste0("is(points = 32, by = ", by, ", random_numbers = rqmc(scramble = shift))")), f)
    expect_false(identical(ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1), a))
    writeLines(re$model(paste0("is(points = 32, by = ", by, ")")), f)
    d = ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1)
    writeLines(re$model(paste0("is(points = 32, by = ", by, ", random_numbers = independent)")), f)
    expect_identical(ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1), d)
  }
  writeLines(re$model("is(points = 20, by = element, random_numbers = rqmc)"), f)
  expect_message(ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1), "power of 2 (16 or 32)", fixed = TRUE)
  writeLines(re$model("is(points = 32, by = element, correlated = blocks(5), random_numbers = rqmc)"), f)
  expect_error(ilike::compile(f), "cannot also carry some of its random numbers", fixed = TRUE)
  writeLines(re$model("is(points = 32, random_numbers = rqmc)", u_statement = "u[i] ~ pois(3)"), f)
  expect_error(ilike::compile(f), "not for discrete distributions", fixed = TRUE)
  writeLines(re$model("smc(particles = 32, random_numbers = rqmc)"), f)
  expect_error(ilike::compile(f), "(is(…) only)", fixed = TRUE)
  writeLines(re$model("is(points = 32, random_numbers = rqmc(scramble = sobol))"), f)
  expect_error(ilike::compile(f), "owen (nested uniform scrambling, the default) or shift", fixed = TRUE)
  writeLines(re$model("is(points = 32, random_numbers = halton)"), f)
  expect_error(ilike::compile(f), "independent (the default) or randomised quasi-Monte Carlo", fixed = TRUE)
})

test_that("quasi-random importance points: unbiased, and far less variable", {
  skip_on_cran() # 800 estimates and two runs of 10,000 iterations
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "is_rqmc_output"), recursive = TRUE), add = TRUE)
  spread = function(re, is) {
    writeLines(re$model(is), f)
    suppressWarnings(ilike::estimate_variability(ilike::compile(f), parameters = list(mu = 1.1), replicates = 200, seed = 1))
  }
  # element by element with 50 groups (each group's average a one-dimensional
  # quasi-Monte Carlo estimate); the whole of u with 2 groups (the points'
  # dimension is u's size: measured 70 times less variable at 2 groups, 2.2
  # at 5, 1.2 at 10, so the whole form helps only for a small u)
  for (by in c("element", "whole")) {
    re = rqmc_random_effects(G = if (by == "element") 50 else 2)
    plain = spread(re, paste0("is(points = 64, by = ", by, ")"))
    rqmc = spread(re, paste0("is(points = 64, by = ", by, ", random_numbers = rqmc)"))
    # unbiased: the mean of the estimates over the exact likelihood is 1,
    # within three standard errors
    w = exp(rqmc$log_estimates - re$lp(1.1))
    expect_lt(abs(mean(w) - 1), 3 * sd(w) / sqrt(length(w)) + 1e-3)
    expect_lt(var(rqmc$log_estimates), var(plain$log_estimates) / 10)
  }
  re = rqmc_random_effects(G = 50)
  # in PMMH on mu: more proposals accepted than with independent points, and
  # the posterior
  grid = seq(0, 2.5, length = 2001); l = sapply(grid, re$lp); p = exp(l - max(l)); p = p / sum(p)
  m = sum(grid * p); s = sqrt(sum(grid^2 * p) - m^2)
  run = function(is) {
    writeLines(re$model(is, algorithm = c("algorithm mcmc {", "  move m = metropolis(norm_rw(mu, 0.15))", "  termination = iterations(10000)", "}")), f)
    unlink("is_rqmc_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "is_rqmc_output", seed = 1, initial_values = list(list(mu = 1)))
    o = ilike::load_mcmc_output("is_rqmc_output")
    o$Value[(o$ParameterName == "mu") & (o$Iteration > 500)]
  }
  plain = run("is(points = 16, by = element)")
  rqmc = run("is(points = 16, by = element, random_numbers = rqmc)")
  expect_gt(mean(diff(rqmc) != 0), 1.5 * mean(diff(plain) != 0))
  expect_equal(mean(rqmc), m, tolerance = 0.03)
  expect_equal(sd(rqmc), s, tolerance = 0.15)
})

# (abc.md QM-A1, the later extension) a gamma random effect, drawn by its
# quantile function: Poisson counts y_ij ~ Pois(u_i), u_i ~ Gamma(2, b), whose
# likelihood is exact (negative binomial)
test_that("quasi-random importance points by the inverse CDF: a gamma random effect, unbiased and less variable", {
  set.seed(3); G = 20; J = 3; u = rgamma(G, 2, 1); Y = matrix(rpois(G * J, rep(u, J)), G, J)
  lp = function(b) dgamma(b, 2, 1, log = TRUE) + sum(apply(Y, 1, function(y) {
    S = sum(y); 2 * log(b) + lgamma(2 + S) - lgamma(2) - sum(lgamma(y + 1)) - (2 + S) * log(b + J) }))
  f = tempfile(fileext = ".ilike"); on.exit(unlink(f), add = TRUE)
  model = function(is) c(paste0("data { y = [", paste0("[", apply(Y, 1, paste, collapse = ", "), "]", collapse = ", "), "] }"),
                         "model {", "  b ~ gamma(2, 1)", paste0("  for (i in 1:", G, ") u[i] ~ gamma(2, b)"),
                         paste0("  for (i in 1:", G, ") for (j in 1:", J, ") y[i, j] ~ pois(u[i])"), paste0("  integrate u with ", is), "}")
  writeLines(model("is(points = 64, by = element, random_numbers = rqmc)"), f)
  r = ilike::compile(f)
  expect_equal(ilike::evaluate_log(r, parameters = list(b = 1), seed = 1), lp(1), tolerance = 0.01)
  skip_on_cran() # 400 estimates
  spread = function(is) {
    writeLines(model(is), f)
    suppressWarnings(ilike::estimate_variability(ilike::compile(f), parameters = list(b = 1), replicates = 200, seed = 1))
  }
  plain = spread("is(points = 64, by = element)")
  rqmc = spread("is(points = 64, by = element, random_numbers = rqmc)")
  w = exp(rqmc$log_estimates - lp(1))
  expect_lt(abs(mean(w) - 1), 3 * sd(w) / sqrt(length(w)) + 1e-3)
  expect_lt(var(rqmc$log_estimates), var(plain$log_estimates) / 10)
})

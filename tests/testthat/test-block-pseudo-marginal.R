# (L10, dev/algorithms/unnormalised.md) integrate u with is(points = N,
# by = element [, correlated = blocks(K)]): the product over u's elements of
# per-element importance sampling estimates, and block pseudo-marginal
# (Tran, Kohn, Quiroz & Villani, arXiv 1603.02485): each proposal refreshes
# one block's random numbers. A Gaussian random-effects model,
# u_i ~ N(mu, 1), y_ij ~ N(u_i, 1), whose likelihood is exact.

random_effects = function(G = 50, J = 3)
{
  set.seed(2); u = rnorm(G, 1, 1); Y = round(matrix(rnorm(G * J, rep(u, J), 1), G, J), 3)
  S = diag(J) + 1; Si = solve(S); ld = as.numeric(determinant(S)$modulus)
  lp = function(mu) dnorm(mu, 0, 10, log = TRUE) +
    sum(apply(Y, 1, function(y) { d = y - mu; -0.5 * (J * log(2 * pi) + ld + sum(d * (Si %*% d))) }))
  model = function(is, algorithm = character(0))
    c(paste0("data { y = [", paste0("[", apply(Y, 1, paste, collapse = ", "), "]", collapse = ", "), "] }"),
      "model {", "  mu ~ norm(0, 10)", paste0("  for (i in 1:", G, ") u[i] ~ norm(mu, 1)"),
      paste0("  for (i in 1:", G, ") for (j in 1:", J, ") y[i, j] ~ norm(u[i], 1)"), paste0("  integrate u with ", is), "}", algorithm)
  list(model = model, lp = lp)
}

test_that("per-element importance sampling: refusals, and an unbiased estimate", {
  re = random_effects(G = 10)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(re$model("is(points = 20, correlated = blocks(5))"), f)
  expect_error(ilike::compile(f), "so it goes with by = element", fixed = TRUE)
  writeLines(re$model("is(points = 20, by = rows)"), f)
  expect_error(ilike::compile(f), "by = whole | element", fixed = TRUE)
  writeLines(re$model("is(points = 2000, by = element)"), f)
  r = suppressMessages(ilike::compile(f))
  # with 2,000 points each element's estimate is close to its integral
  expect_equal(ilike::evaluate_log(r, parameters = list(mu = 1.1), seed = 1), re$lp(1.1), tolerance = 0.01)
})

test_that("block pseudo-marginal: the posterior, and acceptance above fresh random numbers", {
  skip_on_cran() # two runs of 10,000 iterations
  re = random_effects()
  grid = seq(0, 2.5, length = 2001); l = sapply(grid, re$lp); w = exp(l - max(l)); w = w / sum(w)
  m = sum(grid * w); s = sqrt(sum(grid^2 * w) - m^2)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "block_pm_output"), recursive = TRUE), add = TRUE)
  run = function(is) {
    writeLines(re$model(is, c("algorithm mcmc {", "  move m = metropolis(norm_rw(mu, 0.15))", "  termination = iterations(10000)", "}")), f)
    unlink("block_pm_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "block_pm_output", seed = 1, initial_values = list(list(mu = 1)))
    o = ilike::load_mcmc_output("block_pm_output")
    o$Value[(o$ParameterName == "mu") & (o$Iteration > 500)]
  }
  fresh = run("is(points = 20, by = element)")
  blocks = run("is(points = 20, by = element, correlated = blocks(10))")
  expect_gt(mean(diff(blocks) != 0), 3 * mean(diff(fresh) != 0))
  expect_equal(mean(blocks), m, tolerance = 0.03)
  expect_equal(sd(blocks), s, tolerance = 0.15)
})

# (C539, dev/algorithms/mcmc-kernels.md Q1) proximal MALA (Pereyra 2016): langevin(x, cov, scale, prox = …), the
# proposal's mean prox_{lambda}^{g2}(x + (scale C/2) grad g1(x)), lambda = scale diag(C)/2, g2 the part of log pi the
# prox covers. Exact under metropolis_hastings whatever the prox (a Gaussian about a deterministic map of x).

px_run = function(lines, move, iterations, initial, name = "px", seed = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = seed, initial_values = list(initial))
  o = ilike::load_mcmc_output(name)
  o
}
px_values = function(o, variable, d) sapply(seq_len(d), function(k) o$Value[(o$Parameter == variable) & (o$Dimension == k)])

# a 1-D posterior: theta's prior laplace(0, 0.5) or unif(-1, 1), five N(theta, 1) points; its moments by quadrature
px_one = function(prior, y = c(0.8, 1.3, -0.2, 0.9, 0.4))
  c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", paste0("  theta ~ ", prior), "  for (i in 1:5) y[i] ~ norm(theta, 1)", "}")
px_quadrature = function(log_prior, y = c(0.8, 1.3, -0.2, 0.9, 0.4), lower = -6, upper = 6)
{
  t = seq(lower, upper, length.out = 200001)
  w = exp(log_prior(t) + sapply(t, function(s) sum(dnorm(y, s, 1, log = TRUE))) - 0)
  w = w/sum(w)
  m = sum(w*t)
  c(mean = m, sd = sqrt(sum(w*(t - m)^2)))
}

test_that("prox: refusals, and an identity prox gives MALA's chain", {
  lines = px_one("laplace(0, 0.5)")
  run = function(move, lines_in = lines) px_run(lines_in, move, 5, list(theta = 0.1))
  expect_error(run("metropolis_hastings(langevin(theta, [[1]], 0.5, prox = prior), transform = log)"), "transform")
  expect_error(run("metropolis_hastings(langevin(theta, [[1]], 0.5, prox = prior))", px_one("norm(0, 1)")), "no prior statement with a prox map")
  expect_error(run("metropolis_hastings(langevin(theta, [[1]], 0.5, prox = something))"), "prox = prior")
  expect_error(run("metropolis_hastings(langevin(theta, [[1]], 0.5, prox = user(cpp::ident, factors = [nothing])))",
                   c(lines, "cpp {", "arma::mat ident(const std::string &variable, const arma::mat &y, const arma::mat &lambda, const Parameters &p, const Data &d) { return y; }", "}")),
               "not the name of a factor")
  # a non-diagonal covariance (two dimensions)
  two = c("data { y = [0.5, 1] }", "model {", "  for (k in 1:2) b[k] ~ laplace(0, 1)", "  for (k in 1:2) y[k] ~ norm(b[k], 1)", "}")
  expect_error(px_run(two, "metropolis_hastings(langevin(b, [[1, 0.5], [0.5, 1]], 0.5, prox = prior))", 5, list(b = c(0, 0))), "diagonal")
  # the identity, covering nothing: exactly MALA
  ident = c(lines, "cpp {", "arma::mat ident(const std::string &variable, const arma::mat &y, const arma::mat &lambda, const Parameters &p, const Data &d) { return y; }", "}")
  a = px_values(px_run(ident, "metropolis_hastings(langevin(theta, [[1]], 0.5))", 200, list(theta = 0.1), "px_a"), "theta", 1)
  b = px_values(px_run(ident, "metropolis_hastings(langevin(theta, [[1]], 0.5, prox = user(cpp::ident)))", 200, list(theta = 0.1), "px_b"), "theta", 1)
  expect_identical(a, b)
})

test_that("proximal MALA has the posterior: a Laplace prior, a uniform prior (a projection), and an L1 regression", {
  skip_on_cran()
  # Laplace(0, 0.5) prior: P-MALA and P-ULA's MH version against quadrature
  q = px_quadrature(function(t) -abs(t)/0.5)
  z = px_values(px_run(px_one("laplace(0, 0.5)"), "metropolis_hastings(langevin(theta, [[1]], 0.6, prox = prior))", 40000, list(theta = 0.1)), "theta", 1)[-(1:1000)]
  expect_lt(abs(mean(z) - q["mean"])/q["sd"], 0.05)
  expect_lt(abs(sd(z)/q["sd"] - 1), 0.05)
  # unif(-1, 1) with the data's mean near 0.64 and a wide likelihood: the projection's mass at the edge is proposed often
  q = px_quadrature(function(t) ifelse(abs(t) <= 1, 0, -Inf), lower = -1, upper = 1)
  z = px_values(px_run(px_one("unif(-1, 1)"), "metropolis_hastings(langevin(theta, [[1]], 0.6, prox = prior))", 40000, list(theta = 0.1)), "theta", 1)[-(1:1000)]
  expect_lt(abs(mean(z) - q["mean"])/q["sd"], 0.05)
  expect_lt(abs(sd(z)/q["sd"] - 1), 0.05)
  # a 10-D L1-regularised regression (beta_j ~ laplace(0, 0.3)), against a long random walk
  set.seed(5)
  n = 40; d = 10
  X = matrix(rnorm(n*d), n, d)
  beta = c(1.5, -1, 0.5, rep(0, d - 3))
  y = round(drop(X %*% beta + rnorm(n)), 4)
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "]; X = [", paste0("[", apply(round(X, 4), 1, paste, collapse = ", "), "]", collapse = ", "), "] }"),
            "model {", paste0("  for (j in 1:", d, ") beta[j] ~ laplace(0, 0.3)"),
            paste0("  for (i in 1:", n, ") y[i] ~ norm(", paste0("X[i, ", 1:d, "]*beta[", 1:d, "]", collapse = " + "), ", 1)"), "}")
  start = list(beta = rep(0, d))
  reference = px_values(px_run(lines, paste0("metropolis(mvnorm_rw(beta, ", "[", paste0("[", apply(diag(d)*0.004, 1, paste, collapse = ", "), "]", collapse = ", "), "]))"),
                               400000, start, "px_ref"), "beta", d)[-(1:20000), ]
  z = px_values(px_run(lines, paste0("metropolis_hastings(langevin(beta, [", paste0("[", apply(diag(d), 1, paste, collapse = ", "), "]", collapse = ", "), "], 0.004, prox = prior))"),
                       40000, start, "px_l1"), "beta", d)[-(1:2000), ]
  s = apply(reference, 2, sd)
  expect_lt(max(abs(colMeans(z) - colMeans(reference))/s), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1)
})

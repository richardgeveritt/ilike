# Gradients of model statements (dev/plan.md I4e): code generated from each
# term, checked against finite differences, and used by gradient-based moves.

gradient_parameters = list(mu = 0.3, sigma = 0.8, a = 1.2, r = 0.7, q = 1.1, t = 0.4, p = 0.35,
                           v = c(0.2, -0.5), th = c(0.1, -0.4, 0.6))

gradient_errors = function(recipe, P)
{
  errors = c()
  for (name in names(P))
  {
    g = ilike:::evaluate_gradient_log(recipe, P, name)
    for (k in seq_along(P[[name]]))
    {
      h = 1e-5; Pp = P; Pm = P
      Pp[[name]][k] = Pp[[name]][k] + h
      Pm[[name]][k] = Pm[[name]][k] - h
      fd = (ilike::evaluate_log(recipe, parameters = Pp) - ilike::evaluate_log(recipe, parameters = Pm))/(2*h)
      errors = c(errors, abs(g[k] - fd)/(1 + abs(fd)))
    }
  }
  errors
}

test_that("gradients generated from model statements agree with finite differences", {
  skip_on_cran()
  file = system.file("extdata", "lang_model_gradients.ilike", package = "ilike")
  # every distribution (norm, lnorm, gamma, exp, unif, tnorm, beta, pois,
  # bern, binom, mvnorm) and function, nodes and += terms; plates
  expect_lt(max(gradient_errors(ilike::compile(file), gradient_parameters)), 1e-6)
  # and the factors evaluated whole
  old = options(ilike.plate_factors = FALSE)
  on.exit(options(old), add = TRUE)
  expect_lt(max(gradient_errors(ilike::compile(file), gradient_parameters)), 1e-6)
})

test_that("the gradients of several variables in one pass equal those taken one at a time", {
  skip_on_cran()
  # (dev/plan.md C204) a stacked name "a;b;c" asks each factor once for all
  # of its variables; nine variables use the set's hash index, three its
  # linear search; with plates off, the factors are asked one variable at a time
  file = system.file("extdata", "lang_model_gradients.ilike", package = "ilike")
  for (plates in c(TRUE, FALSE))
  {
    old = options(ilike.plate_factors = plates)
    recipe = ilike::compile(file)
    for (names in list(names(gradient_parameters), c("th", "mu", "v")))
    {
      one_at_a_time = unlist(lapply(names, function(name)
        as.vector(ilike:::evaluate_gradient_log(recipe, gradient_parameters, name))))
      stacked = as.vector(ilike:::evaluate_gradient_log(recipe, gradient_parameters, paste(names, collapse = ";")))
      expect_identical(stacked, one_at_a_time)
    }
    options(old)
  }
})

test_that("Langevin and Barker moves use the generated gradients", {
  skip_on_cran()
  y = c(1.2, 0.4, -0.3, 0.8, 2.1, 1.7); K = 6
  L = matrix(0, K, K)
  for (k in 1:(K - 1)) L[c(k, k + 1), c(k, k + 1)] = L[c(k, k + 1), c(k, k + 1)] + matrix(c(1, -1, -1, 1), 2)
  Q = diag(K)/100 + 2*L + diag(K)
  S = solve(Q)
  covariance = paste0("[", paste(apply(S, 1, function(r) paste0("[", paste(signif(r, 8), collapse = ", "), "]")), collapse = ", "), "]")
  lines = readLines(system.file("extdata", "lang_model_smooth.ilike", package = "ilike"))
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  for (proposal in c("langevin", "barker"))
  {
    writeLines(c(lines[seq_len(grep("^algorithm", lines) - 1)], "algorithm mcmc {",
                 paste0("  move m = metropolis_hastings(", proposal, "(theta, ", covariance, ", 0.8))"),
                 "  termination = iterations(20000)", "}"), f)
    name = paste0("gradient_", proposal)
    ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = rep(0, K))))
    o = ilike::load_mcmc_output(name)
    unlink(name, recursive = TRUE)
    theta = sapply(1:K, function(k) o$Value[o$Dimension == k & o$Iteration > 2000])
    expect_lt(max(abs(colMeans(theta) - solve(Q, y))/sqrt(diag(S))), 0.1)
    expect_equal(apply(theta, 2, sd), sqrt(diag(S)), tolerance = 0.05)
  }
})

test_that("generated and user-written gradients are added", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "gradient_mixed")), add = TRUE)
  writeLines(c("data { x = [1.3, 0.2, 0.9] }", "model {", "  theta ~ norm(0, 10)",
               "  factor lik = density(log = cpp::ll, gradient = cpp::gll)", "}", "cpp {",
               "double ll(const Parameters &p, const Data &d) { double s = 0; for (int i = 0; i < 3; ++i) s += dnorm(d[\"x\"][i], p[\"theta\"][0], 1.0); return s; }",
               "arma::mat gll(const std::string &variable, const Parameters &parameters, const Data &data) { arma::mat g(1, 1); g(0, 0) = arma::accu(data[\"x\"] - parameters[\"theta\"][0]); return g; }",
               "}", "algorithm mcmc { move m = metropolis_hastings(langevin(theta, 0.3, 1)); termination = iterations(20000) }"), f)
  recipe = ilike::compile(f)
  # the prior's generated gradient and the likelihood's own, at theta = 0.5
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, list(theta = 0.5), "theta")),
               -0.5/100 + sum(c(1.3, 0.2, 0.9) - 0.5), tolerance = 1e-12)
  on.exit(unlink("gradient_mixed", recursive = TRUE), add = TRUE)
  ilike::MCMC(recipe, results_name = "gradient_mixed", seed = 1, initial_values = list(list(theta = 0)))
  v = ilike::load_mcmc_output("gradient_mixed")$Value
  v = v[2001:length(v)]
  variance = 1/(3 + 1/100)
  expect_equal(mean(v), variance*2.4, tolerance = 0.05)
  expect_equal(sd(v), sqrt(variance), tolerance = 0.05)
})

test_that("gradients that are not available say so when asked for", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # a covariance that is a parameter
  writeLines(c("data { obs = [0.4, -0.3] }", "model {", "  v ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
               "  C ~ mvnorm([1, 0, 0, 1], [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])",
               "  obs ~ mvnorm(v, C)", "}"), f)
  recipe = ilike::compile(f)
  P = list(v = c(0.1, 0.2), C = matrix(c(1, 0.2, 0.2, 1), 2))
  expect_true(all(is.finite(ilike:::evaluate_gradient_log(recipe, P, "v"))))
  # (C232: the gradient with respect to a covariance that is a parameter is
  # now available) its diagonal elements against finite differences
  g = ilike:::evaluate_gradient_log(recipe, P, "C")
  for (k in c(1, 4))
  {
    h = 1e-6; Pp = P; Pm = P
    Pp$C[k] = Pp$C[k] + h; Pm$C[k] = Pm$C[k] - h
    expect_equal(g[k], (ilike::evaluate_log(recipe, parameters = Pp) - ilike::evaluate_log(recipe, parameters = Pm))/(2*h),
                 tolerance = 1e-5)
  }
  # an index that reads a parameter has no derivative through the index
  writeLines(c("data { y = 2.5 }", "model {", "  for (j in 1:3) mu[j] ~ norm(j, 0.1)",
               "  k ~ unif(1, 4)", "  y ~ norm(mu[k], 1)", "}"), f)
  recipe = ilike::compile(f)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, list(mu = c(1, 2, 3), k = 2.5), "k")), 0)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, list(mu = c(1, 2, 3), k = 2.5), "mu")),
               c(0, -(2 - 2)/0.01 + (2.5 - 2), -(3 - 3)/0.01), tolerance = 1e-12)
})

test_that("derivatives written from a distribution argument's value agree with finite differences", {
  # (C238) exp, expm1, inv_logit, ilogit, tanh and sqrt as a distribution's
  # argument: their derivatives are written from the argument's value
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.3, 1.4]; b = [1, 0]; X = [[1, 0.5], [1, -0.3]] }", "model {",
               "  a ~ norm(0, 1)", "  c ~ norm(0, 1)", "  for (j in 1:2) beta[j] ~ norm(0, 1)",
               "  y[1] ~ norm(tanh(a), exp(c))", "  y[2] ~ norm(expm1(a * c), sqrt(1 + c * c))",
               "  for (i in 1:2) b[i] ~ bern(inv_logit(sum(j in 1:2, X[i, j] * beta[j])))",
               "  factor extra += -0.5 * pow(ilogit(a - c), 2)", "}"), f)
  checked = ilike::check_gradient(ilike::compile(f), list(a = 0.4, c = -0.7, beta = c(0.2, -0.6)))
  expect_true(all(checked$error < 1e-6))
})

test_that("bern and binom with an inv_logit probability are exact for any eta: their value, gradient and Hessian (C515)", {
  # (log p and log(1 - p) from eta: p = inv_logit(eta) rounds to 1 above eta = 37, where log(1 - p) was -Inf)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [1, 0, 1, 0]; z = [2, 0, 5, 3]; n = [5, 5, 5, 5]; s = [1, -1, 0.5, 2] }", "model {", "  b ~ norm(0, 10)",
               "  for (i in 1:4) y[i] ~ bern(inv_logit(b * s[i]))", "  for (i in 1:4) z[i] ~ binom(n[i], ilogit(b * s[i] + 0.3))", "}"), f)
  model = ilike::compile(f)
  s = c(1, -1, 0.5, 2); y = c(1, 0, 1, 0); z = c(2, 0, 5, 3)
  log1p_exp = function(t) pmax(t, 0) + log1p(exp(-abs(t)))
  exact = function(b) dnorm(b, 0, 10, log = TRUE) + sum(y*(b*s) - log1p_exp(b*s)) +
    sum(lchoose(5, z) + z*(b*s + 0.3) - 5*log1p_exp(b*s + 0.3))
  gradient = function(b) -b/100 + sum((y - plogis(b*s))*s) + sum((z - 5*plogis(b*s + 0.3))*s)
  hessian = function(b) -1/100 - sum(plogis(b*s)*(1 - plogis(b*s))*s^2) - sum(5*plogis(b*s + 0.3)*(1 - plogis(b*s + 0.3))*s^2)
  for (b in c(0.7, 20, 60))
  {
    expect_equal(ilike::evaluate_log(model, parameters = list(b = b)), exact(b), tolerance = 1e-10)
    expect_equal(drop(ilike:::evaluate_gradient_log(model, list(b = b), "b")), gradient(b), tolerance = 1e-10)
    expect_equal(drop(ilike:::evaluate_hessian_log(model, list(b = b), "b")), hessian(b), tolerance = 1e-8)
  }
})

# (C2940) a success of probability 1 that happened (0/0 before)
test_that("the gradients of bern and binom are finite where the probability is 0 or 1", {
  f = withr::local_tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1, 0, 1]; n = [3, 0, 2]; t = [0, 1, 2] }", "model {", "  a ~ unif(0, 1)", "  for (i in 1:3) y[i] ~ bern(a^t[i])",
               "  for (i in 1:3) n[i] ~ binom(3, 1 - (1 - a)^(3 - n[i]))", "}"), f)
  r = ilike::compile(f)
  # (binom: n = 3 has probability 1 - (1 - a)^0 = 0, density 0: left to the next line)
  expect_identical(ilike::evaluate_log(r, parameters = list(a = 0.4)), -Inf)
  writeLines(c("data { y = [1, 0, 1]; n = [3, 0, 2]; t = [0, 1, 2] }", "model {", "  a ~ unif(0, 1)", "  for (i in 1:3) y[i] ~ bern(a^t[i])",
               "  for (i in 1:3) n[i] ~ binom(3, a^(3 - n[i]))", "}"), f)
  r = ilike::compile(f)
  g = ilike::check_gradient(r, list(a = 0.4))
  expect_equal(g$gradient, -1/0.6 + 2/0.4 + (-3*3*0.4^2/(1 - 0.4^3)) + (2/0.4 - 1/0.6), tolerance = 1e-10)
  expect_lt(abs(g$error), 1e-6)
})

# (C3120) the covariance of mvnorm and mvt in a loop over rows is inverted once
# while it is the same: two such statements, and one whose covariance changes
# with the row, at points with other covariances, in parallel too
test_that("mvnorm and mvt over the rows of a matrix: densities, gradients, and parallel moves", {
  set.seed(1)
  X = matrix(round(rnorm(24), 2), 12)
  g = rep(1:3, 4); u = seq(1, 2, length.out = 12)
  f = withr::local_tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { X = [", paste(apply(X, 1, function(r) paste0("[", r[1], ", ", r[2], "]")), collapse = ", "), "]; Y = [[1, 2], [0, 1], [2, 2]]; g = [",
                      paste(g, collapse = ", "), "]; u = [", paste(u, collapse = ", "), "] }"), "model {",
               "  for (d in 1:2) m[d] ~ norm(0, 1)", "  s ~ gamma(2, 1)", "  S ~ invwishart(5, [[1, 0], [0, 1]])", "  for (h in 1:3) b[h, ] ~ mvnorm(m, S)",
               "  for (i in 1:12) X[i, ] ~ mvnorm(b[g[i], ], [[s, 0.3], [0.3, 1]])", "  for (i in 1:3) Y[i, ] ~ mvt(4, m, S)",
               "  for (i in 1:12) factor f += 0 * u[i]", "}", "algorithm a {", "  sequence = annealing(power, [0, 0.5, 1])",
               "  move v = metropolis_hastings(hmc([m, s, b], step = 0.05, steps = 5), transform = auto)", "}"), f)
  r = ilike::compile(f)
  normal = function(x, m, S) -log(2*pi) - log(det(S))/2 - sum((x - m)*solve(S, x - m))/2
  t4 = function(x, m, S) lgamma(3) - lgamma(2) - log(4*pi) - log(det(S))/2 - 3*log1p(sum((x - m)*solve(S, x - m))/4)
  Y = rbind(c(1, 2), c(0, 1), c(2, 2))
  value = function(p) sum(dnorm(p$m, log = TRUE)) + dgamma(p$s, 2, 1, log = TRUE) + 
    (-5*log(2) - (log(pi)/2 + lgamma(2.5) + lgamma(2)) - 4*log(det(p$S)) - sum(diag(solve(p$S)))/2) + sum(apply(p$b, 1, normal, p$m, p$S)) +
    sum(sapply(1:12, function(i) normal(X[i, ], p$b[g[i], ], rbind(c(p$s, 0.3), c(0.3, 1))))) + sum(apply(Y, 1, t4, p$m, p$S))
  points = list(list(m = c(0.2, 0.5), s = 1.2, S = rbind(c(1.5, 0.3), c(0.3, 0.8)), b = matrix(c(0.1, 0.4, -0.3, 1, 0.6, 0.2), 3)),
                list(m = c(-0.4, 0.1), s = 0.7, S = rbind(c(0.6, -0.1), c(-0.1, 2)), b = matrix(c(1.1, -0.4, 0.3, 0, 0.6, 1.2), 3)))
  for (p in points[c(1, 2, 1)]) # (back to the first covariance)
  {
    expect_equal(ilike::evaluate_log(r, parameters = p), value(p), tolerance = 1e-10)
    error = ilike::check_gradient(r, p)
    expect_lt(max(abs(error$error)[error$variable != "S"]), 1e-5)
  }
  # not positive definite: density 0, and the next point is not affected
  expect_identical(ilike::evaluate_log(r, parameters = utils::modifyList(points[[1]], list(s = 0.05))), -Inf)
  expect_equal(ilike::evaluate_log(r, parameters = points[[1]]), value(points[[1]]), tolerance = 1e-10)
  run = function(parallel) suppressMessages(as.numeric(ilike::SMC_with_MCMC(r, number_of_particles = 200, results_name = "", seed = 1, parallel = parallel)))
  expect_identical(run(TRUE), run(FALSE))
})

# (C3140, C3150) one statement: the inverse of its covariance is kept between
# evaluations while it is the same, one for each covariance, fixed or not
test_that("mvnorm and mvt in one statement: two fixed covariances, and one that reads a parameter", {
  y = c(0.3, -1.1, 0.8)
  S1 = rbind(c(2, 0.5, 0.1), c(0.5, 1, 0.2), c(0.1, 0.2, 1.5)); S2 = diag(c(1, 2, 3))
  text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  f = withr::local_tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [0.3, -1.1, 0.8]; v = [1, 0, 2]; w = [0.5, 0.5, 0]; S1 = ", text(S1), "; S2 = ", text(S2), " }"), "model {",
               "  m ~ mvnorm([0, 0, 0], S2)", "  s ~ gamma(2, 1)", "  y ~ mvnorm(m, S1)", "  v ~ mvt(4, m, S1)", "  w ~ mvnorm(m, [[s, 0.5, 0], [0.5, 1, 0], [0, 0, 1]])", "}"), f)
  r = ilike::compile(f)
  normal = function(x, m, S) -1.5*log(2*pi) - log(det(S))/2 - sum((x - m)*solve(S, x - m))/2
  value = function(p) normal(p$m, 0, S2) + dgamma(p$s, 2, 1, log = TRUE) + normal(y, p$m, S1) + normal(c(0.5, 0.5, 0), p$m, rbind(c(p$s, 0.5, 0), c(0.5, 1, 0), c(0, 0, 1))) +
    lgamma(3.5) - lgamma(2) - 1.5*log(4*pi) - log(det(S1))/2 - 3.5*log1p(sum((c(1, 0, 2) - p$m)*solve(S1, c(1, 0, 2) - p$m))/4)
  for (p in list(list(m = c(0.1, 0.2, 0.3), s = 1), list(m = c(-1, 0.5, 2), s = 0.4), list(m = c(0.1, 0.2, 0.3), s = 3)))
  {
    expect_equal(ilike::evaluate_log(r, parameters = p), value(p), tolerance = 1e-12)
    expect_lt(max(abs(ilike::check_gradient(r, p)$error)), 1e-6)
  }
  # not positive definite: density 0, and the next point is not affected
  p = list(m = c(0.1, 0.2, 0.3), s = 0.2)
  expect_identical(ilike::evaluate_log(r, parameters = p), -Inf)
  p$s = 3
  expect_equal(ilike::evaluate_log(r, parameters = p), value(p), tolerance = 1e-12)
})

# (C3530) a node read whole by a statement in a loop is computed once in an
# evaluation, and what it passes back in a gradient gathered: a vector, and a
# matrix (kept by rows, read by columns)
test_that("nodes read whole in loops give the exact density and gradient", {
  X = matrix(c(0.5, -1, 0.3, 1.2, 0.7, -0.4, 0.1, 0.9, -0.6, 0.2, 1.1, -0.8), 4, 3)
  y = c(0.3, -0.2, 0.9, 1.4); u = c(-0.5, 0.8, 0.1, 0.6)
  rows = function(m) paste0("[", paste(apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  X = ", rows(X)), paste0("  y = [", paste(y, collapse = ", "), "]"), paste0("  u = [", paste(u, collapse = ", "), "]"),
               "  b = [1, -2]", "}", "model {", "  tau ~ halfnorm(1)", "  for (k in 1:3) z[k] ~ norm(0, 1)", "  for (k in 1:3) for (j in 1:2) w[k, j] ~ norm(0, 1)",
               "  for (k in 1:3) s[k] <- tau * z[k]", "  for (k in 1:3) for (j in 1:2) M[k, j] <- tau * w[k, j] + z[k]^2 * j",
               "  for (i in 1:4) mu[i] <- X[i, ] %*% s", "  for (i in 1:4) y[i] ~ norm(mu[i], exp(0.1 * mu[i]))", "  for (i in 1:4) u[i] ~ norm((X[i, ] %*% M) %*% b, 1)", "}",
               "algorithm mcmc {", "  for (k in 1:3) move m = metropolis(norm_rw(z[k], 0.5))", "  termination = iterations(50)", "}"), f)
  recipe = ilike::compile(f)
  P = list(tau = 0.8, z = c(0.4, -1.1, 0.6), w = matrix(c(0.2, 0.5, -0.3, 1, -0.7, 0.9), 3, 2))
  mu = as.numeric(X %*% (P$tau * P$z)); M = P$tau * P$w + outer(P$z^2, 1:2)
  expect_equal(ilike::evaluate_log(recipe, parameters = P),
               log(2) + dnorm(P$tau, log = TRUE) + sum(dnorm(c(P$z, P$w), log = TRUE)) + sum(dnorm(y, mu, exp(0.1 * mu), log = TRUE)) +
                 sum(dnorm(u, as.numeric(X %*% M %*% c(1, -2)), 1, log = TRUE)), tolerance = 1e-12)
  g = ilike::check_gradient(recipe, P)
  expect_lt(max(g$error / pmax(1, abs(g$gradient))), 1e-5)
  # an element moved alone: the terms that do not read it are left out, and checked
  results = basename(tempfile("whole_nodes"))
  on.exit(unlink(c(f, results), recursive = TRUE))
  expect_no_error(ilike::MCMC(recipe, results_name = results, seed = 1, initial_values = list(P), check_factor_index = TRUE))
})

# (C3540) a row times a vector is a dot product, in the density and the
# gradient: a vector of parameters, a row of a matrix of parameters (whose own
# gradient takes the general product), a row chosen by a parameter, and sizes
# that do not fit
test_that("a row times a vector gives the exact density and gradient", {
  f = tempfile(fileext = ".ilike")
  model = function(extra) writeLines(c("data {", "  X = [[0.5, 0.7, -0.6], [-1, -0.4, 0.2], [0.3, 0.1, 1.1], [1.2, 0.9, -0.8]]", "  y = [0.3, -0.2, 0.9, 1.4]", "  c = [1, -2, 0.5]", "}",
                                       "model {", extra, "}"), f)
  X = matrix(c(0.5, -1, 0.3, 1.2, 0.7, -0.4, 0.1, 0.9, -0.6, 0.2, 1.1, -0.8), 4, 3)
  y = c(0.3, -0.2, 0.9, 1.4)
  model(c("  for (k in 1:3) beta[k] ~ norm(0, 1)", "  for (r in 1:2) for (k in 1:3) W[r, k] ~ norm(0, 1)",
          "  for (i in 1:4) y[i] ~ norm(X[i, ] %*% beta, exp(0.2 * (X[i, ] %*% c)))", "  factor both += -(W[2, ] %*% beta - 1)^2 + W[1, ] %*% c"))
  recipe = ilike::compile(f)
  P = list(beta = c(0.4, -1.1, 0.6), W = matrix(c(0.2, 0.5, -0.3, 1, -0.7, 0.9), 2, 3))
  expect_equal(ilike::evaluate_log(recipe, parameters = P),
               sum(dnorm(c(P$beta, P$W), log = TRUE)) + sum(dnorm(y, as.numeric(X %*% P$beta), exp(0.2 * as.numeric(X %*% c(1, -2, 0.5))), log = TRUE)) -
                 (sum(P$W[2, ] * P$beta) - 1)^2 + sum(P$W[1, ] * c(1, -2, 0.5)), tolerance = 1e-12)
  g = ilike::check_gradient(recipe, P)
  expect_lt(max(g$error / pmax(1, abs(g$gradient))), 1e-6)
  # a row chosen by a discrete parameter
  model(c("  for (k in 1:3) beta[k] ~ norm(0, 1)", "  z ~ categorical([0.2, 0.3, 0.1, 0.4])", "  y[1] ~ norm(X[z, ] %*% beta, 1)"))
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(beta = P$beta, z = 3)),
               sum(dnorm(P$beta, log = TRUE)) + log(0.1) + dnorm(y[1], sum(X[3, ] * P$beta), 1, log = TRUE), tolerance = 1e-12)
  # two elements for three columns
  model(c("  for (k in 1:2) beta[k] ~ norm(0, 1)", "  for (i in 1:4) y[i] ~ norm(X[i, ] %*% beta, 1)"))
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = list(beta = c(1, 2))), "is used as one number|do not conform")
})

# (C3570) terms that read every element of a large parameter are listed as reading it whole, and what a node
# keeps in an evaluation is stored between evaluations: moves of one element, and evaluations after one that
# stopped, still see the right terms and values
test_that("terms that read all of a large parameter: the density, its gradient and moves of single elements", {
  set.seed(2)
  X = matrix(round(rnorm(6*40), 2), 6, 40); y = c(1, 0, 0, 1, 1, 0)
  rows = function(m) paste0("[", paste(apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  X = ", rows(X)), paste0("  y = [", paste(y, collapse = ", "), "]"), "}", "model {",
               "  for (m in 1:40) for (j in 1:2) W[m, j] ~ norm(0, 0.5)", "  for (j in 1:2) a[j] ~ norm(0, 1)",
               "  for (i in 1:6) for (j in 1:2) h[i, j] <- tanh(sum(m in 1:40, X[i, m] * W[m, j]))",
               "  for (i in 1:6) y[i] ~ bern(inv_logit(sum(j in 1:2, h[i, j] * a[j])))", "}",
               "algorithm mcmc {", "  for (m in 1:40) for (j in 1:2) move w = metropolis(norm_rw(W[m, j], 0.3))", "  for (j in 1:2) move b = metropolis(norm_rw(a[j], 0.5))",
               "  termination = iterations(20)", "}"), f)
  recipe = ilike::compile(f)
  P = list(W = matrix(round(rnorm(80, 0, 0.2), 3), 40, 2), a = c(0.7, -0.4))
  exact = function(P) sum(dnorm(P$W, 0, 0.5, log = TRUE)) + sum(dnorm(P$a, log = TRUE)) + sum(dbinom(y, 1, plogis(as.numeric(tanh(X %*% P$W) %*% P$a)), log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), exact(P), tolerance = 1e-12)
  g = ilike::check_gradient(recipe, P)
  expect_lt(max(g$error / pmax(1, abs(g$gradient))), 1e-5)
  results = basename(tempfile("whole_reads"))
  on.exit(unlink(c(f, results), recursive = TRUE))
  # (each move's changed factors are checked against a full evaluation)
  expect_no_error(ilike::MCMC(recipe, results_name = results, seed = 1, initial_values = list(P), check_factor_index = TRUE))
})

test_that("a node's kept values are cleared after an evaluation that stopped", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  writeLines(c("data { x = [0.5, 1.5, -1]; y = [0.2, 1.1, -0.3] }", "model {", "  for (k in 1:3) b[k] ~ norm(0, 1)", "  z ~ categorical([0.3, 0.7])",
               "  for (i in 1:3) s[i] <- sum(k in 1:3, x[i] * b[k])", "  for (i in 1:3) y[i] ~ norm(sum(j in 1:3, s[j]) * x[z + i - 1], 1)", "}"), f)
  recipe = ilike::compile(f)
  value = function(b, z) ilike::evaluate_log(recipe, parameters = list(b = b, z = z))
  exact = function(b) sum(dnorm(b, log = TRUE)) + log(0.3) + sum(dnorm(c(0.2, 1.1, -0.3), sum(b)*c(0.5, 1.5, -1), 1, log = TRUE))
  expect_equal(value(c(0.1, 0.2, 0.3), 1), exact(c(0.1, 0.2, 0.3)), tolerance = 1e-12)
  expect_equal(value(c(0.1, 0.2, 0.3), 2), -Inf) # (x[4]: outside, after s was computed)
  expect_equal(value(c(-1, 0.2, 0.9), 1), exact(c(-1, 0.2, 0.9)), tolerance = 1e-12)
})

# (C3790) what many observations read is computed once in an evaluation, and its
# adjoints gathered: matrix nodes (read by element, by row and whole, and by
# each other), a number and the elements of a node chosen by a group, with sums
test_that("nodes that many observations share give the exact density and gradient", {
  X = matrix(c(0.5, -1, 0.3, 1.2, 0.7, -0.4, 0.1, 0.9, -0.6, 0.2, 1.1, -0.8), 4, 3); A = matrix(c(1, 0.2, -0.5, 0.3, 0.8, 0.1, 0, -0.4), 2, 4)
  y = c(0.3, -0.2, 0.9, 1.4); g = c(2, 1, 2, 2); v = c(0.1, -0.7)
  rows = function(m) paste0("[", paste(apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  row = function(x) paste0("[", paste(x, collapse = ", "), "]")
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  X = ", rows(X)), paste0("  A = ", rows(A)), paste0("  y = ", row(y)), paste0("  g = ", row(g)), paste0("  v = ", row(v)), "}", "model {",
               "  tau ~ halfnorm(1)", "  for (k in 1:3) z[k] ~ norm(0, 1)", "  for (k in 1:3) for (j in 1:2) B[k, j] ~ norm(0, 1)",
               "  for (k in 1:3) w[k] <- tau * z[k]", "  m <- X %*% w", "  H <- X %*% B", "  a <- A %*% m", "  q <- t(w) %*% w",
               "  s <- sum(k in 1:3, z[k]^2)", "  for (j in 1:2) theta[j] <- sum(k in 1:3, B[k, j] * z[k])",
               "  for (i in 1:4) y[i] ~ norm(m[i] + H[i, 2] + theta[g[i]] + 0.1 * s, exp(0.1 * m[i] - 0.05 * q))",
               "  for (j in 1:2) v[j] ~ norm(a[j] + m[j + 1] + H[3, ] %*% [0.5, 2], 1.5)", "}",
               "algorithm mcmc {", "  for (k in 1:3) move m1 = metropolis(norm_rw(z[k], 0.5))", "  for (k in 1:3) move m2 = metropolis(norm_rw(B[k, 2], 0.5))",
               "  termination = iterations(50)", "}"), f)
  recipe = ilike::compile(f)
  exact = function(P)
  {
    w = P$tau * P$z; m = as.numeric(X %*% w); H = X %*% P$B; theta = as.numeric(t(P$B) %*% P$z)
    log(2) + dnorm(P$tau, log = TRUE) + sum(dnorm(c(P$z, P$B), log = TRUE)) +
      sum(dnorm(y, m + H[, 2] + theta[g] + 0.1 * sum(P$z^2), exp(0.1 * m - 0.05 * sum(w^2)), log = TRUE)) +
      sum(dnorm(v, as.numeric(A %*% m) + m[2:3] + sum(H[3, ] * c(0.5, 2)), 1.5, log = TRUE))
  }
  P = list(tau = 0.8, z = c(0.4, -1.1, 0.6), B = matrix(c(0.2, 0.5, -0.3, 1, -0.7, 0.9), 3, 2))
  Q = list(tau = 1.7, z = c(-0.2, 0.3, 1.5), B = P$B - 0.4)
  for (point in list(P, Q, P)) # (nothing stays from one point to the next)
  {
    expect_equal(ilike::evaluate_log(recipe, parameters = point), exact(point), tolerance = 1e-12)
    d = ilike::check_gradient(recipe, point)
    expect_lt(max(d$error / pmax(1, abs(d$gradient))), 1e-5)
  }
  # an element moved alone: the terms that do not read it are left out, and checked
  results = basename(tempfile("shared_nodes"))
  on.exit(unlink(c(f, results), recursive = TRUE))
  expect_no_error(ilike::MCMC(recipe, results_name = results, seed = 1, initial_values = list(P), check_factor_index = TRUE))
  # an index that is not one of the node's: refused, also where only the gradient sees it
  text = readLines(f)
  writeLines(sub("m[j + 1]", "m[j - 1]", text, fixed = TRUE), f)
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = P))
})

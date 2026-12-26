# write_algorithm(): moves on a variable whose length an indicator sets, adaptation by each particle of SMC with a
# function of the file, annealed moves beside an estimate inside SMC, and small cases (elements that are not
# consecutive, the default target of mirror, a twisted kernel with a rule on the effective sample size, and a fixed
# point that follows the particles). What can be is simulated or computed from the text and compared with the engine.

wal_env = new.env()
wal_env$file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wal_env$in_folder = function(f) { d = tempfile(); dir.create(d); old = setwd(d); on.exit(setwd(old)); f() }
wal_env$written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
wal_env$distance = function(a, b)
{
  at = sort(unique(c(a, b)))
  max(abs(ecdf(a)(at) - ecdf(b)(at))) / sqrt(1 / length(a) + 1 / length(b))
}
# (two of the three entries of mu are in the model at the start)
wal_env$model = c("data { y = [[1, 2, 0.5]] }", "model {", "  k ~ categorical([0.2, 0.3, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  for (j in 1:k) for (i in 1:1) y[i, j] ~ norm(mu[j], 1)", "}")
wal_env$C = matrix(c(1, 0.6, 0.7, 0.6, 1.2, 0.5, 0.7, 0.5, 0.9), 3)
wal_env$C_text = paste0("[", paste(apply(wal_env$C, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")

test_that("moves on the entries that are in the model are those in the text", {
  skip_on_cran()
  start = list(k = 2, mu = c(1.5, -1, 0.8)); n = 20000
  y = c(1, 2); lp = function(m) sum(dnorm(m, 0, 1, log = TRUE)) + sum(dnorm(y, m, 1, log = TRUE)); g = function(m) -m + (y - m)
  engine = function(move)
  {
    recipe = suppressMessages(ilike::compile(wal_env$file(c(wal_env$model, "algorithm mcmc {", paste("  move m =", move), "  termination = iterations(1)", "}"))))
    wal_env$written(ilike::write_algorithm(MCMC(recipe, initial_values = list(start)), format = "markdown"), c("Only the entries of $\\mu$ that are in the model move, those in its first $k$ rows", "The other entries keep their values."))
    wal_env$in_folder(function() { ilike::MCMC(recipe, results_name = "out", number_of_chains = n, initial_values = rep(list(start), n), seed = 3)
      o = ilike::load_mcmc_output("out"); o = o[(o$Iteration == max(o$Iteration)) & (o$ParameterName == "mu") & (o$Dimension <= 2), ]; matrix(o$Value[order(o$Chain, o$Dimension)], ncol = 2, byrow = TRUE) })
  }
  far = function(a, b) max(wal_env$distance(a[, 1], b[, 1]), wal_env$distance(a[, 2], b[, 2]), wal_env$distance(rowSums(a), rowSums(b)), wal_env$distance(a[, 1] - a[, 2], b[, 1] - b[, 2]))
  x0 = c(1.5, -1); A = wal_env$C[1:2, 1:2]
  set.seed(4)
  hmc = function(M) # M: the covariance matrix of the momentum
  {
    L = t(chol(M)); Mi = solve(M)
    t(replicate(n, { x = x0; r = c(L %*% rnorm(2)); H = -lp(x) + sum(r * (A %*% r)) / 2
      for (l in 1:3) { r = r + 0.2 * g(x); x = x + 0.4 * c(A %*% r); r = r + 0.2 * g(x) }
      if (log(runif(1)) < H + lp(x) - sum(r * (A %*% r)) / 2) x else x0 }))
  }
  e = engine(paste0("metropolis_hastings(hmc(mu, step = 0.4, steps = 3, mass = ", wal_env$C_text, "))"))
  expect_lt(far(e, hmc(solve(A))), 2.2)
  # (not with the part of the whole momentum's covariance matrix)
  expect_gt(far(e, hmc(solve(wal_env$C)[1:2, 1:2])), 3)
  L = t(chol(A))
  cov_at = function(x) { u = c(t(L) %*% g(x)); s = sqrt(sum(u^2)); u = u / s; L %*% (0.75 * diag(2) + (1.5^2 - 0.75) * tcrossprod(u)) %*% t(L) / max(1, s)^2 }
  dens = function(z, x) { S = cov_at(x); -0.5 * log(det(S)) - 0.5 * sum((z - x) * solve(S, z - x)) }
  S0 = t(chol(cov_at(x0)))
  hop = t(replicate(n, { z = x0 + c(S0 %*% rnorm(2)); if (log(runif(1)) < lp(z) - lp(x0) + dens(x0, z) - dens(z, x0)) z else x0 }))
  expect_lt(far(engine(paste0("metropolis_hastings(hop(mu, lambda = 1.5, kappa = 0.5, cov = ", wal_env$C_text, "))")), hop), 2.2)
})

test_that("adaptation of such a move reads all the entries, and moves without a rule for them change all", {
  start = list(list(k = 2, mu = c(1.5, -1, 0.8)))
  recipe = suppressMessages(ilike::compile(wal_env$file(c(wal_env$model, "algorithm mcmc {", "  move m = metropolis(mvnorm_rw(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.5), adapt = scaled_am(refresh = 1))", "  termination = iterations(200)", "}"))))
  wal_env$written(ilike::write_algorithm(MCMC(recipe, initial_values = start), format = "markdown"), "there every vector and matrix has all the entries, and those that are not in the model count with the values that they keep")
  r = wal_env$in_folder(function() { ilike::MCMC(recipe, results_name = "out", initial_values = start, seed = 1); list(o = ilike::load_mcmc_output("out"), a = ilike::load_mcmc_adaptation("out")$final) })
  o = r$o[(r$o$ParameterName == "mu") & (r$o$Dimension <= 2), ]
  x = cbind(matrix(o$Value[order(o$Iteration, o$Dimension)], ncol = 2, byrow = TRUE), 0.8)
  mu = c(1.5, -1, 0.8)
  for (n in 1:200) mu = mu + (n + 1)^(-0.6) * (x[n, ] - mu)
  expect_equal(r$a$Value[grepl("[.]mean", r$a$Parameter)], mu, tolerance = 1e-6)
  recipe = suppressMessages(ilike::compile(wal_env$file(c(wal_env$model, "algorithm mcmc {", "  move m = slice(mu, width = 1)", "  move b = birth_death(k, [mu])", "  termination = iterations(5)", "}"))))
  wal_env$written(ilike::write_algorithm(MCMC(recipe, initial_values = start), format = "markdown"), "The move changes the others too: they play no part")
})

test_that("a particle of SMC adapts by a function of the file as in the text", {
  skip_on_cran()
  f = wal_env$file(c("constants { real h = -1.2 }", "data { y = 3 }", "model {", "  t ~ norm(0, 1)", "  y ~ norm(t, 0.5)", "}", "cpp {",
    "Parameters ad(const Parameters &proposal_parameters, const Parameters &parameters, const Parameters &proposed_parameters, const Parameters &new_parameters, double acceptance_probability) { Parameters o; o[\"h\"] = arma::mat(1, 1, arma::fill::value(acceptance_probability - 0.4)); return o; }",
    "Parameters pr(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters) { Parameters o; o[\"t\"] = parameters[\"t\"] + std::exp(proposal_parameters[\"h\"][0])*rnorm(rng, 0.0, 1.0); return o; }", "}",
    "algorithm smc {", "  move m = metropolis(cpp::pr, adapt = cpp::ad)", "  termination = iterations(12)", "  sequence = annealing(power, [0, 0.5, 0.9, 1])", "  resampling = ess(0)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wal_env$written(ilike::write_algorithm(SMC(recipe, number_of_particles = 100), format = "markdown"), c("H_{n}", "Each particle adapts for itself"))
  engine = wal_env$in_folder(function() { ilike::SMC(recipe, number_of_particles = 20000, results_name = "out", seed = 5); o = ilike::load_smc_output("out"); o$Value[(o$Target == max(o$Target)) & (o$ParameterName == "t")] })
  simulate = function(restarts)
  {
    x = rnorm(20000); h = rep(-1.2, 20000); n = 0
    for (p in c(0.5, 0.9))
    {
      if (restarts) { h = rep(-1.2, 20000); n = 0 }
      lp = function(t) dnorm(t, log = TRUE) + p * dnorm(3, t, 0.5, log = TRUE)
      for (r in 1:12) { n = n + 1; y = rnorm(20000, x, exp(h)); a = pmin(1, exp(lp(y) - lp(x))); x = ifelse(runif(20000) < a, y, x); h = h + (n + 1)^(-0.6) * (a - 0.4) }
    }
    x
  }
  set.seed(6)
  expect_lt(wal_env$distance(engine, simulate(TRUE)), 2)
  expect_gt(wal_env$distance(engine, simulate(FALSE)), 3)
})

test_that("an annealed move beside an estimate inside SMC is the one in the text", {
  skip_on_cran()
  P = 20000
  f = wal_env$file(c("data { y = 0.9 }", "model {", "  s ~ norm(0, 1)", "  z ~ norm(s, 1)", "  u ~ norm(0, 1)", "  y ~ norm(z, 0.6)", "  factor h += -6 * (u - s - z)^2", "  integrate u with is(points = 2)", "}",
    "algorithm smc {", "  move m = annealed(norm_rw(s, 1.2), bridges = 2, kernel = g)", "  move g = metropolis(norm_rw(z, 0.9))", "  sweep = deterministic(m)", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.6, 1])", "  resampling = ess(0)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wal_env$written(ilike::write_algorithm(SMC(recipe, number_of_particles = 100), format = "markdown"), "the estimate is made again from the same $\\omega$")
  # (never resampled: the particles are the prior's after two moves at power 0.6)
  engine = wal_env$in_folder(function() { ilike::SMC(recipe, number_of_particles = P, results_name = "out", seed = 5); o = ilike::load_smc_output("out"); o = o[o$Target == max(o$Target), ]; vapply(c("s", "z"), function(v) { p = o[o$ParameterName == v, ]; p$Value[order(p$Particle)] }, numeric(P)) })
  simulate = function(same, power = 0.6)
  {
    s = rnorm(P); z = rnorm(P, s); w = matrix(rnorm(2 * P), P)
    target = function(s, z, w) dnorm(s) * dnorm(z, s) * (dnorm(0.9, z, 0.6) * rowMeans(exp(-6 * (w - s - z)^2)))^power
    for (use in 1:2)
    {
      new = rnorm(P, s, 1.2); zn = z; wn = w; r = 1
      at = function(k) s + k / 3 * (new - s)
      for (k in 1:3)
      {
        before = target(at(k - 1), zn, wn)
        if (!same) wn = matrix(rnorm(2 * P), P)
        r = r * target(at(k), zn, wn) / before
        if (k < 3) { v = rnorm(P, zn, 0.9); wv = matrix(rnorm(2 * P), P); ok = runif(P) < target(at(k), v, wv) / target(at(k), zn, wn); ok[is.na(ok)] = FALSE; zn[ok] = v[ok]; wn[ok, ] = wv[ok, ] }
      }
      ok = runif(P) < r; ok[is.na(ok)] = FALSE
      s[ok] = new[ok]; z[ok] = zn[ok]; w[ok, ] = wn[ok, ]
    }
    cbind(s, z)
  }
  far = function(a, b) max(wal_env$distance(a[, 1], b[, 1]), wal_env$distance(a[, 2], b[, 2]), wal_env$distance(rowSums(a), rowSums(b)), wal_env$distance(a[, 1] - a[, 2], b[, 1] - b[, 2]))
  set.seed(7)
  expect_lt(far(engine, simulate(TRUE)), 2.2)
  expect_gt(far(engine, simulate(FALSE)), 3)
})

test_that("small cases are written out", {
  # the default target of mirror, by its table
  one = function(mean, C, variable, init)
  {
    f = wal_env$file(c("model {", if (init == 1) "  t ~ norm(0, 1)" else paste0("  for (j in 1:", init, ") t[j] ~ norm(0, 1)"), "}", "algorithm mcmc {", paste0("  move m = metropolis(mirror(t, ", mean, ", ", C, ", 0.5), adapt = scaled_am())"), "  termination = iterations(5)", "}"))
    ilike::write_algorithm(MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(t = rep(0, init)))), format = "markdown")
  }
  wal_env$written(one("0", "[[1]]", "t", 1), "the target acceptance rate: $0.5$ (default)")
  sizes = c(1, 2, 3, 5, 10, 20, 50, 100); rates = c(0.5, 0.42, 0.36, 0.33, 0.26, 0.25, 0.23, 0.23)
  for (d in c(1:7, 15, 60, 200))
    expect_equal(ilike:::mirror_default_target(d), approx(log(sizes), rates, log(d), rule = 2)$y, tolerance = 1e-10)
  # every second element
  f = wal_env$file(c("model {", "  for (j in 1:40) t[j] ~ norm(0, 1)", "}", "algorithm mcmc {", "  for (j in 1:20) move m = metropolis(norm_rw(t[2 * j], 1))", "  termination = iterations(2)", "}"))
  wal_env$written(ilike::write_algorithm(MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(t = rep(0, 40)))), format = "markdown"), c("j = 2, 4, 6, \\ldots, 40$", "(20 elements, in the order of the file's loops)"))
  # a twisted kernel with a rule for its fits
  f = wal_env$file(c("data { y = 0.5 }", "model {", "  a ~ norm(0, 1)", "  y ~ norm(a, 1)", "}", "algorithm smc {", "  kernel = norm_rw(a, 0.5)", "  weighting = backward", "  twisting = controlled(iterations = 3, ess = 0.8, refine = \"incremental\")", "  sequence = annealing(power, [0, 0.5, 1])", "}"))
  wal_env$written(ilike::write_algorithm(SMC(suppressMessages(ilike::compile(f)), number_of_particles = 100), format = "markdown"), c("at most $I = 3$ fits of the policy", "Stop if $E_{l} \\ge e$"))
  # a fixed point that follows the particles
  f = wal_env$file(c("data { x = [1, 1, 0, 1]; nb = [[2, 3], [1, 4], [1, 4], [2, 3]]; nn = [2, 2, 2, 2] }", "model {", "  beta ~ unif(0, 1)", "  x ~ ising(beta, nb, nn, normaliser = sav(at = adaptive, normalise = smc(particles = 50)))", "}", "algorithm smc {", "  kernel = norm_rw(beta, 0.1)", "  weighting = marginal", "  sequence = annealing(power, [0, 1])", "}"))
  text = ilike::write_algorithm(SMC(suppressMessages(ilike::compile(f)), number_of_particles = 100), format = "markdown")
  wal_env$written(text, c("$\\hat{\\beta}$: the weighted mean of $\\beta$ over the particles", "is made each time that $\\hat{\\beta}$ is found"))
})

# write_algorithm(): annealed and averaged moves beside a likelihood that is an estimate, delayed acceptance on a
# transformed scale, particles of SMC that adapt their moves for themselves, what a stopping rule for adaptation
# watches, metrics given by an expression, and esjd on elements with the full metric. The formulas of the text are
# simulated or computed here, and compared with the engine.

wal_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wal_in_folder = function(f) { d = tempfile(); dir.create(d); old = setwd(d); on.exit(setwd(old)); f() }
wal_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
wal_distance = function(a, b)
{
  at = sort(unique(c(a, b)))
  max(abs(ecdf(a)(at) - ecdf(b)(at))) / sqrt(1 / length(a) + 1 / length(b))
}
# the largest distance over the values of s and z and their sum and difference after one iteration, in many chains from one point
wal_far = function(a, b) max(wal_distance(a[, 1], b[, 1]), wal_distance(a[, 2], b[, 2]), wal_distance(a[, 1] + a[, 2], b[, 1] + b[, 2]), wal_distance(a[, 1] - a[, 2], b[, 1] - b[, 2]))
wal_one = function(recipe, start, chains = 20000) wal_in_folder(function()
{
  ilike::MCMC(recipe, results_name = "out", number_of_chains = chains, initial_values = rep(list(start), chains), seed = 4)
  o = ilike::load_mcmc_output("out")
  o = o[o$Iteration == max(o$Iteration), ]
  vapply(names(start), function(v) { p = o[o$ParameterName == v, ]; p$Value[order(p$Chain)] }, numeric(chains))
})
wal_accept = function(old, new, r) if (isTRUE(runif(1) < r)) new else old

test_that("annealed moves beside an estimate keep its random numbers as in the text", {
  skip_on_cran()
  # u ~ N(0, 1) is integrated out by two draws, and the factor reads s and z
  model = function(bridges) wal_file(c("data { y = 0.9 }", "model {", "  s ~ norm(0, 1)", "  z ~ norm(s, 1)", "  u ~ norm(0, 1)", "  y ~ norm(z, 1)", "  factor h += -12 * (u - s - z)^2", "  integrate u with is(points = 2)", "}",
    "algorithm mcmc {", paste0("  move m = annealed(norm_rw(s, 1.2), bridges = ", bridges, ", kernel = g)"), "  move g = metropolis(norm_rw(z, 0.9))", "  sweep = deterministic(m)", "  termination = iterations(1)", "}"))
  target = function(s, z, w) dnorm(s) * dnorm(z, s) * dnorm(0.9, z) * mean(exp(-12 * (w - s - z)^2))
  simulate = function(K, same) t(replicate(20000, {
    s = 0.3; z = 0.2; w = rnorm(2)
    new = rnorm(1, s, 1.2); zn = z; wn = w; r = 1
    at = function(k) s + k / (K + 1) * (new - s)
    for (k in seq_len(K + 1))
    {
      before = target(at(k - 1), zn, wn)
      if (!same) wn = rnorm(2)
      r = r * target(at(k), zn, wn) / before
      if (k <= K) { v = rnorm(1, zn, 0.9); wv = rnorm(2); if (runif(1) < target(at(k), v, wv) / target(at(k), zn, wn)) { zn = v; wn = wv } }
    }
    wal_accept(c(s, z), c(new, zn), r)
  }))
  set.seed(1)
  for (K in c(0, 2))
  {
    recipe = suppressMessages(ilike::compile(model(K)))
    wal_written(ilike::write_algorithm(MCMC(recipe, initial_values = list(list(s = 0.3, z = 0.2))), format = "markdown"),
                if (K == 0) "is made from the same $\\omega$, which stays whatever is decided" else "the estimate is made again from the same $\\omega$")
    engine = wal_one(recipe, list(s = 0.3, z = 0.2))
    expect_lt(wal_far(engine, simulate(K, TRUE)), 2.2)
    if (K == 2) # (one ratio of two estimates has nearly the same law with other random numbers; a path of them has not)
      expect_gt(wal_far(engine, simulate(K, FALSE)), 3)
  }
})

test_that("averaged moves beside an estimate make a new one, as in the text", {
  skip_on_cran()
  f = wal_file(c("data { y = [0.9] }", "model {", "  s ~ norm(0, 1)", "  for (i in 1:1) z[i] ~ norm(s, 1)", "  u ~ norm(0, 1)", "  for (i in 1:1) y[i] ~ norm(z[i], 1)", "  factor h += -12 * (u - s)^2", "  integrate u with is(points = 2)", "}",
    "algorithm mcmc {", "  move m = averaged(norm_rw(s, 1.2), latent = z, points = 3)", "  termination = iterations(1)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wal_written(ilike::write_algorithm(MCMC(recipe, initial_values = list(list(s = 0.3, z = 0.2))), format = "markdown"), "with random numbers of its own, and is kept if the move is accepted")
  simulate = function(estimated) t(replicate(20000, {
    s = 0.3; z = 0.2; new = rnorm(1, s, 1.2)
    psi = if (runif(1) < 0.5) new else s
    v = c(z, rnorm(2, psi, 1))
    omega = function(b) dnorm(v, b) * dnorm(0.9, v) / (dnorm(z, b) * dnorm(0.9, z)) * dnorm(z, psi) / dnorm(v, psi)
    zn = v[sample.int(3, 1, prob = omega(new))]
    h = function(b) if (estimated) mean(exp(-12 * (rnorm(2) - b)^2)) else 1
    r = dnorm(new) * dnorm(z, new) * h(new) / (dnorm(s) * dnorm(z, s) * h(s)) * sum(omega(new)) / sum(omega(s))
    wal_accept(c(s, v[sample.int(3, 1, prob = omega(s))]), c(new, zn), r)
  }))
  set.seed(2)
  engine = wal_one(recipe, list(s = 0.3, z = 0.2))
  expect_lt(wal_far(engine, simulate(TRUE)), 2.2)
  expect_gt(wal_far(engine, simulate(FALSE)), 3)
})

test_that("slice sampling on a transformed scale is the move in the text", {
  skip_on_cran()
  recipe = suppressMessages(ilike::compile(wal_file(c("model {", "  s ~ gamma(3, 2)", "}", "algorithm mcmc {", "  move m = slice(s, width = 0.7, max_steps = 4, transform = [log(s)])", "  termination = iterations(1)", "}"))))
  wal_written(ilike::write_algorithm(MCMC(recipe, initial_values = list(list(s = 0.4))), format = "markdown"), c("z &= \\log s", "\\ell &= U \\, \\tilde{\\pi}\\left(z\\right)"))
  simulate = function(jacobian) replicate(40000, {
    d = function(z) dgamma(exp(z), 3, 2) * if (jacobian) exp(z) else 1
    z = log(0.4); l = runif(1) * d(z); L = z - 0.7 * runif(1); R = L + 0.7; J = floor(4 * runif(1)); K = 3 - J
    while (J > 0 && d(L) > l) { L = L - 0.7; J = J - 1 }
    while (K > 0 && d(R) > l) { R = R + 0.7; K = K - 1 }
    repeat { x = runif(1, L, R); if (d(x) > l) break; if (x < z) L = x else R = x }
    exp(x)
  })
  set.seed(5)
  engine = wal_one(recipe, list(s = 0.4), 40000)[, 1]
  expect_lt(wal_distance(engine, simulate(TRUE)), 1.95)
  expect_gt(wal_distance(engine, simulate(FALSE)), 3)
})

test_that("delayed acceptance on a transformed scale is the move in the text", {
  skip_on_cran()
  f = wal_file(c("data { y = 0.6 }", "model {", "  s ~ gamma(2, 1)", "  y ~ norm(0, s)", "  surrogate q = cpp::cheap", "}", "cpp {", "double cheap(const Parameters &parameters, const Data &data) { return -1.5*parameters[\"s\"][0]; }", "}",
    "algorithm mcmc {", "  move m = metropolis(norm_rw(s, 1.1), screen = [q], transform = [log(s)])", "  termination = iterations(1)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wal_written(ilike::write_algorithm(MCMC(recipe, initial_values = list(list(s = 0.8))), format = "markdown"), "R_{1} &= \\frac{D_{1}\\left(z'\\right)}{D_{1}\\left(z\\right)} \\, \\frac{\\left|\\det \\partial s'")
  engine = wal_one(recipe, list(s = 0.8), 40000)[, 1]
  one = function(s) dgamma(s, 2, 1) * exp(-1.5 * s); two = function(s) dgamma(s, 2, 1) * dnorm(0.6, 0, s)
  set.seed(3)
  new = 0.8 * exp(rnorm(40000, 0, 1.1))
  simulate = function(jacobian) ifelse((runif(40000) < one(new) / one(0.8) * jacobian) & (runif(40000) < two(new) / two(0.8) * one(0.8) / one(new)), new, 0.8)
  expect_lt(wal_distance(engine, simulate(new / 0.8)), 1.95)
  expect_gt(wal_distance(engine, simulate(1)), 3)
})

test_that("a particle of SMC that adapts its moves for itself starts again at each target, as in the text", {
  skip_on_cran()
  # (never resampled, so that the particles are the prior's moved by 12 iterations at each of two targets)
  file = function(move, by) wal_file(c("data { y = 3 }", "model {", "  t ~ norm(0, 1)", "  y ~ norm(t, 0.5)", "}", "algorithm smc {", paste0("  move m = metropolis(", move, ", adapt = ", by, ")"), "  termination = iterations(12)", "  sequence = annealing(power, [0, 0.5, 0.9, 1])", "  resampling = ess(0)", "}"))
  recipe = suppressMessages(ilike::compile(file("mvnorm_rw(t, [[1]], 0.1)", "scaled_am(C = 1.4, target = 0.44)")))
  wal_written(ilike::write_algorithm(SMC(recipe, number_of_particles = 100), format = "markdown"), c("Each particle adapts for itself", "at the next target it starts again from the proposal above", "invariant only approximately"))
  engine = wal_in_folder(function() { ilike::SMC(recipe, number_of_particles = 10000, results_name = "out", seed = 5); o = ilike::load_smc_output("out"); o$Value[(o$Target == max(o$Target)) & (o$ParameterName == "t")] })
  set.seed(6)
  simulate = function(restarts)
  {
    x = rnorm(10000); start = function() { log_s <<- rep(log(0.1), 10000); mu <<- x; S <<- C <<- rep(1, 10000); n <<- 0 }
    log_s = mu = S = C = n = NULL
    start()
    for (p in c(0.5, 0.9))
    {
      if (restarts) start()
      lp = function(t) dnorm(t, log = TRUE) + p * dnorm(3, t, 0.5, log = TRUE)
      for (r in 1:12)
      {
        n = n + 1; g = 1.4 * (n + 1)^(-0.6)
        y = rnorm(10000, x, sqrt(exp(log_s) * C)); alpha = pmin(1, exp(lp(y) - lp(x)))
        x = ifelse(runif(10000) < alpha, y, x)
        log_s = log_s + g * (alpha - 0.44); d = x - mu; mu = mu + g * d; S = S + g * (d^2 - S)
        C = ifelse(S > 0, S, C)
      }
    }
    x
  }
  expect_length(engine, 10000)
  expect_lt(wal_distance(engine, simulate(TRUE)), 2.2)
  expect_gt(wal_distance(engine, simulate(FALSE)), 3)
  # elements
  recipe = suppressMessages(ilike::compile(wal_file(c("data { y = 3 }", "model {", "  for (k in 1:2) t[k] ~ norm(0, 1)", "  y ~ norm(t[1] + t[2], 0.5)", "}", "algorithm smc {", "  for (k in 1:2) move m = metropolis(norm_rw(t[k], 0.1), adapt = scale())", "  termination = iterations(3)", "  sequence = annealing(power, [0, 1])", "}"))))
  wal_written(ilike::write_algorithm(SMC(recipe, number_of_particles = 100), format = "markdown"), c("Each element has its own step", "Each particle adapts for itself"))
})

test_that("adaptation stops when the quantities named in the text have settled", {
  run = function(until)
  {
    recipe = suppressMessages(ilike::compile(wal_file(c("model {", "  for (k in 1:2) t[k] ~ norm(0, 1)", "}", "algorithm mcmc {", paste0("  move m = metropolis(mvnorm_rw(t, [[1, 0], [0, 1]], 1), adapt = scaled_am(until = ", until, "))"), "  termination = iterations(1500)", "}"))))
    start = list(list(t = c(0.1, 0.2)))
    out = wal_in_folder(function() { ilike::MCMC(recipe, results_name = "out", initial_values = start, seed = 3); list(a = ilike::load_mcmc_adaptation("out"), o = ilike::load_mcmc_output("out")) })
    a = out$a; o = out$o
    # (the scale is recorded at each update, and the moments are found from the chain by the formulas of the text)
    x = matrix(o$Value[order(o$Iteration, o$Dimension)], ncol = 2, byrow = TRUE)
    scale = a[[1]]$Value[a[[1]]$Parameter == "t.scale"]
    mu = c(0.1, 0.2); S = diag(2)
    trace = t(vapply(seq_along(scale), function(n) { g = (n + 1)^(-0.6); d = x[n, ] - mu; mu <<- mu + g * d; S <<- S + g * (outer(d, d) - S); c(scale[n], mu, S[1, 1], S[1, 2], S[2, 2]) }, numeric(6)))
    list(text = ilike::write_algorithm(MCMC(recipe, initial_values = start), format = "markdown"), final = setNames(a$final$Value, a$final$Parameter)[c("t.scale", "t.mean[1]", "t.mean[2]", "t.covariance[1,1]", "t.covariance[1,2]", "t.covariance[2,2]")], trace = trace)
  }
  # the first update at which no column has moved by more than the tolerance over the window
  stops = function(x, tolerance, window) { x = as.matrix(x); for (n in (window + 1):nrow(x)) if (all(abs(sweep(x[(n - window):n, , drop = FALSE], 2, x[n, ])) <= tolerance * rep(abs(x[n, ]), each = window + 1))) return(n); NA }
  r = run("stable(0.25, 30, watch = [scale, covariance_elements])")
  wal_written(r$text, "none of these, $s$, or an element of $\\Sigma_{n}$, differs from any of its values over the last $30$ updates by more than $0.25$")
  n = stops(r$trace[, c(1, 4, 5, 6)], 0.25, 30)
  expect_true(is.finite(n) && (n < 1500))
  expect_equal(r$trace[n, ], unname(r$final), tolerance = 1e-6)
  expect_false(isTRUE(all.equal(r$trace[n - 1, ], unname(r$final))))
  # (by default the covariance matrix is watched by its determinant and its trace)
  r = run("stable(0.1, 30)")
  wal_written(r$text, "none of these, $s$, or $\\left|\\Sigma_{n}\\right|^{1 / d}$ or the average of the diagonal of $\\Sigma_{n}$, differs")
  S = r$trace[, 4:6]
  n = stops(cbind(r$trace[, 1], sqrt(S[, 1] * S[, 3] - S[, 2]^2), (S[, 1] + S[, 3]) / 2), 0.1, 30)
  expect_true(is.finite(n) && (n < 1500))
  expect_equal(r$trace[n, ], unname(r$final), tolerance = 1e-6)
})

test_that("a metric with an expression, and esjd on elements with the full metric, are written out", {
  file = function(feature) wal_file(c("model {", "  s ~ norm(0, 1)", "  for (k in 1:2) t[k] ~ norm(0, 1)", "}", "algorithm mcmc {",
    paste0("  move m = metropolis_hastings(hmc([s, t], step = 0.2, steps = 5, metric = hierarchical(blocks = [block([s]), block([t], features = [1, ", feature, "], phi = [0, 1])])))"), "  termination = iterations(50)", "}"))
  start = list(list(s = 0.4, t = c(0, 0)))
  chain = function(feature) wal_in_folder(function() { ilike::MCMC(suppressMessages(ilike::compile(file(feature))), results_name = "out", initial_values = start, seed = 1); ilike::load_mcmc_output("out")$Value })
  # (the expression s + 0 * s^2 is the feature s, whose text is tested elsewhere)
  expect_equal(chain("s + 0 * s^2"), chain("s"), tolerance = 1e-10)
  wal_written(ilike::write_algorithm(MCMC(suppressMessages(ilike::compile(file("s + s^2"))), initial_values = start), format = "markdown"),
              c("\\exp\\left(h_{2, 2}\\left(s\\right)\\right)", "$h_{2, 2}$ is the value of the expression that the file gives as feature 2 of block 2"))
  recipe = suppressMessages(ilike::compile(wal_file(c("data { y = 1 }", "model {", "  for (k in 1:2) t[k] ~ norm(0, 1)", "  y ~ norm(t[1] + t[2], 0.5)", "}", "algorithm smc {", "  for (k in 1:2) move m = metropolis(norm_rw(t[k], 0.4), smc_adapt = esjd(scale = [0.5, 2], metric = full))", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.5, 1])", "}"))))
  wal_written(ilike::write_algorithm(SMC(recipe, number_of_particles = 100), format = "markdown"), c("\\left(V^{-1}\\right)_{k k}", "the covariance matrix of all the elements of the variable"))
})

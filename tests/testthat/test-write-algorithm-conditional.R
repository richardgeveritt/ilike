# write_algorithm(): the options of conditional_smc() on a variable of the model
# (waste-free chains, a parameter sequence, a factor that is an estimate) and on
# an inner sampler that the chain holds; and proposals that are mixtures. Each
# is simulated here from the steps in the text, and compared with the engine.

wac_file = function(model, moves, data = "y = [0.9]")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste("data {", data, "}"), "model {", model, "}", "algorithm mcmc {", moves, "  sweep = deterministic(c)", "  termination = iterations(1)", "}"), f)
  f
}
wac_text = function(recipe, start, expected)
{
  text = ilike::write_algorithm(MCMC(recipe, initial_values = list(start)), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
# u after one use of the move, in many chains that start at one point
wac_engine = function(recipe, start, chains = 20000)
{
  d = tempfile()
  dir.create(d)
  old = setwd(d)
  on.exit(setwd(old))
  ilike::MCMC(recipe, results_name = "out", number_of_chains = chains, initial_values = rep(list(start), chains), seed = 11)
  o = ilike::load_mcmc_output("out")
  o$Value[(o$ParameterName == "u") & (o$Iteration == max(o$Iteration))]
}
# the largest difference of two distribution functions, on the scale of its error
wac_distance = function(a, b)
{
  at = sort(unique(c(a, b)))
  max(abs(ecdf(a)(at) - ecdf(b)(at))) / sqrt(1 / length(a) + 1 / length(b))
}
draw_one = function(p) sample.int(length(p), 1, prob = p)
# conditional systematic resampling of n from the weights W, one copy of `held` first
conditional_systematic = function(W, n, held)
{
  k = n * W[held]; b = floor(k); r = k - b
  V = if (k <= 1) runif(1, 0, k) else if (runif(1) < r * (b + 1) / k) runif(1, 0, r) else runif(1, r, 1)
  # (the particles are taken in an order that starts with the one that is held)
  order = c(held, seq_along(W)[-held])
  A = order[pmin(length(W), findInterval((seq_len(n) - 1 + V) / n, cumsum(W[order]), left.open = TRUE) + 1)]
  at = which(A == held)
  at = at[sample.int(length(at), 1)]
  A[(seq_len(n) + at - 2) %% n + 1]
}

test_that("conditional_smc with waste-free chains is the sampler in the text", {
  skip_on_cran()
  target = function(u, k) dnorm(u, 0.2, 1) * dnorm(0.9, u, 0.4)^(k / 3)
  step = function(u, k) { v = rnorm(1, u, 0.7); if (runif(1) < target(v, k) / target(u, k)) v else u }
  simulate = function(scheme, held = TRUE)
  {
    Y = array(0, c(2, 2, 3)); p = c(0, 0); ref = 2.2
    for (k in 2:1)
    {
      p[k] = sample.int(3, 1)
      Y[k, 1, p[k]] = ref
      for (l in rev(seq_len(p[k] - 1))) Y[k, 1, l] = step(Y[k, 1, l + 1], k)
      ref = Y[k, 1, 1]
    }
    X = c(ref, rnorm(5, 0.2, 1))
    before = 1
    for (k in 1:2)
    {
      W = target(X, k) / target(X, k - 1); W = W / sum(W)
      A = if (scheme == "multinomial") c(before, draw_one(W)) else conditional_systematic(W, 2, before)
      Y[k, 2, 1] = X[A[2]]
      for (l in 2:3) Y[k, 2, l] = step(Y[k, 2, l - 1], k)
      from = if (held) p[k] else 1
      if (!held) Y[k, 1, 1] = X[draw_one(W)]
      if (from < 3) for (l in (from + 1):3) Y[k, 1, l] = step(Y[k, 1, l - 1], k)
      X = c(Y[k, 1, ], Y[k, 2, ])
      before = p[k]
    }
    W = target(X, 3) / target(X, 2)
    X[draw_one(W / sum(W))]
  }
  set.seed(1)
  for (scheme in c("multinomial", "systematic"))
  {
    recipe = ilike::compile(wac_file(c("  th ~ norm(0, 1)", "  u ~ norm(th, 1)", "  y ~ norm(u, 0.4)"),
      c("  move g = metropolis(norm_rw(u, 0.7))", paste0("  move c = conditional_smc(u, particles = 6, bridges = 2, kernel = g, waste_free = 2", if (scheme == "systematic") ", resampling_scheme = systematic", ")"))))
    start = list(th = 0.2, u = 2.2)
    wac_text(recipe, start, c("in 2 waste-free chains of 3 states", "Draw $p_{k}$ uniformly from $1, \\ldots, 3$", paste("conditional", scheme, "resampling")))
    engine = wac_engine(recipe, start)
    expect_lt(wac_distance(engine, replicate(12000, simulate(scheme))), 1.95)
  }
  # (without the held chain the law is another one)
  expect_gt(wac_distance(engine, replicate(4000, simulate("multinomial", FALSE))), 3)
})

test_that("conditional_smc along a parameter, and with a factor that is an estimate, is the sampler in the text", {
  skip_on_cran()
  # the plain sampler with 3 particles; value(points, k): log densities at target k given each point's own estimate's draws
  sampler = function(current, draws_of, log_target, levels, sd, fresh_reference = FALSE)
  {
    step = function(point, k) { v = list(u = rnorm(1, point$u, sd)); v$z = draws_of(v$u); if (log(runif(1)) < log_target(v, k) - log_target(point, k)) v else point }
    last = levels - 1
    ref = vector("list", last + 1)
    ref[[last + 1]] = current
    for (k in rev(seq_len(last))) ref[[k]] = step(ref[[k + 1]], k)
    X = c(ref[1], lapply(rnorm(2, 0.2, 1), function(u) list(u = u, z = draws_of(u))))
    weigh = function(k) { l = sapply(X, log_target, k = k) - sapply(X, log_target, k = k - 1); if (max(l) == -Inf) rep(1 / 3, 3) else { e = exp(l - max(l)); e / sum(e) } }
    for (k in seq_len(last))
    {
      W = weigh(k)
      if (max(W) - min(W) > 1e-12) X = X[c(1, draw_one(W), draw_one(W))]
      X[2:3] = lapply(X[2:3], step, k = k)
      X[[1]] = if (fresh_reference) list(u = ref[[k + 1]]$u, z = draws_of(ref[[k + 1]]$u)) else ref[[k + 1]]
    }
    X[[draw_one(weigh(levels))]]$u
  }
  set.seed(2)
  moves = function(sd, how) c(paste0("  move g = metropolis(norm_rw(u, ", sd, "))"), paste0("  move c = conditional_smc(u, particles = 3, kernel = g, resampling_scheme = multinomial, ", how, ")"))

  e = c(Inf, 1.5, 0.5)
  recipe = ilike::compile(wac_file(c("  th ~ norm(0, 1)", "  u ~ norm(th, 1)", "  y ~ abc_gaussian(u, epsilon)"), moves(0.6, "sequence = parameter(epsilon, [Inf, 1.5, 0.5])")))
  start = list(th = 0.2, u = 2, epsilon = 0.5)
  wac_text(recipe, start, c("\\left(s_{1}, \\ldots, s_{2}\\right) = \\left(1.5, 0.5\\right)", "Here $s$ is `epsilon`, which $f_{\\mathrm{y}}$ reads."))
  along = function(p, k) dnorm(p$u, 0.2, 1, log = TRUE) + (if (is.finite(e[k + 1])) dnorm(0.9, p$u, e[k + 1], log = TRUE) else 0)
  engine = wac_engine(recipe, start)
  expect_lt(wac_distance(engine, replicate(8000, sampler(list(u = 2, z = 0), function(u) 0, along, 2, 0.6))), 1.95)
  e = c(Inf, 0.5, 0.5) # (another middle value is another law)
  expect_gt(wac_distance(engine, replicate(8000, sampler(list(u = 2, z = 0), function(u) 0, along, 2, 0.6))), 2.5)

  # an estimate by two draws of z, which each particle carries
  recipe = ilike::compile(wac_file(c("  th ~ norm(0, 1)", "  u ~ norm(th, 1)", "  z ~ norm(u, 1)", "  y ~ norm(z, 0.3)", "  integrate z with is(points = 2)"), moves(0.6, "bridges = 1")))
  start = list(th = 0.2, u = 1.5)
  wac_text(recipe, start, c("The value of $f_{\\mathrm{z}}$ is an estimate, and each particle has its own.", "The estimate of the particle that is chosen at the end becomes the one that the chain holds."))
  estimated = function(p, k) dnorm(p$u, 0.2, 1, log = TRUE) + k / 2 * log(mean(dnorm(0.9, p$z, 0.3)))
  draws = function(u) rnorm(2, u, 1)
  one = function(...) sampler(list(u = 1.5, z = draws(1.5)), draws, estimated, 2, 0.6, ...)
  expect_lt(wac_distance(wac_engine(recipe, start), replicate(8000, one())), 1.95)

  # (a first value at which the data have a say, and data that do not read the parameter: the first weights divide by the
  # distribution that the first particles are drawn from, not by the target at the first value)
  recipe = ilike::compile(wac_file(c("  th ~ norm(0, 1)", "  u ~ norm(th, 1)", "  y ~ abc_gaussian(u, epsilon)", "  x ~ norm(u, 0.6)"), moves(0.6, "sequence = parameter(epsilon, [2, 1.5, 0.5])"), "y = [0.9]; x = -0.8"))
  start = list(th = 0.2, u = 0.3, epsilon = 0.5)
  wac_text(recipe, start, c("\\rho_{0}\\left(u\\right) &= p\\left(u \\mid \\text{the other parameters}\\right)", "\\left(s_{1}, \\ldots, s_{2}\\right) = \\left(1.5, 0.5\\right)"))
  e = c(2, 1.5, 0.5)
  first = function(p, k) dnorm(p$u, 0.2, 1, log = TRUE) + dnorm(-0.8, p$u, 0.6, log = TRUE) + dnorm(0.9, p$u, e[k + 1], log = TRUE)
  right = function(p, k) if (k == 0) dnorm(p$u, 0.2, 1, log = TRUE) else first(p, k)
  engine = wac_engine(recipe, start)
  law = function(target) replicate(8000, sampler(list(u = 0.3, z = 0), function(u) 0, target, 2, 0.6))
  expect_lt(wac_distance(engine, law(right)), 1.95)
  expect_gt(wac_distance(engine, law(first)), 3)
})

test_that("conditional_smc on the run of an inner sampler is the sampler in the text", {
  skip_on_cran()
  recipe = ilike::compile(wac_file(c("  th ~ norm(0, 1)", "  u ~ norm(th, 1)", "  y ~ norm(u, 0.3)",
    "  integrate u with smc(particles = 3, move = metropolis(norm_rw(u, 0.5)), sequence = annealing(power, [0, 0.3, 1]), termination = iterations(1), resampling_scheme = multinomial, keep = true)"),
    "  move c = conditional_smc(u)"))
  start = list(th = 0.2, u = 0)
  wac_text(recipe, start, c("Conditional sequential Monte Carlo, on the run of the sampler that the chain holds:", "Particle 1 is held: it is set to $\\bar{u}_{0}$ once the first particles are drawn"))
  target = function(u, l) dnorm(u, 0.2, 1) * dnorm(0.9, u, 0.3)^l
  run = function(held = NULL)
  {
    X = rnorm(3, 0.2, 1)
    if (!is.null(held)) X[1] = held[1]
    W = dnorm(0.9, X, 0.3)^0.3
    W = W / sum(W)
    A = sample.int(3, 3, TRUE, W)
    if (!is.null(held)) A[1] = 1
    Y = X[A]
    v = rnorm(3, Y, 0.5)
    move = runif(3) < target(v, 0.3) / target(Y, 0.3)
    Y[move] = v[move]
    if (!is.null(held)) Y[1] = held[2]
    V = dnorm(0.9, Y, 0.3)^0.7
    k = draw_one(V / sum(V))
    c(X[A[k]], Y[k])
  }
  set.seed(3)
  engine = wac_engine(recipe, start)
  expect_lt(wac_distance(engine, replicate(12000, run(run())[2])), 1.95)
  expect_gt(wac_distance(engine, replicate(12000, run()[2])), 2.5)
})

test_that("a mixture proposal's weights, by each rule, and the path of the point and its component", {
  skip_on_cran()
  q = function(x) cbind(dnorm(x, -1, 0.8), dnorm(x, 1.5, 1.1), dnorm(x, 0, 2))
  mixture = function(options) paste0("  proposal = mixture([norm(a, -1, 0.8), norm(a, 1.5, 1.1), norm(a, 0, 2)], weights = [1, 3, 2]", options, ")")
  posterior = function(x) dnorm(x, 0, 2) * dnorm(1.3, x, 0.6)
  file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(c("data { y = 1.3 }", "model {", "  a ~ norm(0, 2)", "  y ~ norm(a, 0.6)", "}", "algorithm s {", lines, "}"), f); f }
  d = tempfile()
  dir.create(d)
  old = setwd(d)
  on.exit(setwd(old))
  divisor = list("power(2)" = function(t, l) { o = t[cbind(seq_along(l), l)]; o * rowSums(t^2) / o^2 },
                 maximum = function(t, l) { o = t[cbind(seq_along(l), l)]; ifelse(o == apply(t, 1, max), o, Inf) },
                 groups = function(t, l) { g = c(1, 2, 1); share = attr(t, "shares"); sapply(seq_along(l), function(i) { k = g == g[l[i]]; sum(t[i, k]) / sum(share[k]) }) })
  for (rule in names(divisor))
  {
    f = file(mixture(if (rule == "groups") ", groups = [1, 2, 1]" else paste0(", heuristic = ", rule)))
    text = ilike::write_algorithm(IS(f, number_of_importance_points = 60), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "\\frac{\\gamma\\left(X_{i}\\right)}{e_{L_{i}}\\left(X_{i}\\right)}", fixed = TRUE)
    if (rule == "groups")
      expect_match(text, "$\\left\\{1, 3\\right\\}$, $\\left\\{2\\right\\}$", fixed = TRUE)
    value = ilike::IS(f, number_of_importance_points = 60, seed = 4, results_name = make.names(rule), progress = FALSE)
    o = ilike::load_smc_output(make.names(rule))
    x = o$Value[o$ParameterName == "a"]
    l = o$Value[o$ParameterName == "component"]
    share = tabulate(l, 3) / 60
    t = structure(q(x) * rep(share, each = 60), shares = share)
    w = posterior(x) / divisor[[rule]](t, l)
    expect_equal(as.numeric(value), log(mean(w)), tolerance = 1e-6, label = rule)
    expect_equal(exp(o$LogWeight[o$ParameterName == "a"]), w / sum(w), tolerance = 1e-6, label = rule)
  }
  # the path: the particles after the moves at the first target have gamma_1(. , L)
  f = file(c(mixture(", label = component, heuristic = power(2)"), "  move m = metropolis(norm_rw(a, 1.5))", "  sequence = annealing(power, [0, 0.4, 1])", "  resampling = ess(1)", "  termination = iterations(25)"))
  text = ilike::write_algorithm(SMC(f, number_of_particles = 20000), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "\\gamma_{t}\\left(X, L\\right) &= q\\left(X, L\\right)^{1 - \\lambda_{t}} \\, \\left(f_{\\mathrm{model\\_prior}}\\left(X\\right) \\, f_{\\mathrm{y}}\\left(X\\right)\\right)^{\\lambda_{t}} \\, \\nu_{L}\\left(X\\right)^{\\lambda_{t}}", fixed = TRUE)
  value = ilike::SMC(f, number_of_particles = 20000, seed = 5, results_name = "smc", smc_iterations_to_store = 3, progress = FALSE)
  expect_equal(as.numeric(value), dnorm(1.3, 0, sqrt(4.36), log = TRUE), tolerance = 0.03)
  o = ilike::load_smc_output("smc")
  # (the last generation is made by the moves at the first target, and only weighted for the last)
  o = o[o$Target == max(o$Target), ]
  x = o$Value[o$ParameterName == "a"]
  l = o$Value[o$ParameterName == "component"]
  grid = seq(-12, 12, length.out = 4001)
  t = q(grid) * rep(c(1, 3, 2) / 6, each = 4001)
  for (j in 1:3)
  {
    nu = t[, j]^2 / rowSums(t^2)
    path = function(nu) { p = t[, j]^0.6 * (posterior(grid) * nu)^0.4; approxfun(grid, cumsum(p) / sum(p)) }
    n = sum(l == j)
    expect_lt(max(abs(ecdf(x[l == j])(grid) - path(nu)(grid))) * sqrt(n), 2)
  }
  expect_gt(max(abs(ecdf(x[l == 3])(grid) - path(1)(grid))) * sqrt(n), 3)
})

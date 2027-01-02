# write_algorithm() for the adaptations to the particles in SMC: esjd, pretune and score_fit. Many small samplers are
# run by the engine and simulated in R from the text. The tuned values at each step (their mean and spread over the
# particles, as load_smc_tuning() gives them) and the last particles must have the same distributions.

in_new_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
powers = c(0.1, 0.3, 0.6, 1)
P = 24
# each run as a vector: the numbers of the tuning at each step, and then the mean and spread of the last particles
engine_runs = function(model, move, text, columns, variables, runs, iterations = 2)
  in_new_folder(c(model, "algorithm g {", paste0("  ", move), paste0("  termination = iterations(", iterations, ")"), "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])", "}"), function(file)
  {
    written = ilike::write_algorithm(SMC(file, number_of_particles = P), format = "markdown")
    expect_length(attr(written, "not_described"), 0)
    for (part in text)
      expect_match(written, part, fixed = TRUE)
    recipe = ilike::compile(file)
    t(vapply(seq_len(runs), function(s)
    {
      suppressWarnings(ilike::SMC(recipe, number_of_particles = P, seed = s, results_name = "r", progress = FALSE))
      # (read directly: load_smc_tuning() and load_smc_output() take most of the time of runs as small as these)
      skip_if_not_installed("hdf5r")
      stored = hdf5r::H5File$new(file.path("r", "ilike_smc", "output.h5"), mode = "r")
      tuning = unlist(lapply(columns, function(v) as.numeric(stored[[paste0("tuning/1/", v)]]$read())))
      x = matrix(stored[[paste0("iteration/", length(powers), "/vector_points")]]$read(), ncol = P)
      stored$close_all()
      if (s == 1)
      {
        expect_equal(tuning, as.vector(as.matrix(ilike::load_smc_tuning("r")[, columns])))
        o = ilike::load_smc_output("r")
        o = o[o$Target == max(o$Target), ]
        expect_equal(as.vector(t(x)), o$Value[order(match(o$ParameterName, variables), o$Dimension, o$Particle)])
      }
      unlink("r", recursive = TRUE)
      x = t(x)
      c(tuning, colMeans(x), apply(x, 2, sd))
    }, numeric(length(columns) * 3 + 2 * length(variables_of(variables)))))
  })
variables_of = function(variables) unlist(lapply(variables, function(v) if (v == "x") c("x1", "x2") else v))
expect_same_runs = function(seen, simulated)
{
  expect_equal(ncol(seen), ncol(simulated))
  p = vapply(seq_len(ncol(seen)), function(j) if (length(unique(c(seen[, j], simulated[, j]))) == 1) 1 else suppressWarnings(ks.test(seen[, j], simulated[, j]))$p.value, 1)
  expect_gt(min(p), 1e-4)
}

# --- the sampler, by the text ---------------------------------------------------------------------

log_mean = function(l) max(l) + log(mean(exp(l - max(l))))
stratified = function(W) pmin(findInterval((seq_along(W) - 1 + runif(length(W))) / length(W), cumsum(W), left.open = TRUE) + 1, length(W))
drawn_again = function(weights)
{
  n = length(weights)
  if (!(sum(weights) > 0)) weights = rep(1, n)
  b = pmin(findInterval((seq_len(n) - 1 + runif(1)) / n, cumsum(weights / sum(weights)), left.open = TRUE) + 1, n)
  b[sample.int(n)]
}
# draw(P): the first particles; tune(state, X, V): the settings; move(x, setting, target): list(x, jump)
sampler = function(draw, log_likelihood, log_prior, tune, move, before = NULL, full = FALSE)
{
  X = draw(P)
  W = rep(1 / P, P)
  at = 0
  state = NULL
  for (t in seq_along(powers))
  {
    l = (powers[t] - at) * apply(X, 1, log_likelihood)
    at = powers[t]
    W = W * exp(l - max(l))
    W = W / sum(W)
    if (t == length(powers)) break
    target = function(x) log_prior(x) + powers[t] * log_likelihood(x)
    centre = colSums(W * X)
    V = if (full) crossprod(sqrt(W) * sweep(X, 2, centre)) else colSums(W * sweep(X, 2, centre)^2)
    if (!is.null(before)) state = before(state, X, W, powers[t])
    if (1 / sum(W^2) < P * (1 - 1e-12)) { X = X[stratified(W), , drop = FALSE]; W = rep(1 / P, P) }
    state = tune(state, X, V, target, powers[t])
    out = lapply(1:P, function(i) move(X[i, ], state, i, target, V, powers[t]))
    X = do.call(rbind, lapply(out, function(o) o$x))
    state$score = vapply(out, function(o) o$score, 1)
  }
  c(state$trace, colMeans(X), apply(X, 2, sd))
}
simulate = function(runs, ...) do.call(rbind, lapply(seq_len(runs), function(k) sampler(...)))
# (the numbers of load_smc_tuning() are stored by column, a step after another)
by_columns = function(trace, new) { m = rbind(if (!is.null(trace)) matrix(trace, ncol = length(new)), new, deparse.level = 0); as.vector(m) }

gaussian = c("data { y = [2, -1] }", "model {", "  for (j in 1:2) x[j] ~ norm(0, 1)", "  for (j in 1:2) y[j] ~ norm(x[j], 0.5)", "}")
y = c(2, -1)
draw = function(n) matrix(rnorm(2 * n), n)
log_likelihood = function(x) sum(dnorm(y, x, 0.5, log = TRUE))
log_prior = function(x) sum(dnorm(x, log = TRUE))
score = function(x, power) -x + power * (y - x) / 0.25

esjd = function(lower, upper, a = 0, steps = NULL, sd = 0.05, most = Inf, log_uniform = FALSE) function(state, X, V, target, power)
{
  if (is.null(state$tau))
  {
    tau = if (log_uniform) exp(runif(P, log(lower), log(upper))) else runif(P, lower, upper)
    L = if (!is.null(steps)) sample(steps[1]:steps[2], P, replace = TRUE)
  }
  else
  {
    b = drawn_again(a + state$score)
    tau = pmin(most, state$tau[b] * exp(sd * rnorm(P)))
    L = if (!is.null(steps)) pmax(1, state$L[b] + sample(-1:1, P, replace = TRUE))
  }
  list(tau = tau, L = L, trace = by_columns(state$trace, c(mean(tau), sd(tau), if (!is.null(steps)) c(mean(L), sd(L)))))
}
walk = function(h, elements = FALSE) function(x, state, i, target, V, power)
{
  jumps = numeric(0)
  for (n in 1:2)
    for (k in if (elements) 1:2 else 1)
    {
      new = x
      if (elements) new[k] = x[k] + h * state$tau[i] * rnorm(1) else new = x + h * state$tau[i] * rnorm(2)
      alpha = min(1, exp(target(new) - target(x)))
      jumps = c(jumps, alpha * sum((new - x)^2 / V))
      if (runif(1) < alpha) x = new
    }
  list(x = x, score = mean(jumps))
}
leapfrog = function(x, e, L, power)
{
  r0 = r = rnorm(2)
  z = x
  for (l in seq_len(L)) { r = r + e / 2 * score(z, power); z = z + e * r; r = r + e / 2 * score(z, power) }
  list(x = z, change = sum(r0^2) / 2 - sum(r^2) / 2)
}
hmc = function(x, state, i, target, V, power)
{
  jumps = numeric(0)
  for (n in 1:2)
  {
    end = leapfrog(x, state$tau[i], state$L[i], power)
    alpha = min(1, exp(target(end$x) - target(x) + end$change))
    if (is.nan(alpha)) alpha = 0
    jumps = c(jumps, if (alpha > 0) alpha * sum((end$x - x)^2 / V) else 0)
    if (runif(1) < alpha) x = end$x
  }
  list(x = x, score = mean(jumps) / state$L[i])
}

test_that("esjd: a random walk", {
  skip_on_cran()
  set.seed(1)
  columns = c("scale.mean", "scale.sd")
  expect_same_runs(engine_runs(gaussian, "move m = metropolis(norm_rw(x, 0.8), smc_adapt = esjd(scale = [0.1, 4]))", c("$\\tau_{i} \\, h$ in place of $h$", "\\tau_{b_{i}} \\, e^{0.05 \\, \\zeta_{i}}"), columns, "x", 500),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.1, 4), walk(0.8)))
})

test_that("esjd: moves on elements", {
  skip_on_cran()
  set.seed(1)
  columns = c("scale.mean", "scale.sd")
  expect_same_runs(engine_runs(gaussian, "for (j in 1:2) move m = metropolis(norm_rw(x[j], 0.8), smc_adapt = esjd(scale = [0.1, 6], a = 0.3, perturb = 0.4))", c("over all the moves of single elements", "\\left(0.3 + \\Lambda_{j}\\right)"), columns, "x", 500),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.1, 6, a = 0.3, sd = 0.4), walk(0.8, TRUE)))
})

test_that("esjd: pcn", {
  skip_on_cran()
  set.seed(1)
  pcn = function(x, state, i, target, V, power)
  {
    jumps = numeric(0)
    for (n in 1:2)
    {
      new = sqrt(1 - state$tau[i]^2) * x + state$tau[i] * rnorm(2)
      alpha = min(1, exp(power * (log_likelihood(new) - log_likelihood(x))))
      jumps = c(jumps, alpha * sum((new - x)^2 / V))
      if (runif(1) < alpha) x = new
    }
    list(x = x, score = mean(jumps))
  }
  expect_same_runs(engine_runs(gaussian, "move m = metropolis_hastings(pcn(x, [0, 0], [[1, 0], [0, 1]], 0.9), smc_adapt = esjd(beta = [0.05, 1], initial = \"log_uniform\"))", c("$\\rho = \\sqrt{1 - \\tau_{i}^{2}}$", "\\min\\left\\{1, "), c("beta.mean", "beta.sd"), "x", 500),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.05, 1, most = 1, log_uniform = TRUE), pcn))
})

test_that("esjd: the step and the number of steps of hmc", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(gaussian, "move m = metropolis_hastings(hmc(x, step = 0.1, steps = 3), smc_adapt = esjd(step = [0.05, 1.2], steps = [1, 6]))", c("and $L = L_{i}$ steps", "divided by $L_{j}$", "D_{i}$ equal to $-1$, $0$ or $1$"), c("step.mean", "step.sd", "steps.mean", "steps.sd"), "x", 500),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.05, 1.2, steps = c(1, 6)), hmc))
})

# other moves whose settings each particle has for itself: propose(x, target, power, tau, L) gives the new value and log R
metropolis = function(propose, cost = FALSE) function(x, state, i, target, V, power)
{
  jumps = numeric(0)
  for (n in 1:2)
  {
    new = propose(x, target, power, state$tau[i], state$L[i])
    alpha = min(1, exp(new$log_ratio))
    u = new$x - x
    jumps = c(jumps, alpha * (if (is.matrix(V)) sum(u * solve(V, u)) else sum(u^2 / V)))
    if (runif(1) < alpha) x = new$x
  }
  list(x = x, score = mean(jumps) / (if (cost) state$L[i] else 1))
}
# a normal proposal with mean and covariance given by at(x)
normal_proposal = function(at) function(x, target, power, tau, L)
{
  here = at(x, power, tau)
  new = here$mean + drop(t(chol(here$C)) %*% rnorm(2))
  there = at(new, power, tau)
  log_q = function(to, from) -sum((to - from$mean) * solve(from$C, to - from$mean)) / 2 - log(det(from$C)) / 2
  list(x = new, log_ratio = target(new) - target(x) + log_q(x, there) - log_q(new, here))
}
identity = "[[1, 0], [0, 1]]"

test_that("esjd: langevin, with metric = full", {
  skip_on_cran()
  set.seed(1)
  # (correlated in the target, so that the metric matters: the two of x share an observation)
  pair = c("data { y = 1.5 }", "model {", "  for (j in 1:2) x[j] ~ norm(0, 1)", "  y ~ norm(x[1] + x[2], 0.2)", "}")
  likelihood = function(x) dnorm(1.5, sum(x), 0.2, log = TRUE)
  slope = function(x, power) -x + power * (1.5 - sum(x)) / 0.04
  langevin = metropolis(normal_proposal(function(x, power, tau) list(mean = x + tau^2 * 0.3 / 2 * slope(x, power), C = tau^2 * 0.3 * diag(2))))
  expect_same_runs(engine_runs(pair, paste0("move m = metropolis_hastings(langevin(x, ", identity, ", 0.3), smc_adapt = esjd(scale = [0.1, 2], metric = \"full\"))"), c("$\\tau_{i}^{2} s$ in place of $s$", "V^{-1}"), c("scale.mean", "scale.sd"), "x", 500),
                   simulate(1500, draw, likelihood, log_prior, esjd(0.1, 2), langevin, full = TRUE))
})

test_that("gaussian and esjd together", {
  skip_on_cran()
  set.seed(1)
  # (the two of x share an observation, so that their covariance matters)
  pair = c("data { y = 1.5 }", "model {", "  for (j in 1:2) x[j] ~ norm(0, 1)", "  y ~ norm(x[1] + x[2], 0.2)", "}")
  covariance = function(state, X, W, power)
  {
    X = sweep(X, 2, colSums(W * X))
    state$root = t(chol(1.5^2 / 2 * crossprod(sqrt(W) * X) / (1 - sum(W^2))))
    state
  }
  tune = function(state, ...) { new = esjd(0.1, 4)(state, ...); new$root = state$root; new }
  move = function(x, state, i, target, V, power)
    metropolis(function(x, target, power, tau, L) { new = x + tau * drop(state$root %*% rnorm(2)); list(x = new, log_ratio = target(new) - target(x)) })(x, state, i, target, V, power)
  expect_same_runs(engine_runs(pair, "move m = metropolis(norm_rw(x, 1), smc_adapt = [gaussian(1.5), esjd(scale = [0.1, 4])])", c("The move has 2 adaptations", "$\\tau_{i}^{2} s$ in place of $s$"), c("scale.mean", "scale.sd"), "x", 500),
                   simulate(1500, draw, function(x) dnorm(1.5, sum(x), 0.2, log = TRUE), log_prior, tune, move, covariance))
})

test_that("esjd: hop and pcn_mala", {
  skip_on_cran()
  set.seed(1)
  hop = metropolis(normal_proposal(function(x, power, tau)
  {
    g = score(x, power)
    lambda = tau
    list(mean = x, C = (lambda * 0.5 * diag(2) + (lambda^2 - lambda * 0.5) * outer(g, g) / sum(g^2)) / max(1, sqrt(sum(g^2)))^2)
  }))
  expect_same_runs(engine_runs(gaussian, "move m = metropolis_hastings(hop(x, 1, 0.5), smc_adapt = esjd(scale = [0.3, 6]))", "$\\tau_{i} \\, \\lambda$ in place of $\\lambda$", c("scale.mean", "scale.sd"), "x", 400),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.3, 6), hop))
  pcn_mala = metropolis(normal_proposal(function(x, power, d) list(mean = (2 - d) / (2 + d) * x + 2 * d / (2 + d) * (score(x, power) + x), C = 8 * d / (2 + d)^2 * diag(2))))
  expect_same_runs(engine_runs(gaussian, paste0("move m = metropolis_hastings(pcn_mala(x, [0, 0], ", identity, ", 0.5), smc_adapt = esjd(delta = [0.05, 2]))"), "\\min\\left\\{2, ", c("delta.mean", "delta.sd"), "x", 400),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.05, 2, most = 2), pcn_mala))
})

test_that("esjd: hug, and nuts", {
  skip_on_cran()
  set.seed(1)
  hug = metropolis(cost = TRUE, function(x, target, power, tau, L)
  {
    v0 = v = rnorm(2)
    z = x
    for (l in seq_len(L))
    {
      z = z + tau / 2 * v
      g = score(z, power)
      v = v - 2 * sum(g * v) / sum(g^2) * g
      z = z + tau / 2 * v
    }
    list(x = z, log_ratio = target(z) - target(x) + sum(v0^2) / 2 - sum(v^2) / 2)
  })
  expect_same_runs(engine_runs(gaussian, "move m = metropolis_hastings(hug(x, step = 0.3, steps = 3), smc_adapt = esjd(step = [0.05, 1.5], steps = [1, 5]))", "and $B = L_{i}$ bounces", c("step.mean", "step.sd", "steps.mean", "steps.sd"), "x", 400),
                   simulate(1500, draw, log_likelihood, log_prior, esjd(0.05, 1.5, steps = c(1, 5)), hug))
  nuts = function(x, e, target, power)
  {
    energy = function(s) sum(s$r^2) / 2 - target(s$x)
    step = function(s, e) { r = s$r + e / 2 * score(s$x, power); z = s$x + e * r; list(x = z, r = r + e / 2 * score(z, power)) }
    start = list(x = x, r = rnorm(2))
    H0 = energy(start)
    good = function(a, b, rho) sum(a$r * rho) > 0 && sum(b$r * rho) > 0
    joined = function(A, B) good(A$first, B$last, A$rho + B$rho) && good(A$first, B$first, A$rho + B$first$r) && good(A$last, B$last, B$rho + A$last$r)
    join = function(A, B) list(first = A$first, last = B$last, rho = A$rho + B$rho, W = A$W + B$W)
    grow = function(from, side, depth)
    {
      if (depth == 0)
      {
        s = step(from, side * e)
        if (!isTRUE(energy(s) - H0 <= 1000)) return(NULL)
        return(list(first = s, last = s, rho = s$r, W = exp(H0 - energy(s)), pick = s$x))
      }
      A = grow(from, side, depth - 1)
      if (is.null(A)) return(NULL)
      B = grow(if (side == 1) A$last else A$first, side, depth - 1)
      if (is.null(B)) return(NULL)
      pick = if (runif(1) < B$W / (A$W + B$W)) B$pick else A$pick
      if (side == -1) { C = A; A = B; B = C }
      if (!joined(A, B)) return(NULL)
      c(join(A, B), list(pick = pick))
    }
    tree = list(first = start, last = start, rho = start$r, W = 1)
    for (j in 0:3)
    {
      side = if (runif(1) < 0.5) 1 else -1
      new = grow(if (side == 1) tree$last else tree$first, side, j)
      if (is.null(new)) break
      if (runif(1) < new$W / tree$W) x = new$pick
      ok = if (side == 1) joined(tree, new) else joined(new, tree)
      tree = if (side == 1) join(tree, new) else join(new, tree)
      if (!ok) break
    }
    x
  }
  chain = function(x, state, i, target, V, power)
  {
    from = x
    for (n in 1:2) x = nuts(x, state$tau[i], target, power)
    list(x = x, score = sum((x - from)^2 / V))
  }
  expect_same_runs(engine_runs(gaussian, "move m = nuts(x, step = 0.1, max_depth = 4, smc_adapt = esjd(step = [0.01, 2]))", "before all the $N$ iterations", c("step.mean", "step.sd"), "x", 400),
                   simulate(400, draw, log_likelihood, log_prior, esjd(0.01, 2), chain))
})

median_line = function(x, y)
{
  # (the best line goes through two of the points)
  best = c(Inf, 0, 0)
  for (i in seq_along(x)[-1])
  {
    j = seq_len(i - 1)
    slope = (y[i] - y[j]) / (x[i] - x[j])
    start = y[i] - slope * x[i]
    size = colSums(abs(y - (outer(rep(1, length(x)), start) + outer(x, slope))))
    k = which.min(size)
    if (size[k] < best[1]) best = c(size[k], start[k], slope[k])
  }
  best[2:3]
}
test_that("pretune: the limits, the settings and the particles", {
  skip_on_cran()
  set.seed(1)
  pretune = function(limit, most, target = 0.9, change = 5, high = c(0.5, 0.8), low = c(0.9, 0.5)) function(state, X, V, pi, power)
  {
    if (is.null(state$limit)) { state$limit = limit; state$most = most }
    e = runif(P, 0, state$limit)
    l = sample.int(state$most, P, replace = TRUE)
    ends = lapply(1:P, function(i) leapfrog(X[i, ], e[i], l[i], power))
    D = vapply(1:P, function(i) pi(ends[[i]]$x) - pi(X[i, ]) + ends[[i]]$change, 1)
    D[is.nan(D)] = -Inf
    score = vapply(1:P, function(i) if (is.finite(D[i])) min(1, exp(D[i])) * sum((ends[[i]]$x - X[i, ])^2 / V) / l[i] else 0, 1)
    b = drawn_again(score)
    tau = e[b]
    L = l[b]
    most = state$most
    if (mean(L > high[2] * most) > high[1]) most = most + change
    else if (mean(L < low[2] * most) > low[1]) most = max(change, 1, most - change)
    good = is.finite(D)
    q = abs(log(target))
    limit = state$limit / 2
    if (sum(good) >= 10)
    {
      line = median_line(e[good]^2, abs(D[good]))
      limit = if (line[2] > 0 && q > line[1]) sqrt((q - line[1]) / line[2]) else if (line[1] >= q) state$limit / 2 else 2 * state$limit
    }
    list(tau = tau, L = L, limit = limit, most = most, trace = by_columns(state$trace, c(mean(tau), mean(L), limit, most)))
  }
  columns = c("step.mean", "steps.mean", "step_max", "steps_max")
  expect_same_runs(engine_runs(gaussian, "move m = metropolis_hastings(hmc(x, step = 0.3, steps = 3), smc_adapt = pretune(target = 0.2, max_step = 1.5, max_steps = 8, steps_change = 2, raise_share = 0.2, lower_share = 0.6))", c("$\\varepsilon^{*}$, at first $1.5$", "If more than a share $0.2$", "q = \\left|\\log 0.2\\right|"), columns, "x", 500),
                   simulate(1200, draw, log_likelihood, log_prior, pretune(1.5, 8, target = 0.2, change = 2, high = c(0.2, 0.8), low = c(0.6, 0.5)), hmc))
})

test_that("score_fit in SMC, with esjd for the step", {
  skip_on_cran()
  set.seed(1)
  funnel = c("data { y = 1.5 }", "model {", "  v ~ norm(0, 1.5)", "  z ~ norm(0, exp(v / 2))", "  y ~ norm(z, 0.6)", "}")
  likelihood = function(u) dnorm(1.5, u[2], 0.6, log = TRUE)
  prior = function(u) dnorm(u[1], 0, 1.5, log = TRUE) + dnorm(u[2], 0, exp(u[1] / 2), log = TRUE)
  slope = function(u, power) c(-u[1] / 2.25 - 0.5 + u[2]^2 * exp(-u[1]) / 2, -u[2] * exp(-u[1]) + power * (1.5 - u[2]) / 0.36)
  first = function(n) { v = rnorm(n, 0, 1.5); cbind(v, rnorm(n, 0, exp(v / 2)), deparse.level = 0) }
  # phi: of v, and the two of z
  fit = function(state, X, W, power)
  {
    phi = if (is.null(state$phi)) c(0, 0.2, -0.5) else state$phi
    order = pmin(findInterval((1:P - 0.5) / P, cumsum(W), left.open = TRUE) + 1, P)
    S = list(1, diag(2))
    level = NULL
    n = 0
    for (pass in 1:2)
      for (i in order)
      {
        n = n + 1
        u = X[i, ]
        eta = (n + 5)^-0.75
        g = slope(u, power)
        size = sqrt(sum(g^2))
        if (is.null(level)) level = size
        over = size > level
        if (over) g = g * level / size
        level = level * exp(eta * (over - 0.1))
        f = c(1, u[1])
        S[[1]] = (1 - eta) * S[[1]] + eta
        S[[2]] = (1 - eta) * S[[2]] + eta * outer(f, f)
        phi = phi - eta * c((1 - g[1]^2 * exp(-phi[1])) / S[[1]], (1 - g[2]^2 * exp(-sum(phi[2:3] * f))) * solve(S[[2]], f))
      }
    state$phi = phi
    state
  }
  mass = function(u, phi) exp(c(phi[1], phi[2] + phi[3] * u[1]))
  move = function(x, state, i, target, V, power)
  {
    phi = state$phi
    e = state$tau[i]
    energy = function(u, r) { M = mass(u, phi); -target(u) + sum(r^2 / M + log(M)) / 2 }
    kick = function(u) slope(u, power) - c(phi[3] / 2, 0)
    jumps = numeric(0)
    for (n in 1:2)
    {
      r0 = r = sqrt(mass(x, phi)) * rnorm(2)
      u = x
      for (l in 1:3)
      {
        r = r + e / 2 * kick(u)
        for (part in 1:3)
        {
          M = mass(u, phi)
          if (part == 2) u[1] = u[1] + e * r[1] / M[1]
          else { u[2] = u[2] + e / 2 * r[2] / M[2]; r[1] = r[1] + e / 4 * r[2]^2 / M[2] * phi[3] }
        }
        r = r + e / 2 * kick(u)
      }
      alpha = min(1, exp(energy(x, r0) - energy(u, r)))
      if (is.na(alpha)) alpha = 0
      jumps = c(jumps, if (alpha > 0) alpha * sum((u - x)^2 / V) else 0)
      if (runif(1) < alpha) x = u
    }
    list(x = x, score = mean(jumps) / 3)
  }
  tune = function(state, ...) { new = esjd(0.1, 1.5)(state, ...); new$phi = state$phi; new }
  metric = "metric = hierarchical(upper = [v], lower = [z], features = [1, v], phi = [0.2, -0.5])"
  expect_same_runs(engine_runs(funnel, paste0("move m = metropolis_hastings(hmc([v, z], step = 0.3, steps = 3, ", metric, "), smc_adapt = [score_fit(passes = 2), esjd(step = [0.1, 1.5])])"), c("The move has 2 adaptations to the particles", "and all of this 2 times", "go on from the values of the last target"), c("step.mean", "step.sd"), c("v", "z"), 500),
                   simulate(1500, first, likelihood, prior, tune, move, fit))
})

test_that("adaptations to the particles: what is not written out, and what stops", {
  described = function(move) in_new_folder(c(gaussian, "algorithm g {", paste0("  move m = ", move), "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.5, 1])", "}"), function(file) ilike::write_algorithm(SMC(file, number_of_particles = 20), format = "markdown"))
  expect_length(attr(described("metropolis(norm_rw(x, 1), smc_adapt = [gaussian(), esjd(scale = [0.5, 0.5])])"), "not_described"), 0)
  expect_match(described("metropolis(norm_rw(x, 1), smc_adapt = [gaussian(), esjd(scale = [0.5, 0.5])])"), "Later: the same values.", fixed = TRUE)
  expect_error(described("metropolis(norm_rw(x, 1), smc_adapt = pretune())"), "pretune is for hmc")
})

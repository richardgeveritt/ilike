# write_algorithm() for active subspaces: the subspace itself, the moves on its blocks, low_rank, and the points of
# integrate ... with is(..., as = T) with their reprojection. The subspace is found again exactly from the particles that
# the engine stores (a move of one block keeps the coordinates of the other). For the moves, many small samplers are run
# by the engine and simulated in R from the text.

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
centre = c(0.3, -0.2, 0.5)
Sigma = matrix(c(1, 0.5, 0.2, 0.5, 1.5, -0.3, 0.2, -0.3, 0.8), 3)
H = rbind(c(1, 1, 0.5), c(1, -1, 2))
y = c(1.5, 0.4)
sds = c(0.3, 1)
rows_text = function(M) paste0("[", paste0("[", apply(M, 1, paste, collapse = ", "), "]", collapse = ", "), "]")
constants = paste0("constants { vector h1 = [1, 1, 0.5]; vector h2 = [1, -1, 2]; vector m0 = [0.3, -0.2, 0.5]; matrix S0 = ", rows_text(Sigma), "; matrix I3 = ", rows_text(diag(3)), "; matrix one = [[1]] }")
observations = c("  g1 <- t(h1) %*% theta", "  y1 ~ norm(g1[1], 0.3)", "  g2 <- t(h2) %*% theta", "  y2 ~ norm(g2[1], 1)")
prior_lines = c(correlated = "  theta ~ mvnorm(m0, S0)", independent = "  for (j in 1:3) theta[j] ~ norm(0.3, 1.2)")
powers = c(0.05, 0.2, 0.5, 1)
smc_file = function(moves, subspace, iterations = 1, prior = "correlated", points = NULL, extra = NULL)
  c(constants, "data { y1 = 1.5; y2 = 0.4 }", "model {", prior_lines[[prior]], if (!is.null(points)) paste0("  integrate theta with is(points = ", points, ", anneal = inside, keep = true, as = T)"), observations, "}",
    "algorithm g {", if (!is.null(subspace)) paste0("  subspace s = active_subspace(", if (is.null(points)) "theta" else "T", ", ", subspace, ")"), if (!is.null(extra)) paste0("  ", extra), paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"),
    "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}")

written = function(file, parts, particles)
{
  text = ilike::write_algorithm(SMC(file, number_of_particles = particles), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  for (part in parts)
    expect_match(text, part, fixed = TRUE)
}
# the stored generations of a run: list(X, W, A, k)
generations = function(P)
{
  stored = hdf5r::H5File$new(file.path("r", "ilike_smc", "output.h5"), mode = "r")
  on.exit(stored$close_all())
  lapply(seq_along(powers), function(t)
  {
    g = function(name) stored[[paste0("iteration/", t, "/", name)]]$read()
    list(X = t(matrix(g("vector_points"), ncol = P)), W = exp(g("normalised_log_weights")), A = if (t > 1) g("ancestor_index") + 1, k = if (t < length(powers)) c(g("subspace_dimensions"), g("subspace_median_ess")))
  })
}

# --- by the text ----------------------------------------------------------------------------------

gradient_of = function(x) colSums(H * (y - drop(H %*% x)) / sds^2)
basis_of = function(Gamma, k)
{
  e = eigen(Gamma, symmetric = TRUE)
  k = min(if (k >= 1) k else which(cumsum(e$values) >= k * sum(e$values))[1], nrow(Gamma) - 1)
  list(vectors = e$vectors, Q = e$vectors[, seq_len(k), drop = FALSE], B = e$vectors[, (k + 1):nrow(Gamma), drop = FALSE], k = k)
}
gammas = function(X, W) { G = t(apply(X, 1, gradient_of)); crossprod(sqrt(W) * G) }

test_that("the subspace: when it is estimated, from what, and how many directions it has", {
  inactive = "move m = metropolis_hastings(prior(theta, subspace = s.inactive))"
  active = "move m = metropolis(mvnorm_rw(theta, cov = one, subspace = s.active))"
  # (for each: the setting, the basis at step t from the generations)
  cases = list(
    list("k = 0.9, estimate = adaptive", function(g, t) basis_of(gammas(g[[t]]$X, g[[t]]$W), 0.9), "\\ge 0.9 \\sum_{j} \\ell_{j}"),
    list("k = 2, estimate = adaptive", function(g, t) basis_of(gammas(g[[t]]$X, g[[t]]$W), 2), "$k = 2$"),
    list("k = 1, estimate = prior", function(g, t) basis_of(gammas(g[[1]]$X, rep(1 / 20, 20)), 1), "as they were first drawn"),
    list("k = [1, 2], estimate = prior", function(g, t) basis_of(gammas(g[[1]]$X, rep(1 / 20, 20)), c(1, 2, 2)[t]), "entry $t$ of $\\left(1, 2\\right)$"))
  for (case in cases)
    for (move in c(inactive, active))
      in_new_folder(smc_file(move, case[[1]]), function(file)
      {
        written(file, case[[3]], 20)
        ilike::SMC(file, number_of_particles = 20, seed = 3, results_name = "r", progress = FALSE)
        g = generations(20)
        for (t in 1:3)
        {
          basis = case[[2]](g, t)
          expect_equal(g[[t]]$k[1], basis$k)
          step = g[[t + 1]]$X - g[[t]]$X[g[[t + 1]]$A, ]
          expect_gt(mean(rowSums(step^2) > 0), 0.05)
          expect_lt(max(abs(step %*% (if (move == inactive) basis$Q else basis$B))), 1e-8)
        }
      })
})

# --- the samplers in R ------------------------------------------------------------------------------

stratified = function(W) pmin(findInterval((seq_along(W) - 1 + runif(length(W))) / length(W), cumsum(W), left.open = TRUE) + 1, length(W))
normal = function(C) drop(t(chol(C)) %*% rnorm(nrow(C)))
log_normal = function(x, m, C) -sum((x - m) * solve(C, x - m)) / 2 - log(det(C)) / 2
log_l = function(x) sum(dnorm(y, drop(H %*% x), sds, log = TRUE))
log_sum = function(l) max(l) + log(sum(exp(l - max(l))))

# a model is list(m, S, N): the prior of a row, and the number of rows (0: theta itself is the parameter, with one row).
# The value of a particle is a matrix with a row for each point.
prior_of = function(M, x) sum(apply(x, 1, log_normal, M$m, M$S))
level = function(M, x, power) if (M$N == 0) power * log_l(x[1, ]) else log_sum(power * apply(x, 1, log_l)) - log(M$N)
coordinates = function(M, s, x) drop(t(s$Q) %*% (x[1, ] - M$m))
log_target = function(M, s, x, power)
  prior_of(M, x) + level(M, x, power) - (if (M$N > 1) (M$N - 1) * log_normal(coordinates(M, s, x), 0 * s$k, t(s$Q) %*% M$S %*% s$Q) else 0)
gradient_all = function(M, s, x, power)
{
  l = power * apply(x, 1, log_l)
  v = exp(l - max(l))
  v = v / sum(v)
  g = -t(solve(M$S, t(x) - M$m)) + v * power * t(apply(x, 1, gradient_of))
  if (M$N > 1) g[1, ] = g[1, ] + (M$N - 1) * drop(s$Q %*% solve(t(s$Q) %*% M$S %*% s$Q, coordinates(M, s, x)))
  g
}
gain = function(M, s) M$S %*% s$Q %*% solve(t(s$Q) %*% M$S %*% s$Q)
prior_part = function(M, s) { xi = normal(M$S); xi - drop(gain(M, s) %*% (t(s$Q) %*% xi)) }
conditional_mean = function(M, s, x) M$m + drop(gain(M, s) %*% (t(s$Q) %*% (x - M$m)))
shrunk = function(Z, W)
{
  k = ncol(Z)
  omega = k / (nrow(Z) + k)
  Z = sweep(Z, 2, colSums(W * Z))
  C = crossprod(sqrt(W) * Z) / (1 - sum(W^2))
  (1 - omega) * C + omega * diag(diag(C), k)
}

# the statistics of a run: k at each step, the squared moves from the ancestor, the last particles and the evidence
statistics = function(ks, moves, X, log_z) c(ks, moves, colMeans(X), apply(X, 2, sd), log_z)
simulate_run = function(M, P, choose, moves, iterations = 1, early = TRUE, reproject = NULL, adaptations = NULL)
{
  rows = max(1, M$N)
  X = lapply(1:P, function(i) t(replicate(rows, M$m + normal(M$S))))
  W = rep(1 / P, P)
  s = NULL
  state = list()
  if (M$N > 0 && !early) { out = reproject(M, X, W, 0, 0, s); X = out$X; s = out$s }
  power = 0
  log_z = 0
  ks = jumps = NULL
  for (t in seq_along(powers))
  {
    unprojected = X
    if (M$N > 0 && early) { out = reproject(M, X, W, power, powers[t], s); X = out$X; s = out$s }
    w = vapply(X, function(x) level(M, x, powers[t]) - level(M, x, power), 1)
    total = log_sum(log(W) + w)
    log_z = log_z + total
    W = exp(log(W) + w - total)
    power = powers[t]
    last = t == length(powers)
    if (M$N > 0 && !early && !last) { out = reproject(M, X, W, power, power, s); X = out$X; s = out$s }
    # (the output has the points of the particles as the last moves left them, before the reprojection at their target:
    # a fault of the output, so that these are the particles to compare)
    stored = if (t == 1) X else unprojected
    if (t > 1) jumps = c(jumps, mean(mapply(function(a, b) mean((a - b)^2), stored, from)))
    if (last) break
    if (M$N == 0) s = choose(M, X, W, power, s, t)
    ks = c(ks, s$k)
    state = if (is.null(adaptations)) state else adaptations(M, s, X, W, state)
    if (1 / sum(W^2) < P * (1 - 1e-12)) { A = stratified(W); X = X[A]; stored = stored[A]; W = rep(1 / P, P) }
    from = stored
    if (!is.null(state$tune)) state = state$tune(state)
    state$score = numeric(P)
    for (i in 1:P)
    {
      totals = NULL
      for (n in seq_len(iterations))
        for (move in moves)
        {
          out = move(M, s, X[[i]], power, state, i)
          X[[i]] = out$x
          totals = c(totals, out$score)
        }
      if (!is.null(totals)) state$score[i] = mean(totals)
    }
  }
  statistics(ks, jumps, t(vapply(stored, function(x) colMeans(x), numeric(3))), log_z)
}
engine_runs = function(lines, text, P, runs, N = 0)
  in_new_folder(lines, function(file)
  {
    written(file, text, P)
    recipe = ilike::compile(file)
    do.call(rbind, lapply(seq_len(runs), function(seed)
    {
      log_z = suppressWarnings(ilike::SMC(recipe, number_of_particles = P, seed = seed, results_name = "r", progress = FALSE))
      g = generations(P)
      unlink("r", recursive = TRUE)
      jumps = vapply(1:3, function(t) mean((g[[t + 1]]$X - g[[t]]$X[g[[t + 1]]$A, ])^2), 1)
      last = g[[4]]$X
      if (N > 0) last = sapply(1:3, function(j) rowMeans(last[, (j - 1) * N + 1:N]))
      statistics(vapply(1:3, function(t) g[[t]]$k[1], 1), jumps, last, log_z)
    }))
  })
expect_same_runs = function(seen, simulated, drop = integer(0))
{
  expect_equal(ncol(seen), ncol(simulated))
  p = vapply(setdiff(seq_len(ncol(seen)), drop), function(j) if (length(unique(c(seen[, j], simulated[, j]))) == 1) 1 else suppressWarnings(ks.test(seen[, j], simulated[, j]))$p.value, 1)
  expect_gt(min(p), 1e-4)
}
simulated_runs = function(runs, ...) do.call(rbind, lapply(seq_len(runs), function(k) simulate_run(...)))

correlated = list(m = centre, S = Sigma, N = 0)
independent = list(m = rep(0.3, 3), S = 1.44 * diag(3), N = 0)
adaptive = function(k) function(M, X, W, power, s, t) basis_of(gammas(t(sapply(X, function(x) x[1, ])), W), k)

# the block's coordinates move by propose(z, gradient in z, log target of z), which gives list(z, log_ratio)
on_block = function(block, propose) function(M, s, x, power, state, i)
{
  Q = if (block == "active") s$Q else s$B
  z = drop(t(Q) %*% (x[1, ] - M$m))
  at = function(z1) sweep(x, 2, drop(Q %*% (z1 - z)), "+")
  f = function(z1) log_target(M, s, at(z1), power)
  new = propose(z, function(z1) drop(t(Q) %*% colSums(gradient_all(M, s, at(z1), power))), f, state, i, M, s, x)
  alpha = min(1, exp(new$log_ratio))
  list(x = if (runif(1) < alpha) at(new$z) else x, score = if (is.null(state$V)) NULL else alpha * sum((new$z - z)^2 / state$V))
}
random_walk = function(z, g, f, state, ...) { new = z + normal(state$C); list(z = new, log_ratio = f(new) - f(z)) }
by_normal = function(at) function(z, g, f, state, i, M, s, x)
{
  here = at(z, g, state, i, M, s, x)
  new = here$m + normal(here$C)
  there = at(new, g, state, i, M, s, x)
  list(z = new, log_ratio = f(new) - f(z) + log_normal(z, there$m, there$C) - log_normal(new, here$m, here$C))
}
# the inactive coordinates from the prior given the active ones
from_prior = function(rho) function(M, s, x, power, state, i)
{
  r = if (is.null(state$tau)) rho else sqrt(1 - state$tau[i]^2)
  new = t(apply(x, 1, function(v) { m = conditional_mean(M, s, v); m + r * (v - m) + sqrt(1 - r^2) * prior_part(M, s) }))
  alpha = min(1, exp(log_target(M, s, new, power) - log_target(M, s, x, power) + prior_of(M, x) - prior_of(M, new)))
  list(x = if (runif(1) < alpha) new else x, score = if (is.null(state$V)) NULL else alpha * sum((new - x)^2 / state$V))
}
all_active = function(M, s, X) t(sapply(X, function(x) coordinates(M, s, x)))
block_covariance = function(c2) function(M, s, X, W, state)
{
  Z = matrix(vapply(X, function(x) coordinates(M, s, x), numeric(s$k)), ncol = s$k, byrow = TRUE)
  state$C = c2 / s$k * shrunk(Z, W)
  state
}

test_that("moves on the blocks: prior and a random walk with gaussian, k by a share", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(smc_file(c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))", "move ma = metropolis(mvnorm_rw(theta, cov = one, subspace = s.active), smc_adapt = gaussian(1.7))", "sweep = deterministic(mi, ma)"), "k = 0.9, estimate = adaptive"),
                               c("the proposal is reversible for it", "$\\omega = k / \\left(P + k\\right)$", "`prior`"), 12, 500),
                   simulated_runs(1000, correlated, 12, adaptive(0.9), list(from_prior(0), on_block("active", random_walk)), adaptations = block_covariance(1.7^2)))
})

test_that("moves on the blocks: pcn", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(smc_file("move mi = metropolis_hastings(pcn(theta, rho = 0.6, subspace = s.inactive))", "k = 2, estimate = adaptive"), "$\\rho$: $0.6$", 12, 500),
                   simulated_runs(1000, correlated, 12, adaptive(2), list(from_prior(0.6))))
  # (the engine stops for pcn and prior on the active block)
  in_new_folder(smc_file("move ma = metropolis_hastings(pcn(theta, rho = 0.4, subspace = s.active))", "k = 2, estimate = adaptive"), function(file)
    expect_match(attr(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "not_described"), "move 1"))
})

test_that("moves on the blocks: pcn_mala and hmc", {
  skip_on_cran()
  set.seed(1)
  d = 0.8
  mala = by_normal(function(z, g, state, i, M, s, x) { V = t(s$B) %*% M$S %*% s$B; list(m = (2 - d) / (2 + d) * z + 2 * d / (2 + d) * (drop(V %*% g(z)) + z), C = 8 * d / (2 + d)^2 * V) })
  hmc = function(z, g, f, state, i, M, s, x)
  {
    r0 = r = rnorm(length(z))
    new = z
    for (l in 1:3) { r = r + 0.15 * g(new); new = new + 0.3 * r; r = r + 0.15 * g(new) }
    list(z = new, log_ratio = f(new) - f(z) + sum(r0^2) / 2 - sum(r^2) / 2)
  }
  expect_same_runs(engine_runs(smc_file(c("move mi = metropolis_hastings(pcn_mala(theta, delta = 0.8, subspace = s.inactive))", "move ma = metropolis_hastings(hmc(theta, step = 0.3, steps = 3, subspace = s.active))", "sweep = deterministic(mi, ma)"), "k = 1, estimate = adaptive", prior = "independent"),
                               c("$S = Q_{\\perp}^{\\top} \\Sigma Q_{\\perp}$", "are not independent in the prior"), 12, 500),
                   simulated_runs(1000, independent, 12, adaptive(1), list(on_block("inactive", mala), on_block("active", hmc))))
})

test_that("moves on the blocks: langevin with gaussian", {
  skip_on_cran()
  set.seed(1)
  langevin = by_normal(function(z, g, state, i, M, s, x) list(m = z + drop(state$C %*% g(z)) / 2, C = state$C))
  expect_same_runs(engine_runs(smc_file("move ma = metropolis_hastings(langevin(theta, one, 1, subspace = s.active), smc_adapt = gaussian(1.4))", "k = 2, estimate = adaptive"), "keeps the others, $\\theta_{\\perp}$", 12, 400),
                   simulated_runs(800, correlated, 12, adaptive(2), list(on_block("active", langevin)), adaptations = block_covariance(1.4^2)))
})

drawn_again = function(weights)
{
  n = length(weights)
  if (!(sum(weights) > 0)) weights = rep(1, n)
  pmin(findInterval((seq_len(n) - 1 + runif(1)) / n, cumsum(weights / sum(weights)), left.open = TRUE) + 1, n)[sample.int(n)]
}
esjd = function(lower, upper, most, values) function(M, s, X, W, state)
{
  Z = values(M, s, X)
  state$V = colSums(W * sweep(Z, 2, colSums(W * Z))^2)
  state$tune = function(state)
  {
    P = length(W)
    state$tau = if (is.null(state$tau)) runif(P, lower, upper) else pmin(most, state$tau[drawn_again(state$score)] * exp(0.05 * rnorm(P)))
    state
  }
  state
}
whole = function(M, s, X) t(sapply(X, as.vector))

test_that("esjd for pcn on the inactive block", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(smc_file("move mi = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.inactive), smc_adapt = esjd(beta = [0.05, 1]))", "k = 1, estimate = adaptive", iterations = 2), "$\\rho = \\sqrt{1 - \\tau_{i}^{2}}$", 12, 500),
                   simulated_runs(1000, correlated, 12, adaptive(1), list(from_prior(0.5)), iterations = 2, adaptations = esjd(0.05, 1, 1, whole)))
})

everything = function(at) function(M, s, x, power, state, i)
{
  f = function(z) log_target(M, s, matrix(z, 1), power)
  new = at(x[1, ], function(z) gradient_all(M, s, matrix(z, 1), power)[1, ], f, state, i)
  list(x = if (log(runif(1)) < new$log_ratio) matrix(new$z, 1) else x)
}
low_rank = function(other) function(M, s, X, W, state)
{
  Z = matrix(vapply(X, function(x) coordinates(M, s, x), numeric(s$k)), ncol = s$k, byrow = TRUE)
  state$C = s$Q %*% shrunk(Z, W) %*% t(s$Q) + other(M, s)
  state
}

test_that("low_rank with the prior's covariance", {
  skip_on_cran()
  set.seed(1)
  langevin = by_normal(function(z, g, state, i, M, s, x) list(m = z + 0.3 * drop(state$C %*% g(z)), C = 0.6 * state$C))
  expect_same_runs(engine_runs(smc_file("move m = metropolis_hastings(langevin(theta, I3, 0.6), smc_adapt = low_rank(s))", "k = 1, estimate = adaptive"), "Q_{\\perp} Q_{\\perp}^{\\top} \\Sigma Q_{\\perp} Q_{\\perp}^{\\top}", 12, 500),
                   simulated_runs(1000, correlated, 12, adaptive(1), list(everything(langevin)), adaptations = low_rank(function(M, s) s$B %*% t(s$B) %*% M$S %*% s$B %*% t(s$B))))
})

test_that("low_rank with sd", {
  skip_on_cran()
  set.seed(1)
  hmc = function(z, g, f, state, i)
  {
    r0 = r = normal(solve(state$C))
    new = z
    for (l in 1:3) { r = r + 0.2 * g(new); new = new + 0.4 * drop(state$C %*% r); r = r + 0.2 * g(new) }
    list(z = new, log_ratio = f(new) - f(z) + sum(r0 * (state$C %*% r0)) / 2 - sum(r * (state$C %*% r)) / 2)
  }
  expect_same_runs(engine_runs(smc_file("move m = metropolis_hastings(hmc(theta, step = 0.4, steps = 3), smc_adapt = low_rank(s, sd = 1.4))", "k = 1, estimate = adaptive"), "1.4^{2} \\left(\\mathbf{I} - Q Q^{\\top}\\right)", 12, 500),
                   simulated_runs(1000, correlated, 12, adaptive(1), list(everything(hmc)), adaptations = low_rank(function(M, s) 1.4^2 * (diag(3) - s$Q %*% t(s$Q)))))
})

# k by the effective sample size: X the points (a row each), power that of the weights, before: the last k (or NULL)
by_ess = function(M, vectors, X, W, power, before, floor, members, draws)
{
  who = sample.int(nrow(X), members, TRUE, W)
  xi = lapply(1:members, function(j) t(replicate(draws, normal(M$S))))
  values = list()
  F = function(k)
  {
    s = list(Q = vectors[, 1:k, drop = FALSE])
    G = gain(M, s)
    median(vapply(1:members, function(j)
    {
      points = sweep(xi[[j]] - xi[[j]] %*% s$Q %*% t(G), 2, conditional_mean(M, s, X[who[j], ]), "+")
      l = power * apply(points, 1, log_l)
      v = exp(l - max(l))
      sum(v)^2 / sum(v^2) / draws
    }, 1))
  }
  f = vapply(1:2, F, 1)
  good = f >= floor
  k = if (is.null(before)) { if (any(good)) which(good)[1] else 2 } else if (good[before]) { if (before == 2 && good[1]) 1 else before } else if (before == 1 && good[2]) 2 else 2
  list(k = k, Q = vectors[, 1:k, drop = FALSE], B = vectors[, (k + 1):3, drop = FALSE], vectors = vectors)
}
ess_run = function(floor)
{
  choose = function(floor) function(M, X, W, power, s, t)
  {
    X = t(sapply(X, function(x) x[1, ]))
    by_ess(M, basis_of(gammas(X, W), 1)$vectors, X, W, power, s$k, floor, 5, 8)
  }
  expect_same_runs(engine_runs(smc_file("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))", paste0("k = ess(", floor, ", particles = 5, draws = 8), estimate = adaptive")), c("the median of $E_{1}, \\ldots, E_{5}$", "start from the largest that is not above the last"), 12, 400),
                     simulated_runs(800, correlated, 12, choose(floor), list(from_prior(0))))
}
test_that("k by the effective sample size, with a low floor", {
  skip_on_cran()
  set.seed(1)
  ess_run(0.8)
})
test_that("k by the effective sample size, with a high floor", {
  skip_on_cran()
  set.seed(1)
  ess_run(0.95)
})

# --- points -----------------------------------------------------------------------------------------

row_weights = function(x, power) { l = power * apply(x, 1, log_l); v = exp(l - max(l)); v / sum(v) }
reprojection = function(k, floor = NULL) function(M, X, W, power, next_power, s)
{
  v = lapply(X, row_weights, power)
  kept = vapply(v, function(p) sample.int(length(p), 1, prob = p), 1L)
  Gamma = Reduce(`+`, Map(function(x, p, w) w * gammas(x, p), X, v, W))
  s = if (is.null(floor)) basis_of(Gamma, k) else by_ess(M, basis_of(Gamma, 1)$vectors, t(mapply(function(x, u) x[u, ], X, kept)), W, next_power, s$k, floor, 5, 8)
  X = Map(function(x, u) { for (n in setdiff(seq_len(nrow(x)), u)) x[n, ] = conditional_mean(M, s, x[u, ]) + prior_part(M, s); x }, X, kept)
  list(X = X, s = s)
}
fixed_points = function(k) function(M, X, W, power, next_power, s)
{
  if (!is.null(s)) return(list(X = X, s = s))
  s = basis_of(Reduce(`+`, lapply(X, function(x) gammas(x, rep(1, nrow(x))))), k)
  list(X = lapply(X, function(x) { for (n in 2:nrow(x)) x[n, ] = conditional_mean(M, s, x[1, ]) + prior_part(M, s); x }), s = s)
}
points4 = list(m = rep(0.3, 3), S = 1.44 * diag(3), N = 4)
refresh = "move r = metropolis_hastings(prior(T, subspace = s.inactive))"
walk = "move ma = metropolis(mvnorm_rw(T, cov = one, subspace = s.active), smc_adapt = gaussian(1.7))"

points_run = function(subspace, extra, text, ...)
  expect_same_runs(engine_runs(smc_file(c(refresh, walk, "sweep = deterministic(r, ma)"), subspace, prior = "independent", points = 4, extra = extra), text, 10, 400, 4),
                   simulated_runs(500, points4, 10, NULL, list(from_prior(0), on_block("active", random_walk)), adaptations = block_covariance(1.7^2), ...))
test_that("points: reprojection before the weights", {
  skip_on_cran()
  set.seed(1)
  points_run("k = 1, estimate = adaptive", "transformation = reproject(T, s)", c("They are still the weighted particles of $\\gamma_{t - 1}$", "p_{Q}\\left(T_{Q}\\right)^{-3}", "^{\\lambda}"), reproject = reprojection(1))
})
test_that("points: reprojection after the weights", {
  skip_on_cran()
  set.seed(1)
  points_run("k = 2, estimate = adaptive", "transformation = reproject(T, s, order = after_weighting)", "They are now the weighted particles of $\\gamma_{t}$", early = FALSE, reproject = reprojection(2))
})
test_that("points: a fixed subspace", {
  skip_on_cran()
  set.seed(1)
  points_run("k = 1, estimate = prior", NULL, "keep the first row of $T$", reproject = fixed_points(1))
})

test_that("points: langevin on the active block, and k by the effective sample size", {
  skip_on_cran()
  set.seed(1)
  langevin = by_normal(function(z, g, state, i, M, s, x) list(m = z + drop(state$C %*% g(z)) / 2, C = state$C))
  expect_same_runs(engine_runs(smc_file(c(refresh, "move ma = metropolis_hastings(langevin(T, one, 0.2, subspace = s.active), smc_adapt = gaussian(1.2))", "sweep = deterministic(r, ma)"), "k = ess(0.8, particles = 5, draws = 8), estimate = adaptive", prior = "independent", points = 4, extra = "transformation = reproject(T, s)"), "the row that particle $i$ keeps", 10, 400, 4),
                   simulated_runs(500, points4, 10, NULL, list(from_prior(0), on_block("active", langevin)), reproject = reprojection(1, 0.8), adaptations = block_covariance(1.2^2)))
})

fresh_rows = function(rho) function(M, s, x, power, state, i)
{
  r = if (is.null(state$tau)) rho else sqrt(1 - state$tau[i]^2)
  a = coordinates(M, s, x)
  b = a + normal(state$C)
  G = gain(M, s)
  new = t(apply(x, 1, function(v) M$m + drop(G %*% b) + r * (v - M$m - drop(G %*% a)) + sqrt(1 - r^2) * prior_part(M, s)))
  p = function(x) prior_of(M, x) - nrow(x) * log_normal(coordinates(M, s, x), 0 * s$k, t(s$Q) %*% M$S %*% s$Q)
  alpha = min(1, exp(log_target(M, s, new, power) - log_target(M, s, x, power) + p(x) - p(new)))
  list(x = if (runif(1) < alpha) new else x, score = if (is.null(state$V)) NULL else alpha * sum((new - x)^2 / state$V))
}
fresh_run = function(rho, tuning, text, adaptations)
  expect_same_runs(engine_runs(smc_file(paste0("move ma = metropolis_hastings(mvnorm_rw(T, cov = one, subspace = s.active, fresh = s.inactive", if (rho > 0) paste0(", fresh_rho = ", rho), "), smc_adapt = ", tuning, ")"),
                                        "k = 1, estimate = adaptive", prior = "independent", points = 4, extra = "transformation = reproject(T, s)", iterations = 2), text, 10, 400, 4),
                   simulated_runs(500, points4, 10, NULL, list(fresh_rows(rho)), iterations = 2, reproject = reprojection(1), adaptations = adaptations))
test_that("points: a move of the active block with new rows of a fixed correlation", {
  skip_on_cran()
  set.seed(1)
  fresh_run(0.7, "gaussian(1.7)", c("$\\rho$: $0.7$", "the density of a row in the prior given its active coordinates"), block_covariance(1.7^2))
})
test_that("points: a move of the active block with new rows, their correlation tuned", {
  skip_on_cran()
  set.seed(1)
  tuned = esjd(0.05, 1, 1, whole)
  fresh_run(0, "[gaussian(1.7), esjd(fresh = [0.05, 1])]", "$\\rho = \\sqrt{1 - \\beta_{i}^{2}}$", function(M, s, X, W, state) tuned(M, s, X, W, block_covariance(1.7^2)(M, s, X, W, state)))
})

# --- MCMC ---------------------------------------------------------------------------------------------

# (with one observation the gradient always has the direction h1, whatever the draws)
mcmc_file = function(moves, subspace = "theta", points = NULL, prior = "correlated")
  c(constants, "data { y1 = 1.5 }", "model {", prior_lines[[prior]], if (!is.null(points)) paste0("  integrate theta with is(points = ", points, ", as = T)"), observations[1:2], "}",
    "algorithm g {", paste0("  subspace s = active_subspace(", subspace, ", k = 1, estimate = prior, draws = 20)"), paste0("  ", moves), "  termination = iterations(1)", "}")
one_observation = list(Q = matrix(c(1, 1, 0.5) / 1.5), k = 1)
one_observation$B = qr.Q(qr(cbind(one_observation$Q, diag(3)[, 1:2])))[, 2:3]
chains = function(lines, name, start, text, count = 3000)
  in_new_folder(lines, function(file)
  {
    written_text = ilike::write_algorithm(MCMC(file, initial_values = list(setNames(list(start), name))), format = "markdown")
    expect_length(attr(written_text, "not_described"), 0)
    for (part in text)
      expect_match(written_text, part, fixed = TRUE)
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(setNames(list(start), name)), count), number_of_chains = count, seed = 1, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    o = o[o$ParameterName == name, ]
    sapply(seq_along(start), function(k) { part = o[o$Dimension == k, ]; part$Value[order(part$Chain)] })
  })
expect_same_points = function(seen, simulated)
{
  directions = cbind(diag(ncol(seen)), 1, rep(c(1, 1, 0.5), each = ncol(seen) / 3))
  p = vapply(seq_len(ncol(directions)), function(j) suppressWarnings(ks.test(round(seen %*% directions[, j], 9), round(simulated %*% directions[, j], 9)))$p.value, 1)
  expect_gt(min(p), 1e-4)
}
log_l1 = function(x) dnorm(1.5, sum(c(1, 1, 0.5) * x), 0.3, log = TRUE)

test_that("MCMC: the moves on the blocks, and conditional_smc on the active one", {
  skip_on_cran()
  set.seed(1)
  s = one_observation
  start = c(0.9, 0.2, 0.1)
  inactive = function(x) { new = conditional_mean(correlated, s, x) + prior_part(correlated, s); if (log(runif(1)) < log_l1(new) - log_l1(x)) new else x }
  target = function(x, power) log_normal(x, centre, Sigma) + power * log_l1(x)
  active = function(x, power, sd) { new = x + drop(s$Q) * sd * rnorm(1); if (log(runif(1)) < target(new, power) - target(x, power)) new else x }
  expect_same_points(chains(mcmc_file(c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))", "move ma = metropolis(mvnorm_rw(theta, cov = [[0.09]], subspace = s.active))", "sweep = deterministic(mi, ma)")), "theta", start, c("Estimate the subspace of $\\theta$", "of 20 draws from")),
                     t(replicate(6000, active(inactive(start), 1, 0.3))))
  # the conditional sampler: 5 particles, powers 0, 0.3, 1
  sampler = function(x)
  {
    b = drop(t(s$B) %*% (x - centre))
    precision = solve(Sigma)
    v = 1 / drop(t(s$Q) %*% precision %*% s$Q)
    m = -v * drop(t(s$Q) %*% precision %*% s$B %*% b)
    fresh = function() centre + drop(s$Q) * (m + sqrt(v) * rnorm(1)) + drop(s$B %*% b)
    held = list(active(x, 0.3, 0.5), x)
    X = c(held[1], replicate(4, fresh(), simplify = FALSE))
    W = vapply(X, function(v) exp(0.3 * log_l1(v)), 1)
    X = X[conditional_ancestors(W / sum(W), "stratified")]
    X = c(held[2], lapply(X[-1], active, 0.3, 0.5))
    W = vapply(X, function(v) exp(0.7 * log_l1(v)), 1)
    X[[sample.int(5, 1, prob = W)]]
  }
  expect_same_points(chains(mcmc_file(c("move g = metropolis(mvnorm_rw(theta, cov = [[0.25]], subspace = s.active))", "move ma = conditional_smc(theta, subspace = s.active, particles = 5, sequence = annealing([0, 0.3, 1]), kernel = g)", "sweep = deterministic(ma)")), "theta", start, "has the current inactive coordinates"),
                     t(replicate(6000, sampler(start))))
})

test_that("MCMC: points whose rows are drawn again with a move of the active block", {
  skip_on_cran()
  set.seed(1)
  s = one_observation
  M = list(m = rep(0.3, 3), S = 1.44 * diag(3), N = 3)
  start = rbind(c(0.9, 0.2, 0.4), c(1.5, 0.3, -0.7), c(0, 1, 1))
  one = function()
  {
    x = start
    for (n in 2:3) x[n, ] = conditional_mean(M, s, x[1, ]) + prior_part(M, s)
    a = coordinates(M, s, x)
    b = a + 0.5 * rnorm(1)
    G = gain(M, s)
    new = t(apply(x, 1, function(v) M$m + drop(G * b) + 0.6 * (v - M$m - drop(G * a)) + 0.8 * prior_part(M, s)))
    p = function(z) dnorm(z, 0, 1.2, log = TRUE)
    # (the prior of the points given their active coordinates cancels)
    f = function(x) log_sum(apply(x, 1, log_l1))
    as.vector(if (log(runif(1)) < f(new) - f(x) + p(b) - p(a)) new else x)
  }
  expect_same_points(chains(mcmc_file("move ma = metropolis_hastings(mvnorm_rw(T, cov = [[0.25]], subspace = s.active, fresh = s.inactive, fresh_rho = 0.6))", "T", 3, "independent"), "T", start, c("Then keep the first row of $T$", "f_{\\mathrm{theta}}\\left(X\\right) &= \\frac{1}{3}")),
                     t(replicate(6000, one())))
})

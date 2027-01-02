# write_algorithm() for active subspaces: the subspace itself, the moves on its blocks, low_rank, and the points of
# integrate ... with is(..., as = T) with their reprojection. What the engine stores is compared with the text in R:
# exactly where it can be (a move of one block keeps the coordinates of the other, and a move that is always rejected
# shows the reprojection alone); by whitening, for the covariances that are set from the particles; by many chains from
# one point, for the moves; and by whole small samplers, for the rest.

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
  skip_if_not_installed("hdf5r")
  stored = hdf5r::H5File$new(file.path("r", "ilike_smc", "output.h5"), mode = "r")
  on.exit(stored$close_all())
  lapply(seq_along(powers), function(t)
  {
    g = function(name) stored[[paste0("iteration/", t, "/", name)]]$read()
    list(X = t(matrix(g("vector_points"), ncol = P)), W = exp(g("normalised_log_weights")), W0 = exp(g("previous_normalised_log_weights")), A = if (t > 1) g("ancestor_index") + 1, k = if (t < length(powers)) c(g("subspace_dimensions"), g("subspace_median_ess")))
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
    if (M$N > 0 && early) { out = reproject(M, X, W, power, powers[t], s); X = out$X; s = out$s }
    w = vapply(X, function(x) level(M, x, powers[t]) - level(M, x, power), 1)
    total = log_sum(log(W) + w)
    log_z = log_z + total
    W = exp(log(W) + w - total)
    power = powers[t]
    last = t == length(powers)
    if (M$N > 0 && !early && !last) { out = reproject(M, X, W, power, power, s); X = out$X; s = out$s }
    if (t > 1) jumps = c(jumps, mean(mapply(function(a, b) mean((a - b)^2), X, from)))
    if (last) break
    if (M$N == 0) s = choose(M, X, W, power, s, t)
    ks = c(ks, s$k)
    state = if (is.null(adaptations)) state else adaptations(M, s, X, W, state)
    if (1 / sum(W^2) < P * (1 - 1e-12)) { A = stratified(W); X = X[A]; W = rep(1 / P, P) }
    from = X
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
  c(state$trace, statistics(ks, jumps, t(vapply(X, function(x) colMeans(x), numeric(3))), log_z))
}
engine_runs = function(lines, text, P, runs, N = 0, tuned = NULL)
  in_new_folder(lines, function(file)
  {
    written(file, text, P)
    recipe = ilike::compile(file)
    do.call(rbind, lapply(seq_len(runs), function(seed)
    {
      log_z = suppressWarnings(ilike::SMC(recipe, number_of_particles = P, seed = seed, results_name = "r", progress = FALSE))
      g = generations(P)
      tuning = if (!is.null(tuned)) { skip_if_not_installed("hdf5r"); stored = hdf5r::H5File$new(file.path("r", "ilike_smc", "output.h5"), mode = "r"); v = stored[[paste0("tuning/1/", tuned, ".mean")]]$read(); stored$close_all(); v }
      unlink("r", recursive = TRUE)
      jumps = vapply(1:3, function(t) mean((g[[t + 1]]$X - g[[t]]$X[g[[t + 1]]$A, ])^2), 1)
      last = g[[4]]$X
      if (N > 0) last = sapply(1:3, function(j) rowMeans(last[, (j - 1) * N + 1:N]))
      c(tuning, statistics(vapply(1:3, function(t) g[[t]]$k[1], 1), jumps, last, log_z))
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
    state$trace = c(state$trace, mean(state$tau))
    state
  }
  state
}
whole = function(M, s, X) t(sapply(X, as.vector))

test_that("esjd for pcn on the inactive block", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(smc_file("move mi = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.inactive), smc_adapt = esjd(beta = [0.05, 1]))", "k = 1, estimate = adaptive", iterations = 2), "$\\rho = \\sqrt{1 - \\tau_{i}^{2}}$", 12, 500, tuned = "beta"),
                   simulated_runs(1000, correlated, 12, adaptive(1), list(from_prior(0.5)), iterations = 2, adaptations = esjd(0.05, 1, 1, whole)))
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
                                        "k = 1, estimate = adaptive", prior = "independent", points = 4, extra = "transformation = reproject(T, s)", iterations = 2), text, 10, 400, 4, tuned = "fresh"),
                   simulated_runs(500, points4, 10, NULL, list(fresh_rows(rho)), iterations = 2, reproject = reprojection(1), adaptations = adaptations))
test_that("points: a move of the active block with new rows, their correlation tuned", {
  skip_on_cran()
  set.seed(1)
  tuned = esjd(0.05, 1, 1, whole)
  fresh_run(0, "[gaussian(1.7), esjd(fresh = [0.05, 1])]", "$\\rho = \\sqrt{1 - \\beta_{i}^{2}}$", function(M, s, X, W, state) tuned(M, s, X, W, block_covariance(1.7^2)(M, s, X, W, state)))
})

# --- covariances set from the particles: small steps, nearly always accepted, whitened by the text ----

expect_white = function(lines, text, P, step, runs = 150)
  in_new_folder(lines, function(file)
  {
    written(file, text, P)
    recipe = ilike::compile(file)
    z = do.call(rbind, lapply(seq_len(runs), function(seed)
    {
      suppressWarnings(ilike::SMC(recipe, number_of_particles = P, seed = seed, results_name = "r", progress = FALSE))
      g = generations(P)
      unlink("r", recursive = TRUE)
      do.call(rbind, lapply(1:3, function(t) step(g[[t]]$X, g[[t]]$W, g[[t]]$X[g[[t + 1]]$A, ], g[[t + 1]]$X, powers[t])))
    }))
    n = nrow(z)
    expect_lt(max(abs(colMeans(z))) * sqrt(n), 4.5)
    C = crossprod(z) / n
    expect_lt(max(abs(C - diag(ncol(z))) / sqrt(1 + diag(ncol(z)))) * sqrt(n), 4.5)
  })
whitened = function(steps, C) t(solve(t(chol(C)), t(steps)))

test_that("gaussian on the active block", {
  skip_on_cran()
  expect_white(smc_file("move ma = metropolis(mvnorm_rw(theta, cov = one, subspace = s.active), smc_adapt = gaussian(0.02))", "k = 2, estimate = adaptive"), "$\\omega = k / \\left(P + k\\right)$", 5, function(X, W, from, to, power)
  {
    Q = basis_of(gammas(X, W), 2)$Q
    whitened((to - from) %*% Q, 0.02^2 / 2 * shrunk(sweep(X, 2, centre) %*% Q, W))
  })
})
# (the jump is that of theta itself, as for the inactive block)
prior_active = function(rho) function(M, s, x, power, state, i)
{
  r = if (is.null(state$tau)) rho else sqrt(1 - state$tau[i]^2)
  K = t(s$Q) %*% M$S %*% s$B %*% solve(t(s$B) %*% M$S %*% s$B)
  a = coordinates(M, s, x)
  m = drop(K %*% (t(s$B) %*% (x[1, ] - M$m)))
  new = x
  new[1, ] = x[1, ] + drop(s$Q %*% (m + r * (a - m) + sqrt(1 - r^2) * normal(t(s$Q) %*% M$S %*% s$Q - K %*% t(s$B) %*% M$S %*% s$Q) - a))
  alpha = min(1, exp(level(M, new, power) - level(M, x, power)))
  list(x = if (runif(1) < alpha) new else x, score = if (is.null(state$V)) NULL else alpha * sum((new - x)^2 / state$V))
}
test_that("esjd for pcn on the active block", {
  skip_on_cran()
  set.seed(1)
  expect_same_runs(engine_runs(smc_file("move ma = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.active), smc_adapt = esjd(beta = [0.05, 1]))", "k = 2, estimate = adaptive", iterations = 2), "$\\rho = \\sqrt{1 - \\tau_{i}^{2}}$", 12, 500, tuned = "beta"),
                   simulated_runs(1000, correlated, 12, adaptive(2), list(prior_active(0.5)), iterations = 2, adaptations = esjd(0.05, 1, 1, whole)))
})
test_that("low_rank with the prior's covariance, and with sd", {
  skip_on_cran()
  for (sd in c(NA, 1.4))
    expect_white(smc_file(paste0("move m = metropolis_hastings(langevin(theta, I3, 0.0004), smc_adapt = low_rank(s", if (is.na(sd)) "" else ", sd = 1.4", "))"), "k = 1, estimate = adaptive"),
                 if (is.na(sd)) "Q_{\\perp} Q_{\\perp}^{\\top} \\Sigma Q_{\\perp} Q_{\\perp}^{\\top}" else "1.4^{2} \\left(\\mathbf{I} - Q Q^{\\top}\\right)", 5, function(X, W, from, to, power)
    {
      s = basis_of(gammas(X, W), 1)
      other = if (is.na(sd)) s$B %*% t(s$B) %*% Sigma %*% s$B %*% t(s$B) else sd^2 * (diag(3) - s$Q %*% t(s$Q))
      C = s$Q %*% shrunk(sweep(X, 2, centre) %*% s$Q, W) %*% t(s$Q) + other
      drift = 0.0002 * t(apply(from, 1, function(x) C %*% (-solve(Sigma, x - centre) + power * gradient_of(x))))
      whitened(to - from - drift, 0.0004 * C)
    })
})

# --- the reprojection alone: the only move is always rejected -----------------------------------------

# (what is stored at a target is the particles as reprojected there; their ancestors, unmoved, are what it started from)
test_that("the reprojection: the basis, the row that is kept and the rows that are drawn", {
  skip_on_cran()
  rejected = "move ma = metropolis(mvnorm_rw(T, cov = [[1e12]], subspace = s.active))"
  M = points4
  for (early in c(TRUE, FALSE))
    in_new_folder(smc_file(rejected, "k = 1, estimate = adaptive", prior = "independent", points = 4, extra = paste0("transformation = reproject(T, s", if (early) ")" else ", order = after_weighting)")), function(file)
    {
      written(file, if (early) "They are still the weighted particles of $\\gamma_{t - 1}$" else "They are now the weighted particles of $\\gamma_{t}$", 12)
      recipe = ilike::compile(file)
      surprise = expected = spread = numeric(0)
      z = NULL
      for (seed in 1:60)
      {
        suppressWarnings(ilike::SMC(recipe, number_of_particles = 12, seed = seed, results_name = "r", progress = FALSE))
        g = generations(12)
        unlink("r", recursive = TRUE)
        for (t in 2:4)
        {
          before = lapply(g[[t]]$A, function(k) matrix(g[[t - 1]]$X[k, ], 4))
          if (!early && t == 4)
          {
            expect_equal(g[[t]]$X, t(sapply(before, as.vector)), tolerance = 1e-12)
            next
          }
          power = powers[if (early) t - 1 else t]
          v = lapply(before, row_weights, power)
          s = basis_of(Reduce(`+`, Map(function(x, p, w) w * gammas(x, p), before, v, if (early) g[[t]]$W0 else g[[t]]$W)), 1)
          for (i in 1:12)
          {
            after = matrix(g[[t]]$X[i, ], 4)
            kept = which(rowSums(abs(after - before[[i]])) < 1e-9)
            expect_length(kept, 1)
            others = sweep(after[-kept, ], 2, after[kept, ])
            expect_lt(max(abs(others %*% s$Q)), 1e-7)
            p = v[[i]]
            surprise = c(surprise, p[kept])
            expected = c(expected, sum(p^2))
            spread = c(spread, sum(p^3) - sum(p^2)^2)
            z = rbind(z, sweep(after[-kept, ], 2, conditional_mean(M, s, after[kept, ])) %*% s$B / 1.2)
          }
        }
      }
      expect_lt(abs(sum(surprise - expected)) / sqrt(sum(spread)), 4)
      expect_lt(abs(mean(z)) * sqrt(length(z)), 4)
      expect_lt(abs(mean(z^2) - 1) * sqrt(length(z) / 2), 4)
    })
})

# --- the moves: many chains of MCMC from one point ----------------------------------------------------

# (with one observation the gradient always has the direction h1, whatever the draws)
mcmc_file = function(moves, points = NULL, prior = "correlated")
  c(constants, "data { y1 = 1.5 }", "model {", prior_lines[[prior]], if (!is.null(points)) paste0("  integrate theta with is(points = ", points, ", as = T)"), "  g1 <- t(h1) %*% theta", "  y1 ~ norm(g1[1], 1.5)", "}",
    "algorithm g {", paste0("  subspace s = active_subspace(", if (is.null(points)) "theta" else "T", ", k = 1, estimate = prior, draws = 20)"), paste0("  ", moves), "  termination = iterations(1)", "}")
one_observation = list(Q = matrix(c(1, 1, 0.5) / 1.5), k = 1)
one_observation$B = qr.Q(qr(cbind(one_observation$Q, diag(3)[, 1:2])))[, 2:3]
log_l1 = function(x) dnorm(1.5, sum(c(1, 1, 0.5) * x), 1.5, log = TRUE)
gradient_l1 = function(x) c(1, 1, 0.5) * (1.5 - sum(c(1, 1, 0.5) * x)) / 2.25
chains = function(lines, start, text, count = 4000)
  in_new_folder(lines, function(file)
  {
    name = if (is.matrix(start)) "T" else "theta"
    out = ilike::write_algorithm(MCMC(file, initial_values = list(setNames(list(start), name))), format = "markdown")
    expect_length(attr(out, "not_described"), 0)
    for (part in text)
      expect_match(out, part, fixed = TRUE)
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(setNames(list(start), name)), count), number_of_chains = count, seed = 1, results_name = "r", progress = FALSE))
    stored = ilike::load_mcmc_output("r")
    stored = stored[stored$ParameterName == name, ]
    sapply(seq_along(start), function(k) { part = stored[stored$Dimension == k, ]; part$Value[order(part$Chain)] })
  })
expect_same_points = function(seen, one, start)
{
  simulated = t(replicate(8000, as.vector(one())))
  rows = ncol(seen) / 3
  summed = function(v) rep(v, each = rows)
  directions = cbind(diag(ncol(seen)), summed(c(1, 1, 1)), summed(c(1, 1, 0.5)), if (rows == 1) one_observation$B, if (rows > 1) c(1, -1, rep(0, ncol(seen) - 2)))
  p = vapply(seq_len(ncol(directions)), function(j) suppressWarnings(ks.test(round(seen %*% directions[, j], 9), round(simulated %*% directions[, j], 9)))$p.value, 1)
  expect_gt(min(p), 1e-4)
  # (and the share of the chains that did not move)
  if (rows == 1)
  {
    still = function(m) mean(rowSums(abs(sweep(m, 2, start))) < 1e-9)
    expect_lt(abs(still(seen) - still(simulated)), 4.5 * sqrt(0.25 * (1 / nrow(seen) + 1 / nrow(simulated))))
  }
}
accept = function(x, new, log_ratio) if (log(runif(1)) < log_ratio) new else x

test_that("the moves on the blocks of a vector", {
  skip_on_cran()
  set.seed(1)
  s = one_observation
  start = c(-0.5, 1.6, 1.4)
  M = correlated
  compare = function(moves, one, text, ...) expect_same_points(chains(mcmc_file(moves, ...), start, text), one, start)
  prior_block = function(rho) function() { m = conditional_mean(M, s, start); new = m + rho * (start - m) + sqrt(1 - rho^2) * prior_part(M, s); accept(start, new, log_l1(new) - log_l1(start)) }
  compare("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))", prior_block(0), c("the proposal is reversible for it", "`prior`"))
  compare("move mi = metropolis_hastings(pcn(theta, rho = 0.6, subspace = s.inactive))", prior_block(0.6), "$\\rho$: $0.6$")
  # (the active block: a normal given the other coordinates)
  prior_active = function(rho) function()
  {
    b = drop(t(s$B) %*% (start - M$m))
    K = t(s$Q) %*% M$S %*% s$B %*% solve(t(s$B) %*% M$S %*% s$B)
    m = drop(K %*% b)
    v = drop(t(s$Q) %*% M$S %*% s$Q - K %*% t(s$B) %*% M$S %*% s$Q)
    a = drop(t(s$Q) %*% (start - M$m))
    new = start + drop(s$Q) * (rnorm(1, m + rho * (a - m), sqrt((1 - rho^2) * v)) - a)
    accept(start, new, log_l1(new) - log_l1(start))
  }
  compare("move ma = metropolis_hastings(prior(theta, subspace = s.active))", prior_active(0), c("from which the proposal is a draw", "`prior`"))
  compare("move ma = metropolis_hastings(pcn(theta, rho = 0.6, subspace = s.active))", prior_active(0.6), "$\\rho$: $0.6$")
  # the coordinates of a block, by a normal proposal at(z, gradient in z)
  block = function(Q, M, at) function()
  {
    f = function(x) log_normal(x, M$m, M$S) + log_l1(x)
    z = drop(t(Q) %*% (start - M$m))
    point = function(z1) start + drop(Q %*% (z1 - z))
    g = function(z1) drop(t(Q) %*% (-solve(M$S, point(z1) - M$m) + gradient_l1(point(z1))))
    here = at(z, g)
    new = here$m + normal(here$C)
    there = at(new, g)
    accept(start, point(new), f(point(new)) - f(start) + log_normal(z, there$m, there$C) - log_normal(new, here$m, here$C))
  }
  compare("move ma = metropolis(mvnorm_rw(theta, cov = [[0.8]], subspace = s.active))", block(s$Q, M, function(z, g) list(m = z, C = matrix(0.8))), "keeps the others, $\\theta_{\\perp}$")
  compare("move ma = metropolis_hastings(langevin(theta, one, 0.7, subspace = s.active))", block(s$Q, M, function(z, g) list(m = z + 0.35 * g(z), C = matrix(0.7))), "gradient in $\\theta_{Q}$")
  d = 0.8
  V = 1.44 * diag(2)
  compare("move mi = metropolis_hastings(pcn_mala(theta, delta = 0.8, subspace = s.inactive))", block(s$B, independent, function(z, g) list(m = (2 - d) / (2 + d) * z + 2 * d / (2 + d) * (1.44 * g(z) + z), C = 8 * d / (2 + d)^2 * V)),
          c("$S = Q_{\\perp}^{\\top} \\Sigma Q_{\\perp}$", "are not independent in the prior"), prior = "independent")
  hmc = function()
  {
    f = function(x) log_normal(x, M$m, M$S) + log_l1(x)
    g = function(x) sum(s$Q * (-solve(M$S, x - M$m) + gradient_l1(x)))
    r0 = r = rnorm(1)
    x = start
    for (l in 1:3) { r = r + 0.25 * g(x); x = x + 0.5 * r * drop(s$Q); r = r + 0.25 * g(x) }
    accept(start, x, f(x) - f(start) + r0^2 / 2 - r^2 / 2)
  }
  compare("move ma = metropolis_hastings(hmc(theta, step = 0.5, steps = 3, subspace = s.active))", hmc, "$\\theta_{Q}$")
  # the conditional sampler: 5 particles, powers 0, 0.3, 1
  target = function(x, power) log_normal(x, centre, Sigma) + power * log_l1(x)
  active = function(x, power, sd) { new = x + drop(s$Q) * sd * rnorm(1); accept(x, new, target(new, power) - target(x, power)) }
  sampler = function()
  {
    b = drop(t(s$B) %*% (start - centre))
    precision = solve(Sigma)
    v = 1 / drop(t(s$Q) %*% precision %*% s$Q)
    m = -v * drop(t(s$Q) %*% precision %*% s$B %*% b)
    fresh = function() centre + drop(s$Q) * (m + sqrt(v) * rnorm(1)) + drop(s$B %*% b)
    held = list(active(start, 0.3, 0.5), start)
    X = c(held[1], replicate(4, fresh(), simplify = FALSE))
    W = vapply(X, function(v) exp(0.3 * log_l1(v)), 1)
    X = X[conditional_ancestors(W / sum(W), "systematic")]
    X = c(held[2], lapply(X[-1], active, 0.3, 0.5))
    W = vapply(X, function(v) exp(0.7 * log_l1(v)), 1)
    X[[sample.int(5, 1, prob = W)]]
  }
  compare(c("move g = metropolis(mvnorm_rw(theta, cov = [[0.25]], subspace = s.active))", "move ma = conditional_smc(theta, subspace = s.active, particles = 5, sequence = annealing([0, 0.3, 1]), kernel = g)", "sweep = deterministic(ma)"), sampler, "has the current inactive coordinates")
})

test_that("the moves on the blocks of points", {
  skip_on_cran()
  set.seed(1)
  s = one_observation
  M = list(m = rep(0.3, 3), S = 1.44 * diag(3), N = 3)
  start = rbind(c(1.6, 1.2, 1.4), c(1.5, 0.3, -0.7), c(0, 1, 1))
  shared = function() { x = start; for (n in 2:3) x[n, ] = conditional_mean(M, s, x[1, ]) + prior_part(M, s); x }
  density = function(x) log_sum(apply(x, 1, log_l1)) + prior_of(M, x) - 2 * dnorm(coordinates(M, s, x), 0, 1.2, log = TRUE)
  compare = function(move, one, text) expect_same_points(chains(mcmc_file(move, 3, "independent"), start, text), one, start)
  compare("move r = metropolis_hastings(prior(T, subspace = s.inactive))", function()
  {
    x = shared()
    new = t(apply(x, 1, function(v) conditional_mean(M, s, v) + prior_part(M, s)))
    accept(x, new, density(new) - density(x) + prior_of(M, x) - prior_of(M, new))
  }, c("Then keep the first row of $T$", "f_{\\mathrm{theta}}\\left(X\\right) &= \\frac{1}{3}"))
  compare("move ma = metropolis(mvnorm_rw(T, cov = [[0.8]], subspace = s.active))", function() { x = shared(); new = sweep(x, 2, drop(s$Q) * sqrt(0.8) * rnorm(1), "+"); accept(x, new, density(new) - density(x)) }, "for all $n$")
  gradient = function(x)
  {
    v = exp(apply(x, 1, log_l1))
    sum((colSums(-(x - 0.3) / 1.44) + colSums(v / sum(v) * t(apply(x, 1, gradient_l1)))) * s$Q) + 2 * coordinates(M, s, x) / 1.44
  }
  compare("move ma = metropolis_hastings(langevin(T, one, 0.7, subspace = s.active))", function()
  {
    x = shared()
    step = 0.35 * gradient(x) + sqrt(0.7) * rnorm(1)
    new = sweep(x, 2, drop(s$Q) * step, "+")
    accept(x, new, density(new) - density(x) + dnorm(-step, 0.35 * gradient(new), sqrt(0.7), log = TRUE) - dnorm(step, 0.35 * gradient(x), sqrt(0.7), log = TRUE))
  }, "gradient in $T_{Q}$")
  for (rho in c(0, 0.6))
    compare(paste0("move ma = metropolis_hastings(mvnorm_rw(T, cov = [[0.8]], subspace = s.active, fresh = s.inactive", if (rho > 0) ", fresh_rho = 0.6", "))"), function()
    {
      x = shared()
      a = coordinates(M, s, x)
      b = a + sqrt(0.8) * rnorm(1)
      G = gain(M, s)
      new = t(apply(x, 1, function(v) M$m + drop(G * b) + rho * (v - M$m - drop(G * a)) + sqrt(1 - rho^2) * prior_part(M, s)))
      p = function(x) prior_of(M, x) - 3 * dnorm(coordinates(M, s, x), 0, 1.2, log = TRUE)
      accept(x, new, density(new) - density(x) + p(x) - p(new))
    }, "the density of a row in the prior given its active coordinates")
})

test_that("subspaces: what is not written out, and what stops", {
  # (pcn on the active block of points)
  in_new_folder(smc_file("move ma = metropolis_hastings(pcn(T, rho = 0.4, subspace = s.active))", "k = 1, estimate = adaptive", prior = "independent", points = 4, extra = "transformation = reproject(T, s)"), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "active block of points is not available")
    expect_error(ilike::SMC(file, number_of_particles = 10, seed = 1), "the active block of a points variable are not available")
  })
  in_new_folder(smc_file("move ma = metropolis(mvnorm_rw(T, cov = one, subspace = s.active))", "k = 1, estimate = adaptive", prior = "independent", points = 4), function(file)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "needs transformation = reproject"))
})

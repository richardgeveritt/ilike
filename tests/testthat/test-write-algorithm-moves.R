# write_algorithm() for the thermostats, hug, hop, pcn_mala, the proposals for discrete variables, and the moves with
# an acceptance step of their own. Many chains are started from one point; the text's formulas, simulated here in R,
# have to give the same distribution after a few uses of the move.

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
all_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# the variable after n uses of the move, in many chains from one point: a row for each chain
many_chains = function(file, name, start, n, chains = 4000)
{
  suppressWarnings(ilike::MCMC(file, initial_values = rep(list(setNames(list(start), name)), chains), number_of_chains = chains, seed = 1, results_name = "r", progress = FALSE))
  o = ilike::load_mcmc_output("r")
  o = o[o$ParameterName == name & o$Iteration == n, ]
  sapply(seq_along(start), function(k) { part = o[o$Dimension == k, ]; part$Value[order(part$Chain)] })
}
same_distribution = function(seen, simulated)
{
  expect_equal(nrow(seen), 4000)
  for (v in list(c(1, 0), c(0, 1), c(1, 1)))
    expect_gt(suppressWarnings(ks.test(seen %*% v, simulated %*% v))$p.value, 1e-3)
}
compare_moves = function(model, cases, start, name = "v")
  for (case in cases)
    in_new_folder(c(model, "algorithm g {", paste0("  move m = ", case[[1]]), paste0("  termination = iterations(", case[[2]], ")"), "}"), function(file)
    {
      text = ilike::write_algorithm(MCMC(file, initial_values = list(setNames(list(start), name))), format = "markdown")
      all_written(text, case[[4]])
      seen = many_chains(file, name, start, case[[2]])
      set.seed(3)
      same_distribution(seen, t(replicate(6000, case[[3]]())))
    })

normal = function(C) as.vector(t(chol(C)) %*% rnorm(nrow(C)))
log_normal = function(y, mean, C) -0.5 * sum((y - mean) * solve(C, y - mean)) - 0.5 * log(det(C))
mu = c(0.2, -0.1)
Q = matrix(c(1, 0.3, 0.3, 0.5), 2)
model = c("data { y = 1.5; m = [0.2, -0.1]; S = [[1, 0.3], [0.3, 0.5]] }", "model {", "  v ~ mvnorm(m, S)", "  y ~ norm(v[1] * v[2], 0.6)", "}")
C = matrix(c(0.8, 0.2, 0.2, 0.4), 2)
log_prior = function(x) log_normal(x, mu, Q)
log_f = function(x) log_prior(x) + dnorm(1.5, x[1] * x[2], 0.6, log = TRUE)
gradient = function(x) -solve(Q, x - mu) + (1.5 - x[1] * x[2]) / 0.36 * x[2:1]
start = c(1.2, 0.4)

# n uses of a thermostat (fixed: sghmc's friction), by the text
thermostat = function(x, n, h, force, C, sigma = 1, mass = 10, friction = NULL, first_order = FALSE, noise = 0)
{
  d = length(x)
  fixed = !is.null(friction)
  xi = if (fixed) friction else sigma^2 / 2
  if (fixed) sigma = sqrt(2 * (friction - noise))
  M = solve(C)
  p = normal(M)
  b = numeric(0)
  heat = function(size) if (!fixed) xi <<- xi + size / mass * (sum(p * (C %*% p)) - d)
  for (k in 1:n)
  {
    F = force(x)
    if (is.list(F))
    {
      b = c(b, h / (8 * d) * sum(diag(C) * (F[[1]] - F[[2]])^2))
      sigma = sqrt(2 * max(xi - mean(b), 0))
      F = (F[[1]] + F[[2]]) / 2
    }
    if (first_order)
    {
      p = p + h * F - h * xi * p + sqrt(h) * sigma * normal(M)
      x = x + h * as.vector(C %*% p)
      heat(h)
    }
    else
    {
      p = p + (if (k == 1) h / 2 else h) * F
      x = x + h / 2 * as.vector(C %*% p)
      heat(h / 2)
      p = exp(-xi * h) * p + sigma * sqrt((1 - exp(-2 * xi * h)) / (2 * xi)) * normal(M)
      heat(h / 2)
      x = x + h / 2 * as.vector(C %*% p)
    }
  }
  x
}

test_that("adaptive_langevin and sghmc: a few uses of the move, from one point", {
  skip_on_cran()
  noisy = function(s) function(x) gradient(x) + s * normal(solve(C))
  pair = function(s) function(x) list(noisy(sqrt(2) * s)(x), noisy(sqrt(2) * s)(x))
  by_values = function(x) rowMeans(replicate(3, { u = rnorm(2); (log_f(x + 0.01 * u) - log_f(x - 0.01 * u)) / 0.02 * u }))
  compare_moves(model, list(
    list("unadjusted(adaptive_langevin(v, step = 0.3, mass = [[0.8, 0.2], [0.2, 0.4]], mu = 0.5, sigma = 1.3))", 5, function() thermostat(start, 5, 0.3, gradient, C, 1.3, 0.5), c("the mass of the thermostat: $0.5$", "There is no acceptance step")),
    list("unadjusted(adaptive_langevin(v, step = 0.2, mass = [[0.8, 0.2], [0.2, 0.4]], mu = 0.5, integrator = pad, gradient_noise = 1))", 5, function() thermostat(start, 5, 0.2, noisy(1), C, 1, 0.5, first_order = TRUE), "F &= \\nabla \\log \\pi\\left(v\\right) + s \\, \\zeta"),
    list("unadjusted(adaptive_langevin(v, step = 0.3, mu = 0.5, gradient = zeroth_order(mu = 0.01, repeats = 3, factors = all)))", 4, function() thermostat(start, 4, 0.3, by_values, diag(2), 1, 0.5), "F &= g"),
    list("unadjusted(sghmc(v, step = 0.3, mass = [[0.8, 0.2], [0.2, 0.4]], friction = 1.5, noise = 0.6))", 5, function() thermostat(start, 5, 0.3, gradient, C, friction = 1.5, noise = 0.6), "\\sqrt{2 \\left(\\xi - B\\right)}"),
    list("unadjusted(sghmc(v, step = 0.2, integrator = euler))", 5, function() thermostat(start, 5, 0.2, gradient, diag(2), friction = 1, first_order = TRUE), "- h \\, \\xi \\, p"),
    list("unadjusted(sghmc(v, step = 0.3, mass = [[0.8, 0.2], [0.2, 0.4]], noise = estimate, gradient_noise = 1.5))", 5, function() thermostat(start, 5, 0.3, pair(1.5), C, friction = 1), "$F_{a}$ and $F_{b}$ are two independent estimates")), start)
})

test_that("sghmc with its noise estimated from two halves of a minibatch", {
  skip_on_cran()
  y = c(0.3, 1.9, -0.7, 2.4, 0.8, 1.1, -1.5, 3.0, 0.2, 1.4)
  half = function(x) { batch = sample(10, 2); -x + 5 * sum(y[batch] - x[1] * x[2]) / 4 * x[2:1] }
  compare_moves(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  for (j in 1:2) v[j] ~ norm(0, 1)", "  for (i in 1:10) y[i] ~ norm(v[1] * v[2], 2)", "}"),
                list(list("unadjusted(sghmc(v, step = 0.2, noise = estimate, subsample = 4))", 5, function() thermostat(start, 5, 0.2, function(x) list(half(x), half(x)), diag(2), friction = 1), "each from a minibatch of 2 terms")), start)
})

decide = function(x, y, log_r) if (log(runif(1)) < log_r) y else x
hug = function(x, step, B, C, jitter = 0)
{
  step = step * runif(1, 1 - jitter, 1 + jitter)
  v0 = v = normal(C)
  y = x
  for (l in 1:B)
  {
    middle = y + step / 2 * v
    g = gradient(middle)
    Cg = as.vector(C %*% g)
    v = v - 2 * sum(g * v) / sum(g * Cg) * Cg
    y = middle + step / 2 * v
  }
  decide(x, y, log_f(y) - log_f(x) + sum(v0 * solve(C, v0)) / 2 - sum(v * solve(C, v)) / 2)
}
hop_covariance = function(x, lambda, kappa, C)
{
  L = t(chol(C))
  g = as.vector(t(L) %*% gradient(x))
  e = g / sqrt(sum(g^2))
  L %*% (lambda * kappa * diag(2) + (lambda^2 - lambda * kappa) * outer(e, e)) %*% t(L) / max(1, sum(g^2))
}
# one use of a move with a normal proposal: law(x) its mean and covariance; the new value and alpha
normal_move = function(x, law)
{
  there = law(x)
  y = there$mean + normal(there$C)
  back = law(y)
  log_r = log_f(y) - log_f(x) + log_normal(x, back$mean, back$C) - log_normal(y, there$mean, there$C)
  list(x = decide(x, y, log_r), alpha = min(1, exp(log_r)))
}

test_that("hug, hop and pcn_mala: one use of the move, from one point", {
  skip_on_cran()
  pcn = function(x) { d = 0.7; list(mean = mu + (2 - d) / (2 + d) * (x - mu) + 2 * d / (2 + d) * (as.vector(Q %*% gradient(x)) + x - mu), C = 8 * d / (2 + d)^2 * Q) }
  adapted_hop = function(rate)
  {
    x = start
    s = 1.5^2
    for (n in 1:5)
    {
      step = normal_move(x, function(z) list(mean = z, C = hop_covariance(z, sqrt(s), 0.8, C)))
      x = step$x
      s = exp(log(s) + 1.4 * (n + 1)^-0.6 * (step$alpha - rate))
    }
    x
  }
  compare_moves(model, list(
    list("metropolis_hastings(hug(v, step = 0.4, steps = 3, mass = [[0.8, 0.2], [0.2, 0.4]]))", 1, function() hug(start, 0.4, 3, C), "the number of bounces: $3$"),
    list("metropolis_hastings(hug(v, step = 0.4, length = 1.7, jitter = 0.5))", 1, function() hug(start, 0.4, 4, diag(2), 0.5), "between $0.5 \\, \\delta$ and $1.5 \\, \\delta$"),
    list("metropolis_hastings(hop(v, 1.5, 0.8, [[0.8, 0.2], [0.2, 0.4]]))", 1, function() normal_move(start, function(z) list(mean = z, C = hop_covariance(z, 1.5, 0.8, C)))$x, "This is the Hop proposal"),
    list("metropolis_hastings(hop(v, 1.5, 0.8, [[0.8, 0.2], [0.2, 0.4]]), adapt = scale(target = 0.6, C = 1.4))", 5, function() adapted_hop(0.6), "Here $s = \\lambda^{2}$."),
    list("metropolis_hastings(pcn_mala(v, [0.2, -0.1], [[1, 0.3], [0.3, 0.5]], 0.7))", 1, function() normal_move(start, pcn)$x, "\\frac{\\sqrt{8 \\delta}}{2 + \\delta}")), start)
})

# the same table of values, for a discrete variable
same_table = function(seen, simulated)
{
  key = function(m) apply(m, 1, paste, collapse = "")
  all = sort(unique(c(key(seen), key(simulated))))
  counts = rbind(table(factor(key(seen), all)), table(factor(key(simulated), all)))
  expect_gt(suppressWarnings(chisq.test(counts[, colSums(counts) > 10], simulate.p.value = FALSE))$p.value, 1e-3)
}

test_that("gibbs_with_gradients, discrete_langevin, grid and grid_rw: one use of the move, from one point", {
  skip_on_cran()
  discrete = function(model, cases, start, name)
    for (case in cases)
      in_new_folder(c(model, "algorithm g {", paste0("  move m = ", case[[1]]), "  termination = iterations(1)", "}"), function(file)
      {
        all_written(ilike::write_algorithm(MCMC(file, initial_values = list(setNames(list(start), name))), format = "markdown"), case[[3]])
        seen = many_chains(file, name, start, 1)
        set.seed(3)
        same_table(seen, matrix(replicate(6000, case[[2]]()), nrow = 6000, byrow = TRUE))
      })
  # 0 and 1
  f = function(s) sum(dbinom(s, 1, 0.4, log = TRUE)) + dnorm(1.6, s[1] + 2 * s[2], 1, log = TRUE)
  D = function(s) (1 - 2 * s) * (log(0.4 / 0.6) + (1.6 - s[1] - 2 * s[2]) * c(1, 2, 0))
  flip_one = function(s)
  {
    rho = function(z) { w = exp(D(z) / 2); w / sum(w) }
    i = sample(3, 1, prob = rho(s))
    y = replace(s, i, 1 - s[i])
    decide(s, y, f(y) - f(s) + log(rho(y)[i] / rho(s)[i]))
  }
  flip_each = function(s, a)
  {
    rho = function(z) 1 / (1 + exp(-D(z) / 2 + 1 / (2 * a)))
    flipped = runif(3) < rho(s)
    y = ifelse(flipped, 1 - s, s)
    q = function(z) sum(log(ifelse(flipped, rho(z), 1 - rho(z))))
    decide(s, y, f(y) - f(s) + q(y) - q(s))
  }
  one = c(1, 0, 0)
  discrete(c("data { y = 1.6 }", "model {", "  for (j in 1:3) s[j] ~ bern(0.4)", "  y ~ norm(s[1] + 2 * s[2], 1)", "}"),
           list(list("metropolis_hastings(gibbs_with_gradients(s))", function() flip_one(one), "One element is flipped"),
                list("metropolis_hastings(discrete_langevin(s, step = 0.8))", function() flip_each(one, 0.8), "Each element is flipped independently")), one, "s")
  # categories
  a = c(-1, 0.5, 2)
  prior = c(0.2, 0.3, 0.5)
  f = function(s) sum(log(prior[s])) + dnorm(1.6, a[s[1]] + a[s[2]], 1, log = TRUE)
  D = function(s) { G = rbind(log(prior) + (1.6 - sum(a[s])) * a, log(prior) + (1.6 - sum(a[s])) * a); G - G[cbind(1:2, s)] }
  change_one = function(s)
  {
    rho = function(z) { w = exp(D(z) / 2); w[cbind(1:2, z)] = 0; w / sum(w) }
    j = sample(6, 1, prob = rho(s))
    i = (j - 1) %% 2 + 1
    y = replace(s, i, (j - 1) %/% 2 + 1)
    decide(s, y, f(y) - f(s) + log(rho(y)[i, s[i]] / rho(s)[i, y[i]]))
  }
  change_each = function(s, step)
  {
    rho = function(z) { w = exp(D(z) / 2 - (col(D(z)) != z) / (2 * step)); w / rowSums(w) }
    y = apply(rho(s), 1, function(p) sample(3, 1, prob = p))
    decide(s, y, f(y) - f(s) + sum(log(rho(y)[cbind(1:2, s)])) - sum(log(rho(s)[cbind(1:2, y)])))
  }
  two = c(1, 3)
  discrete(c("data { y = 1.6; a = [-1, 0.5, 2] }", "model {", "  for (j in 1:2) s[j] ~ categorical([0.2, 0.3, 0.5])", "  y ~ norm(a[s[1]] + a[s[2]], 1)", "}"),
           list(list("metropolis_hastings(gibbs_with_gradients(s))", function() change_one(two), "One element is changed"),
                list("metropolis_hastings(discrete_langevin(s, step = 0.8))", function() change_each(two, 0.8), "Each element is drawn independently")), two, "s")
  # a grid
  f = function(x) dnorm(x, 0, 1, log = TRUE) + dnorm(1.6, x, 1, log = TRUE)
  values = c(-1, 0, 0.5, 2)
  probability = exp(c(0, 0.5, 1, 0))
  up_or_down = function(x) { k = match(x, values) + sample(c(-1, 1), 1); y = if (k < 1 || k > 4) x else values[k]; decide(x, y, f(y) - f(x)) }
  anywhere = function(x) { k = sample(4, 1, prob = probability); decide(x, values[k], f(values[k]) - f(x) + log(probability[match(x, values)] / probability[k])) }
  discrete(c("data { y = 1.6 }", "model {", "  x ~ norm(0, 1)", "  y ~ norm(x, 1)", "}"),
           list(list("metropolis(grid_rw(x, [0, -1, 2, 0.5]))", function() up_or_down(2), c("$-1, 0, 0.5, 2$", "At an end of the grid")),
                list("independent_mh(grid(x, [-1, 0, 0.5, 2], [0, 0.5, 1, 0]))", function() anywhere(2), "\\operatorname{Grid}")), 2, "x")
})

test_that("multiple_try and delayed_rejection: a few uses of the move, from one point", {
  skip_on_cran()
  walk = function(s) list(draw = function(x) x + sqrt(s) * rnorm(2), log_q = function(y, x) sum(dnorm(y, x, sqrt(s), log = TRUE)))
  langevin = function(s) list(draw = function(x) x + s / 2 * gradient(x) + sqrt(s) * rnorm(2), log_q = function(y, x) sum(dnorm(y, x + s / 2 * gradient(x), sqrt(s), log = TRUE)))
  tries = function(x, n, q, symmetric)
  {
    omega = function(b, a) exp(log_f(b) - if (symmetric) 0 else q$log_q(b, a))
    ys = replicate(n, q$draw(x), simplify = FALSE)
    w = vapply(ys, omega, 1, a = x)
    y = ys[[sample(n, 1, prob = w)]]
    zs = c(replicate(n - 1, q$draw(y), simplify = FALSE), list(x))
    r = sum(w) / sum(vapply(zs, omega, 1, a = y))
    list(x = decide(x, y, log(r)), alpha = min(1, r))
  }
  until = function(x, c, N, q)
  {
    f = function(z) exp(log_f(z))
    stops = function(values, level) { k = which(cumsum(values) >= c * level & seq_along(values) >= 2); if (length(k) > 0) k[1] else if (length(values) >= N) N else Inf }
    collect = function(points, from)
    {
      values = vapply(points, f, 1)
      while (stops(values, f(from)) > length(points)) { points = c(points, list(q$draw(from))); values = c(values, f(points[[length(points)]])) }
      list(points = points, values = values, n = length(points))
    }
    swap = function(v, i) { v[c(1, i)] = v[c(i, 1)]; v }
    A = collect(list(q$draw(x)), x)
    l = sample.int(A$n - 1, 1, prob = A$values[-A$n])
    y = A$points[[l]]
    B = collect(list(x), y)
    r = sample.int(B$n - 1, 1)
    if ((stops(swap(A$values, l), f(x)) != A$n) || (stops(swap(B$values, r), f(y)) != B$n))
      return(x)
    decide(x, y, log((B$n - 1) / (A$n - 1) * sum(A$values[-A$n]) / sum(B$values[-B$n])))
  }
  adapted = function(x, uses, s)
  {
    for (n in 1:uses)
    {
      step = tries(x, 3, langevin(s), FALSE)
      x = step$x
      s = exp(log(s) + 1.4 * (n + 1)^-0.6 * (step$alpha - 0.6))
    }
    x
  }
  # the acceptance probability of the last point of a list, by the text
  alpha = function(z, qs)
  {
    j = length(z) - 1
    r = log_f(z[[j + 1]]) - log_f(z[[1]])
    for (i in 1:j)
      r = r + qs[[i]]$log_q(z[[j - i + 1]], z[[j + 1]]) - qs[[i]]$log_q(z[[i + 1]], z[[1]])
    r = exp(r)
    for (i in seq_len(j - 1))
    {
      back = alpha(rev(z)[1:(i + 1)], qs)
      if (back == 1)
        return(0)
      r = r * (1 - back) / (1 - alpha(z[1:(i + 1)], qs))
    }
    min(1, r)
  }
  rejection = function(x, qs)
  {
    z = list(x)
    for (j in seq_along(qs))
    {
      z = c(z, list(qs[[j]]$draw(x)))
      a = alpha(z, qs)
      if (j == 1) first = a
      if (runif(1) < a)
        return(list(x = z[[j + 1]], alpha = first))
    }
    list(x = x, alpha = first)
  }
  adapted_rejection = function(x, uses, s, later)
  {
    ratio = NULL
    for (n in 1:uses)
    {
      step = rejection(x, list(walk(s), walk(later)))
      x = step$x
      s = exp(log(s) + 1.4 * (n + 1)^-0.6 * (step$alpha - 0.3))
      if (is.null(ratio)) ratio = later / s
      later = ratio * s
    }
    x
  }
  compare_moves(model, list(
    list("multiple_try(norm_rw(v, 0.9), tries = 4)", 1, function() tries(start, 4, walk(0.81), TRUE)$x, "$z_{4} = v$"),
    list("multiple_try(langevin(v, [[1, 0], [0, 1]], 0.8), tries = 3, adapt = scale(target = 0.6, C = 1.4))", 4, function() adapted(start, 4, 0.8), "with $q$ the density of the proposal"),
    list("multiple_try(norm_rw(v, 0.9), threshold = 1.5, max_tries = 5)", 1, function() until(start, 1.5, 5, walk(0.81)), "Draw $r$ uniformly from"),
    list("delayed_rejection(norm_rw(v, 1.5), langevin(v, [[1, 0], [0, 1]], 0.5), norm_rw(v, 0.3))", 1, function() rejection(start, list(walk(2.25), langevin(0.5), walk(0.09)))$x, "in at most 3 stages"),
    list("delayed_rejection(norm_rw(v, 1.5), norm_rw(v, 0.5), adapt = scale(target = 0.3, C = 1.4))", 4, function() adapted_rejection(start, 4, 2.25, 0.25), "It is the first proposal that is adapted.")), start)
})

test_that("delayed acceptance: a few uses of the move, from one point", {
  skip_on_cran()
  cheap = function(x) -0.7 * (x[1] - 1)^2 - 0.4 * x[2]^2
  likelihood = function(x) log_f(x) - log_prior(x)
  # stages: the logs of the D_k
  staged = function(x, y, stages, log_q = 0, barker = FALSE)
  {
    for (k in seq_along(stages))
    {
      r = stages[[k]](y) - stages[[k]](x) + if (k == 1) log_q else stages[[k - 1]](x) - stages[[k - 1]](y)
      if (runif(1) >= (if (barker) plogis(r) else min(1, exp(r))))
        return(list(x = x, accepted = 0))
    }
    list(x = y, accepted = 1)
  }
  walk = function(x) x + 0.9 * rnorm(2)
  adapted = function(x, s)
  {
    law = function(z) z + s / 2 * gradient(z)
    for (n in 1:4)
    {
      y = law(x) + sqrt(s) * rnorm(2)
      step = staged(x, y, list(function(z) cheap(z) + log_prior(z), log_f), sum(dnorm(x, law(y), sqrt(s), log = TRUE)) - sum(dnorm(y, law(x), sqrt(s), log = TRUE)))
      x = step$x
      s = exp(log(s) + 1.4 * (n + 1)^-0.6 * (step$accepted - 0.6))
    }
    x
  }
  screened = c("cpp {", "double g(const Parameters &p, const Data &d) { return -0.7*pow(p[\"v\"][0]-1.0,2.0) - 0.4*pow(p[\"v\"][1],2.0); }", "}", head(model, -1), "  surrogate cheap = density(log = cpp::g)", "}")
  compare_moves(screened, list(
    list("metropolis(norm_rw(v, 0.9), screen = [cheap])", 1, function() staged(start, walk(start), list(function(z) cheap(z) + log_prior(z), log_f))$x, c("a surrogate, which is not part of the target", "in 2 stages")),
    list("metropolis(norm_rw(v, 0.9), screen = [[cheap], [model_prior]], screen_prior = false, accept = barker)", 1, function() staged(start, walk(start), list(cheap, log_prior, log_f), barker = TRUE)$x, c("in 3 stages", "Barker")),
    list("metropolis_hastings(langevin(v, [[1, 0], [0, 1]], 0.8), screen = [cheap], adapt = scale(target = 0.6, C = 1.4))", 4, function() adapted(start, 0.8), "is 1 if the proposal was accepted and 0 if not")), start)
})

test_that("surrogates and the shipped examples", {
  shipped = function(name) system.file("extdata", name, package = "ilike")
  text = ilike::write_algorithm(MCMC(shipped("lang_delayed_acceptance.ilike")), format = "markdown")
  all_written(text, "At the start of every iteration of the chain, before its first move", "a surrogate, which is not part of the target")
  # adapted to the particles of SMC, and a gradient from values of the target
  text = ilike::write_algorithm(SMC(shipped("lang_prequential_mdp.ilike"), number_of_particles = 100), format = "markdown")
  all_written(text, "the inverse mass matrix, set from the particles as described below", "stay with the particle when that is resampled", "One is made at each new point")
  # a surrogate that no move uses is listed
  screened = c("cpp {", "double g(const Parameters &p, const Data &d) { return 0.0; }", "}", head(model, -1), "  surrogate cheap = density(log = cpp::g)", "}")
  in_new_folder(c(screened, "algorithm g {", "  move m = metropolis(norm_rw(v, 0.9))", "  termination = iterations(3)", "}"), function(file)
    { text = ilike::write_algorithm(MCMC(file), format = "markdown"); expect_length(attr(text, "not_described"), 0); expect_match(text, "## In the file, but not used\n\n- `cheap`: it is a surrogate", fixed = TRUE) })
})

# --- the options of the moves that follow a gradient ---

inverse_C = solve(C)
energy = function(s) -log_f(s$x) + 0.5 * sum(s$r * (C %*% s$r))
leap = function(s, h) { r = s$r + h / 2 * gradient(s$x); x = s$x + h * as.vector(C %*% r); list(x = x, r = r + h / 2 * gradient(x)) }
begin_state = function(from = start) list(x = from, r = normal(inverse_C))
# (a start and steps where many proposals are rejected, so that the details of the options matter)
far = c(2, 0.8)
hessian = function(x) { off = (1.5 - 2 * x[1] * x[2]) / 0.36; -solve(Q) + matrix(c(-x[2]^2 / 0.36, off, off, -x[1]^2 / 0.36), 2) }
local_metric = function(x, smallest)
{
  e = eigen(-hessian(x))
  d = if (all(e$values > smallest)) e$values else abs(e$values) + smallest
  list(S = e$vectors %*% diag(1 / d) %*% t(e$vectors), A = e$vectors %*% diag(1 / sqrt(d)))
}
mass_text = "mass = [[0.8, 0.2], [0.2, 0.4]]"

test_that("hmc with extra chances, and with multinomial sampling: a few uses, from one point", {
  skip_on_cran()
  chances = function(h, L, c)
  {
    s = begin_state(far)
    H = energy(s)
    U = runif(1)
    for (n in 1:(1 + c))
    {
      for (l in seq_len(L)) s = leap(s, h)
      if (exp(H - energy(s)) >= U) return(s$x)
    }
    far
  }
  multinomial = function(h, L)
  {
    s = begin_state()
    forward = sample(0:L, 1)
    points = list(s)
    now = s
    for (l in seq_len(forward)) { now = leap(now, h); points = c(points, list(now)) }
    now = s
    for (l in seq_len(L - forward)) { now = leap(now, -h); points = c(points, list(now)) }
    H = vapply(points, energy, 1)
    points[[sample(length(points), 1, prob = exp(min(H) - H))]]$x
  }
  compare_moves(model, list(
    list(paste0("metropolis_hastings(hmc(v, step = 0.8, steps = 1, ", mass_text, ", chances = 1))"), 1, function() chances(0.8, 1, 1), "n = 1, 2$"),
    list(paste0("metropolis_hastings(hmc(v, step = 0.8, steps = 1, ", mass_text, ", chances = 2))"), 1, function() chances(0.8, 1, 2), c("With extra chances", "n = 1, 2, 3$", "There is no other acceptance step.")),
    list(paste0("metropolis_hastings(hmc(v, step = 0.5, steps = 2, ", mass_text, ", chances = 1, jitter = 0.3))"), 1, function() chances(0.5 * runif(1, 0.7, 1.3), 2, 1), "\\mathcal{U}\\left(\\varepsilon")), far)
  compare_moves(model, list(
    list(paste0("metropolis_hastings(hmc(v, step = 0.9, steps = 3, ", mass_text, ", sampling = multinomial))"), 1, function() multinomial(0.9, 3), c("Draw $F$ uniformly from $0, 1, \\ldots, L$.", "There is no acceptance step."))), start)
})

test_that("hug with extra chances, and hug and hop with a local metric: one use, from one point", {
  skip_on_cran()
  bounce = function(s, h, S)
  {
    middle = s$x + h / 2 * s$v
    g = gradient(middle)
    Sg = as.vector(S(middle) %*% g)
    v = s$v - 2 * sum(g * s$v) / sum(g * Sg) * Sg
    list(x = middle + h / 2 * v, v = v)
  }
  D = matrix(c(2.5, 0.3, 0.3, 0.4), 2)
  chances = function(h, B, c)
  {
    s = list(x = far, v = normal(D))
    joint = function(s) log_f(s$x) - 0.5 * sum(s$v * solve(D, s$v))
    first = joint(s)
    U = runif(1)
    for (n in 1:(1 + c))
    {
      for (l in seq_len(B)) s = bounce(s, h, function(x) D)
      if (exp(joint(s) - first) >= U) return(s$x)
    }
    far
  }
  hughess = function(h, B, smallest)
  {
    at = function(x) local_metric(x, smallest)$S
    s = list(x = start, v = normal(at(start)))
    first = log_f(s$x) + log_normal(s$v, c(0, 0), at(s$x))
    for (l in seq_len(B)) s = bounce(s, h, at)
    if (log(runif(1)) < log_f(s$x) + log_normal(s$v, c(0, 0), at(s$x)) - first) s$x else start
  }
  hophess = function(lambda, kappa, smallest)
  {
    law = function(x)
    {
      A = local_metric(x, smallest)$A
      g = as.vector(t(A) %*% gradient(x))
      e = g / sqrt(sum(g^2))
      A %*% (lambda * kappa * diag(2) + (lambda^2 - lambda * kappa) * e %*% t(e)) %*% t(A) / max(1, sqrt(sum(g^2)))^2
    }
    V = law(start)
    y = start + normal(V)
    if (log(runif(1)) < log_f(y) - log_f(start) + log_normal(start, y, law(y)) - log_normal(y, start, V)) y else start
  }
  compare_moves(model, list(
    list("metropolis_hastings(hug(v, step = 1, steps = 1, mass = [[2.5, 0.3], [0.3, 0.4]], chances = 2))", 1, function() chances(1, 1, 2), c("With extra chances", "x_{n B}")),
    list("metropolis_hastings(hug(v, step = 0.6, steps = 2, mass = [[2.5, 0.3], [0.3, 0.4]], chances = 1))", 1, function() chances(0.6, 2, 1), "n = 1, 2$")), far)
  compare_moves(model, list(
    # (at the start one eigenvalue is above 1 and the other is not)
    list("metropolis_hastings(hug(v, step = 0.5, steps = 2, metric = hessian))", 1, function() hughess(0.5, 2, 1e-3), c("HugHess", "l_{i} > 0.001$")),
    list("metropolis_hastings(hug(v, step = 0.5, steps = 2, metric = hessian, epsilon = 2))", 1, function() hughess(0.5, 2, 2), "\\left|l_{i}\\right| + 2$ for every $i$"),
    list("metropolis_hastings(hop(v, lambda = 2, kappa = 0.7, metric = hessian))", 1, function() hophess(2, 0.7, 1e-3), c("HopHess", "Its root is")),
    list("metropolis_hastings(hop(v, lambda = 2, kappa = 0.7, metric = hessian, epsilon = 2))", 1, function() hophess(2, 0.7, 2), "\\left|l_{i}\\right| + 2$ for every $i$")), start)
})

test_that("nuts(variant = paper): one use, from one point", {
  skip_on_cran()
  paper = function(h, D)
  {
    velocity = function(s) as.vector(C %*% s$r)
    straight = function(a, b) (sum((b$x - a$x) * velocity(a)) >= 0) && (sum((b$x - a$x) * velocity(b)) >= 0)
    s = begin_state()
    log_U = -energy(s) + log(runif(1))
    # the states of a new part in the order they are made, or NULL if it stops the trajectory
    grow = function(from, step, j)
    {
      states = list()
      for (l in seq_len(2^j)) { from = leap(from, step); states = c(states, list(from)) }
      if (any(vapply(states, energy, 1) + log_U >= 1000)) return(NULL)
      for (size in 2^seq_len(j))
        for (first in seq(1, 2^j, by = size))
        {
          ends = states[c(first, first + size - 1)]
          if (step < 0) ends = rev(ends)
          if (!straight(ends[[1]], ends[[2]])) return(NULL)
        }
      states
    }
    left = right = candidate = s
    n = 1
    for (j in 0:(D - 1))
    {
      forwards = runif(1) < 0.5
      new = grow(if (forwards) right else left, if (forwards) h else -h, j)
      if (is.null(new)) break
      inside = Filter(function(x) -energy(x) >= log_U, new)
      if ((length(inside) > 0) && (runif(1) < length(inside) / n)) candidate = inside[[sample(length(inside), 1)]]
      n = n + length(inside)
      if (forwards) right = new[[length(new)]] else left = new[[length(new)]]
      if (!straight(left, right)) break
    }
    candidate$x
  }
  compare_moves(model, list(list(paste0("nuts(v, step = 0.45, ", mass_text, ", variant = paper, max_depth = 3)"), 1, function() paper(0.45, 3), c("Algorithm 3 of Hoffman and Gelman", "Draw the slice")),
                            list(paste0("nuts(v, step = 0.25, ", mass_text, ", variant = paper)"), 1, function() paper(0.25, 10), "the maximum number of doublings: $10$")), start)
})

test_that("nuts: which states adapt it, for the two variants", {
  for (variant in c("stan", "paper"))
    in_new_folder(c(model, "algorithm g {", paste0("  move m = nuts(v, step = 0.3, variant = ", variant, ", adapt = scale())"), "  termination = iterations(3)", "}"), function(file)
      all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), if (variant == "paper") "over the states that its last doubling built" else "over all the states that the move built"))
})

test_that("gradients from values of the target, under an acceptance step: one use, from one point", {
  skip_on_cran()
  # one draw of the directions (columns), and the estimate with them
  rademacher = function(q) matrix(sample(c(-1, 1), 2 * q, replace = TRUE), 2)
  estimate = function(x, U, c, kind, factor = 1)
    rowMeans(apply(U, 2, function(u) factor * u * switch(kind, central = (log_f(x + c * u) - log_f(x - c * u)) / (2 * c), forward = (log_f(x + c * u) - log_f(x)) / c)))
  L = t(chol(C))
  mala = function(s, U, c, kind, factor = 1)
  {
    U = U()
    mean = function(x) x + s / 2 * as.vector(C %*% estimate(x, U, c, kind, factor))
    y = mean(far) + normal(s * C)
    if (log(runif(1)) < log_f(y) - log_f(far) + log_normal(far, mean(y), s * C) - log_normal(y, mean(far), s * C)) y else far
  }
  barker = function(s, U, c, kind)
  {
    U = U()
    g = function(x) sqrt(s) * as.vector(t(L) %*% estimate(x, U, c, kind))
    xi = rnorm(2)
    b = ifelse(runif(2) < 1 / (1 + exp(-xi * g(far))), 1, -1)
    y = far + sqrt(s) * as.vector(L %*% (b * xi))
    zeta = as.vector(solve(L, y - far)) / sqrt(s)
    if (log(runif(1)) < log_f(y) - log_f(far) - sum(log1p(exp(zeta * g(y)))) + sum(log1p(exp(-zeta * g(far))))) y else far
  }
  hmc = function(h, steps, U, c, kind)
  {
    U = U()
    s = begin_state(far)
    first = energy(s)
    for (l in seq_len(steps))
    {
      r = s$r + h / 2 * estimate(s$x, U, c, kind)
      x = s$x + h * as.vector(C %*% r)
      s = list(x = x, r = r + h / 2 * estimate(x, U, c, kind))
    }
    if (log(runif(1)) < first - energy(s)) s$x else far
  }
  cov = "cov = [[0.8, 0.2], [0.2, 0.4]]"
  one = "$u$ is drawn once for each use of the move"
  compare_moves(model, list(
    list(paste0("metropolis_hastings(langevin(v, ", cov, ", scale = 0.7, gradient = spsa(factors = all, c = 0.4)))"), 1, function() mala(0.7, function() rademacher(1), 0.4, "central"), c(one, "each $1$ or $-1$ with probability $1/2$")),
    list(paste0("metropolis_hastings(langevin(v, ", cov, ", scale = 0.7, gradient = zeroth_order(factors = all, mu = 0.4, directions = gaussian, repeats = 2, difference = forward)))"), 1,
         function() mala(0.7, function() matrix(rnorm(4), 2), 0.4, "forward"), "The $u_{r}$ are drawn once for each use of the move"),
    list(paste0("metropolis_hastings(langevin(v, ", cov, ", scale = 0.7, gradient = zeroth_order(factors = all, mu = 0.4, directions = coordinates)))"), 1, function() mala(0.7, function() diag(2), 0.4, "central", 2), "unit vectors"),
    list(paste0("metropolis_hastings(barker(v, ", cov, ", scale = 0.9, gradient = spsa(factors = all, c = 0.4)))"), 1, function() barker(0.9, function() rademacher(1), 0.4, "central"), one),
    list(paste0("metropolis_hastings(hmc(v, step = 0.5, steps = 2, ", mass_text, ", gradient = zeroth_order(factors = all, mu = 0.4)))"), 1, function() hmc(0.5, 2, function() matrix(rnorm(2), 2), 0.4, "central"), c(one, "$u \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$", "the proposal is rejected"))), far)
})

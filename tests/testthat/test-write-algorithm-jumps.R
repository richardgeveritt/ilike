# write_algorithm() for the moves that change the number of components: birth_death and rj, averaged and annealed, and
# the moves on variables whose number of entries a model indicator sets. Many chains are started from one point; the
# text's formulas, simulated here in R, have to give the same distribution after one iteration.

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
# the state is a matrix with a row for each entry in the model and a column for each variable; as a list for each k
by_number = function(states) split(states, vapply(states, nrow, 1L))
many_states = function(file, variables, start, chains, iterations = 1)
{
  K = length(start[[variables[1]]])
  suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = 1, results_name = "r", progress = FALSE))
  o = ilike::load_mcmc_output("r")
  o = o[o$Iteration == iterations, ]
  k = o[o$ParameterName == "k", ]
  k = k$Value[order(k$Chain)]
  values = lapply(variables, function(v) { p = o[o$ParameterName == v, ]; matrix(p$Value[order(p$Chain, p$Dimension)], ncol = K, byrow = TRUE) })
  lapply(seq_len(chains), function(i) matrix(unlist(lapply(values, function(v) v[i, seq_len(k[i])])), nrow = k[i]))
}
same_states = function(seen, simulated)
{
  n = c(length(seen), length(simulated))
  a = by_number(seen)
  b = by_number(simulated)
  numbers = sort(unique(c(names(a), names(b))))
  counts = rbind(table(factor(vapply(seen, nrow, 1L), numbers)), table(factor(vapply(simulated, nrow, 1L), numbers)))
  if (length(numbers) > 1)
    expect_gt(suppressWarnings(chisq.test(counts))$p.value, 1e-3)
  for (k in numbers[apply(counts, 2, min) > 50])
  {
    x = t(vapply(a[[k]], as.vector, numeric(length(a[[k]][[1]]))))
    y = t(vapply(b[[k]], as.vector, numeric(length(a[[k]][[1]]))))
    if (length(a[[k]][[1]]) == 1) { x = t(x); y = t(y) }
    for (direction in c(asplit(diag(ncol(x)), 1), list(rep(1, ncol(x))), if (ncol(x) %% 2 == 0) list(rep(c(1, -1), each = ncol(x) / 2))))
      expect_gt(suppressWarnings(ks.test(x %*% direction, y %*% direction))$p.value, 1e-4)
  }
}

# the text's jump: jump(x, up) gives list(x, r); points jumps averaged; h: how k' is proposed
decide_jump = function(x, jump, points, birth_death, K = 3)
{
  k = nrow(x)
  up = if (k == 1) TRUE else if (k == K) FALSE else runif(1) < 0.5
  h = function(k) if (k == 1 || k == K) 1 else 0.5
  k_new = k + if (up) 1 else -1
  first = if (birth_death) up else runif(1) < 0.5
  if (points == 1)
  {
    out = jump(x, up)
    r = out$r
  }
  else if (first)
  {
    all = replicate(points, jump(x, up), simplify = FALSE)
    rs = vapply(all, function(o) o$r, 1)
    out = all[[sample(points, 1, prob = rs)]]
    r = mean(rs)
  }
  else
  {
    out = jump(x, up)
    r = 1 / mean(c(1 / out$r, vapply(seq_len(points - 1), function(i) jump(out$x, !up)$r, 1)))
  }
  if (runif(1) < r * h(k_new) / h(k)) out$x else x
}
prior_k = c(0.2, 0.3, 0.5)
Y = rbind(c(0.5, 1.2, 0.1), c(0.3, -0.4, 2))

# means and precisions of the components: x[, 1] and x[, 2]
log_pi = function(x)
{
  if (any(x[, 2] <= 0)) return(-Inf)
  k = nrow(x)
  log(prior_k[k]) + sum(dnorm(x[, 1], 0, 1.5, log = TRUE)) + sum(dgamma(x[, 2], 2, 1, log = TRUE)) +
    sum(vapply(1:k, function(j) sum(dnorm(Y[, j], x[j, 1], 1 / sqrt(x[j, 2]), log = TRUE)), 1))
}
log_p = function(b) dnorm(b[1], 0, 1.5, log = TRUE) + dgamma(b[2], 2, 1, log = TRUE)
without = function(x, j) x[-j, , drop = FALSE]
birth_or_death = function(x, up)
{
  k = nrow(x)
  if (up)
  {
    b = c(rnorm(1, 0, 1.5), rgamma(1, 2, 1))
    j = sample.int(k + 1, 1)
    y = rbind(x[seq_len(j - 1), , drop = FALSE], b, x[seq_len(k - j + 1) + j - 1, , drop = FALSE], deparse.level = 0)
    list(x = y, r = exp(log_pi(y) - log_pi(x) - log_p(b)), j = j)
  }
  else
  {
    j = sample.int(k, 1)
    list(x = without(x, j), r = exp(log_pi(without(x, j)) + log_p(x[j, ]) - log_pi(x)), j = j)
  }
}
# one use of a random walk on the elements of one column, in the given order
walk_elements = function(z, column, h, target, backwards = FALSE)
{
  for (i in (if (backwards) rev else identity)(seq_len(nrow(z))))
  {
    y = z
    y[i, column] = y[i, column] + h * rnorm(1)
    if (log(runif(1)) < target(y) - target(z)) z = y
  }
  z
}
# the path of a jump: larger and smaller, the logs of the two parts of rho; from the point z of the larger model
along_bridges = function(z, up, larger, smaller, bridges, use)
{
  s = (0:(bridges + 1)) / (bridges + 1)
  if (!up) s = 1 - s
  log_rho = function(s) function(z) { a = larger(z); if (a == -Inf) return(-Inf); s * a + (1 - s) * smaller(z) }
  log_r = 0
  for (m in 1:(bridges + 1))
  {
    log_r = log_r + log_rho(s[m + 1])(z) - log_rho(s[m])(z)
    if (m <= bridges) z = use(z, log_rho(s[m + 1]))
  }
  list(z = z, r = exp(log_r))
}

pairs = c("data { y = [[0.5, 1.2, 0.1], [0.3, -0.4, 2]] }", "model {", "  k ~ categorical([0.2, 0.3, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1.5)", "  for (j in 1:k) g[j] ~ gamma(2, 1)",
          "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1 / sqrt(g[j]))", "}")
compare_jumps = function(model, variables, start, cases, chains = 4000)
  for (case in cases)
    in_new_folder(c(model, "algorithm a {", paste0("  ", case[[1]]), "  termination = iterations(1)", "}"), function(file)
    {
      all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), case[[3]])
      seen = many_states(file, variables, start, chains)
      set.seed(4)
      x = matrix(unlist(lapply(start[variables], function(v) v[seq_len(start$k)])), nrow = start$k)
      same_states(seen, replicate(chains, case[[2]](x), simplify = FALSE))
    })

test_that("birth_death: one use from one point, plain and averaged", {
  skip_on_cran()
  start = list(k = 2, mu = c(0.9, -0.6, 0), g = c(1.4, 0.5, 1))
  compare_jumps(pairs, c("mu", "g"), start, list(
    list("move b = birth_death(k, [mu, g])", function(x) decide_jump(x, birth_or_death, 1, TRUE), c("$x$ stands for $\\mu$, $g$ together", "Draw $j$ uniformly from $1, \\ldots, k + 1$", "The number of entries of $\\mu$, $g$ in the model is set by $k$")),
    list("move b = birth_death(k, [mu, g], points = 3)", function(x) decide_jump(x, birth_or_death, 3, TRUE), c("The acceptance ratio is an average over $3$ jumps", "For a death:"))))
  start = list(k = 3, mu = c(0.9, -0.6, 2), g = c(1.4, 0.5, 1))
  compare_jumps(pairs, c("mu", "g"), start, list(list("move b = birth_death(k, [mu, g], points = 2)", function(x) decide_jump(x, birth_or_death, 2, TRUE), "with number $r_{2}$. Its result is not used.")))
})

test_that("birth_death at the end of a series: one use from one point", {
  skip_on_cran()
  means = function(x) c(0, x[-length(x)])
  target = function(x) log(prior_k[length(x)]) + sum(dnorm(x, means(x), 1, log = TRUE)) + sum(dnorm(Y[, seq_along(x)], rep(x, each = 2), 1, log = TRUE))
  ends = function(x, up)
  {
    k = nrow(x)
    if (up) { b = rnorm(1, x[k], 1); y = rbind(x, b, deparse.level = 0); list(x = y, r = exp(target(y) - target(x) - dnorm(b, x[k], 1, log = TRUE))) }
    else { y = without(x, k); list(x = y, r = exp(target(y) + dnorm(x[k], x[k - 1], 1, log = TRUE) - target(x))) }
  }
  model = c(pairs[1:3], "  mu[1] ~ norm(0, 1)", "  for (j in 2:k) mu[j] ~ norm(mu[j - 1], 1)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1)", "}")
  compare_jumps(model, "mu", list(k = 2, mu = c(0.9, -0.6, 0)), list(
    list("move b = birth_death(k, [mu], at = end)", function(x) decide_jump(x, ends, 1, TRUE), c("given the other parameters and the earlier entries", "$b$ is the last entry in the model"))))
})

test_that("birth_death with bridges: one iteration from one point", {
  skip_on_cran()
  annealed = function(bridges, sweeps, h) function(x, up)
  {
    out = birth_or_death(x, up)
    z = if (up) out$x else x
    use = function(z, target)
    {
      for (n in seq_len(sweeps))
        for (backwards in c(FALSE, TRUE))
          for (column in if (backwards) 2:1 else 1:2)
            z = walk_elements(z, column, h[column], target, backwards)
      z
    }
    end = along_bridges(z, up, log_pi, function(z) log_pi(without(z, out$j)) + log_p(z[out$j, ]), bridges, use)
    list(x = if (up) end$z else without(end$z, out$j), r = end$r)
  }
  walks = "for (j in 1:3) move v = metropolis(norm_rw(mu[j], 0.9))\n  for (j in 1:3) move w = metropolis(norm_rw(g[j], 0.8))\n  "
  first = function(x) walk_elements(walk_elements(x, 1, 0.9, log_pi), 2, 0.8, log_pi)
  start = list(k = 2, mu = c(0.9, -0.6, 0), g = c(1.4, 0.5, 1))
  compare_jumps(pairs, c("mu", "g"), start, list(
    list(paste0(walks, "move b = birth_death(k, [mu, g], bridges = 2, kernel = [v, w], sweeps = 2)"), function(x) decide_jump(first(x), annealed(2, 2, c(0.9, 0.8)), 1, TRUE),
         c("with $2$ bridges", "move $z$ by 2 uses of moves 1, 2 in this order, and then in the reverse order", "An element that is not in the model is passed over")),
    list(paste0(walks, "move b = birth_death(k, [mu, g], bridges = 1, kernel = [v, w], points = 2)"), function(x) decide_jump(first(x), annealed(1, 1, c(0.9, 0.8)), 2, TRUE), "with $1$ bridge.")))
})

test_that("birth_death with bridges whose kernel also moves a shared parameter: one iteration from one point", {
  skip_on_cran()
  # the state: mu in the first column, and the shared mean m in the second, the same in every row
  target = function(x) log(prior_k[nrow(x)]) + dnorm(x[1, 2], 0, 2, log = TRUE) + sum(dnorm(x[, 1], x[1, 2], 0.6, log = TRUE)) + sum(dnorm(Y[, 1:nrow(x)], rep(x[, 1], each = 2), 1, log = TRUE))
  log_new = function(b) dnorm(b[1], b[2], 0.6, log = TRUE)
  jump = function(x, up)
  {
    k = nrow(x)
    j = sample.int(if (up) k + 1 else k, 1)
    z = if (up) rbind(x[seq_len(j - 1), , drop = FALSE], c(rnorm(1, x[1, 2], 0.6), x[1, 2]), x[seq_len(k - j + 1) + j - 1, , drop = FALSE], deparse.level = 0) else x
    move_m = function(z, t) { y = z; y[, 2] = y[1, 2] + 1.2 * rnorm(1); if (log(runif(1)) < t(y) - t(z)) y else z }
    use = function(z, t) walk_elements(move_m(move_m(walk_elements(z, 1, 0.9, t), t), t), 1, 0.9, t, TRUE)
    end = along_bridges(z, up, target, function(z) target(without(z, j)) + log_new(z[j, ]), 3, use)
    list(x = if (up) end$z else without(end$z, j), r = end$r)
  }
  first = function(x) { x = walk_elements(x, 1, 0.9, target); y = x; y[, 2] = y[1, 2] + 1.2 * rnorm(1); if (log(runif(1)) < target(y) - target(x)) y else x }
  start = list(k = 2, mu = c(0.9, -0.6, 0), m = 1.5)
  model = c(pairs[1:3], "  m ~ norm(0, 2)", "  for (j in 1:k) mu[j] ~ norm(m, 0.6)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1)", "}")
  for (points in 1:2) in_new_folder(c(model, "algorithm a {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.9))", "  move h = metropolis(norm_rw(m, 1.2))",
                  paste0("  move b = birth_death(k, [mu], bridges = 3, kernel = [w, h], points = ", points, ")"), "  termination = iterations(1)", "}"), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), c("These moves also change $m$", if (points == 2) "starts from the value that the first jump ended with"))
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), 6000), number_of_chains = 6000, seed = 1, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    value = function(name) { p = o[o$ParameterName == name, ]; matrix(p$Value[order(p$Chain, p$Dimension)], nrow = 6000, byrow = TRUE) }
    k = value("k")
    mu = value("mu")
    m = value("m")
    set.seed(6)
    same_states(lapply(1:6000, function(i) cbind(mu[i, seq_len(k[i])], m[i])), replicate(6000, decide_jump(first(cbind(start$mu[1:2], start$m)), jump, points, TRUE), simplify = FALSE))
  })
})

test_that("rj with a map and its determinant: one iteration from one point, averaged and with bridges", {
  skip_on_cran()
  # up: the new last entry is the one before it plus 2 u, with u normal
  model = c("cpp {",
    "bool up(const Parameters &p) { return p[\"k_proposed\"][0] > p[\"k\"][0]; }",
    "Parameters draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; if (up(p)) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.0, 0.7))); return u; }",
    "double log_q(const Parameters &p, const Data &d) { return up(p) ? dnorm(p[\"u\"][0], 0.0, 0.7) : 0.0; }",
    "double log_j(const Parameters &p, const Data &d) { return up(p) ? std::log(2.0) : -std::log(2.0); }",
    "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
    "  if (up(p)) mu(k) = mu(k - 1) + 2.0 * p[\"u\"][0]; else out[\"u\"] = arma::mat(1, 1, arma::fill::value((mu(k - 1) - mu(k - 2)) / 2.0));", "  out[\"mu\"] = mu; return out; }", "}",
    pairs[1:3], "  for (j in 1:k) mu[j] ~ norm(0, 1.5)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1)", "}")
  target = function(x) log(prior_k[length(x)]) + sum(dnorm(x, 0, 1.5, log = TRUE)) + sum(dnorm(Y[, seq_along(x)], rep(x, each = 2), 1, log = TRUE))
  log_q = function(u) dnorm(u, 0, 0.7, log = TRUE)
  mapped = function(x, up)
  {
    k = nrow(x)
    if (up) { u = rnorm(1, 0, 0.7); y = rbind(x, x[k] + 2 * u, deparse.level = 0); list(x = y, r = exp(target(y) - target(x) - log_q(u) + log(2))) }
    else { y = without(x, k); list(x = y, r = exp(target(y) + log_q((x[k] - x[k - 1]) / 2) - target(x) - log(2))) }
  }
  bridged = function(x, up)
  {
    n = nrow(x) + if (up) 1 else 0
    smaller = function(z) target(without(z, n)) + log_q((z[n] - z[n - 1]) / 2) - log(2)
    end = along_bridges(if (up) mapped(x, TRUE)$x else x, up, target, smaller, 2, function(z, t) walk_elements(walk_elements(z, 1, 0.9, t), 1, 0.9, t, TRUE))
    list(x = if (up) end$z else without(end$z, n), r = end$r)
  }
  functions = "auxiliary = cpp::draw, log_auxiliary = cpp::log_q, map = cpp::jump, log_jacobian = cpp::log_j"
  walk = "for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.9))\n  "
  compare_jumps(model, "mu", list(k = 2, mu = c(0.9, -0.6, 0)), list(
    list(paste0("move b = rj(k, [mu], ", functions, ")"), function(x) decide_jump(x, mapped, 1, FALSE), c("the function `log_j`", "\\left|J_{k, k'}", "In the first 10 jumps")),
    list(paste0("move b = rj(k, [mu], ", functions, ", points = 3, check = 0)"), function(x) decide_jump(x, mapped, 3, FALSE), "With probability $\\frac{1}{2}$:"),
    list(paste0(walk, "move b = rj(k, [mu], ", functions, ", bridges = 2, kernel = w)"), function(x) decide_jump(walk_elements(x, 1, 0.9, target), bridged, 1, FALSE), "\\left|J_{n - 1, n}\\left(y, w\\right)\\right|^{-1}")))
})

test_that("moves on a whole variable whose number of entries an indicator sets", {
  skip_on_cran()
  model = c(pairs[1:3], "  for (j in 1:k) mu[j] ~ norm(0, 1.5)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1)", "}")
  C = matrix(c(1, 0.5, 0.2, 0.5, 0.8, 0.3, 0.2, 0.3, 0.6), 3)
  written = "[[1, 0.5, 0.2], [0.5, 0.8, 0.3], [0.2, 0.3, 0.6]]"
  target = function(x) sum(dnorm(x, 0, 1.5, log = TRUE)) + sum(dnorm(Y[, seq_along(x)], rep(x, each = 2), 1, log = TRUE))
  gradient = function(x) -as.vector(x) / 1.5^2 + colSums(Y[, seq_along(x)] - rep(x, each = 2))
  normal_move = function(mean, V) function(x)
  {
    V = V[seq_along(x), seq_along(x)]
    log_q = function(y, x) -0.5 * sum((y - mean(x)) * solve(V, y - mean(x)))
    y = x
    y[] = mean(x) + t(chol(V)) %*% rnorm(length(x))
    if (log(runif(1)) < target(y) - target(x) + log_q(x, y) - log_q(y, x)) y else x
  }
  compare_jumps(model, "mu", list(k = 2, mu = c(0.9, -0.6, 0)), list(
    list(paste0("move m = metropolis(mvnorm_rw(mu, ", written, "))"), normal_move(function(x) as.vector(x), C), "Only the entries of $\\mu$ that are in the model move"),
    list(paste0("move m = metropolis_hastings(langevin(mu, ", written, ", 0.7))"), normal_move(function(x) as.vector(x) + 0.35 * as.vector(C[1:2, 1:2] %*% gradient(x)), 0.7 * C), "Only the entries of $\\mu$"),
    list(paste0("move m = metropolis_hastings(pcn(mu, [0.3, 0.1, 0], ", written, ", 0.6))"), normal_move(function(x) c(0.3, 0.1) + 0.6 * (as.vector(x) - c(0.3, 0.1)), (1 - 0.36) * C), "Only the entries of $\\mu$")))
})

test_that("jumps that are not written out, and an estimated factor", {
  estimate = c(pairs[1:3], "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  for (j in 1:k) for (i in 1:2) v[i, j] ~ norm(mu[j], 0.7)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(v[i, j], 0.7)", "  integrate v with is(points = 3)", "}")
  walk = "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))"
  described = function(move, model = estimate)
    in_new_folder(c(model, "algorithm a {", walk, paste0("  move b = ", move), "  termination = iterations(3)", "}"), function(file) ilike::write_algorithm(MCMC(file), format = "markdown"))
  all_written(described("birth_death(k, [mu])"), "A jump makes new ones for the point it goes to, with new random numbers.")
  all_written(described("birth_death(k, [mu], bridges = 2, kernel = w)"), "always with the same random numbers: for a birth those behind the estimate at the current point", "The estimate that goes with the result")
  all_written(described("birth_death(k, [mu], streams = shared)"), "with the random numbers that those at the current point were made with (streams = shared)")
})

test_that("birth_death with bridges beside an estimated factor: one iteration from one point", {
  skip_on_cran()
  # y[i, j] ~ N(v[i, j], 0.5), v[i, j] ~ N(mu[j], 1.2): the integral over v is estimated by 2 draws made from the
  # numbers e, a vector for each draw
  numbers = function(k) matrix(rnorm(4 * k), 2)
  estimate = function(x, e) log(mean(vapply(1:2, function(p) exp(sum(dnorm(Y[, seq_len(nrow(x))], rep(x[, 1], each = 2) + 1.2 * e[p, ], 0.5, log = TRUE))), 1)))
  prior = function(x) log(prior_k[nrow(x)]) + sum(dnorm(x, 0, 1.5, log = TRUE))
  # a walk on each element, whose proposals have new numbers
  walk = function(state, other, backwards = FALSE)
  {
    for (i in (if (backwards) rev else identity)(seq_len(nrow(state$x))))
    {
      y = list(x = state$x, e = numbers(nrow(state$x)))
      y$x[i, 1] = y$x[i, 1] + 0.7 * rnorm(1)
      if (log(runif(1)) < other(y) - other(state)) state = y
    }
    state
  }
  whole = function(state) prior(state$x) + estimate(state$x, state$e)
  jump = function(x, bridges = 2, same = TRUE)
  {
    current = walk(list(x = x, e = numbers(nrow(x))), whole)
    k = nrow(current$x)
    up = if (k == 1) TRUE else if (k == 3) FALSE else runif(1) < 0.5
    j = sample.int(k + up, 1)
    larger = if (up) list(x = rbind(current$x[seq_len(j - 1), , drop = FALSE], rnorm(1, 0, 1.5), current$x[seq_len(k)[seq_len(k) >= j], , drop = FALSE]), e = numbers(k + 1)) else current
    held = if (up) current$e else numbers(k - 1)
    small = function(state) { y = without(state$x, j); prior(y) + estimate(y, if (same) held else numbers(nrow(y))) + dnorm(state$x[j, 1], 0, 1.5, log = TRUE) }
    s = (0:(bridges + 1)) / (bridges + 1)
    if (!up) s = 1 - s
    rho = function(s) function(state) (if (s > 0) s * whole(state) else 0) + (if (s < 1) (1 - s) * small(state) else 0)
    log_r = 0
    z = larger
    for (m in 1:(bridges + 1))
    {
      log_r = log_r + rho(s[m + 1])(z) - rho(s[m])(z)
      if (m <= bridges) z = walk(walk(z, rho(s[m + 1])), rho(s[m + 1]), TRUE)
    }
    h = function(k) if (k == 2) 0.5 else 1
    new = if (up) z$x else without(z$x, j)
    if (log(runif(1)) < log_r + log(h(nrow(new))) - log(h(k))) new else current$x
  }
  model = c(pairs[1:3], "  for (j in 1:k) mu[j] ~ norm(0, 1.5)", "  for (j in 1:k) for (i in 1:2) v[i, j] ~ norm(mu[j], 1.2)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(v[i, j], 0.5)", "  integrate v with is(points = 2)", "}")
  compare_jumps(model, "mu", list(k = 2, mu = c(0.9, -0.6, 0)), list(
    list("for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))\n  move b = birth_death(k, [mu], bridges = 2, kernel = w)", jump, "always with the same random numbers")))
})

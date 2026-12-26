# write_algorithm() for involution, annealed and averaged moves. Many chains are started from one point; the text's
# formulas, simulated here in R, have to give the same distribution of the parameter and the latent variable.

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
# the state after one iteration, in many chains from one point: a row for each chain, theta and then z
compare = function(model, moves, start, simulate, text, chains = 6000)
  in_new_folder(c(model, "algorithm g {", paste0("  ", moves), "  termination = iterations(1)", "}"), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), text)
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = 1, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    seen = do.call(cbind, lapply(names(start), function(v) { p = o[o$ParameterName == v, ]; matrix(p$Value[order(p$Chain, p$Dimension)], nrow = chains, byrow = TRUE) }))
    set.seed(2)
    first = unlist(start, use.names = FALSE)
    simulated = t(replicate(chains, unlist(simulate(first[1], first[-1]))))
    expect_equal(dim(seen), dim(simulated))
    # how often each stays, and then the values
    for (j in seq_along(first))
    {
      stays = c(sum(seen[, j] == first[j]), sum(simulated[, j] == first[j]))
      if (sum(stays) %in% c(0, 2 * chains))
        next
      expect_gt(suppressWarnings(prop.test(stays, c(chains, chains)))$p.value, 1e-3)
    }
    for (direction in c(asplit(diag(ncol(seen)), 1), list(rep(1, ncol(seen)), c(1, rep(-1, ncol(seen) - 1)))))
      expect_gt(suppressWarnings(ks.test(seen %*% direction, simulated %*% direction))$p.value, 1e-4)
  })

y = c(1.9, 0.4, -0.7)
model = c("data { y = [1.9, 0.4, -0.7] }", "model {", "  theta ~ norm(0, 2)", "  for (t in 1:3) z[t] ~ norm(theta, 0.8)", "  for (t in 1:3) y[t] ~ norm(z[t], 1)", "}")
log_pi = function(theta, z) dnorm(theta, 0, 2, log = TRUE) + sum(dnorm(z, theta, 0.8, log = TRUE)) + sum(dnorm(y, z, 1, log = TRUE))
# (each comparison starts where the steps that are easy to get wrong matter)
start = list(theta = 0.9, z = c(1.2, 0.3, -0.4))
from = function(theta, z) list(theta = theta, z = z)
walks = function(z, target, h)
{
  for (j in c(1:3, 3:1))
  {
    new = replace(z, j, z[j] + h * rnorm(1))
    if (log(runif(1)) < target(new) - target(z)) z = new
  }
  z
}
decide = function(theta, z, theta_new, z_new, log_r) if (log(runif(1)) < log_r) list(theta_new, z_new) else list(theta, z)

test_that("involution: one use from one point", {
  skip_on_cran()
  cpp = c("cpp {", "Parameters draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; u[\"v\"] = arma::mat(1, 1, arma::fill::value(runif(rng, 0.4, 2.5))); return u; }",
          "double log_q(const Parameters &p, const Data &d) { return dunif(p[\"v\"][0], 0.4, 2.5); }", "double log_j(const Parameters &p, const Data &d) { return -std::log(p[\"v\"][0]); }",
          "Parameters phi(const Parameters &p, const Data &d) { Parameters o; o[\"theta\"] = arma::mat(1, 1, arma::fill::value(p[\"theta\"][0] * p[\"v\"][0])); o[\"v\"] = arma::mat(1, 1, arma::fill::value(1.0 / p[\"v\"][0])); return o; }", "}")
  scale = function(theta, z)
  {
    v = runif(1, 0.4, 2.5)
    decide(theta, z, theta * v, z, log_pi(theta * v, z) - log_pi(theta, z) - log(v))
  }
  compare(c(cpp, model), "move m = involution(theta, auxiliary = cpp::draw, log_auxiliary = cpp::log_q, map = cpp::phi, log_jacobian = cpp::log_j)", from(0.3, c(0, 0, 0)), scale,
          c("by the function `phi`", "\\left|J\\left(\\theta, v\\right)\\right|", "applied twice at the first 10 uses"))
})

test_that("annealed: one iteration from one point", {
  skip_on_cran()
  kernel = "for (t in 1:3) move w = metropolis(norm_rw(z[t], 0.9))"
  first = function(theta, z) # (move w on its own comes first)
  {
    for (j in 1:3)
    {
      new = replace(z, j, z[j] + 0.9 * rnorm(1))
      if (log(runif(1)) < log_pi(theta, new) - log_pi(theta, z)) z = new
    }
    z
  }
  path = function(theta, theta_new, z, times, sweeps, geometric)
  {
    log_rho = function(t) if (geometric) function(z) (1 - t) * log_pi(theta, z) + t * log_pi(theta_new, z) else function(z) log_pi(theta + t * (theta_new - theta), z)
    log_r = 0
    for (k in 2:length(times))
    {
      log_r = log_r + log_rho(times[k])(z) - log_rho(times[k - 1])(z)
      if (k < length(times))
        for (s in seq_len(sweeps)) z = walks(z, log_rho(times[k]), 0.9)
    }
    list(z = z, log_r = log_r)
  }
  walk = function(theta, z)
  {
    z = first(theta, z)
    theta_new = theta + 1.1 * rnorm(1)
    end = path(theta, theta_new, z, (0:3) / 3, 2, FALSE)
    decide(theta, z, theta_new, end$z, end$log_r)
  }
  compare(model, c(kernel, "move m = annealed(norm_rw(theta, 1.1), bridges = 2, kernel = w, sweeps = 2)"), from(3, c(3, 3, 3)), walk, c("t_{k} = k / 3", "by 2 uses of move 1 on its elements in order, and then in the reverse order"))
  langevin = function(theta, z)
  {
    z = first(theta, z)
    centre = function(theta, z) theta + 0.45 * (-theta / 4 + sum(z - theta) / 0.64)
    theta_new = rnorm(1, centre(theta, z), sqrt(0.9))
    end = path(theta, theta_new, z, c(0, 0.2, 0.8, 1), 1, TRUE)
    decide(theta, z, theta_new, end$z, end$log_r + dnorm(theta, centre(theta_new, end$z), sqrt(0.9), log = TRUE) - dnorm(theta_new, centre(theta, z), sqrt(0.9), log = TRUE))
  }
  for (begin in list(from(4, c(2, 0, 1)), from(3, c(3, 3, 3)))) compare(model, c(kernel, "move m = annealed(langevin(theta, 1, 0.9), sequence = annealing([0, 0.2, 0.8, 1]), kernel = w, bridge = geometric)"), begin, langevin,
          c("t_{0}, \\ldots, t_{3} = 0, 0.2, 0.8, 1", "\\pi\\left(\\theta, z\\right)^{1 - t_{k}}", "found with $z'$"))
  # a scale, for which the two kinds of bridge differ much
  scaled = c(model[1:2], "  s ~ gamma(2, 1)", "  for (t in 1:3) z[t] ~ norm(0, s)", model[5:6])
  log_pi_s = function(s, z) dgamma(s, 2, 1, log = TRUE) + sum(dnorm(z, 0, s, log = TRUE)) + sum(dnorm(y, z, 1, log = TRUE))
  scale = function(geometric) function(s, z)
  {
    for (j in 1:3) { new = replace(z, j, z[j] + 0.9 * rnorm(1)); if (log(runif(1)) < log_pi_s(s, new) - log_pi_s(s, z)) z = new }
    s_new = s + 1.5 * rnorm(1)
    if (s_new <= 0) return(list(s, z))
    rho = function(z) if (geometric) (log_pi_s(s, z) + log_pi_s(s_new, z)) / 2 else log_pi_s((s + s_new) / 2, z)
    log_r = rho(z) - log_pi_s(s, z)
    z_new = z
    for (sweep in 1:4) z_new = walks(z_new, rho, 0.9)
    decide(s, z, s_new, z_new, log_r + log_pi_s(s_new, z_new) - rho(z_new))
  }
  for (geometric in c(TRUE, FALSE))
    compare(scaled, c(kernel, paste0("move m = annealed(norm_rw(s, 1.5), bridges = 1, sweeps = 4, kernel = w", if (geometric) ", bridge = geometric", ")")), list(s = 2.5, z = c(3, -3, 2)), scale(geometric), "$1$ bridge between")
})

pick = function(p) sample.int(length(p), 1, prob = p)
# candidates for each element; log_h: their distribution given psi
candidates = function(theta, z, propose, M, draw_h, log_h, refresh, middle = FALSE, log_pi. = log_pi)
{
  new = propose(theta)
  c = if (runif(1) < 0.5) 1 else 2
  psi = if (c == 1) new$theta else theta
  bar = (theta + new$theta) / 2
  v = lapply(1:3, function(j) c(z[j], draw_h(M - 1, psi, j)))
  omega = function(b, j, x) exp(log_pi.(b, replace(z, j, x)) - log_pi.(b, z) + log_h(z[j], psi, j) - log_h(x, psi, j))
  all = function(b) lapply(1:3, function(j) vapply(v[[j]], omega, 1, b = b, j = j))
  a = all(new$theta)
  o = all(theta)
  m = if (middle) all(bar)
  weigh = if (middle && c == 2) m else a
  z_new = vapply(1:3, function(j) v[[j]][pick(weigh[[j]])], 1)
  logs = function(w) sum(log(vapply(w, sum, 1)))
  log_r = log_pi.(new$theta, z) - log_pi.(theta, z) +
    if (!middle) logs(a) - logs(o) else if (c == 1) logs(a) - logs(m) else logs(m) - logs(o) + sum(log(vapply(1:3, function(j) omega(new$theta, j, z_new[j]) / omega(bar, j, z_new[j]), 1)))
  if (log(runif(1)) < log_r + new$log_extra(z_new)) return(list(new$theta, z_new))
  list(theta, if (refresh) vapply(1:3, function(j) v[[j]][pick(o[[j]])], 1) else z)
}

test_that("averaged over candidates: one use from one point", {
  skip_on_cran()
  walk = function(theta) list(theta = theta + 1.1 * rnorm(1), log_extra = function(z) 0)
  own = list(function(n, psi, j) rnorm(n, psi, 0.8), function(x, psi, j) dnorm(x, psi, 0.8, log = TRUE))
  given = list(function(n, psi, j) rnorm(n, y[j] + 0.3 * psi, 1.5), function(x, psi, j) dnorm(x, y[j] + 0.3 * psi, 1.5, log = TRUE))
  compare(model, "move m = averaged(norm_rw(theta, 1.1), latent = z, points = 4)", start, function(theta, z) candidates(theta, z, walk, 4, own[[1]], own[[2]], TRUE), c("v_{j, 1} = z_{j}", "is set to one of its candidates"))
  compare(model, "move m = averaged(norm_rw(theta, 1.1), latent = z, points = 3, refresh = false) { for (t in 1:3) z[t] ~ norm(y[t] + 0.3 * theta, 1.5) }", start,
          function(theta, z) candidates(theta, z, walk, 3, given[[1]], given[[2]], FALSE), c("the distribution that the file gives for this move", "and so does $z$."))
  compare(model, "move m = averaged(norm_rw(theta, 1.1), latent = z, points = 3, refresh = false, at = midpoint)", from(0.9, c(3, 3, 3)), function(theta, z) candidates(theta, z, walk, 3, own[[1]], own[[2]], FALSE, TRUE), "\\bar{\\theta} = \\left(\\theta + \\theta'\\right) / 2")
  # a scale moved on its logarithm
  scaled = c(model[1:2], "  s ~ gamma(2, 1)", "  for (t in 1:3) z[t] ~ norm(0, s)", model[5:6])
  compare(scaled, "move m = averaged(norm_rw(s, 0.8), latent = z, points = 3, transform = auto)", list(s = 0.9, z = start$z),
          function(s, z) candidates(s, z, function(s) { new = s * exp(0.8 * rnorm(1)); list(theta = new, log_extra = function(z) log(new / s)) }, 3, function(n, psi, j) rnorm(n, 0, psi), function(x, psi, j) dnorm(x, 0, psi, log = TRUE), TRUE,
                                    log_pi. = function(s, z) dgamma(s, 2, 1, log = TRUE) + sum(dnorm(z, 0, s, log = TRUE)) + sum(dnorm(y, z, 1, log = TRUE))), "\\left|\\det \\partial s' / \\partial")
})

test_that("averaged over the paths of a filter: one use from one point", {
  skip_on_cran()
  chain = c("data { y = [1.9, 0.4, -0.7] }", "model {", "  a ~ unif(0, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:3) x[t] ~ norm(a * x[t - 1], 0.7)", "  for (t in 1:3) y[t] ~ norm(x[t], 1)", "}")
  log_f = function(a, x) dnorm(x[1], log = TRUE) + sum(dnorm(x[2:3], a * x[1:2], 0.7, log = TRUE)) + sum(dnorm(y, x, 1, log = TRUE))
  # the filter held to a path, and the probability of each of its paths by backward sampling
  run = function(a, x, M)
  {
    X = W = matrix(0, 3, M)
    now = rnorm(M)
    for (t in 1:3)
    {
      now[1] = x[t]
      w = dnorm(y[t], now, 1)
      w = w / sum(w)
      X[t, ] = now
      W[t, ] = w
      if (t < 3) now = rnorm(M, a * now[conditional_ancestors(w, "systematic")], 0.7)
    }
    back = function(t) vapply(1:M, function(k) { p = W[t, ] * dnorm(X[t + 1, k], a * X[t, ], 0.7); p / sum(p) }, numeric(M)) # (column k: the state at t + 1)
    B = lapply(1:2, back)
    index = as.matrix(expand.grid(1:M, 1:M, 1:M))
    list(paths = cbind(X[1, index[, 1]], X[2, index[, 2]], X[3, index[, 3]]), b = W[3, index[, 3]] * B[[2]][index[, 2:3]] * B[[1]][index[, 1:2]])
  }
  averaged = function(a, x, M, N = 0, refresh = TRUE, middle = FALSE)
  {
    a_new = a + 0.6 * rnorm(1)
    if (a_new < 0 || a_new > 1) return(list(a, x))
    c = if (runif(1) < 0.5) 1 else 2
    psi = if (middle) (a + a_new) / 2 else if (c == 1) a else a_new
    r = run(psi, x, M)
    path = function() r$paths[pick(r$b), ]
    f = function(b, paths) apply(paths, 1, function(p) exp(log_f(b, p) - log_f(psi, p)))
    if (N == 0)
    {
      up = r$b * f(a_new, r$paths)
      x_new = if (c == 1) r$paths[pick(up), ] else path()
      average = if (c == 1) sum(up) else sum(r$b * f(a, r$paths))
    }
    else
    {
      drawn = t(replicate(N, path()))
      j = sample.int(N, 1)
      if (c == 1)
      {
        kept = drawn[j, ]
        if (refresh) drawn[j, ] = x
        up = f(a_new, drawn)
        x_new = drawn[pick(up), ]
        average = mean(up)
      }
      else
      {
        x_new = drawn[j, ]
        drawn[j, ] = x
        average = mean(f(a, drawn))
      }
    }
    log_r = if (c == 1) log_f(psi, x) - log_f(a, x) + log(average) else log_f(a_new, x_new) - log_f(psi, x_new) - log(average)
    if (log(runif(1)) < log_r) return(list(a_new, x_new))
    list(a, if (!refresh || c == 2) x else if (N == 0) path() else kept)
  }
  start = list(a = 0.4, x = c(1.4, -0.5, 0.6))
  compare(chain, "move m = averaged(norm_rw(a, 0.6), latent = x, points = 3)", start, function(a, x) averaged(a, x, 3), c("The sums are over all the paths", "from the same run"))
  compare(chain, "move m = averaged(norm_rw(a, 0.6), latent = x, points = 3, refresh = false, at = midpoint)", start, function(a, x) averaged(a, x, 3, 0, FALSE, TRUE), "\\bar{a} = \\left(a + a'\\right) / 2", chains = 20000)
  compare(chain, "move m = averaged(norm_rw(a, 0.6), latent = x, points = 4, paths = 3)", start, function(a, x) averaged(a, x, 4, 3), c("Draw $x_{1}, \\ldots, x_{3}$ independently from $b$", "\\leftarrow \\hat{x}$"))
})

test_that("an annealed move beside an estimate that its kernel changes is written out", {
  estimate = c("data { y = [1.9, 0.4, -0.7] }", "model {", "  theta ~ norm(0, 2)", "  for (t in 1:3) z[t] ~ norm(theta, 0.8)", "  for (t in 1:3) v[t] ~ norm(z[t], 0.7)", "  for (t in 1:3) y[t] ~ norm(v[t], 0.7)", "  integrate v with is(points = 3)", "}")
  in_new_folder(c(estimate, "algorithm g {", "  for (t in 1:3) move w = metropolis(norm_rw(z[t], 0.9))", "  move m = annealed(norm_rw(theta, 1), bridges = 2, kernel = w)", "  termination = iterations(3)", "}"),
                function(file) expect_match(ilike::write_algorithm(MCMC(file), format = "markdown"), "the estimate is made again from the same $\\omega$", fixed = TRUE))
})

# one target of an SMC sampler, at power 0.4: the particles after the moves, against the same step made here
# from the particles that were resampled
compare_smc = function(moves, simulate, text, particles = 5000)
  in_new_folder(c(model, "algorithm g {", paste0("  ", moves), "  sequence = annealing(p, [0, 0.4, 1])", "}"), function(file)
  {
    written = ilike::write_algorithm(SMC(file, number_of_particles = particles), format = "markdown")
    all_written(written, text)
    ilike::SMC(file, number_of_particles = particles, seed = 1, results_name = "r", smc_iterations_to_store = 10)
    o = ilike::load_smc_output("r", wide = TRUE)
    state = function(g) as.matrix(g[c("theta_1", "z_1", "z_2", "z_3")])
    after = o[o$Target == 2, ]
    before = state(o[o$Target == 1, ])[after$AncestorIndex, ]
    seen = state(after)
    set.seed(2)
    simulated = t(apply(before, 1, function(x) unlist(simulate(x[1], x[-1]))))
    expect_gt(suppressWarnings(prop.test(c(sum(seen[, 1] == before[, 1]), sum(simulated[, 1] == before[, 1])), c(particles, particles)))$p.value, 1e-3)
    for (direction in c(asplit(diag(4), 1), list(rep(1, 4), c(1, -1, -1, -1))))
    {
      expect_gt(suppressWarnings(ks.test(seen %*% direction, simulated %*% direction))$p.value, 1e-4)
      expect_gt(suppressWarnings(ks.test((seen - before) %*% direction, (simulated - before) %*% direction))$p.value, 1e-4)
    }
  })
log_pi_smc = function(theta, z) dnorm(theta, 0, 2, log = TRUE) + sum(dnorm(z, theta, 0.8, log = TRUE)) + 0.4 * sum(dnorm(y, z, 1, log = TRUE))

test_that("annealed and averaged moves inside SMC", {
  skip_on_cran()
  walk = function(theta, z)
  {
    for (j in 1:3)
    {
      new = replace(z, j, z[j] + 0.9 * rnorm(1))
      if (log(runif(1)) < log_pi_smc(theta, new) - log_pi_smc(theta, z)) z = new
    }
    theta_new = theta + 1.5 * rnorm(1)
    decide(theta, z, theta_new, z, log_pi_smc(theta_new, z) - log_pi_smc(theta, z))
  }
  kernel = "for (t in 1:3) move w = metropolis(norm_rw(z[t], 0.9))"
  compare_smc(c(kernel, "move m = annealed(norm_rw(theta, 1.5), bridges = 0, kernel = w)"), walk, "An annealed move without bridges: $r = \\gamma_{t}")
  # with bridges, through targets made from gamma_t
  path = function(theta, z)
  {
    for (j in 1:3)
    {
      new = replace(z, j, z[j] + 0.9 * rnorm(1))
      if (log(runif(1)) < log_pi_smc(theta, new) - log_pi_smc(theta, z)) z = new
    }
    theta_new = theta + 1.5 * rnorm(1)
    rho = function(t) function(z) log_pi_smc(theta + t * (theta_new - theta), z)
    log_r = 0
    z_new = z
    for (k in 1:3)
    {
      log_r = log_r + rho(k / 3)(z_new) - rho((k - 1) / 3)(z_new)
      if (k < 3) z_new = walks(z_new, rho(k / 3), 0.9)
    }
    decide(theta, z, theta_new, z_new, log_r)
  }
  compare_smc(c(kernel, "move m = annealed(norm_rw(theta, 1.5), bridges = 2, kernel = w)"), path, c("\\gamma_{t}\\left(\\theta + t_{k}", "t_{k} = k / 3"))
  in_new_folder(c(model, "algorithm g {", paste0("  ", kernel), "  move m = conditional_smc(z, particles = 3, bridges = 2, kernel = w)", "  sequence = annealing(p, [0, 0.4, 1])", "}"), function(file)
    all_written(ilike::write_algorithm(SMC(file, number_of_particles = 10), format = "markdown"), "\\gamma_{t}\\left(z\\right)^{\\kappa_{k}}"))
  in_new_folder(c(model, "algorithm g {", paste0("  ", kernel), "  move m = conditional_smc(z, particles = 3, bridges = 2, kernel = w)", "  sequence = data(p, [0, 0.4, 1])", "}"), function(file)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "bridges is not available with sequence = data"))
  own = list(function(n, psi, j) rnorm(n, psi, 0.8), function(x, psi, j) dnorm(x, psi, 0.8, log = TRUE))
  step = function(theta) list(theta = theta + 1.1 * rnorm(1), log_extra = function(z) 0)
  for (refresh in c(TRUE, FALSE))
    compare_smc(paste0("move m = averaged(norm_rw(theta, 1.1), latent = z, points = 4", if (refresh) "" else ", refresh = false", ")"), function(theta, z) candidates(theta, z, step, 4, own[[1]], own[[2]], refresh, log_pi. = log_pi_smc),
                "\\frac{\\gamma_{t}\\left(\\vartheta, z^{j \\to v}\\right)}{\\gamma_{t}\\left(\\vartheta, z\\right)}")
})

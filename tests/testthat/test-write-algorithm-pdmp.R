# write_algorithm() for the piecewise-deterministic moves and bouncy. zig_zag and bps can store their path
# (skeleton = true): each change of velocity is recomputed from the text, and the times between events are
# compared with the rates in the text. The other moves are compared with a simulation of the text, written in R.

path_y = c(1.5, 0.4, 2.2)
path_model = c(paste0("data { y = [", paste(path_y, collapse = ", "), "] }"), "model {", "  for (j in 1:2) theta[j] ~ norm(0, j)", "  for (i in 1:3) y[i] ~ norm(theta[1]*theta[2], 1.5)", "}")
prior_gradient = function(x) -x / c(1, 4)
# the gradient of each term of the likelihood
term_gradients = function(x) sapply(path_y, function(y) (y - x[1] * x[2]) / 2.25 * c(x[2], x[1]))
path_gradient = function(x) prior_gradient(x) + rowSums(term_gradients(x))
path_log = function(x) sum(dnorm(x, 0, c(1, 2), log = TRUE)) + sum(dnorm(path_y, x[1] * x[2], 1.5, log = TRUE))

in_path_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
path_file = function(move, iterations, model = path_model, code = character(0))
  c(code, model, "algorithm a {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}")
tells = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# a run of one chain: the text (checked), the stored path, the chain and the diagnostics
path_run = function(move, iterations, expected, start = list(theta = c(0.5, 1)), ..., skeleton = TRUE)
  in_path_folder(path_file(move, iterations, ...), function(file)
  {
    tells(ilike::write_algorithm(MCMC(file, initial_values = list(start), seed = 1), format = "markdown"), expected)
    expect_length(list.files(), 0)
    suppressWarnings(ilike::MCMC(file, initial_values = list(start), seed = 1, results_name = "r"))
    o = ilike::load_mcmc_output("r")
    s = if (skeleton) as.data.frame(ilike::load_mcmc_skeleton("r"))
    list(s = s, chain = matrix(o$Value[order(o$Iteration, o$Dimension)], ncol = 2, byrow = TRUE), diagnostics = ilike::load_mcmc_diagnostics("r"))
  })
# the pieces of a path: where each starts, its velocity, how long it is, and the velocity after it
pieces = function(s)
{
  n = nrow(s)
  x = as.matrix(s[, c("x1", "x2")])
  v = as.matrix(s[, c("v1", "v2")])
  keep = s$Kind[-1] != "start"
  list(x = x[-n, ][keep, ], v = v[-n, ][keep, ], length = diff(s$Time)[keep], end = x[-1, ][keep, ], after = v[-1, ][keep, ], kind = s$Kind[-1][keep])
}
# the integral of a rate along a piece (Simpson)
along = function(rate, x, v, length)
{
  r = seq(0, length, length.out = 21)
  f = sapply(r, function(a) rate(x + a * v, v))
  as.numeric((matrix(f, ncol = 21) %*% c(1, rep(c(4, 2), 9), 4, 1)) * length / 60)
}
# the times of a point process: the integrals of its rate between its events are Exp(1)
expect_unit_exponential = function(integrals, happened, least = 100)
{
  total = cumsum(integrals)
  gaps = diff(c(0, total[happened]))
  expect_gt(length(gaps), least)
  expect_gt(ks.test(gaps, "pexp")$p.value, 1e-3)
}

test_that("zig_zag: the path, the flips and the rate of each element are those in the text", {
  skip_on_cran()
  M = t(chol(matrix(c(1, 0.6, 0.6, 2), 2)))
  for (case in list(list("zig_zag(theta, time = 0.7, t_max = 0.5, skeleton = true)", diag(2), "v_{i} \\leftarrow -v_{i}"),
                    list("zig_zag(theta, time = exponential(1.5), mass = [[1, 0.6], [0.6, 2]], safety = 1.5, skeleton = true)", diag(c(1, sqrt(2))), c("\\sqrt{C_{ii}} \\, w_{i}", "$c$ times", "\\mathrm{Exp}\\left(\\eta\\right)")),
                    list("zig_zag(theta, time = 0.7, mass = [[1, 0.6], [0.6, 2]], rotation = cholesky, skeleton = true)", M, c("v = M w", "w_{i} \\leftarrow -w_{i}"))))
  {
    p = pieces(path_run(case[[1]], 700, case[[3]])$s)
    expect_equal(unname(p$x + p$length * p$v), unname(p$end), tolerance = 1e-8)
    M = case[[2]]
    w = p$v %*% t(solve(M))
    expect_equal(unname(abs(w)), matrix(1, nrow(w), 2), tolerance = 1e-8)
    event = p$kind == "event"
    flipped = abs(p$after %*% t(solve(M)) - w) > 1
    expect_true(all(rowSums(flipped) == event))
    rates = sapply(seq_len(nrow(w)), function(k) along(function(x, v) pmax(0, -w[k, ] * (t(M) %*% path_gradient(x))), p$x[k, ], p$v[k, ], p$length[k]))
    for (i in 1:2)
      expect_unit_exponential(rates[i, ], which(flipped[, i]))
  }
})

test_that("bps: reflections, refreshments and their rates are those in the text", {
  skip_on_cran()
  C = matrix(c(1, 0.6, 0.6, 2), 2)
  p = pieces(path_run("bps(theta, time = 0.7, mass = [[1, 0.6], [0.6, 2]], refresh = 0.8, skeleton = true)", 900, c("g^{\\top} C \\, g", "$\\rho$, the rate of refreshments of the velocity: $0.8$"))$s)
  expect_equal(unname(p$x + p$length * p$v), unname(p$end), tolerance = 1e-8)
  event = p$kind == "event"
  reflected = t(sapply(seq_len(nrow(p$v)), function(k) { g = path_gradient(p$end[k, ]); v = p$v[k, ]; v - 2 * sum(v * g) / sum(g * (C %*% g)) * as.numeric(C %*% g) }))
  bounced = event & (rowSums(abs(reflected - p$after)) < 1e-6)
  refreshed = event & !bounced
  expect_unit_exponential(sapply(seq_len(nrow(p$v)), function(k) along(function(x, v) max(0, -sum(v * path_gradient(x))), p$x[k, ], p$v[k, ], p$length[k])), which(bounced))
  expect_unit_exponential(0.8 * p$length, which(refreshed))
  w = p$after[refreshed, ] %*% t(solve(t(chol(C))))
  expect_gt(ks.test(as.numeric(w), "pnorm")$p.value, 1e-3)
  # the velocity at the end of a use is that at the start of the next
  expect_equal(unname(p$after[!event, ]), unname(p$v[!event, ]), tolerance = 1e-8)
})

test_that("a bounded support: the faces reflect the path as in the text", {
  skip_on_cran()
  model = c(path_model[1], "model {", "  for (j in 1:2) theta[j] ~ exp(1)", "  for (i in 1:3) y[i] ~ norm(theta[1]*theta[2], 1.5)", "}")
  C = matrix(c(1, 0.6, 0.6, 2), 2)
  for (process in c("zig_zag", "bps"))
  {
    p = pieces(path_run(paste0(process, "(theta, time = 0.7, mass = [[1, 0.6], [0.6, 2]], skeleton = true)"), 600, c("a face of the support, $0$", if (process == "bps") "C_{\\cdot i}"), model = model)$s)
    expect_true(all(p$end >= 0))
    at_face = which((p$end[, 1] == 0 | p$end[, 2] == 0) & (p$kind == "event"))
    expect_gt(length(at_face), 50)
    for (k in at_face)
    {
      i = which(p$end[k, ] == 0)
      v = p$v[k, ]
      expect_equal(unname(p$after[k, ]), unname(if (process == "zig_zag") replace(v, i, -v[i]) else v - 2 * v[i] / C[i, i] * C[, i]), tolerance = 1e-8)
    }
  }
})

test_that("the bound of the file, minibatches and their centre", {
  skip_on_cran()
  code = c("cpp {", "// a row for each element: far above every rate that is met here",
           "arma::mat high(const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data) { arma::mat b(2, 2, arma::fill::value(60.0)); return b; }", "}")
  subsets = combn(3, 2)
  estimates = function(x) { g = term_gradients(x); prior_gradient(x) + sapply(1:3, function(k) 3 / 2 * rowSums(g[, subsets[, k]])) }
  centred = function(x, c0) { d = term_gradients(x) - term_gradients(c0); path_gradient(c0) - prior_gradient(c0) + prior_gradient(x) + sapply(1:3, function(k) 3 / 2 * rowSums(d[, subsets[, k]])) }
  for (centre in c(FALSE, TRUE))
  {
    run = path_run(paste0("zig_zag(theta, time = 0.7, subsample = 2, bound = user(cpp::high), skeleton = true", if (centre) ", adapt = control_variate(until = iterations(11))", ")"), 700,
                   c("the function `high`", "\\max\\left\\{0, a + b \\, r\\right\\}", "With a row for each element", "\\hat{\\nabla} \\log", if (centre) "after uses 6 to 11 of the move"), code = code)
    expect_equal(sum(run$diagnostics$bound_violations), 0)
    p = pieces(run$s)
    c0 = if (centre) colMeans(run$chain[6:11, ]) else NULL
    use = if (centre) which(cumsum(p$kind == "end") >= 11)[-1] else seq_along(p$kind)
    gradients = function(x) if (centre) centred(x, c0) else estimates(x)
    flipped = (p$after != p$v)[use, ]
    # each minibatch is new, so the rate of an element is the average of its rates over the minibatches
    rates = sapply(use, function(k) along(function(x, v) rowMeans(pmax(-v * gradients(x), 0)), p$x[k, ], p$v[k, ], p$length[k]))
    for (i in 1:2)
      expect_unit_exponential(rates[i, ], which(flipped[, i]))
  }
  # langevin: with a normal likelihood the terms' gradients differ by the same amount, so with a centre the estimate is
  # the exact gradient; the first step has no centre yet, and shows the noise of its minibatch
  y = c(0, 10, 23, 51, 87, 160)
  in_path_folder(path_file("unadjusted(langevin(mu, 1, 0.01, subsample = 2), adapt = control_variate(centre = start))", 500,
                           model = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(5, 2)", "  for (i in 1:6) y[i] ~ norm(mu, 1)", "}")), function(file)
  {
    tells(ilike::write_algorithm(MCMC(file, initial_values = list(list(mu = 40))), format = "markdown"), "before its first use of this move", "\\left(\\nabla \\log L_{j}")
    ilike::MCMC(file, initial_values = list(list(mu = 40)), seed = 1, results_name = "r")
    x = c(40, ilike::load_mcmc_output("r")$Value)
    from = x[-501]
    noise = (diff(x) - 0.005 * (-(from - 5) / 4 + sum(y) - 6 * from)) / 0.1
    expect_gt(abs(noise[1]), 5)
    expect_gt(ks.test(noise[-1], "pnorm")$p.value, 1e-3)
  })
})

test_that("adaptation: speeds from am(), and the horizon", {
  skip_on_cran()
  run = path_run("zig_zag(theta, time = 0.7, skeleton = true, adapt = am(kappa = 0.7, C = 0.9, until = iterations(80)))", 120, c("What is kept is $w$", "\\Sigma_{n - 1}", "$C$ is set to $\\Sigma_{n}$ every $d$ updates"))
  mu = c(0.5, 1)
  S = diag(2)
  C = S
  begins = as.matrix(run$s[run$s$Kind == "start", c("v1", "v2")])
  for (n in 1:119)
  {
    if (n <= 80)
    {
      gain = 0.9 * (n + 1)^-0.7
      d = run$chain[n, ] - mu
      mu = mu + gain * d
      S = S + gain * (d %*% t(d) - S)
      if (n %% 2 == 0) C = S
    }
    expect_equal(unname(abs(begins[n + 1, ])), sqrt(diag(C)), tolerance = 1e-5)
  }
  run = path_run("bps(theta, time = 0.7, t_max = tune(until = iterations(35), start = 0.4))", 60, c("$H$ is tuned in the first $35$ uses", "2^{-3} H"), skeleton = FALSE)
  d = run$diagnostics
  grid = 0.4 * 2^(-3:3)
  expect_equal(d$t_max[1:35], rep(grid, 5), tolerance = 1e-8)
  late = 19:35
  cost = sapply(grid, function(h) mean(d$gradient_evaluations[late][abs(d$t_max[late] - h) < 1e-9]) / 0.7)
  expect_equal(d$t_max[36:60], rep(grid[which.min(cost)], 25), tolerance = 1e-8)
})

# --- moves without a stored path: a simulation of the text ------------------------------

# the first time of a process with this rate before h, or Inf (thinning, with a bound from a grid)
first_time = function(rate, h)
{
  bound = 1.3 * max(sapply(seq(0, h, length.out = 12), rate)) + 0.05
  r = 0
  repeat
  {
    r = r + rexp(1, bound)
    if (r >= h) return(Inf)
    if (runif(1) * bound < rate(r)) return(r)
  }
}
boomerang_text = function(x, v, delta, centre, C, rho)
{
  t = 0
  L = t(chol(C))
  while (t < delta)
  {
    h = min(0.3, delta - t)
    at = function(r) centre + cos(r) * (x - centre) + sin(r) * v
    velocity = function(r) cos(r) * v - sin(r) * (x - centre)
    g = function(r) path_gradient(at(r)) + as.numeric(solve(C, at(r) - centre))
    r = first_time(function(r) max(0, -sum(velocity(r) * g(r))), h)
    again = rexp(1, rho)
    s = min(r, again, h)
    new_v = if (s == h) velocity(h) else if (again < r) as.numeric(L %*% rnorm(2)) else { G = g(r); u = velocity(r); u - 2 * sum(u * G) / sum(G * (C %*% G)) * as.numeric(C %*% G) }
    x = at(s)
    v = new_v
    t = t + s
  }
  list(x = x, v = v)
}
# the factors of the model: what each reads, and its gradient there
path_factors = c(lapply(1:2, function(j) list(S = j, g = function(x) -x[j] / j^2)), lapply(1:3, function(i) list(S = 1:2, g = function(x) term_gradients(x)[, i])))
local_text = function(x, v, delta, C, rho, locally)
{
  t = 0
  while (t < delta)
  {
    # (the clocks have no memory, so all can be made again after each event)
    h = min(0.3, delta - t)
    times = sapply(path_factors, function(f) first_time(function(r) max(0, -sum(v[f$S] * f$g(x + r * v))), h))
    again = rexp(1, rho)
    s = min(times, again, h)
    x = x + s * v
    if (s == again) { S = if (locally) path_factors[[sample(5, 1)]]$S else 1:2; v[S] = rnorm(length(S)) * sqrt(C[S]) }
    else if (s < h) { f = path_factors[[which.min(times)]]; S = f$S; g = f$g(x); v[S] = v[S] - 2 * sum(v[S] * g) / sum(C[S] * g^2) * C[S] * g }
    t = t + s
  }
  list(x = x, v = v)
}
bouncy_text = function(x, p, eps, C, rho, bounce)
{
  p = rho * p + sqrt(1 - rho^2) * as.numeric(solve(chol(solve(C)), diag(2)) %*% c(0, 0)) + sqrt(1 - rho^2) * as.numeric(t(chol(solve(C))) %*% rnorm(2))
  ratio = function(a, b) min(1, exp(path_log(a) - path_log(b)))
  x1 = x + eps * as.numeric(C %*% p)
  a1 = ratio(x1, x)
  if (runif(1) < a1) return(list(x = x1, v = p))
  g = path_gradient(if (bounce == "inner") x else x1)
  r = 2 * sum(g * (C %*% p)) / sum(g * (C %*% g)) * g
  q = if (bounce == "normal") -p + r else p - r
  if (bounce == "inner")
  {
    a2 = (1 - ratio(x - eps * as.numeric(C %*% q), x)) / (1 - a1)
    if (runif(1) < a2) return(list(x = x, v = q))
  }
  else
  {
    x2 = x1 + eps * as.numeric(C %*% q)
    a2 = exp(path_log(x2) - path_log(x)) * (1 - ratio(x1, x2)) / (1 - a1)
    if (runif(1) < a2) return(list(x = x2, v = q))
  }
  list(x = x, v = -p)
}
# many chains from one point for a few uses of the move, against the simulation
expect_same_law = function(move, uses, expected, first, step, chains = 1500)
  in_path_folder(path_file(move, uses), function(file)
  {
    start = c(0.5, 1)
    tells(ilike::write_algorithm(MCMC(file, initial_values = list(list(theta = start))), format = "markdown"), expected)
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(theta = start)), chains), number_of_chains = chains, seed = 1, results_name = "r"))
    o = ilike::load_mcmc_output("r")
    set.seed(3)
    simulated = array(0, c(chains, uses, 2))
    for (k in seq_len(chains))
    {
      state = list(x = start, v = first())
      for (n in seq_len(uses)) { state = step(state$x, state$v); simulated[k, n, ] = state$x }
    }
    for (n in seq_len(uses))
    {
      seen = sapply(1:2, function(j) { q = o[(o$Iteration == n) & (o$Dimension == j), ]; q$Value[order(q$Chain)] })
      expect_equal(nrow(seen), chains)
      for (direction in list(c(1, 0), c(0, 1), c(1, 1), c(1, -1)))
        expect_gt(suppressWarnings(ks.test(as.numeric(seen %*% direction), as.numeric(simulated[, n, ] %*% direction)))$p.value, 1e-4)
    }
  })

test_that("boomerang: the ellipse, the events and the refreshments", {
  skip_on_cran()
  C = matrix(c(1, 0.6, 0.6, 2), 2)
  L = t(chol(C))
  expect_same_law("boomerang(theta, time = 1.2, mean = [0.3, 0.8], mass = [[1, 0.6], [0.6, 2]], refresh = 0.4)", 2, c("x^{*} + \\cos\\left(r\\right)", "C^{-1} \\left(\\theta\\left(r\\right) - x^{*}\\right)", "$x^{*}$, the centre: $\\left(0.3, 0.8\\right)$"),
                  function() as.numeric(L %*% rnorm(2)), function(x, v) boomerang_text(x, v, 1.2, c(0.3, 0.8), C, 0.4))
  # no events and no refreshments when the target is N(x*, C): a rotation, whose steps follow a recursion
  run = path_run("boomerang(theta, time = 0.4, mean = [1, -1], mass = [[1, 0], [0, 4]], refresh = 0)", 30, "The path is an ellipse", model = c("model {", "  for (j in 1:2) theta[j] ~ norm(3 - 2*j, j)", "}"), skeleton = FALSE)
  e = sweep(run$chain, 2, c(1, -1))
  expect_equal(e[3:30, ], 2 * cos(0.4) * e[2:29, ] - e[1:28, ], tolerance = 1e-6)
})

test_that("local_bps: the clocks of the factors, and both refreshments", {
  skip_on_cran()
  for (locally in c(FALSE, TRUE))
    expect_same_law(paste0("local_bps(theta, time = 1, mass = [[1, 0], [0, 2]], refresh = 0.6", if (locally) ", refreshment = local", ")"), 2,
                    c("\\lambda_{k} &= \\max", "is a factor", if (locally) "with probability $1 / K$" else "give every factor a new clock"),
                    function() rnorm(2) * c(1, sqrt(2)), function(x, v) local_text(x, v, 1, c(1, 2), 0.6, locally))
})

test_that("bouncy: each kind of bounce, with the momentum kept", {
  skip_on_cran()
  C = matrix(c(1, 0.6, 0.6, 2), 2)
  for (bounce in c("outer", "inner", "normal"))
    expect_same_law(paste0("bouncy(theta, step = 0.9, mass = [[1, 0.6], [0.6, 2]], persistence = 0.7, bounce = ", bounce, ")"), 3,
                    c("p \\leftarrow \\rho \\, p", if (bounce == "inner") "stays" else "\\theta_{2} &= \\theta_{1}"),
                    function() as.numeric(t(chol(solve(C))) %*% rnorm(2)), function(x, p) bouncy_text(x, p, 0.9, C, 0.7, bounce), chains = 3000)
})

test_that("the coupling of bps and boomerang: how often two chains meet", {
  skip_on_cran()
  model = c("model {", "  mu ~ norm(0, 3)", "}")
  for (boomerang in c(FALSE, TRUE))
    in_path_folder(c(model, "algorithm u {", paste0("  move m = ", if (boomerang) "boomerang" else "bps", "(mu, time = 2, refresh = 2)"), "}"), function(file)
    {
      tells(ilike::write_algorithm(unbiased_MCMC(file), format = "markdown"), "by their refreshments", if (boomerang) "\\frac{\\cos d}{\\sin d}" else "\\frac{1}{d} \\, L^{-1}", "only when their velocities are equal too")
      ilike::unbiased_MCMC(file, pairs = 2000, burn_in = 1, length = 6, lag = 1, seed = 2, results_name = "u")
      o = ilike::load_unbiased_mcmc_output("u", nonzero = FALSE)
      met = vapply(split(o, o$Pair), function(p) { x = p$Value[p$Chain == "X"][order(p$Time[p$Chain == "X"])]; y = p$Value[p$Chain == "Y"][order(p$Time[p$Chain == "Y"])]; c(x[2], y[1], x[3] == y[2], x[4] == y[3]) }, numeric(4))
      # (once they have met, the second chain is not stored)
      met[4, is.na(met[4, ])] = 1
      expect_true(all(met[4, met[3, ] == 1] == 1))
      # one chain from (x, v) until time d, with the numbers of the events given: whether it had one
      gradient = function(x) -x / 9 + if (boomerang) x else 0
      flow = function(x, v, r) if (boomerang) c(cos(r) * x + sin(r) * v, cos(r) * v - sin(r) * x) else c(x + r * v, v)
      go = function(s, d, e)
      {
        # (events by inverting the rate's integral on a grid, with the same exponentials for both chains)
        r = seq(0, d, length.out = 60)
        path = sapply(r, function(a) flow(s[1], s[2], a))
        rate = pmax(0, -path[2, ] * gradient(path[1, ]))
        total = c(0, cumsum((rate[-1] + rate[-60]) / 2 * d / 59))
        k = which(total > e[1])[1]
        if (is.na(k)) return(c(path[, 60], 0))
        c(go(c(path[1, k], -path[2, k]), d - r[k], e[-1])[1:2], 1)
      }
      set.seed(8)
      simulate = function(x, y)
      {
        X = c(x, rnorm(1)); Y = c(y, rnorm(1))
        together = FALSE
        out = c(NA, NA)
        for (use in 1:2)
        {
          left = 2
          aim = FALSE
          d = rexp(1, 2)
          repeat
          {
            e = rexp(30)
            a = go(X, min(d, left), e)
            b = go(Y, min(d, left), e)
            X = a[1:2]
            Y = b[1:2]
            if (d >= left)
              break
            if (aim && (a[3] == 0) && (b[3] == 0)) Y[1] = X[1]
            left = left - d
            d = rexp(1, 2)
            w = rnorm(1)
            delta = (X[1] - Y[1]) * (if (boomerang) cos(d) / sin(d) else 1 / d)
            aim = runif(1) <= exp(0.5 * w^2 - 0.5 * (w + delta)^2)
            X[2] = w
            Y[2] = if (aim) w + delta else -w
          }
          out[use] = X[1] == Y[1]
        }
        out
      }
      expected = rowMeans(sapply(seq_len(ncol(met)), function(k) simulate(met[1, k], met[2, k])))
      seen = rowMeans(met[3:4, ])
      expect_gt(seen[1], 0.1)
      expect_lt(max(abs(seen - expected)), 4 * sqrt(0.5 / ncol(met)))
    })
})

test_that("what stops the run stops the text, and the LaTeX compiles", {
  skip_on_cran()
  model = c("model {", "  mu ~ norm(0, 3)", "}")
  for (case in list(list("zig_zag(mu)", "zig_zag cannot be coupled"), list("bps(mu, refresh = 0)", "refresh must be above 0")))
    in_path_folder(c(model, "algorithm u {", paste0("  move m = ", case[[1]]), "}"), function(file)
      expect_error(ilike::write_algorithm(unbiased_MCMC(file)), case[[2]]))
  skip_if(Sys.which("pdflatex") == "")
  for (move in c("zig_zag(theta, subsample = 2, adapt = control_variate(centre = start), skeleton = true)", "bps(theta, transform = [log(theta)], adapt = am())", "boomerang(theta, t_max = tune(until = iterations(20)), adapt = am())",
                 "local_bps(theta, refreshment = local, safety = 2)", "bouncy(theta, step = 0.1, bounce = inner)"))
    in_path_folder(path_file(move, 50, model = sub("norm(0, j)", "exp(1)", path_model, fixed = TRUE)), function(file)
    {
      text = ilike::write_algorithm(MCMC(file), standalone = TRUE)
      tells(text)
      writeLines(text, "t.tex")
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "t.tex"), stdout = FALSE, stderr = FALSE), 0)
    })
})

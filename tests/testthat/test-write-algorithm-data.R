# write_algorithm() for SMC() with sequence = data(...): the sampler that the text describes is written here in R, and
# its estimates of the evidence are compared with the engine's.

dt_folder = function(lines, body, inner = NULL)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "model.ilike")
  if (!is.null(inner)) writeLines(inner, "inner.ilike")
  suppressMessages(body("model.ilike"))
}
dt_point = function(n, phi, anneal) if (anneal) { k = floor(n * phi + 1e-9); c(k, max(0, n * phi - k) * (n * phi - k > 1e-8)) } else c(ceiling(n * phi - 1e-9), 0)
dt_stratified = function(W) pmin(findInterval((seq_along(W) - 1 + runif(length(W))) / length(W), cumsum(W), left.open = TRUE) + 1, length(W))

# The sampler. A factor is list(new(x): what a particle keeps; value(o, k, r): its log at kappa = k, rho = r;
# advance(o, k), and grow(P_moved, k, r): the exchange step's new `new`, or NULL)
dt_smc = function(P, factor, n, schedule, anneal, prior_draw, log_prior, step, iterations = 1, cess = NULL, exchange = NULL)
{
  x = replicate(P, prior_draw())
  o = lapply(x, factor$new, k = 0)
  W = rep(1 / P, P)
  log_Z = 0
  phi = schedule[1]
  value = function(o, phi) { p = dt_point(n, phi, anneal); factor$value(o, p[1], p[2]) }
  now = rep(0, P)
  repeat
  {
    trial = function(phi) vapply(o, value, 1, phi = phi) - now
    following = min(schedule[schedule > phi + 1e-12])
    if (!is.null(cess))
    {
      criterion = function(phi) { w = trial(phi); w = exp(w - max(w)); sum(W * w)^2 / sum(W * w^2) }
      if (criterion(following) < cess)
      {
        low = phi
        high = following
        for (j in 1:60) { middle = (low + high) / 2; if (criterion(middle) >= cess) low = middle else high = middle }
        following = low
      }
    }
    phi = following
    w = trial(phi)
    top = max(w)
    log_Z = log_Z + top + log(sum(W * exp(w - top)))
    W = W * exp(w - top)
    W = W / sum(W)
    if (phi >= 1 - 1e-12) return(log_Z)
    p = dt_point(n, phi, anneal)
    if (!is.null(factor$advance) && (p[2] == 0)) o = lapply(o, factor$advance, k = p[1])
    A = dt_stratified(W)
    x = x[A]
    o = o[A]
    W = rep(1 / P, P)
    before = x
    now = vapply(o, value, 1, phi = phi)
    for (i in 1:P)
      for (j in seq_len(iterations))
      {
        y = x[i] + rnorm(1, 0, step)
        if (log_prior(y) == -Inf) next
        new = factor$new(y, k = p[1] - (p[2] == 0))
        v = value(new, phi)
        if (log(runif(1)) < v + log_prior(y) - now[i] - log_prior(x[i]))
        {
          x[i] = y
          o[[i]] = if (!is.null(factor$advance) && (p[2] == 0)) factor$advance(new, p[1]) else new
          now[i] = v
        }
      }
    if (!is.null(exchange) && (p[2] == 0) && (mean(x != before) < exchange$below) && (factor$size() < exchange$max))
    {
      factor$resize(min(exchange$max, ceiling(exchange$multiply * factor$size())))
      o = lapply(x, function(v) factor$advance(factor$new(v, p[1] - 1), p[1]))
      u = vapply(o, value, 1, phi = phi) - now
      log_Z = log_Z + log(sum(W * exp(u)))
      W = W * exp(u) / sum(W * exp(u))
      now = now + u
    }
  }
}

# the text of a run, and its estimates against those of the R version
dt_compare = function(lines, parts, estimate, runs = 150, inner = NULL, particles = 12)
  dt_folder(lines, inner = inner, body = function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = particles), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in parts)
      expect_match(text, part, fixed = TRUE)
    recipe = ilike::compile(file)
    seen = vapply(1:runs, function(seed) as.numeric(ilike::SMC(recipe, number_of_particles = particles, seed = seed, progress = FALSE)), 1)
    set.seed(8)
    expect_gt(suppressWarnings(ks.test(seen, replicate(2 * runs, estimate())))$p.value, 1e-3)
  })

test_that("data points of statements: annealed or whole, in their order or a random one", {
  skip_on_cran()
  y = c(0.4, 3.0, -1.2, 1.1)
  file = function(sequence) c("data { y = [0.4, 3.0, -1.2, 1.1]; z = 1.5 }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:4) y[i] ~ norm(mu, 0.6)", "  z ~ norm(mu, 1)", "}", "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.7))", sequence, "}")
  # (the factor z is in every target after the first: with the prior only at the start)
  estimate = function(random, anneal, schedule, cess = NULL, z = TRUE)
  {
    order = if (random) sample(4) else 1:4
    factor = list(new = function(x, k) x, value = function(x, k, r) { d = dnorm(y[order], x, 0.6, log = TRUE); sum(d[seq_len(k)]) + (if (r > 0) r * d[k + 1] else 0) + (if (z) dnorm(1.5, x, 1, log = TRUE) else 0) })
    dt_smc(12, factor, 4, schedule, anneal, function() rnorm(1), function(x) dnorm(x, 0, 1, log = TRUE), 0.7, cess = cess)
  }
  dt_compare(file("  sequence = data(fraction, [0, 0.3, 0.7, 1], factors = [y], order = given)"),
             c("f_{\\mathrm{z}}\\left(X\\right) \\, f_{\\mathrm{y}}\\left(X; \\varphi_{t}\\right)", "f_{\\pi\\left(\\kappa + 1\\right)}\\left(X\\right)^{\\rho}", "$\\pi\\left(j\\right) = j$"), function() estimate(FALSE, TRUE, c(0, 0.3, 0.7, 1)))
  dt_compare(file("  sequence = data(fraction, [0, 0.3, 1], factors = [y], anneal = false)"), c("\\left\\lceil n \\varphi \\right\\rceil", "random order $\\pi$"), function() estimate(TRUE, FALSE, c(0, 0.3, 1)))
  dt_folder(file(c("  sequence = data(fraction, [0, 1], anneal = false)", "  target = cess(0.9)")), function(f) expect_error(ilike::write_algorithm(SMC(f, number_of_particles = 5)), "between which an adaptive target cannot choose"))
  dt_folder(sub("z ~ norm(mu, 1)", "factor function_of_z = density(log = cpp::g)", c(file("  sequence = data(fraction, [0, 1])"), "cpp {", "double g(const Parameters &parameters, const Data &data) { return dnorm(data[\"z\"][0], parameters[\"mu\"][0], 1.0); }", "}"), fixed = TRUE),
            function(f) expect_error(ilike::write_algorithm(SMC(f, number_of_particles = 5)), "cannot be taken in one at a time"))
})

dt_y = c(0.5, 1.6, -0.4, 0.3)
dt_inner = c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(cpp::A, 0.5)", "  factor obs = linear_gaussian(y, x, 1, 0.4)", "  time = ssm(i, 0, 3, t, 0, dt, 1, 1)", "}",
             "cpp { arma::mat A(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(parameters[\"a\"][0])); } }")
dt_outer = function(factor, sequence) c('import "inner.ilike" as inner', "data { y = [0.5, 1.6, -0.4, 0.3] }", "model {", "  a ~ unif(-1, 1)", paste0("  factor f = ", factor), "}", "algorithm g {", "  move m = metropolis(norm_rw(a, 0.5))", "  termination = iterations(2)", sequence, "}")
# a filter as the text has it: what it keeps is its state before the next observation, and that observation's log ratio
dt_filter = function(M, kind)
{
  start = function(a) if (kind == "kf") list(a = a, k = 0, Z = 0, m = 0, P = 1) else list(a = a, k = 0, Z = 0, X = rnorm(M))
  weigh = function(o)
  {
    y = dt_y[o$k + 1]
    if (kind == "pf") { o$w = dnorm(y, o$X, sqrt(0.4)); o$ratio = log(mean(o$w)) }
    else if (kind == "enkf") o$ratio = dnorm(y, mean(o$X), sqrt(var(o$X) + 0.4), log = TRUE)
    else o$ratio = dnorm(y, o$m, sqrt(o$P + 0.4), log = TRUE)
    o
  }
  advance = function(o, k)
  {
    while (o$k < k)
    {
      y = dt_y[o$k + 1]
      if (kind == "pf") o$X = o$X[dt_stratified(o$w / sum(o$w))]
      else if (kind == "enkf") o$X = o$X + var(o$X) / (var(o$X) + 0.4) * (y - o$X - rnorm(M, 0, sqrt(0.4)))
      else { K = o$P / (o$P + 0.4); o$m = o$m + K * (y - o$m); o$P = (1 - K) * o$P }
      if (kind == "kf") { o$m = o$a * o$m; o$P = o$a^2 * o$P + 0.5 } else o$X = o$a * o$X + rnorm(length(o$X), 0, sqrt(0.5))
      o$Z = o$Z + o$ratio
      o$k = o$k + 1
      if (o$k < 4) o = weigh(o)
    }
    o
  }
  list(new = function(a, k) advance(weigh(start(a)), max(k, 0)), value = function(o, k, r) o$Z + if (k > o$k) o$ratio else r * (if (r > 0) o$ratio else 0), advance = advance, size = function() M, resize = function(m) M <<- m)
}
dt_uniform = list(draw = function() runif(1, -1, 1), log = function(x) if (abs(x) < 1) 0 else -Inf)

test_that("SMC^2: the observations of a filter, whole or annealed, and the exchange step", {
  skip_on_cran()
  whole = "  sequence = data(fraction, [0, 0.25, 0.5, 0.75, 1], factors = [f], anneal = false)"
  annealed = c("  sequence = data(fraction, [0, 1], factors = [f])", "  target = cess(0.9)")
  estimate = function(M, kind, anneal, exchange = NULL)
    dt_smc(12, dt_filter(M, kind), 4, (0:4) / 4, anneal, dt_uniform$draw, dt_uniform$log, 0.5, 2, cess = if (anneal) 0.9, exchange = exchange)
  dt_compare(dt_outer("pf(inner, particles = 5)", whole), c("\\hat{Z}_{\\kappa}", "if an observation has entered since it was last done", "gets a new filter, run through the observations so far"), function() estimate(5, "pf", FALSE), inner = dt_inner)
  dt_compare(dt_outer("pf(inner, particles = 5)", annealed), c("\\left(\\frac{\\hat{Z}_{\\kappa + 1}}{\\hat{Z}_{\\kappa}}\\right)^{\\rho}", "taking in every one of $0.25, 0.5, 0.75$"), function() estimate(5, "pf", TRUE), inner = dt_inner)
  dt_compare(dt_outer("pf(inner, particles = 3, increase = exchange(below = 0.95, multiply = 2, max = 10))", whole), c("Exchange, for $f_{\\mathrm{f}}$", "$\\left\\lceil 2 \\, M \\right\\rceil$, but at most $10$"),
             function() estimate(3, "pf", FALSE, list(below = 0.95, multiply = 2, max = 10)), inner = dt_inner)
  dt_compare(dt_outer("enkf(inner, ensemble_members = 6, shifter = \"stochastic\")", annealed), "\\hat{L}_{\\kappa + 1}", function() estimate(6, "enkf", TRUE), inner = dt_inner)
  dt_compare(dt_outer("kf(inner)", annealed), "\\left(\\frac{L_{\\kappa + 1}}{L_{\\kappa}}\\right)^{\\rho}", function() estimate(0, "kf", TRUE), inner = dt_inner)
  dt_folder(dt_outer("pf(inner, particles = 5)", "  sequence = data(fraction, [0, 0.5, 1], factors = [f])"), inner = dt_inner, body = function(f)
    expect_error(ilike::write_algorithm(SMC(f, number_of_particles = 5)), "at most one observation at each step"))
})

test_that("a hidden Markov chain: a share of an observation is in its density", {
  skip_on_cran()
  lines = readLines(system.file("extdata", "lang_finite_state.ilike", package = "ilike"))
  lines = sub("lang_finite_state_inner.ilike", "inner.ilike", lines, fixed = TRUE)
  schedule = c(0:12) / 12
  lines = c(lines[seq_len(grep("^algorithm", lines)[1] - 1)], "algorithm g {", "  move m = metropolis(unif_rw(p, 0.3))", paste0("  sequence = data(fraction, [", paste(format(schedule, digits = 15), collapse = ", "), "], factors = [lik])"), "}")
  y = c(-1.2, -0.7, 0.4, 2.1, 1.8, 2.4)
  value = function(p, k, r)
  {
    P = p / 2 + (1 - 1.5 * p) * diag(3)
    phi = c(0.5, 0.3, 0.2)
    out = 0
    for (t in seq_len(k + (r > 0)))
    {
      a = dnorm(y[t], c(-1, 0.5, 2), 1)^(if (t > k) r else 1) * (if (t == 1) phi else as.vector(phi %*% P))
      out = out + log(sum(a))
      phi = a / sum(a)
    }
    out
  }
  dt_compare(lines, "g\\left(y_{\\kappa + 1} \\mid k\\right)^{\\rho}", inner = readLines(system.file("extdata", "lang_finite_state_inner.ilike", package = "ilike")), estimate = function()
  {
    # (a uniform proposal, as the file's move)
    environment(dt_smc)$rnorm = function(n, m, s) runif(n, -s, s)
    on.exit(rm("rnorm", envir = environment(dt_smc)))
    dt_smc(12, list(new = function(x, k) x, value = value), 6, schedule, TRUE, function() runif(1), function(x) if ((x > 0) && (x < 1)) 0 else -Inf, 0.3)
  })
})

test_that("the observations of a scoring rule", {
  skip_on_cran()
  y = c(0.4, 3.0, -1.2, 1.1)
  code = c("cpp {", "Data simulate_1(RandomNumberGenerator &rng, const Parameters &parameters)", "{ return Data(\"y\", arma::colvec(1, arma::fill::value(rnorm(rng, parameters[\"mu\"][0], 1.0)))); }",
           "Data forecast(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)", "{ return Data(\"y\", arma::colvec(1, arma::fill::value(parameters[\"mu\"][0] * data[\"y\"](t - 2) + rnorm(rng, 0.0, 1.0)))); }", "}")
  file = function(factor, order) c("data { y = [0.4, 3.0, -1.2, 1.1] }", "model {", "  mu ~ norm(0, 1)", paste0("  factor f = sbi(", factor, ", data = y)"), "}", "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.7))", paste0("  sequence = data(fraction, [0, 0.3, 0.7, 1], factors = [f], order = ", order, ")"), "}", code)
  pairs = function(f, z) { d = f(z, z); (sum(d) - sum(diag(d))) / 20 }
  distance = function(u, v) abs(outer(u, v, "-"))
  kappa = function(u, v) exp(-outer(u, v, "-")^2 / 2)
  run = function(new, value, n) dt_smc(12, list(new = new, value = value), n, c(0, 0.3, 0.7, 1), TRUE, function() rnorm(1), function(x) dnorm(x, 0, 1, log = TRUE), 0.7)
  shares = function(n, order, k, r) { a = rep(0, n); a[order[seq_len(k)]] = 1; if (r > 0) a[order[k + 1]] = r; a }
  dt_compare(file("energy_score(5), simulate = cpp::simulate_1", "random"), c("\\sum_{i} a_{i} \\left(", "$a_{i} = \\rho$ for the next one", "in a random order"), function()
  {
    order = sample(4)
    run(function(x, k) rnorm(5, x), function(z, k, r) -sum(shares(4, order, k, r) * (2 * colMeans(distance(z, y)) - pairs(distance, z))), 4)
  })
  dt_compare(file("mmd(5, bandwidth = 1), simulate = cpp::simulate_1", "given"), c("\\left(\\sum_{i} a_{i}\\right) \\left(", "\\sum_{i, j} a_{i} \\, \\kappa"), function()
    run(function(x, k) rnorm(5, x), function(z, k, r) { a = shares(4, 1:4, k, r); -(sum(a) * (pairs(kappa, z) + (sum(kappa(y, y)) - 4) / 12) - 2 * sum(a * colMeans(kappa(z, y)))) }, 4))
  dt_compare(file("energy_score(5), forecast = cpp::forecast, from = 2", "given"), "The forecasts of a row are simulated when it enters, and kept", function()
    run(function(x, k) sapply(2:4, function(t) rnorm(5, x * y[t - 1])), function(z, k, r) -sum(shares(3, 1:3, k, r) * vapply(1:3, function(t) 2 * mean(abs(z[, t] - y[t + 1])) - pairs(distance, z[, t]), 1)), 3))
})

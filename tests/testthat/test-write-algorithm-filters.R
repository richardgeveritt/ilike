# write_algorithm() for PF(), KF(), EnKF() and IENKI(), and for likelihoods
# computed by a filter. As in test-write-algorithm-smc.R, runs are recomputed from
# the formulas in the text.

in_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
described = function(call_text, ...)
{
  expect_length(attr(call_text, "not_described"), 0)
  for (part in c(...))
    expect_match(call_text, part, fixed = TRUE)
}
log_mean = function(l) max(l) + log(mean(exp(l - max(l))))
log_normal = function(y, m, S) { v = y - m; as.numeric(-0.5 * length(y) * log(2 * pi) - 0.5 * log(det(S)) - 0.5 * t(v) %*% solve(S, v)) }
root = function(S) { e = eigen(S, symmetric = TRUE); e$vectors %*% (sqrt(e$values) * t(e$vectors)) }
time_line = function(last, predictions = 1)
  paste0("  time = ssm(index = i, first_index = 0, last_index = ", last, ", time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = ", predictions, ")")

A = matrix(c(0.9, 0.1, 0, 0.7), 2)
Q = matrix(c(0.4, 0.1, 0.1, 0.3), 2)
P1 = matrix(c(1.5, 0.3, 0.3, 1), 2)
m1 = c(0.5, -0.2)
m_text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
ssm_lines = function(measurements, data, last, predictions = 1, q = Q)
  c("data {", paste0("  ", data), "}", "model {", paste0("  x ~ mvnorm([0.5, -0.2], ", m_text(P1), ")"), paste0("  transition x = linear_gaussian(", m_text(A), ", ", m_text(q), ")"),
    paste0("  ", measurements), time_line(last, predictions), "}")

test_that("KF(): the recursions in the text give the engine's likelihood", {
  skip_on_cran()
  y = c(0.4, 1.2, -0.5, 0.3)
  z = c(0.1, 0.6, 0.9, -1.1)
  H = list(matrix(c(1, 0.5), 1), matrix(c(-1, 1), 1))
  R = c(0.5, 0.8)
  lines = ssm_lines(c("factor o1 = linear_gaussian(y, x, [[1, 0.5]], 0.5)", "factor o2 = linear_gaussian(z, x, [[-1, 1]], 0.8)"),
                    c("y = [0.4, 1.2, -0.5, 0.3]", "z = [0.1, 0.6, 0.9, -1.1]"), 3, predictions = 2)
  in_folder(lines, function(file)
  {
    described(ilike::write_algorithm(KF(file), format = "markdown"), "$P \\leftarrow A P A^{\\top} + Q$, 2 times in turn", "for each measurement in turn", "$t = 1, \\ldots, 4$",
              "2 transitions since step $t - 1$")
    m = m1
    P = P1
    log_L = 0
    for (t in 1:4)
    {
      if (t > 1)
        for (r in 1:2) { m = A %*% m; P = A %*% P %*% t(A) + Q }
      for (j in 1:2)
      {
        S = H[[j]] %*% P %*% t(H[[j]]) + R[j]
        K = P %*% t(H[[j]]) %*% solve(S)
        v = c(y[t], z[t])[j] - H[[j]] %*% m
        log_L = log_L + log_normal(c(y[t], z[t])[j], H[[j]] %*% m, S)
        m = m + K %*% v
        P = P - K %*% S %*% t(K)
      }
    }
    expect_equal(as.numeric(ilike::KF(file)), log_L, tolerance = 1e-8)
    described(ilike::write_algorithm(KF(file, steady_state = 1e-3), format = "markdown"), "more than $0.001$ times its largest element")
  })
})

# a filter on lang_ssm_apf.ilike, recomputed from its particles, weights and parents. log_eta(x, t), log_q1(x) and
# log_q(x, from, t): the look-ahead and the proposals (NULL: not used)
expect_filter = function(algorithm, expected, log_eta = NULL, log_q1 = NULL, log_q = NULL)
{
  y = c(0.5, 1, 0.2, -0.3, 0.8)
  in_folder(character(0), function(unused)
  {
    file = system.file("extdata", "lang_ssm_apf.ilike", package = "ilike")
    P = 30
    described(ilike::write_algorithm(PF(file, algorithm = algorithm, number_of_particles = P), format = "markdown"), expected)
    value = ilike::PF(file, algorithm = algorithm, number_of_particles = P, seed = 4, results_name = "r", smc_iterations_to_store = 20, progress = FALSE)
    o = ilike::load_smc_output("r")
    o = o[order(o$Target, o$Particle), ]
    W = rep(1 / P, P)
    log_Z = 0
    before = NULL
    for (t in 1:5)
    {
      g = o[o$Target == t, ]
      x = g$Value
      w = dnorm(y[t], x, 1, log = TRUE)
      if (t == 1)
      {
        if (!is.null(log_q1)) w = w + dnorm(x, 0, 1, log = TRUE) - log_q1(x)
      }
      else
      {
        from = before[g$AncestorIndex]
        if (!is.null(log_q)) w = w + dnorm(x, 0.9 * from, sqrt(0.5), log = TRUE) - log_q(x, from, t)
        if (!is.null(log_eta)) w = w - log_eta(from, t - 1)
      }
      if (!is.null(log_eta) && (t < 5)) w = w + log_eta(x, t)
      log_Z = log_Z + log(sum(W * exp(w)))
      W = W * exp(w) / sum(W * exp(w))
      expect_equal(g$NormalisingConstant[1], log_Z, tolerance = 1e-6)
      # (with a look-ahead the weights written are those without it, but at the last step it is 1)
      if (is.null(log_eta) || (t == 5))
        expect_equal(exp(g$LogWeight), W, tolerance = 1e-6)
      # (resampled at every step: the weights are not all equal)
      W = rep(1 / P, P)
      before = x
    }
    expect_equal(as.numeric(value), log_Z, tolerance = 1e-6)
  })
}

test_that("PF(): the weights in the text are the engine's, with a proposal and with a look-ahead", {
  skip_on_cran()
  y = c(0.5, 1, 0.2, -0.3, 0.8)
  expect_filter("bootstrap", "drawn from the transition $f$ (default: the bootstrap filter)")
  expect_filter("predictive", "with the mean of the transition from $x_{t}$ in place of $x_{t + 1}$", log_eta = function(x, t) dnorm(y[t + 1], 0.9 * x, 1, log = TRUE))
  # Pitt and Shephard's: eta_t = N(y_{t+1}; a x, q + r), q the transition given the data
  v = 1 / (1 / 0.5 + 1)
  expect_filter("adapted", c("\\frac{f\\left(X_{i} \\mid X_{i}^{-}\\right)}{q\\left(X_{i} \\mid X_{i}^{-}\\right)}", "\\frac{\\eta_{t}\\left(X_{i}\\right)}{\\eta_{t - 1}\\left(X_{i}^{-}\\right)}"),
                log_eta = function(x, t) dnorm(y[t + 1], 0.9 * x, sqrt(1.5), log = TRUE), log_q = function(x, from, t) dnorm(x, v * (0.9 * from / 0.5 + y[t]), sqrt(v), log = TRUE))
})

test_that("PF(): what changes its steps is not written out", {
  skip_on_cran()
  file = system.file("extdata", "lang_ssm_apf.ilike", package = "ilike")
  text = ilike::write_algorithm(PF(file, algorithm = "bootstrap", random_numbers = "rqmc"), format = "markdown")
  expect_equal(attr(text, "not_described"), "the steps of the algorithm")
  expect_match(text, "because the run has random_numbers = rqmc.", fixed = TRUE)
  expect_error(ilike::write_algorithm(PF(file, algorithm = "bootstrap", random_numbers = "rqmc"), strict = TRUE), "random_numbers = rqmc")
})

# --- ensembles --------------------------------------------------------------------------

members = function(name)
{
  o = ilike::load_enk_output(name)
  lapply(unname(split(o, o$Target)), function(g) list(X = matrix(g$Value[order(g$Particle, g$Dimension)], ncol = max(g$Dimension), byrow = TRUE), Z = g$NormalisingConstant[1], parameters = as.character(g$TargetParameters[1])))
}
# the update of the text; V the noise's covariance, eps its draws (for stochastic)
update_members = function(X, y, H, V, shifter, eps = NULL)
{
  N = nrow(X)
  h = X %*% t(H)
  S = cov(h) + V
  K = cov(X, h) %*% solve(S)
  Xc = sweep(X, 2, colMeans(X))
  if (shifter == "stochastic")
    return(X + sweep(-h - eps, 2, y, "+") %*% t(K))
  G = if (shifter == "sqrt") diag(ncol(X)) - cov(X, h) %*% solve(root(S)) %*% solve(root(S) + root(V)) %*% H else
  {
    d = svd(t(Xc) / sqrt(N - 1))
    keep = d$d > 1e-12
    U = d$u[, keep, drop = FALSE]; E = d$v[, keep, drop = FALSE]; D = diag(d$d[keep], sum(keep))
    Y = sweep(h, 2, colMeans(h)) / sqrt(N - 1)
    M = diag(sum(keep)) - t(E) %*% Y %*% solve(V + t(Y) %*% Y) %*% t(Y) %*% E
    U %*% D %*% root(M) %*% solve(D) %*% t(U)
  }
  sweep(Xc %*% t(G), 2, as.vector(colMeans(X) + K %*% (y - colMeans(h))), "+")
}
# the noise that a stochastic update used, from the members before and after it (one measurement)
noise_used = function(X, after, y, H, V)
{
  h = X %*% t(H)
  K = cov(X, h) / (var(as.vector(h)) + V)[1]
  y - h - (after - X) %*% K / sum(K^2)
}
unbiased_density = function(y, u)
{
  N = length(u)
  log_c = function(d, v) -d * v / 2 * log(2) - d * (d - 1) / 4 * log(pi) - sum(lgamma((v - seq_len(d) + 1) / 2))
  B = sum((u - mean(u))^2)
  inner = B - (y - mean(u))^2 / (1 - 1 / N)
  -0.5 * log(2 * pi) + log_c(1, N - 2) - log_c(1, N - 1) - 0.5 * log(1 - 1 / N) - (N - 3) / 2 * log(B) + (N - 4) / 2 * log(inner)
}
# the adjustment update of one variable, with its simulated data h: by a number G > 0
update_members_known = function(X, h, y, V)
{
  N = nrow(X)
  Xc = X - mean(X)
  E = Xc / sqrt(sum(Xc^2))
  Y = (h - mean(h)) / sqrt(N - 1)
  M = 1 - sum(E * Y)^2 / as.vector(V + sum(Y^2))
  mean(X) + as.vector(cov(X, h) / (var(h) + V)) * (y - mean(h)) + sqrt(M) * Xc
}
H = matrix(c(1, 0.5), 1)

test_that("EnKF(): each update and each density in the text is the engine's", {
  skip_on_cran()
  N = 12
  one_step = function(R, shifter, ...)
    in_folder(c(ssm_lines(paste0("factor o = linear_gaussian(y, x, [[1, 0.5]], ", R, ")"), "y = [1.7]", 0), "algorithm e {", paste0("  shifter = ", shifter, "()"), "}"), function(file)
    {
      described(ilike::write_algorithm(EnKF(file, number_of_ensemble_members = N, ...), format = "markdown"), "$h_{j} = H X_{j}$", "$V = R$")
      value = ilike::EnKF(file, number_of_ensemble_members = N, seed = 6, results_name = "r", ...)
      list(X = members("r")[[1]]$X, value = as.numeric(value))
    })
  # (data with a very large variance leave the members at their starting draws)
  start = one_step("1e14", "sqrt")$X
  V = matrix(0.6)
  h = start %*% t(H)
  for (shifter in c("sqrt", "adjustment", "stochastic"))
  {
    run = one_step("0.6", shifter)
    eps = if (shifter == "stochastic") noise_used(start, run$X, 1.7, H, V) else NULL
    expect_equal(run$X, update_members(start, 1.7, H, V, shifter, eps), tolerance = 1e-5)
    expect_equal(run$value, log_normal(1.7, mean(h), var(h) + V), tolerance = 1e-6)
  }
  # (the noise of the last run has the variance R, and is what the unbiased density reads)
  run = one_step("0.6", "stochastic", estimator = "unbiased_gaussian")
  eps = noise_used(start, run$X, 1.7, H, V)
  expect_equal(run$value, unbiased_density(1.7, as.vector(h + eps)), tolerance = 1e-5)
  many = one_step("0.6", "stochastic")
  expect_equal(noise_used(start, many$X, 1.7, H, V), eps, tolerance = 1e-5)
})

test_that("EnKF(): several measurements in turn, and the smoothed past, in the text are the engine's", {
  skip_on_cran()
  N = 12
  # (a transition without noise, so that each forecast is known)
  run = function(R, ...)
    in_folder(c(ssm_lines(c(paste0("factor o1 = linear_gaussian(y, x, [[1, 0.5]], ", R[1], ")"), paste0("factor o2 = linear_gaussian(z, x, [[-1, 1]], ", R[2], ")")),
                          c("y = [1.7, 0.2, -0.4]", "z = [0.3, 0.9, 0.5]"), 2, q = 1e-18 * diag(2)), "algorithm e {", "  shifter = sqrt()", "}"), function(file)
    {
      described(ilike::write_algorithm(EnKF(file, number_of_ensemble_members = N, ...), format = "markdown"), "For each measurement in turn")
      value = ilike::EnKF(file, number_of_ensemble_members = N, seed = 6, results_name = "r", ...)
      list(X = lapply(members("r"), function(g) g$X), value = value)
    })
  X = run(c("1e14", "1e14"))$X[[1]]
  y = cbind(c(1.7, 0.2, -0.4), c(0.3, 0.9, 0.5))
  Hs = list(H, matrix(c(-1, 1), 1))
  R = c(0.6, 0.9)
  for (lag in c(0, 1))
  {
    result = run(c("0.6", "0.9"), smoother = TRUE, lag = lag)
    now = X
    log_L = 0
    past = list()
    for (t in 1:3)
    {
      if (t > 1) now = now %*% t(A)
      F = now
      for (j in 1:2)
      {
        h = now %*% t(Hs[[j]])
        log_L = log_L + log_normal(y[t, j], mean(h), var(h) + R[j])
        now = update_members(now, y[t, j], Hs[[j]], matrix(R[j]), "sqrt")
      }
      expect_equal(result$X[[t]], now, tolerance = 1e-5)
      for (l in seq_along(past))
        if ((lag == 0) || (l >= t - lag))
          past[[l]] = past[[l]] + (now - F) %*% t(cov(past[[l]], F) %*% solve(cov(F)))
      past[[t]] = now
    }
    expect_equal(as.numeric(result$value), log_L, tolerance = 1e-5)
    smoothed = attr(result$value, "smoothed")
    # (members, steps and elements, in whatever order the array has them)
    order = match(c(N, 3, 2), dim(smoothed))
    smoothed = aperm(smoothed, order)
    for (l in 1:3)
      expect_equal(smoothed[, l, ], past[[l]], tolerance = 1e-4, ignore_attr = TRUE)
  }
})

test_that("IENKI(): the targets, updates and estimates of the evidence in the text are the engine's", {
  skip_on_cran()
  N = 15
  run = function(R, section, ..., expected = character(0))
    in_folder(c("data { y = 2.1 }", "model {", paste0("  x ~ mvnorm([0.5, -0.2], ", m_text(P1), ")"), paste0("  factor o = linear_gaussian(y, x, [[1, 0.5]], ", R, ")"), "}", "algorithm e {", paste0("  ", section), "}"), function(file)
    {
      described(ilike::write_algorithm(IENKI(file, number_of_ensemble_members = N, ...), format = "markdown"), "$V = \\Delta_{t}^{-1} \\, R$", expected)
      value = ilike::IENKI(file, number_of_ensemble_members = N, seed = 6, results_name = "r", ...)
      list(steps = members("r"), value = as.numeric(value))
    })
  start = run("1e14", c("sequence = annealing(p, [0, 1])", "shifter = sqrt()"))$steps[[1]]$X
  log_L = function(X) dnorm(2.1, X %*% t(H), sqrt(0.6), log = TRUE)
  follow = function(result, shifter, estimator, lambda = NULL)
  {
    X = start
    log_Z = 0
    before = 0
    for (g in result$steps)
    {
      at = as.numeric(sub(".*=([^;]*);.*", "\\1", g$parameters))
      delta = at - before
      h = as.vector(X %*% t(H))
      V = matrix(0.6 / delta)
      eps = if (shifter == "stochastic") noise_used(X, g$X, 2.1, H, V) else NULL
      scaling = (1 - delta) / 2 * log(2 * pi) + (1 - delta) / 2 * log(0.6) - 0.5 * log(delta)
      moved = update_members(X, 2.1, H, V, shifter, eps)
      expect_equal(g$X, moved, tolerance = 1e-5)
      log_Z = log_Z + switch(estimator,
        product = log_mean(delta * log_L(X)),
        gaussian = scaling + log_normal(2.1, mean(h), var(h) + V),
        unbiased_gaussian = scaling + unbiased_density(2.1, h + as.vector(eps)),
        path = delta / 2 * (mean(log_L(X)) + mean(log_L(moved))),
        corrected_path = delta / 2 * (mean(log_L(X)) + mean(log_L(moved))) - delta^2 / 12 * (var(as.vector(log_L(moved))) - var(as.vector(log_L(X)))))
      expect_equal(g$Z, log_Z, tolerance = 1e-5)
      X = g$X
      before = at
    }
    expect_equal(before, 1, tolerance = 1e-6)
    expect_equal(result$value, log_Z, tolerance = 1e-5)
  }
  schedule = "sequence = annealing(p, [0, 0.3, 1])"
  for (shifter in c("sqrt", "adjustment", "stochastic"))
    follow(run("0.6", c(schedule, paste0("shifter = ", shifter, "()"))), shifter, "product")
  for (estimator in c("gaussian", "path", "corrected_path"))
    follow(run("0.6", c(schedule, "shifter = sqrt()"), estimator = estimator), "sqrt", estimator)
  follow(run("0.6", schedule, estimator = "unbiased_gaussian"), "stochastic", "unbiased_gaussian")
  # an adaptive schedule: the effective sample size is at its bound at every target but the last
  result = run("0.6", c("sequence = annealing(p, [0, 1])", "target = cess(0.7)", "shifter = sqrt()"), expected = "at least $0.7 \\, N$")
  follow(result, "sqrt", "product")
  expect_gt(length(result$steps), 1)
  X = start
  before = 0
  for (g in result$steps)
  {
    at = as.numeric(sub(".*=([^;]*);.*", "\\1", g$parameters))
    w = exp((at - before) * log_L(X))
    if (at < 1 - 1e-6) expect_equal(sum(w)^2 / sum(w^2), 0.7 * N, tolerance = 1e-5) else expect_gte(sum(w)^2 / sum(w^2), 0.7 * N - 1e-6)
    X = g$X
    before = at
  }
})

test_that("IENKI(): several likelihoods are described as used together", {
  skip_on_cran()
  lines = c("data { y = 1", "  z = 3 }", "model {", "  a ~ norm(0, 1)", "  factor o1 = linear_gaussian(y, a, 1, 1)", "  factor o2 = linear_gaussian(z, a, 1, 1)", "}")
  in_folder(lines, function(file)
    described(ilike::write_algorithm(IENKI(file, number_of_ensemble_members = 20, estimator = "gaussian"), format = "markdown"),
              "The likelihoods are used together, as one: $R$ is block diagonal", "$H$ has the rows of each likelihood's matrix"))
})

test_that("IENKI() with a simulator: the updates and estimates in the text are the engine's", {
  skip_on_cran()
  N = 15
  # (a simulator without noise of its own, so that each member's simulated data are known)
  f = function(x) x + 0.3 * x^2
  run = function(y, estimator, shifter)
    in_folder(c("cpp {", "Data simulate_y(RandomNumberGenerator &rng, const Parameters &p) { double a = p[\"a\"][0]; return Data(\"y\", a + 0.3*a*a); }", "}",
                paste0("data { y = ", y, " }"), "model {", "  a ~ norm(0, 1)", "  factor o = sbi(sl(10), simulate = cpp::simulate_y, data = y)", "}",
                "algorithm e {", "  sequence = annealing(p, [0, 0.4, 1])", paste0("  shifter = ", shifter, "()"), "}"), function(file)
    {
      text = ilike::write_algorithm(IENKI(file, number_of_ensemble_members = N, estimator = estimator), format = "markdown")
      described(text, "simulate data $h_{j}$ given $X_{j}$", "$V = \\left(\\Delta_{t}^{-1} - 1\\right) \\hat{R}$", "`simulate_y`")
      ilike::IENKI(file, number_of_ensemble_members = N, seed = 6, results_name = "r", estimator = estimator)
      members("r")
    })
  for (estimator in c("product", "gaussian", "path"))
  {
    steps = run(1.1, estimator, "adjustment")
    # the starting members: the first step's update undone, x = mean + (x' - mean - K (y - mean h)) / G, by a second run with other data
    other = run(2.1, estimator, "adjustment")
    expect_equal(diff(as.vector(steps[[1]]$X)), diff(as.vector(other[[1]]$X)), tolerance = 1e-6)
    X = steps[[1]]$X
    h = f(X)
    R_hat = var(h) - cov(X, h)^2 / var(X)
    delta = 0.6
    V = (1 / delta - 1) * R_hat
    expect_equal(steps[[2]]$X, update_members_known(X, h, 1.1, V), tolerance = 1e-5)
    g = function(X) mean(f(X)) + as.vector(cov(X, f(X)) / var(X)) * (X - mean(X))
    L = function(X) { h = f(X); dnorm(1.1, g(X), sqrt(as.vector(var(h) - cov(X, h)^2 / var(X))), log = TRUE) }
    increment = switch(estimator, product = log_mean(delta * L(X)),
                       gaussian = (1 - delta) / 2 * log(2 * pi) + (1 - delta) / 2 * log(R_hat) - 0.5 * log(delta) + log_normal(1.1, mean(h), var(h) + V),
                       path = delta / 2 * (mean(L(X)) + mean(L(steps[[2]]$X))))
    expect_equal(steps[[2]]$Z - steps[[1]]$Z, as.vector(increment), tolerance = 1e-5)
  }
})

test_that("a likelihood computed by a filter is described in a section of its own", {
  skip_on_cran()
  dir = system.file("extdata", package = "ilike")
  moves = "algorithm mcmc { move m = metropolis(norm_rw(a, 0.2))\n termination = iterations(10) }"
  outer = function(factor)
    c(paste0("import \"", file.path(dir, "lang_algorithmic_inner.ilike"), "\" as inner"), "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", paste0("  factor f = ", factor), "}", moves)
  check = function(factor, ...)
    in_folder(outer(factor), function(file) described(ilike::write_algorithm(MCMC(file), format = "markdown"), "## The filter that computes $f_{\\mathrm{f}}$", "`lang_algorithmic_inner.ilike`", ...))
  check("pf(inner, particles = 40)", "Number of particles: $P = 40$", "are estimates. The estimate at the current point is kept", "the value of the function `transition_matrix`")
  check("kf(inner)", "$\\log L$ is the log likelihood of the data, exactly")
  check("enkf(inner, ensemble_members = 30, shifter = sqrt)", "Number of ensemble members: $N = 30$", "\\tilde{K}")
  in_folder(outer("pf(inner, particles = 40, random_numbers = rqmc)"), function(file)
  {
    text = ilike::write_algorithm(MCMC(file), format = "markdown")
    expect_equal(attr(text, "not_described"), "factor f")
    expect_match(text, "random_numbers = rqmc", fixed = TRUE)
  })
})

test_that("the LaTeX of the filters compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(text)
  {
    file = tempfile(fileext = ".tex")
    on.exit(unlink(sub("tex$", "*", file)))
    writeLines(text, file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
  }
  apf = system.file("extdata", "lang_ssm_apf.ilike", package = "ilike")
  compiles(ilike::write_algorithm(PF(apf, algorithm = "optimal"), standalone = TRUE))
  compiles(ilike::write_algorithm(KF(apf, algorithm = "kalman", steady_state = 0.01), standalone = TRUE))
  compiles(ilike::write_algorithm(EnKF(apf, algorithm = "kalman", number_of_ensemble_members = 20, estimator = "unbiased_gaussian", smoother = TRUE), standalone = TRUE))
})

test_that("constants of the file and of the call are written with the values of the run", {
  skip_on_cran()
  constants = c("constants {", "  mu = 1", "  s = 2", "  h = 0.37", "  v = 0.41", "}")
  given = list(mu = 7.25, h = 0.53)
  time_model = c(constants, "data { y = [1.5, 0.2] }", "model {", "  x ~ norm(mu, s)", "  transition x = linear_gaussian(matrix = 0.9, covariance = h)",
                 "  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = v)", time_line(1), "}")
  in_folder(time_model, function(file)
  {
    calls = list(ilike::write_algorithm(KF(file, constants = given), format = "markdown"),
                 ilike::write_algorithm(PF(file, constants = given, number_of_particles = 20), format = "markdown"),
                 ilike::write_algorithm(EnKF(file, constants = given, number_of_ensemble_members = 20), format = "markdown"))
    for (text in calls)
    {
      described(text, "7.25", "$A$: $0.9$", "$Q$: $0.53 \\, \\mathbf{I}$", "$H$: $1$", "$R$: $0.41 \\, \\mathbf{I}$", "State $x_{t}$: `x` in the file")
      expect_false(grepl("0.37", text, fixed = TRUE))
    }
    # (the numbers in the text are the run's)
    m = 7.25; P = 4; log_L = 0
    for (y in c(1.5, 0.2))
    {
      if (y == 0.2) { m = 0.9 * m; P = 0.81 * P + 0.53 }
      S = P + 0.41
      log_L = log_L + dnorm(y, m, sqrt(S), log = TRUE)
      m = m + P / S * (y - m); P = P - P^2 / S
    }
    expect_equal(as.numeric(ilike::KF(file, constants = given)), log_L, tolerance = 1e-8)
  })
  static = function(v) c(constants, "data { y = 1.5 }", "model {", "  a ~ norm(mu, s)", paste0("  factor o = linear_gaussian(y, a, 1, ", v, ")"), "}",
                         "algorithm m {", "  move k = metropolis(norm_rw(a, h))", "  termination = iterations(20)", "}", "algorithm e {", "  shifter = sqrt()", "}", "algorithm i { }")
  for (v in c("v", "0.41"))
    in_folder(static(v), function(file)
    {
      likelihood = "the likelihood $y \\sim \\mathcal{N}\\left(H \\, a, R\\right)$, with $H$: $1$; $R$: $0.41 \\, \\mathbf{I}$"
      described(ilike::write_algorithm(MCMC(file, algorithm = "m", constants = given), format = "markdown"), likelihood, "7.25", "0.53")
      described(ilike::write_algorithm(SMC(file, algorithm = "m", constants = given, number_of_particles = 20), format = "markdown"), likelihood, "7.25", "0.53")
      described(ilike::write_algorithm(IS(file, algorithm = "i", constants = given, number_of_importance_points = 20), format = "markdown"), likelihood, "7.25")
      described(ilike::write_algorithm(IENKI(file, algorithm = "e", constants = given, number_of_ensemble_members = 20), format = "markdown"), "$R$: $0.41 \\, \\mathbf{I}$", "7.25")
    })
})

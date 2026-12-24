# write_algorithm() for MFDS(), maximise() and unbiased_MCMC(). As in the other
# files, runs are recomputed from the formulas in the text.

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
described = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}

# --- maximise() ------------------------------------------------------------------------

y_data = c(1.2, 0.4, 2.1, 1.7, 0.9, 1.4, 0.2, 1.1)
climb_model = c(paste0("data { y = [", paste(y_data, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)", "  s ~ gamma(2, 1)", "  for (j in 1:8) y[j] ~ norm(theta, s)", "}")
log_lik = function(t, s) sum(dnorm(y_data, t, s, log = TRUE))
log_post = function(t, s) log_lik(t, s) + dnorm(t, 0, 10, log = TRUE) + dgamma(s, 2, 1, log = TRUE)
# derivatives in theta (of the posterior or the likelihood), and in log s (of the likelihood)
d_theta = function(t, s, prior) sum(y_data - t) / s^2 - prior * t / 100
h_theta = function(t, s, prior) 8 / s^2 + prior / 100
d_log_s = function(t, s) sum((y_data - t)^2) / s^2 - 8
h_log_s = function(t, s) 2 * sum((y_data - t)^2) / s^2

# runs a section from theta = 0.3, s = 1.7; step(state) gives the next state of the moves, from the text's formulas
climb = function(section, step, expected, n = 25, tolerance = 1e-8)
  in_folder(c(climb_model, "algorithm m {", paste0("  ", section), if (!any(grepl("termination", section))) paste0("  termination = iterations(", n, ")"), "}"), function(file)
  {
    start = list(list(theta = 0.3, s = 1.7))
    described(ilike::write_algorithm(maximise(file, initial_values = start), format = "markdown"), expected)
    r = suppressWarnings(ilike::maximise(file, initial_values = start))
    path = r$path
    theta = path$Value[path$ParameterName == "theta"][order(path$Iteration[path$ParameterName == "theta"])]
    s = path$Value[path$ParameterName == "s"][order(path$Iteration[path$ParameterName == "s"])]
    state = list(theta = 0.3, s = 1.7, n = 0)
    for (n in seq_along(theta))
    {
      state$n = n
      state = step(state)
      expect_equal(c(theta[n], s[n]), c(state$theta, state$s), tolerance = tolerance)
    }
    list(result = r, state = state, iterations = length(theta))
  })
search_step = function(f, x, g, p)
{
  t = 1
  for (k in 1:60)
  {
    if (f(x + t * p) >= f(x) + 1e-4 * t * g * p - 1e-12 * abs(f(x))) return(x + t * p)
    t = t / 2
  }
  x
}

test_that("maximise(): the steps of sgd and adam in the text are the engine's", {
  skip_on_cran()
  climb("move m = sgd(theta, rate = 0.03, decay = 0.6, offset = 4, mass = 1.5)", function(z)
  {
    z$theta = z$theta + 0.03 * (z$n + 4)^-0.6 * 1.5 * d_theta(z$theta, z$s, 1)
    z
  }, c("\\left(n + A\\right)^{-\\kappa}", "No move changes $s$"))
  adam = function(largest) function(z)
  {
    g = d_theta(z$theta, z$s, 0)
    if (z$n == 1) z[c("m", "v", "top")] = 0
    z$m = 0.8 * z$m + 0.2 * g
    z$v = 0.99 * z$v + 0.01 * g^2
    z$top = max(z$top, z$v)
    z$theta = z$theta + 0.4 * z$n^-0.5 * (z$m / (1 - 0.8^z$n)) / (sqrt((if (largest) z$top else z$v) / (1 - 0.99^z$n)) + 1e-8)
    z
  }
  climb("move m = adam(theta, rate = 0.4, decay = 0.5, beta1 = 0.8, beta2 = 0.99, factors = [y])", adam(FALSE), "\\ell\\left(X\\right) &= \\log f_{\\mathrm{y}}\\left(X\\right)")
  climb("move m = adam(theta, rate = 0.4, decay = 0.5, beta1 = 0.8, beta2 = 0.99, amsgrad = true, factors = [y])", adam(TRUE), "v^{*}_{n}")
  # (for a single number the direction +1 or -1 drops out of a central difference; and one block of steps too long)
  climb("move m = sgd(theta, rate = 0.05, gradient = spsa(c = 0.1, factors = all), block_step = 0.2, factors = [y])", function(z)
  {
    c_n = 0.1 * z$n^-0.101
    g = (log_lik(z$theta + c_n, z$s) - log_lik(z$theta - c_n, z$s)) / (2 * c_n)
    if (abs(0.05 * g) <= 0.2) z$theta = z$theta + 0.05 * g
    z
  }, c("is not taken", "2 c_{n}"))
  climb("move m = sgd(theta, rate = 0.05, sign = true, gradient = zeroth_order(mu = 0.1, difference = forward, directions = coordinates, factors = all), factors = [y])", function(z)
  {
    c_n = 0.1 * z$n^-0.101
    z$theta = z$theta + 0.05 * sign((log_lik(z$theta + c_n, z$s) - log_lik(z$theta, z$s)) / c_n)
    z
  }, c("\\operatorname{sign}", "\\sum_{r = 1}^{d}"))
})

test_that("maximise(): the steps of newton and lbfgs in the text are the engine's, and when they stop", {
  skip_on_cran()
  # the exact second derivatives on a transformed scale, with each map
  for (map in c("sqrt", "shift", "diagonal"))
    climb(paste0("move m = newton(s, hessian = model, rate = 0.7, regularise = 0.01, hessian_map = ", map, ", factors = [y], transform = [log(s)])"), function(z)
    {
      z$s = exp(log(z$s) + 0.7 * d_log_s(z$theta, z$s) / (abs(h_log_s(z$theta, z$s)) + 0.01))
      z
    }, c("\\tilde{\\ell}\\left(z\\right) &= \\ell\\left(s\\right)", switch(map, sqrt = "\\left|\\Lambda\\right|", shift = "B_{n} + \\delta", diagonal = "\\operatorname{diag}")))
  # estimated ones: exact here, since the objective is quadratic in theta; their mean starts at 3, and the first steps are along the gradient
  for (gradient in c("", "gradient = spsa(c = 0.1, factors = all), "))
    climb(paste0("move m = newton(theta, ", gradient, "hessian = spsa(c = 0.2), rate = 0.9, hessian_initial = 3, hessian_memory = 4, warmup = 3, warmup_rate = 0.02, factors = [y])"), function(z)
    {
      if (z$n == 1) z$B = 3
      w = 1 / min(z$n + 1, 4)
      z$B = (1 - w) * z$B + w * h_theta(z$theta, z$s, 0)
      g = d_theta(z$theta, z$s, 0)
      z$theta = z$theta + (if (z$n <= 3) 0.02 * g else 0.9 * g / (abs(z$B) + 1e-4))
      z
    }, c("For the first 3 iterations", "\\min\\left\\{n + 1, M\\right\\}", if (nzchar(gradient)) "\\delta_{n}" else "D_{1}"), tolerance = 1e-5)
  # line searches: the pairs of lbfgs, and the rule for stopping
  run = climb(c("move m1 = lbfgs(theta, memory = 2)", "move m2 = newton(s, hessian = model, line_search = true, factors = [y], transform = [log(s)])", "termination = converged(gradient = 1e-6, max_iterations = 40)"),
              function(z)
  {
    f = function(t) log_post(t, z$s)
    g = d_theta(z$theta, z$s, 1)
    if (z$n == 1) z$pairs = list()
    if (!is.null(z$last))
    {
      pair = unname(c(z$last[1], z$last[2] - g))
      if (prod(pair) > 1e-10 * prod(abs(pair))) z$pairs = tail(c(z$pairs, list(pair)), 2)
    }
    p = if (length(z$pairs) == 0) sign(g) else
    {
      newest = z$pairs[[length(z$pairs)]]
      H = prod(newest) / newest[2]^2
      for (q in z$pairs) { rho = 1 / prod(q); H = (1 - rho * prod(q))^2 * H + rho * q[1]^2 }
      H * g
    }
    if (g * p <= 0) { z$pairs = list(); p = sign(g) }
    new = search_step(f, z$theta, g, p)
    z$last = unname(c(new - z$theta, g))
    z$theta = as.numeric(new)
    b = function(l) log_lik(z$theta, exp(l))
    g2 = d_log_s(z$theta, z$s)
    z$s = exp(search_step(b, log(z$s), g2, g2 / (abs(h_log_s(z$theta, z$s)) + 1e-4)))
    z$gradients = c(g, g2)
    z
  }, c("\\rho \\, s \\, s^{\\top}", "Stop if every move has", "has stalled"), tolerance = 1e-6)
  expect_lt(run$iterations, 40)
  expect_true(all(abs(run$state$gradients) < 1e-5))
  # what is reported (the moves use different factors, so the objective is the posterior)
  expect_equal(run$result$objective, log_post(run$state$theta, run$state$s), tolerance = 1e-6)
})

test_that("maximise(): a search by annealing, with its targets, and a local search after it", {
  skip_on_cran()
  search = c("move = metropolis(norm_rw(theta, 1), smc_adapt = gaussian(2.38))", "move = metropolis(norm_rw(s, 0.3), smc_adapt = gaussian(2.38))", "particles = 60")
  for (objective in c("likelihood", "posterior", "whole_posterior"))
    in_folder(c(climb_model, "algorithm m {", paste0("  ", search), paste0("  sequence = annealing(p, [0, 0.5, 1, 3], objective = ", objective, ")"), "}",
                "algorithm near {", "  move m = lbfgs(theta)", "  termination = converged()", "}"), function(file)
    {
      text = ilike::write_algorithm(maximise(file, algorithm = "m", refine = "near"), format = "markdown")
      described(text, "## The optimum", "## Local search", "$n = N$", "algorithm near {",
                switch(objective, likelihood = "f_{\\mathrm{model\\_prior}}\\left(X\\right) \\, f_{\\mathrm{y}}\\left(X\\right)^{\\lambda_{t}}", posterior = "^{\\max\\left\\{1, \\lambda_{t}\\right\\}}",
                       whole_posterior = "\\left(f_{\\mathrm{model\\_prior}}\\left(X\\right) \\, f_{\\mathrm{y}}\\left(X\\right)\\right)^{\\lambda_{t}}"))
      ilike::SMC(file, algorithm = "m", results_name = "r", seed = 2, smc_iterations_to_store = 9, progress = FALSE)
      o = ilike::load_smc_output("r")
      last = o[o$Target == max(o$Target), ]
      theta = last[last$ParameterName == "theta", ]
      s = last$Value[last$ParameterName == "s"]
      # the last weights: the target at 3 over that at 1
      l = mapply(log_lik, theta$Value, s)
      full = mapply(log_post, theta$Value, s)
      w = 2 * (if (objective == "likelihood") l else full)
      expect_equal(theta$LogWeight - theta$LogWeight[1], w - w[1], tolerance = 1e-6)
    })
})

test_that("maximise(): a search on level sets", {
  skip_on_cran()
  file = system.file("extdata", "lang_optimisation.ilike", package = "ilike")
  text = suppressMessages(ilike::write_algorithm(maximise(file, algorithm = "ce"), format = "markdown"))
  described(text, "1\\left\\{\\ell\\left(X\\right) \\ge b_{t}\\right\\}")
  for (objective in c("likelihood", "posterior"))
    in_folder(c(climb_model, "algorithm m {", "  move = metropolis(norm_rw(theta, 1))", "  move = metropolis(norm_rw(s, 0.3))", "  particles = 60", paste0("  sequence = level_set(gamma, objective = ", objective, ")"),
                "  target = cess(0.4)", "  termination = stable(1e-6, 2)", "}"), function(file)
    {
      described(ilike::write_algorithm(maximise(file), format = "markdown"), "b_{t}$ is the highest level", "at 2 targets in a row", if (objective == "posterior") "\\ell\\left(X\\right) &= \\log f_{\\mathrm{model\\_prior}}")
      ilike::SMC(file, results_name = "r", seed = 2, smc_iterations_to_store = 100, progress = FALSE)
      o = ilike::load_smc_output("r")
      l = if (objective == "likelihood") log_lik else log_post
      steps = lapply(unname(split(o, o$Target)), function(g) list(l = mapply(l, g$Value[g$ParameterName == "theta"], g$Value[g$ParameterName == "s"]), kept = is.finite(g$LogWeight[g$ParameterName == "s"])))
      reached = -Inf
      checked = 0
      for (step in steps[vapply(steps, function(g) !all(g$kept), logical(1))])
      {
        # the particles kept are those at or above a level, which rises
        expect_gt(min(step$l[step$kept]), max(step$l[!step$kept]) - 1e-9)
        expect_gte(min(step$l[step$kept]), reached - 1e-9)
        reached = min(step$l[step$kept])
        # the highest level at which 0.4 * 60 are left, with the particles at that value kept or dropped together
        level = sort(step$l, decreasing = TRUE)[24]
        expect_true(sum(step$kept) %in% c(sum(step$l > level + 1e-9), sum(step$l >= level - 1e-9)))
        checked = checked + 1
      }
      expect_gt(checked, 3)
    })
})

# --- MFDS() ----------------------------------------------------------------------------

members = function(name)
{
  o = ilike::load_enk_output(name)
  lapply(unname(split(o, o$Target)), function(g) matrix(g$Value[order(g$ParameterName, g$Dimension, g$Particle)], nrow = length(unique(g$Particle))))
}
root = function(S) { e = eigen(S, symmetric = TRUE); e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors)) }
# one iteration of the text after the first, with the adjustment update
mfds_step = function(X, h, y, V, m0, delta)
{
  N = nrow(X)
  z = c(y, m0)
  Xc = sweep(X, 2, colMeans(X))
  Y = sweep(h, 2, colMeans(h)) / sqrt(N - 1)
  K = cov(X, h) %*% solve(cov(h) + V)
  d = svd(t(Xc) / sqrt(N - 1))
  M = diag(ncol(X)) - t(d$v) %*% Y %*% solve(V + t(Y) %*% Y) %*% t(Y) %*% d$v
  G = d$u %*% diag(d$d, ncol(X)) %*% root(M) %*% diag(1 / d$d, ncol(X)) %*% t(d$u)
  sweep(Xc %*% t(G), 2, as.vector(colMeans(X) + K %*% (z - colMeans(h))), "+")
}
spread = function(X, delta) { m = colMeans(X); sweep(sweep(X, 2, m) / sqrt(1 - delta), 2, m, "+") }
block = function(A, B) rbind(cbind(A, matrix(0, nrow(A), ncol(B))), cbind(matrix(0, nrow(B), ncol(A)), B))

test_that("MFDS(): the iterations in the text, and when they stop, are the engine's", {
  skip_on_cran()
  # two parameters, one on the log scale, and a mean that is not linear; the noise known
  lines = c("data { y = [0.3, 1.4, 0.9] }", "model {", "  a ~ norm(0.5, 2)", "  b ~ lnorm(0.2, 0.6)", "  for (i in 1:3) y[i] ~ norm(a + i*b, 0.8)", "}")
  y = c(0.3, 1.4, 0.9)
  m0 = c(0.5, 0.2)
  C0 = diag(c(4, 0.36))
  g = function(X) sapply(1:3, function(i) X[, 1] + i * exp(X[, 2]))
  delta = 0.4
  in_folder(lines, function(file)
  {
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 9, delta_t = delta, tolerance = 0.05), format = "markdown"), "$X = \\left(a, \\log b\\right)$",
              "$0.5$", "$0.36$", "$0.64 \\, \\mathbf{I}$", "Tolerance for stopping: $\\epsilon = 0.05$", "`adjustment` (default)")
    ilike::MFDS(file, results_name = "r", number_of_ensemble_members = 9, delta_t = delta, tolerance = 0.05, seed = 3)
    X = lapply(members("r"), function(x) cbind(x[, 1], log(x[, 2])))
    V = block(0.64 * diag(3), C0) / delta
    distance = Inf
    for (t in 2:length(X))
    {
      P = spread(X[[t - 1]], delta)
      expect_equal(X[[t]], mfds_step(P, cbind(g(P), P), y, V, m0, delta), tolerance = 1e-6)
      L = t(chol(cov(X[[t - 1]])))
      Li = solve(L)
      distance[t] = max(sqrt(sum((Li %*% (colMeans(X[[t]]) - colMeans(X[[t - 1]])))^2)), 0.5 * sqrt(sum((Li %*% cov(X[[t]]) %*% t(Li) - diag(2))^2))) / (delta * sqrt(2))
    }
    # (it stops the first time that two distances in a row are below the tolerance)
    below = distance < 0.05
    expect_equal(which(below & c(FALSE, head(below, -1))), length(X))
  })
  # the noise estimated from the ensemble, for a simulator (without noise of its own, so that the simulated data are known)
  simulator = c("cpp {", "Data sim(RandomNumberGenerator &rng, const Parameters &p) { double a = p[\"a\"][0]; arma::colvec y(2); y(0) = a + 0.6*a*a; y(1) = sin(3.0*a); return Data(\"y\", y); }", "}",
                "data { y = [0.8, 0.3] }", "model {", "  a ~ norm(0.5, 1)", "  factor o = sbi(simulate = cpp::sim, data = y)", "}", "algorithm e { shifter = adjustment() }")
  in_folder(simulator, function(file)
  {
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 12, number_of_iterations = 3), format = "markdown"), "\\hat{R}", "simulate data $g_{j}$", "Iterations: $T = 3$")
    ilike::MFDS(file, results_name = "r", number_of_ensemble_members = 12, number_of_iterations = 3, seed = 3)
    X = members("r")
    expect_length(X, 3)
    for (t in 2:3)
    {
      P = spread(X[[t - 1]], 0.5)
      sim = cbind(P + 0.6 * P^2, sin(3 * P))
      R = cov(sim) - cov(sim, P) %*% cov(P, sim) / var(P)[1]
      expect_equal(X[[t]], mfds_step(P, cbind(sim, P), c(0.8, 0.3), block((1 / 0.5 - 1) * R, matrix(1 / 0.5)), 0.5, 0.5), tolerance = 1e-5)
    }
  })
  # the stochastic update, by its mean and variance over many members
  in_folder(c("data { y = 1.4 }", "model {", "  a ~ norm(0.5, 1)", "  y ~ norm(2*a, 0.8)", "}", "algorithm e { shifter = stochastic() }"), function(file)
  {
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 20000, number_of_iterations = 2), format = "markdown"), "\\epsilon_{j} \\sim \\mathcal{N}\\left(0, V\\right)")
    ilike::MFDS(file, results_name = "r", number_of_ensemble_members = 20000, number_of_iterations = 2, seed = 3)
    X = members("r")
    P = spread(X[[1]], 0.5)
    h = cbind(2 * P, P)
    V = diag(c(0.64, 1)) / 0.5
    K = cov(P, h) %*% solve(cov(h) + V)
    expect_equal(mean(X[[2]]), as.numeric(mean(P) + K %*% (c(1.4, 0.5) - colMeans(h))), tolerance = 0.03)
    expect_equal(var(as.vector(X[[2]])), as.numeric(var(P) - K %*% cov(h, P)), tolerance = 0.04)
  })
})

test_that("MFDS(): what stops the run stops the text, and what is not written out is listed", {
  in_folder(c("data { y = [0.3, 1.4] }", "model {", "  a ~ norm(0.5, 2)", "  for (i in 1:2) y[i] ~ norm(a, 0.8)", "}", "algorithm e { shifter = stochastic() }"), function(file)
  {
    expect_error(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 50)), "number_of_iterations is needed", fixed = TRUE)
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 50, number_of_iterations = 5, correct = TRUE), format = "markdown"), "## The correction")
    expect_length(list.files(), 0)
  })
  # data with a noise that is not known (it depends on a parameter), and a transformation of the file
  in_folder(c("data { y = [0.3, 1.4] }", "model {", "  a ~ norm(0.5, 2)", "  b ~ lnorm(0, 1)", "  for (i in 1:2) y[i] ~ norm(a, b)", "}"), function(file)
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 50, number_of_iterations = 5), format = "markdown"), "\\hat{R}", "`stochastic` (default)", "estimated from the ensemble (default)"))
  in_folder(c("cpp {", "Parameters f(const Parameters &p) { Parameters q; q[\"a\"] = exp(p[\"a\"][0]); return q; }", "}", "data { y = [0.3, 1.4] }", "model {", "  a ~ norm(0.5, 2)", "  for (i in 1:2) y[i] ~ norm(a, 0.8)", "}",
              "algorithm e { transform = cpp::f }"), function(file)
    described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 50), format = "markdown"), "by the function given as `transform`", "written on the model's own scale"))
})

# --- unbiased_MCMC() ---------------------------------------------------------------------

unbiased_lines = function(section)
  c("data { y = [1.3, 0.2, 0.9] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:3) y[i] ~ norm(mu, 1)", "}", "algorithm u {", paste0("  ", section), "}")

# the pairs of a run: X_0, X_1, ... and Y_0, Y_1, ..., with the meeting time
run_pairs = function(file, ..., capped = "refuse")
{
  r = suppressWarnings(ilike::unbiased_MCMC(file, results_name = "u", ...))
  o = suppressWarnings(ilike::load_unbiased_mcmc_output("u", nonzero = FALSE, capped = capped))
  chains = lapply(split(o, o$Pair), function(p) list(X = p$Value[p$Chain == "X"][order(p$Time[p$Chain == "X"])], Y = p$Value[p$Chain == "Y"][order(p$Time[p$Chain == "Y"])]))
  list(result = r, chains = unname(chains), output = o)
}

test_that("unbiased_MCMC(): the meeting times, the estimate and the reflection coupling in the text are the engine's", {
  skip_on_cran()
  in_folder(unbiased_lines("move m = metropolis(norm_rw(mu, 0.7))"), function(file)
  {
    k = 3; m = 11; L = 2
    described(ilike::write_algorithm(unbiased_MCMC(file, pairs = 40, burn_in = k, length = m, lag = L), format = "markdown"), "by `reflection` (default)", "$L = 2$", "$k = 3$", "$m = 11$",
              "independently from the prior", "\\left\\lfloor \\frac{t - k}{L} \\right\\rfloor")
    run = run_pairs(file, pairs = 40, burn_in = k, length = m, lag = L, seed = 5)
    H = numeric(40)
    equal = mirrored = 0
    for (p in 1:40)
    {
      X = run$chains[[p]]$X; Y = run$chains[[p]]$Y
      x = function(t) X[t + 1]; y = function(t) Y[t + 1]
      tau = min(which(x(L:(length(X) - 1)) == y(0:(length(X) - 1 - L)))) + L - 1
      expect_equal(run$result$MeetingTime[p], tau)
      expect_equal(length(X) - 1, max(tau, m))
      expect_equal(run$result$Cost[p], L + 2 * (tau - L) + max(0, m - tau))
      h = function(v) v^2
      H[p] = sum(h(x(k:m)))
      if (tau - 1 >= k + L)
        for (t in (k + L):(tau - 1))
          H[p] = H[p] + (floor((t - k) / L) - ceiling(max(L, t - m) / L) + 1) * (h(x(t)) - h(y(t - L)))
      H[p] = H[p] / (m - k + 1)
      # where both chains moved: the same value, or steps that are reflections of each other
      if (tau > L)
        for (t in L:(tau - 1))
        {
          a = x(t + 1) - x(t); b = y(t - L + 1) - y(t - L)
          if ((a != 0) && (b != 0))
          {
            if (x(t + 1) == y(t - L + 1)) equal = equal + 1 else { mirrored = mirrored + 1; expect_equal(b, -a, tolerance = 1e-8) }
          }
        }
    }
    expect_gt(equal, 5)
    expect_gt(mirrored, 5)
    estimate = ilike::unbiased_estimate(run$output, "mu", h = function(v) v^2)
    expect_equal(as.numeric(attr(estimate, "per_pair")), H, tolerance = 1e-8)
    expect_equal(estimate$Estimate, mean(H), tolerance = 1e-8)
  })
})

test_that("unbiased_MCMC(): how often the proposals agree, for the reflection and maximal couplings", {
  skip_on_cran()
  # proposals equal with probability 2 Phi(-|x - y| / (2 h)), whichever of the two. With the target flat over the
  # step, every proposal is accepted, so the chains meet at the first coupled step with that probability
  for (coupling in c("", ", coupling = maximal", ", coupling = maximal(eta = 0.5)"))
    in_folder(c("data { y = 0 }", "model {", "  mu ~ norm(0, 100000)", "  y ~ norm(mu, 100000)", "}", "algorithm u {", paste0("  move m = metropolis(norm_rw(mu, 1)", coupling, ")"), "}"), function(file)
    {
      described(ilike::write_algorithm(unbiased_MCMC(file, initial_values = list(list(mu = 0))), format = "markdown"), if (nzchar(coupling)) "by `maximal`:" else "by `reflection` (default)", if (grepl("eta", coupling)) "\\eta = 0.5")
      r = run_pairs(file, pairs = 2000, initial_values = list(list(mu = 0)), seed = 8, cap = 2, capped = "truncate")
      # x_1 is the lone step of X from 0, and y_0 = 0
      first = vapply(r$chains, function(p) p$X[2], 1)
      eta = if (grepl("eta", coupling)) 0.5 else 1
      # (with eta: the probability is the integral of min(eta q_x, q_y))
      agree = if (eta == 1) 2 * pnorm(-abs(first) / 2) else
        vapply(first, function(d) integrate(function(v) pmin(eta * dnorm(v, d), dnorm(v, 0)), -12, 12, subdivisions = 500L)$value, 1)
      met = !is.na(r$result$MeetingTime)
      expect_lt(abs(mean(met) - mean(agree)), 4 * sqrt(mean(agree * (1 - agree)) / 2000))
    })
})

test_that("unbiased_MCMC(): other moves, a budget and a first proposal from the other chain", {
  skip_on_cran()
  in_folder(unbiased_lines(c("move m1 = metropolis(norm_rw(mu, 0.5), coupling = gcrefl(switch = 2))", "move m2 = independent_mh(norm(mu, 1, 1))", "move m3 = metropolis_hastings(hmc(mu, step = 0.3, steps = 2))",
                             "move m4 = gibbs(mu)", "weights = [1, 1, 1, 1]", "estimator = unbiased(burn_in = 2, length = 6, lag = 1)")), function(file)
  {
    described(ilike::write_algorithm(unbiased_MCMC(file, workers = 5, budget = 60), format = "markdown"), "by `gcrefl`", "one draw for both (default)", "by `common` (default)", "by `maximal` (default)",
              "Budget of each worker: $B = 60$", "the same one for both chains", "$k = 2$")
    r = ilike::unbiased_MCMC(file, workers = 5, budget = 60, seed = 2)
    for (w in split(r, r$Worker))
    {
      total = cumsum(w$Cost)
      expect_equal(w$Kept, (seq_along(total) == 1) | (w$Met & (total <= 60)))
      # (the next pair would not fit, or did not)
      expect_true(!tail(w$Kept, 1) || (tail(total, 1) + 1 + 5 > 60))
    }
  })
  in_folder(unbiased_lines("move m = independent_mh(norm(mu, 1, 1))"), function(file)
  {
    described(ilike::write_algorithm(unbiased_MCMC(file, pairs = 300, tau_one = TRUE), format = "markdown"), "with $Y_{0}$ as the proposed value")
    run = run_pairs(file, pairs = 300, tau_one = TRUE, seed = 3)
    first = t(vapply(run$chains, function(p) c(p$X[1], p$X[2], p$Y[1]), numeric(3)))
    # X_1 is X_0 or Y_0, and is Y_0 with the probability of an independent proposal
    expect_true(all((first[, 2] == first[, 1]) | (first[, 2] == first[, 3])))
    log_w = function(v) dnorm(v, 0, 3, log = TRUE) + rowSums(sapply(c(1.3, 0.2, 0.9), function(y) dnorm(y, v, 1, log = TRUE))) - dnorm(v, 1, 1, log = TRUE)
    alpha = pmin(1, exp(log_w(first[, 3]) - log_w(first[, 1])))
    expect_lt(abs(mean(first[, 2] == first[, 3]) - mean(alpha)), 4 * sqrt(mean(alpha * (1 - alpha)) / 300) + 1e-12)
  })
  # the decisions coupled maximally: how often the chains meet at the first step that both make, given where they are
  for (accept in c("maximal", "common"))
    in_folder(unbiased_lines(paste0("move m = metropolis(norm_rw(mu, 1), coupling = maximal(", if (accept == "maximal") "accept = maximal" else "1", "))")), function(file)
    {
      described(ilike::write_algorithm(unbiased_MCMC(file), format = "markdown"), if (accept == "maximal") c("a + \\left(1 - a\\right) r_{x}", "\\frac{q\\left(x' \\mid y\\right)}{q\\left(x' \\mid x\\right)}") else "the same uniform number")
      run = run_pairs(file, pairs = 3000, seed = 4)
      moves = t(vapply(run$chains, function(p) c(p$X[2], p$Y[1], p$X[3], p$Y[2]), numeric(4)))
      x = rep(moves[, 1], 40)
      y = rep(moves[, 2], 40)
      log_target = function(v) dnorm(v, 0, 3, log = TRUE) + rowSums(sapply(c(1.3, 0.2, 0.9), function(d) dnorm(d, v, 1, log = TRUE)))
      set.seed(5)
      n = length(x)
      new_x = rnorm(n, x)
      same = runif(n) * dnorm(new_x, x) <= dnorm(new_x, y)
      new_y = new_x
      for (i in which(!same)) repeat { v = rnorm(1, y[i]); if (runif(1) * dnorm(v, y[i]) > dnorm(v, x[i])) { new_y[i] = v; break } }
      a = runif(n)
      r_x = pmin(1, dnorm(new_x, y) / dnorm(new_x, x))
      r_y = pmin(1, dnorm(new_y, x) / dnorm(new_y, y))
      a_x = if (accept == "maximal") ifelse(same, a * r_x, a + (1 - a) * r_x) else a
      a_y = if (accept == "maximal") ifelse(same, a * r_y, a + (1 - a) * r_y) else a
      ok_x = a_x <= exp(log_target(new_x) - log_target(x))
      ok_y = a_y <= exp(log_target(new_y) - log_target(y))
      expected = c(mean(same & ok_x & ok_y), mean(ok_x), mean(ok_y), mean(ok_x & ok_y))
      took_x = moves[, 3] != moves[, 1]
      took_y = moves[, 4] != moves[, 2]
      seen = c(mean(took_x & took_y & (moves[, 3] == moves[, 4])), mean(took_x), mean(took_y), mean(took_x & took_y))
      expect_lt(max(abs(seen - expected)), 4 * sqrt(0.25 / 3000))
    })
})

test_that("the LaTeX of the three compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(text)
  {
    file = tempfile(fileext = ".tex")
    on.exit(unlink(sub("tex$", "*", file)))
    writeLines(text, file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
  }
  extdata = function(f) system.file("extdata", f, package = "ilike")
  suppressMessages({
    compiles(ilike::write_algorithm(maximise(extdata("lang_optimisation.ilike"), algorithm = "anneal", refine = "exact"), standalone = TRUE))
    compiles(ilike::write_algorithm(maximise(extdata("lang_optimisation.ilike"), algorithm = "stein"), standalone = TRUE))
    compiles(ilike::write_algorithm(MFDS(extdata("lang_mfds.ilike")), standalone = TRUE))
    compiles(ilike::write_algorithm(unbiased_MCMC(extdata("lang_unbiased_mcmc.ilike"), algorithm = "unbiased_hmc"), standalone = TRUE))
  })
})

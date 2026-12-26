# write_algorithm(): adaptation in less usual places. The moves of a block, a control variate for each particle of SMC, the
# particles of an earlier run, and moves whose metric depends on the position. Worked out again from the text.

wam_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wam_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
wam_same = function(x, y) expect_gt(suppressWarnings(ks.test(x, y))$p.value, 1e-4)
wam_differ = function(x, y) expect_lt(suppressWarnings(ks.test(x, y))$p.value, 1e-3)

test_that("the moves of a block adapt on a path, and not in the draws, as the text says", {
  skip_on_cran()
  y = c(0.5, 0.2, -0.4); beta = 0.3; at = 1.8
  lg = function(u, b) sum(dnorm(u, 0, 0.5, log = TRUE)) + b * (u[1] * u[2] + u[2] * u[3])
  block = function(sav, move) wam_file(c("data { x = [0.5, 0.2, -0.4] }", "model {", "  beta ~ unif(0, 2)", paste0("  x ~ unnormalised(simulate = sweeps(3), normaliser = sav(", sav, ", exact = false)) {"), "    for (i in 1:3) x[i] ~ norm(0, 0.5)", "    for (k in 1:2) log += beta * x[k] * x[k + 1]",
    paste0("    move m = metropolis(", move, ")"), "  }", "}", "algorithm a {", "  move m = metropolis(norm_rw(beta, 0.5))", "  termination = iterations(1)", "}"))
  text = function(f) ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  estimates = function(f, n) { r = suppressMessages(ilike::compile(f)); vapply(seq_len(n), function(s) suppressMessages(ilike::evaluate_log(r, parameters = list(beta = beta), seed = s)), 1) }
  known = log(0.5) + lg(y, beta)
  step = function(u, b, R) { v = u + c(R %*% rnorm(3)); a = min(1, exp(lg(v, b) - lg(u, b))); list(u = if (runif(1) < a) v else u, a = a) }
  stratified = function(W) pmin(findInterval((seq_along(W) - 1 + runif(length(W))) / length(W), cumsum(W)) + 1, length(W))
  set.seed(31)

  # to the particles: the steps given are so small that the moves do nothing until they are adapted
  f = block("points = 12, at = 1.8, bridges = 2, bridge_sweeps = 4, resampling = ess(1)", "mvnorm_rw(x, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.0000001), smc_adapt = gaussian(2)")
  wam_written(text(f), c("The moves adapt only in the sweeps", "$C = S$ if there are none", "$s = 2^{2} / d$"))
  one = function(adapts)
  {
    U = matrix(rnorm(36, 0, 0.5), 12); E = 1; b = beta + (0:3) / 3 * (at - beta)
    for (k in 1:3)
    {
      lw = apply(U, 1, function(u) lg(u, b[k + 1]) - lg(u, b[k])); E = E * mean(exp(lw)); W = exp(lw) / sum(exp(lw))
      if (k == 3) return(known + log(E))
      S = cov.wt(U, W)$cov
      U = U[stratified(W), ]
      if (adapts) { R = t(chol(4 / 3 * S)); for (i in 1:12) for (l in 1:4) U[i, ] = step(U[i, ], b[k + 1], R)$u }
    }
  }
  engine = estimates(f, 2000)
  wam_same(engine, replicate(4000, one(TRUE)))
  wam_differ(engine, replicate(4000, one(FALSE)))

  # along the way of a single u: the scale starts again at every value, and draws do not adapt
  f = block("points = 1, at = 1.8, bridges = 1, bridge_sweeps = 12", "norm_rw(x, 0.05), adapt = scale(C = 1.5, kappa = 0.6)")
  t = text(f)
  wam_written(t, c("The moves adapt only in the sweeps", "Each value $u$ adapts for itself", "at the next $\\varrho$ it starts again"))
  target = as.numeric(sub("^.*the target acceptance rate: \\$([0-9.]+)\\$.*$", "\\1", gsub("\n", " ", t)))
  expect_true(is.finite(target))
  single = function(adapts)
  {
    u = rnorm(3, 0, 0.5); b = (beta + at) / 2; s = 1; v = u
    for (n in 1:12) { new = step(v, b, sqrt(s) * 0.05 * diag(3)); v = new$u; if (adapts) s = s * exp(1.5 * (n + 1)^-0.6 * (new$a - target)) }
    known + lg(u, b) - lg(u, beta) + lg(v, at) - lg(v, b)
  }
  engine = estimates(f, 5000)
  wam_same(engine, replicate(10000, single(TRUE)))
  wam_differ(engine, replicate(10000, single(FALSE)))
})

test_that("a control variate is found by each particle of SMC for itself", {
  skip_on_cran()
  y = c(-6, -1, 2, 7)
  f = function(adapt, n = 9) wam_file(c("data { y = [-6, -1, 2, 7] }", "model {", "  mu ~ norm(0, 2)", "  for (i in 1:4) y[i] ~ norm(mu, 1)", "}", "algorithm smc {", paste0("  move m = unadjusted(langevin(mu, 1, 0.3, subsample = 1)", adapt, ")"), paste0("  termination = iterations(", n, ")"), "  sequence = annealing(power, [0, 0.1, 1])", "}"))
  text = ilike::write_algorithm(ilike::SMC(f(", adapt = control_variate(until = iterations(4))"), number_of_particles = 3000), format = "markdown")
  wam_written(text, c("after uses 3 to 4 of the move", "Each particle adapts for itself", "multiplied by the power that $L$ has"))
  moved = function(file)
  {
    name = basename(tempfile("wam")); on.exit(unlink(name, recursive = TRUE))
    suppressMessages(ilike::SMC(ilike::compile(file), results_name = name, number_of_particles = 3000, seed = 2))
    o = ilike::load_smc_output(name)
    o$Value[o$Target == max(o$Target)]
  }
  set.seed(5)
  own = function(centred)
  {
    x = rnorm(3000, 0, 2); w = exp(0.1 * vapply(x, function(m) sum(dnorm(y, m, 1, log = TRUE)), 1))
    x = sample(x, 3000, TRUE, w); kept = 0
    for (n in 1:9)
    {
      j = sample(4, 3000, TRUE)
      # (the gradient of a term is y_j - mu, so the centred estimate has no noise)
      g = if (centred && (n > 4)) sum(y) - 4 * x else 4 * (y[j] - x)
      x = x + 0.15 * (0.1 * g - x / 4) + sqrt(0.3) * rnorm(3000)
    }
    x
  }
  engine = moved(f(", adapt = control_variate(until = iterations(4))"))
  wam_same(engine, own(TRUE))
  # (with it the points vary less)
  expect_lt(var(own(TRUE)), 0.97 * var(own(FALSE)))
  wam_same(moved(f("")), own(FALSE))
})

test_that("adaptation to the particles of an earlier run is written", {
  f = wam_file(c("model {", "  mu ~ norm(0, 2)", "  factor l += -mu^2", "}", "algorithm smc {", "  move m = metropolis(mvnorm_rw(mu, 1, 1), smc_adapt = gaussian(2))", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.2, 0.6, 1])", "}"))
  r = suppressMessages(ilike::compile(f))
  r$record_adaptation = TRUE
  first = suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 50, seed = 1))
  recorded = length(attr(first, "adaptation_schedule"))
  r$record_adaptation = NULL
  r$adaptation_source = attr(first, "adaptation_record")
  r$adaptation_map = rep(1L, recorded)
  wam_written(ilike::write_algorithm(ilike::SMC_with_MCMC(r, number_of_particles = 50), format = "markdown"), c("adapted to the particles of an earlier run", paste0("equal to $", paste(rep(1, recorded), collapse = ", "), "$")))
  # (more targets than there are populations for: the run stops)
  r$adaptation_map = 1L
  if (recorded > 1)
    expect_error(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 50, seed = 1)), "more steps")
})

test_that("moves whose metric depends on the position: what adapts, what changes nothing, and what stops", {
  model = c("model {", "  v ~ norm(0, 1)", "  for (j in 1:2) x[j] ~ norm(0, exp(v / 2))", "}")
  start = list(list(v = 0, x = c(0.1, 0.2)))
  metric = function(phi = "[0.1, -0.5]", features = "[1, v]") paste0("metric = hierarchical(upper = [v], lower = [x], features = ", features, ", phi = ", phi, ")")
  file = function(move, smc = FALSE) wam_file(c(model, if (smc) "algorithm smc {" else "algorithm mcmc {", if (startsWith(move, "nuts")) paste0("  move m = ", move) else paste0("  move m = metropolis_hastings(", move, ")"), paste0("  termination = iterations(", if (smc) 3 else 80, ")"), if (smc) "  sequence = annealing(power, [0, 0.5, 1])", "}"))
  run = function(f, smc = FALSE)
  {
    name = basename(tempfile("wam")); on.exit(unlink(name, recursive = TRUE))
    r = suppressMessages(ilike::compile(f))
    suppressMessages(if (smc) ilike::SMC(r, results_name = name, number_of_particles = 40, seed = 1) else ilike::MCMC(r, results_name = name, seed = 1, initial_values = start))
    (if (smc) ilike::load_smc_output(name) else ilike::load_mcmc_output(name))$Value
  }
  text = function(f, smc = FALSE) if (smc) ilike::write_algorithm(ilike::SMC(f, number_of_particles = 40), format = "markdown") else ilike::write_algorithm(ilike::MCMC(f, initial_values = start), format = "markdown")
  step = paste0("langevin([v, x], 1, 0.3, ", metric(), ")")
  # a matrix that this proposal does not use: there is none to adapt, and the run stops
  f = file(paste0(step, ", adapt = precondition(until = iterations(20))"))
  expect_error(text(f), "the run would stop")
  expect_error(run(f), "metric is local")
  f = file(paste0(step, ", smc_adapt = gaussian()"), TRUE)
  expect_error(text(f, TRUE), "the run would stop")
  expect_error(run(f, TRUE), "metric is local.*gaussian\\(c\\) sets its scale")
  # (its scale can be set)
  f = file(paste0(step, ", smc_adapt = gaussian(1.5)"), TRUE)
  wam_written(text(f, TRUE), "$s = 1.5^{2} / d$")
  expect_equal(run(f, TRUE), run(file(sub("1, 0.3,", "1, 0.75,", step, fixed = TRUE), TRUE), TRUE), tolerance = 1e-12)
  # the step size, with the energy of this metric, and the search for the first step too: a constant metric gives the chain
  # of the same fixed matrix
  for (search in c("", ", find_step = false"))
  {
    adapt = paste0(", adapt = dual_averaging(until = iterations(40)", search, ")")
    for (kind in c("hmc([v, x], step = 0.2, steps = 3, ", "nuts([v, x], step = 0.2, "))
    {
      move = function(m) if (startsWith(kind, "nuts")) paste0(kind, m, adapt, ")") else paste0(kind, m, ")", adapt)
      f = file(move(metric("[1.3862943611198906]", "[1]")))
      wam_written(text(f), c("Adaptation, by `dual_averaging`", "$\\bar{\\varepsilon}_{n}$"))
      expect_equal(run(f), run(file(move("mass = [[1, 0, 0], [0, 0.25, 0], [0, 0, 0.25]]"))), tolerance = 1e-6)
    }
  }
  wam_written(text(file(paste0("hmc([v, x], step = 0.2, steps = 3, ", metric(), "), smc_adapt = pretune()"), TRUE), TRUE), c("by `pretune`", "M\\left(x_{0}\\right)"))
  # no matrix to adapt: the run stops, and so does the description
  for (adapt in c("am()", "dual_averaging(until = iterations(20), mass = diagonal)"))
  {
    f = file(paste0("hmc([v, x], step = 0.2, steps = 3, ", metric(), "), adapt = ", adapt))
    expect_error(text(f), "the run would stop")
    expect_error(suppressWarnings(run(f)), "local metric|metric is local")
  }
})

test_that("the first step of hug with the Hessian metric is found with that metric", {
  # the metric makes the move the same on every scale: with the target and the start multiplied by c, the steps found and
  # adapted are the same and the chain is multiplied by c. (A search without the metric finds steps that depend on c.)
  chain = function(k)
  {
    name = basename(tempfile("wam")); on.exit(unlink(name, recursive = TRUE))
    f = wam_file(c("model {", paste0("  for (j in 1:2) t[j] ~ norm(0, ", 2 * k, ")"), paste0("  for (j in 1:2) factor l += -0.4 * (t[j] / ", k, " - 0.3)^4 - 0.2 * (t[1] / ", k, " - t[2] / ", k, ")^2"), "}",
                   "algorithm mcmc {", "  move m = metropolis_hastings(hug(t, step = 0.05, steps = 3, metric = hessian), adapt = dual_averaging(until = iterations(40)))", "  termination = iterations(60)", "}"))
    suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(t = k * c(0.3, -0.2)))))
    trace = ilike::load_mcmc_adaptation(name)$trace
    list(x = ilike::load_mcmc_output(name)$Value / k, step = trace$Value[grepl("step", trace$Parameter)])
  }
  a = chain(1)
  b = chain(16)
  # (only the start: hug accepts very long steps on a target like this one, and rounding then makes the chains part)
  expect_equal(a$step[1:3], b$step[1:3], tolerance = 1e-6)
})

test_that("hug's step stops growing where its trajectories turn back, as the text says", {
  skip_on_cran()
  # on a normal target in the metric of hug every proposal is accepted, whatever the step: only the turning limits it
  run = function(steps, metric = "")
  {
    f = wam_file(c("model {", "  for (j in 1:10) t[j] ~ norm(0, 1)", "}", "algorithm mcmc {", paste0("  move m = metropolis_hastings(hug(t, step = 0.3, steps = ", steps, metric, "), adapt = scale(target = 0.7, until = iterations(3000)))"), "  move h = metropolis_hastings(hop(t, lambda = 1.5, kappa = 0.5))", "  termination = iterations(5000)", "}"))
    wam_written(ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(t = rep(0.3, 10)))), format = "markdown"), c("went too far round the contour of the target between its bounces", "\\frac{1}{B - 1}", "&< 0"))
    name = basename(tempfile("wam")); on.exit(unlink(name, recursive = TRUE))
    suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(t = rep(0.3, 10)))))
    trace = ilike::load_mcmc_adaptation(name)$trace
    o = ilike::load_mcmc_output(name)
    v = trace$Value[grepl("t.*(scale|step)", trace$Parameter)]
    list(step = tail(v, 1), x = matrix(o$Value[order(o$Dimension, o$Iteration)], 5000)[3001:5000, ])
  }
  # the text's trajectory: how often it does not go too far, at step d
  set.seed(4)
  stays = function(d, B, D = 10, n = 4000) mean(replicate(n, {
    x = rnorm(D); v = rnorm(D); total = 0; before = NULL
    for (l in 1:B) { x = x + d / 2 * v; g = x / sqrt(sum(x^2)); if (l > 1) total = total + sum(before * g); before = g; v = v - 2 * sum(v * g) * g; x = x + d / 2 * v }
    total >= 0 }))
  for (metric in c("", ", metric = hessian"))
  {
    r = run(4, metric)
    # (the trace has the square of the step)
    # The step where the adaptation stops varies from run to run: over 12 seeds this difference had mean -0.006 and
    # standard deviation 0.043 (0.065 with the Hessian metric), so 0.06 held only for the one chain of seed 1, and a
    # platform whose rounding gives another chain failed (0.062 on Windows). 0.2 is three standard deviations; a step
    # that the turning did not limit would grow until the trajectories nearly always turn back, far outside it.
    expect_lt(abs(stays(sqrt(r$step), 4) - 0.7), 0.2)
    # and the chain moves: with four bounces of a very long step it came back to where it was
    expect_lt(abs(acf(r$x[, 1], 2, plot = FALSE)$acf[2]), 0.6)
    expect_equal(sd(r$x), 1, tolerance = 0.06)
  }
  # in few dimensions much of the velocity is across the contour, and any bounce turns it: the step does not shrink for that
  for (D in 1:3)
  {
    f = wam_file(c("model {", paste0("  for (j in 1:", D, ") t[j] ~ norm(0, 1)"), "}", "algorithm mcmc {", "  move m = metropolis_hastings(hug(t, step = 0.3, steps = 4), adapt = scale(target = 0.7))", "  move h = metropolis_hastings(hop(t, lambda = 1.5, kappa = 0.5))", "  termination = iterations(4000)", "}"))
    name = basename(tempfile("wam"))
    suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = 2, initial_values = list(list(t = rep(0.3, D)))))
    trace = ilike::load_mcmc_adaptation(name)$trace
    unlink(name, recursive = TRUE)
    step = sqrt(tail(trace$Value[grepl("t.*scale", trace$Parameter)], 1))
    expect_lt(abs(stays(step, 4, D) - 0.7), 0.1)
  }
})

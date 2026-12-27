# write_algorithm() for IS() and SMC(). Most of these tests recompute a run: the
# stored output has every particle, its weight and its parent, so each weight and
# estimate is worked out again from the formulas in the text and compared.

a_model = c("data { y = 1.3 }", "model {", "  a ~ norm(0, 1.2)", "  b ~ norm(0.5*a^2, 0.8)", "  y ~ norm(a + b, 0.6)", "}")
# (a proposal for both, in the models that use it)
a_model = c("cpp {", "Parameters draw_q(RandomNumberGenerator &rng) {", "  Parameters out;", "  out[\"a\"] = 0.5 + sqrt(2.0)*rnorm(rng);", "  out[\"b\"] = 0.2 + sqrt(1.8)*rnorm(rng);",
            "  return out;", "}", "double log_q(const Parameters &p) {", "  double a = p[\"a\"][0], b = p[\"b\"][0];", "  return dnorm(a, 0.5, sqrt(2.0)) + dnorm(b, 0.2, sqrt(1.8));", "}", "}", a_model)
log_prior = function(x) dnorm(x[, 1], 0, 1.2, log = TRUE) + dnorm(x[, 2], 0.5 * x[, 1]^2, 0.8, log = TRUE)
log_likelihood = function(x) dnorm(1.3, x[, 1] + x[, 2], 0.6, log = TRUE)
log_mean = function(l) max(l) + log(sum(exp(l - max(l))))
normal_density = function(y, mean, V)
{
  z = sweep(y, 2, mean) %*% t(solve(t(chol(V))))
  -0.5 * rowSums(z^2) - log(2 * pi) - 0.5 * log(det(V))
}

in_folder = function(section, body, model = a_model)
{
  file = tempfile(fileext = ".ilike")
  writeLines(c(model, "algorithm s {", paste0("  ", section), "}"), file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
# the text (all of it described), and the run's generations: points x, weights W, parents, log evidence Z, target
run_smc = function(section, weighting = NULL, particles = 40, seed = 3)
  in_folder(section, function(file)
  {
    text = ilike::write_algorithm(SMC(file, weighting = weighting, number_of_particles = particles), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    value = ilike::SMC(file, weighting = weighting, number_of_particles = particles, seed = seed, results_name = "r", smc_iterations_to_store = 50, progress = FALSE)
    o = ilike::load_smc_output("r")
    o = o[order(o$Target, o$Particle), ]
    generations = lapply(split(o, o$Target), function(g)
    {
      first = g[g$ParameterName == "a", ]
      list(x = cbind(first$Value, g$Value[g$ParameterName == "b"]), W = exp(first$LogWeight), parent = first$AncestorIndex, Z = first$NormalisingConstant[1],
           target = as.numeric(sub(".*=([^;]*);.*", "\\1", as.character(first$TargetParameters[1]))))
    })
    list(text = as.character(text), generations = unname(generations), value = value)
  })
ess = function(W) sum(W)^2 / sum(W^2)

# SMC with MCMC moves, recomputed: log_target(x, l) is log gamma_t, first is the
# log density of the first particles
expect_moves_sampler = function(run, log_target, log_first, resample_below, at_start)
{
  P = nrow(run$generations[[1]]$x)
  W = rep(1 / P, P)
  Z = 0
  before = NULL
  for (g in run$generations)
  {
    w = log_target(g$x, g$target) - (if (is.null(before)) log_first(g$x) else log_target(g$x, before))
    Z = Z + log(sum(W * exp(w)))
    W = W * exp(w) / sum(W * exp(w))
    expect_equal(g$W, W, tolerance = 1e-6)
    expect_equal(g$Z, Z, tolerance = 1e-6)
    before = g$target
    if (ess(W) < resample_below)
      W = rep(1 / P, P)
  }
  expect_equal(as.numeric(run$value), Z, tolerance = 1e-6)
}

test_that("SMC with MCMC moves: the targets, weights, resampling and evidence in the text are the engine's", {
  skip_on_cran()
  move = "move m = metropolis(mvnorm_rw([a, b], diag(2)), smc_adapt = gaussian(2))"
  # a fixed schedule, from the prior
  run = run_smc(c("sequence = annealing(p, [0, 0.1, 0.4, 1])", move, "resampling = ess(0.5)", "termination = iterations(2)"))
  expect_equal(vapply(run$generations, function(g) g$target, 1), c(0.1, 0.4, 1))
  expect_match(run$text, "\\left(X\\right) \\, f_{\\mathrm{y}}\\left(X\\right)^{\\lambda_{t}}", fixed = TRUE)
  expect_match(run$text, "in order: $0.1, 0.4, 1$. The first value of the schedule, $0$", fixed = TRUE)
  expect_match(run$text, "is less than $0.5 \\, P$", fixed = TRUE)
  expect_match(run$text, "$s = 2^{2} / d$", fixed = TRUE)
  expect_match(run$text, "Iterations of the moves at each target: $N = 2$", fixed = TRUE)
  expect_moves_sampler(run, function(x, l) log_prior(x) + l * log_likelihood(x), log_prior, 20)

  # an adaptive schedule: at every target but the last the criterion is at its bound; resampling by default
  P = 40
  for (ruled in c(TRUE, FALSE))
  {
    run = run_smc(c("sequence = annealing(p, [0, 1])", move, "target = cess(0.8)", if (ruled) "resampling = ess(0.6)"))
    below = if (ruled) 0.6 * P else P
    expect_moves_sampler(run, function(x, l) log_prior(x) + l * log_likelihood(x), log_prior, below)
    W = rep(1 / P, P)
    before = 0
    expect_gt(length(run$generations), 2)
    for (g in run$generations)
    {
      w = exp((g$target - before) * log_likelihood(g$x))
      value = P * sum(W * w)^2 / sum(W * w^2)
      if (g$target < 1) expect_equal(value, 0.8 * P, tolerance = 1e-6) else expect_gte(value, 0.8 * P)
      W = g$W
      if (ess(W) < below) W = rep(1 / P, P)
      before = g$target
    }
  }

  # from a proposal: every factor annealed, q leaving; and only the factors listed
  q = function(x) normal_density(x, c(0.5, 0.2), diag(c(2, 1.8)))
  proposal = "proposal = density(simulate = cpp::draw_q, log = cpp::log_q)"
  run = run_smc(c("sequence = annealing(p, [0, 0.3, 1])", proposal, move))
  expect_match(run$text, "q\\left(X\\right)^{1 - \\lambda_{t}} \\, \\left(f_", fixed = TRUE)
  expect_moves_sampler(run, function(x, l) (1 - l) * q(x) + l * (log_prior(x) + log_likelihood(x)), q, P)
  run = run_smc(c("sequence = annealing(p, [0, 0.3, 1], factors = [y])", proposal, move))
  expect_false(grepl("1 - \\lambda", run$text, fixed = TRUE))
  expect_moves_sampler(run, function(x, l) log_prior(x) + l * log_likelihood(x), q, P)
})

test_that("SMC over a parameter's values: the targets in the text are the engine's", {
  skip_on_cran()
  run = in_folder(c("sequence = parameter(s, [3, 2, 0.6], factors = [y])", "move m = metropolis(norm_rw(a, 0.5))"), model = c("data { y = 1.3 }", "model {", "  a ~ norm(0, 1.2)", "  y ~ norm(a, s)", "}"),
                  body = function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 30), format = "markdown")
    # (naming the factors makes SMC() try the model with IS() first: it is still SMC() that is described)
    expect_match(text, "\\quad \\text{with } s = s_{t}", fixed = TRUE)
    expect_match(text, "which the factor $f_{\\mathrm{y}}$ reads.", fixed = TRUE)
    expect_length(attr(text, "not_described"), 0)
    value = ilike::SMC(file, number_of_particles = 30, seed = 3, results_name = "r", smc_iterations_to_store = 50, progress = FALSE)
    o = ilike::load_smc_output("r")
    list(value = value, a = lapply(split(o, o$Target), function(g) g$Value[(g$ParameterName == "a")][order(g$Particle[g$ParameterName == "a"])]))
  })
  # (the first value, 3, is not a target; all are resampled)
  L = function(a, s) dnorm(1.3, a, s)
  expect_length(run$a, 2)
  expect_equal(as.numeric(run$value), log(mean(L(run$a[[1]], 2))) + log(mean(L(run$a[[2]], 0.6) / L(run$a[[2]], 2))), tolerance = 1e-6)
})

# a sampler with a kernel, recomputed. log_kernel(to, from, l, g): log K(to | from) at target l, one row of
# to at a time against all of from; g: the generation K is adapted to
expect_kernel_sampler = function(run, log_kernel, marginal, resample_below, smooth = function(v, resampled) v)
{
  log_target = function(x, l) log_prior(x) + l * log_likelihood(x)
  P = nrow(run$generations[[1]]$x)
  before = 0
  W = rep(1 / P, P)
  log_Z = 0
  last = NULL
  for (g in run$generations)
  {
    if (!is.null(last))
    {
      resampled = ess(last$W) < resample_below
      V = if (resampled) rep(1 / P, P) else last$W
      parent = g$parent
      if (!resampled)
        expect_equal(parent, seq_len(P))
      forward = function(i) log_kernel(g$x[i, , drop = FALSE], last$x, before, last)
      c = vapply(seq_len(P), function(i)
      {
        from = last$x[parent[i], , drop = FALSE]
        to = g$x[i, , drop = FALSE]
        if (marginal)
          return(log(V[i]) + log_target(to, before) - log_mean(log(last$W) + forward(i)))
        log(V[i]) + log_target(to, before) - log_target(from, before) + log_kernel(from, to, before, last) - log_kernel(to, from, before, last)
      }, numeric(1))
      log_Z = (if (marginal) 0 else log_Z) + log_mean(c)
      W = exp(c - log_mean(c))
    }
    w = (g$target - before) * log_likelihood(g$x)
    v = W * exp(w)
    v = smooth(v, ess(v) < resample_below)
    log_Z = log_Z + log(sum(v))
    W = v / sum(v)
    expect_equal(g$W, W, tolerance = 1e-6)
    expect_equal(g$Z, log_Z, tolerance = 1e-6)
    before = g$target
    last = g
  }
  expect_equal(as.numeric(run$value), log_Z, tolerance = 1e-6)
}

test_that("SMC with a kernel: both weightings, and the adaptation to the particles, in the text are the engine's", {
  skip_on_cran()
  C = matrix(c(0.3, 0.1, 0.1, 0.4), 2)
  walk = function(to, from, l, g) normal_density(from, as.vector(to), C)
  schedule = "sequence = annealing(p, [0, 0.2, 0.5, 1])"
  walk_kernel = "kernel = mvnorm_rw([a, b], [[0.3, 0.1], [0.1, 0.4]])"
  run = run_smc(c(schedule, walk_kernel, "resampling = ess(0.7)"), "marginal")
  expect_match(run$text, "\\sum_{k} W_{k} \\, K\\left(X'_{i} \\mid X_{k}\\right)", fixed = TRUE)
  expect_kernel_sampler(run, walk, TRUE, 0.7 * 40)
  run = run_smc(c(schedule, walk_kernel, "resampling = ess(0.7)"), "backward")
  expect_match(run$text, "The kernel is symmetric, so its densities cancel.", fixed = TRUE)
  expect_kernel_sampler(run, walk, FALSE, 0.7 * 40)

  # Pareto smoothing, at every target and only where the particles are not resampled (test-write-algorithm-options.R has its formulas)
  smooth = function(v) exp(as.vector(ilike:::do_pareto_smooth_log_weights(log(v))))
  for (weighting in c("marginal", "backward"))
  {
    run = run_smc(c(schedule, walk_kernel, "resampling = ess(0.7)", "smoothing = pareto"), weighting)
    expect_match(run$text, "Smooth $v_{1}, \\ldots, v_{P}$ by the Pareto smoothing below. Then", fixed = TRUE)
    expect_kernel_sampler(run, walk, weighting == "marginal", 0.7 * 40, function(v, resampled) smooth(v))
    run = run_smc(c(schedule, walk_kernel, "resampling = ess(0.5)", "smoothing = pareto(when = not_resampling)"), weighting)
    expect_kernel_sampler(run, walk, weighting == "marginal", 0.5 * 40, function(v, resampled) if (resampled) v else smooth(v))
  }

  # langevin: the gradient of the current target, and densities that do not cancel
  gradient = function(x, l)
  {
    r = (x[, 2] - 0.5 * x[, 1]^2) / 0.64
    e = l * (1.3 - x[, 1] - x[, 2]) / 0.36
    cbind(-x[, 1] / 1.44 + r * x[, 1] + e, -r + e)
  }
  langevin = function(to, from, l, g)
  {
    mean = from + 0.15 * gradient(from, l) %*% C
    vapply(seq_len(nrow(from)), function(j) normal_density(to, mean[j, ], 0.3 * C), numeric(1))
  }
  langevin_kernel = "kernel = langevin([a, b], [[0.3, 0.1], [0.1, 0.4]], 0.3)"
  run = run_smc(c(schedule, langevin_kernel), "backward")
  expect_match(run$text, "\\nabla \\log \\gamma_{t}\\left(u\\right)", fixed = TRUE)
  expect_kernel_sampler(run, langevin, FALSE, 40)
  expect_kernel_sampler(run_smc(c(schedule, langevin_kernel), "marginal"), langevin, TRUE, 40)

  # gaussian(c): C the weighted covariance, the scale c^2/d
  adapted = function(to, from, l, g)
  {
    centred = sweep(g$x, 2, colSums(g$W * g$x))
    S = crossprod(centred * sqrt(g$W)) / (1 - sum(g$W^2))
    normal_density(from, as.vector(to), 1.5^2 / 2 * S)
  }
  run = run_smc(c(schedule, "kernel = mvnorm_rw([a, b], diag(2), smc_adapt = gaussian(1.5))"), "marginal")
  expect_match(run$text, "$s = 1.5^{2} / d$", fixed = TRUE)
  expect_kernel_sampler(run, adapted, TRUE, 40)
  # on one variable: its covariance given the other
  one = function(to, from, l, g)
  {
    centred = sweep(g$x, 2, colSums(g$W * g$x))
    S = crossprod(centred * sqrt(g$W)) / (1 - sum(g$W^2))
    dnorm(from[, 1], to[1, 1], sqrt(1.5^2 * (S[1, 1] - S[1, 2]^2 / S[2, 2])), log = TRUE)
  }
  run = run_smc(c("sequence = annealing(p, [0, 0.5])", "kernel = norm_rw(a, 1, smc_adapt = gaussian(1.5))"), "backward")
  expect_length(run$generations, 1)
})

test_that("a target that stays the same: the estimates' average, as the text says", {
  skip_on_cran()
  in_folder(c("sequence = annealing(p, [1, 1, 1, 1])", "kernel = mvnorm_rw([a, b], diag(2))"), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 50), format = "markdown")
    expect_match(text, "$\\log$ of the average of $\\hat{Z}_{1}, \\hat{Z}_{2}, \\ldots$", fixed = TRUE)
    value = ilike::SMC(file, number_of_particles = 50, seed = 1, progress = FALSE)
    expect_equal(as.numeric(value), log(mean(exp(attr(value, "iterations")))), tolerance = 1e-10)
  })
})

test_that("importance sampling: the weights and the estimate in the text are the engine's", {
  skip_on_cran()
  check = function(section, log_weight, expected)
    in_folder(section, function(file)
    {
      text = ilike::write_algorithm(IS(file, number_of_importance_points = 50), format = "markdown")
      expect_length(attr(text, "not_described"), 0)
      expect_match(text, expected, fixed = TRUE)
      value = ilike::IS(file, number_of_importance_points = 50, seed = 2, results_name = "r", progress = FALSE)
      o = ilike::load_smc_output("r")
      x = cbind(o$Value[o$ParameterName == "a"], o$Value[o$ParameterName == "b"])
      w = log_weight(x)
      expect_equal(o$LogWeight[o$ParameterName == "a"], w - log_mean(w), tolerance = 1e-6)
      expect_equal(as.numeric(value), log_mean(w) - log(50), tolerance = 1e-6)
    })
  check("proposal = density(simulate = cpp::draw_q, log = cpp::log_q)",
        function(x) log_prior(x) + log_likelihood(x) - normal_density(x, c(0.5, 0.2), diag(c(2, 1.8))),
        "w_{i} &= \\frac{\\gamma\\left(X_{i}\\right)}{q\\left(X_{i}\\right)}")
  check(character(0), log_likelihood, "{p\\left(X_{i}\\right)} = f_{\\mathrm{y}}\\left(X_{i}\\right)")
})

test_that("importance sampling from a mixture: the weights in the text are the engine's", {
  skip_on_cran()
  model = c("data { y = 1.3 }", "model {", "  a ~ norm(0, 2)", "  y ~ norm(a, 0.6)", "}")
  q = function(x) cbind(dnorm(x, -1, 0.8), dnorm(x, 1.5, 1.1))
  check = function(options, denominator, expected)
    in_folder(paste0("proposal = mixture([norm(a, -1, 0.8), norm(a, 1.5, 1.1)], weights = [1, 3]", options, ")"), model = model, body = function(file)
    {
      text = ilike::write_algorithm(IS(file, number_of_importance_points = 51), format = "markdown")
      expect_length(attr(text, "not_described"), 0)
      expect_match(text, expected, fixed = TRUE)
      value = ilike::IS(file, number_of_importance_points = 51, seed = 2, results_name = "r", progress = FALSE)
      o = ilike::load_smc_output("r")
      x = o$Value[o$ParameterName == "a"]
      label = o$Value[o$ParameterName == "component"]
      w = dnorm(x, 0, 2) * dnorm(1.3, x, 0.6) / denominator(q(x), label)
      expect_equal(exp(o$LogWeight[o$ParameterName == "a"]), w / sum(w), tolerance = 1e-6)
      expect_equal(as.numeric(value), log(mean(w)), tolerance = 1e-6)
    })
  check("", function(q, label) as.vector(q %*% tabulate(label, 2) / 51), "the proportion of the points that were drawn from component $k$")
  check(", allocation = multinomial", function(q, label) as.vector(q %*% c(0.25, 0.75)), "with $c_{k} = \\omega_{k}$")
  check(", heuristic = none", function(q, label) q[cbind(seq_along(label), label)], "$e_{l}\\left(X\\right) = q_{l}\\left(X\\right)$")
  in_folder("proposal = mixture([norm(a, -1, 0.8), norm(a, 1.5, 1.1)], heuristic = maximum)", model = model, body = function(file)
    expect_length(attr(ilike::write_algorithm(IS(file, number_of_importance_points = 51)), "not_described"), 0))
})

test_that("a run whose steps are not written out says so, and lists why", {
  skip_on_cran()
  move = "move m = metropolis(norm_rw([a, b], 0.5))"
  in_folder(c("sequence = nested_sampling(b)", "target = cess(0.5)", "termination = remaining(1e-3)", "smoothing = pareto", move), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 100), format = "markdown")
    expect_true("the steps of the algorithm" %in% attr(text, "not_described"))
    expect_match(text, "The steps are not written out here, because the run has Pareto smoothing of the weights, in nested sampling", fixed = TRUE)
    expect_false(grepl("Reweight:", text, fixed = TRUE))
    # (the moves still are)
    expect_match(text, "\\gamma_{t}\\left(u'\\right)", fixed = TRUE)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 100), strict = TRUE), "nested sampling")
  })
  in_folder(c("sequence = annealing(p, [0, 1])", "target = cess(0.9)", move), function(file)
  {
    # SMC_with_MCMC() is what SMC() runs
    expect_identical(as.character(ilike::write_algorithm(SMC_with_MCMC(file, number_of_particles = 100))), as.character(ilike::write_algorithm(SMC(file, number_of_particles = 100))))
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 100, weighting = "marginal")), "needs a kernel")
  })
})

test_that("the LaTeX of the samplers compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(section, weighting = NULL, ...)
    in_folder(section, function(file)
    {
      text = ilike::write_algorithm(SMC(file, number_of_particles = 100, weighting = weighting, ...), file = "a.tex", standalone = TRUE)
      expect_length(attr(text, "not_described"), 0)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "a.tex"), stdout = FALSE, stderr = FALSE), 0)
    })
  compiles(c("sequence = annealing(p, [0, 1])", "target = cess(0.9)", "resampling = ess(0.5)", "resampling_scheme = systematic",
             "move m1 = metropolis(norm_rw(a, 0.5), smc_adapt = gaussian(2.4))", "move m2 = metropolis_hastings(hmc([a, b], step = 0.1, steps = 5), smc_adapt = gaussian())",
             "weights = [1, 2]", "termination = adaptive_iterations(0.1, 20)"))
  compiles(c("sequence = annealing(p, [0, 0.5, 1])", "kernel = langevin([a, b], diag(2), 0.1)", "move m = metropolis(norm_rw(a, 0.5))", "termination = iterations(2)"), "backward")
  walk = "move m = metropolis(mvnorm_rw([a, b], diag(2)), smc_adapt = gaussian(2))"
  compiles(c("sequence = annealing(p, [0, 1])", "target = cess(0.5)", walk, "rounds = 3", "smoothing = pareto(when = resampling, above = 0.5)", "estimator = corrected_path"))
  compiles(c("sequence = annealing(p, [0, 0.5, 1])", walk), waste_free_chains = 10, initial_points = 20)
})

# A prior given by its log density alone is not part of the prior that is drawn
# from: the text keeps it in the weights, as the engine does.
test_that("a prior given only as a log density is in the weights of the text", {
  tilt = append(a_model, "double log_tilt(const Parameters &p) { return -0.4*p[\"a\"][0]*p[\"a\"][0]; }", 1)
  tilt = append(tilt, "  prior r = density(log = cpp::log_tilt)", which(tilt == "  a ~ norm(0, 1.2)"))
  log_tilt = function(x) -0.4 * x[, 1]^2
  log_average = function(l) log(mean(exp(l)))
  in_folder("importance_points = 40", model = tilt, body = function(file)
  {
    text = ilike::write_algorithm(IS(file), format = "markdown")
    expect_match(text, "p\\left(X_{i}\\right)} = f_{\\mathrm{r}}\\left(X_{i}\\right) \\, f_{\\mathrm{y}}", fixed = TRUE)
    expect_match(text, "given by its log density alone, which stays in the weights", fixed = TRUE)
    value = ilike::IS(file, seed = 3, results_name = "r")
    o = ilike::load_smc_output("r")
    x = cbind(o$Value[o$ParameterName == "a"], o$Value[o$ParameterName == "b"])
    l = log_tilt(x) + log_likelihood(x)
    expect_equal(as.numeric(value), log_average(l), tolerance = 1e-6)
    expect_equal(exp(o$LogWeight[o$ParameterName == "a"]), exp(l) / sum(exp(l)), tolerance = 1e-6)
  })
  in_folder(c("sequence = annealing(p, [0, 0.4, 1])", "move m = metropolis(mvnorm_rw([a, b], diag(2)))"), model = tilt, body = function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 40), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    value = ilike::SMC(file, number_of_particles = 40, seed = 3, results_name = "r", smc_iterations_to_store = 50, progress = FALSE)
    o = ilike::load_smc_output("r")
    points = lapply(split(o, o$Target), function(g) cbind(g$Value[g$ParameterName == "a"], g$Value[g$ParameterName == "b"]))
    expect_equal(as.numeric(value), log_average(log_tilt(points[[1]]) + 0.4 * log_likelihood(points[[1]])) + log_average(0.6 * log_likelihood(points[[2]])), tolerance = 1e-6)
  })
})

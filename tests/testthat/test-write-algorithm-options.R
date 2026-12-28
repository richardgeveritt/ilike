# write_algorithm(): the options of SMC() and IS() that change the whole sampler.
# Runs are recomputed from the formulas in the text, using the stored particles.

options_model = c("data { y = 1.3; z = 0.4 }", "model {", "  a ~ norm(0, 1.2)", "  b ~ norm(0.5*a^2, 0.8)", "  y ~ norm(a + b, 0.3)", "}")
# (with a proposal for a and b, in the sections that use it)
options_q = c("cpp {", "Parameters draw_q(RandomNumberGenerator &rng) {", "  Parameters out;", "  out[\"a\"] = 0.5 + sqrt(2.0)*rnorm(rng);", "  out[\"b\"] = 0.2 + sqrt(2.0)*rnorm(rng);",
              "  return out;", "}", "double log_q(const Parameters &p) {", "  return dnorm(p[\"a\"][0], 0.5, sqrt(2.0)) + dnorm(p[\"b\"][0], 0.2, sqrt(2.0));", "}", "}", options_model)
options_two = c(options_model[-6], "  z ~ norm(a, 0.7)", "}")
options_move = "move m = metropolis(mvnorm_rw([a, b], diag(2)), smc_adapt = gaussian(2))"
options_prior = function(x) dnorm(x[, 1], 0, 1.2, log = TRUE) + dnorm(x[, 2], 0.5 * x[, 1]^2, 0.8, log = TRUE)
options_y = function(x) dnorm(1.3, x[, 1] + x[, 2], 0.3, log = TRUE)
options_ess = function(W) sum(W)^2 / sum(W^2)

in_options_folder = function(section, body, model = options_model)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(c(model, "algorithm s {", paste0("  ", section), "}"), "m.ilike")
  suppressMessages(body("m.ilike"))
}
stored_generations = function(name)
{
  o = ilike::load_smc_output(name)
  o = o[order(o$Target, o$Particle), ]
  unname(lapply(split(o, o$Target), function(g)
  {
    first = g[g$ParameterName == "a", ]
    list(x = cbind(first$Value, g$Value[g$ParameterName == "b"]), W = exp(first$LogWeight), parent = first$AncestorIndex, Z = first$NormalisingConstant[1],
         target = as.numeric(sub(".*=([^;]*);.*", "\\1", as.character(first$TargetParameters[1]))))
  }))
}
run_options = function(section, ..., particles = 40, seed = 3, model = options_model)
  in_options_folder(section, function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = particles, ...), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    value = ilike::SMC(file, number_of_particles = particles, seed = seed, results_name = "r", smc_iterations_to_store = 50, progress = FALSE, ...)
    list(text = as.character(text), value = value, generations = stored_generations("r"))
  }, model)

# "Pareto smoothing", as the text has it
smoothed = function(v, above = -Inf)
{
  S = sum(v > 0)
  M = ceiling(min(0.2 * S, 3 * sqrt(S)))
  if ((M < 5) || (M + 1 > S)) return(v)
  o = order(v, decreasing = TRUE)
  top = v[o[1]]
  cut = v[o[M + 1]] / top
  x = sort(v[o[1:M]] / top - cut)
  if (x[M] == 0) return(v)
  m = 30 + floor(sqrt(M))
  j = 1:m
  theta = 1 / x[M] + (1 - sqrt(m / (j - 1 / 2))) / (3 * x[floor(M / 4 + 1 / 2)])
  kappa = sapply(theta, function(t) mean(log(1 - t * x)))
  L = M * (log(-theta / kappa) - kappa - 1)
  theta_hat = sum(theta * exp(L - max(L))) / sum(exp(L - max(L)))
  kappa_hat = mean(log(1 - theta_hat * x))
  sigma = -kappa_hat / theta_hat
  k = (M * kappa_hat + 5) / (M + 10)
  if ((k < above) || !(sigma > 0)) return(v)
  Q = sigma * ((1 - ((1:M) - 1 / 2) / M)^(-k) - 1) / k
  v[rev(o[1:M])] = top * pmin(1, cut + Q)
  v
}

# the weights and the evidence of SMC with MCMC moves, recomputed. log_gamma(x, l):
# the target; smooth(v, resampled): the smoothing; every: whether it resamples at every
# target; the sums of the path estimates are returned
recompute = function(run, log_gamma, log_first, below, smooth = function(v, resampled) v, every = FALSE, start = 0, tolerance = 1e-6)
{
  P = nrow(run$generations[[1]]$x)
  W = rep(1 / P, P)
  Z = 0
  before = NULL
  steps = list()
  for (g in run$generations)
  {
    w = exp(log_gamma(g$x, g$target) - (if (is.null(before)) log_first(g$x) else log_gamma(g$x, before)))
    raw = W * w
    resampled = every || (options_ess(raw) < below)
    v = smooth(raw, resampled)
    steps[[length(steps) + 1]] = list(x = g$x, W = W, w = w, after = raw / sum(raw), from = if (is.null(before)) start else before, to = g$target, cess = P * sum(raw)^2 / sum(W * w^2))
    Z = Z + log(sum(v))
    W = v / sum(v)
    expect_equal(g$W, W, tolerance = tolerance)
    expect_equal(g$Z, Z, tolerance = tolerance)
    before = g$target
    if (every || (options_ess(W) < below))
      W = rep(1 / P, P)
  }
  list(Z = Z, steps = steps)
}
annealed_y = function(x, l) options_prior(x) + l * options_y(x)

test_that("Pareto smoothing: the formulas in the text are the engine's", {
  set.seed(1)
  for (v in list(rexp(60)^2, exp(rnorm(400, sd = 2)), runif(100), c(rep(0, 10), 1 / runif(300)), rexp(20), rep(1, 50)))
    expect_equal(log(smoothed(v)), as.vector(ilike:::do_pareto_smooth_log_weights(log(v))), tolerance = 1e-8)
})

test_that("smoothing in SMC: at which targets, and what it changes", {
  skip_on_cran()
  section = function(kind) c("sequence = annealing(p, [0, 0.02, 0.2, 1])", options_move, "resampling = ess(0.5)", paste("smoothing =", kind))
  changed = function(run, at) vapply(run$steps, function(s) !isTRUE(all.equal(at(s), s$after)), logical(1))
  kinds = list("pareto" = function(v, r) smoothed(v), "pareto(when = resampling)" = function(v, r) if (r) smoothed(v) else v,
               "pareto(when = not_resampling)" = function(v, r) if (r) v else smoothed(v), "pareto(above = 0.4)" = function(v, r) smoothed(v, 0.4),
               "pareto(use = adaptation)" = function(v, r) v)
  for (kind in names(kinds))
  {
    run = run_options(section(kind), particles = 100)
    out = recompute(run, annealed_y, options_prior, 50, kinds[[kind]])
    expect_equal(as.numeric(run$value), out$Z, tolerance = 1e-6)
    expect_match(run$text, "## Pareto smoothing", fixed = TRUE)
  }
  # (the cases differ: one of these targets resamples, and one does not)
  resampled = vapply(out$steps, function(s) options_ess(s$after) < 50, logical(1))
  expect_setequal(resampled, c(TRUE, FALSE))
  expect_match(run$text, "A copy of the values $W_{i} w_{i}$ is smoothed", fixed = TRUE)
})

test_that("waste-free chains: the starts, the chains and the weights", {
  skip_on_cran()
  P = 40; M = 8; L = 5
  section = c("sequence = annealing(p, [0, 0.1, 0.4, 1])", "move m = metropolis(mvnorm_rw([a, b], 0.3*diag(2)))")
  run = run_options(c(section, "termination = iterations(3)"), waste_free_chains = M)
  expect_match(run$text, "Waste-free chains: $M = 8$, each of $L = P / M = 5$ states", fixed = TRUE)
  expect_match(run$text, "Resampling: at every target. Scheme: stratified (default)", fixed = TRUE)
  expect_match(run$text, "\\left(i - 1 + U_{i}\\right) / M$", fixed = TRUE)
  out = recompute(run, annealed_y, options_prior, P, every = TRUE)
  expect_equal(as.numeric(run$value), out$Z, tolerance = 1e-6)
  rows = (seq_len(M) - 1) * L + 1
  for (t in 2:3)
  {
    now = run$generations[[t]]
    old = run$generations[[t - 1]]
    A = vapply(rows, function(r) which((old$x[, 1] == now$x[r, 1]) & (old$x[, 2] == now$x[r, 2]))[1], integer(1))
    expect_false(anyNA(A))
    # the stratified scheme with M draws: A_m is where ((m - 1)/M, m/M) meets the cumulative weights
    total = cumsum(old$W)
    expect_true(all(total[A] >= (seq_len(M) - 1) / M))
    expect_true(all(total[A] - old$W[A] <= seq_len(M) / M))
    # each state is one iteration after the one before it, so some repeat and most chains move
    again = vapply(setdiff(seq_len(P), rows), function(r) all(now$x[r, ] == now$x[r - 1, ]), logical(1))
    expect_true(any(again) && !all(again))
  }
  # the iterations of the moves are not used, as the text says
  other = run_options(c(section, "termination = iterations(1)"), waste_free_chains = M)
  expect_identical(other$generations, run$generations)

  # and neither is the rule for resampling
  run = run_options(c(section, "resampling = ess(0.5)"), waste_free_chains = M)
  expect_match(run$text, "Resampling: at every target (the rule in resampling is not used)", fixed = TRUE)
  recompute(run, annealed_y, options_prior, P, every = TRUE)

  # what SMC() refuses, write_algorithm() does too
  in_options_folder(c(section, "move_only_after_resampling = true"), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 40, waste_free_chains = 8)), "move_only_after_resampling")
    expect_error(ilike::SMC(file, number_of_particles = 40, waste_free_chains = 8, seed = 1, progress = FALSE), "only after resampling")
  })
  in_options_folder(c(section[1], "move m = metropolis(mvnorm_rw([a, b], diag(2)), smc_adapt = esjd(scale = [0.1, 2]))"), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 40, waste_free_chains = 8)), "esjd")
    expect_error(ilike::SMC(file, number_of_particles = 40, waste_free_chains = 8, seed = 1, progress = FALSE), "esjd")
  })
})

test_that("first particles copied from fewer points", {
  skip_on_cran()
  run = run_options(c("sequence = annealing(p, [0, 0.3, 1])", options_move), initial_points = 10)
  expect_match(run$text, "set $X_{i + 10 k} = X_{i}$ for $k = 1, \\ldots, 3$", fixed = TRUE)
  first = run$generations[[1]]$x
  expect_equal(first, first[rep(1:10, 4), ])
  expect_equal(nrow(unique(first)), 10)
  recompute(run, annealed_y, options_prior, 40)
})

test_that("path sampling: the estimates in the text are the values returned", {
  skip_on_cran()
  # the sum in the text; powers(l): each factor's power, logs(x): each factor's logarithm
  # gamma: Gamma_i at the first particles, where they are not draws from the target at the first value
  path = function(out, powers, logs, corrected, gamma = NULL)
    (if (is.null(gamma)) 0 else log(mean(gamma(out$steps[[1]]$x)))) + sum(vapply(seq_along(out$steps), function(t)
    {
      s = out$steps[[t]]
      if ((t == 1) && !is.null(gamma)) s$W = gamma(s$x) / sum(gamma(s$x))
      d = powers(s$to) - powers(s$from)
      l = logs(s$x)
      V = function(W, z) sum(W * z^2) - sum(W * z)^2
      sum(d / 2 * (colSums(s$W * l) + colSums(s$after * l))) - (if (corrected) (s$to - s$from)^2 / 12 * (V(s$after, l[, 1]) - V(s$W, l[, 1])) else 0)
    }, numeric(1)))
  schedule = "sequence = annealing(p, [0, 0.1, 0.4, 1])"
  for (estimator in c("path", "corrected_path"))
  {
    run = run_options(c(schedule, options_move), estimator = estimator)
    out = recompute(run, annealed_y, options_prior, 40)
    expect_equal(as.numeric(run$value), path(out, identity, function(x) cbind(options_y(x)), estimator == "corrected_path"), tolerance = 1e-6)
    expect_equal(attr(run$value, "log_evidence_product"), out$Z, tolerance = 1e-6)
    expect_false(grepl("Gamma", run$text, fixed = TRUE))
    expect_equal(attr(run$value, "log_evidence_start"), 0)
  }
  # from a proposal: its power changes too; and with factors = [y] only that of y
  proposal = "proposal = density(simulate = cpp::draw_q, log = cpp::log_q)"
  q = function(x) dnorm(x[, 1], 0.5, sqrt(2), log = TRUE) + dnorm(x[, 2], 0.2, sqrt(2), log = TRUE)
  run = run_options(c(schedule, proposal, options_move), estimator = "path", model = options_q)
  out = recompute(run, function(x, l) (1 - l) * q(x) + l * annealed_y(x, 1), q, 40)
  expect_equal(as.numeric(run$value), path(out, function(l) c(1 - l, l), function(x) cbind(q(x), annealed_y(x, 1)), FALSE), tolerance = 1e-6)
  expect_false(grepl("Gamma", run$text, fixed = TRUE))
  for (estimator in c("path", "corrected_path"))
  {
    run = run_options(c(sub(")$", ", factors = [y])", schedule), proposal, options_move), estimator = estimator, model = options_q)
    out = recompute(run, annealed_y, q, 40)
    expect_equal(as.numeric(run$value), path(out, identity, function(x) cbind(options_y(x)), estimator == "corrected_path", function(x) exp(options_prior(x) - q(x))), tolerance = 1e-6)
    expect_match(run$text, "$\\Gamma_{i} = \\gamma_{\\star}\\left(X_{i}\\right) / q\\left(X_{i}\\right)$", fixed = TRUE)
  }
  # a likelihood factor that is not annealed: it is in every target, and in the estimate as in the product
  log_z = function(x) dnorm(0.4, x[, 1], 0.7, log = TRUE)
  run = run_options(c(sub(")$", ", factors = [y])", schedule), options_move), estimator = "path", model = options_two)
  out = recompute(run, function(x, l) annealed_y(x, l) + log_z(x), options_prior, 40)
  gamma = function(x) exp(log_z(x))
  expect_equal(as.numeric(run$value), path(out, identity, function(x) cbind(options_y(x)), FALSE, gamma), tolerance = 1e-6)
  expect_equal(attr(run$value, "log_evidence_start"), log(mean(gamma(out$steps[[1]]$x))), tolerance = 1e-6)
  # a schedule that starts above 0, and one factor leaving as another enters
  run = run_options(c("sequence = annealing(p, [0.1, 0.4, 1])", options_move), estimator = "path")
  out = recompute(run, annealed_y, options_prior, 40, start = 0.1)
  expect_equal(as.numeric(run$value), path(out, identity, function(x) cbind(options_y(x)), FALSE, function(x) exp(0.1 * options_y(x))), tolerance = 1e-6)
  run = run_options(c(sub(")$", ", factors = [y], from = [z])", schedule), options_move), estimator = "path", model = options_two)
  out = recompute(run, function(x, l) annealed_y(x, l) + (1 - l) * log_z(x), options_prior, 40)
  expect_equal(as.numeric(run$value), path(out, function(l) c(l, 1 - l), function(x) cbind(options_y(x), log_z(x)), FALSE, function(x) exp(log_z(x))), tolerance = 1e-6)
  in_options_folder(c(schedule, proposal, options_move), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 40, estimator = "corrected_path")), "same power")
    expect_error(ilike::SMC(file, number_of_particles = 40, estimator = "corrected_path", seed = 1, progress = FALSE), "different amounts")
  }, options_q)
})

test_that("annealing from one likelihood factor to another", {
  skip_on_cran()
  run = run_options(c("sequence = annealing(p, [0, 0.3, 1], factors = [y], from = [z])", options_move), model = options_two)
  expect_match(run$text, "^{1 - \\lambda_{t}}", fixed = TRUE)
  log_gamma = function(x, l) annealed_y(x, l) + (1 - l) * dnorm(0.4, x[, 1], 0.7, log = TRUE)
  out = recompute(run, log_gamma, options_prior, 40)
  expect_equal(as.numeric(run$value), out$Z, tolerance = 1e-6)
})

test_that("rounds: the schedules, and which particles the moves are adapted to", {
  skip_on_cran()
  P = 60
  in_options_folder(c("sequence = annealing(p, [0, 1])", "target = cess(0.6)", options_move, "resampling = ess(0.5)"), function(file)
  {
    text = as.character(ilike::write_algorithm(SMC(file, number_of_particles = P, rounds = 3, round_growth = 1.5), format = "markdown"))
    expect_match(text, "Set $T' = \\lceil 1.5 T \\rceil$", fixed = TRUE)
    expect_match(text, "(so no target is chosen from the particles)", fixed = TRUE)
    value = ilike::SMC(file, number_of_particles = P, rounds = 3, round_growth = 1.5, seed = 2, results_name = "r", smc_iterations_to_store = 50, progress = FALSE)
    outputs = file.path("r", c("round_1", "round_2", ""))
    previous = NULL
    for (r in 1:3)
    {
      if (r < 3)
      {
        dir.create(paste0("round", r))
        file.copy(list.files(outputs[r], full.names = TRUE), paste0("round", r), recursive = TRUE)
      }
      run = list(generations = stored_generations(if (r < 3) paste0("round", r) else "r"))
      out = recompute(run, annealed_y, options_prior, 0.5 * P, tolerance = 1e-5) # (the targets are stored to six digits)
      expect_equal(attr(value, "rounds")$log_evidence[r], out$Z, tolerance = 1e-5)
      values = c(0, vapply(run$generations, function(g) g$target, 1))
      C = vapply(out$steps, function(s) s$cess, 1)
      if (r > 1)
      {
        n = ceiling(1.5 * (length(previous$values) - 1))
        f = splinefun(previous$Lambda, previous$values, method = "monoH.FC")
        expected = f((0:n) * max(previous$Lambda) / n)
        expected[c(1, n + 1)] = c(0, 1)
        expect_equal(values, expected, tolerance = 1e-5)
        # the round before adapted at all its targets but the last
        T = length(previous$values) - 1
        at = approx(previous$values, previous$Lambda, xout = values[-1])$y
        nearest = vapply(at, function(z) which.min(abs(previous$Lambda[2:T] - z)), 1L)
        expect_equal(ilike:::round_adaptation_map(previous$values, previous$C, P, previous$values[2:T], values[-1]), nearest)
      }
      previous = list(values = values, C = C, Lambda = c(0, cumsum(sqrt(pmax(log(P) - log(C), 0)))))
    }
    expect_equal(as.numeric(value), out$Z, tolerance = 1e-5)
  })
})

# importance sampling of u, from a normal or a mixture
options_u = c("data { y = 1.3 }", "model {", "  u ~ mvnorm([0, 0], 2.25*diag(2))", "  y ~ norm(u[1] + u[2], 0.3)", "}")
log_u = function(u) dnorm(u[, 1], 0, 1.5, log = TRUE) + dnorm(u[, 2], 0, 1.5, log = TRUE) + dnorm(1.3, u[, 1] + u[, 2], 0.3, log = TRUE)
mvn = function(u, m, C) { z = sweep(u, 2, m) %*% t(solve(t(chol(C)))); exp(-0.5 * rowSums(z^2) - log(2 * pi) - 0.5 * log(det(C))) }
is_options = function(section, ..., P = 100)
  in_options_folder(section, function(file)
  {
    text = ilike::write_algorithm(IS(file, number_of_importance_points = P, ...), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    value = ilike::IS(file, number_of_importance_points = P, seed = 4, results_name = "r", ...)
    o = ilike::load_smc_output("r", wide = TRUE)
    list(text = as.character(text), value = value, u = cbind(o$u_1, o$u_2), W = exp(o$LogWeight))
  }, options_u)

test_that("importance sampling with smoothed weights", {
  skip_on_cran()
  proposal = "proposal = mvnorm(u, [1, 0], 0.5*diag(2))"
  for (above in c(NA, 0.99))
  {
    run = is_options(c(proposal, if (is.na(above)) "smoothing = pareto" else "smoothing = pareto(above = 0.99)"))
    w = exp(log_u(run$u)) / mvn(run$u, c(1, 0), 0.5 * diag(2))
    v = smoothed(w, if (is.na(above)) -Inf else above)
    expect_equal(as.numeric(run$value), log(mean(v)), tolerance = 1e-6)
    expect_equal(run$W, v / sum(v), tolerance = 1e-6)
    expect_match(run$text, "The weights, before smoothing, are", fixed = TRUE)
  }
})

test_that("adaptive multiple importance sampling: every proposal, weight and estimate", {
  skip_on_cran()
  P = 100
  # (the weights of all the points are smoothed, at each fit and for the estimate, and not those of each run)
  for (smoothing in c("none", "pareto", "pareto(use = adaptation)", "pareto(above = 0.99)", "pareto(use = adaptation, above = 0.99)"))
  {
    above = if (grepl("above", smoothing)) 0.99 else -Inf
    run = is_options(c("proposal = mvnorm(u, [1, 0], 0.5*diag(2))", if (smoothing != "none") paste("smoothing =", smoothing)), iterations = 3, adapt = "amis")
    Y = attr(run$value, "weighted_sample")$points
    m = c(1, 0); C = 0.5 * diag(2)
    q = list()
    gamma = Z = numeric(0)
    for (t in 1:3)
    {
      q[[t]] = list(m = m, C = C)
      X = Y[(t - 1) * P + 1:P, ]
      w = exp(log_u(X)) / mvn(X, m, C)
      Z = c(Z, log(mean(w)))
      gamma = c(gamma, w * mvn(X, m, C))
      sofar = Y[seq_len(t * P), ]
      u = gamma / rowMeans(sapply(q, function(s) mvn(sofar, s$m, s$C)))
      v = if (smoothing == "none") u else smoothed(u, above)
      U = v / sum(v)
      m = colSums(U * sofar)
      C = crossprod(sweep(sofar, 2, m) * sqrt(U))
    }
    expect_equal(as.numeric(attr(run$value, "iterations")), Z, tolerance = 1e-6)
    if (!grepl("adaptation", smoothing)) u = v
    expect_equal(as.numeric(run$value), log(mean(u)), tolerance = 1e-6)
    expect_equal(as.numeric(exp(attr(run$value, "weighted_sample")$log_weight)), u / sum(u), tolerance = 1e-6)
    # the results written to file are the last run's points with their raw weights
    w = exp(log_u(run$u)) / mvn(run$u, q[[3]]$m, q[[3]]$C)
    expect_equal(run$W, w / sum(w), tolerance = 1e-6)
  }
})

test_that("importance sampling whose components' means move", {
  skip_on_cran()
  P = 100
  proposal = "proposal = mixture([mvnorm(u, [1, 0], 0.5*diag(2)), mvnorm(u, [0, 2], 0.8*diag(2))], weights = [0.3, 0.7])"
  C = list(0.5 * diag(2), 0.8 * diag(2))
  density = function(u, means, L) mean(L == 1) * mvn(u, means[1, ], C[[1]]) + mean(L == 2) * mvn(u, means[2, ], C[[2]])
  # the stratified scheme gives the components in order, so their counts are known: 30 and 70
  L = rep(1:2, c(30, 70))
  for (smoothing in c("none", "pareto(use = adaptation)"))
  {
    section = c(proposal, if (smoothing != "none") paste("smoothing =", smoothing))
    one = is_options(proposal)
    two = is_options(section, iterations = 2, adapt = "means")
    start = rbind(c(1, 0), c(0, 2))
    w = exp(log_u(one$u)) / density(one$u, start, L)
    v = if (smoothing == "none") w else smoothed(w)
    means = rbind(colSums((v * one$u)[L == 1, ]) / sum(v[L == 1]), colSums((v * one$u)[L == 2, ]) / sum(v[L == 2]))
    expect_equal(unname(attr(two$value, "component_means")), means, tolerance = 1e-6)
    w2 = exp(log_u(two$u)) / density(two$u, means, L)
    expect_equal(two$W, w2 / sum(w2), tolerance = 1e-6)
    expect_equal(as.numeric(two$value), log((mean(w) + mean(w2)) / 2), tolerance = 1e-6)
  }
})

test_that("a likelihood estimated by importance sampling with smoothed weights", {
  skip_on_cran()
  model = c("data { y = 1.3 }", "model {", "  a ~ norm(0, 1.2)", "  integrate b with is(points = 60, smoothing = pareto, keep = true)", "  b ~ norm(0.5*a, 0.8)", "  y ~ norm(a + b, 0.1)", "}")
  in_options_folder("importance_points = 5", function(file)
  {
    text = ilike::write_algorithm(IS(file, number_of_importance_points = 5), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "The estimate is biased (by the smoothing)", fixed = TRUE)
    value = ilike::IS(file, number_of_importance_points = 5, seed = 2, results_name = "r")
    outer = ilike::load_smc_output("r", wide = TRUE)
    inner = ilike::load_smc_output("r", nesting_level = 1, factor = 2, wide = TRUE)
    b = matrix(inner$b, 60)
    g = apply(dnorm(1.3, rep(outer$a, each = 60) + b, 0.1), 2, smoothed)
    expect_equal(as.numeric(value), log(mean(colMeans(g))), tolerance = 1e-6)
    expect_equal(exp(outer$LogWeight), colMeans(g) / sum(colMeans(g)), tolerance = 1e-6)
    # (the loader multiplies each point's weight by that of its particle)
    expect_equal(matrix(exp(inner$LogWeight), 60), sweep(g, 2, exp(outer$LogWeight) / colSums(g), "*"), tolerance = 1e-6)
  }, model)
})

test_that("the LaTeX of adaptive importance sampling compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  mixture = "proposal = mixture([mvnorm(u, [1, 0], 0.5*diag(2)), mvnorm(u, [0, 2], 0.8*diag(2))])"
  for (adapt in c("means", "amis"))
    in_options_folder(c(mixture, "smoothing = pareto(use = adaptation)"), function(file)
    {
      ilike::write_algorithm(IS(file, number_of_importance_points = 50, iterations = 3, adapt = adapt), file = "a.tex", standalone = TRUE)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "a.tex"), stdout = FALSE, stderr = FALSE), 0)
    }, options_u)
})

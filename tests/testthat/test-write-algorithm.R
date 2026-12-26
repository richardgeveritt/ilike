# write_algorithm(): the algorithm of an MCMC() call written as LaTeX or
# markdown. The formulas in the text are checked against the engine in the last
# tests: each density or recursion there is written from the text.

algorithm_file = function(algorithm, model = c("model {", "  a ~ norm(0, 1.2)", "  b ~ norm(0.5*a^2, 0.8)", "}"))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(model, "algorithm mcmc {", paste0("  ", algorithm), "}"), f)
  f
}

test_that("eight schools' sampler is written with its settings, defaults and moves", {
  skip_on_cran()
  file = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
  text = ilike::write_algorithm(ilike::MCMC(file, number_of_chains = 4, burn_in = 100, results_name = "not_written"), format = "markdown")
  expect_s3_class(text, "ilike_text")
  expect_length(attr(text, "not_described"), 0)
  expect_false(dir.exists("not_written"))
  for (part in c("- Number of chains: $4$. They are independent.", "- Iterations of each chain: $N = 10^{5}$", "- Burn-in: $B = 100$", "- Thinning: $T = 1$ (default)",
                 "none given, so each run differs", "1. Draw $X$ from the prior.",
                 "\\mu' &\\sim \\mathcal{N}\\left(\\mu, h^{2} \\, \\mathbf{I}\\right)", "\\theta' &\\sim \\mathcal{N}\\left(\\theta, s \\, C\\right)",
                 "$C$: $\\mathbf{I}$ ($8 \\times 8$)", "the factor multiplying the covariance: $4$",
                 "Only the factor $f_{\\mathrm{model\\_prior}}$ is evaluated for $R$", "move m1 = metropolis(norm_rw(mu, 3))"))
    expect_match(text, part, fixed = TRUE)
  # a compiled recipe: the same, without the file's text
  recipe = ilike::compile(file)
  again = ilike::write_algorithm(MCMC(recipe, number_of_chains = 4, burn_in = 100), format = "markdown", code = FALSE)
  expect_identical(as.character(again), as.character(ilike::write_algorithm(MCMC(file, number_of_chains = 4, burn_in = 100), format = "markdown", code = FALSE)))
})

test_that("nothing is run: the random numbers are as they were, and the call's own environment is used", {
  skip_on_cran()
  file = algorithm_file(c("move m = metropolis(norm_rw([a, b], 0.5))", "chains = 3"))
  on.exit(unlink(file))
  set.seed(5)
  before = .Random.seed
  inner = function(thinning) ilike::write_algorithm(MCMC(file, thin = thinning, seed = 9), format = "markdown", max_values = 2)
  text = inner(7)
  expect_identical(.Random.seed, before)
  expect_match(text, "Thinning: $T = 7$\n", fixed = TRUE)
  expect_match(text, "Seed of the random numbers: $9$", fixed = TRUE)
  # (chains from the file; no termination: the default number of iterations)
  expect_match(text, "Number of chains: $3$. They", fixed = TRUE)
  expect_match(text, "$N = 10^{5}$ (default)", fixed = TRUE)
  expect_match(text, "u = \\left(a, b\\right)", fixed = TRUE)
})

test_that("what is not described is listed, and strict = TRUE refuses it", {
  skip_on_cran()
  # (a move whose template is taken away, so that the test does not depend on what is not described yet)
  templates = ilike:::proposal_templates
  templates$mirror = NULL
  testthat::local_mocked_bindings(proposal_templates = templates, .package = "ilike")
  file = algorithm_file(c("move m1 = metropolis(mirror(a, 0, [[1]], 0.5), adapt = scaled_am())", "move m2 = metropolis(norm_rw(a, 0.5))",
                          "termination = iterations(100)"))
  on.exit(unlink(file), add = TRUE) # (local_mocked_bindings() puts the template back by on.exit() too)
  text = ilike::write_algorithm(MCMC(file), format = "latex")
  expect_equal(attr(text, "not_described"), "move 1, mirror(a)")
  expect_match(text, "\\subsection*{Not described}", fixed = TRUE)
  expect_match(text, "it is the move or proposal mirror", fixed = TRUE)
  expect_match(text, "a' &\\sim", fixed = TRUE)
  expect_error(ilike::write_algorithm(MCMC(file), strict = TRUE), "it is the move or proposal mirror")
})

test_that("only calls that can be described are taken", {
  expect_error(ilike::write_algorithm("model.ilike"), "give a call to MCMC")
  expect_error(ilike::write_algorithm(evaluate_log("model.ilike")), "evaluate_log\\(\\) is not described yet")
  expect_error(ilike::write_algorithm(MCMC(number_of_chains = 2)), "no recipe")
  expect_error(ilike::write_algorithm(MCMC(system.file("extdata", "test_m_proposal_norm_rw.ilike", package = "ilike"))), "has no model")
  expect_error(ilike::write_algorithm(MCMC("model.ilike"), symbols = list("x")), "symbols is a named list")
})

test_that("every built-in has a template or is on the list of those not described", {
  registry = ilike:::builtin_registry_table()
  moves = c("mh_proposal", "imh_proposal", "m_proposal", "unadjusted_proposal")
  lists = ilike:::algorithms_not_described
  for (entry in registry)
  {
    written = c(if (any(moves[-2] %in% entry$roles)) entry$name %in% c(c(names(ilike:::proposal_templates), names(ilike:::optimiser_templates), "robbins_monro"), lists$moves),
                if ("imh_proposal" %in% entry$roles) entry$name %in% c(names(ilike:::independent_templates), lists$moves),
                if ("mcmc_adaptor" %in% entry$roles) entry$name %in% c(names(ilike:::adaptor_templates), lists$adaptors),
                if ("mcmc_termination" %in% entry$roles) entry$name %in% c("iterations", "converged", lists$terminations))
    if (is.null(written))
      written = entry$name %in% lists$other_functions
    expect_true(all(written), info = paste(entry$name, "needs a template in R/write_algorithm.R, or a place in algorithms_not_described"))
  }
  # (and no name on a list that the registry does not have)
  known = vapply(registry, function(e) e$name, character(1))
  expect_length(setdiff(c(unlist(lists), c(names(ilike:::proposal_templates), names(ilike:::optimiser_templates)), names(ilike:::independent_templates), names(ilike:::adaptor_templates)), known), 0)
})

test_that("the LaTeX compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  files = list(algorithm_file(c("move m1 = nuts([a, b], step = 0.1, adapt = dual_averaging(until = iterations(200), mass = dense))",
                             "move m2 = metropolis(componentwise_rw([a, b], diag(2)), adapt = componentwise_am())",
                             "move m3 = metropolis(pc_rw([a, b], diag(2)), adapt = online_pc_am(averaged = true))",
                             "move m4 = metropolis(norm_rw(a, 0.5), adapt = scaled_am(gain = venter(c = 0.2)))",
                             "weights = [1, 2, 3, 4]", "termination = iterations(1000)")),
            system.file("extdata", c("lang_gaussian_posterior.ilike", "lang_proposals.ilike"), package = "ilike"), system.file("extdata", "lang_model_ising.ilike", package = "ilike"))
  algorithms = list(NULL, "mh", NULL)
  folder = tempfile()
  dir.create(folder)
  on.exit(unlink(c(folder, files[[1]]), recursive = TRUE))
  for (k in seq_along(files))
  {
    tex = file.path(folder, paste0("a", k, ".tex"))
    text = ilike::write_algorithm(MCMC(files[[k]], algorithm = algorithms[[k]]), file = tex, standalone = TRUE)
    expect_length(attr(text, "not_described"), 0)
    status = system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", folder), tex), stdout = FALSE, stderr = FALSE)
    expect_equal(status, 0)
  }
})

# --- the formulas against the engine --------------------------------------------------

# one iteration of many chains from the same point
x0 = c(0.7, -0.4)
one_step = function(move, chains = 20000)
{
  file = algorithm_file(c(paste("move m =", move), "termination = iterations(1)"))
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  text = ilike::write_algorithm(MCMC(file), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  ilike::MCMC(file, results_name = "r", number_of_chains = chains, seed = 3, initial_values = rep(list(list(a = x0[1], b = x0[2])), chains),
              write_factor_output = FALSE, progress = FALSE, grain_size = 1000)
  o = ilike::load_mcmc_output("r")
  cbind(o$Value[o$ParameterName == "a"], o$Value[o$ParameterName == "b"])
}
log_pi = function(x) dnorm(x[, 1], 0, 1.2, log = TRUE) + dnorm(x[, 2], 0.5 * x[, 1]^2, 0.8, log = TRUE)
grad_pi = function(x)
{
  r = (x[, 2] - 0.5 * x[, 1]^2) / 0.64
  cbind(-x[, 1] / 1.44 + r * x[, 1], -r)
}
moments = function(x) cbind(x[, 1] != x0[1] | x[, 2] != x0[2], x[, 1], x[, 2], x[, 1]^2, x[, 1] * x[, 2], x[, 2]^2)
start = matrix(x0, 1)
# the means of the moments against sum(weight * alpha * (h(y) - h(x0))) + h(x0),
# the proposals y having weights summing to 1
expect_one_step = function(move, y, weight, alpha)
{
  expect_equal(sum(weight), 1, tolerance = 1e-3)
  h = moments(one_step(move))
  at_start = moments(start)
  expected = colSums(weight * alpha * sweep(moments(y), 2, at_start)) + at_start[1, ]
  z = (colMeans(h) - expected) / (apply(h, 2, sd) / sqrt(nrow(h)))
  expect_lt(max(abs(z[is.finite(z)])), 4.5, label = paste0("the largest z-score of ", move, " (", paste(round(z, 1), collapse = " "), ")"))
}
repeated = function(x, n) x[rep(1, n), , drop = FALSE]
log_normal = function(y, mean, V)
{
  z = (y - mean) %*% t(solve(t(chol(V))))
  -0.5 * rowSums(z^2) - log(2 * pi) - 0.5 * log(det(V))
}
C = matrix(c(0.5, 0.2, 0.2, 0.7), 2)
C_text = "[[0.5, 0.2], [0.2, 0.7]]"

test_that("each proposal and acceptance probability in the text is the engine's", {
  skip_on_cran()
  side = seq(-9, 9, length.out = 361)
  y = as.matrix(expand.grid(side, side))
  cell = (side[2] - side[1])^2
  n = nrow(y)
  x = repeated(start, n)
  metropolis = function(log_ratio) pmin(1, exp(log_ratio))
  barker_rule = function(log_ratio) plogis(log_ratio)
  # (q(to, from): the log density in the text)
  check = function(move, q, rule = metropolis)
    expect_one_step(move, y, exp(q(y, x)) * cell, rule(log_pi(y) - log_pi(x) + q(x, y) - q(y, x)))

  check(paste0("metropolis(mvnorm_rw([a, b], ", C_text, ", scale = 1.5))"), function(to, from) log_normal(to, from, 1.5 * C))
  check("metropolis(norm_rw([a, b], 0.8), accept = barker)", function(to, from) log_normal(to, from, 0.64 * diag(2)), barker_rule)
  check(paste0("metropolis(mirror([a, b], [0.3, 0.6], ", C_text, ", 0.9))"), function(to, from) log_normal(to, 2 * repeated(matrix(c(0.3, 0.6), 1), n) - from, 0.9 * C))
  check(paste0("metropolis_hastings(langevin([a, b], ", C_text, ", 0.9))"),
        function(to, from) log_normal(to, from + 0.45 * grad_pi(from) %*% C, 0.9 * C))
  check(paste0("metropolis_hastings(pcn([a, b], [0.3, 0.6], ", C_text, ", 0.6))"),
        function(to, from) { m = repeated(matrix(c(0.3, 0.6), 1), n); log_normal(to, m + 0.6 * (from - m), 0.64 * C) })
  check(paste0("metropolis_hastings(barker([a, b], ", C_text, ", 0.9))"), function(to, from)
  {
    L = t(chol(C))
    zeta = (to - from) %*% t(solve(L)) / sqrt(0.9)
    g = sqrt(0.9) * grad_pi(from) %*% L
    log_normal(to, from, 0.9 * C) + 2 * log(2) - rowSums(log1p(exp(-zeta * g)))
  })
  check("metropolis_hastings(tnorm_rw([a, b], 0.9, -2.025, 2.975))", function(to, from)
    rowSums(ifelse(to < -2.025 | to > 2.975, -Inf, dnorm(to, from, 0.9, log = TRUE) - log(pnorm(2.975, from, 0.9) - pnorm(-2.025, from, 0.9)))))
  check("independent_mh(mvnorm([a, b], [0.2, 0.4], [[1.3, 0.2], [0.2, 1.1]]))", function(to, from)
    log_normal(to, repeated(matrix(c(0.2, 0.4), 1), n), matrix(c(1.3, 0.2, 0.2, 1.1), 2)))
  # no acceptance step
  expect_one_step(paste0("unadjusted(langevin([a, b], ", C_text, ", 0.3))"), y, exp(log_normal(y, x + 0.15 * grad_pi(x) %*% C, 0.3 * C)) * cell, rep(1, n))
})

test_that("the one-direction random walks in the text are the engine's", {
  skip_on_cran()
  u = seq(-8, 8, length.out = 2001)
  along = function(move, directions, sd)
  {
    y = do.call(rbind, lapply(1:2, function(k) repeated(start, length(u)) + outer(u * sd[k], directions[, k])))
    expect_one_step(move, y, rep(dnorm(u) * (u[2] - u[1]) / 2, 2), pmin(1, exp(log_pi(y) - log_pi(start))))
  }
  along(paste0("metropolis(componentwise_rw([a, b], ", C_text, ", scale = 2))"), diag(2), sqrt(2 * diag(C)))
  e = eigen(C)
  along(paste0("metropolis(pc_rw([a, b], ", C_text, ", scale = 2))"), e$vectors, sqrt(2 * e$values))
})

test_that("the transform of an ordered vector is written out", {
  lines = function(d) as.character(ilike::write_algorithm(MCMC(algorithm_file(c("move m = nuts([x, s], step = 0.3)", "termination = iterations(1)"),
                                                                               c("model {", paste0("  x ~ ordered(", d, ", 3)"), "  s ~ gamma(2, 1)", "}"))), format = "markdown", code = FALSE))
  text = lines("gamma(2, 1)")
  expect_match(text, "an ordered vector through its steps, other elements one by one", fixed = TRUE)
  expect_match(text, "{\\zeta_{1}}_{1} &= \\log\\left({x}_{1}\\right), \\quad {\\zeta_{1}}_{k} = \\log\\left({x}_{k} - {x}_{k - 1}\\right)", fixed = TRUE)
  expect_match(lines("norm(0, 1)"), "{\\zeta_{1}}_{1} &= {x}_{1}, ", fixed = TRUE)
  expect_match(lines("tnorm(0, 1, -Inf, 2)"), "{\\zeta_{1}}_{1} &= -\\log\\left(2 - {x}_{1}\\right)", fixed = TRUE)
  expect_match(lines("unif(-1, 2)"), "\\operatorname{logit}\\left(\\frac{{x}_{1} - \\left(-1\\right)}{3}\\right)", fixed = TRUE)
})

test_that("a move on a transformed scale in the text is the engine's", {
  skip_on_cran()
  file = algorithm_file(c("move m = metropolis_hastings(langevin(v, 1, 0.6), transform = auto)", "termination = iterations(1)"), c("model {", "  v ~ invgamma(3, 2)", "}"))
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  text = ilike::write_algorithm(MCMC(file), format = "markdown")
  expect_match(text, "z &= \\log v", fixed = TRUE)
  expect_match(text, "\\tilde{\\pi}\\left(z\\right) &= \\pi\\left(v\\right)", fixed = TRUE)
  ilike::MCMC(file, results_name = "r", number_of_chains = 20000, seed = 3, initial_values = rep(list(list(v = 0.6)), 20000), write_factor_output = FALSE, progress = FALSE, grain_size = 1000)
  v = ilike::load_mcmc_output("r")$Value
  # on z = log v: the density of v times |dv/dz| = v
  target = function(z) (-4 * z - 2 * exp(-z)) + z
  mean_from = function(z) z + 0.3 * (-3 + 2 * exp(-z))
  z0 = log(0.6)
  z = seq(-8, 6, length.out = 4001)
  q = dnorm(z, mean_from(z0), sqrt(0.6))
  alpha = pmin(1, exp(target(z) - target(z0) + dnorm(z0, mean_from(z), sqrt(0.6), log = TRUE) - log(q)))
  for (h in list(function(v) as.numeric(v != 0.6), function(v) v, function(v) v^2))
    expect_lt(abs(mean(h(v)) - h(0.6) - sum(q * alpha * (h(exp(z)) - h(0.6))) * (z[2] - z[1])) / (sd(h(v)) / sqrt(length(v))), 4.5)
})

test_that("the trajectory of hmc in the text is the engine's", {
  skip_on_cran()
  side = seq(-6, 6, length.out = 301)
  z = as.matrix(expand.grid(side, side))
  r0 = z %*% chol(solve(C))
  energy = function(x, r) -log_pi(x) + 0.5 * rowSums((r %*% C) * r)
  hmc = function(e, L)
  {
    x = repeated(start, nrow(z))
    r = r0
    for (l in seq_len(L))
    {
      r = r + e / 2 * grad_pi(x)
      x = x + e * r %*% C
      r = r + e / 2 * grad_pi(x)
    }
    list(y = x, alpha = pmin(1, exp(energy(repeated(start, nrow(z)), r0) - energy(x, r))))
  }
  weight = dnorm(z[, 1]) * dnorm(z[, 2]) * (side[2] - side[1])^2
  # (a length of 1 with steps of 0.4: floor(2.5 + 0.5) = 3 steps)
  one = hmc(0.4, 3)
  expect_one_step(paste0("metropolis_hastings(hmc([a, b], step = 0.4, length = 1, mass = ", C_text, "))"), one$y, weight, one$alpha)
  # jitter: the step uniform on [e (1 - j), e (1 + j)]
  steps = 0.6 * (1 + 0.5 * (2 * (1:20 - 0.5) / 20 - 1))
  several = lapply(steps, hmc, L = 2)
  expect_one_step(paste0("metropolis_hastings(hmc([a, b], step = 0.6, steps = 2, mass = ", C_text, ", jitter = 0.5))"),
                  do.call(rbind, lapply(several, function(s) s$y)), rep(weight / 20, 20), unlist(lapply(several, function(s) s$alpha)))
})

# On a flat target every proposal is accepted with probability 1, so the text's
# recursions can be followed exactly from the points of the chain.
flat_run = function(moves, iterations = 40, more = character(0))
{
  file = algorithm_file(c(paste0("move m", seq_along(moves), " = ", moves), more, paste0("termination = iterations(", iterations, ")")),
                        c("model {", "  a ~ unif(-1e40, 1e40)", "  b ~ unif(-1e40, 1e40)", "}"))
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  text = ilike::write_algorithm(MCMC(file), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  ilike::MCMC(file, results_name = "r", seed = 4, initial_values = list(list(a = 0.7, b = -0.4)), progress = FALSE)
  o = ilike::load_mcmc_output("r")
  final = ilike::load_mcmc_adaptation("r")$final
  list(x = rbind(x0, cbind(o$Value[o$ParameterName == "a"], o$Value[o$ParameterName == "b"])), final = setNames(final$Value, final$Parameter), text = text)
}
value_ending = function(run, ending) unname(run$final[endsWith(names(run$final), ending)])

test_that("the adaptation recursions in the text are the engine's", {
  skip_on_cran()
  gain = function(n, c = 1, kappa = 0.6) c * (n + 1)^(-kappa)
  recursion = function(x, C, c = 1, kappa = 0.6)
  {
    mu = x[1, ]
    for (n in seq_len(nrow(x) - 1))
    {
      d = x[n + 1, ] - mu
      mu = mu + gain(n, c, kappa) * d
      C = C + gain(n, c, kappa) * (tcrossprod(d) - C)
    }
    list(mean = mu, covariance = C)
  }
  proposal = paste0("mvnorm_rw([a, b], ", C_text, ", scale = 1.5)")
  run = flat_run(paste0("metropolis(", proposal, ", adapt = scaled_am(target = 0.3, kappa = 0.7, C = 0.9))"))
  expect_equal(value_ending(run, ".covariance[1,2]"), recursion(run$x, C, 0.9, 0.7)$covariance[1, 2], tolerance = 1e-8)
  expect_equal(value_ending(run, ".mean[2]"), unname(recursion(run$x, C, 0.9, 0.7)$mean[2]), tolerance = 1e-8)
  expect_equal(log(value_ending(run, ".scale")), log(1.5) + sum(gain(1:40, 0.9, 0.7)) * 0.7, tolerance = 1e-8)
  # am: the scale is 2.38^2/d
  run = flat_run(paste0("metropolis(", proposal, ", adapt = am())"))
  expect_equal(value_ending(run, ".scale"), 2.38^2 / 2, tolerance = 1e-8)
  expect_equal(value_ending(run, ".covariance[2,2]"), recursion(run$x, C)$covariance[2, 2], tolerance = 1e-8)
  # scale with Venter's gain: 20 pairs, each with a slope estimate of 0, so f in the denominator
  run = flat_run(paste0("metropolis(", proposal, ", adapt = scale(target = 0.3, gain = venter(c = 0.2, floor = 0.5)))"))
  expect_equal(log(value_ending(run, ".scale")), log(1.5) + sum(1 / (1:20 + 1)) * 0.7 / 0.5, tolerance = 1e-8)
  # componentwise_am: the element that moved
  run = flat_run(paste0("metropolis(componentwise_rw([a, b], ", C_text, "), adapt = componentwise_am(target = 0.3))"))
  moved = diff(run$x)[, 1] != 0
  expect_equal(log(value_ending(run, ".component_scale[1]")), sum(gain(1:40)[moved]) * 0.7, tolerance = 1e-8)
  # with moves drawn at random, a move adapts only when it is used
  run = flat_run(c("metropolis(norm_rw(a, 1), adapt = scale(target = 0.3))", "metropolis(norm_rw(b, 1))"), more = "weights = [0.9, 0.1]")
  uses = sum(diff(run$x)[, 1] != 0)
  expect_true((uses > 0) && (uses < 40))
  expect_equal(log(value_ending(run, ".scale")), sum(gain(seq_len(uses))) * 0.7, tolerance = 1e-8)
  # dual averaging of hmc's step (on the variables' own scale, where the target is flat)
  run = flat_run("metropolis_hastings(hmc([a, b], step = 0.1, steps = 2), transform = none, adapt = dual_averaging(find_step = false, until = iterations(1000)))", 10)
  h = 0
  average = 0
  for (n in 1:10)
  {
    h = (1 - 1 / (n + 10)) * h + (0.8 - 1) / (n + 10)
    step = log(10 * 0.1) - sqrt(n) / 0.05 * h
    average = n^(-0.75) * step + (1 - n^(-0.75)) * average
  }
  expect_equal(log(value_ending(run, ".step")), step, tolerance = 1e-8)
  expect_equal(log(value_ending(run, ".step_average")), average, tolerance = 1e-8)
  # am on hmc keeps the step, or with random_walk_step = true sets it to 2.38/sqrt(d)
  expect_warning(run <- flat_run("metropolis_hastings(hmc([a, b], step = 0.1, steps = 2), adapt = am())"), "learns the covariance only")
  expect_match(run$text, "it is the one given for the whole run", fixed = TRUE)
  expect_equal(value_ending(run, ".scale"), 0.1^2, tolerance = 1e-8)
  run = flat_run("metropolis_hastings(hmc([a, b], step = 0.1, steps = 2), adapt = am(random_walk_step = true))")
  expect_match(run$text, "\\varepsilon = 2.38 / \\sqrt{d}", fixed = TRUE)
  expect_equal(value_ending(run, ".scale"), 2.38^2 / 2, tolerance = 1e-8)
})

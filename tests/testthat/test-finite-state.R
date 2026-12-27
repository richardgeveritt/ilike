# (FS1, dev/algorithms/state-space.md FS) hidden Markov models with a finite
# state: transition x = categorical(matrix = P) and factor f = forward(inner),
# the exact likelihood by the forward algorithm, checked against the sum over
# every path written out in R.

fs_mu = c(-1, 0.5, 2)
fs_p0 = c(0.5, 0.3, 0.2)
fs_y = c(-1.2, -0.7, 0.4, 2.1, 1.8, 2.4)
fs_P = function(p) { m = matrix(p/2, 3, 3); diag(m) = 1 - p; m }

# log p(y | p), summing over all 3^T paths (log-sum-exp, so extreme data are exact too)
fs_brute = function(p, y) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(y))))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-length(x)], x[-1])])) + sum(dnorm(y, fs_mu[x], 1, log = TRUE)))
  m = max(l)
  m + log(sum(exp(l - m)))
}

# the example pair from inst/extdata, copied with other data, another transition or another factor
fs_files = function(y = fs_y, transition = NULL, factor = "forward(inner)", extra_cpp = NULL) {
  dir = tempfile("finite_state")
  dir.create(dir)
  inner = readLines(system.file("extdata", "lang_finite_state_inner.ilike", package = "ilike"))
  if (!is.null(transition))
    inner = sub("^  transition x = .*$", paste0("  transition x = ", transition), inner)
  if (!is.null(extra_cpp))
    inner = sub("^cpp \\{$", paste(c("cpp {", extra_cpp), collapse = "\n"), inner)
  writeLines(inner, file.path(dir, "lang_finite_state_inner.ilike"))
  outer = readLines(system.file("extdata", "lang_finite_state.ilike", package = "ilike"))
  outer = sub("^data \\{.*\\}$", paste0("data { y = [", paste(y, collapse = ", "), "] }"), outer)
  outer = sub("^  factor lik = .*$", paste0("  factor lik = ", factor), outer)
  writeLines(outer, file.path(dir, "lang_finite_state.ilike"))
  file.path(dir, "lang_finite_state.ilike")
}
fs_log = function(recipe, p) suppressMessages(ilike::evaluate_log(recipe, parameters = list(p = p)))

test_that("forward(inner) is the exact likelihood of a finite-state model (against every path)", {
  r = suppressMessages(ilike::compile(fs_files()))
  for (p in c(0.05, 0.3, 0.8))
    expect_equal(fs_log(r, p), fs_brute(p, fs_y), tolerance = 1e-10)
  # extreme observations: the terms are far below exp's range, the scaled recursion is still exact
  y = c(40, -35, 60, 55, -42, 38)
  expect_equal(fs_log(suppressMessages(ilike::compile(fs_files(y = y))), 0.3), fs_brute(0.3, y), tolerance = 1e-10)
  # a parameter outside the model's range makes an entry of P outside [0, 1]: the likelihood is zero (the prior is too)
  expect_equal(fs_log(r, 1.4), -Inf)
  # a transition written by the user, with the number of values given: the same value
  generic = fs_files(transition = "density(simulate = cpp::next_x, log = cpp::log_next_x)", factor = "forward(inner, states = 3)",
                     extra_cpp = c("Parameters next_x(RandomNumberGenerator &rng, const Parameters &parameters) {",
                                   "  return Parameters(\"x\", 1.0); }",
                                   "double log_next_x(const Parameters &proposed, const Parameters &parameters) {",
                                   "  double p = parameters[\"p\"][0];",
                                   "  return (proposed[\"x\"][0] == parameters[\"x\"][0]) ? std::log(1.0 - p) : std::log(p/2.0); }"))
  expect_equal(fs_log(suppressMessages(ilike::compile(generic)), 0.3), fs_brute(0.3, fs_y), tolerance = 1e-10)
  # the same inner file under a particle filter (the transition's draws): close to the exact value
  expect_equal(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(fs_files(factor = "pf(inner, particles = 5000)"))),
                                                    parameters = list(p = 0.3), seed = 1)),
               fs_brute(0.3, fs_y), tolerance = 0.01)
})

test_that("forward(inner) and categorical(matrix = P): refusals", {
  refused_at_run = function(f, message)
    expect_error(fs_log(suppressMessages(ilike::compile(f)), 0.3), message, fixed = TRUE)
  refused_at_run(fs_files(transition = "categorical(matrix = [[0.5, 0.4], [0.5, 0.5]])"), "row 1 of P sums to 0.900000")
  refused_at_run(fs_files(transition = "categorical(matrix = [[0.5, 0.5, 0]])"), "P is 1 x 3; it is square")
  refused_at_run(fs_files(factor = "forward(inner, states = 4)"), "states = 4, but the transition's matrix is 3 x 3")
  refused_at_run(fs_files(transition = "norm_rw(x, 1)"), "the number of values of x is not known")
  expect_error(suppressMessages(ilike::compile(fs_files(transition = "categorical(P = 1)"))), "categorical: no argument called P")
})

test_that("MCMC on p with forward(inner) gives the exact posterior", {
  skip_on_cran()
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  # the posterior of p under its uniform prior, by quadrature on the exact likelihood
  grid = seq(0.0005, 0.9995, by = 0.001)
  l = sapply(grid, fs_brute, y = fs_y)
  w = exp(l - max(l))
  w = w/sum(w)
  mean_exact = sum(w*grid)
  sd_exact = sqrt(sum(w*grid^2) - mean_exact^2)
  r = suppressMessages(ilike::compile(fs_files()))
  ilike::MCMC(r, results_name = "finite_state_output", seed = 1, initial_values = list(list(p = 0.5)))
  o = ilike::load_mcmc_output("finite_state_output")
  p = o$Value[o$ParameterName == "p" & o$Iteration > 1000]
  expect_equal(mean(p), mean_exact, tolerance = 0.05)
  expect_equal(sd(p), sd_exact, tolerance = 0.1)
})

# (FS2) the exact smoothing marginals p(x_t | y, p) and pairwise marginals
# p(x_t, x_{t+1} | y, p), by enumeration of the 3^T paths
fs_smoothing = function(p, y) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(y))))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-length(x)], x[-1])])) + sum(dnorm(y, fs_mu[x], 1, log = TRUE)))
  w = exp(l - max(l))
  w = w/sum(w)
  T = length(y)
  gamma = sapply(1:T, function(t) sapply(1:3, function(k) sum(w[paths[, t] == k])))          # 3 x T
  xi = lapply(seq_len(T - 1), function(t) outer(1:3, 1:3, Vectorize(function(i, j) sum(w[paths[, t] == i & paths[, t + 1] == j]))))
  list(gamma = gamma, xi = xi)
}
# the draws of x (one row per iteration) from an MCMC output
fs_paths = function(o, burn = 0) {
  d = o[o$ParameterName == "x" & o$Iteration > burn, ]
  matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = length(fs_y), byrow = TRUE)
}
fs_run = function(factor, moves, iterations, initial = list(p = 0.3)) {
  f = fs_files(factor = factor)
  outer = readLines(f)
  start = grep("^algorithm mcmc \\{", outer)
  outer = c(outer[1:start], moves, paste0("  termination = iterations(", iterations, ")"), "}")
  writeLines(outer, f)
  unlink("finite_state_output", recursive = TRUE)
  r = suppressMessages(ilike::compile(f))
  ilike::MCMC(r, results_name = "finite_state_output", seed = 1, initial_values = list(initial))
  o = ilike::load_mcmc_output("finite_state_output")
  attr(o, "recipe") = r
  o
}

test_that("sample_path(x) on forward(inner, path = x) draws paths from the exact smoothing distribution", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  # p is fixed (no move on it); every iteration is an independent exact draw of the path,
  # the chain started without x (its first path drawn by the factor)
  o = fs_run("forward(inner, path = x)", "  move s = sample_path(x)", 4000)
  x = fs_paths(o)
  expect_equal(nrow(x), 4000)
  expect_true(all(o$Value[o$ParameterName == "p"] == 0.3))
  exact = fs_smoothing(0.3, fs_y)
  for (t in 1:6)
    expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3)))/nrow(x) - exact$gamma[, t])), 0.03)
  for (t in 1:5)
    expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3), factor(x[, t + 1], levels = 1:3)))/nrow(x) -
                      as.numeric(exact$xi[[t]]))), 0.03)
  # the likelihood is p(y | p) whatever x is: the path is not read by the factor
  r = suppressMessages(ilike::compile(fs_files(factor = "forward(inner, path = x)")))
  expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(p = 0.3, x = matrix(c(1, 1, 1, 3, 3, 3), 6, 1)))),
               fs_brute(0.3, fs_y), tolerance = 1e-10)
})

test_that("ffbs(x) on ssm(inner, path = x): the refusals, and a short run that moves only x", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  refused = function(factor, move, message) {
    f = fs_files(factor = factor)
    outer = readLines(f)
    outer = sub("^  move m = .*$", paste0("  move m = ", move), outer)
    writeLines(outer, f)
    expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  }
  refused("forward(inner, path = x)", "ffbs(x)", "ffbs(x): no factor ssm(inner, path = x) holds the path x")
  refused("forward(inner)", "sample_path(x)", "forward(inner, path = x)")
  o = fs_run("ssm(inner, path = x)", "  move f = ffbs(x)", 200, list(p = 0.3, x = matrix(1, 6, 1)))
  x = fs_paths(o)
  expect_true(all(x %in% 1:3) && (nrow(x) == 200) && (length(unique(apply(x, 1, paste, collapse = ""))) > 5))
  expect_true(all(o$Value[o$ParameterName == "p"] == 0.3))
})

test_that("Gibbs with ffbs(x) and the collapsed chain with sample_path(x) give the exact joint posterior", {
  skip_on_cran()
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  # exact: p's posterior by quadrature, and p(x_t = k | y) = the smoothing marginals averaged over it
  grid = seq(0.0025, 0.9975, by = 0.005)
  l = sapply(grid, fs_brute, y = fs_y)
  w = exp(l - max(l))
  w = w/sum(w)
  mean_exact = sum(w*grid)
  sd_exact = sqrt(sum(w*grid^2) - mean_exact^2)
  gamma_exact = Reduce(`+`, Map(function(p, wk) wk*fs_smoothing(p, fs_y)$gamma, grid, w))
  check = function(o) {
    p = o$Value[o$ParameterName == "p" & o$Iteration > 1000]
    expect_equal(mean(p), mean_exact, tolerance = 0.05)
    expect_equal(sd(p), sd_exact, tolerance = 0.1)
    x = fs_paths(o, burn = 1000)
    for (t in 1:6)
      expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3)))/nrow(x) - gamma_exact[, t])), 0.03)
    # (FS3) the Rao-Blackwellised estimate: the exact smoothing at each stored p, averaged
    rb = suppressMessages(ilike::forward_backward(attr(o, "recipe"), results_directory = "finite_state_output", burn_in = 1000))
    expect_equal(rb$points, 19000)
    expect_lt(max(abs(t(rb$smoothing) - gamma_exact)), 0.01)
  }
  # Metropolis-within-Gibbs: p given x (the complete-data density), then x given p exactly
  check(fs_run("ssm(inner, path = x)", c("  move m = metropolis(unif_rw(p, 0.3))", "  move f = ffbs(x)"), 20000,
               list(p = 0.5, x = matrix(1, 6, 1))))
  # collapsed: p on the exact likelihood with x summed out, then x drawn given p
  check(fs_run("forward(inner, path = x)", c("  move m = metropolis(unif_rw(p, 0.3))", "  move s = sample_path(x)"), 20000,
               list(p = 0.5)))
})

# (FS3) the most probable path, by enumeration
fs_viterbi = function(p, y) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(y))))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-length(x)], x[-1])])) + sum(dnorm(y, fs_mu[x], 1, log = TRUE)))
  as.numeric(paths[which.max(l), ])
}

test_that("forward_backward(): filtering, smoothing, pairwise, Viterbi and the likelihood against enumeration", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  exact = fs_smoothing(0.3, fs_y)
  for (factor in c("forward(inner)", "ssm(inner, path = x)"))
  {
    r = suppressMessages(ilike::compile(fs_files(factor = factor)))
    at = if (factor == "forward(inner)") list(p = 0.3) else list(p = 0.3, x = rep(1, 6))
    fb = ilike::forward_backward(r, parameters = at, pairwise = TRUE)
    expect_equal(fb$log_likelihood, fs_brute(0.3, fs_y), tolerance = 1e-10)
    expect_equal(t(fb$smoothing), exact$gamma, tolerance = 1e-10)
    for (t in 1:5)
      expect_equal(fb$pairwise[, , t], exact$xi[[t]], tolerance = 1e-10)
    # filtering at t is the smoothing of the data up to t
    for (t in 1:6)
      expect_equal(fb$filtering[t, ], fs_smoothing(0.3, fs_y[1:t])$gamma[, t], tolerance = 1e-10)
    expect_equal(fb$viterbi, fs_viterbi(0.3, fs_y))
  }
  # extreme observations, and a p making the chain sticky
  y = c(40, -35, 60, 55, -42, 38)
  fb = ilike::forward_backward(suppressMessages(ilike::compile(fs_files(y = y))), parameters = list(p = 0.05))
  expect_equal(t(fb$smoothing), fs_smoothing(0.05, y)$gamma, tolerance = 1e-10)
  expect_equal(fb$viterbi, fs_viterbi(0.05, y))
  # an MCMC run: the average of each stored point's smoothing
  o = fs_run("forward(inner)", "  move m = metropolis(unif_rw(p, 0.3))", 200, list(p = 0.5))
  rb = ilike::forward_backward(attr(o, "recipe"), results_directory = "finite_state_output", burn_in = 100)
  p = o$Value[o$ParameterName == "p" & o$Iteration > 100]
  expect_equal(rb$points, 100)
  expect_equal(rb$smoothing, Reduce(`+`, lapply(p, function(v) t(fs_smoothing(v, fs_y)$gamma)))/100, tolerance = 1e-10)
  expect_error(ilike::forward_backward(attr(o, "recipe")), "give either parameters (one point) or results_directory (an MCMC run)", fixed = TRUE)
})

# (FS4) the gradient by Fisher's identity. The emission is written as a
# template (gradient = autodiff); with mu_parameter its means are the
# parameter mu, else the numbers (-1, 0.5, 2).
fs_gradient_files = function(mu_parameter, moves = "  move m = metropolis(unif_rw(p, 0.3))", iterations = 200) {
  dir = tempfile("finite_state_gradient")
  dir.create(dir)
  mean_of = if (mu_parameter) "parameters[\"mu\"][x - 1]" else "T(means[x - 1])"
  writeLines(c("model {",
               "  x ~ categorical([0.5, 0.3, 0.2])",
               "  transition x = categorical(matrix = [[1 - p, p / 2, p / 2], [p / 2, 1 - p, p / 2], [p / 2, p / 2, 1 - p]])",
               "  factor obs = density(log = cpp::log_emission, gradient = autodiff)",
               "  time = ssm(i, 0, 5, t, 0, dt, 1, 1)", "}",
               "cpp {",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)",
               "{",
               "  const double means[3] = {-1.0, 0.5, 2.0};",
               "  const int x = int(value_of(parameters[\"x\"][0]));",
               paste0("  return dnorm(data[\"y\"][0], ", mean_of, ", 1.0);"),
               "}", "}"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(fs_y, collapse = ", "), "] }"), "model {",
               "  p ~ unif(0, 1)", if (mu_parameter) "  for (k in 1:3) mu[k] ~ norm(0, 3)",
               "  factor lik = forward(inner)", "}", "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
# log p(y | p, mu) by enumeration, for any means
fs_brute_mu = function(p, mu, y = fs_y) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(y))))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-length(x)], x[-1])])) + sum(dnorm(y, mu[x], 1, log = TRUE)))
  m = max(l)
  m + log(sum(exp(l - m)))
}

test_that("forward(inner): the exact gradient in the transition's and the measurements' parameters (Fisher's identity)", {
  r = suppressMessages(ilike::compile(fs_gradient_files(TRUE)))
  p = 0.3; mu = c(-0.8, 0.4, 1.7); h = 1e-5
  at = list(p = p, mu = mu)
  # the likelihood's gradient: the whole target's, less the priors' (uniform: zero; normal: -mu/9)
  g_p = ilike:::evaluate_gradient_log(r, at, "p")
  g_mu = as.vector(ilike:::evaluate_gradient_log(r, at, "mu")) + mu/9
  expect_equal(as.numeric(g_p), (fs_brute_mu(p + h, mu) - fs_brute_mu(p - h, mu))/(2*h), tolerance = 1e-6)
  for (k in 1:3)
  {
    e = replace(numeric(3), k, h)
    expect_equal(g_mu[k], (fs_brute_mu(p, mu + e) - fs_brute_mu(p, mu - e))/(2*h), tolerance = 1e-6)
  }
  # outside the parameters' range: zero (the point's likelihood is zero)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 1.3, mu = mu), "p")), 0)
  # a measurement with no exact gradient: refused, naming it
  expect_error(ilike:::evaluate_gradient_log(suppressMessages(ilike::compile(fs_files())), list(p = 0.3), "p"),
               "a measurement (factor 2 of the inner model) has no exact gradient", fixed = TRUE)
})

test_that("MALA on p with forward(inner)'s gradient gives the exact posterior", {
  skip_on_cran()
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  grid = seq(0.0005, 0.9995, by = 0.001)
  l = sapply(grid, fs_brute, y = fs_y)
  w = exp(l - max(l))
  w = w/sum(w)
  mean_exact = sum(w*grid)
  sd_exact = sqrt(sum(w*grid^2) - mean_exact^2)
  f = fs_gradient_files(FALSE, "  move m = metropolis_hastings(langevin(p, 0.05, 1))", 10000)
  unlink("finite_state_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "finite_state_output", seed = 1, initial_values = list(list(p = 0.5)))
  o = ilike::load_mcmc_output("finite_state_output")
  p = o$Value[o$ParameterName == "p" & o$Iteration > 1000]
  expect_equal(mean(p), mean_exact, tolerance = 0.05)
  expect_equal(sd(p), sd_exact, tolerance = 0.1)
})

# (FS5) the same model written as model statements: the state summed out by
# integrate x with forward, or drawn by ffbs(x), with no inner file
fs_statements = function(path_line = "  integrate x with forward", moves = "  move m = metropolis(unif_rw(p, 0.3))",
                         iterations = 200, first = "x[1] ~ categorical([0.5, 0.3, 0.2])") {
  f = tempfile("finite_state_statements", fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(fs_y, collapse = ", "), "]; mu = [-1, 0.5, 2]; I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }"),
               "model {", "  p ~ unif(0, 1)",
               "  for (k in 1:3) P[k, ] <- p / 2 + (1 - 1.5 * p) * I3[k, ]",
               paste0("  ", first),
               "  for (t in 2:6) x[t] ~ categorical(P[x[t - 1], ])",
               "  for (t in 1:6) y[t] ~ norm(mu[x[t]], 1)",
               path_line, "}",
               "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
fs_statements_run = function(f, initial) {
  unlink("finite_state_output", recursive = TRUE)
  r = suppressMessages(ilike::compile(f))
  ilike::MCMC(r, results_name = "finite_state_output", seed = 1, initial_values = list(initial))
  ilike::load_mcmc_output("finite_state_output")
}

test_that("integrate x with forward and ffbs(x) on model statements: the likelihood, the paths, the gradient, the refusals", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(fs_statements()))
  for (p in c(0.05, 0.3, 0.8))
    expect_equal(fs_log(r, p), fs_brute(p, fs_y), tolerance = 1e-10)
  # the gradient in p through the generated transition categorical(P[x[t - 1], ]), P a node written by rows (Fisher's identity)
  h = 1e-5
  for (p in c(0.1, 0.3, 0.6))
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = p), "p")),
                 (fs_brute(p + h, fs_y) - fs_brute(p - h, fs_y))/(2*h), tolerance = 1e-6)
  exact = fs_smoothing(0.3, fs_y)
  # the path drawn after summing it out: sample_path(x); p fixed
  x = fs_paths(fs_statements_run(fs_statements(moves = "  move s = sample_path(x)", iterations = 4000), list(p = 0.3)))
  for (t in 1:6)
    expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3)))/nrow(x) - exact$gamma[, t])), 0.03)
  # the Gibbs step on the statements: ffbs(x), x a parameter of the model
  x = fs_paths(fs_statements_run(fs_statements(path_line = NULL, moves = "  move f = ffbs(x)", iterations = 4000),
                                 list(p = 0.3, x = rep(1, 6))))
  for (t in 1:6)
    expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3)))/nrow(x) - exact$gamma[, t])), 0.03)
  # forward_backward on the statements' factor
  expect_equal(t(ilike::forward_backward(r, parameters = list(p = 0.3))$smoothing), exact$gamma, tolerance = 1e-10)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(fs_statements(first = "x[1] ~ norm(0, 1)"), "integrate x with forward: the first state is x[1] ~ categorical(p)")
  refused(fs_statements(first = "x[1] ~ categorical(q)"), "the number of values K must be known when compiling")
  refused(fs_statements(moves = "  move f = ffbs(x)"), "integrate x with forward sums x out, so a move on it (ffbs(x, …)) is not available")
})

test_that("MALA on p with x summed out by integrate x with forward gives the exact posterior", {
  skip_on_cran()
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  grid = seq(0.0005, 0.9995, by = 0.001)
  l = sapply(grid, fs_brute, y = fs_y)
  w = exp(l - max(l))
  w = w/sum(w)
  mean_exact = sum(w*grid)
  sd_exact = sqrt(sum(w*grid^2) - mean_exact^2)
  o = fs_statements_run(fs_statements(moves = "  move m = metropolis_hastings(langevin(p, 0.05, 1))", iterations = 10000), list(p = 0.5))
  p = o$Value[o$ParameterName == "p" & o$Iteration > 1000]
  expect_equal(mean(p), mean_exact, tolerance = 0.05)
  expect_equal(sd(p), sd_exact, tolerance = 0.1)
})

# (FS5 b) integrate z with enumeration: independent allocations of a mixture,
# each summed over its K values (the forward algorithm on a chain whose
# transition does not read the previous value)
mx_y = c(-1.4, 0.2, 2.3, -0.8, 1.9, 0.6)
mx_files = function(lines = c("  w ~ dirichlet([1, 1, 1])", "  for (k in 1:3) mu[k] ~ norm(0, 3)",
                              "  for (i in 1:6) z[i] ~ categorical(w)", "  for (i in 1:6) y[i] ~ norm(mu[z[i]], 1)"),
                    integrate = "  integrate z with enumeration", moves = "  move m = metropolis(norm_rw(mu, 0.3))", iterations = 200,
                    data = paste0("y = [", paste(mx_y, collapse = ", "), "]")) {
  f = tempfile("mixture", fileext = ".ilike")
  writeLines(c(paste0("data { ", data, " }"), "model {", lines, integrate, "}",
               "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
# phi[i, k] = N(y_i; mu_k, 1)
mx_phi = function(mu, y = mx_y) outer(y, mu, function(a, b) dnorm(a, b, 1))

test_that("integrate z with enumeration: a mixture's likelihood, gradients, allocations and refusals", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(mx_files()))
  w = c(0.2, 0.5, 0.3); mu = c(-1, 0.5, 2)
  phi = mx_phi(mu)
  exact = sum(log(phi %*% w)) + log(2) + sum(dnorm(mu, 0, 3, log = TRUE))
  expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(w = w, mu = mu))), exact, tolerance = 1e-10)
  # gradients: in w (the dirichlet(1, 1, 1) prior adds nothing), sum_i phi[i, k] / (phi w)_i - 6 (w is divided by its sum, 1 here); in mu, through the measurements
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, list(w = w, mu = mu), "w")), as.vector(colSums(phi/as.vector(phi %*% w))) - 6,
               tolerance = 1e-8)
  responsibility = sweep(phi, 2, w, "*")
  responsibility = responsibility/rowSums(responsibility)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, list(w = w, mu = mu), "mu")),
               as.vector(colSums(responsibility*outer(mx_y, mu, "-"))) - mu/9, tolerance = 1e-8)
  # the posterior allocation probabilities p(z_i = k | y), exactly
  expect_equal(ilike::forward_backward(r, parameters = list(w = w, mu = mu))$smoothing, responsibility, tolerance = 1e-10)
  # drawn exactly by sample_path(z), w and mu fixed (no moves on them)
  unlink("finite_state_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(mx_files(moves = "  move s = sample_path(z)", iterations = 4000))),
              results_name = "finite_state_output", seed = 1, initial_values = list(list(w = w, mu = mu)))
  o = ilike::load_mcmc_output("finite_state_output")
  d = o[o$ParameterName == "z", ]
  z = matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = 6, byrow = TRUE)
  frequencies = t(sapply(1:6, function(i) as.numeric(table(factor(z[, i], levels = 1:3)))/nrow(z)))
  expect_lt(max(abs(frequencies - responsibility)), 0.03)
  # weights given as data: K from their length
  rd = suppressMessages(ilike::compile(mx_files(lines = c("  for (k in 1:3) mu[k] ~ norm(0, 3)", "  for (i in 1:6) z[i] ~ categorical(wd)",
                                                          "  for (i in 1:6) y[i] ~ norm(mu[z[i]], 1)"),
                                                data = paste0("y = [", paste(mx_y, collapse = ", "), "]; wd = [0.2, 0.5, 0.3]"))))
  expect_equal(suppressMessages(ilike::evaluate_log(rd, parameters = list(mu = mu))), sum(log(phi %*% w)) + sum(dnorm(mu, 0, 3, log = TRUE)),
               tolerance = 1e-10)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(mx_files(lines = c("  w ~ dirichlet([1, 1, 1])", "  for (k in 1:3) mu[k] ~ norm(0, 3)", "  z[1] ~ categorical(w)",
                             "  for (i in 2:6) z[i] ~ categorical(w)", "  for (i in 1:6) y[i] ~ norm(mu[z[i]], 1)")),
          "integrate z with enumeration: z has one statement, for (i in 1:n) z[i] ~ categorical(q)")
  refused(mx_files(lines = c("  for (k in 1:3) mu[k] ~ norm(0, 3)", "  for (i in 1:6) z[i] ~ norm(0, 1)",
                             "  for (i in 1:6) y[i] ~ norm(mu[1] + z[i], 1)")),
          "integrate z with enumeration: z has one statement, for (i in 1:n) z[i] ~ categorical(q) with n ≥ 2")
})

# (C3030) the number of values from weights written as expressions
test_that("integrate z with enumeration: weights written with their elements, as a node, and as rows", {
  W = rbind(c(0.2, 0.5, 0.3), c(0.1, 0.1, 0.8), c(0.3, 0.3, 0.4), c(0.6, 0.2, 0.2), c(0.25, 0.25, 0.5), c(0.4, 0.5, 0.1))
  x = c(0.1, 0.9, 0.3, 0.6, 0.2, 0.8); g = c(1, 2, 1, 2, 2, 1)
  data = paste0("y = [", paste(mx_y, collapse = ", "), "]; x = [", paste(x, collapse = ", "), "]; g = [", paste(g, collapse = ", "), "]; W = [",
                paste(apply(W, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  check = function(K, weights, prior, parameters, w, log_prior)
  {
    r = suppressMessages(ilike::compile(mx_files(lines = c(prior, paste0("  for (k in 1:", K, ") mu[k] ~ norm(0, 3)"), paste0("  for (i in 1:6) z[i] ~ categorical(", weights, ")"),
                                                           "  for (i in 1:6) y[i] ~ norm(mu[z[i]], 1)"), data = data)))
    mu = c(-1, 2, 0.5)[1:K]
    p = c(parameters, list(mu = mu))
    terms = mx_phi(mu)*w
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = p)), sum(log(rowSums(terms))) + sum(dnorm(mu, 0, 3, log = TRUE)) + log_prior, tolerance = 1e-10)
    # (no numerical derivative on rows that sum to 1)
    error = ilike::check_gradient(r, p)$error
    expect_lt(max(abs(error), na.rm = TRUE), 1e-6)
    expect_equal(ilike::forward_backward(r, parameters = p)$smoothing, terms/rowSums(terms), tolerance = 1e-10)
  }
  beta = "  theta ~ beta(2, 2)"
  prior = dbeta(0.3, 2, 2, log = TRUE)
  check(2, "[theta, 1 - theta]", beta, list(theta = 0.3), matrix(c(0.3, 0.7), 6, 2, byrow = TRUE), prior)
  check(2, "[theta * x[i], 1 - theta * x[i]]", beta, list(theta = 0.3), cbind(0.3*x, 1 - 0.3*x), prior)
  e = c(0.1, -0.4, 0.6)
  check(3, "q", c("  for (k in 1:3) e[k] ~ norm(0, 1)", "  for (k in 1:3) q[k] <- exp(e[k]) / (exp(e[1]) + exp(e[2]) + exp(e[3]))"), list(e = e),
        matrix(exp(e)/sum(exp(e)), 6, 3, byrow = TRUE), sum(dnorm(e, log = TRUE)))
  check(3, "W[i, ]", character(0), list(), W, 0)
  rows = rbind(c(0.2, 0.3, 0.5), c(0.6, 0.1, 0.3))
  check(3, "p[g[i], ]", "  for (h in 1:2) p[h, ] ~ dirichlet([1, 1, 1])", list(p = rows), rows[g, ], 2*log(2))
  expect_error(suppressMessages(ilike::compile(mx_files(lines = c("  for (k in 1:2) e[k] ~ unif(0, 1)", "  for (i in 1:6) z[i] ~ categorical(e)", "  for (i in 1:6) y[i] ~ norm(z[i], 1)")))),
               "the number of values K must be known when compiling", fixed = TRUE)
})

# (C3060) the sum is one generated function when every statement reading z reads
# it directly (several, with loops of their own and other names for the index),
# in a loop over z's values when there are many; otherwise the filter does it
test_that("integrate z with enumeration: several statements reading z, many values, and what the filter still does", {
  set.seed(1)
  n = 8
  y = round(rnorm(n), 2); k = rpois(n, 2); u = round(runif(n, 0.1, 0.9), 2); X = matrix(round(rnorm(2*n), 2), n)
  vector = function(v) paste0("[", paste(v, collapse = ", "), "]")
  data = paste0("y = ", vector(y), "; k = ", vector(k), "; u = ", vector(u), "; X = ", vector(apply(X, 1, vector)))
  check = function(lines, p, terms, prior)
  {
    r = suppressMessages(ilike::compile(mx_files(lines = lines, moves = "  move s = sample_path(z)", data = data)))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = p)), sum(log(rowSums(exp(terms)))) + prior, tolerance = 1e-10)
    expect_lt(max(abs(ilike::check_gradient(r, p)$error), na.rm = TRUE), 1e-6)
    expect_equal(ilike::forward_backward(r, parameters = p)$smoothing, exp(terms)/rowSums(exp(terms)), tolerance = 1e-10)
  }
  two = c("  theta ~ beta(2, 2)", "  for (h in 1:2) for (d in 1:2) m[h, d] ~ norm(0, 1)", "  for (i in 1:8) z[i] ~ categorical([theta * u[i], 1 - theta * u[i]])")
  p = list(theta = 0.3, m = rbind(c(-0.5, 0.8), c(0.4, 1.1)))
  prior = dbeta(0.3, 2, 2, log = TRUE) + sum(dnorm(p$m, log = TRUE))
  w = log(cbind(0.3*u, 1 - 0.3*u))
  counts = sapply(1:2, function(h) dpois(k, exp(p$m[h, 1])*u, log = TRUE))
  rows = sapply(1:2, function(h) dnorm(X[, 1], p$m[h, 1], h, log = TRUE) + dnorm(X[, 2], p$m[h, 2], h, log = TRUE))
  check(c(two, "  for (j in 1:8) k[j] ~ pois(exp(m[z[j], 1]) * u[j])", "  for (i in 1:8) for (d in 1:2) X[i, d] ~ norm(m[z[i], d], ifelse(z[i] == 1, 1, 2))"), p, w + counts + rows, prior)
  # 8 values, with Dirichlet weights
  q = list(w = (1:8)/36, m = seq(-2, 2, length.out = 8))
  check(c("  w ~ dirichlet([1, 1, 1, 1, 1, 1, 1, 1])", "  for (h in 1:8) m[h] ~ norm(0, 1)", "  for (i in 1:8) z[i] ~ categorical(w)", "  for (i in 1:8) y[i] ~ t(4, m[z[i]], 1)"), q,
        outer(y, q$m, function(a, b) dt(a - b, 4, log = TRUE)) + rep(log(q$w), each = n), lgamma(8) + sum(dnorm(q$m, log = TRUE)))
  # a distribution of a vector
  S = rbind(c(2, 0.5), c(0.5, 1))
  normal = sapply(1:2, function(h) apply(X, 1, function(x) -log(2*pi) - log(det(S))/2 - sum((x - p$m[h, ])*solve(S, x - p$m[h, ]))/2))
  check(c(two, "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], [[2, 0.5], [0.5, 1]])"), p, w + normal, prior)
  # the filter: z read through a node, a statement on some of the elements
  through = sapply(1:2, function(h) dnorm(y, 2*p$m[h, 1], 1, log = TRUE))
  check(c(two, "  for (i in 1:8) c[i] <- 2 * m[z[i], 1]", "  for (i in 1:8) y[i] ~ norm(c[i], 1)"), p, w + through, prior)
  through[1:2, ] = 0
  check(c(two, "  for (i in 3:8) y[i] ~ norm(2 * m[z[i], 1], 1)"), p, w + through, prior)
})

# (C3070) against the filter, which evaluates it when the generated functions are taken out of the recipe
test_that("integrate z with enumeration: mixtures of every distribution of a vector", {
  set.seed(1)
  n = 8
  matrix_text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  U = matrix(rgamma(3*n, 2), n); U = round(U/rowSums(U), 3); U[, 3] = 1 - U[, 1] - U[, 2]
  data = paste0("X = ", matrix_text(matrix(round(rnorm(2*n), 2), n)), "; U = ", matrix_text(U), "; N = ", matrix_text(t(rmultinom(n, 5, c(0.2, 0.3, 0.5)))),
                "; y = [", paste(sample(3, n, TRUE), collapse = ", "), "]")
  check = function(lines, p, weights = "[theta, 1 - theta]", prior = "  theta ~ beta(2, 2)")
  {
    r = suppressMessages(ilike::compile(mx_files(lines = c(prior, lines[-length(lines)], paste0("  for (i in 1:8) z[i] ~ categorical(", weights, ")"), lines[length(lines)]),
                                                 moves = "  move s = sample_path(z)", data = data)))
    filter = r
    k = which(vapply(r$factor, function(f) !is.null(f$algorithmic_likelihood), logical(1)))
    expect_false(is.null(r$factor[[k]]$algorithmic_likelihood$parameters$sum_value_gradients))
    for (e in c("sum", "sum_gradients", "sum_value_gradients"))
      filter$factor[[k]]$algorithmic_likelihood$parameters[[e]] = NULL
    if (is.null(p$w)) p$theta = 0.3
    expect_equal(ilike::evaluate_log(r, parameters = p), ilike::evaluate_log(filter, parameters = p), tolerance = 1e-12)
    for (v in names(p))
      expect_equal(ilike:::evaluate_gradient_log(r, p, v), ilike:::evaluate_gradient_log(filter, p, v), tolerance = 1e-10)
  }
  m = rbind(c(1, 2), c(0.5, 1.2)); S = rbind(c(1.5, 0.3), c(0.3, 0.8)); q = rbind(c(0.2, 0.3, 0.5), c(0.6, 0.1, 0.3))
  means = "  for (h in 1:2) for (d in 1:2) m[h, d] ~ norm(0, 1)"
  covariance = "  S ~ invwishart(5, [[2, 0.5], [0.5, 1]])"
  rows = "  for (h in 1:2) q[h, ] ~ dirichlet([1, 1, 1])"
  check(c(means, covariance, "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], S)"), list(m = m, S = S))
  check(c(means, "  for (h in 1:2) s[h] ~ gamma(2, 1)", "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], [[s[z[i]]^2, 0.3 * s[z[i]]], [0.3 * s[z[i]], 1]])"), list(m = m, s = c(1.2, 0.7)))
  check(c(means, covariance, "  for (i in 1:8) X[i, ] ~ mvt(4, m[z[i], ], S)"), list(m = m, S = S))
  # (C3100: the covariance inverted once for each value, unless it changes with i)
  check(c(means, "  for (h in 1:2) s[h] ~ gamma(2, 1)", "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], [[s[z[i]] + y[i], 0.2], [0.2, 1]])"), list(m = m, s = c(1.2, 0.7)))
  check(c(means, "  for (h in 1:2) s[h] ~ gamma(2, 1)", "  for (i in 1:8) X[i, ] ~ mvt(5, m[z[i], ], [[s[z[i]], 0.2], [0.2, 1]])"), list(m = m, s = c(1.2, 0.7)))
  # (not positive definite for the second value: only the first counts)
  check(c(means, "  for (h in 1:2) s[h] ~ gamma(2, 1)", "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], [[s[z[i]], 0.9], [0.9, 1]])"), list(m = m, s = c(1.2, 0.7)))
  check(c("  for (h in 1:2) for (d in 1:3) a[h, d] ~ gamma(2, 1)", "  for (i in 1:8) U[i, ] ~ dirichlet(a[z[i], ])"), list(a = rbind(c(1, 2, 1.5), c(3, 0.7, 1))))
  check(c(rows, "  for (i in 1:8) N[i, ] ~ multinom(5, q[z[i], ])"), list(q = q))
  check(c(rows, "  for (i in 1:8) y[i] ~ categorical(q[z[i], ])"), list(q = q))
  # many values, in a loop, each with its scale
  check(c("  for (h in 1:7) for (d in 1:2) m[h, d] ~ norm(0, 1)", "  for (h in 1:7) s[h] ~ gamma(2, 1)", "  for (i in 1:8) X[i, ] ~ mvnorm(m[z[i], ], [[s[z[i]], 0.2], [0.2, 1]])"),
        list(w = (1:7)/28, m = matrix(seq(-2, 2, length.out = 14), 7), s = (3:9)/5), weights = "w", prior = "  w ~ dirichlet([1, 1, 1, 1, 1, 1, 1])")
})

test_that("MALA with a mixture's allocations summed out by integrate z with enumeration gives the exact posterior", {
  skip_on_cran()
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  # the components' means c + a, a shift a ~ N(0, 3^2), weights (0.3, 0.7), c = (-1, 2): a's posterior by quadrature
  c0 = c(-1, 2); w = c(0.3, 0.7)
  grid = seq(-6, 6, by = 0.001)
  l = sapply(grid, function(a) sum(log(mx_phi(c0 + a) %*% w)) + dnorm(a, 0, 3, log = TRUE))
  pw = exp(l - max(l))
  pw = pw/sum(pw)
  mean_exact = sum(pw*grid)
  sd_exact = sqrt(sum(pw*grid^2) - mean_exact^2)
  f = mx_files(lines = c("  a ~ norm(0, 3)", "  for (i in 1:6) z[i] ~ categorical([0.3, 0.7])", "  for (i in 1:6) y[i] ~ norm(c0[z[i]] + a, 1)"),
               moves = "  move m = metropolis_hastings(langevin(a, 0.3, 1))", iterations = 10000,
               data = paste0("y = [", paste(mx_y, collapse = ", "), "]; c0 = [-1, 2]"))
  unlink("finite_state_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "finite_state_output", seed = 1, initial_values = list(list(a = 0)))
  o = ilike::load_mcmc_output("finite_state_output")
  a = o$Value[o$ParameterName == "a" & o$Iteration > 1000]
  expect_lt(abs(mean(a) - mean_exact), 0.1*sd_exact)
  expect_equal(sd(a), sd_exact, tolerance = 0.1)
})

# (FS6-A) the maximum likelihood estimate: lbfgs on the exact likelihood with
# its exact gradient (Fisher's identity), against a numerical maximum of the
# log-likelihood enumerated in R, from the same start
test_that("maximise() with lbfgs on forward(inner) finds the maximum likelihood estimate", {
  f = fs_gradient_files(TRUE, c("  move a = lbfgs(p, factors = [lik])", "  move b = lbfgs(mu, factors = [lik])"), 200)
  r = suppressMessages(ilike::compile(f))
  # (no Hessian for standard errors: second derivatives of forward(inner) are not written yet)
  expect_warning(m <- suppressMessages(ilike::maximise(r, algorithm = "mcmc", initial_values = list(list(p = 0.3, mu = c(-1, 0.5, 2))))),
                 "maximise: no Hessian", fixed = TRUE)
  found = m$optimum[[1]]
  # R: BFGS on (logit p, mu)
  negative = function(v) -fs_brute_mu(plogis(v[1]), v[2:4])
  best = optim(c(qlogis(0.3), -1, 0.5, 2), negative, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(fs_brute_mu(found$p, found$mu), -best$value, tolerance = 1e-8)
  expect_equal(found$p, plogis(best$par[1]), tolerance = 1e-3)
  expect_equal(found$mu, best$par[2:4], tolerance = 1e-3)
})

# (FS7) the exact Hessian of forward(inner) by Louis' identity. P nonlinear in
# p (staying with probability 1 - p^2), as an expression or as a C++ template;
# the emission a template with second_gradient = autodiff, its means mu.
fs_hessian_files = function(template_P) {
  dir = tempfile("finite_state_hessian")
  dir.create(dir)
  transition = if (template_P) "  transition x = categorical(matrix = cpp::P)" else
    "  transition x = categorical(matrix = [[1 - p * p, p * p / 2, p * p / 2], [p * p / 2, 1 - p * p, p * p / 2], [p * p / 2, p * p / 2, 1 - p * p]])"
  writeLines(c("model {", "  x ~ categorical([0.5, 0.3, 0.2])", transition,
               "  factor obs = density(log = cpp::log_emission, gradient = autodiff, second_gradient = autodiff)",
               "  time = ssm(i, 0, 5, t, 0, dt, 1, 1)", "}", "cpp {",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)",
               "{", "  const int x = int(value_of(parameters[\"x\"][0]));", "  return dnorm(data[\"y\"][0], parameters[\"mu\"][x - 1], 1.0);", "}",
               "template <class T> MatrixT<T> P(const ParametersT<T> &parameters)",
               "{", "  MatrixT<T> m(3, 3); T q = parameters[\"p\"][0]*parameters[\"p\"][0];",
               "  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m(i, j) = (i == j) ? T(1.0) - q : q/2.0;", "  return m;", "}", "}"),
             file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(fs_y, collapse = ", "), "] }"), "model {",
               "  p ~ unif(0, 1)", "  for (k in 1:3) mu[k] ~ norm(0, 3)", "  factor lik = forward(inner)", "}",
               "algorithm ml {", "  move a = lbfgs(p, factors = [lik])", "  move b = lbfgs(mu, factors = [lik])", "  termination = iterations(200)", "}"), f)
  f
}
# log p(y | p, mu) with P staying with probability 1 - p^2
fs_brute_squared = function(v) {
  q = v[1]^2
  paths = as.matrix(expand.grid(rep(list(1:3), length(fs_y))))
  P = matrix(q/2, 3, 3); diag(P) = 1 - q
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-length(x)], x[-1])])) + sum(dnorm(fs_y, v[2:4][x], 1, log = TRUE)))
  m = max(l)
  m + log(sum(exp(l - m)))
}
fs_numerical_hessian = function(f, v, h = 1e-4) {
  d = length(v)
  H = matrix(0, d, d)
  for (a in 1:d) for (b in 1:d)
  {
    ea = replace(numeric(d), a, h); eb = replace(numeric(d), b, h)
    H[a, b] = (f(v + ea + eb) - f(v + ea - eb) - f(v - ea + eb) + f(v - ea - eb))/(4*h^2)
  }
  H
}

test_that("forward(inner): the exact Hessian by Louis' identity (P an expression or a template), and standard errors from maximise()", {
  v = c(0.5, -0.8, 0.4, 1.7)
  exact = fs_numerical_hessian(fs_brute_squared, v) + diag(c(0, rep(-1/9, 3)))
  for (template_P in c(FALSE, TRUE))
  {
    r = suppressMessages(ilike::compile(fs_hessian_files(template_P)))
    H = ilike:::evaluate_hessian_log(r, parameters = list(p = v[1], mu = v[2:4]), variables = c("p", "mu"))
    expect_equal(unname(as.matrix(H)), exact, tolerance = 1e-5)
  }
  # the optimum's Hessian and standard errors (no warning now)
  m = suppressMessages(ilike::maximise(r, algorithm = "ml", initial_values = list(list(p = 0.5, mu = c(-1, 0.5, 2)))))
  found = m$optimum[[1]]
  at = c(found$p, found$mu)
  expect_equal(unname(as.matrix(m$hessian)), fs_numerical_hessian(fs_brute_squared, at), tolerance = 1e-4)
})

# (FS follow-ups) ssm(inner, path = x) builds its filter without the particle
# filter's notes; dirichlet's concentrations and multinom's probabilities
# written as expressions have exact gradients (passed back as categorical's are)
test_that("follow-ups: no filter notes from ssm(inner, path = x); gradients of dirichlet and multinom through expressions", {
  r = suppressMessages(ilike::compile(fs_files(factor = "ssm(inner, path = x)")))
  expect_no_message(ilike::evaluate_log(r, parameters = list(p = 0.3, x = matrix(c(1, 1, 2, 3, 3, 3), 6, 1))))
  f = tempfile("expression_gradients", fileext = ".ilike")
  writeLines(c("data { n = [3, 5, 2] }", "model {", "  a ~ gamma(2, 1)", "  q ~ beta(2, 2)",
               "  w ~ dirichlet([a, 2 * a, 1])", "  n ~ multinom(10, [q * w[1], q * w[2], 1 - q * w[1] - q * w[2]])", "}"), f)
  rg = suppressMessages(ilike::compile(f))
  at = list(a = 1.3, q = 0.6, w = c(0.2, 0.5, 0.3))
  logp = function(a, q, w) {
    alpha = c(a, 2*a, 1); pr = c(q*w[1], q*w[2], 1 - q*w[1] - q*w[2])
    dgamma(a, 2, 1, log = TRUE) + dbeta(q, 2, 2, log = TRUE) + lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1)*log(w)) +
      dmultinom(c(3, 5, 2), 10, pr, log = TRUE)
  }
  h = 1e-6
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(rg, at, "a")),
               (logp(1.3 + h, 0.6, at$w) - logp(1.3 - h, 0.6, at$w))/(2*h), tolerance = 1e-6)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(rg, at, "q")),
               (logp(1.3, 0.6 + h, at$w) - logp(1.3, 0.6 - h, at$w))/(2*h), tolerance = 1e-6)
})

# (FS8) measurements reading the previous state: y_t ~ N(mu[x_t] + 0.5 mu[x_{t-1}], 1) for t >= 2
fs_lagged_files = function(path_line = "  integrate x with forward", moves = "  move m = metropolis(unif_rw(p, 0.3))", iterations = 200) {
  f = tempfile("finite_state_lagged", fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(fs_y, collapse = ", "), "]; mu = [-1, 0.5, 2]; I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }"),
               "model {", "  p ~ unif(0, 1)", "  for (k in 1:3) P[k, ] <- p / 2 + (1 - 1.5 * p) * I3[k, ]",
               "  x[1] ~ categorical([0.5, 0.3, 0.2])", "  for (t in 2:6) x[t] ~ categorical(P[x[t - 1], ])",
               "  for (t in 1:1) y[t] ~ norm(mu[x[t]], 1)", "  for (t in 2:6) y[t] ~ norm(mu[x[t]] + 0.5 * mu[x[t - 1]], 1)",
               path_line, "}", "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
fs_lagged_paths = function(p) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(fs_y))))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-6], x[-1])])) + dnorm(fs_y[1], fs_mu[x[1]], 1, log = TRUE) +
                                 sum(dnorm(fs_y[-1], fs_mu[x[-1]] + 0.5*fs_mu[x[-6]], 1, log = TRUE)))
  list(paths = paths, l = l)
}
fs_lagged_brute = function(p) { e = fs_lagged_paths(p); m = max(e$l); m + log(sum(exp(e$l - m))) }

test_that("forward on statements with a measurement reading the previous state (likelihood, gradient, smoothing, Viterbi, paths)", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(fs_lagged_files()))
  for (p in c(0.1, 0.4, 0.8))
    expect_equal(fs_log(r, p), fs_lagged_brute(p), tolerance = 1e-10)
  h = 1e-5
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.4), "p")), (fs_lagged_brute(0.4 + h) - fs_lagged_brute(0.4 - h))/(2*h),
               tolerance = 1e-6)
  e = fs_lagged_paths(0.4)
  w = exp(e$l - max(e$l)); w = w/sum(w)
  gamma = sapply(1:6, function(t) sapply(1:3, function(k) sum(w[e$paths[, t] == k])))
  fb = ilike::forward_backward(r, parameters = list(p = 0.4), pairwise = TRUE)
  expect_equal(t(fb$smoothing), gamma, tolerance = 1e-10)
  expect_equal(fb$pairwise[, , 2], outer(1:3, 1:3, Vectorize(function(i, j) sum(w[e$paths[, 2] == i & e$paths[, 3] == j]))), tolerance = 1e-10)
  expect_equal(fb$viterbi, as.numeric(e$paths[which.max(e$l), ]))
  x = fs_paths(fs_statements_run(fs_lagged_files(moves = "  move s = sample_path(x)", iterations = 4000), list(p = 0.4)))
  for (t in 1:6)
    expect_lt(max(abs(as.numeric(table(factor(x[, t], levels = 1:3)))/nrow(x) - gamma[, t])), 0.03)
})

# (FS9) steps between observations: with P not reading time, two predictions
# per update, or two bridges, make the transition between observation times P^2
fs_steps_files = function(kind) {
  dir = tempfile("finite_state_steps")
  dir.create(dir)
  inner = readLines(fs_gradient_files(TRUE) |> dirname() |> file.path("inner.ilike"))
  if (kind == "predictions")
    inner = sub("time = ssm\\(i, 0, 5, t, 0, dt, 1, 1\\)", "time = ssm(i, 0, 5, t, 0, dt, 1, 2)", inner)
  else
    inner = c(inner, "algorithm filter { bridges = 2 }")
  writeLines(inner, file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(fs_y, collapse = ", "), "] }"), "model {",
               "  p ~ unif(0, 1)", "  for (k in 1:3) mu[k] ~ norm(0, 3)", "  factor lik = forward(inner)", "}"), f)
  f
}
fs_squared_paths = function(p, mu) {
  paths = as.matrix(expand.grid(rep(list(1:3), length(fs_y))))
  P2 = fs_P(p) %*% fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P2[cbind(x[-6], x[-1])])) + sum(dnorm(fs_y, mu[x], 1, log = TRUE)))
  list(paths = paths, l = l)
}

test_that("forward with predictions_per_update = 2 or bridges = 2: the transition between observations is P^2 (likelihood, gradient, smoothing, pairwise)", {
  mu = c(-0.8, 0.4, 1.7); h = 1e-5
  brute = function(p) { e = fs_squared_paths(p, mu); m = max(e$l); m + log(sum(exp(e$l - m))) }
  e = fs_squared_paths(0.3, mu)
  w = exp(e$l - max(e$l)); w = w/sum(w)
  gamma = sapply(1:6, function(t) sapply(1:3, function(k) sum(w[e$paths[, t] == k])))
  prior = sum(dnorm(mu, 0, 3, log = TRUE))
  for (kind in c("predictions", "bridges"))
  {
    r = suppressMessages(ilike::compile(fs_steps_files(kind)))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(p = 0.3, mu = mu))), brute(0.3) + prior, tolerance = 1e-10)
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.3, mu = mu), "p")), (brute(0.3 + h) - brute(0.3 - h))/(2*h),
                 tolerance = 1e-6)
    fb = ilike::forward_backward(r, parameters = list(p = 0.3, mu = mu), pairwise = TRUE)
    expect_equal(t(fb$smoothing), gamma, tolerance = 1e-10)
    # (FS12) the pairwise distributions of consecutive observation times, summed over the step between them
    for (t in 1:5)
      expect_equal(fb$pairwise[, , t], outer(1:3, 1:3, Vectorize(function(i, j) sum(w[e$paths[, t] == i & e$paths[, t + 1] == j]))),
                   tolerance = 1e-10)
  }
})

# (FS10) SMC^2: an outer SMC whose sequence = data(…) takes in the observations
# of forward(inner) one at a time (whole, or annealed in by shares)
test_that("SMC^2 with forward(inner): the evidence, observations whole and annealed", {
  skip_on_cran()
  on.exit(unlink("finite_state_smc2", recursive = TRUE), add = TRUE)
  grid = seq(0.00025, 0.99975, by = 0.0005)
  l = sapply(grid, fs_brute, y = fs_y)
  m = max(l)
  exact_log_z = m + log(sum(exp(l - m))*0.0005)
  run = function(sequence_lines) {
    f = fs_files()
    outer = readLines(f)
    start = grep("^algorithm mcmc \\{", outer)
    writeLines(c(outer[1:(start - 1)], "algorithm smc {", "  move m = metropolis(unif_rw(p, 0.2))", "  termination = iterations(3)",
                 sequence_lines, "  particles = 2000", "}"), f)
    unlink("finite_state_smc2", recursive = TRUE)
    suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "finite_state_smc2", seed = 1))
  }
  z = run(paste0("  sequence = data(fraction, [", paste(format((0:6)/6, digits = 15), collapse = ", "), "], factors = [lik], anneal = false)"))
  expect_lt(abs(z - exact_log_z), 0.1)
  z = run(c("  sequence = data(fraction, [0, 1], factors = [lik], anneal = true)", "  target = cess(0.9)"))
  expect_lt(abs(z - exact_log_z), 0.1)
})

# (smc2.md CF) continue_SMC on SMC^2 with forward(inner): the forward algorithm
# keeps nothing between steps (it is evaluated afresh at the observations taken
# in), so the continuation only raises the inner model's last_index, given by
# position in ssm(i, 0, 5, ...). fs_smc2_files: the model over the first m
# observations, with an SMC over the data
fs_smc2_files = function(m, factor = "forward(inner)", particles = 2000) {
  f = fs_files(y = fs_y[1:m], factor = factor)
  inner = file.path(dirname(f), "lang_finite_state_inner.ilike")
  writeLines(sub("ssm(i, 0, 5,", paste0("ssm(i, 0, ", m - 1, ","), readLines(inner), fixed = TRUE), inner)
  outer = readLines(f)
  start = grep("^algorithm mcmc \\{", outer)
  writeLines(c(outer[1:(start - 1)], "algorithm smc {", "  move m = metropolis(unif_rw(p, 0.2))", "  termination = iterations(3)",
               paste0("  sequence = data(fraction, [", paste(format((0:m)/m, digits = 15), collapse = ", "), "], factors = [lik])"),
               paste0("  particles = ", particles), "}"), f)
  f
}

test_that("continue_SMC on SMC^2 with forward(inner): refusals; two parts against the exact evidence", {
  on.exit(unlink(c("fs_cont_1", "fs_cont_2"), recursive = TRUE), add = TRUE)
  unlink(c("fs_cont_1", "fs_cont_2"), recursive = TRUE)
  # a path kept among the parameters has a fixed length
  f = fs_smc2_files(4, factor = "forward(inner, path = x)", particles = 50)
  r = suppressMessages(ilike::compile(f))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "fs_cont_1", seed = 1))
  expect_error(suppressMessages(ilike::continue_SMC("fs_cont_1", list(y = fs_y[5:6]), r, results_name = "fs_cont_2")), "keeps a path")
  unlink("fs_cont_1", recursive = TRUE)
  # a model written as statements has its time line fixed when compiling
  expect_error(suppressMessages(ilike::continue_SMC(tempdir(), list(y = 1), suppressMessages(ilike::compile(fs_statements())),
                                                    results_name = "fs_cont_2")), "written as model statements")
  skip_on_cran()
  grid = seq(0.00025, 0.99975, by = 0.0005)
  l = sapply(grid, fs_brute, y = fs_y)
  m = max(l)
  exact_log_z = m + log(sum(exp(l - m))*0.0005)
  w = exp(l - m); exact_mean = sum(w*grid)/sum(w)
  r = suppressMessages(ilike::compile(fs_smc2_files(4)))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "fs_cont_1", seed = 1))
  z = suppressMessages(ilike::continue_SMC("fs_cont_1", list(y = fs_y[5:6]), r, results_name = "fs_cont_2", seed = 2))
  expect_lt(abs(attr(z, "log_evidence") - exact_log_z), 0.1)
  o = ilike::load_smc_output("fs_cont_2")
  o = o[o$Target == max(o$Target), ]
  o = o[o$Iteration == max(o$Iteration), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact_mean, tolerance = 0.03)
})

# (state-space.md RS) time lines read from the data: an inner file's
# ssm(…, last_index = length(y) - 1, …), and a model written as statements
# whose loops run to length(y); with a data override of more rows, the
# likelihood is that of the model compiled with them
fs_inner_last = function(y, last) {
  d = tempfile("finite_state_last"); dir.create(d)
  inner = readLines(system.file("extdata", "lang_finite_state_inner.ilike", package = "ilike"))
  writeLines(sub("ssm(i, 0, 5,", paste0("ssm(i, 0, ", last, ","), inner, fixed = TRUE), file.path(d, "lang_finite_state_inner.ilike"))
  outer = readLines(system.file("extdata", "lang_finite_state.ilike", package = "ilike"))
  writeLines(sub("^data \\{.*\\}$", paste0("data { y = [", paste(y, collapse = ", "), "] }"), outer), file.path(d, "o.ilike"))
  suppressMessages(ilike::compile(file.path(d, "o.ilike")))
}
fs_runtime_lines = c("  x[1] ~ categorical([0.5, 0.3, 0.2])", "  for (t in 2:length(y)) x[t] ~ categorical(P[x[t - 1], ])",
                     "  for (t in 1:length(y)) y[t] ~ norm(mu[x[t]], 1)", "  integrate x with forward")
fs_runtime = function(y, transition = fs_runtime_lines[2], measurement = fs_runtime_lines[3], algorithm = character(0)) {
  f = tempfile("finite_state_runtime", fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]; mu = [-1, 0.5, 2]; I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }"),
               "model {", "  p ~ unif(0, 1)", "  for (k in 1:3) P[k, ] <- p / 2 + (1 - 1.5 * p) * I3[k, ]", fs_runtime_lines[1],
               transition, measurement, fs_runtime_lines[4], "}", algorithm), f)
  f
}

test_that("time lines read from the data: ssm(…, last_index = length(y) - 1) and loops to length(y), with more rows", {
  y8 = c(fs_y, 0.7, -0.9)
  sized = fs_inner_last(fs_y, "length(y) - 1")
  expect_identical(fs_log(sized, 0.3), fs_log(fs_inner_last(fs_y, 5), 0.3))
  sized$data_override = list(y = y8)
  expect_identical(fs_log(sized, 0.3), fs_log(fs_inner_last(y8, 7), 0.3))
  expect_equal(fs_log(sized, 0.3), fs_brute(0.3, y8), tolerance = 1e-10)
  # written as statements: the loops' size is read from the data, and not fixed
  r = suppressMessages(ilike::compile(fs_runtime(fs_y)))
  expect_null(r$fixed_sizes)
  expect_equal(fs_log(r, 0.3), fs_brute(0.3, fs_y), tolerance = 1e-10)
  r$data_override = list(y = y8)
  expect_equal(fs_log(r, 0.3), fs_brute(0.3, y8), tolerance = 1e-10)
  # a measurement to a number keeps the size fixed
  fixed = suppressMessages(ilike::compile(fs_runtime(fs_y, measurement = "  for (t in 1:6) y[t] ~ norm(mu[x[t]], 1)")))
  expect_identical(fixed$fixed_sizes, "y")
  fixed$data_override = list(y = y8)
  expect_error(fs_log(fixed, 0.3), "fixes that size")
  # both loops to numbers: no size is read, but the measurement reads y to its end, so y's size is fixed too
  # (before, a longer y was silently read only in its first six rows); I3, read to its end by k in 1:3, is fixed as well;
  # mu, read at x's values, is not
  numbers = suppressMessages(ilike::compile(fs_runtime(fs_y, transition = "  for (t in 2:6) x[t] ~ categorical(P[x[t - 1], ])",
                                                      measurement = "  for (t in 1:6) y[t] ~ norm(mu[x[t]], 1)")))
  expect_null(numbers$fixed_sizes)
  expect_identical(sort(numbers$loop_sizes), sort(c("I3", "y")))
  expect_equal(fs_log(numbers, 0.3), fs_brute(0.3, fs_y), tolerance = 1e-10)
  numbers$data_override = list(y = y8)
  expect_error(fs_log(numbers, 0.3), "length\\(y\\)")
})

test_that("continue_SMC on SMC^2 with an HMM written as statements: two parts against the exact evidence", {
  skip_on_cran()
  on.exit(unlink(c("fs_rt_1", "fs_rt_2"), recursive = TRUE), add = TRUE)
  unlink(c("fs_rt_1", "fs_rt_2"), recursive = TRUE)
  grid = seq(0.00025, 0.99975, by = 0.0005)
  l = sapply(grid, fs_brute, y = fs_y)
  m = max(l)
  w = exp(l - m)
  smc = c("algorithm smc {", "  move m = metropolis(unif_rw(p, 0.2))", "  termination = iterations(3)",
          paste0("  sequence = data(fraction, [", paste(format((0:4)/4, digits = 15), collapse = ", "), "], factors = [x])"),
          "  particles = 2000", "}")
  r = suppressMessages(ilike::compile(fs_runtime(fs_y[1:4], algorithm = smc)))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "fs_rt_1", seed = 1))
  z = suppressMessages(ilike::continue_SMC("fs_rt_1", list(y = fs_y[5:6]), r, results_name = "fs_rt_2", seed = 2))
  expect_lt(abs(attr(z, "log_evidence") - (m + log(sum(w)*0.0005))), 0.1)
  o = ilike::load_smc_output("fs_rt_2")
  o = o[o$Target == max(o$Target), ]
  o = o[o$Iteration == max(o$Iteration), ]
  v = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(v*o$Value)/sum(v), sum(w*grid)/sum(w), tolerance = 0.03)
})

# (FS11) a state of two variables, x and v, each with values 1 and 2 and its own
# transition; y_t ~ N(m[x_t] + c[v_t], 1), m = (-1, 1), c = (0, 1.5)
two_y = c(-0.6, 1.9, 2.8, 0.1, -1.2)
two_files = function(factor = "forward(inner)", moves = "  move s = metropolis(unif_rw(a, 0.3))", iterations = 200, second = FALSE) {
  dir = tempfile("finite_state_two")
  dir.create(dir)
  writeLines(c("model {", "  x ~ categorical([0.6, 0.4])", "  v ~ categorical([0.5, 0.5])",
               "  transition x = categorical(matrix = [[1 - a, a], [a, 1 - a]])",
               "  transition v = categorical(matrix = [[0.8, 0.2], [0.3, 0.7]])",
               paste0("  factor obs = density(log = cpp::log_emission, gradient = autodiff", if (second) ", second_gradient = autodiff", ")"),
               "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)",
               "{", "  const double m[2] = {-1.0, 1.0}, c[2] = {0.0, 1.5};",
               "  const int x = int(value_of(parameters[\"x\"][0])), v = int(value_of(parameters[\"v\"][0]));",
               "  return dnorm(data[\"y\"][0], T(m[x - 1] + c[v - 1]), 1.0);", "}", "}"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(two_y, collapse = ", "), "] }"), "model {",
               "  a ~ unif(0, 1)", paste0("  factor lik = ", factor), "}", "algorithm mcmc {", moves,
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
two_paths = function(a) {
  X = as.matrix(expand.grid(rep(list(1:2), 5))); V = as.matrix(expand.grid(rep(list(1:2), 5)))
  ix = rep(seq_len(nrow(X)), each = nrow(V)); iv = rep(seq_len(nrow(V)), times = nrow(X))
  Px = matrix(c(1 - a, a, a, 1 - a), 2, 2, byrow = TRUE); Pv = matrix(c(0.8, 0.2, 0.3, 0.7), 2, 2, byrow = TRUE)
  m = c(-1, 1); cc = c(0, 1.5)
  l = sapply(seq_along(ix), function(k) {
    x = X[ix[k], ]; v = V[iv[k], ]
    log(c(0.6, 0.4)[x[1]]) + log(0.5) + sum(log(Px[cbind(x[-5], x[-1])])) + sum(log(Pv[cbind(v[-5], v[-1])])) +
      sum(dnorm(two_y, m[x] + cc[v], 1, log = TRUE))
  })
  list(x = X[ix, ], v = V[iv, ], l = l)
}
two_brute = function(a) { e = two_paths(a); mm = max(e$l); mm + log(sum(exp(e$l - mm))) }

test_that("forward(inner) on a state of two variables: likelihood, gradient, smoothing, Viterbi, paths", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(two_files()))
  for (a in c(0.2, 0.6))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(a = a))), two_brute(a), tolerance = 1e-10)
  h = 1e-5
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(a = 0.2), "a")), (two_brute(0.2 + h) - two_brute(0.2 - h))/(2*h),
               tolerance = 1e-6)
  e = two_paths(0.2)
  w = exp(e$l - max(e$l)); w = w/sum(w)
  fb = ilike::forward_backward(r, parameters = list(a = 0.2))
  best = which.max(e$l)
  expect_equal(unname(fb$viterbi[, "x"]), as.numeric(e$x[best, ]))
  expect_equal(unname(fb$viterbi[, "v"]), as.numeric(e$v[best, ]))
  expect_equal(fb$variables, c("x", "v"))
  # the joint values: x varies fastest, (1, 1), (2, 1), (1, 2), (2, 2)
  joint = sapply(1:5, function(t) sapply(1:4, function(j) sum(w[e$x[, t] == ((j - 1) %% 2 + 1) & e$v[, t] == ((j - 1) %/% 2 + 1)])))
  expect_equal(t(fb$smoothing), joint, tolerance = 1e-10)
  # paths of both variables, drawn exactly (a fixed)
  unlink("finite_state_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(two_files(factor = "forward(inner, path = [x, v])", moves = "  move s = sample_path([x, v])",
                                                        iterations = 4000))),
              results_name = "finite_state_output", seed = 1, initial_values = list(list(a = 0.2)))
  o = ilike::load_mcmc_output("finite_state_output")
  for (name in c("x", "v"))
  {
    d = o[o$ParameterName == name, ]
    z = matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = 5, byrow = TRUE)
    exact = sapply(1:5, function(t) sum(w[e[[name]][, t] == 2]))
    expect_lt(max(abs(colMeans(z == 2) - exact)), 0.03)
  }
})

# given = [x] on a categorical transition: v's matrix reads the new value of x
# (it was refused: "no argument called given"). Checked against the sum over
# all paths, which differs from the one where P reads the previous x.
test_that("categorical(matrix = cpp::P, given = [x]): the matrix reads the other variable's new value", {
  dir = tempfile("finite_state_given")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = function(given) c("model {", "  x ~ categorical([0.6, 0.4])", "  v ~ categorical([0.5, 0.5])",
               "  transition x = categorical(matrix = [[1 - a, a], [a, 1 - a]])",
               paste0("  transition v = categorical(matrix = cpp::Pv", given, ")"),
               "  factor obs = density(log = cpp::log_emission, gradient = autodiff)",
               "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
               "arma::mat Pv(const Parameters &parameters)", "{", "  double x = parameters[\"x\"][0];", "  arma::mat P(2, 2);",
               "  P(0, 0) = 0.9 - 0.4*(x - 1.0); P(0, 1) = 0.1 + 0.4*(x - 1.0); P(1, 0) = 0.3; P(1, 1) = 0.7;", "  return P;", "}",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)",
               "{", "  const double m[2] = {-1.0, 1.0}, c[2] = {0.0, 1.5};",
               "  const int x = int(value_of(parameters[\"x\"][0])), v = int(value_of(parameters[\"v\"][0]));",
               "  return dnorm(data[\"y\"][0], T(m[x - 1] + c[v - 1]), 1.0);", "}", "}")
  writeLines(inner(", given = [x]"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(two_y, collapse = ", "), "] }"), "model {",
               "  a ~ unif(0, 1)", "  factor lik = forward(inner)", "}"), f)
  brute = function(a, new) {
    X = as.matrix(expand.grid(rep(list(1:2), 5)))
    ix = rep(seq_len(nrow(X)), each = nrow(X)); iv = rep(seq_len(nrow(X)), times = nrow(X))
    Px = matrix(c(1 - a, a, a, 1 - a), 2, 2, byrow = TRUE)
    m = c(-1, 1); cc = c(0, 1.5)
    l = sapply(seq_along(ix), function(k) {
      x = X[ix[k], ]; v = X[iv[k], ]
      read = if (new) x[-1] else x[-5]
      pv = ifelse(v[-5] == 1, ifelse(v[-1] == 1, 0.9 - 0.4*(read - 1), 0.1 + 0.4*(read - 1)), ifelse(v[-1] == 1, 0.3, 0.7))
      log(c(0.6, 0.4)[x[1]]) + log(0.5) + sum(log(Px[cbind(x[-5], x[-1])])) + sum(log(pv)) + sum(dnorm(two_y, m[x] + cc[v], 1, log = TRUE))
    })
    max(l) + log(sum(exp(l - max(l))))
  }
  expect_gt(abs(brute(0.2, TRUE) - brute(0.2, FALSE)), 0.1)
  expect_equal(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = 0.2))), brute(0.2, TRUE), tolerance = 1e-10)
})

# (FS14) the Hessian for a state of several variables (inner file, one categorical transition each)
test_that("forward(inner) on two state variables: the exact second derivatives", {
  r = suppressMessages(ilike::compile(two_files(second = TRUE)))
  for (a in c(0.2, 0.55))
  {
    h = 1e-4
    numerical = (two_brute(a + h) - 2*two_brute(a) + two_brute(a - h))/h^2
    expect_equal(as.numeric(ilike:::evaluate_hessian_log(r, parameters = list(a = a), variables = "a")), numerical, tolerance = 1e-5)
  }
})

# (FS15) the Hessian on the statements route (the generated transition's second derivatives)
# (FS17) the statements route's second derivatives: the generated transition
# categorical(P[x[t - 1], ]), P a node written by rows, differentiated through
# its elements by the dual code
test_that("integrate x with forward on statements: the exact second derivatives", {
  r = suppressMessages(ilike::compile(fs_statements()))
  for (p in c(0.2, 0.5))
  {
    h = 1e-4
    numerical = (fs_brute(p + h, fs_y) - 2*fs_brute(p, fs_y) + fs_brute(p - h, fs_y))/h^2
    expect_equal(as.numeric(ilike:::evaluate_hessian_log(r, parameters = list(p = p), variables = "p")), numerical, tolerance = 1e-5)
  }
})

# (FS17) second derivatives through dirichlet's concentrations and multinom's
# probabilities written as expressions (the generated code's scalar elements)
test_that("second derivatives of dirichlet and multinom statements whose vectors are expressions", {
  f = tempfile("expression_hessians", fileext = ".ilike")
  writeLines(c("data { n = [3, 5, 2] }", "model {", "  a ~ gamma(2, 1)", "  q ~ beta(2, 2)",
               "  w ~ dirichlet([a, 2 * a, 1])", "  n ~ multinom(10, [q * w[1], q * w[2], 1 - q * w[1] - q * w[2]])", "}"), f)
  r = suppressMessages(ilike::compile(f))
  w = c(0.2, 0.5, 0.3)
  logp = function(v) {
    a = v[1]; q = v[2]; alpha = c(a, 2*a, 1); pr = c(q*w[1], q*w[2], 1 - q*w[1] - q*w[2])
    dgamma(a, 2, 1, log = TRUE) + dbeta(q, 2, 2, log = TRUE) + lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1)*log(w)) +
      dmultinom(c(3, 5, 2), 10, pr, log = TRUE)
  }
  H = ilike:::evaluate_hessian_log(r, parameters = list(a = 1.3, q = 0.6, w = w), variables = c("a", "q"))
  expect_equal(unname(as.matrix(H)), fs_numerical_hessian(logp, c(1.3, 0.6)), tolerance = 1e-5)
})

# (FS16) several variables and a row on the statements route: the two-variable
# model of FS11 written as statements, as two variables and as a row of two
two_statements = function(state = c("two", "row"), path_line = "  integrate [x, v] with forward", moves = "  move s = metropolis(unif_rw(a, 0.3))",
                          iterations = 200) {
  state = match.arg(state)
  f = tempfile("finite_state_two_statements", fileext = ".ilike")
  lines = if (state == "two")
    c("  x[1] ~ categorical([0.6, 0.4])", "  v[1] ~ categorical([0.5, 0.5])",
      "  for (t in 2:5) x[t] ~ categorical(Px[x[t - 1], ])", "  for (t in 2:5) v[t] ~ categorical(Pv[v[t - 1], ])",
      "  for (t in 1:5) y[t] ~ norm(m[x[t]] + cc[v[t]], 1)")
  else
    c("  for (d in 1:2) x[1, d] ~ categorical([0.6, 0.4])", "  for (t in 2:5) for (d in 1:2) x[t, d] ~ categorical(Px[x[t - 1, d], ])",
      "  for (t in 1:5) y[t] ~ norm(m[x[t, 1]] + cc[x[t, 2]], 1)")
  writeLines(c(paste0("data { y = [", paste(two_y, collapse = ", "), "]; m = [-1, 1]; cc = [0, 1.5]; I2 = [[1, 0], [0, 1]]; ",
                      "Pv = [[0.8, 0.2], [0.3, 0.7]] }"),
               "model {", "  a ~ unif(0, 1)", "  for (k in 1:2) Px[k, ] <- a + (1 - 2 * a) * I2[k, ]", lines, path_line, "}",
               "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
# the row's model: both elements start from (0.6, 0.4) and move by Px
row_paths = function(a) {
  X = as.matrix(expand.grid(rep(list(1:2), 5)))
  ix = rep(seq_len(nrow(X)), each = nrow(X)); iv = rep(seq_len(nrow(X)), times = nrow(X))
  Px = matrix(c(1 - a, a, a, 1 - a), 2, 2, byrow = TRUE)
  m = c(-1, 1); cc = c(0, 1.5)
  l = sapply(seq_along(ix), function(k) {
    x = X[ix[k], ]; v = X[iv[k], ]
    log(c(0.6, 0.4)[x[1]]) + log(c(0.6, 0.4)[v[1]]) + sum(log(Px[cbind(x[-5], x[-1])])) + sum(log(Px[cbind(v[-5], v[-1])])) +
      sum(dnorm(two_y, m[x] + cc[v], 1, log = TRUE))
  })
  list(x = X[ix, ], v = X[iv, ], l = l)
}

test_that("several variables and a row on the statements route: likelihood, gradient, paths by sample_path and by ffbs", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  h = 1e-5
  r = suppressMessages(ilike::compile(two_statements("two")))
  for (a in c(0.2, 0.6))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(a = a))), two_brute(a), tolerance = 1e-10)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(a = 0.2), "a")), (two_brute(0.2 + h) - two_brute(0.2 - h))/(2*h), tolerance = 1e-6)
  e = two_paths(0.2)
  w = exp(e$l - max(e$l)); w = w/sum(w)
  marginals = function(o, name, columns = 5) {
    d = o[o$ParameterName == name, ]
    z = matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = columns, byrow = TRUE)
    colMeans(z == 2)
  }
  run = function(f, initial) {
    unlink("finite_state_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "finite_state_output", seed = 1, initial_values = list(initial))
    ilike::load_mcmc_output("finite_state_output")
  }
  o = run(two_statements("two", moves = "  move s = sample_path([x, v])", iterations = 4000), list(a = 0.2))
  for (name in c("x", "v"))
    expect_lt(max(abs(marginals(o, name) - sapply(1:5, function(t) sum(w[e[[name]][, t] == 2])))), 0.03)
  o = run(two_statements("two", path_line = NULL, moves = "  move f = ffbs([x, v])", iterations = 4000),
          list(a = 0.2, x = rep(1, 5), v = rep(1, 5)))
  for (name in c("x", "v"))
    expect_lt(max(abs(marginals(o, name) - sapply(1:5, function(t) sum(w[e[[name]][, t] == 2])))), 0.03)
  # a row x[t, ] of two elements
  rr = suppressMessages(ilike::compile(two_statements("row", path_line = "  integrate x with forward")))
  er = row_paths(0.3)
  expect_equal(suppressMessages(ilike::evaluate_log(rr, parameters = list(a = 0.3))), max(er$l) + log(sum(exp(er$l - max(er$l)))),
               tolerance = 1e-10)
  wr = exp(er$l - max(er$l)); wr = wr/sum(wr)
  fb = ilike::forward_backward(rr, parameters = list(a = 0.3))
  best = which.max(er$l)
  expect_equal(unname(fb$viterbi[, "x[1]"]), as.numeric(er$x[best, ]))
  expect_equal(unname(fb$viterbi[, "x[2]"]), as.numeric(er$v[best, ]))
  o = run(two_statements("row", path_line = "  integrate x with forward", moves = "  move s = sample_path(x)", iterations = 4000), list(a = 0.3))
  d = o[o$ParameterName == "x", ]
  z = matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = 10, byrow = TRUE)  # (x is 5 x 2, column-major)
  expect_lt(max(abs(colMeans(z[, 1:5] == 2) - sapply(1:5, function(t) sum(wr[er$x[, t] == 2])))), 0.03)
  expect_lt(max(abs(colMeans(z[, 6:10] == 2) - sapply(1:5, function(t) sum(wr[er$v[, t] == 2])))), 0.03)
})

# (FS18) steps between observations on the statements route: x has a value at
# every step, the measurements only at some (mapped times x[tau[j]], or a time
# known when compiling such as x[2 * j]), and they may read the step before
# too (x[tau[j] - 1]): lagged measurements with steps between observations
fs_gap_y = c(-0.7, 0.4, 2.1, 2.4)
fs_gap_tau = c(2, 3, 5, 7)
fs_gap_files = function(measurement = "  for (j in 1:4) y[j] ~ norm(mu[x[tau[j]]] + 0.5 * mu[x[tau[j] - 1]], 1)", T = 7,
                        y = fs_gap_y, path_line = "  integrate x with forward", moves = "  move m = metropolis(unif_rw(p, 0.3))",
                        iterations = 200) {
  f = tempfile("finite_state_gaps", fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]; tau = [", paste(fs_gap_tau, collapse = ", "),
                      "]; mu = [-1, 0.5, 2]; I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }"),
               "model {", "  p ~ unif(0, 1)", "  for (k in 1:3) P[k, ] <- p / 2 + (1 - 1.5 * p) * I3[k, ]",
               "  x[1] ~ categorical([0.5, 0.3, 0.2])", paste0("  for (t in 2:", T, ") x[t] ~ categorical(P[x[t - 1], ])"),
               measurement, path_line, "}", "algorithm mcmc {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
# every path of x over T steps; the measurement j at times[j], reading x there and at times[j] - 1
fs_gap_paths = function(p, times = fs_gap_tau, y = fs_gap_y, T = 7, a = 0.5) {
  paths = as.matrix(expand.grid(rep(list(1:3), T)))
  P = fs_P(p)
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(P[cbind(x[-T], x[-1])])) +
                                 sum(dnorm(y, fs_mu[x[times]] + a*fs_mu[x[times - 1]], 1, log = TRUE)))
  list(paths = paths, l = l)
}
fs_gap_brute = function(p, ...) { e = fs_gap_paths(p, ...); m = max(e$l); m + log(sum(exp(e$l - m))) }

test_that("forward on statements with steps between observations and measurements reading the previous step", {
  on.exit(unlink("finite_state_output", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(fs_gap_files()))
  for (p in c(0.1, 0.4, 0.8))
    expect_equal(fs_log(r, p), fs_gap_brute(p), tolerance = 1e-10)
  h = 1e-5
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.4), "p")), (fs_gap_brute(0.4 + h) - fs_gap_brute(0.4 - h))/(2*h),
               tolerance = 1e-6)
  h = 1e-4
  expect_equal(as.numeric(ilike:::evaluate_hessian_log(r, parameters = list(p = 0.4), variables = "p")),
               (fs_gap_brute(0.4 + h) - 2*fs_gap_brute(0.4) + fs_gap_brute(0.4 - h))/h^2, tolerance = 1e-5)
  e = fs_gap_paths(0.4)
  w = exp(e$l - max(e$l)); w = w/sum(w)
  gamma = sapply(1:7, function(t) sapply(1:3, function(k) sum(w[e$paths[, t] == k])))
  fb = ilike::forward_backward(r, parameters = list(p = 0.4), pairwise = TRUE)
  expect_equal(t(fb$smoothing), gamma, tolerance = 1e-10)
  expect_equal(fb$pairwise[, , 4], outer(1:3, 1:3, Vectorize(function(i, j) sum(w[e$paths[, 4] == i & e$paths[, 5] == j]))), tolerance = 1e-10)
  expect_equal(fb$viterbi, as.numeric(e$paths[which.max(e$l), ]))
  # the stride form, times 2, 4, 6 written as 2 * j, and the same times as data
  y3 = c(-0.7, 2.1, 2.4)
  stride = suppressMessages(ilike::compile(fs_gap_files("  for (j in 1:3) y[j] ~ norm(mu[x[2 * j]] + 0.5 * mu[x[2 * j - 1]], 1)", T = 6, y = y3)))
  expect_equal(fs_log(stride, 0.4), fs_gap_brute(0.4, times = c(2, 4, 6), y = y3, T = 6), tolerance = 1e-10)
  # measurements at mapped times reading only their own time: second derivatives too
  plain = suppressMessages(ilike::compile(fs_gap_files("  for (j in 1:4) y[j] ~ norm(mu[x[tau[j]]], 1)")))
  expect_equal(fs_log(plain, 0.4), fs_gap_brute(0.4, a = 0), tolerance = 1e-10)
  expect_equal(as.numeric(ilike:::evaluate_hessian_log(plain, parameters = list(p = 0.4), variables = "p")),
               (fs_gap_brute(0.4 + h, a = 0) - 2*fs_gap_brute(0.4, a = 0) + fs_gap_brute(0.4 - h, a = 0))/h^2, tolerance = 1e-5)
  # the same model with x drawn by ffbs(x): its complete-data density at a path
  g = suppressMessages(ilike::compile(fs_gap_files(path_line = "", moves = "  move f = ffbs(x)")))
  x = c(1, 2, 2, 3, 3, 1, 3)
  expect_equal(suppressMessages(ilike::evaluate_log(g, parameters = list(p = 0.4, x = x))),
               log(fs_p0[1]) + sum(log(fs_P(0.4)[cbind(x[-7], x[-1])])) + sum(dnorm(fs_gap_y, fs_mu[x[fs_gap_tau]] + 0.5*fs_mu[x[fs_gap_tau - 1]], 1, log = TRUE)),
               tolerance = 1e-10)
  # refusals: two steps back, the previous step at the first time, a time not known when compiling
  expect_error(suppressMessages(ilike::compile(fs_gap_files("  for (j in 1:4) y[j] ~ norm(mu[x[tau[j]]] + 0.5 * mu[x[tau[j] - 2]], 1)"))),
               "may read the previous state too")
  expect_error(suppressMessages(ilike::compile(fs_gap_files("  for (j in 1:4) y[j] ~ norm(mu[x[2 * j - 1]] + 0.5 * mu[x[2 * j - 2]], 1)"))),
               "previous state at the first time")
  expect_error(suppressMessages(ilike::compile(fs_gap_files("  for (j in 1:4) y[j] ~ norm(mu[x[j * p]], 1)"))),
               "not known when compiling")
  skip_on_cran()
  xs = fs_statements_run(fs_gap_files(moves = "  move s = sample_path(x)", iterations = 4000), list(p = 0.4))
  d = xs[xs$ParameterName == "x", ]
  z = matrix(d$Value[order(d$Iteration, d$Dimension)], ncol = 7, byrow = TRUE)
  for (t in 1:7)
    expect_lt(max(abs(as.numeric(table(factor(z[, t], levels = 1:3)))/nrow(z) - gamma[, t])), 0.03)
})

# (FS19) inner files: a measurement reading the previous state,
# density(…, previous = [x]), whose functions read it as previous_x; with
# steps between observations (bridges: the step before; predictions per
# update: the state at the previous observation). The first observation's
# measurement is a factor of its own, active at the first time only.
fs_prev_y = c(-0.7, 0.4, 2.1, 2.4)
fs_prev_files = function(kind = "plain", factor = "forward(inner)",
                         transition = "categorical(matrix = [[1 - p, p / 2, p / 2], [p / 2, 1 - p, p / 2], [p / 2, p / 2, 1 - p]])",
                         extra_cpp = NULL) {
  dir = tempfile("finite_state_previous")
  dir.create(dir)
  steps = if (kind == "predictions") 2 else 1
  writeLines(c("model {",
               "  x ~ categorical([0.5, 0.3, 0.2])",
               paste0("  transition x = ", transition),
               "  factor first = density(log = cpp::log_first, gradient = autodiff, second_gradient = autodiff)",
               "  factor obs = density(log = cpp::log_lagged, gradient = autodiff, second_gradient = autodiff, previous = [x])",
               paste0("  time = ssm(i, 0, 3, t, 0, dt, 1, ", steps, ")"), "}",
               if (kind == "bridges") "algorithm filter { bridges = 2 }",
               "cpp {",
               "template <class T> T log_first(const ParametersT<T> &parameters, const Data &data)",
               "{",
               "  if (value_of(parameters[\"i\"][0]) > 0.5) return T(0.0);",
               "  const int x = int(value_of(parameters[\"x\"][0]));",
               "  return dnorm(data[\"y\"][0], parameters[\"mu\"][x - 1], 1.0);",
               "}",
               "template <class T> T log_lagged(const ParametersT<T> &parameters, const Data &data)",
               "{",
               "  const int x = int(value_of(parameters[\"x\"][0]));",
               "  const int w = int(value_of(parameters[\"previous_x\"][0]));",
               "  return dnorm(data[\"y\"][0], parameters[\"mu\"][x - 1] + 0.5 * parameters[\"mu\"][w - 1], 1.0);",
               "}", extra_cpp, "}"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(fs_prev_y, collapse = ", "), "] }"), "model {",
               "  p ~ unif(0, 1)", "  for (k in 1:3) mu[k] ~ norm(0, 3)", paste0("  factor lik = ", factor), "}"), f)
  f
}
# every path: x on the steps of the filter (1 + 3 * B values, B steps per
# interval), P^m per step; the observations at steps 1, 1 + B, …; the lagged
# measurement reads the step before
fs_prev_paths = function(p, mu, B = 1, power = 1) {
  S = 1 + 3*B
  at = 1 + B*(0:3)
  P = fs_P(p); Pm = diag(3); for (k in seq_len(power)) Pm = Pm %*% P
  paths = as.matrix(expand.grid(rep(list(1:3), S)))
  l = apply(paths, 1, function(x) log(fs_p0[x[1]]) + sum(log(Pm[cbind(x[-S], x[-1])])) + dnorm(fs_prev_y[1], mu[x[1]], 1, log = TRUE) +
                                 sum(dnorm(fs_prev_y[-1], mu[x[at[-1]]] + 0.5*mu[x[at[-1] - 1]], 1, log = TRUE)))
  list(paths = paths, l = l, at = at)
}
fs_prev_brute = function(p, mu, ...) { e = fs_prev_paths(p, mu, ...); top = max(e$l); top + log(sum(exp(e$l - top))) }

test_that("inner files: density(…, previous = [x]) with steps between observations (likelihood, gradient, Hessian, smoothing, pf)", {
  mu = c(-0.8, 0.4, 1.7); h = 1e-5
  prior = function(mu) sum(dnorm(mu, 0, 3, log = TRUE))
  for (kind in c("plain", "bridges", "predictions"))
  {
    B = if (kind == "bridges") 2 else 1
    power = if (kind == "predictions") 2 else 1
    brute = function(p, mu = c(-0.8, 0.4, 1.7)) fs_prev_brute(p, mu, B = B, power = power)
    r = suppressMessages(ilike::compile(fs_prev_files(kind)))
    for (p in c(0.2, 0.6))
      expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(p = p, mu = mu))), brute(p) + prior(mu), tolerance = 1e-10)
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.3, mu = mu), "p")), (brute(0.3 + h) - brute(0.3 - h))/(2*h),
                 tolerance = 1e-6)
    e2 = c(0, h, 0)
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.3, mu = mu), "mu"))[2] + mu[2]/9,
                 (brute(0.3, mu + e2) - brute(0.3, mu - e2))/(2*h), tolerance = 1e-6)
    e = fs_prev_paths(0.3, mu, B = B, power = power)
    w = exp(e$l - max(e$l)); w = w/sum(w)
    gamma = sapply(e$at, function(t) sapply(1:3, function(k) sum(w[e$paths[, t] == k])))
    fb = ilike::forward_backward(r, parameters = list(p = 0.3, mu = mu))
    expect_equal(t(fb$smoothing), gamma, tolerance = 1e-10)
    # second derivatives (with predictions per update, through P^2), in p and across p and mu[2]
    hh = 1e-4; e2 = c(0, hh, 0)
    H = ilike:::evaluate_hessian_log(r, parameters = list(p = 0.3, mu = mu), variables = c("p", "mu"))
    expect_equal(H[1, 1], (brute(0.3 + hh) - 2*brute(0.3) + brute(0.3 - hh))/hh^2, tolerance = 1e-5)
    expect_equal(H[1, 3], (brute(0.3 + hh, mu + e2) - brute(0.3 + hh, mu - e2) - brute(0.3 - hh, mu + e2) + brute(0.3 - hh, mu - e2))/(4*hh^2),
                 tolerance = 1e-5)
    expect_equal(H[3, 3] + 1/9, (brute(0.3, mu + e2) - 2*brute(0.3) + brute(0.3, mu - e2))/hh^2, tolerance = 1e-5)
  }
  # the same measurement in a particle filter: its estimate near the exact likelihood
  pf = suppressMessages(ilike::compile(fs_prev_files("bridges", "pf(inner, particles = 20000)")))
  expect_lt(abs(suppressMessages(ilike::evaluate_log(pf, parameters = list(p = 0.3, mu = mu), seed = 1)) - fs_prev_brute(0.3, mu, B = 2) - prior(mu)), 0.05)
  # refusals: previous of a name with no transition
  bad = fs_prev_files()
  writeLines(sub("previous = \\[x\\]", "previous = [p]", readLines(file.path(dirname(bad), "inner.ilike"))), file.path(dirname(bad), "inner.ilike"))
  expect_error(suppressMessages(ilike::compile(bad)), "p is not a state variable")
})

# (FS20) measurements reading the previous state with predictions_per_update
# = 2 (one step of P^2 per observation) for the other kinds of transition: a
# transition written as density(…) with its gradient (the gradient), and a
# state of two variables, each with categorical(matrix = …) (the gradient and
# the second derivatives, through (Px Pv)^2 = Px^2 Pv^2 on the joint values)
fs_two_prev_y = c(-0.6, 1.9, 2.8, 0.1)
fs_two_prev_files = function() {
  dir = tempfile("finite_state_two_previous")
  dir.create(dir)
  writeLines(c("model {", "  x ~ categorical([0.6, 0.4])", "  v ~ categorical([0.5, 0.5])",
               "  transition x = categorical(matrix = [[1 - a, a], [a, 1 - a]])",
               "  transition v = categorical(matrix = [[1 - b, b], [0.3, 0.7]])",
               "  factor first = density(log = cpp::log_first, gradient = autodiff, second_gradient = autodiff)",
               "  factor obs = density(log = cpp::log_lagged, gradient = autodiff, second_gradient = autodiff, previous = [x])",
               "  time = ssm(i, 0, 3, t, 0, dt, 1, 2)", "}", "cpp {",
               "template <class T> T log_first(const ParametersT<T> &parameters, const Data &data)",
               "{", "  if (value_of(parameters[\"i\"][0]) > 0.5) return T(0.0);",
               "  const double m[2] = {-1.0, 1.0}, c[2] = {0.0, 1.5};",
               "  const int x = int(value_of(parameters[\"x\"][0])), v = int(value_of(parameters[\"v\"][0]));",
               "  return dnorm(data[\"y\"][0], T(m[x - 1] + c[v - 1]), 1.0);", "}",
               "template <class T> T log_lagged(const ParametersT<T> &parameters, const Data &data)",
               "{", "  const double m[2] = {-1.0, 1.0}, c[2] = {0.0, 1.5};",
               "  const int x = int(value_of(parameters[\"x\"][0])), v = int(value_of(parameters[\"v\"][0]));",
               "  const int w = int(value_of(parameters[\"previous_x\"][0]));",
               "  return dnorm(data[\"y\"][0], T(m[x - 1] + c[v - 1] + 0.5 * m[w - 1]), 1.0);", "}", "}"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(fs_two_prev_y, collapse = ", "), "] }"), "model {",
               "  a ~ unif(0, 1)", "  b ~ unif(0, 1)", "  factor lik = forward(inner)", "}"), f)
  f
}
fs_two_prev_brute = function(a, b) {
  Px = matrix(c(1 - a, a, a, 1 - a), 2, 2, byrow = TRUE); Pv = matrix(c(1 - b, b, 0.3, 0.7), 2, 2, byrow = TRUE)
  Px = Px %*% Px; Pv = Pv %*% Pv
  m = c(-1, 1); cc = c(0, 1.5)
  X = as.matrix(expand.grid(rep(list(1:2), 4))); V = X
  l = c()
  for (i in seq_len(nrow(X)))
    for (k in seq_len(nrow(V)))
    {
      x = X[i, ]; v = V[k, ]
      l = c(l, log(c(0.6, 0.4)[x[1]]) + log(0.5) + sum(log(Px[cbind(x[-4], x[-1])])) + sum(log(Pv[cbind(v[-4], v[-1])])) +
               dnorm(fs_two_prev_y[1], m[x[1]] + cc[v[1]], 1, log = TRUE) +
               sum(dnorm(fs_two_prev_y[-1], m[x[-1]] + cc[v[-1]] + 0.5*m[x[-4]], 1, log = TRUE)))
    }
  top = max(l); top + log(sum(exp(l - top)))
}

test_that("forward(inner): previous = [x] with predictions per update for a state of two variables and a transition written as density(…)", {
  # a state of two variables: likelihood, gradient and second derivatives in (a, b)
  r = suppressMessages(ilike::compile(fs_two_prev_files()))
  expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(a = 0.3, b = 0.4))), fs_two_prev_brute(0.3, 0.4), tolerance = 1e-10)
  h = 1e-5
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(a = 0.3, b = 0.4), "a")),
               (fs_two_prev_brute(0.3 + h, 0.4) - fs_two_prev_brute(0.3 - h, 0.4))/(2*h), tolerance = 1e-6)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(a = 0.3, b = 0.4), "b")),
               (fs_two_prev_brute(0.3, 0.4 + h) - fs_two_prev_brute(0.3, 0.4 - h))/(2*h), tolerance = 1e-6)
  hh = 1e-4
  f = function(a, b) fs_two_prev_brute(a, b)
  H = ilike:::evaluate_hessian_log(r, parameters = list(a = 0.3, b = 0.4), variables = c("a", "b"))
  expect_equal(H[1, 1], (f(0.3 + hh, 0.4) - 2*f(0.3, 0.4) + f(0.3 - hh, 0.4))/hh^2, tolerance = 1e-5)
  expect_equal(H[2, 2], (f(0.3, 0.4 + hh) - 2*f(0.3, 0.4) + f(0.3, 0.4 - hh))/hh^2, tolerance = 1e-5)
  expect_equal(H[1, 2], (f(0.3 + hh, 0.4 + hh) - f(0.3 + hh, 0.4 - hh) - f(0.3 - hh, 0.4 + hh) + f(0.3 - hh, 0.4 - hh))/(4*hh^2),
               tolerance = 1e-5)
  expect_equal(H[1, 2], H[2, 1])
  # a transition written as density(…, gradient = autodiff, second_gradient = autodiff): the gradient and
  # second derivatives, one step per observation and through P^2
  mu = c(-0.8, 0.4, 1.7); hh = 1e-4; e2 = c(0, hh, 0)
  for (kind in c("plain", "predictions"))
  {
    written = fs_prev_files(kind, factor = "forward(inner, states = 3)",
                            transition = "density(simulate = cpp::next_x, log = cpp::log_next_x, gradient = autodiff, second_gradient = autodiff)",
                            extra_cpp = c("Parameters next_x(RandomNumberGenerator &rng, const Parameters &parameters) {",
                                          "  return Parameters(\"x\", 1.0); }",
                                          "template <class T> T log_next_x(const ParametersT<T> &proposed, const ParametersT<T> &parameters) {",
                                          "  const T p = parameters[\"p\"][0];",
                                          "  return (value_of(proposed[\"x\"][0]) == value_of(parameters[\"x\"][0])) ? log(1.0 - p) : log(p / 2.0); }"))
    r = suppressMessages(ilike::compile(written))
    power = if (kind == "predictions") 2 else 1
    brute = function(p, mu = c(-0.8, 0.4, 1.7)) fs_prev_brute(p, mu, power = power)
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(p = 0.3, mu = mu))), brute(0.3) + sum(dnorm(mu, 0, 3, log = TRUE)),
                 tolerance = 1e-10)
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(p = 0.3, mu = mu), "p")), (brute(0.3 + h) - brute(0.3 - h))/(2*h),
                 tolerance = 1e-6)
    H = ilike:::evaluate_hessian_log(r, parameters = list(p = 0.3, mu = mu), variables = c("p", "mu"))
    expect_equal(H[1, 1], (brute(0.3 + hh) - 2*brute(0.3) + brute(0.3 - hh))/hh^2, tolerance = 1e-5)
    expect_equal(H[1, 3], (brute(0.3 + hh, mu + e2) - brute(0.3 + hh, mu - e2) - brute(0.3 - hh, mu + e2) + brute(0.3 - hh, mu - e2))/(4*hh^2),
                 tolerance = 1e-5)
    # (C1510) second_gradient = autodiff(reverse): the same second derivatives by forward-over-reverse
    lines = readLines(file.path(dirname(written), "inner.ilike"))
    lines = sub("second_gradient = autodiff)", "second_gradient = autodiff(reverse))", lines, fixed = TRUE)
    writeLines(lines, file.path(dirname(written), "inner.ilike"))
    r = suppressMessages(ilike::compile(written))
    expect_equal(ilike:::evaluate_hessian_log(r, parameters = list(p = 0.3, mu = mu), variables = c("p", "mu")), H, tolerance = 1e-10)
  }
  # the same second derivatives written by hand, second_gradient = cpp::h2
  written = fs_prev_files(factor = "forward(inner, states = 3)",
                          transition = "density(simulate = cpp::next_x, log = cpp::log_next_x, gradient = autodiff, second_gradient = cpp::h2)",
                          extra_cpp = c("Parameters next_x(RandomNumberGenerator &rng, const Parameters &parameters) {",
                                        "  return Parameters(\"x\", 1.0); }",
                                        "template <class T> T log_next_x(const ParametersT<T> &proposed, const ParametersT<T> &parameters) {",
                                        "  const T p = parameters[\"p\"][0];",
                                        "  return (value_of(proposed[\"x\"][0]) == value_of(parameters[\"x\"][0])) ? log(1.0 - p) : log(p / 2.0); }",
                                        "arma::mat h2(const std::string &variable1, const std::string &variable2, const Parameters &proposed, const Parameters &parameters) {",
                                        "  arma::mat block(parameters[variable1].n_elem, parameters[variable2].n_elem, arma::fill::zeros);",
                                        "  if ((variable1 != \"p\") || (variable2 != \"p\")) return block;",
                                        "  const double p = parameters[\"p\"][0];",
                                        "  block(0, 0) = (proposed[\"x\"][0] == parameters[\"x\"][0]) ? -1.0/((1.0 - p)*(1.0 - p)) : -1.0/(p*p);",
                                        "  return block; }"))
  r = suppressMessages(ilike::compile(written))
  brute = function(p, mu = c(-0.8, 0.4, 1.7)) fs_prev_brute(p, mu)
  H = ilike:::evaluate_hessian_log(r, parameters = list(p = 0.3, mu = mu), variables = c("p", "mu"))
  expect_equal(H[1, 1], (brute(0.3 + hh) - 2*brute(0.3) + brute(0.3 - hh))/hh^2, tolerance = 1e-5)
  bad = readLines(file.path(dirname(written), "inner.ilike"))
  bad = ifelse(grepl("^  transition", bad), sub("second_gradient = cpp::h2\\)", "second_gradient = autodiff(finite_difference))", bad), bad)
  writeLines(bad, file.path(dirname(written), "inner.ilike"))
  expect_error(suppressMessages(ilike::compile(written)), "autodiff\\(finite_difference\\) is not available")
})

# the gradient of forward(inner) under sequence = data(...) was that of every
# observation, where its value takes in only those reached: an unadjusted move
# went to the wrong place before the last step. m shifts every measurement's
# mean; the posterior of m given the observations reached, on a grid in R. The
# incoming particles of the next generation are those moved at the point.
test_that("forward(inner): the gradient follows sequence = data(...), observations whole and by shares", {
  skip_on_cran()
  y = c(-1.2, -0.7, 0.4, 4.1, 3.8, 4.4)
  P = fs_P(0.2)
  exact = function(whole, share) {
    m = seq(-8, 8, by = 0.01)
    l = sapply(m, function(m) {
      a = fs_p0; s = 0
      for (t in seq_len(whole + (share > 0)))
      {
        if (t > 1) a = drop(a %*% P)
        a = a*dnorm(y[t], m + fs_mu, 1)^(if (t > whole) share else 1)
        s = s + log(sum(a)); a = a/sum(a)
      }
      s
    }) + dnorm(m, 0, 2, log = TRUE)
    w = exp(l - max(l)); w = w/sum(w)
    c(sum(w*m), sqrt(sum(w*m^2) - sum(w*m)^2))
  }
  dir = tempfile("finite_state_follow"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ categorical([0.5, 0.3, 0.2])", "  transition x = categorical(matrix = [[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]])",
               "  factor obs = density(log = cpp::log_emission, gradient = autodiff, second_gradient = autodiff)", "  time = ssm(i, 0, 5, t, 0, dt, 1, 1)", "}", "cpp {",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)", "{", "  const double means[3] = {-1.0, 0.5, 2.0};",
               "  const int x = int(value_of(parameters[\"x\"][0]));", "  return dnorm(data[\"y\"][0], parameters[\"m\"][0] + means[x - 1], 1.0);", "}", "}"),
             file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  for (case in list(list(whole = 3, share = 0, points = c(0, 3, 4)/6), list(whole = 3, share = 0.5, points = c(0, 1, 2, 3, 3.5, 4)/6)))
  {
    writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  m ~ norm(0, 2)", "  factor lik = forward(inner)", "}",
                 "algorithm smc {", "  move a = unadjusted(langevin(m, 1, 0.3))", "  termination = iterations(40)",
                 paste0("  sequence = data(fraction, [", paste(format(case$points, digits = 15), collapse = ", "), "], factors = [lik], anneal = ", tolower(case$share > 0), ")"),
                 "  particles = 2000", "}"), f)
    suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = paste0("follow", length(case$points)), results_path = dir, seed = 1))
    o = as.data.frame(ilike::load_smc_output(file.path(dir, paste0("follow", length(case$points)))))
    v = o$Value[(o$Target == max(o$Target)) & (o$ParameterName == "m")]
    target = exact(case$whole, case$share)
    # (the step's own bias is under 0.02 in the mean and the sd)
    expect_lt(abs(mean(v) - target[1])/target[2], 0.12)
    expect_equal(sd(v), target[2], tolerance = 0.12)
  }
})

# and its Hessian: one Newton step from each particle, at 3 observations and
# half of the fourth, against steps with derivatives by differences in R
test_that("forward(inner): the Hessian follows sequence = data(...)", {
  y = c(-1.2, -0.7, 0.4, 4.1, 3.8, 4.4)
  P = fs_P(0.2)
  l = function(m) {
    a = fs_p0; s = 0
    for (t in 1:4)
    {
      if (t > 1) a = drop(a %*% P)
      a = a*dnorm(y[t], m + fs_mu, 1)^(if (t == 4) 0.5 else 1)
      s = s + log(sum(a)); a = a/sum(a)
    }
    s + dnorm(m, 0, 2, log = TRUE)
  }
  dir = tempfile("finite_state_newton"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ categorical([0.5, 0.3, 0.2])", "  transition x = categorical(matrix = [[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]])",
               "  factor obs = density(log = cpp::log_emission, gradient = autodiff, second_gradient = autodiff)", "  time = ssm(i, 0, 5, t, 0, dt, 1, 1)", "}", "cpp {",
               "template <class T> T log_emission(const ParametersT<T> &parameters, const Data &data)", "{", "  const double means[3] = {-1.0, 0.5, 2.0};",
               "  const int x = int(value_of(parameters[\"x\"][0]));", "  return dnorm(data[\"y\"][0], parameters[\"m\"][0] + means[x - 1], 1.0);", "}", "}"),
             file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  m ~ norm(0, 2)", "  factor lik = forward(inner)", "}",
               "algorithm smc {", "  move a = newton(m, hessian = model)", "  termination = iterations(1)",
               paste0("  sequence = data(fraction, [", paste(format(c(0, 1, 2, 3, 3.5, 4)/6, digits = 15), collapse = ", "), "], factors = [lik], anneal = true)"),
               "  particles = 200", "}"), f)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "newton", results_path = dir, seed = 1))
  o = as.data.frame(ilike::load_smc_output(file.path(dir, "newton")))
  o = o[o$ParameterName == "m", ]
  before = o$Value[o$Target == max(o$Target) - 1]
  after = unique(o$Value[o$Target == max(o$Target)])
  h = 1e-3
  steps = sapply(before, function(m) m - ((l(m + h) - l(m - h))/(2*h))/((l(m + h) - 2*l(m) + l(m - h))/h^2))
  expect_gt(length(after), 50)
  expect_lt(max(sapply(after, function(m) min(abs(m - steps)))), 1e-4)
})

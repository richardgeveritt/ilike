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
  # gradients: in w (the dirichlet(1, 1, 1) prior adds nothing), sum_i phi[i, k] / (phi w)_i; in mu, through the measurements
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, list(w = w, mu = mu), "w")), as.vector(colSums(phi/as.vector(phi %*% w))),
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

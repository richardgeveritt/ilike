# (dev/algorithms/conditional-smc.md CS2, C325) conditional SMC on the latent
# path of a state-space model: factor latent = ssm(inner, path = x), the
# complete-data density, and move m = conditional_smc(x, particles = N,
# path = ancestral | backward), the x-step of particle Gibbs

csmc_y = c(0.5, 1.0, 0.2, -0.3, 0.8)

# the outer model (a ~ U(0, 1) and the path x of the inner linear-Gaussian
# model: x_0 ~ N(0, 1), x_t = a x_{t-1} + N(0, 0.5), y_t ~ N(x_t, 1)) in a
# temporary directory beside a copy of the inner file
csmc_model = function(move, iterations = 10000, factor = "  factor latent = ssm(inner, path = x)",
                      inner = "lang_algorithmic_inner.ilike")
{
  dir = tempfile("csmc")
  dir.create(dir)
  # (inner: a file of extdata, or the lines of an inner file)
  if (length(inner) == 1)
    file.copy(system.file("extdata", inner, package = "ilike"), file.path(dir, "inner.ilike"))
  else
    writeLines(inner, file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", factor, "}", "algorithm mcmc {", paste0("  move m", seq_along(move), " = ", move),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

# the Kalman (Rauch-Tung-Striebel) smoother of the same model at a (s: the
# sign of the transition at each time, for lang_algorithmic_inner_time.ilike)
csmc_smoother = function(a, y = csmc_y, Q = 0.5, R = 1, s = rep(1, length(y)))
{
  T = length(y); m = P = mp = Pp = numeric(T); A = s*a
  for (t in 1:T) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = A[t]*m[t - 1]; Pp[t] = A[t]^2*P[t - 1] + Q }
    K = Pp[t]/(Pp[t] + R); m[t] = mp[t] + K*(y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) { J = P[t]*A[t + 1]/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  list(mean = ms, var = Ps)
}

test_that("ssm(inner, path = x) is the complete-data density; conditional_smc refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  a = 0.7; x = c(0.3, 0.6, -0.1, 0.2, 0.9)
  f = csmc_model("conditional_smc(x, particles = 10)")
  exact = dunif(a, 0, 1, log = TRUE) + dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], a*x[-5], sqrt(0.5), log = TRUE)) +
    sum(dnorm(csmc_y, x, 1, log = TRUE))
  expect_equal(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = a, x = matrix(x, 5, 1)))),
               exact, tolerance = 1e-10)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(csmc_model("conditional_smc(x)"), "particles = N, the number of particles of the conditional filter, is needed")
  refused(csmc_model("conditional_smc(x, particles = 1)"), "is a whole number of at least 2")
  refused(csmc_model("conditional_smc(x, particles = 5, path = forward)"), "path = ancestral (the chosen particle's ancestors), path = backward (backward sampling) or path = ancestor_sampling")
  refused(csmc_model("conditional_smc(z, particles = 5)"), "no factor ssm(inner, path = z) or pf(inner, …, path = z) holds the latent path z")
  # the path takes the inner state's name
  f = csmc_model("conditional_smc(z, particles = 5)", iterations = 5, factor = "  factor latent = ssm(inner, path = z)")
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                           initial_values = list(list(a = a, z = matrix(0, 5, 1)))),
               "the path takes the name of the inner file's state, which is x", fixed = TRUE)
})

test_that("conditional_smc changes only the path", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  for (path in c("ancestral", "backward")) {
    f = csmc_model(paste0("conditional_smc(x, particles = 5, path = ", path, ")"), iterations = 200)
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    expect_true(all(o$Value[o$ParameterName == "a"] == 0.7))
    expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 1)])), 20)
  }
})

test_that("conditional SMC draws from the smoothing distribution; backward sampling mixes better", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7)
  run = function(move) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model(move))), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[(o$ParameterName == "x") & (o$Iteration > 500), ]
  }
  xx = run("conditional_smc(x, particles = 10, path = backward)")
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - exact$mean)), 0.03)
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, var)/exact$var - 1)), 0.05)
  # three particles: ancestral lines collapse onto the reference path, so x_0
  # rarely changes; backward sampling chooses each time afresh. (C366) with
  # multinomial resampling the collapse is worst (lag-1 0.90); the default,
  # stratified, spreads the copies and helps (0.66); backward 0.36-0.38
  lag1 = function(xx) { v = xx$Value[xx$Dimension == 1]; cor(v[-1], v[-length(v)]) }
  ancestral = run("conditional_smc(x, particles = 3, path = ancestral, resampling_scheme = multinomial)")
  backward = run("conditional_smc(x, particles = 3, path = backward)")
  expect_lt(lag1(backward), 0.5)
  expect_gt(lag1(ancestral), 0.8)
  expect_lt(lag1(run("conditional_smc(x, particles = 3, path = ancestral)")), lag1(ancestral) - 0.1)
  expect_lt(max(abs(tapply(backward$Value, backward$Dimension, mean) - exact$mean)), 0.05)
  expect_lt(max(abs(tapply(ancestral$Value, ancestral$Dimension, mean) - exact$mean)), 0.1)
})

# (dev/algorithms/conditional-smc.md A1) resampling only when the ESS falls
# below half the particles, in a conditional run: the reference's weight enters
# the decision, the reference keeps its ancestor at steps that resample and its
# own line at steps that do not, and the selection uses the weights carried
# since the last resampling. With observation variance 0.2 the filter of ten
# particles resamples at a third to three quarters of the steps.
test_that("conditional SMC with ESS-threshold resampling draws from the smoothing distribution", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7, R = 0.2)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  inner = sub("R(0,0) = 1.0", "R(0,0) = 0.2", inner, fixed = TRUE)
  inner = sub("algorithm filter { particles = 500 }", "algorithm filter {\n  particles = 500\n  resampling = ess(0.5)\n}", inner, fixed = TRUE)
  for (path in c("ancestral", "backward", "ancestor_sampling")) {
    unlink("csmc_output", recursive = TRUE)
    f = csmc_model(paste0("conditional_smc(x, particles = 10, path = ", path, ")"), inner = inner)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o = o[(o$ParameterName == "x") & (o$Iteration > 500), ]
    expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - exact$mean)), 0.03)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/exact$var - 1)), 0.06)
  }
})

# (dev/algorithms/conditional-smc.md B2) a chain started without the path:
# the factor draws one from an unconditional run of its filter at the chain's
# a (ssm: with the inner file's particles, or ssm(…, particles = N); pf: its
# own filter), so x is stored from the first iteration
test_that("conditional SMC without an initial path draws one from an unconditional run", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(f, iterations) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$ParameterName == "x", ]
  }
  x = run(csmc_model("conditional_smc(x, particles = 5, path = backward)", iterations = 20), 20)
  expect_equal(nrow(x), 20*5)
  expect_false(all(x$Value[x$Iteration == 1] == 0))
  x = run(csmc_model("conditional_smc(x, path = backward)", iterations = 20, factor = "  factor latent = pf(inner, particles = 10, path = x)"), 20)
  expect_equal(nrow(x), 20*5)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  inner = inner[!grepl("^algorithm filter", inner)]
  expect_error(run(csmc_model("conditional_smc(x, particles = 5, path = backward)", iterations = 5, inner = inner), 5),
               "give it in initial_values, or give the number of particles of the filter that draws a first path", fixed = TRUE)
  x = run(csmc_model("conditional_smc(x, particles = 5, path = backward)", iterations = 5, inner = inner,
                     factor = "  factor latent = ssm(inner, path = x, particles = 50)"), 5)
  expect_equal(nrow(x), 5*5)
  skip_on_cran()
  exact = csmc_smoother(0.7)
  x = run(csmc_model("conditional_smc(x, particles = 10, path = backward)"), 10000)
  x = x[x$Iteration > 500, ]
  expect_lt(max(abs(tapply(x$Value, x$Dimension, mean) - exact$mean)), 0.03)
  expect_lt(max(abs(tapply(x$Value, x$Dimension, var)/exact$var - 1)), 0.05)
})

# (dev/algorithms/conditional-smc.md B3) a state of several variables: the
# inner file's state is (x, v), moved together by one transition written by
# the user (x' = a x + N(0, 0.5), v' = 0.5 v + N(0, 0.2)), y observing x; the
# path is one outer variable per state variable, ssm(inner, path = [x, v]).
# x's smoothing law is the Kalman smoother's; v's is its own AR(1) law (it is
# not observed): mean 0, variances 1, 0.45, 0.3125, …, and cor(v_1, v_2) = 0.5/sqrt(0.45)
csmc_inner_xv = c("model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
  "  transition x = density(simulate = cpp::simulate_state, log = cpp::log_transition)",
  "  factor obs = linear_gaussian(y, x, matrix = 1, covariance = 1)",
  "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
  "Parameters simulate_state(RandomNumberGenerator &rng, const Parameters &parameters) {",
  "  Parameters out; out[\"x\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, parameters[\"a\"][0]*parameters[\"x\"][0], sqrt(0.5))));",
  "  out[\"v\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.5*parameters[\"v\"][0], sqrt(0.2)))); return out; }",
  "double log_transition(const Parameters &proposed, const Parameters &parameters) {",
  "  return dnorm(proposed[\"x\"][0], parameters[\"a\"][0]*parameters[\"x\"][0], sqrt(0.5)) + dnorm(proposed[\"v\"][0], 0.5*parameters[\"v\"][0], sqrt(0.2)); }",
  "}", "algorithm filter { particles = 500 }")

test_that("a path of several state variables: ssm(inner, path = [x, v]) and conditional_smc([x, v], ...)", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(move, iterations, factor = "  factor latent = ssm(inner, path = [x, v])") {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model(move, iterations = iterations, inner = csmc_inner_xv, factor = factor))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7))))
    ilike::load_mcmc_output("csmc_output")
  }
  o = run("conditional_smc([x, v], path = backward)", 20, factor = "  factor latent = pf(inner, particles = 10, path = [x, v])")
  expect_setequal(unique(o$ParameterName), c("a", "x", "v"))
  refused = function(move, factor, message) expect_error(run(move, 5, factor), message, fixed = TRUE)
  refused("conditional_smc(x, particles = 5)", "  factor latent = ssm(inner, path = [x, v])", "name them all, conditional_smc([x, v], …)")
  refused("conditional_smc(x, particles = 5)", "  factor latent = ssm(inner, path = x)", "which are x, v (give path = [x, v])")
  refused("averaged(norm_rw(a, 0.3), latent = x, points = 5)", "  factor latent = ssm(inner, path = [x, v])", "which averaged(…) does not take yet")
  skip_on_cran()
  exact = csmc_smoother(0.7)
  o = run("conditional_smc([x, v], particles = 10, path = backward)", 10000)
  x = o[(o$ParameterName == "x") & (o$Iteration > 500), ]; v = o[(o$ParameterName == "v") & (o$Iteration > 500), ]
  expect_lt(max(abs(tapply(x$Value, x$Dimension, mean) - exact$mean)), 0.03)
  expect_lt(max(abs(tapply(x$Value, x$Dimension, var)/exact$var - 1)), 0.06)
  expect_lt(max(abs(tapply(v$Value, v$Dimension, mean))), 0.04)
  expect_lt(max(abs(tapply(v$Value, v$Dimension, var)/c(1, 0.45, 0.3125, 0.278125, 0.26953125) - 1)), 0.06)
  expect_equal(cor(v$Value[v$Dimension == 1], v$Value[v$Dimension == 2]), 0.5/sqrt(0.45), tolerance = 0.03)
})

# (CS3, C326) particle Gibbs: conditional_smc on the path with a random walk
# on a (which evaluates the complete-data density: the lecture's collapsed
# step); the posterior of a against the Kalman filter's exact one
test_that("particle Gibbs gives the posterior of the transition coefficient", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  set.seed(3); T = 50; x = numeric(T); x[1] = rnorm(1)
  for (t in 2:T) x[t] = 0.7*x[t - 1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(T), 3)
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:T) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  dir = tempfile("pg"); dir.create(dir)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  # (C402) the Gaussian matrices written as expressions, so the complete-data
  # density has an exact gradient (C++ functions that are not templates have
  # none, and the gradient would be refused)
  inner = sub("matrix = cpp::transition_matrix, covariance = cpp::transition_covariance", "matrix = a, covariance = 0.5", inner, fixed = TRUE)
  inner = sub("matrix = cpp::data_matrix, covariance = cpp::data_covariance", "matrix = 1, covariance = 1", inner, fixed = TRUE)
  writeLines(sub("ssm(i, 0, 4,", paste0("ssm(i, 0, ", T - 1, ","), inner, fixed = TRUE), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  # (E, C369) and with a gradient move on a
  for (move in c("metropolis(norm_rw(a, 0.15))", "metropolis_hastings(langevin(a, 0.01, 1))"))
  {
    writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
                 "model {", "  a ~ unif(0, 1)", "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {",
                 "  move b = conditional_smc(x, particles = 5, path = backward)", paste0("  move c = ", move),
                 "  termination = iterations(10000)", "}"), f)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.5, x = matrix(0, T, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    unlink("csmc_output", recursive = TRUE)
    a = o$Value[(o$ParameterName == "a") & (o$Iteration > 1000)]
    expect_equal(mean(a), m, tolerance = 0.05)
    expect_equal(sd(a), s, tolerance = 0.1)
  }
})

# (E, C369; C402) the gradient of the complete-data density in a parameter:
# with the Gaussian matrices as expressions, exact, against
# sum_t (x_t - a x_{t-1}) x_{t-1} / 0.5; with them as C++ functions that are
# not templates, refused (never differenced by default: the owner,
# 2026-12-03), also when a move asks for it; gradients in the path refused
test_that("ssm(inner, path = x): the gradient in a parameter; refused without exact blocks, and in the path", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  inner = sub("matrix = cpp::transition_matrix, covariance = cpp::transition_covariance", "matrix = a, covariance = 0.5", inner, fixed = TRUE)
  inner = sub("matrix = cpp::data_matrix, covariance = cpp::data_covariance", "matrix = 1, covariance = 1", inner, fixed = TRUE)
  f = csmc_model("metropolis(norm_rw(a, 0.15))", inner = inner)
  # (csmc_gradient is defined further down; nothing is differenced by default now)
  expect_equal(as.numeric(suppressMessages(ilike:::evaluate_gradient_log(f, list(a = 0.3, x = matrix(x, 5, 1)), "a", index = 2L))),
               sum((x[-1] - 0.3*x[-5])*x[-5])/0.5, tolerance = 1e-10)
  expect_error(suppressMessages(ilike:::evaluate_gradient_log(f, list(a = 0.3, x = matrix(x, 5, 1)), "x", index = 2L)),
               "gradients in the path x are not available")
  g = csmc_model("metropolis(norm_rw(a, 0.15))")
  expect_error(suppressMessages(ilike:::evaluate_gradient_log(g, list(a = 0.3, x = matrix(x, 5, 1)), "a", index = 2L)),
               "the gradient of ssm(…, path = x) in a is not available: in its inner model, a measurement (factor 2 of the inner model) and the transition have no exact gradient", fixed = TRUE)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("metropolis_hastings(langevin(a, 0.01, 1))", iterations = 5))),
                                            results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3, x = matrix(x, 5, 1))))),
               "the gradient of ssm(…, path = x) in a is not available", fixed = TRUE)
  # (C403) finite differences chosen on the factor: the blocks without an exact
  # gradient are differenced (a note says so); an unadjusted move refuses that
  unlink("csmc_output", recursive = TRUE)
  h = csmc_model("metropolis(norm_rw(a, 0.15))", factor = "  factor latent = ssm(inner, path = x, gradient = autodiff(finite_difference))")
  expect_message(g <- ilike:::evaluate_gradient_log(h, list(a = 0.3, x = matrix(x, 5, 1)), "a", index = 2L), "finite differences")
  expect_equal(as.numeric(g), sum((x[-1] - 0.3*x[-5])*x[-5])/0.5, tolerance = 1e-6)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("unadjusted(langevin(a, 0.01, 1))", iterations = 5,
                 factor = "  factor latent = ssm(inner, path = x, gradient = autodiff(finite_difference))"))),
                 results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3, x = matrix(x, 5, 1))))),
               "unadjusted moves need exact gradients", fixed = TRUE)
  expect_error(suppressMessages(ilike::compile(csmc_model("metropolis(norm_rw(a, 0.15))", factor = "  factor latent = ssm(inner, path = x, gradient = autodiff)"))),
               "gradient = autodiff(finite_difference) differences the parts", fixed = TRUE)
  expect_error(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, particles = 5, gradient = autodiff(finite_difference))"))),
               "set it on the factor (ssm(inner, path = x, gradient = autodiff(finite_difference)))", fixed = TRUE)
})

# (C375, dev/algorithms/conditional-smc.md E (b)) exact gradients block by
# block: a transition written by the user with its gradient (density(…,
# gradient = cpp::h), h(variable, proposed_parameters, parameters)), Gaussian
# transitions and data models whose functions are templates on the number type
# (template <class T> MatrixT<T> A(const ParametersT<T> &), ValuesT<T> for a
# nonlinear mean). Five observations y, path x fixed; exact gradients:
# transition x_t = a x_{t-1} + N(0, s): sum_t (r_t x_{t-1})/s and
# sum_t (r_t^2/(2 s^2) - 1/(2 s)), r_t = x_t - a x_{t-1}; data y_t ~ N(b x_t, 1):
# sum_t (y_t - b x_t) x_t
csmc_exact_inner = function(transition, obs) c("data { vector y }", "model {", "  x ~ norm(0, 1)",
  paste0("  transition x = ", transition), paste0("  factor obs = ", obs), "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
  "Parameters sim(RandomNumberGenerator &rng, const Parameters &parameters) {",
  "  Parameters out; out[\"x\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, parameters[\"a\"][0]*parameters[\"x\"][0], sqrt(0.5)))); return out; }",
  "template <class T> T logf(const ParametersT<T> &proposed_parameters, const ParametersT<T> &parameters) {",
  "  return dnorm(proposed_parameters[\"x\"][0], parameters[\"a\"][0]*parameters[\"x\"][0], sqrt(0.5)); }",
  "arma::mat h(const std::string &variable, const Parameters &proposed_parameters, const Parameters &parameters) {",
  "  if (variable != \"a\") return arma::zeros(arma::size(parameters[variable]));",
  "  double r = proposed_parameters[\"x\"][0] - parameters[\"a\"][0]*parameters[\"x\"][0];",
  "  return arma::mat(1, 1, arma::fill::value(r*parameters[\"x\"][0]/0.5)); }",
  "template <class T> MatrixT<T> A(const ParametersT<T> &parameters) { MatrixT<T> m(1, 1); m(0, 0) = parameters[\"a\"][0]; return m; }",
  "template <class T> MatrixT<T> Q(const ParametersT<T> &parameters) { MatrixT<T> m(1, 1); m(0, 0) = parameters[\"s\"][0]; return m; }",
  "template <class T> ValuesT<T> hy(const ParametersT<T> &parameters) { ValuesT<T> out; out[\"y\"] = std::vector<T>{parameters[\"b\"][0]*parameters[\"x\"][0]}; return out; }",
  "}", "algorithm filter { particles = 100 }")

csmc_exact_outer = function(parameters, move = "metropolis(norm_rw(a, 0.15))", iterations = 10)
  c('import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"), "model {",
    paste0("  ", parameters, " ~ norm(0.5, 1)"), "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {",
    paste0("  move c = ", move), paste0("  termination = iterations(", iterations, ")"), "}")

test_that("ssm(inner, path = x): exact gradients from the user's transition gradient and from templated Gaussian functions", {
  dir = tempfile("exact"); dir.create(dir)
  on.exit(unlink(c(dir, "csmc_output"), recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); r = x[-1] - 0.3*x[-5]
  f = file.path(dir, "outer.ilike")
  gradient = function(at, variable) {
    messages = character(0)
    # (each parameter's prior statement is a factor: the ssm factor is the last)
    g = withCallingHandlers(ilike:::evaluate_gradient_log(f, c(at, list(x = matrix(x, 5, 1))), variable, index = length(at) + 1L),
                            message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
    expect_false(any(grepl("finite differences", messages)))
    as.numeric(g)
  }
  writeLines(csmc_exact_inner("density(simulate = cpp::sim, log = cpp::logf, gradient = cpp::h)",
                              "nonlinear_gaussian(y, function = cpp::hy, covariance = 1)"), file.path(dir, "inner.ilike"))
  writeLines(csmc_exact_outer(c("a", "b")), f)
  expect_equal(gradient(list(a = 0.3, b = 0.6), "a"), sum(r*x[-5])/0.5, tolerance = 1e-10)
  expect_equal(gradient(list(a = 0.3, b = 0.6), "b"), sum((csmc_y - 0.6*x)*x), tolerance = 1e-10)
  writeLines(csmc_exact_inner("linear_gaussian(matrix = cpp::A, covariance = cpp::Q)", "linear_gaussian(y, x, matrix = 1, covariance = 1)"),
             file.path(dir, "inner.ilike"))
  writeLines(csmc_exact_outer(c("a", "s")), f)
  expect_equal(gradient(list(a = 0.3, s = 0.5), "a"), sum(r*x[-5])/0.5, tolerance = 1e-10)
  expect_equal(gradient(list(a = 0.3, s = 0.5), "s"), sum(r^2/(2*0.25) - 1/(2*0.5)), tolerance = 1e-10)
  # an unadjusted move may use the exact gradient
  writeLines(csmc_exact_outer(c("a", "s"), "unadjusted(langevin(a, 0.01, 1))", 50), f)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.3, s = 0.5, x = matrix(x, 5, 1)))))
  a = ilike::load_mcmc_output("csmc_output")
  expect_true(all(is.finite(a$Value[a$ParameterName == "a"])))
  # (C377) and beside conditional SMC on the path, which reads no cached factor value
  writeLines(sub("  move c = ", "  move b = conditional_smc(x, particles = 5)\n  move c = ",
                 csmc_exact_outer(c("a", "s"), "unadjusted(langevin(a, 0.01, 1))", 50), fixed = TRUE), f)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.3, s = 0.5, x = matrix(x, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(is.finite(o$Value[o$ParameterName == "a"])))
  expect_gt(length(unique(o$Value[o$ParameterName == "x"])), 5)
})

# (C376, dev/algorithms/conditional-smc.md E (c)) the matrices and
# covariances of Gaussian models written as expressions of the parameters:
# exact gradients by the model statements' adjoint code (no note of finite
# differences), reads filled in, and the refusals (made before any compiling)
test_that("ssm(inner, path = x): Gaussian matrices and covariances written as expressions have exact gradients", {
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); r = x[-1] - 0.3*x[-5]
  f = file.path(dir, "outer.ilike"); inner = file.path(dir, "inner.ilike")
  gradient = function(at, variable, index) {
    messages = character(0)
    g = withCallingHandlers(ilike:::evaluate_gradient_log(f, at, variable, index = index),
                            message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
    expect_false(any(grepl("finite differences", messages)))
    as.numeric(g)
  }
  # the transition's matrix and covariance, and a nonlinear data model's covariance
  writeLines(csmc_exact_inner("linear_gaussian(matrix = a, covariance = s^2)",
                              "nonlinear_gaussian(y, function = cpp::hy, covariance = exp(2*l))"), inner)
  writeLines(csmc_exact_outer(c("a", "s", "b", "l")), f)
  at = list(a = 0.3, s = 0.7, b = 0.6, l = -0.2, x = matrix(x, 5, 1)); e = csmc_y - 0.6*x
  expect_equal(gradient(at, "a", 5L), sum(r*x[-5])/0.49, tolerance = 1e-10)
  expect_equal(gradient(at, "s", 5L), sum(r^2/0.7^3 - 1/0.7), tolerance = 1e-10)
  expect_equal(gradient(at, "l", 5L), sum(e^2/exp(-0.4) - 1), tolerance = 1e-10)
  # (and the log density: the nonlinear data model's covariance is a function
  # of the parameters, not of its mean, C376)
  value = suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at, index = 5L))
  expect_equal(as.numeric(value), dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], 0.3*x[-5], 0.7, log = TRUE)) +
               sum(dnorm(csmc_y, 0.6*x, exp(-0.2), log = TRUE)), tolerance = 1e-10)
  # a matrix given by rows of expressions, with two states
  two = function(matrix, extra = "") c("data { vector y }", "model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
    paste0("  transition x = linear_gaussian(state = [x, v], matrix = ", matrix, ", covariance = s", extra, ")"),
    "  transition v = linear_gaussian(matrix = 0.5, covariance = 1)",
    "  factor obs = linear_gaussian(y, x, matrix = 1, covariance = 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}",
    "algorithm filter { particles = 100 }")
  writeLines(two("[[a, 1 - a]]"), inner)
  writeLines(sub("path = x", "path = [x, v]", csmc_exact_outer(c("a", "s"))), f)
  v = c(-0.3, 0.2, 0.1, -0.4, 0); r = x[-1] - 0.3*x[-5] - 0.7*v[-5]
  at = list(a = 0.3, s = 0.6, x = matrix(x, 5, 1), v = matrix(v, 5, 1))
  expect_equal(gradient(at, "a", 3L), sum(r*(x[-5] - v[-5]))/0.6, tolerance = 1e-10)
  expect_equal(gradient(at, "s", 3L), sum(r^2/(2*0.36) - 1/(2*0.6)), tolerance = 1e-10)
  # (the reads are known: filled in, so a filter computes the matrices once per run)
  recipe = suppressMessages(ilike::compile(inner))
  expect_setequal(unlist(recipe$transition_model[[1]]$linear_gaussian_transition_reads), c("a", "s"))
  # refused: reading the state, reads written beside expressions, data given at run time
  refused = function(matrix, extra, message) {
    writeLines(two(matrix, extra), inner)
    expect_error(suppressMessages(ilike::compile(inner)), message, fixed = TRUE)
  }
  refused("[[a*v, 1 - a]]", "", "reads the state v")
  refused("[[a, 1 - a]]", ", reads = [a, s]", "reads is not needed here")
  refused("[[y, 1 - a]]", "", "reads data given at run time")
})

# (C380, the E (c) extensions) the mean of nonlinear_gaussian as an
# expression, diag(…) of expressions or of a vector parameter, and a matrix
# parameter by name: exact gradients (no note of finite differences)
csmc_two_state = function(covariance) c("data { vector y }", "model {", "  for (k in 1:2) x[k] ~ norm(0, 1)",
  paste0("  transition x = linear_gaussian(matrix = [[a, 0], [0, 0.5]], covariance = ", covariance, ")"),
  "  factor obs = linear_gaussian(y, x, matrix = [[1, 0]], covariance = 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}",
  "algorithm filter { particles = 100 }")

csmc_gradient = function(f, at, variable, index) {
  messages = character(0)
  g = withCallingHandlers(ilike:::evaluate_gradient_log(f, at, variable, index = index),
                          message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_false(any(grepl("finite differences", messages)))
  as.numeric(g)
}

test_that("ssm(inner, path = x): a nonlinear_gaussian mean written as an expression, and diag(…) of expressions", {
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  f = file.path(dir, "outer.ilike"); inner = file.path(dir, "inner.ilike")
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); r = x[-1] - 0.3*x[-5]; e = csmc_y - 0.6*x
  writeLines(c("data { vector y }", "model {", "  x ~ norm(0, 1)", "  transition x = nonlinear_gaussian(function = a*x, covariance = 0.5)",
               "  factor obs = nonlinear_gaussian(y, function = b*x, covariance = exp(2*l))", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}",
               "algorithm filter { particles = 100 }"), inner)
  writeLines(csmc_exact_outer(c("a", "b", "l")), f)
  at = list(a = 0.3, b = 0.6, l = -0.2, x = matrix(x, 5, 1))
  expect_equal(csmc_gradient(f, at, "a", 4L), sum(r*x[-5])/0.5, tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "b", 4L), sum(e*x)/exp(-0.4), tolerance = 1e-10)
  value = suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at, index = 4L))
  expect_equal(as.numeric(value), dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], 0.3*x[-5], sqrt(0.5), log = TRUE)) +
               sum(dnorm(csmc_y, 0.6*x, exp(-0.2), log = TRUE)), tolerance = 1e-10)
  # diag of expressions, on a state of two elements
  X = cbind(x, c(-0.3, 0.2, 0.1, -0.4, 0)); R1 = X[-1, 1] - 0.3*X[-5, 1]; R2 = X[-1, 2] - 0.5*X[-5, 2]
  writeLines(csmc_two_state("diag([s1, s2^2])"), inner)
  writeLines(csmc_exact_outer(c("a", "s1", "s2")), f)
  at = list(a = 0.3, s1 = 0.6, s2 = 0.8, x = X)
  expect_equal(csmc_gradient(f, at, "s1", 4L), sum(R1^2/(2*0.36) - 1/(2*0.6)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "s2", 4L), sum(R2^2/0.8^3 - 1/0.8), tolerance = 1e-10)
  # refused: a mean as an expression for several data variables
  writeLines(c("data { vector y \n vector w }", "model {", "  x ~ norm(0, 1)", "  transition x = nonlinear_gaussian(function = a*x, covariance = 0.5)",
               "  factor obs = nonlinear_gaussian([y, w], function = b*x, covariance = 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}"), inner)
  expect_error(suppressMessages(ilike::compile(inner)), "a mean written as an expression gives one variable", fixed = TRUE)
})

test_that("ssm(inner, path = x): diag(v) of a vector parameter and a covariance matrix parameter by name", {
  skip_on_cran()
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  f = file.path(dir, "outer.ilike"); inner = file.path(dir, "inner.ilike")
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); X = cbind(x, c(-0.3, 0.2, 0.1, -0.4, 0))
  R1 = X[-1, 1] - 0.3*X[-5, 1]; R2 = X[-1, 2] - 0.5*X[-5, 2]
  outer = function(priors) c('import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
    "model {", priors, "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {", "  move c = metropolis(norm_rw(a, 0.15))",
    "  termination = iterations(10)", "}")
  writeLines(csmc_two_state("diag(v)"), inner)
  writeLines(outer(c("  a ~ norm(0.5, 1)", "  for (k in 1:2) v[k] ~ unif(0.1, 2)")), f)
  expect_equal(csmc_gradient(f, list(a = 0.3, v = matrix(c(0.6, 0.64), 2, 1), x = X), "v", 2L),
               c(sum(R1^2/(2*0.36) - 1/(2*0.6)), sum(R2^2/(2*0.64^2) - 1/(2*0.64))), tolerance = 1e-10)
  writeLines(csmc_two_state("S"), inner)
  writeLines(outer(c("  a ~ norm(0.5, 1)", "  for (k in 1:2) for (j in 1:2) S[k, j] ~ norm(0, 1)")), f)
  S = matrix(c(0.6, 0.1, 0.1, 0.64), 2, 2); Si = solve(S); G = matrix(0, 2, 2)
  for (t in 1:4) { rr = c(R1[t], R2[t]); G = G + (Si %*% rr %*% t(rr) %*% Si - Si)/2 }
  expect_equal(csmc_gradient(f, list(a = 0.3, S = S, x = X), "S", 2L), as.numeric(G), tolerance = 1e-10)
})

# (C388) matrix arithmetic in Gaussian matrices, lowered element by element
# (a scalar times a matrix, sums of matrices, negation), and a deterministic
# node read whole: exact gradients against analytic ones
test_that("ssm(inner, path = x): matrix arithmetic and a deterministic node read whole in a covariance", {
  skip_on_cran()
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  f = file.path(dir, "outer.ilike"); inner = file.path(dir, "inner.ilike")
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); X = cbind(x, c(-0.3, 0.2, 0.1, -0.4, 0))
  R1 = X[-1, 1] - 0.3*X[-5, 1]; R2 = X[-1, 2] - 0.5*X[-5, 2]
  # the gradient of a diagonal covariance diag(c1, c2) with derivatives d1, d2
  diagonal = function(c1, c2, d1, d2) sum((R1^2/(2*c1^2) - 1/(2*c1))*d1 + (R2^2/(2*c2^2) - 1/(2*c2))*d2)
  at = list(a = 0.3, s1 = 0.6, s2 = 0.8, x = X)
  writeLines(csmc_exact_outer(c("a", "s1", "s2")), f)
  writeLines(csmc_two_state("s1^2 * diag(2)"), inner)
  expect_equal(csmc_gradient(f, at, "s1", 4L), diagonal(0.36, 0.36, 1.2, 1.2), tolerance = 1e-10)
  writeLines(csmc_two_state("0.1*[[1, 0], [0, 1]] - (-diag([s1, s2^2]))"), inner)
  expect_equal(csmc_gradient(f, at, "s1", 4L), diagonal(0.7, 0.74, 1, 0), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "s2", 4L), diagonal(0.7, 0.74, 0, 1.6), tolerance = 1e-10)
  # Q[i, j] = s2^(i + j) + 0.5 i j, read whole
  model = csmc_two_state("Q")
  writeLines(append(model, "  for (i in 1:2) for (j in 1:2) Q[i, j] <- s2^(i + j) + 0.5*i*j", after = 3), inner)
  Q = matrix(c(0.8^2 + 0.5, 0.8^3 + 1, 0.8^3 + 1, 0.8^4 + 2), 2, 2); Qi = solve(Q); G = matrix(0, 2, 2)
  for (t in 1:4) { rr = c(R1[t], R2[t]); G = G + (Qi %*% rr %*% t(rr) %*% Qi - Qi)/2 }
  expect_equal(csmc_gradient(f, at, "s2", 4L), sum(G*matrix(c(1.6, 1.92, 1.92, 2.048), 2, 2)), tolerance = 1e-10)
  # (C407) a product of matrices, %*%: Q = L %*% L' written out, L = [[s1, 0], [0.5, s2]]
  writeLines(csmc_two_state("[[s1, 0], [0.5, s2]] %*% [[s1, 0.5], [0, s2]]"), inner)
  Q = matrix(c(0.36, 0.3, 0.3, 0.25 + 0.64), 2, 2); Qi = solve(Q); G = matrix(0, 2, 2)
  for (t in 1:4) { rr = c(R1[t], R2[t]); G = G + (Qi %*% rr %*% t(rr) %*% Qi - Qi)/2 }
  expect_equal(csmc_gradient(f, at, "s1", 4L), sum(G*matrix(c(1.2, 0.5, 0.5, 0), 2, 2)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "s2", 4L), sum(G*matrix(c(0, 0, 0, 1.6), 2, 2)), tolerance = 1e-10)
  # (M5a) the same Q written with t(): its elements' indices swapped
  writeLines(csmc_two_state("[[s1, 0], [0.5, s2]] %*% t([[s1, 0], [0.5, s2]])"), inner)
  expect_equal(csmc_gradient(f, at, "s1", 4L), sum(G*matrix(c(1.2, 0.5, 0.5, 0), 2, 2)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "s2", 4L), sum(G*matrix(c(0, 0, 0, 1.6), 2, 2)), tolerance = 1e-10)
})

test_that("Gaussian matrices: the refusals of matrix arithmetic", {
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = file.path(dir, "inner.ilike")
  refused = function(covariance, message) {
    writeLines(csmc_two_state(covariance), inner)
    expect_error(suppressMessages(ilike::compile(inner)), message, fixed = TRUE)
  }
  refused("diag([s1, s2]) * diag([s1, s2])", "between two matrices is not available (the matrix product is written %*%)")
  refused("diag([s1, s2]) + diag([s1, s2, s1])", "are matrices of different sizes (2 x 2 and 3 x 3)")
  refused("diag(2)^s1", "is available on scalars only")
  refused("diag(2) %*% diag(3)", "the two sides of %*% do not conform (2 x 2 and 3 x 3)")
  refused("diag(2) / diag([s1, s1])", "a matrix can be divided only by a scalar")
  # (M5b, M5c) solve() only of numbers here, and no matrix node
  refused("solve(diag([s1, s2]))", "solve(…) here only of numbers (folded when compiling)")
  model = csmc_two_state("Q")
  writeLines(append(model, "  Q <- t([[s1, 0], [0.5, s2]]) %*% [[s1, 0], [0.5, s2]]", after = 3), inner)
  expect_error(suppressMessages(ilike::compile(inner)), "the matrix node Q cannot be read here", fixed = TRUE)
})

# (C376) an expression and the template it replaces give the same chains;
# a matrix that reads the time index (no reads cache) gives the Kalman
# filter's likelihood computed by hand
test_that("Gaussian matrices written as expressions: the template's chains, and a matrix varying with time", {
  skip_on_cran()
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(c(dir, "expr_output"), recursive = TRUE), add = TRUE)
  inner = function(matrix) c("data { vector y }", "model {", "  x ~ norm(0, 1)",
    paste0("  transition x = linear_gaussian(matrix = ", matrix, ", covariance = s)"),
    "  factor obs = linear_gaussian(y, x, matrix = 1, covariance = 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
    "template <class T> MatrixT<T> A(const ParametersT<T> &parameters) { MatrixT<T> m(1, 1); m(0, 0) = parameters[\"a\"][0]; return m; }",
    "}", "algorithm filter { particles = 50 }")
  outer = function(filter) c('import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
    "model {", "  a ~ norm(0.5, 1)", "  s ~ unif(0.1, 2)", paste0("  factor l = ", filter, "(inner)"), "}", "algorithm mcmc {",
    "  move c = metropolis(norm_rw(a, 0.2))", "  termination = iterations(200)", "}")
  f = file.path(dir, "outer.ilike")
  chain = function(matrix) {
    writeLines(inner(matrix), file.path(dir, "inner.ilike")); writeLines(outer("pf"), f)
    unlink("expr_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "expr_output", seed = 3,
                                 initial_values = list(list(a = 0.3, s = 0.5))))
    o = ilike::load_mcmc_output("expr_output"); o$Value[o$ParameterName == "a"]
  }
  expect_identical(chain("a"), chain("cpp::A"))
  writeLines(inner("a*t"), file.path(dir, "inner.ilike")); writeLines(outer("kf"), f)
  ll = ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = 0.3, s = 0.5), index = 2L)
  m = 0; P = 1; L = 0
  for (k in 1:5) {
    if (k > 1) { m = 0.3*(k - 1)*m; P = (0.3*(k - 1))^2*P + 0.5 }
    S = P + 1; L = L + dnorm(csmc_y[k], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[k] - m); P = (1 - K)*P
  }
  expect_equal(as.numeric(ll), L, tolerance = 1e-10)
})

# (C375) the long checks: the transition's gradient by automatic
# differentiation of its templated log density; particle Gibbs with MALA on a,
# the transition matrix a template, against the Kalman filter's posterior (the
# fifty observations of "particle Gibbs gives the posterior …"); an unadjusted
# Langevin move on a with the path fixed, against p(a | x, y), Gaussian with
# a ~ N(0.5, 1), whose variance the move inflates by 1/(1 - h/(4 sigma^2))
# (the discretisation's own bias, h = 0.01)
test_that("ssm(inner, path = x) with exact gradients: autodiff of the transition, MALA in particle Gibbs, unadjusted Langevin", {
  skip_on_cran()
  dir = tempfile("exact"); dir.create(dir)
  on.exit(unlink(c(dir, "csmc_output"), recursive = TRUE), add = TRUE)
  x5 = c(0.1, 0.4, -0.2, 0.3, 0.5)
  writeLines(csmc_exact_inner("density(simulate = cpp::sim, log = cpp::logf, gradient = autodiff)",
                              "linear_gaussian(y, x, matrix = 1, covariance = 1)"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(csmc_exact_outer("a"), f)
  messages = character(0)
  g = withCallingHandlers(ilike:::evaluate_gradient_log(f, list(a = 0.3, x = matrix(x5, 5, 1)), "a", index = 2L),
                          message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_equal(as.numeric(g), sum((x5[-1] - 0.3*x5[-5])*x5[-5])/0.5, tolerance = 1e-10)
  expect_false(any(grepl("finite differences", messages)))
  set.seed(3); T = 50; x = numeric(T); x[1] = rnorm(1)
  for (t in 2:T) x[t] = 0.7*x[t - 1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(T), 3)
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:T) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  inner = sub("ssm(i, 0, 4,", paste0("ssm(i, 0, ", T - 1, ","), csmc_exact_inner("linear_gaussian(matrix = cpp::A, covariance = 0.5)",
                                                                                 "linear_gaussian(y, x, matrix = 1, covariance = 1)"), fixed = TRUE)
  writeLines(inner, file.path(dir, "inner.ilike"))
  run = function(prior, moves, initial, iterations = 10000) {
    writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
                 "model {", paste0("  a ~ ", prior), "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {",
                 moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(initial)))
    o = ilike::load_mcmc_output("csmc_output")
    o$Value[(o$ParameterName == "a") & (o$Iteration > iterations/10)]
  }
  a = run("unif(0, 1)", c("  move b = conditional_smc(x, particles = 5, path = backward)", "  move c = metropolis_hastings(langevin(a, 0.01, 1))"),
          list(a = 0.5, x = matrix(0, T, 1)))
  expect_equal(mean(a), m, tolerance = 0.05)
  expect_equal(sd(a), s, tolerance = 0.1)
  precision = 1 + sum(x[-T]^2)/0.5
  a = run("norm(0.5, 1)", "  move c = unadjusted(langevin(a, 0.01, 1))", list(a = 0.5, x = matrix(x, T, 1)))
  expect_equal(mean(a), (0.5 + sum(x[-1]*x[-T])/0.5)/precision, tolerance = 0.02)
  expect_equal(var(a), (1/precision)/(1 - 0.01*precision/4), tolerance = 0.1)
  # (C377) unadjusted Langevin on a beside conditional SMC on x (particle
  # Gibbs with an unadjusted theta-step), a ~ N(0.5, 1): the Kalman filter's
  # posterior up to the move's own bias (with h = 0.002 the sd about 4% above
  # and the mean about 0.01 below, from 100,000 iterations; MALA with the
  # same step: exact)
  lp = sapply(grid <- seq(-0.4995, 1.4995, by = 0.001), kf_loglik) + dnorm(grid, 0.5, 1, log = TRUE)
  p = exp(lp - max(lp)); p = p/sum(p); m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  a = run("norm(0.5, 1)", c("  move b = conditional_smc(x, particles = 5, path = backward)", "  move c = unadjusted(langevin(a, 0.002, 1))"),
          list(a = 0.5, x = matrix(0, T, 1)), iterations = 40000)
  expect_equal(mean(a), m, tolerance = 0.05)
  expect_equal(sd(a), s, tolerance = 0.1)
})

# (CS5, C328) ancestor sampling (PGAS) on the ssm path, and conditional moves
# mixed with PMMH moves on a pf(…, path = x) factor (the move replaces the
# factor's run, so later PMMH moves compare against its estimate)
test_that("conditional_smc: PGAS and the mixture with PMMH, refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  pf_factor = "  factor latent = pf(inner, particles = 10, path = x)"
  expect_error(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, path = ancestor_sampling)", factor = pf_factor))),
               "path = ancestor_sampling is not available on pf(…, path = x)", fixed = TRUE)
  f = csmc_model("conditional_smc(x, particles = 5)", iterations = 5, factor = pf_factor)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                            initial_values = list(list(a = 0.7, x = matrix(0, 5, 1))))),
               "on pf(…, path = x) the conditional run is the factor's, with 10 particles", fixed = TRUE)
})

test_that("PGAS draws from the smoothing distribution; PMMH mixed with conditional moves gives the joint posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, particles = 3, path = ancestor_sampling)"))),
                               results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  xx = o[(o$ParameterName == "x") & (o$Iteration > 500), ]
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - exact$mean)), 0.05)
  v = xx$Value[xx$Dimension == 1]
  expect_lt(cor(v[-1], v[-length(v)]), 0.5)
  # PMMH on a with conditional moves on x: a's posterior from the Kalman filter
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  f = csmc_model(c("metropolis(unif_rw(a, 0.3))", "conditional_smc(x, path = backward)"), iterations = 4000,
                 factor = "  factor latent = pf(inner, particles = 10, path = x)")
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  a = o$Value[(o$ParameterName == "a") & (o$Iteration > 400)]
  expect_equal(mean(a), m, tolerance = 0.08)
  expect_equal(sd(a), s, tolerance = 0.12)
})

# (U8, C330) AIS-cSMC (Yildirim, Andrieu & Doucet, arXiv 1809.02527): the
# annealed move on the parameter path with conditional_smc as the latent
# kernel at each bridge; the kernel must be reversible
test_that("AIS-cSMC: annealed with a conditional SMC kernel; non-reversible kernels refused", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = csmc_model(c("conditional_smc(x, particles = 5, path = ancestor_sampling)", "annealed(norm_rw(a, 0.3), bridges = 2, kernel = m1)"),
                 iterations = 5)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                            initial_values = list(list(a = 0.5, x = matrix(0, 5, 1))))),
               "conditional_smc with path = ancestor_sampling is not known to be reversible", fixed = TRUE)
  skip_on_cran()
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  f = csmc_model(c("conditional_smc(x, particles = 5, path = backward)", "annealed(unif_rw(a, 0.3), bridges = 3, kernel = m1)"),
                 iterations = 4000)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  a = o$Value[(o$ParameterName == "a") & (o$Iteration > 400)]
  expect_equal(mean(a), m, tolerance = 0.06)
  expect_equal(sd(a), s, tolerance = 0.1)
})

# (U8, C331) MHAAR-RB and MHAAR-S for state-space models (2101.01253 §4,
# Algorithms 7 and 8): averaged(proposal, latent = x, points = M[, paths = N])
# on the path of ssm(inner, path = x), the acceptance ratio averaged over the
# paths of a conditional SMC (all M^T, or N drawn by backward sampling)
test_that("MHAAR-RB and MHAAR-S for state-space models", {
  expect_error(suppressMessages(ilike::compile(csmc_model("averaged(unif_rw(a, 0.3), latent = x, points = 1)"))),
               "is a whole number of at least 2", fixed = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1, 2] }", "model {", "  theta ~ norm(0, 3)", "  for (t in 1:2) z[t] ~ norm(theta, 1)",
               "  for (t in 1:2) y[t] ~ norm(z[t], 1)", "}", "algorithm mcmc {",
               "  move m = averaged(norm_rw(theta, 0.3), latent = z, points = 3, paths = 2)", "}"), f)
  expect_error(ilike::compile(f), "averaged(…, paths = N) is for a latent path held by ssm(inner, path = z)", fixed = TRUE)
  # (C378) at = midpoint: with no refresh ((C379) on independent latents too)
  writeLines(sub("points = 3, paths = 2", "points = 3, at = midpoint, refresh = true", readLines(f), fixed = TRUE), f)
  expect_error(ilike::compile(f), "a rejection cannot refresh the latent variable", fixed = TRUE)
  expect_error(suppressMessages(ilike::compile(csmc_model("averaged(unif_rw(a, 0.3), latent = x, points = 5, at = midpoint, refresh = true)"))),
               "a rejection cannot refresh the path", fixed = TRUE)
  expect_error(suppressMessages(ilike::compile(csmc_model("averaged(unif_rw(a, 0.3), latent = x, points = 5, at = proposed)"))),
               "averaged(…, at = current | midpoint)", fixed = TRUE)
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  # ((C378) and with the conditional run at the midpoint)
  for (move in c("averaged(unif_rw(a, 0.3), latent = x, points = 5)", "averaged(unif_rw(a, 0.3), latent = x, points = 5, paths = 3)",
                 "averaged(unif_rw(a, 0.3), latent = x, points = 5, at = midpoint)",
                 "averaged(unif_rw(a, 0.3), latent = x, points = 5, paths = 3, at = midpoint)")) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model(move, iterations = 6000))), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    a = o$Value[(o$ParameterName == "a") & (o$Iteration > 500)]
    expect_equal(mean(a), m, tolerance = 0.06)
    expect_equal(sd(a), s, tolerance = 0.1)
  }
})

# (dev/algorithms/conditional-smc.md, the time-dependent transitions check)
# after a run the stored particles all see the filter's last time, so backward
# and ancestor sampling evaluated a transition that reads the time at the
# wrong time, and backward sampling on a kept (compacted) run did not find
# the time at all; SMC::set_generation_context sets each generation's
csmc_time_sign = ifelse((0:4) %% 2 == 0, 1, -1)

test_that("backward sampling on a kept run finds the time of a time-dependent transition", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = csmc_model(c("metropolis(unif_rw(a, 0.3))", "sample_path(x, path = backward)"), iterations = 50,
                 factor = "  factor latent = pf(inner, particles = 10, path = x)", inner = "lang_algorithmic_inner_time.ilike")
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.9, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 1)])), 5)
})

test_that("backward and ancestor sampling with a time-dependent transition draw from the smoothing distribution", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.9, s = csmc_time_sign)
  for (path in c("backward", "ancestor_sampling")) {
    unlink("csmc_output", recursive = TRUE)
    f = csmc_model(paste0("conditional_smc(x, particles = 10, path = ", path, ")"), inner = "lang_algorithmic_inner_time.ilike")
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.9, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o = o[(o$ParameterName == "x") & (o$Iteration > 500), ]
    # (evaluated at the last time, as before the fix, x_0's mean was 0.27 against 0.00)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - exact$mean)), 0.05)
  }
})

# (dev/algorithms/conditional-smc.md CS2b-2) conditional_smc(u) on integrate u
# with smc(…, keep = true): the factor's SMC sampler run conditionally on the
# lineage of a final point of its current run, which becomes the factor's run
# (theta ~ N(0, 1), u ~ N(theta, 1), y = 1.5 ~ N(u, 1): theta | y ~ N(0.5, 2/3),
# u | y ~ N(1, 2/3), u | theta = 0.5, y ~ N(1, 1/2))
csmc_sampler_model = function(moves, iterations = 200, settings = ", keep = true", particles = 5)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)",
               paste0("  integrate u with smc(particles = ", particles, ", move = metropolis(norm_rw(u, 1)), ",
                      "sequence = annealing(power, [0, 0.25, 0.5, 1]), termination = iterations(1)", settings, ")"),
               "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}", "algorithm mcmc {", paste0("  move m", seq_along(moves), " = ", moves),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

test_that("conditional_smc on an SMC sampler: refusals, and the move changes only u", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(csmc_sampler_model("conditional_smc(u)", settings = ""), "the sampler's runs must be kept")
  refused(csmc_sampler_model("conditional_smc(u)", settings = ", target = cess(0.9), keep = true"), "an adaptive sequence (target = …)")
  f = csmc_sampler_model("conditional_smc(u)")
  writeLines(sub("metropolis(norm_rw(u, 1))", "metropolis(norm_rw(u, 1), smc_adapt = gaussian(2.38))", readLines(f), fixed = TRUE), f)
  refused(f, "moves tuned from the population (smc_adapt)")
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model("conditional_smc(u, path = backward)", iterations = 5))),
                           results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))),
               "path = backward is for a particle filter", fixed = TRUE)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model("conditional_smc(u)"))), results_name = "csmc_output",
                               seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(o$Value[o$ParameterName == "theta"] == 0.5))
  expect_gt(length(unique(o$Value[o$ParameterName == "u"])), 50)
  # (a fault found while coupling this move for unbiased MCMC: with the factors' outputs not written, the kept
  # run's generations had no points, and the move stopped with "a stored generation's particle 0 has no point")
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model("conditional_smc(u)", iterations = 20))),
                               results_name = "csmc_output", seed = 1, write_factor_output = FALSE,
                               initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
  expect_gt(nrow(ilike::load_mcmc_output("csmc_output")), 0)
})

test_that("conditional_smc on an SMC sampler, alone and with PMMH, has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model(moves, iterations = 20000, particles = 2))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # (before C334 the stored run kept slot 0's moved point, not the reference: u's mean 0.94 and variance 0.55 here)
  o = run("conditional_smc(u)")
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.05)
  o = run(c("metropolis(norm_rw(theta, 1))", "conditional_smc(u)"))
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.06)
})

# (dev/algorithms/conditional-smc.md CS2b-4) conditional_smc(u, particles = N,
# bridges = K, kernel = g) with u in the model: a conditional SMC sampler from
# u's statement to its full conditional, the reference made backwards from u
csmc_model_variable = function(moves, iterations = 200)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}",
               "algorithm mcmc {", paste0("  move ", names(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

test_that("conditional_smc on a variable in the model: refusals, and the move changes only u", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  refused = function(moves, message) expect_error(suppressMessages(ilike::compile(csmc_model_variable(moves))), message, fixed = TRUE)
  refused(c(g = "metropolis(norm_rw(u, 1))", c = "conditional_smc(u, bridges = 2, kernel = g)"), "particles = N, the number of particles of the conditional sampler")
  refused(c(c = "conditional_smc(u, particles = 3, bridges = 2)"), "kernel = g, the moves on u")
  refused(c(g = "metropolis(norm_rw(theta, 1))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g)"),
          "move g changes theta; the kernel's moves must change only u")
  refused(c(g = "metropolis(norm_rw(u, 1))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g, path = backward)"),
          "the new value is the sampler's last point")
  refused(c(g = "metropolis(norm_rw(u, 1))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g)",
            d = "conditional_smc(u, particles = 3, bridges = 2, kernel = c)"), "cannot be part of another's kernel")
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(
    c(g = "metropolis(norm_rw(u, 0.05))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g)")))),
    results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(o$Value[o$ParameterName == "theta"] == 0.5))
  expect_gt(length(unique(o$Value[o$ParameterName == "u"])), 50)
})

test_that("conditional_smc on a variable in the model has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(moves, iterations = 20000))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # (theta fixed, u | theta, y ~ N(1, 0.5); the kernel's own steps are tiny, so
  # the conditional sampler does the mixing. Before the fix to the reference's
  # generation index, a run keeping only its last generations put the same
  # reference point into every generation after the first: u's mean 0.93 and
  # variance 0.57 with kernel steps of 1)
  o = run(c(g = "metropolis(norm_rw(u, 0.05))", c = "conditional_smc(u, particles = 5, bridges = 3, kernel = g)"))
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.05)
  expect_lt(acf(u, plot = FALSE)$acf[2], 0.8)
  o = run(c(t = "metropolis(norm_rw(theta, 1))", g = "metropolis(norm_rw(u, 1))", c = "conditional_smc(u, particles = 2, bridges = 3, kernel = g)"))
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.06)
})

# (dev/algorithms/conditional-smc.md B4c) another statement reading u (w ~
# N(u, 1)): the sampler anneals every factor reading u with power t and u's
# own density with power 1 - t, so its first target is u's distribution given
# the rest, from which its first generation is drawn. theta fixed at 0.5:
# (u, w) given y is Gaussian, means (5/6, 7/6), variances 2/3.
test_that("conditional_smc on a variable in the model that another statement reads has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  w ~ norm(u, 1)", "  y ~ norm(w, 1)", "}",
               "algorithm mcmc {", "  move h = metropolis(norm_rw(w, 1))", "  move g = metropolis(norm_rw(u, 0.05))",
               "  move c = conditional_smc(u, particles = 5, bridges = 3, kernel = g)", "  termination = iterations(20000)", "}"), f)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1), w = matrix(0, 1, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  o = o[o$Iteration > 1000, ]
  u = o$Value[o$ParameterName == "u"]; w = o$Value[o$ParameterName == "w"]
  expect_equal(c(mean(u), var(u), mean(w), var(w)), c(5/6, 2/3, 7/6, 2/3), tolerance = 0.05)
  expect_lt(acf(u, plot = FALSE)$acf[2], 0.8)
})

# (dev/algorithms/conditional-smc.md C2) a factor reading u that is an
# estimate (an importance sampler over z, with z ~ N(u, 1) and y ~
# abc_uniform(z, 0.5), so p(y | u) = P(|y - Z| <= 0.5)): each point of the
# sampler carries its own estimate, from the chain's into the reference and
# from the chosen point back into the chain, drawn again from its seed (the
# same random numbers). The chain then keeps its extended target, whose u
# marginal is u's posterior, as PMMH does. (A fresh estimate at the chosen
# point instead gave u's variance 11% low here.)
csmc_estimated_model = function(moves, iterations = 200, points = 3)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
               paste0("  integrate z with is(points = ", points, ")"), "  z ~ norm(u, 1)", "  y ~ abc_uniform(z, 0.5)", "}",
               "algorithm mcmc {", paste0("  move ", names(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

# (C382) an ensemble Kalman filter's estimate carried by conditional_smc(a):
# a short run (its replay from the seed counter and the generator's state is
# checked at each carry); correlated filters refused
test_that("conditional_smc on a variable in the model with an ensemble Kalman factor: a short run, and the refusal", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(extra) {
    f = csmc_model("metropolis(unif_rw(a, 0.02))", iterations = 100,
                   factor = paste0("  factor latent = enkf(inner, ensemble_members = 10, shifter = \"stochastic\"", extra, ")"))
    lines = readLines(f)
    writeLines(c(lines[1:grep("^algorithm mcmc", lines)], "  move g = metropolis(unif_rw(a, 0.02))",
                 "  move c = conditional_smc(a, particles = 3, bridges = 2, kernel = g)", "  termination = iterations(100)", "}"), f)
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.5))))
    o = ilike::load_mcmc_output("csmc_output")
    o$Value[o$ParameterName == "a"]
  }
  expect_gt(length(unique(run(""))), 20)
  expect_error(run(", correlated = true"), "is a correlated estimate", fixed = TRUE)
})

# (C382) an estimated normalising constant (an unnormalised field's 1/Z(beta)
# by auxiliary variables, normaliser = sav(…) or estimate(…)) as the factor
# conditional_smc(beta) carries: its replicates drawn from the generator's
# running stream, whose state is recorded and restored for the replay; the
# target is the exact posterior (pseudo-marginal, an unbiased estimate)
csmc_field_model = function(normaliser, moves, iterations, prior = "unif(0, 1)")
{
  g = lattice(4)
  x = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { ", g$data, "; x = [", paste(x, collapse = ", "), "] }"), "model {",
               paste0("  beta ~ ", prior), paste0("  x ~ ising(beta, nb, nn, normaliser = ", normaliser, ")"), "}",
               "algorithm mcmc {", paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

csmc_field_moves = c("move g = metropolis(norm_rw(beta, 0.05))", "move c = conditional_smc(beta, particles = 5, bridges = 3, kernel = g)")

test_that("conditional_smc on a field's parameter with an estimated normalising constant: a short run, and the refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(normaliser) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_field_model(normaliser, csmc_field_moves, 50))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(beta = 0.3))))
    o = ilike::load_mcmc_output("csmc_output")
    o$Value[o$ParameterName == "beta"]
  }
  expect_gt(length(unique(run("sav(points = 5, at = 0.3)"))), 10)
  # a correlated block-Poisson estimate carries its blocks' seeds between iterations
  expect_error(run("estimate(smc(particles = 20, steps = 5), debias = block_poisson(blocks = 2, mean = 1))"),
               "is a correlated block-Poisson estimate", fixed = TRUE)
})

test_that("conditional_smc on a field's parameter with an estimated normalising constant has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  g = lattice(4); e = do.call(rbind, lapply(seq_len(g$n), function(i) cbind(i, g$nb_list[[i]]))); e = e[e[, 1] < e[, 2], ]
  x = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0)
  stat = function(z) { s = 2*z - 1; sum(s[e[, 1]] * s[e[, 2]]) }
  S_all = apply(as.matrix(expand.grid(rep(list(0:1), 16))), 1, stat)
  grid = seq(0.0005, 0.9995, by = 0.001)
  lp = sapply(grid, function(b) { a = b * S_all; b * stat(x) - (max(a) + log(sum(exp(a - max(a))))) }); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  # sav, and a Russian roulette estimate tuned to give no negative estimates
  for (normaliser in c("sav(points = 5, at = 0.3)", "estimate(smc(particles = 50, steps = 10), debias = roulette(continue = 0.75, scale = 2))")) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_field_model(normaliser, csmc_field_moves, 3000))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(beta = 0.3))))
    o = ilike::load_mcmc_output("csmc_output")
    v = o$Value[(o$ParameterName == "beta") & (o$Iteration > 300)]
    b = if ("Sign" %in% names(o)) ilike::signed_mean(o, "beta", burn_in = 300)$estimate else mean(v)
    expect_equal(b, m, tolerance = 0.05)
    expect_equal(sd(v), s, tolerance = 0.1)
  }
})

test_that("conditional_smc on a variable in the model with an estimated factor: a short run", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  initial = list(list(theta = 0.5, u = matrix(0.9, 1, 1)))
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_estimated_model(
    c(g = "metropolis(norm_rw(u, 0.05))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g)")))),
    results_name = "csmc_output", seed = 1, initial_values = initial))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(o$Value[o$ParameterName == "theta"] == 0.5))
  expect_gt(length(unique(o$Value[o$ParameterName == "u"])), 50)
})

test_that("conditional_smc on a variable in the model with an estimated factor has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = 0.9; eps = 0.5
  g = seq(-6, 8, length.out = 2001)
  lik = function(u) pnorm(y + eps - u) - pnorm(y - eps - u)
  run = function(moves, iterations) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_estimated_model(moves, iterations))), results_name = "csmc_output",
                                 seed = 3, initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # theta fixed at 0.5; the kernel's own steps are tiny (lag-one
  # autocorrelation about 0.99 alone), so the conditional sampler mixes
  p = dnorm(g, 0.5, 1)*lik(g); p = p/sum(p); m = sum(p*g)
  o = run(c(g = "metropolis(norm_rw(u, 0.05))", c = "conditional_smc(u, particles = 5, bridges = 3, kernel = g)"), 40000)
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(m, sum(p*g^2) - m^2), tolerance = 0.03)
  expect_lt(acf(u, plot = FALSE)$acf[2], 0.8)
  # (C4) with waste-free chains (the reference chain's states keep their estimates)
  # (C1026) the kernel, a single Metropolis move, now makes one step per state
  # (not forward and then in reverse): the chain's lag-one autocorrelation is
  # 0.80, and over seeds 1-6 the relative errors of the mean and variance had
  # sds of about 0.016 and 0.02, so 0.05 is about 2.5 sds
  o = run(c(g = "metropolis(norm_rw(u, 0.3))", c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2)"), 40000)
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(m, sum(p*g^2) - m^2), tolerance = 0.05)
  # with a random walk on theta: the joint posterior
  pj = outer(g, g, function(t, u) dnorm(t)*dnorm(u, t, 1)*lik(u)); pj = pj/sum(pj)
  pt = rowSums(pj); pu = colSums(pj)
  o = run(c(t = "metropolis(norm_rw(theta, 1))", g = "metropolis(norm_rw(u, 1))", c = "conditional_smc(u, particles = 3, bridges = 3, kernel = g)"), 20000)
  theta = o$Value[o$ParameterName == "theta"]; u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)),
               c(sum(pt*g), sum(pt*g^2) - sum(pt*g)^2, sum(pu*g), sum(pu*g^2) - sum(pu*g)^2), tolerance = 0.06)
})

# (C3, case b) sequence = parameter(epsilon, […]) with the estimated factor
# reading epsilon (y ~ abc_uniform(z, epsilon) inside integrate z with is):
# each point's importance sampler keeps its points and weights them again at
# each tolerance (the same random numbers); its points are kept whole in the
# chain as in the sampler, so that a replay from its seed draws them alike.
# (A fresh estimate at the chosen point instead gave u's variance 9% low.)
test_that("conditional_smc with a parameter sequence and an estimated factor reading its parameter has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = 0.9; eps = 0.5
  g = seq(-6, 8, length.out = 2001)
  p = dnorm(g, 0.5, 1)*(pnorm(y + eps - g) - pnorm(y - eps - g)); p = p/sum(p)
  f = csmc_estimated_model(c(g = "metropolis(norm_rw(u, 0.05))",
                             c = "conditional_smc(u, particles = 5, sequence = parameter(epsilon, [Inf, 2, 1, 0.5]), kernel = g)"), 15000)
  writeLines(sub("abc_uniform(z, 0.5)", "abc_uniform(z, epsilon)", readLines(f), fixed = TRUE), f)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 3,
                               initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1), epsilon = 0.5))))
  o = ilike::load_mcmc_output("csmc_output")
  u = o$Value[(o$ParameterName == "u") & (o$Iteration > 1000)]
  expect_equal(c(mean(u), var(u)), c(sum(p*g), sum(p*g^2) - sum(p*g)^2), tolerance = 0.06)
})

# (C2, the other kinds) the estimated factor a particle filter, an inner SMC
# sampler, or a synthetic likelihood. Each run's estimate is kept with its
# point (a finished run keeps its value when evaluated again; a synthetic
# likelihood reads only its stored simulations); the kernel's steps are tiny,
# so the conditional sampler does the mixing.
test_that("conditional_smc on a variable in the model with a particle filter, inner SMC or synthetic likelihood factor", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  moments = function(f, initial, name) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 4, initial_values = list(initial)))
    o = ilike::load_mcmc_output("csmc_output")
    x = o$Value[(o$ParameterName == name) & (o$Iteration > 1000)]
    c(mean(x), var(x))
  }
  moves = function(v, step) c(paste0("  move g = metropolis(", if (v == "a") "unif" else "norm", "_rw(", v, ", ", step, "))"),
                              paste0("  move c = conditional_smc(", v, ", particles = 5, bridges = 3, kernel = g)"), "  termination = iterations(15000)")
  # pf(inner, particles = 5) reading a ~ U(0, 1): p(a | y) from the Kalman filter's likelihood on a grid
  kf = function(a) { m = 0; P = 1; ll = 0
    for (t in seq_along(csmc_y)) { if (t > 1) { m = a*m; P = a^2*P + 0.5 }; S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE)
      K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P }
    ll }
  g = seq(0.0005, 0.9995, length.out = 1000); p = exp(sapply(g, kf)); p = p/sum(p)
  f = csmc_model("metropolis(unif_rw(a, 0.02))", factor = "  factor latent = pf(inner, particles = 5)")
  lines = readLines(f); lines = c(lines[1:(grep("^algorithm mcmc", lines))], moves("a", 0.02), "}"); writeLines(lines, f)
  expect_equal(moments(f, list(a = 0.5), "a"), c(sum(p*g), sum(p*g^2) - sum(p*g)^2), tolerance = 0.06)
  # (C382) enkf(inner, …): its target is the expectation of the EnKF's
  # estimate, close to the Kalman filter's here (pseudo-marginal MCMC on the
  # same estimator, 45,000 iterations: a's mean 0.475, variance 0.080)
  lines = readLines(f); lines = sub("pf(inner, particles = 5)", "enkf(inner, ensemble_members = 20, shifter = \"stochastic\")", lines, fixed = TRUE)
  writeLines(sub("iterations(15000)", "iterations(8000)", lines, fixed = TRUE), f)
  expect_equal(moments(f, list(a = 0.5), "a"), c(sum(p*g), sum(p*g^2) - sum(p*g)^2), tolerance = 0.06)
  # integrate u with smc(…) reading w ~ N(0, 1), u ~ N(w, 1), y = 1.5 ~ N(u, 1): w | y ~ N(0.5, 2/3)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  w ~ norm(0, 1)",
               "  integrate u with smc(particles = 5, move = metropolis(norm_rw(u, 1)), sequence = annealing(power, [0, 0.5, 1]), termination = iterations(1))",
               "  u ~ norm(w, 1)", "  y ~ norm(u, 1)", "}", "algorithm mcmc {", moves("w", 0.05), "}"), f)
  expect_equal(moments(f, list(w = 0.5), "w"), c(0.5, 2/3), tolerance = 0.06)
  # sbi(sl(5), …) with x ~ N(u, 1) simulated, x = 1, u ~ N(theta, 1), theta fixed at 0.5: the synthetic
  # likelihood's expectation is E[N(1; u, W/4 + 1/5)] over W ~ chi-squared(4)
  esl = function(u) integrate(function(w) dnorm(1, u, sqrt(w/4 + 0.2))*dchisq(w, 4), 0, Inf)$value
  g = seq(-5, 6, length.out = 2001); p = dnorm(g, 0.5, 1)*sapply(g, esl); p = p/sum(p)
  writeLines(c("data { x = 1.0 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
               "  factor sim = sbi(sl(5), simulate = cpp::simulate_x, data = x)", "}", "algorithm mcmc {", moves("u", 0.05), "}",
               "cpp {", "Data simulate_x(RandomNumberGenerator &rng, const Parameters &parameters) {", "  arma::colvec x(1);",
               "  x(0) = rnorm(rng, parameters[\"u\"][0], 1.0);", "  return Data(\"x\", x);", "}", "}"), f)
  expect_equal(moments(f, list(theta = 0.5, u = 0.5), "u"), c(sum(p*g), sum(p*g^2) - sum(p*g)^2), tolerance = 0.06)
})

# (dev/algorithms/conditional-smc.md A2) the conditional sampler as the kernel
# of an annealed move (AIS MCMC on theta with conditional SMC for u at each
# bridge): it is a data-augmentation step (the sampler's system given u, then
# u given the system), so it is reversible; theta moves only by the annealed
# move, so a kernel that were not reversible, or that ran at the wrong theta,
# would show in theta's moments. Inside a bridge the path holds theta fixed.
test_that("conditional_smc with u in the model as the kernel of an annealed move has the exact posterior", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves, iterations) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(moves, iterations = iterations))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(1, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > iterations/20, ]
  }
  moves = c(g = "metropolis(norm_rw(u, 0.05))", c = "conditional_smc(u, particles = 3, bridges = 2, kernel = g)",
            a = "annealed(norm_rw(theta, 1), bridges = 2, kernel = c)")
  o = run(moves, 20)
  expect_gt(length(unique(o$Value[o$ParameterName == "theta"])), 1)
  skip_on_cran()
  o = run(moves, 40000)
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.05)
})

# (dev/algorithms/conditional-smc.md B1) sequence = annealing([0, b1, …, 1]):
# unequal powers for the conditional sampler, unequal (symmetric) positions for
# an annealed move's bridges; equal points give bridges = K's run exactly
test_that("sequence = annealing([...]) in conditional_smc and annealed: equal steps as bridges, refusals, exactness", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves, iterations) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(moves, iterations = iterations))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(1, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > iterations/20, ]
  }
  g = c(g = "metropolis(norm_rw(u, 0.3))")
  expect_identical(run(c(g, c = "conditional_smc(u, particles = 3, bridges = 3, kernel = g)"), 100)$Value,
                   run(c(g, c = "conditional_smc(u, particles = 3, sequence = annealing([0, 0.25, 0.5, 0.75, 1]), kernel = g)"), 100)$Value)
  expect_identical(run(c(g, a = "annealed(norm_rw(theta, 1), bridges = 3, kernel = g)"), 100)$Value,
                   run(c(g, a = "annealed(norm_rw(theta, 1), sequence = annealing([0, 0.25, 0.5, 0.75, 1]), kernel = g)"), 100)$Value)
  refused = function(moves, message) expect_error(suppressMessages(ilike::compile(csmc_model_variable(moves))), message, fixed = TRUE)
  refused(c(g, c = "conditional_smc(u, particles = 3, sequence = annealing([0, 0.5, 0.4, 1]), kernel = g)"), "(each larger than the one before)")
  refused(c(g, c = "conditional_smc(u, particles = 3, sequence = annealing([0, 0.5, 0.9]), kernel = g)"), "(the first is 0 and the last 1)")
  refused(c(g, c = "conditional_smc(u, particles = 3, bridges = 2, sequence = annealing([0, 0.5, 1]), kernel = g)"), "not both")
  refused(c(g, a = "annealed(norm_rw(theta, 1), sequence = annealing([0, 0.2, 0.5, 1]), kernel = g)"), "must be symmetric about 1/2")
  skip_on_cran()
  o = run(c(g, c = "conditional_smc(u, particles = 3, sequence = annealing([0, 0.05, 0.3, 1]), kernel = g)"), 40000)
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.05)
  o = run(c(g, a = "annealed(norm_rw(theta, 1), sequence = annealing([0, 0.1, 0.5, 0.9, 1]), kernel = g)"), 40000)
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.06)
})

# (CS2b-4b) conditional_smc(u, …, sequence = parameter(epsilon, [...])): the
# rare-event ABC sampler with u in the model, epsilon fixed in the chain at
# the sequence's last value
csmc_abc_model = function(moves, iterations = 200, epsilon_line = NULL)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(if (is.null(epsilon_line)) "data { y = 0.9 }" else c("data {", "  y = 0.9", epsilon_line, "}"),
               "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  y ~ abc_uniform(u, epsilon)", "}",
               "algorithm mcmc {", paste0("  move ", names(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
csmc_abc_sequence = "conditional_smc(u, particles = 3, sequence = parameter(epsilon, [Inf, 2, 1, 0.5]), kernel = g)"

test_that("conditional_smc with a parameter sequence: refusals, and a short run", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  g = c(g = "metropolis(norm_rw(u, 0.5))")
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(csmc_abc_model(c(g, c = csmc_abc_sequence), epsilon_line = "  epsilon = 0.5"), "epsilon is data or a constant")
  refused(csmc_abc_model(c(g, e = "metropolis(norm_rw(epsilon, 0.1))", c = csmc_abc_sequence)), "move e changes epsilon")
  refused(csmc_abc_model(c(g, c = sub("kernel = g", "kernel = g, bridges = 2", csmc_abc_sequence))), "not both")
  # (B4c) another statement reading u: the sequence keeps it whole in the first target
  f = csmc_abc_model(c(g, c = csmc_abc_sequence))
  writeLines(sub("  u ~ norm(theta, 1)", "  u ~ norm(theta, 1)\n  w ~ norm(u, 1)", readLines(f), fixed = TRUE), f)
  refused(f, "the distribution of w reads u; with sequence = parameter(…)")
  initial = list(list(theta = 0.5, u = matrix(0.9, 1, 1), epsilon = 0.4))
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_abc_model(c(g, c = csmc_abc_sequence), iterations = 5))),
                                            results_name = "csmc_output", seed = 1, initial_values = initial)),
               "the sequence ends at 0.500000, but the chain's value of epsilon is not that", fixed = TRUE)
  unlink("csmc_output", recursive = TRUE)
  initial[[1]]$epsilon = 0.5
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_abc_model(c(g = "metropolis(norm_rw(u, 0.05))", c = csmc_abc_sequence)))),
                               results_name = "csmc_output", seed = 1, initial_values = initial))
  o = ilike::load_mcmc_output("csmc_output")
  u = o$Value[o$ParameterName == "u"]
  expect_true(all(abs(u - 0.9) <= 0.5))
  expect_gt(length(unique(u)), 50)
})

test_that("conditional_smc with a parameter sequence has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_abc_model(moves, iterations = 20000))), results_name = "csmc_output",
                                 seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1), epsilon = 0.5))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # moments of a normal truncated to [0.4, 1.4]
  truncated = function(m, s) {
    z = integrate(function(x) dnorm(x, m, s), 0.4, 1.4)$value
    e1 = integrate(function(x) x*dnorm(x, m, s), 0.4, 1.4)$value/z
    c(e1, integrate(function(x) x^2*dnorm(x, m, s), 0.4, 1.4)$value/z - e1^2)
  }
  # theta fixed: u ~ N(0.5, 1) truncated; the kernel's steps are tiny, so the conditional sampler mixes
  o = run(c(g = "metropolis(norm_rw(u, 0.05))", c = sub("particles = 3", "particles = 5", csmc_abc_sequence)))
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), truncated(0.5, 1), tolerance = 0.05)
  expect_lt(acf(u, plot = FALSE)$acf[2], 0.8)
  # the joint: u ~ N(0, 2) truncated, theta | u ~ N(u/2, 1/2)
  o = run(c(t = "metropolis(norm_rw(theta, 1))", g = "metropolis(norm_rw(u, 0.5))", c = csmc_abc_sequence))
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  m = truncated(0, sqrt(2))
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(m[1]/2, 0.5 + m[2]/4, m[1], m[2]), tolerance = 0.06)
})

# (CS2b-3) conditional_smc(u, …, waste_free = M): waste-free chains (M chains
# of N/M states) in the conditional sampler, each generation's reference a
# chain with the reference point at a uniform position
test_that("conditional_smc with waste-free chains: refusals, and a short run", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  refused = function(moves, message) expect_error(suppressMessages(ilike::compile(csmc_model_variable(moves))), message, fixed = TRUE)
  g = c(g = "metropolis(norm_rw(u, 1))")
  refused(c(g, c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 4)"), "waste_free = M, the number of chains")
  refused(c(g, c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 6)"), "waste_free = M, the number of chains")
  refused(c(g, c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2, sweeps = 2)"), "leave sweeps out")
  # (dev/efficiency.md W2) with a parameter sequence the generations are rich
  # (the rich waste-free move); a short run
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_abc_model(
    c(g, c = sub("kernel = g", "kernel = g, waste_free = 1", csmc_abc_sequence)), iterations = 50))),
    results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1), epsilon = 0.5))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(abs(o$Value[o$ParameterName == "u"] - 0.9) <= 0.5))
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(
    c(g, c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2)")))),
    results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(o$Value[o$ParameterName == "theta"] == 0.5))
  expect_gt(length(unique(o$Value[o$ParameterName == "u"])), 50)
})

test_that("conditional_smc with waste-free chains has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model_variable(moves, iterations = 20000))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # (theta fixed: u ~ N(1, 0.5); 200,000 iterations gave 1.000, 0.502 with
  # random-walk steps of 2, and 0.994, 0.509 with the reference always at the
  # end of its chain instead of a uniform position)
  o = run(c(g = "metropolis(norm_rw(u, 2))", c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2)"))
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.05)
  o = run(c(t = "metropolis(norm_rw(theta, 1))", g = "metropolis(norm_rw(u, 1))",
            c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2)"))
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.06)
  # (dev/efficiency.md W2) with a parameter sequence: the rich waste-free move
  # (100,000 iterations gave u 0.868, 0.0800 against 0.868, 0.0800)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_abc_model(
    c(g = "metropolis(norm_rw(u, 0.5))", c = sub("particles = 3", "particles = 6, waste_free = 2", csmc_abc_sequence)), iterations = 20000))),
    results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1), epsilon = 0.5))))
  o = ilike::load_mcmc_output("csmc_output"); o = o[o$Iteration > 1000, ]
  u = o$Value[o$ParameterName == "u"]
  zz = integrate(function(x) dnorm(x, 0.5), 0.4, 1.4)$value
  m1 = integrate(function(x) x*dnorm(x, 0.5), 0.4, 1.4)$value/zz
  m2 = integrate(function(x) x^2*dnorm(x, 0.5), 0.4, 1.4)$value/zz - m1^2
  expect_equal(c(mean(u), var(u)), c(m1, m2), tolerance = 0.05)
})

# (dev/algorithms/state-space.md ST1) a state drawn by several transition
# statements (test-ssm.R's model, y observing x): backward sampling uses the
# transition density, the sum of the statements' densities, each at the
# previous state with the new values it is given; x and v against the Kalman
# smoother of the joint model s_t = A s_{t-1} + N(0, Q)
test_that("conditional_smc([x, v]) on a state drawn by several transition statements has the smoothing distribution", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  inner = c("model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
            "  transition v = linear_gaussian(state = [x, v], matrix = [[0.4, 0.5]], covariance = 0.2, given = [x])",
            "  transition x = linear_gaussian(state = [x, v], matrix = [[0.7, 0.3]], covariance = 0.5)",
            "  factor obs = linear_gaussian(y, x, 1, 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}")
  A = matrix(c(0.7, 0.28, 0.3, 0.62), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.28), 2); H = matrix(c(1, 0), 1)
  T = length(csmc_y); m = mp = vector("list", T); P = Pp = vector("list", T)
  for (t in 1:T) {
    if (t == 1) { mp[[t]] = c(0, 0); Pp[[t]] = diag(2) } else { mp[[t]] = A %*% m[[t - 1]]; Pp[[t]] = A %*% P[[t - 1]] %*% t(A) + Q }
    K = Pp[[t]] %*% t(H) / c(H %*% Pp[[t]] %*% t(H) + 1)
    m[[t]] = mp[[t]] + K*c(csmc_y[t] - H %*% mp[[t]]); P[[t]] = (diag(2) - K %*% H) %*% Pp[[t]]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) {
    J = P[[t]] %*% t(A) %*% solve(Pp[[t + 1]])
    ms[[t]] = m[[t]] + J %*% (ms[[t + 1]] - mp[[t + 1]]); Ps[[t]] = P[[t]] + J %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(J)
  }
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("conditional_smc([x, v], particles = 10, path = backward)", 10000,
                                                                            inner = inner, factor = "  factor latent = ssm(inner, path = [x, v], particles = 100)"))),
                               results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7))))
  o = ilike::load_mcmc_output("csmc_output")
  for (k in 1:2) {
    s = o[(o$ParameterName == c("x", "v")[k]) & (o$Iteration > 500), ]
    expect_lt(max(abs(tapply(s$Value, s$Dimension, mean) - sapply(ms, `[`, k))), 0.03)
    expect_lt(max(abs(tapply(s$Value, s$Dimension, var)/sapply(Ps, function(p) p[k, k]) - 1)), 0.06)
  }
})

# (C366, dev/algorithms/conditional-smc.md D1) conditional resampling by any
# scheme (Chopin & Singh 2015): the scheme's uniform at the edge of the
# reference's interval drawn given that the reference keeps a copy, then a copy
# cycled to the front (residual: their Algorithm 2). Stratified is the default
# (multinomial with path = ancestor_sampling, which needs it).
test_that("conditional_smc's resampling_scheme: refusals", {
  expect_error(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, particles = 5, path = ancestor_sampling, resampling_scheme = systematic)"))),
               "path = ancestor_sampling needs resampling_scheme = multinomial", fixed = TRUE)
  expect_error(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, particles = 5, resampling_scheme = random)"))),
               "resampling_scheme = multinomial, stratified, systematic (the default) or residual", fixed = TRUE)
})

# (C385, dev/algorithms/conditional-smc.md D1) waste-free conditional chains
# with each scheme: chain 0 keeps the reference's row r, the others drawn by
# the scheme conditional on that with r where it is in the order (systematic,
# residual), or in a shuffled order (stratified, whose law depends on where
# the reference is: the reference chain is always chain 0). theta fixed at
# 0.5, u | y ~ N(1, 1/2); the kernel's steps are tiny, so the sampler mixes.
test_that("conditional_smc with waste-free chains and each resampling scheme has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  for (scheme in c("stratified", "systematic", "residual")) {
    unlink("csmc_output", recursive = TRUE)
    f = csmc_model_variable(c(g = "metropolis(norm_rw(u, 0.05))",
                              c = paste0("conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2, resampling_scheme = ", scheme, ")")),
                            iterations = 30000)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 5,
                                 initial_values = list(list(theta = 0.5, u = 1))))
    o = ilike::load_mcmc_output("csmc_output")
    u = o$Value[(o$ParameterName == "u") & (o$Iteration > 3000)]
    expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.03)
  }
})

# Observation variance 0.2 and three particles (uneven weights): ancestral
# paths, the most sensitive to the conditional scheme. Without the tilt of the
# uniform the variances at times 0-3 came out 8-13% too large (the largest
# 11-13%).
test_that("conditional_smc with systematic and residual resampling draws from the smoothing distribution", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7, R = 0.2)
  inner = sub("R(0,0) = 1.0", "R(0,0) = 0.2", readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike")), fixed = TRUE)
  for (scheme in c("systematic", "residual")) {
    unlink("csmc_output", recursive = TRUE)
    f = csmc_model(paste0("conditional_smc(x, particles = 3, path = ancestral, resampling_scheme = ", scheme, ")"), iterations = 100000, inner = inner)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o = o[(o$ParameterName == "x") & (o$Iteration > 1000), ]
    # (over 36 seeds the residual runs' x_0 means varied with sd 0.0077, and
    # the variances stayed within 6%; without the tilt they were 11-13% off)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - exact$mean)), 0.03)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/exact$var - 1)), 0.08)
  }
})

# (C367, dev/algorithms/conditional-smc.md D2) a kept run's generations are
# appended to the nested file through a buffer written in blocks (each append
# used to open, extend and close its dataset: most of a PMMH run with a path).
# 600 iterations of 100 particles fill the buffer about twice, so this run
# writes in the middle and at the end: every generation of every iteration is
# there, in order (checked against flushing at each append when it was made).
test_that("a kept run's nested output is complete when written in blocks", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = csmc_model("metropolis(norm_rw(a, 0.3))", iterations = 600, factor = "  factor latent = pf(inner, particles = 100, path = x)")
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
  chain = ilike::load_mcmc_output("csmc_output")
  nested = ilike::load_smc_output("csmc_output", as.mcmc = TRUE, nesting_level = 1, factor = 2)
  expect_equal(nrow(nested), length(unique(chain$Iteration))*100*5)
  expect_true(all(table(nested$ExternalIndex) == 500))
})

# (Route B, C389) the state-space model written as model statements over a
# vector x, with no inner file: conditional_smc(x, …) finds the first-order
# structure (x[1] ~ …; x[t] ~ … reading x[t - 1]; measurements y[t] ~ …
# reading x[t]) and runs on the inner model built from the statements
csmc_statements = function(moves, iterations, lines = c("  a ~ unif(0, 1)", "  x[1] ~ norm(0, 1)",
                           "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], sqrt(0.5))", "  for (t in 1:5) y[t] ~ norm(x[t], 1)")) {
  f = tempfile("statements", fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"), "model {", lines, "}",
               "algorithm mcmc {", paste0("  move m", seq_along(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

test_that("conditional_smc(x, …) on model statements: the complete-data density, exact gradients, a short run, the refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5)
  # parameters in the first state, the transition (with the time) and the measurement
  f = csmc_statements("conditional_smc(x, particles = 20)", 200, c("  a ~ norm(0.5, 1)", "  mu ~ norm(0, 1)", "  b ~ norm(1, 1)", "  l ~ norm(0, 1)",
    "  x[1] ~ norm(mu, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], exp(l) + 0.1 * t)", "  for (t in 1:5) y[t] ~ norm(b * x[t], 1)"))
  at = list(a = 0.3, mu = 0.2, b = 0.8, l = -0.4, x = matrix(x, 5, 1))
  s = exp(-0.4) + 0.1*(2:5); r = x[-1] - 0.3*x[-5]; e = csmc_y - 0.8*x
  recipe = suppressMessages(ilike::compile(f))
  expect_equal(length(recipe$factor), 2) # (the prior of the parameters, and ssm(…, path = x))
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(recipe, parameters = at))),
               sum(dnorm(c(0.3, 0.2, 0.8, -0.4), c(0.5, 0, 1, 0), 1, log = TRUE)) + dnorm(x[1], 0.2, 1, log = TRUE) +
               sum(dnorm(x[-1], 0.3*x[-5], s, log = TRUE)) + sum(dnorm(csmc_y, 0.8*x, 1, log = TRUE)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "a", 2L), sum(r*x[-5]/s^2), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "mu", 2L), x[1] - 0.2, tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "b", 2L), sum(e*x), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "l", 2L), sum((r^2/s^3 - 1/s)*exp(-0.4)), tolerance = 1e-10)
  # a short run, started without the path (drawn by a filter)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(recipe, results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3, mu = 0.2, b = 0.8, l = -0.4))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 3)])), 20)
  # refusals
  standard = c("  a ~ unif(0, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], 1)")
  refused = function(lines, message)
    expect_error(suppressMessages(ilike::compile(csmc_statements("conditional_smc(x, particles = 20)", 10, lines))), message, fixed = TRUE)
  refused(c("  a ~ unif(0, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 2], 1)", "  for (t in 1:5) y[t] ~ norm(x[t], 1)"),
          "x may be read only as x[t - 1] in a transition")
  # (C401: measurements at some times and nodes reading x are accepted; the
  # refusals that remain)
  refused(c(standard, "  for (t in 2:6) y[t] ~ norm(x[t], 1)"), "the times 2:6 are not within 1:5")
  refused(c(standard, "  for (t in 1:5) y[t] ~ norm(x[t] + x[1], 1)"), "x is read at different times")
  # (FS18: each y[t] reading only x[1] is a measurement at time 1, as
  # mapped times tau = (1, 1, 1, 1, 1); accepted since the times a measurement
  # reads x at may be any expression known when compiling)
  at1 = list(a = 0.3, x = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5), 5, 1))
  one = suppressMessages(ilike::compile(csmc_statements("conditional_smc(x, particles = 20)", 10,
                                                        c(standard, "  for (t in 1:5) m[t] <- x[1]", "  for (t in 1:5) y[t] ~ norm(m[t], 1)"))))
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(one, parameters = at1))),
               dunif(0.3, log = TRUE) + dnorm(0.1, 0, 1, log = TRUE) + sum(dnorm(at1$x[-1], 0.3*at1$x[-5], 1, log = TRUE)) +
               sum(dnorm(csmc_y, 0.1, 1, log = TRUE)), tolerance = 1e-10)
  refused(c(standard, "  b ~ norm(x[2], 1)", "  for (t in 1:5) y[t] ~ norm(x[t], 1)"), "b ~ … reads x but b is not data")
  refused(c("  a ~ unif(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], 1)", "  for (t in 1:5) y[t] ~ norm(x[t], 1)"),
          "x needs both x[1] ~ … (the first state) and for (t in 2:T) x[t] ~ …")
})

# (C401, step 3) Route B's wider shapes: deterministic nodes reading x
# written into the statements, T from length(y), measurements at some times
# (a:b) and at mapped times (z[j] at tau[j]); a C++ node's block has no
# gradient, refused rather than differenced (the owner, 2026-12-03)
route_b_file = function(lines, data, moves = "conditional_smc(x, particles = 20)", iterations = 200, extra = character(0)) {
  f = tempfile("routeb", fileext = ".ilike")
  writeLines(c(paste0("data { ", data, " }"), "model {", lines, "}", "algorithm mcmc {",
               paste0("  move m", seq_along(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}", extra), f)
  f
}
route_b_y = paste0("y = [", paste(csmc_y, collapse = ", "), "]")
route_b_z = c(0.3, -0.1, 0.9)
route_b_tau = c(1, 1, 5)
route_b_mapped = paste0(route_b_y, "; z = [", paste(route_b_z, collapse = ", "), "]; tau = [", paste(route_b_tau, collapse = ", "), "]")
route_b_lines = function(a = "  a ~ norm(0.5, 1)") c(a, "  b ~ norm(1, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) mu[t] <- a * x[t - 1]",
  "  for (t in 2:length(y)) x[t] ~ norm(mu[t], sqrt(0.5))", "  for (t in 2:4) m[t] <- b * x[t]", "  for (t in 2:4) y[t] ~ norm(m[t], 1)",
  "  for (j in 1:3) z[j] ~ norm(b * x[tau[j]], 0.5)")

test_that("conditional_smc(x, …) on model statements: nodes reading x, T from the data, measurements at some times, a C++ node", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5)
  at = list(a = 0.3, b = 0.8, x = matrix(x, 5, 1))
  f = route_b_file(route_b_lines(), route_b_mapped)
  recipe = suppressMessages(ilike::compile(f))
  expect_equal(length(recipe$factor), 2)
  e = csmc_y[2:4] - 0.8*x[2:4]; d = route_b_z - 0.8*x[route_b_tau]; r = x[-1] - 0.3*x[-5]
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(recipe, parameters = at))),
               dnorm(0.3, 0.5, 1, log = TRUE) + dnorm(0.8, 1, 1, log = TRUE) + dnorm(x[1], 0, 1, log = TRUE) +
               sum(dnorm(r, 0, sqrt(0.5), log = TRUE)) + sum(dnorm(e, 0, 1, log = TRUE)) + sum(dnorm(d, 0, 0.5, log = TRUE)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "a", 2L), sum(r*x[-5])/0.5, tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "b", 2L), sum(e*x[2:4]) + sum(d*x[route_b_tau])/0.25, tolerance = 1e-10)
  suppressMessages(ilike::MCMC(recipe, results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3, b = 0.8))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 5)])), 20)
  # a C++ node: its block has no gradient, and the gradient is refused (not differenced)
  cpp = c("cpp {", "arma::mat scale_of(const arma::mat &b) { return arma::mat(1, 1, arma::fill::value(1.0 + 0.0 * b(0))); }", "}")
  g = route_b_file(c(route_b_lines()[1:5], "  k <- cpp::scale_of(b)", "  for (t in 1:5) y[t] ~ norm(b * x[t], k)"), route_b_y, extra = cpp)
  expect_error(suppressMessages(ilike:::evaluate_gradient_log(g, at, "b", index = 2L)),
               "the gradient of ssm(…, path = x) in b is not available: in its inner model, a measurement", fixed = TRUE)
  # (C403) finite differences chosen on the move: that block differenced
  e2 = csmc_y - 0.8*x
  h = route_b_file(c(route_b_lines()[1:5], "  k <- cpp::scale_of(b)", "  for (t in 1:5) y[t] ~ norm(b * x[t], k)"), route_b_y,
                   moves = "conditional_smc(x, particles = 20, gradient = autodiff(finite_difference))", extra = cpp)
  expect_message(gb <- ilike:::evaluate_gradient_log(h, at, "b", index = 2L), "finite differences")
  expect_equal(as.numeric(gb), sum(e2*x), tolerance = 1e-6)
  refused = function(lines, data, message, extra = character(0))
    expect_error(suppressMessages(ilike::compile(route_b_file(lines, data, extra = extra))), message, fixed = TRUE)
  refused(c(route_b_lines()[1:5], "  k <- cpp::scale_of(x)", "  for (t in 1:5) y[t] ~ norm(b * x[t], k)"), route_b_y,
          "the C++ node k reads x, which it can read only whole", extra = cpp)
  refused(route_b_lines(), sub("tau = [1, 1, 5]", "tau = [1, 1, 6]", route_b_mapped, fixed = TRUE), "tau[3] = 6 is not a time")
  refused(c(route_b_lines()[1:7], "  for (j in 1:3) z[j] ~ norm(b * x[tau[j]] + x[j], 0.5)"), route_b_mapped, "x is read at different times")
  refused(c(route_b_lines()[1:4], "  for (t in 2:length(q)) x[t] ~ norm(mu[t], 1)"), route_b_y, "length(q): q is not data given as values")
})

test_that("conditional_smc(x, …) on model statements with measurements at some times: the smoothing law", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  # the exact smoother (Kalman filter and Rauch-Tung-Striebel) with a = 0.7, b = 1:
  # y at times 2-4 (sd 1), z at times 1, 1, 5 (sd 0.5)
  a = 0.7; obs = list(c(1, 0.3, 0.5), c(1, -0.1, 0.5), c(2, csmc_y[2], 1), c(3, csmc_y[3], 1), c(4, csmc_y[4], 1), c(5, 0.9, 0.5))
  mf = Pf = mp = Pp = numeric(5)
  for (t in 1:5) {
    if (t == 1) { m = 0; P = 1 } else { m = a*mf[t - 1]; P = a^2*Pf[t - 1] + 0.5 }
    mp[t] = m; Pp[t] = P
    for (o in obs) if (o[1] == t) { K = P/(P + o[3]^2); m = m + K*(o[2] - m); P = (1 - K)*P }
    mf[t] = m; Pf[t] = P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[t]*a/Pp[t + 1]; ms[t] = mf[t] + G*(ms[t + 1] - mp[t + 1]); Ps[t] = Pf[t] + G^2*(Ps[t + 1] - Pp[t + 1]) }
  f = route_b_file(c(route_b_lines("  a ~ unif(0, 1)")[-2], "  b ~ unif(0, 2)"), route_b_mapped, "conditional_smc(x, particles = 20, path = backward)", 20000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7, b = 1))))
  o = ilike::load_mcmc_output("csmc_output")
  o = o[o$ParameterName == "x", ]
  expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - ms)), 0.03)
  expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/Ps - 1)), 0.08)
})

# (C404, step 3 item 5a) several path variables in step, written as model
# statements: x's transition reads v's new value and v's previous one;
# measurements on both (w at mapped times); conditional_smc([x, v], …)
two_chain_data = paste0("y = [", paste(csmc_y, collapse = ", "), "]; w = [0.2, -0.4, 0.6]; tau = [2, 3, 4]")
two_chain_lines = function(a = "  a ~ norm(0.5, 1)") c(a, "  x[1] ~ norm(v[1], 1)",
  "  for (t in 2:5) x[t] ~ norm(a * x[t - 1] + v[t] - 0.5 * v[t - 1], sqrt(0.7))", "  v[1] ~ norm(0, 1)",
  "  for (t in 2:5) v[t] ~ norm(0.8 * v[t - 1], sqrt(0.5))", "  for (t in 1:5) y[t] ~ norm(x[t], 1)", "  for (j in 1:3) w[j] ~ norm(v[tau[j]], 0.7)")

test_that("conditional_smc([x, v], …) on model statements: two chains in step, the density, a gradient, a short run, the refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  x = c(0.1, 0.4, -0.2, 0.3, 0.5); v = c(-0.3, 0.2, 0.1, -0.4, 0.3); w = c(0.2, -0.4, 0.6)
  at = list(a = 0.3, x = matrix(x, 5, 1), v = matrix(v, 5, 1))
  f = route_b_file(two_chain_lines(), two_chain_data, "conditional_smc([x, v], particles = 20)")
  recipe = suppressMessages(ilike::compile(f))
  expect_equal(length(recipe$factor), 2)
  mx = 0.3*x[-5] + v[-1] - 0.5*v[-5]
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(recipe, parameters = at))),
               dnorm(0.3, 0.5, 1, log = TRUE) + dnorm(x[1], v[1], 1, log = TRUE) + sum(dnorm(x[-1], mx, sqrt(0.7), log = TRUE)) +
               dnorm(v[1], 0, 1, log = TRUE) + sum(dnorm(v[-1], 0.8*v[-5], sqrt(0.5), log = TRUE)) + sum(dnorm(csmc_y, x, 1, log = TRUE)) +
               sum(dnorm(w, v[2:4], 0.7, log = TRUE)), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "a", 2L), sum((x[-1] - mx)*x[-5])/0.7, tolerance = 1e-10)
  suppressMessages(ilike::MCMC(recipe, results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "v") & (o$Dimension == 3)])), 20)
  refused = function(lines, message)
    expect_error(suppressMessages(ilike::compile(route_b_file(lines, two_chain_data, "conditional_smc([x, v], particles = 20)"))), message, fixed = TRUE)
  l = two_chain_lines()
  refused(c(l[1:3], "  v[1] ~ norm(x[1], 1)", l[5:7]), "the first states of x, v read each other at the same time")
  refused(c(l[1:4], "  for (t in 2:5) v[t] ~ norm(0.8 * v[t - 1] + x[t], sqrt(0.5))", l[6:7]), "the transitions of x, v read each other at the same time")
  refused(c(l[1:2], "  for (t in 2:5) x[t] ~ norm(a * x[t - 1] + v[t - 2], 1)", l[4:7]), "v may be read only as v[t - 1] in a transition")
  refused(c(l[1:4], "  v[2] ~ norm(0, 1)", l[6:7]), "v has no statement for (t in 2:T) v[t] ~ …, so it is not a path in step with the others")
})

test_that("conditional_smc([x, v], …) on model statements: the smoothing law of both chains", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  # the exact smoother of the state (x, v) at a = 0.7: x_t = a x_{t-1} + 0.3 v_{t-1} + u_t + e_t, v_t = 0.8 v_{t-1} + u_t
  a = 0.7; w = c(0.2, -0.4, 0.6)
  A = matrix(c(a, 0, 0.3, 0.8), 2); Q = matrix(c(1.2, 0.5, 0.5, 0.5), 2); P0 = matrix(c(2, 1, 1, 1), 2)
  mf = Pf = mp = Pp = list()
  for (t in 1:5) {
    if (t == 1) { m = c(0, 0); P = P0 } else { m = A %*% mf[[t - 1]]; P = A %*% Pf[[t - 1]] %*% t(A) + Q }
    mp[[t]] = m; Pp[[t]] = P
    H = matrix(c(1, 0), 1); R = matrix(1); z = csmc_y[t]
    if (t %in% 2:4) { H = rbind(H, c(0, 1)); R = diag(c(1, 0.49)); z = c(z, w[t - 1]) }
    K = P %*% t(H) %*% solve(H %*% P %*% t(H) + R); mf[[t]] = m + K %*% (z - H %*% m); Pf[[t]] = P - K %*% H %*% P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[[t]] %*% t(A) %*% solve(Pp[[t + 1]]); ms[[t]] = mf[[t]] + G %*% (ms[[t + 1]] - mp[[t + 1]])
                   Ps[[t]] = Pf[[t]] + G %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(G) }
  f = route_b_file(two_chain_lines("  a ~ unif(0, 1)"), two_chain_data, "conditional_smc([x, v], particles = 20, path = backward)", 20000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7))))
  o = ilike::load_mcmc_output("csmc_output")
  for (k in 1:2) {
    d = o[o$ParameterName == c("x", "v")[k], ]
    expect_lt(max(abs(tapply(d$Value, d$Dimension, mean) - sapply(ms, function(m) m[k]))), 0.03)
    expect_lt(max(abs(tapply(d$Value, d$Dimension, var)/sapply(Ps, function(P) P[k, k]) - 1)), 0.08)
  }
})

# (C405, step 3 item 5b) a vector state written as rows x[t, ] (mvnorm),
# or as their elements x[t, d] in a loop over d; the state is the row (a
# column in the inner model). With a number state in step ([x, v]), and a
# model whose only parameter is the path
vector_state_data = paste0(route_b_y, "; w = [0.2, -0.4, 0.6]; tau = [2, 3, 4]; Z = [[0.1, 0.2], [0.3, -0.1], [-0.2, 0.5], [0.4, 0.3], [0, -0.3]]")
vector_state_elements = function(a = "  a ~ norm(0.5, 1)") c(a, "  for (d in 1:2) x[1, d] ~ norm(0, 1)",
  "  for (t in 2:5) for (d in 1:2) x[t, d] ~ norm(a * x[t - 1, d], sqrt(0.5))",
  "  for (t in 1:5) y[t] ~ norm(x[t, 1] + x[t, 2], 1)", "  for (j in 1:3) w[j] ~ norm(x[tau[j], 2], 0.7)")

test_that("conditional_smc(x, …) on model statements: a vector state x[t, ] (rows or elements), densities, gradients, short runs, refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  x = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3, 0.2, 0.1, -0.4, 0.3), 5, 2); v = c(0.2, -0.1, 0.3, 0, -0.2); w = c(0.2, -0.4, 0.6)
  Z = matrix(c(0.1, 0.3, -0.2, 0.4, 0, 0.2, -0.1, 0.5, 0.3, -0.3), 5, 2)
  lmv = function(u, m, S) { d = u - m; as.numeric(-0.5*length(d)*log(2*pi) - 0.5*log(det(S)) - 0.5*t(d) %*% solve(S, d)) }
  P0 = matrix(c(1, 0.3, 0.3, 1), 2); Q = matrix(c(0.5, 0.1, 0.1, 0.4), 2)
  # rows: mvnorm's first state and random walk; a measurement of an element, one of the row
  rows = c("  b ~ norm(1, 1)", "  x[1, ] ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])", "  for (t in 2:5) x[t, ] ~ mvnorm(x[t - 1, ], [[0.5, 0.1], [0.1, 0.4]])",
           "  for (t in 1:5) y[t] ~ norm(b * x[t, 1] + x[t, 2], 1)", "  for (t in 1:5) Z[t, ] ~ mvnorm(x[t, ], [[0.6, 0], [0, 0.6]])")
  f = route_b_file(rows, vector_state_data)
  recipe = suppressMessages(ilike::compile(f))
  expect_equal(length(recipe$factor), 2)
  at = list(b = 0.8, x = x)
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(recipe, parameters = at))),
               dnorm(0.8, 1, 1, log = TRUE) + lmv(x[1, ], c(0, 0), P0) + sum(sapply(2:5, function(t) lmv(x[t, ], x[t - 1, ], Q))) +
               sum(dnorm(csmc_y, 0.8*x[, 1] + x[, 2], 1, log = TRUE)) + sum(sapply(1:5, function(t) lmv(Z[t, ], x[t, ], diag(0.6, 2)))), tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "b", 2L), sum((csmc_y - 0.8*x[, 1] - x[, 2])*x[, 1]), tolerance = 1e-10)
  suppressMessages(ilike::MCMC(recipe, results_name = "csmc_output", seed = 1, initial_values = list(list(b = 0.8))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_equal(sort(unique(o$Dimension[o$ParameterName == "x"])), 1:10)
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 8)])), 20)
  # elements in a loop over d (a mapped measurement of element 2)
  g = route_b_file(vector_state_elements(), vector_state_data)
  at = list(a = 0.3, x = x)
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(g)), parameters = at))),
               dnorm(0.3, 0.5, 1, log = TRUE) + sum(dnorm(x[1, ], 0, 1, log = TRUE)) + sum(dnorm(x[-1, ], 0.3*x[-5, ], sqrt(0.5), log = TRUE)) +
               sum(dnorm(csmc_y, x[, 1] + x[, 2], 1, log = TRUE)) + sum(dnorm(w, x[2:4, 2], 0.7, log = TRUE)), tolerance = 1e-10)
  expect_equal(csmc_gradient(g, at, "a", 2L), sum((x[-1, ] - 0.3*x[-5, ])*x[-5, ])/0.5, tolerance = 1e-10)
  # a row first state with element transitions, the path the only parameter
  meas = "  for (t in 1:5) y[t] ~ norm(x[t, 1] + x[t, 2], 1)"
  h = route_b_file(c("  x[1, ] ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])", "  for (t in 2:5) for (d in 1:2) x[t, d] ~ norm(0.6 * x[t - 1, d], 1)", meas), route_b_y)
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(h)), parameters = list(x = x)))),
               lmv(x[1, ], c(0, 0), P0) + sum(dnorm(x[-1, ], 0.6*x[-5, ], 1, log = TRUE)) + sum(dnorm(csmc_y, x[, 1] + x[, 2], 1, log = TRUE)), tolerance = 1e-10)
  # [x, v]: x's transition reads v's new value and previous one, v's reads x's previous element 1
  xv = c("  a ~ norm(0.5, 1)", "  v[1] ~ norm(0, 1)", "  for (t in 2:5) v[t] ~ norm(0.5 * v[t - 1] + 0.2 * x[t - 1, 1], 1)",
         "  for (d in 1:2) x[1, d] ~ norm(v[1], 1)", "  for (t in 2:5) for (d in 1:2) x[t, d] ~ norm(a * x[t - 1, d] + v[t] - v[t - 1], sqrt(0.5))", meas)
  k = route_b_file(xv, route_b_y, "conditional_smc([x, v], particles = 20)")
  at = list(a = 0.3, x = x, v = matrix(v, 5, 1))
  mx = 0.3*x[-5, ] + (v[-1] - v[-5])
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(k)), parameters = at))),
               dnorm(0.3, 0.5, 1, log = TRUE) + dnorm(v[1], 0, 1, log = TRUE) + sum(dnorm(v[-1], 0.5*v[-5] + 0.2*x[-5, 1], 1, log = TRUE)) +
               sum(dnorm(x[1, ], v[1], 1, log = TRUE)) + sum(dnorm(x[-1, ], mx, sqrt(0.5), log = TRUE)) + sum(dnorm(csmc_y, x[, 1] + x[, 2], 1, log = TRUE)),
               tolerance = 1e-10)
  expect_equal(csmc_gradient(k, at, "a", 2L), sum((x[-1, ] - mx)*x[-5, ])/0.5, tolerance = 1e-10)
  refused = function(lines, message, moves = "conditional_smc(x, particles = 20)")
    expect_error(suppressMessages(ilike::compile(route_b_file(lines, route_b_y, moves))), message, fixed = TRUE)
  mv = "mvnorm([0, 0], [[1, 0], [0, 1]])"
  refused(c(paste0("  x[1, ] ~ ", mv), "  for (t in 2:5) x[t, ] ~ mvnorm(x[t - 1], [[1, 0], [0, 1]])", meas),
          "x's state is a row x[t, ] (a vector), so it is read as x[t, ] or x[t, d], with two indices")
  refused(c("  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t, ] ~ mvnorm(x[t - 1, ], [[1, 0], [0, 1]])", meas), "x's first state and transition differ in shape")
  refused(c("  x[1, ] ~ norm(0, 1)", "  for (t in 2:5) x[t, ] ~ mvnorm(x[t - 1, ], [[1, 0], [0, 1]])", meas), "a row x[…, ] has a distribution of a vector")
  refused(c("  for (d in 2:3) x[1, d] ~ norm(0, 1)", "  for (t in 2:5) for (d in 1:2) x[t, d] ~ norm(x[t - 1, d], 1)", meas),
          "the loop over x's elements runs from 1 to the state's length")
  # (C414: a row's new value may be read; here x reads v[t] and v reads x[t, 1], a cycle)
  refused(c(xv[1:2], "  for (t in 2:5) v[t] ~ norm(0.5 * v[t - 1] + 0.2 * x[t, 1], 1)", xv[4:6]),
          "the transitions of x, v read each other at the same time, so they cannot be drawn one after the other",
          "conditional_smc([x, v], particles = 20)")
})

# (C414) another chain's transition reading a row state's new value, by
# element x[t, d] or whole x[t, ]: v[t] ~ norm(0.5 v[t - 1] + x[t, 1] - 0.3 x[t, 2])
# with x[t, ] ~ mvnorm(A x[t - 1, ], Q); the joint state (x, v) is linear Gaussian
row_new_data = "y = [0.5, 1.0, 0.2, -0.3, 0.8]; w = [0.3, -0.4, 1.1, 0.6, -0.2]"
row_new_lines = function(vline) c("  a ~ unif(0, 1)", "  x[1, ] ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
  "  for (t in 2:5) x[t, ] ~ mvnorm([[a, 0.2], [-0.1, a]] %*% x[t - 1, ], [[0.5, 0.2], [0.2, 0.5]])", "  v[1] ~ norm(0, 1)", vline,
  "  for (t in 1:5) y[t] ~ norm(v[t], 1)", "  for (t in 1:5) w[t] ~ norm(x[t, 1] + x[t, 2], 1)")
row_new_elements = "  for (t in 2:5) v[t] ~ norm(0.5 * v[t - 1] + x[t, 1] - 0.3 * x[t, 2], sqrt(0.4))"
row_new_whole = "  for (t in 2:5) v[t] ~ norm(0.5 * v[t - 1] + [1, -0.3] %*% x[t, ], sqrt(0.4))"

test_that("conditional_smc([x, v], …) on model statements: v's transition reading x's new row, densities, gradient, a short run", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = c(0.5, 1.0, 0.2, -0.3, 0.8); w = c(0.3, -0.4, 1.1, 0.6, -0.2)
  a = 0.6; A = matrix(c(a, -0.1, 0.2, a), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.5), 2); cc = c(1, -0.3)
  X = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3, 0.2, 0.1, -0.4, 0.3), 5, 2); V = c(0.2, -0.1, 0.3, 0, -0.2)
  lmv = function(u, m, S) { d = u - m; as.numeric(-0.5*length(d)*log(2*pi) - 0.5*log(det(S)) - 0.5*t(d) %*% solve(S, d)) }
  hand = dunif(a, 0, 1, log = TRUE) + lmv(X[1, ], c(0, 0), diag(2)) + sum(sapply(2:5, function(t) lmv(X[t, ], A %*% X[t - 1, ], Q))) +
    dnorm(V[1], 0, 1, log = TRUE) + sum(dnorm(V[-1], 0.5*V[-5] + X[-1, ] %*% cc, sqrt(0.4), log = TRUE)) +
    sum(dnorm(y, V, 1, log = TRUE)) + sum(dnorm(w, X[, 1] + X[, 2], 1, log = TRUE))
  at = list(a = a, x = X, v = matrix(V, 5, 1))
  for (vline in c(row_new_elements, row_new_whole)) {
    f = route_b_file(row_new_lines(vline), row_new_data, "conditional_smc([x, v], particles = 20, path = backward)")
    expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at))), hand, tolerance = 1e-12)
  }
  # the gradient in a (x's transition; v's reads x's new value, not a)
  dA = matrix(c(1, 0, 0, 1), 2)
  expect_equal(csmc_gradient(f, at, "a", 2L), sum(sapply(2:5, function(t) t(dA %*% X[t - 1, ]) %*% solve(Q, X[t, ] - A %*% X[t - 1, ]))), tolerance = 1e-10)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "v") & (o$Dimension == 3)])), 20)
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 8)])), 20)
})

test_that("conditional_smc([x, v], …) on model statements: the smoothing law when v reads x's new row", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = c(0.5, 1.0, 0.2, -0.3, 0.8); w = c(0.3, -0.4, 1.1, 0.6, -0.2)
  a = 0.6; A = matrix(c(a, -0.1, 0.2, a), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.5), 2); cc = c(1, -0.3)
  # the exact smoother on s = (x1, x2, v): v_t = 0.5 v_{t-1} + c'(A x_{t-1} + noise) + its own noise
  F = rbind(cbind(A, 0), c(cc %*% A, 0.5)); W = rbind(cbind(Q, Q %*% cc), c(cc %*% Q, c(cc %*% Q %*% cc) + 0.4))
  H = rbind(c(0, 0, 1), c(1, 1, 0)); Y = cbind(y, w)
  mf = Pf = mp = Pp = list()
  for (t in 1:5) {
    if (t == 1) { m = c(0, 0, 0); P = diag(3) } else { m = F %*% mf[[t - 1]]; P = F %*% Pf[[t - 1]] %*% t(F) + W }
    mp[[t]] = m; Pp[[t]] = P; K = P %*% t(H) %*% solve(H %*% P %*% t(H) + diag(2))
    mf[[t]] = m + K %*% (Y[t, ] - H %*% m); Pf[[t]] = P - K %*% H %*% P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[[t]] %*% t(F) %*% solve(Pp[[t + 1]]); ms[[t]] = mf[[t]] + G %*% (ms[[t + 1]] - mp[[t + 1]])
                   Ps[[t]] = Pf[[t]] + G %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(G) }
  f = route_b_file(row_new_lines(row_new_elements), row_new_data, "conditional_smc([x, v], particles = 20, path = backward)", 20000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a))))
  o = ilike::load_mcmc_output("csmc_output")
  x = o[o$ParameterName == "x", ]; v = o[o$ParameterName == "v", ]
  means = cbind(matrix(tapply(x$Value, x$Dimension, mean), 5), tapply(v$Value, v$Dimension, mean))
  variances = cbind(matrix(tapply(x$Value, x$Dimension, var), 5), tapply(v$Value, v$Dimension, var))
  expect_lt(max(abs(means - t(sapply(ms, c)))), 0.03)
  expect_lt(max(abs(variances/t(sapply(Ps, diag)) - 1)), 0.08)
})

test_that("conditional_smc(x, …) on model statements: the smoothing law of a vector state", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  # the exact smoother of (x[t, 1], x[t, 2]) at a = 0.7: A = a I, Q = 0.5 I, P0 = I; y_t = x1 + x2 (sd 1), w at times 2-4 on x2 (sd 0.7)
  a = 0.7; w = c(0.2, -0.4, 0.6); A = diag(a, 2)
  mf = Pf = mp = Pp = list()
  for (t in 1:5) {
    if (t == 1) { m = c(0, 0); P = diag(2) } else { m = A %*% mf[[t - 1]]; P = A %*% Pf[[t - 1]] %*% t(A) + diag(0.5, 2) }
    mp[[t]] = m; Pp[[t]] = P
    H = matrix(c(1, 1), 1); R = matrix(1); z = csmc_y[t]
    if (t %in% 2:4) { H = rbind(H, c(0, 1)); R = diag(c(1, 0.49)); z = c(z, w[t - 1]) }
    K = P %*% t(H) %*% solve(H %*% P %*% t(H) + R); mf[[t]] = m + K %*% (z - H %*% m); Pf[[t]] = P - K %*% H %*% P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[[t]] %*% t(A) %*% solve(Pp[[t + 1]]); ms[[t]] = mf[[t]] + G %*% (ms[[t + 1]] - mp[[t + 1]])
                   Ps[[t]] = Pf[[t]] + G %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(G) }
  f = route_b_file(vector_state_elements("  a ~ unif(0, 1)"), vector_state_data, "conditional_smc(x, particles = 20, path = backward)", 20000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7))))
  o = ilike::load_mcmc_output("csmc_output")
  o = o[o$ParameterName == "x", ]
  # (the path's T x 2 matrix in column order: dimensions 1-5 are x[, 1], 6-10 x[, 2])
  expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - c(sapply(ms, `[`, 1), sapply(ms, `[`, 2)))), 0.03)
  expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/c(sapply(Ps, function(P) P[1, 1]), sapply(Ps, function(P) P[2, 2])) - 1)), 0.08)
})

# (C406, step 3 item 4) a measurement reading the previous state,
# y[t] ~ g(· | x[t], x[t - 1]) at the times 2..T: the filter evaluates it with
# the particle's ancestor; backward and ancestor sampling weight a candidate
# previous state by the transition times these measurements
lagged_lines = c("  a ~ unif(0, 1)", "  b ~ norm(0, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], sqrt(0.5))",
                 "  for (t in 1:1) y[t] ~ norm(x[t], 1)", "  for (t in 2:5) y[t] ~ norm(x[t] + b * x[t - 1], 1)")

test_that("conditional_smc(x, …) on model statements: a measurement reading x[t - 1], densities, gradients, a short run, refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = csmc_y; x = c(0.1, 0.4, -0.2, 0.3, 0.5); a = 0.7; b = 0.5
  at = list(a = a, b = b, x = matrix(x, 5, 1))
  f = route_b_file(lagged_lines, route_b_y)
  recipe = suppressMessages(ilike::compile(f))
  hand = dunif(a, 0, 1, log = TRUE) + dnorm(b, 0, 1, log = TRUE) + dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], a*x[-5], sqrt(0.5), log = TRUE)) +
    dnorm(y[1], x[1], 1, log = TRUE) + sum(dnorm(y[-1], x[-1] + b*x[-5], 1, log = TRUE))
  expect_equal(as.numeric(ilike::evaluate_log(recipe, parameters = at)), hand, tolerance = 1e-12)
  # (factor 2, the path's: the transition's term in a, the lagged measurement's in b)
  expect_equal(csmc_gradient(f, at, "a", 2L), sum((x[-1] - a*x[-5])*x[-5])/0.5, tolerance = 1e-10)
  expect_equal(csmc_gradient(f, at, "b", 2L), sum((y[-1] - x[-1] - b*x[-5])*x[-5]), tolerance = 1e-10)
  # through a node, and with a row state read by its elements
  nodes = c(lagged_lines[1:5], "  for (t in 2:5) m[t] <- x[t] + b * x[t - 1]", "  for (t in 2:5) y[t] ~ norm(m[t], 1)")
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(route_b_file(nodes, route_b_y))), parameters = at)), hand, tolerance = 1e-12)
  xr = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3, 0.2, 0.1, -0.4, 0.3), 5, 2)
  rows = c("  x[1, ] ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  for (t in 2:5) x[t, ] ~ mvnorm(x[t - 1, ], [[1, 0], [0, 1]])",
           "  for (t in 1:1) y[t] ~ norm(x[t, 1], 1)", "  for (t in 2:5) y[t] ~ norm(x[t, 1] + 0.5 * x[t - 1, 2], 1)")
  hand_rows = sum(dnorm(xr[1, ], 0, 1, log = TRUE)) + sum(dnorm(xr[-1, ], xr[-5, ], 1, log = TRUE)) + dnorm(y[1], xr[1, 1], 1, log = TRUE) +
    sum(dnorm(y[-1], xr[-1, 1] + 0.5*xr[-5, 2], 1, log = TRUE))
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(route_b_file(rows, route_b_y))), parameters = list(x = xr))),
               hand_rows, tolerance = 1e-12)
  # a short run, started without the path (drawn by a filter weighting with the lagged measurement)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(route_b_file(lagged_lines, route_b_y, "conditional_smc(x, particles = 20, path = ancestor_sampling)"))),
                               results_name = "csmc_output", seed = 1, initial_values = list(list(a = a, b = b))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 3)])), 20)
  # refusals
  refused = function(lines, message)
    expect_error(suppressMessages(ilike::compile(route_b_file(lines, route_b_y))), message, fixed = TRUE)
  refused(c(lagged_lines[1:4], "  for (t in 1:5) y[t] ~ norm(x[t] + b * x[t - 1], 1)"), "there is none at the first time: start its loop at 2")
  refused(c(lagged_lines[1:5], "  for (t in 2:5) y[t] ~ norm(x[t] + b * x[t - 2], 1)"), "x is read at different times")
})

# (C409) averaged(…, latent = x) alone turns the statements into
# ssm(…, path = x) too (MHAAR on the path, no conditional_smc move needed);
# with the lagged measurement of C406, whose pairwise term the averaged step
# takes from stored_run_terms

test_that("averaged(…, latent = x) on model statements: the path model without a conditional_smc move", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  y = csmc_y; x = c(0.1, 0.4, -0.2, 0.3, 0.5); a = 0.7; b = 0.5
  lines = c("  b ~ unif(-2, 2)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t] ~ norm(0.7 * x[t - 1], sqrt(0.5))",
            "  for (t in 1:1) y[t] ~ norm(x[t], 1)", "  for (t in 2:5) y[t] ~ norm(x[t] + b * x[t - 1], 1)")
  f = route_b_file(lines, route_b_y, "averaged(unif_rw(b, 0.5), latent = x, points = 10)")
  recipe = suppressMessages(ilike::compile(f))
  hand = dunif(b, -2, 2, log = TRUE) + dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], a*x[-5], sqrt(0.5), log = TRUE)) +
    dnorm(y[1], x[1], 1, log = TRUE) + sum(dnorm(y[-1], x[-1] + b*x[-5], 1, log = TRUE))
  expect_equal(as.numeric(ilike::evaluate_log(recipe, parameters = list(b = b, x = matrix(x, 5, 1)))), hand, tolerance = 1e-12)
  # a short run started without the path (drawn by a filter with the move's ten points)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(recipe, results_name = "csmc_output", seed = 1, initial_values = list(list(b = 0))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 3)])), 20)
  expect_gt(length(unique(o$Value[o$ParameterName == "b"])), 20)
  # MHAAR-S (paths = N) too
  expect_silent(suppressMessages(ilike::compile(route_b_file(lines, route_b_y, "averaged(unif_rw(b, 0.5), latent = x, points = 10, paths = 5)"))))
  skip_on_cran()
  # the exact posterior of b: the Kalman filter on (x[t], x[t - 1]), on a grid
  kf = function(b) { A = matrix(c(a, 1, 0, 0), 2); Q = diag(c(0.5, 0)); m = c(0, 0); P = diag(c(1, 0)); l = 0
    for (t in 1:5) { if (t > 1) { m = A %*% m; P = A %*% P %*% t(A) + Q }
      H = if (t == 1) matrix(c(1, 0), 1) else matrix(c(1, b), 1); S = c(H %*% P %*% t(H) + 1)
      l = l + dnorm(y[t], c(H %*% m), sqrt(S), log = TRUE); K = P %*% t(H)/S; m = m + K %*% (y[t] - H %*% m); P = P - K %*% H %*% P }
    l }
  g = seq(-1.999, 1.999, by = 0.002); w = exp(sapply(g, kf)); w = w/sum(w); m = sum(g*w); s = sqrt(sum(g^2*w) - m^2)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(route_b_file(lines, route_b_y, "averaged(unif_rw(b, 0.5), latent = x, points = 10)", 40000))),
                               results_name = "csmc_output", seed = 1, initial_values = list(list(b = 0))))
  o = ilike::load_mcmc_output("csmc_output"); bb = o$Value[o$ParameterName == "b"]
  expect_lt(abs(mean(bb) - m), 0.05)
  expect_equal(sd(bb), s, tolerance = 0.05)
})

test_that("conditional_smc(x, …) on model statements: the smoothing law with a measurement reading x[t - 1]", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  # the exact smoother on the augmented state (x[t], x[t - 1]) at a = 0.7, b = 0.5
  a = 0.7; b = 0.5; A = matrix(c(a, 1, 0, 0), 2); Q = diag(c(0.5, 0))
  mf = Pf = mp = Pp = list()
  for (t in 1:5) {
    if (t == 1) { m = c(0, 0); P = diag(c(1, 0)) } else { m = A %*% mf[[t - 1]]; P = A %*% Pf[[t - 1]] %*% t(A) + Q }
    mp[[t]] = m; Pp[[t]] = P
    H = if (t == 1) matrix(c(1, 0), 1) else matrix(c(1, b), 1)
    K = P %*% t(H) / c(H %*% P %*% t(H) + 1); mf[[t]] = m + K %*% (csmc_y[t] - H %*% m); Pf[[t]] = P - K %*% H %*% P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[[t]] %*% t(A) %*% solve(Pp[[t + 1]]); ms[[t]] = mf[[t]] + G %*% (ms[[t + 1]] - mp[[t + 1]])
                   Ps[[t]] = Pf[[t]] + G %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(G) }
  for (path in c("backward", "ancestor_sampling")) {
    unlink("csmc_output", recursive = TRUE)
    f = route_b_file(lagged_lines, route_b_y, paste0("conditional_smc(x, particles = 20, path = ", path, ")"), 20000)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a, b = b))))
    o = ilike::load_mcmc_output("csmc_output")
    o = o[o$ParameterName == "x", ]
    expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - sapply(ms, `[`, 1))), 0.03)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/sapply(Ps, function(P) P[1, 1]) - 1)), 0.08)
  }
})

# (C407) the matrix product %*% (R's): in mvnorm and mvt means with vector
# arithmetic around it, as a number (an inner product), in Route B's
# transition; gradients passed back through it exactly
matmul_X = matrix(c(1, 0.5, -0.3, 2, 0.1, 1.2), 3, 2)
matmul_y = c(0.4, -0.2, 1.1)
matmul_S = matrix(c(1, 0.3, 0, 0.3, 1, 0.2, 0, 0.2, 1), 3)
matmul_text = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
matmul_data = paste0("X = ", matmul_text(matmul_X), "; y = [", paste(matmul_y, collapse = ", "), "]; S = ", matmul_text(matmul_S))
matmul_dmv = function(v, m, S) -0.5*length(v)*log(2*pi) - 0.5*log(det(S)) - 0.5*sum((v - m)*solve(S, v - m))
matmul_differences = function(f, at, v) { th = at[[v]]; g = th*0; h = 1e-5
  for (k in seq_along(th)) { up = at; up[[v]][k] = th[k] + h; dn = at; dn[[v]][k] = th[k] - h
    g[k] = (as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = up, index = 2L)) -
            as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = dn, index = 2L)))/(2*h) }
  as.numeric(g) }
matmul_route_b = c("  a ~ unif(0, 1)", "  x[1, ] ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
                   "  for (t in 2:5) x[t, ] ~ mvnorm([[a, 0.2], [-0.1, a]] %*% x[t - 1, ], [[0.5, 0.2], [0.2, 0.5]])",
                   "  for (t in 1:5) y[t] ~ norm(x[t, 1] + x[t, 2], 1)")

test_that("the matrix product %*%: densities against R's, exact gradients, Route B, refusals", {
  X = matmul_X; y = matmul_y; S = matmul_S; b = c(0.3, -0.5)
  compiled = function(lines, data = matmul_data, moves = "metropolis(norm_rw(b, 0.1))")
    suppressMessages(ilike::compile(route_b_file(lines, data, moves, 10)))
  # a mean X %*% b
  f = route_b_file(c("  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  y ~ mvnorm(X %*% b, S)"), matmul_data, "metropolis(norm_rw(b, 0.1))", 10)
  at = list(b = matrix(b, 2, 1))
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at)),
               matmul_dmv(y, X %*% b, S) + sum(dnorm(b, 0, 1, log = TRUE)), tolerance = 1e-12)
  expect_equal(csmc_gradient(f, at, "b", 2L), as.numeric(t(X) %*% solve(S, y - X %*% b)), tolerance = 1e-10)
  # an inner product used as a number
  f = route_b_file(c("  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  s ~ unif(0, 5)", "  for (i in 1:3) y[i] ~ norm(X[i, ] %*% b + 0.1, s)"),
                   matmul_data, "metropolis(norm_rw(b, 0.1))", 10)
  at = list(b = matrix(b, 2, 1), s = 0.7); mu = X %*% b + 0.1
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at)),
               sum(dnorm(b, 0, 1, log = TRUE)) + dunif(0.7, 0, 5, log = TRUE) + sum(dnorm(y, mu, 0.7, log = TRUE)), tolerance = 1e-12)
  expect_equal(csmc_gradient(f, at, "b", 2L), as.numeric(t(X) %*% ((y - mu)/0.49)), tolerance = 1e-10)
  # vector arithmetic around it (precedence as R's: a * X %*% b is a * (X %*% b)), and a matrix parameter A
  f = route_b_file(c("  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  m ~ mvnorm([0, 0, 0], S)", "  a ~ norm(0, 1)",
                     "  y ~ mvnorm(m + a * X %*% b - 0.5 * (-X %*% b), S)"), matmul_data, "metropolis(norm_rw(b, 0.1))", 10)
  at = list(b = matrix(b, 2, 1), m = matrix(c(0.1, 0.2, -0.1), 3, 1), a = 0.6)
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = at, index = 2L)),
               matmul_dmv(y, at$m + 1.1 * X %*% b, S), tolerance = 1e-12)
  for (v in c("b", "m", "a"))
    expect_equal(csmc_gradient(f, at, v, 2L), matmul_differences(f, at, v), tolerance = 1e-6)
  f = route_b_file(c("  for (i in 1:3) for (j in 1:2) A[i, j] ~ norm(0, 1)", "  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  y ~ mvnorm(A %*% b, S)"),
                   matmul_data, "metropolis(norm_rw(b, 0.1))", 10)
  expect_equal(csmc_gradient(f, list(A = X, b = matrix(b, 2, 1)), "A", 2L), as.numeric(solve(S, y - X %*% b) %*% t(b)), tolerance = 1e-10)
  # a row mu[k, ] as a mean has its gradient (it had none before)
  f = route_b_file(c("  for (k in 1:2) mu[k, ] ~ mvnorm([0, 0, 0], S)", "  y ~ mvnorm(mu[2, ], S)"), matmul_data, "metropolis(norm_rw(mu, 0.1))", 10)
  at = list(mu = matrix(c(0.1, 0.2, -0.3, 0.4, 0.5, 0.0), 2, 3))
  expect_equal(csmc_gradient(f, at, "mu", 2L), as.numeric(rbind(0, t(solve(S, y - at$mu[2, ])))), tolerance = 1e-10)
  # numbers folded when compiling
  expect_equal(as.numeric(ilike::evaluate_log(compiled(c("  b ~ norm(0, 1)", "  y ~ mvnorm([[1, 2], [3, 4], [5, 6]] %*% [1, 1] + b, S)")),
                                              parameters = list(b = 0.2))), dnorm(0.2, log = TRUE) + matmul_dmv(y, c(3.2, 7.2, 11.2), S), tolerance = 1e-12)
  # Route B: x[t, ] ~ mvnorm(A %*% x[t - 1, ], Q), A reading a; and a short run
  x = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3, 0.2, 0.1, -0.4, 0.3), 5, 2); a = 0.7
  A = matrix(c(a, -0.1, 0.2, a), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.5), 2)
  f = route_b_file(matmul_route_b, route_b_y)
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = a, x = x))),
               dunif(a, 0, 1, log = TRUE) + matmul_dmv(x[1, ], c(0, 0), diag(2)) + sum(sapply(2:5, function(t) matmul_dmv(x[t, ], A %*% x[t - 1, ], Q))) +
                 sum(dnorm(csmc_y, x[, 1] + x[, 2], 1, log = TRUE)), tolerance = 1e-12)
  expect_equal(csmc_gradient(f, list(a = a, x = x), "a", 2L),
               sum(sapply(2:5, function(t) sum(solve(Q, x[t, ] - A %*% x[t - 1, ]) * x[t - 1, ]))), tolerance = 1e-10)
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 7)])), 20)
  # refusals: sizes that do not conform (when compiling, and when running), "*" between two matrices
  expect_error(compiled(c("  b ~ norm(0, 1)", "  y ~ mvnorm([[1, 2], [3, 4]] %*% [1, 2, 3], S)")), "the two sides of %*% do not conform (2 x 2 and 3 x 1)",
               fixed = TRUE)
  r = compiled(c("  b ~ mvnorm([0, 0, 0], S)", "  y ~ mvnorm(X %*% b, S)"))
  expect_error(ilike::evaluate_log(r, parameters = list(b = matrix(1:3, 3, 1))), "the two sides of %*% do not conform (3 x 2 and 3 x 1)", fixed = TRUE)
  r = compiled(c("  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  y ~ mvnorm(X * b, S)"))
  expect_error(ilike::evaluate_log(r, parameters = list(b = matrix(b, 2, 1))), "have different sizes (3 x 2 and 2 x 1)", fixed = TRUE)
})

# (C408) the vector distributions' gradients: a covariance or scale written as
# an expression of parameters reached nothing (mvnorm) or was refused (mvt);
# a row target x[e, ] had its gradient reshaped into the whole variable
test_that("mvnorm, mvt and dirichlet gradients: covariance expressions and row targets, against differences", {
  differences = function(f, at, v, index) { th = at[[v]]; g = th*0; h = 1e-5; r = suppressMessages(ilike::compile(f))
    for (k in seq_along(th)) { up = at; up[[v]][k] = th[k] + h; dn = at; dn[[v]][k] = th[k] - h
      g[k] = (as.numeric(ilike::evaluate_log(r, parameters = up, index = index)) - as.numeric(ilike::evaluate_log(r, parameters = dn, index = index)))/(2*h) }
    as.numeric(g) }
  file = function(lines, data = "y = [0.4, -0.2]", move = "metropolis(norm_rw(s, 0.1))") route_b_file(lines, data, move, 10)
  f = file(c("  s ~ unif(0, 5)", "  y ~ mvnorm([0.1, 0.2], s^2 * [[1, 0.3], [0.3, 1]])"))
  expect_equal(csmc_gradient(f, list(s = 0.8), "s", 2L), differences(f, list(s = 0.8), "s", 2L), tolerance = 1e-6)
  f = file(c("  s ~ unif(0, 5)", "  y ~ mvt(4, [0.1, 0.2], [[s, 0.3], [0.3, s]])"))
  expect_equal(csmc_gradient(f, list(s = 0.8), "s", 2L), differences(f, list(s = 0.8), "s", 2L), tolerance = 1e-6)
  mu = list(mu = matrix(c(0.1, 0.2, -0.3, 0.4, 0.5, 0), 3, 2))
  for (d in c("mvnorm([0, 0], [[1, 0.3], [0.3, 1]])", "mvt(5, [0, 0], [[1, 0.3], [0.3, 1]])")) {
    f = file(c(paste0("  for (k in 1:3) mu[k, ] ~ ", d), "  y ~ mvnorm(mu[2, ], [[1, 0], [0, 1]])"), move = "metropolis(norm_rw(mu, 0.1))")
    expect_equal(csmc_gradient(f, mu, "mu", 1L), differences(f, mu, "mu", 1L), tolerance = 1e-6)
  }
  # (a simplex row: against (a - 1)/theta, differences leave the simplex)
  th = matrix(c(0.2, 0.5, 0.3, 0.3, 0.5, 0.2), 2, 3, byrow = TRUE)
  f = file(c("  for (k in 1:2) th[k, ] ~ dirichlet([2, 3, 4])", "  for (i in 1:3) z[i] ~ categorical(th[1, ])"), "z = [1, 2, 2]", "metropolis(norm_rw(th, 0.01))")
  expect_equal(csmc_gradient(f, list(th = th), "th", 1L), as.numeric(sweep(1/th, 2, c(1, 2, 3), `*`)), tolerance = 1e-10)
})

test_that("the matrix product %*%: the smoothing law of x[t, ] ~ mvnorm(A %*% x[t - 1, ], Q)", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  a = 0.7; A = matrix(c(a, -0.1, 0.2, a), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.5), 2); H = matrix(c(1, 1), 1)
  mf = Pf = mp = Pp = list()
  for (t in 1:5) {
    if (t == 1) { m = c(0, 0); P = diag(2) } else { m = A %*% mf[[t - 1]]; P = A %*% Pf[[t - 1]] %*% t(A) + Q }
    mp[[t]] = m; Pp[[t]] = P
    K = P %*% t(H) / c(H %*% P %*% t(H) + 1); mf[[t]] = m + K %*% (csmc_y[t] - H %*% m); Pf[[t]] = P - K %*% H %*% P
  }
  ms = mf; Ps = Pf
  for (t in 4:1) { G = Pf[[t]] %*% t(A) %*% solve(Pp[[t + 1]]); ms[[t]] = mf[[t]] + G %*% (ms[[t + 1]] - mp[[t + 1]])
                   Ps[[t]] = Pf[[t]] + G %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(G) }
  f = route_b_file(matmul_route_b, route_b_y, "conditional_smc(x, particles = 20, path = backward)", 20000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a))))
  o = ilike::load_mcmc_output("csmc_output")
  o = o[o$ParameterName == "x", ]
  expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - c(sapply(ms, `[`, 1), sapply(ms, `[`, 2)))), 0.03)
  expect_lt(max(abs(tapply(o$Value, o$Dimension, var)/c(sapply(Ps, function(P) P[1, 1]), sapply(Ps, function(P) P[2, 2])) - 1)), 0.08)
})

# (M5, dev/interface.md 3.14b) t(), solve() and matrix-valued deterministic
# nodes: a whole node M <- e and a row node m[i, ] <- e, read whole, by row and
# by element; exact gradients through them; a singular A outside the support
m5_L = matrix(c(1.2, 0.3, -0.2, 0, 0.9, 0.4, 0.1, 0, 1.1), 3)
m5_data = paste0(matmul_data, "; z = [0.3, -0.4, 0.8]; Y = ", matmul_text(matrix(c(0.5, -0.1, 0.9, 0.2, 0.4, -0.6), 3, 2)))
m5_differences = function(f, at, v, index) { r = suppressMessages(ilike::compile(f)); th = at[[v]]; g = th*0; h = 1e-5
  for (k in seq_along(th)) { up = at; up[[v]][k] = th[k] + h; dn = at; dn[[v]][k] = th[k] - h
    g[k] = (as.numeric(ilike::evaluate_log(r, parameters = up, index = index)) - as.numeric(ilike::evaluate_log(r, parameters = dn, index = index)))/(2*h) }
  as.numeric(g) }

test_that("t(), solve() and matrix nodes: densities against R's, exact gradients, a singular matrix", {
  X = matmul_X; y = matmul_y; z = c(0.3, -0.4, 0.8); L = m5_L; b = c(0.3, -0.5, 0.2); cc = c(0.4, -0.7)
  # S3 <- t(L) %*% L and P <- solve(S3) (whole nodes, one reading the other); solve(L, b) as a mean;
  # S3[i, 2] (an element of a whole node) and t(X[i, ]) %*% cc (a number)
  f = route_b_file(c("  for (i in 1:3) for (j in 1:3) L[i, j] ~ norm(0, 1)", "  b ~ mvnorm([0, 0, 0], S)", "  cc ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
                     "  S3 <- t(L) %*% L", "  P <- solve(S3)", "  y ~ mvnorm(solve(L, b), P)", "  for (i in 1:3) z[i] ~ norm(S3[i, 2] + t(X[i, ]) %*% cc, 1)"),
                   m5_data, "metropolis(norm_rw(b, 0.1))", 10)
  at = list(L = L, b = matrix(b, 3, 1), cc = matrix(cc, 2, 1)); S3 = t(L) %*% L
  r = suppressMessages(ilike::compile(f))
  expect_equal(as.numeric(ilike::evaluate_log(r, parameters = at, index = 2L)), matmul_dmv(y, solve(L, b), solve(S3)), tolerance = 1e-12)
  expect_equal(as.numeric(ilike::evaluate_log(r, parameters = at, index = 3L)), sum(dnorm(z, S3[, 2] + X %*% cc, 1, log = TRUE)), tolerance = 1e-12)
  for (v in c("L", "b")) expect_equal(csmc_gradient(f, at, v, 2L), m5_differences(f, at, v, 2L), tolerance = 1e-6)
  for (v in c("L", "cc")) expect_equal(csmc_gradient(f, at, v, 3L), m5_differences(f, at, v, 3L), tolerance = 1e-6)
  # a singular L: the log density is -Inf there
  L0 = L; L0[, 3] = L0[, 1] + L0[, 2]
  expect_identical(as.numeric(ilike::evaluate_log(r, parameters = list(L = L0, b = matrix(b, 3, 1), cc = matrix(cc, 2, 1)), index = 2L)), -Inf)
  # a row node m[i, ] <- B %*% x[i, ], read as a row and by element; moves on single elements:
  # check_factor_index, and the same chain with plates off
  B = matrix(c(0.8, -0.2, 0.3, 1.1), 2); x = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3), 3, 2); Y = matrix(c(0.5, -0.1, 0.9, 0.2, 0.4, -0.6), 3, 2)
  f = route_b_file(c("  for (i in 1:2) for (j in 1:2) B[i, j] ~ norm(0, 1)", "  for (i in 1:3) for (j in 1:2) x[i, j] ~ norm(0, 1)",
                     "  for (i in 1:3) m[i, ] <- B %*% x[i, ]", "  for (i in 1:3) Y[i, ] ~ mvnorm(m[i, ], [[1, 0.3], [0.3, 1]])",
                     "  for (i in 1:3) z[i] ~ norm(m[i, 1], 1)"), m5_data, "metropolis(norm_rw(B, 0.2))", 200,
                   extra = character(0))
  # ((C416) B[2, j] alone: B is read whole inside %*%, so its reads must list every element)
  lines = readLines(f); lines = append(lines, c("  for (i in 1:3) move e = metropolis(norm_rw(x[i, 1], 0.5))", "  for (j in 1:2) move g = metropolis(norm_rw(B[2, j], 0.3))"),
                                       after = grep("move m1", lines)); writeLines(lines, f)
  at = list(B = B, x = x); M = x %*% t(B); S2 = matrix(c(1, 0.3, 0.3, 1), 2)
  r = suppressMessages(ilike::compile(f))
  expect_equal(as.numeric(ilike::evaluate_log(r, parameters = at, index = 2L)), sum(sapply(1:3, function(i) matmul_dmv(Y[i, ], M[i, ], S2))), tolerance = 1e-12)
  expect_equal(as.numeric(ilike::evaluate_log(r, parameters = at, index = 3L)), sum(dnorm(z, M[, 1], 1, log = TRUE)), tolerance = 1e-12)
  for (v in c("B", "x")) for (k in 2:3) expect_equal(csmc_gradient(f, at, v, k), m5_differences(f, at, v, k), tolerance = 1e-6)
  on.exit({ options(ilike.plate_factors = TRUE); unlink("m5_output", recursive = TRUE) }, add = TRUE)
  chain = function(plates) { options(ilike.plate_factors = plates); unlink("m5_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "m5_output", seed = 1, initial_values = list(at), check_factor_index = TRUE))
    ilike::load_mcmc_output("m5_output")$Value }
  expect_identical(chain(TRUE), chain(FALSE))
})

test_that("matrix nodes in Route B: a row node in the transition reading a whole node, an element of a row node in the measurement", {
  x = matrix(c(0.1, 0.4, -0.2, 0.3, 0.5, -0.3, 0.2, 0.1, -0.4, 0.3), 5, 2); a = 0.7
  A = matrix(c(a, -0.1, 0.2, a), 2); Q = matrix(c(0.5, 0.2, 0.2, 0.5), 2)
  f = route_b_file(c("  a ~ unif(0, 1)", "  A <- t([[a, -0.1], [0.2, a]])", "  for (t in 2:5) m[t, ] <- A %*% x[t - 1, ]",
                     "  for (t in 1:5) h[t, ] <- [[1, 1], [0, 1]] %*% x[t, ]", "  x[1, ] ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
                     "  for (t in 2:5) x[t, ] ~ mvnorm(m[t, ], [[0.5, 0.2], [0.2, 0.5]])", "  for (t in 1:5) y[t] ~ norm(h[t, 1], 1)"), route_b_y)
  expect_equal(as.numeric(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = a, x = x))),
               dunif(a, 0, 1, log = TRUE) + matmul_dmv(x[1, ], c(0, 0), diag(2)) + sum(sapply(2:5, function(t) matmul_dmv(x[t, ], A %*% x[t - 1, ], Q))) +
                 sum(dnorm(csmc_y, x[, 1] + x[, 2], 1, log = TRUE)), tolerance = 1e-12)
  expect_equal(csmc_gradient(f, list(a = a, x = x), "a", 2L),
               sum(sapply(2:5, function(t) sum(solve(Q, x[t, ] - A %*% x[t - 1, ]) * x[t - 1, ]))), tolerance = 1e-10)
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1, initial_values = list(list(a = a))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 7)])), 20)
})

test_that("t(), solve() and matrix nodes: the refusals", {
  refused = function(lines, message, moves = "metropolis(norm_rw(b, 0.1))")
    expect_error(suppressMessages(ilike::compile(route_b_file(c("  b ~ mvnorm([0, 0], [[1, 0], [0, 1]])", lines), m5_data, moves, 10))), message, fixed = TRUE)
  refused("  y ~ mvnorm(solve([[1, 2], [2, 4]], [1, 1, 1]) + b[1], S)", "solve: b has 3 row(s), A 2.")
  refused("  y ~ mvnorm(solve([[1, 2], [2, 4]]) %*% b, S)", "solve: A is singular.")
  refused("  y ~ mvnorm(t(X, X) %*% b, S)", "t(A) takes one argument.")
  refused(c("  for (i in 1:3) m[i, ] <- X[i, ] %*% b", "  for (i in 1:3) y[i] ~ norm(m[i], 1)"), "m is a row node (m[i, ] <- …): read it as m[i, ] (the row) or m[i, d] (an element).")
  refused(c("  for (i in 1:3) m[i, ] <- X[i, ] %*% b", "  y ~ mvnorm(m, S)"), "m is a deterministic node: use it with its indices.")
  refused(c("  m[1, ] <- X[1, ] %*% b", "  y[1] ~ norm(m[1, 1], 1)"), "a row node is for (i in …) m[i, ] <- …, its row index the loop's index.")
  refused("  for (i in 1:3) y[i] ~ norm(X[i, ] %*% b, 1)", "b is in a matrix product (%*%), through which gibbs is not available", "gibbs(b)")
})

test_that("conditional_smc(x, …) on model statements: the smoothing law, and particle Gibbs's posterior of a", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves, iterations, a) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_statements(moves, iterations))), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = a))))
    ilike::load_mcmc_output("csmc_output")
  }
  exact = csmc_smoother(0.7)
  o = run("conditional_smc(x, particles = 20, path = backward)", 20000, 0.7)
  x = o[o$ParameterName == "x", ]
  expect_equal(as.numeric(tapply(x$Value, x$Dimension, mean)), exact$mean, tolerance = 0.1)
  expect_equal(as.numeric(tapply(x$Value, x$Dimension, var)), exact$var, tolerance = 0.1)
  # a moved too: the exact posterior of a (a ~ U(0, 1)) from the Kalman filter's likelihood
  kalman = function(a) { m = 0; P = 1; l = 0
    for (t in 1:5) { if (t > 1) { m = a*m; P = a^2*P + 0.5 }; S = P + 1; l = l + dnorm(csmc_y[t], m, sqrt(S), log = TRUE)
                     K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P }
    l }
  g = seq(0.0005, 0.9995, by = 0.001); w = exp(sapply(g, kalman)); w = w/sum(w)
  o = run(c("metropolis(norm_rw(a, 0.3))", "conditional_smc(x, particles = 20, path = backward)"), 40000, 0.5)
  a = o$Value[o$ParameterName == "a"]
  expect_equal(mean(a), sum(g*w), tolerance = 0.03)
  expect_equal(sd(a), sqrt(sum(g^2*w) - sum(g*w)^2), tolerance = 0.05)
})

# (T1 stage a, C390) integrate u with conjugate: the mixture's weights
# (Dirichlet-categorical) and means (normal, known sd) in closed form, leaving
# a target over the allocations alone
conjugate_y = c(0.3, 1.9, -0.4, 2.2, 0.1)
conjugate_lines = c("  p ~ dirichlet([1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  for (k in 1:3) mu[k] ~ norm(0, 2)",
                    "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate")
conjugate_file = function(lines, moves, iterations = 10, algorithm = "mcmc", settings = character(0)) {
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(conjugate_y, collapse = ", "), "] }"), "model {", lines, "}",
               paste0("algorithm ", algorithm, " {"), paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"),
               settings, "}"), f)
  f
}
# the collapsed density by hand: the Dirichlet-multinomial probability of the
# allocations, and each component's data jointly normal, N(0, 0.5^2 I + 2^2 11')
conjugate_density = function(z) {
  n = tabulate(z, 3)
  l = lgamma(3) - lgamma(3 + 5) + sum(lgamma(1 + n))
  for (k in which(n > 0)) {
    yy = conjugate_y[z == k]; S = 0.25*diag(length(yy)) + 4
    l = l - 0.5*length(yy)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(yy*solve(S, yy))
  }
  l
}

test_that("integrate u with conjugate: the collapsed density, a short gibbs run, the refusals", {
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  f = conjugate_file(conjugate_lines, "for (i in 1:5) move g = gibbs(z[i])", iterations = 200)
  r = suppressMessages(ilike::compile(f))
  # the prior, p's factor (the Dirichlet-multinomial term) and mu's (y has none of its own), the
  # last two grouped plates (C391)
  expect_equal(length(r$factor), 3)
  expect_true(all(c("item", "group") %in% names(r$factor[[2]]$plate)) && all(c("item", "group") %in% names(r$factor[[3]]$plate)))
  for (z in list(c(1, 2, 1, 2, 1), c(1, 1, 1, 1, 1), c(3, 2, 1, 2, 3)))
    expect_equal(ilike::evaluate_log(r, parameters = list(z = matrix(z, 5, 1))), conjugate_density(z), tolerance = 1e-10)
  unlink("conjugate_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = 1, initial_values = list(list(z = matrix(1, 5, 1)))))
  o = ilike::load_mcmc_output("conjugate_output")
  expect_identical(unique(o$ParameterName), "z") # p and mu are not parameters
  # concentrations that are parameters (the prior keeps its gradient: the closed form is a factor of its own)
  f = conjugate_file(c("  for (k in 1:3) al[k] ~ gamma(2, 1)", "  p ~ dirichlet(al)", "  for (i in 1:5) z[i] ~ categorical(p)",
                       "  integrate p with conjugate"), c("move m = metropolis(norm_rw(al, 0.3))", "  for (i in 1:5) move g = gibbs(z[i])"))
  r = suppressMessages(ilike::compile(f))
  z = c(1, 3, 3, 2, 3); al = c(0.7, 1.2, 2.5); n = tabulate(z, 3)
  expect_equal(ilike::evaluate_log(r, parameters = list(al = matrix(al, 3, 1), z = matrix(z, 5, 1))),
               sum(dgamma(al, 2, 1, log = TRUE)) + lgamma(sum(al)) - lgamma(sum(al) + 5) + sum(lgamma(al + n) - lgamma(al)), tolerance = 1e-10)
  expect_true("evaluate_gradient_log_prior" %in% names(r$factor[[1]]))
  refused = function(lines, message, moves = "move g = gibbs(z[1])")
    expect_error(ilike::compile(conjugate_file(lines, moves)), message, fixed = TRUE)
  refused(conjugate_lines, "move g changes p, which is integrated out in closed form", "move g = gibbs(p)")
  refused(c(conjugate_lines, "  w ~ norm(p[1], 1)"), "every term reading p is an allocation z[i] ~ categorical(p)")
  refused(c(conjugate_lines[1:3], "  for (i in 1:5) y[i] ~ norm(mu[z[i]], mu[1])", "  integrate mu with conjugate"),
          "every term reading mu is a datum y[i] ~ norm(mu[c], sd)")
  refused(c(conjugate_lines[1:3], "  for (i in 1:5) y[i] ~ norm(mu[z[i]] + 1, 0.5)", "  integrate mu with conjugate"),
          "every term reading mu is a datum y[i] ~ norm(mu[c], sd)")
  refused(c("  q ~ gamma(1, 1)", "  for (i in 1:5) y[i] ~ norm(q, 1)", "  integrate q with conjugate"),
          "an argument other than the standard deviation reads q", "move g = metropolis(norm_rw(r, 1))")
  refused(c("  q ~ lnorm(0, 1)", "  for (i in 1:5) y[i] ~ norm(q, 1)", "  integrate q with conjugate"),
          "q ~ lnorm(…) has no closed form here", "move g = metropolis(norm_rw(r, 1))")
  refused(c(conjugate_lines, "  integrate mu with conjugate"), "mu is integrated out twice.")
  refused(c(conjugate_lines[1:3], "  integrate p with conjugate(points = 4)"), "integrate p with conjugate takes no settings.")
})

test_that("integrate u with conjugate: gibbs on the allocations, and SMC's evidence, against enumeration", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  all = as.matrix(expand.grid(rep(list(1:3), 5))); h = apply(all, 1, conjugate_density)
  w = exp(h - max(h)); w = w/sum(w)
  r = suppressMessages(ilike::compile(conjugate_file(conjugate_lines, "for (i in 1:5) move g = gibbs(z[i])", iterations = 20000)))
  unlink("conjugate_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = 1, initial_values = list(list(z = matrix(1, 5, 1)))))
  o = ilike::load_mcmc_output("conjugate_output")
  Z = matrix(o$Value[o$ParameterName == "z"], ncol = 5, byrow = TRUE)
  # the probability that two points share a component
  for (pair in list(c(1, 3), c(2, 4), c(1, 2), c(3, 5)))
    expect_equal(mean(Z[, pair[1]] == Z[, pair[2]]), sum(w*(all[, pair[1]] == all[, pair[2]])), tolerance = 0.03, label = paste(pair, collapse = ","))
  f = conjugate_file(conjugate_lines, "for (i in 1:5) move g = gibbs(z[i])", iterations = 3, algorithm = "smc",
                     settings = "  sequence = annealing(power, [0, 0.1, 0.4, 1])")
  unlink("conjugate_output", recursive = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "conjugate_output", number_of_particles = 2000, seed = 1))
  expect_lt(abs(z - (max(h) + log(sum(exp(h - max(h)))))), 0.1)
})

test_that("integrate u with conjugate: the grouped plates' chain is the same with plates off, and passes check_factor_index", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  # moves on the concentrations and a standard deviation (copy-based: the groups
  # carried over) and gibbs on the allocations (in place: the items moved)
  f = conjugate_file(c("  for (k in 1:3) al[k] ~ gamma(2, 1)", "  p ~ dirichlet(al)", "  for (i in 1:5) z[i] ~ categorical(p)",
                       "  for (k in 1:3) mu[k] ~ norm(0, 2)", "  s ~ unif(0.2, 2)", "  for (i in 1:5) y[i] ~ norm(mu[z[i]], s)",
                       "  integrate p with conjugate", "  integrate mu with conjugate"),
                     c("move m = metropolis(norm_rw(al, 0.3))", "  move t = metropolis(norm_rw(s, 0.2))", "  for (i in 1:5) move g = gibbs(z[i])"),
                     iterations = 300)
  run = function(...) {
    unlink("conjugate_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "conjugate_output", seed = 3,
                                 initial_values = list(list(al = matrix(1, 3, 1), s = 1, z = matrix(1, 5, 1))), ...))
    ilike::load_mcmc_output("conjugate_output")$Value
  }
  a = run(check_factor_index = TRUE)
  options(ilike.plate_factors = FALSE)
  expect_identical(run(), a)
})

# (T1 stage b) particle Gibbs split-merge on the allocations of a collapsed
# mixture: K = 5 labels for n = 5 points, so that every partition is possible
sm_lines = c("  p ~ dirichlet([1, 1, 1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  for (k in 1:5) mu[k] ~ norm(0, 2)",
             "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate")
sm_density = function(z) {
  n = tabulate(z, 5)
  l = lgamma(5) - lgamma(5 + 5) + sum(lgamma(1 + n))
  for (k in which(n > 0)) {
    yy = conjugate_y[z == k]; S = 0.25*diag(length(yy)) + 4
    l = l - 0.5*length(yy)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(yy*solve(S, yy))
  }
  l
}
sm_run = function(moves, iterations, seed = 1) {
  unlink("conjugate_output", recursive = TRUE)
  r = suppressMessages(ilike::compile(conjugate_file(sm_lines, moves, iterations = iterations)))
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = seed, initial_values = list(list(z = matrix(1, 5, 1)))))
  o = ilike::load_mcmc_output("conjugate_output")
  matrix(o$Value[o$ParameterName == "z"], ncol = 5, byrow = TRUE)
}

test_that("split_merge: a short run, and the refusals", {
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  Z = sm_run(c("move s = conditional_smc(z, particles = 3, sequence = split_merge())", "  for (i in 1:5) move g = gibbs(z[i])"), 200)
  expect_equal(dim(Z), c(200, 5))
  expect_true(all(Z %in% 1:5))
  expect_gt(length(unique(apply(Z, 1, function(z) length(unique(z))))), 1) # (the number of clusters changes)
  refused = function(lines, message, moves = "move s = conditional_smc(z, particles = 3, sequence = split_merge())")
    expect_error(ilike::compile(conjugate_file(lines, moves)), message, fixed = TRUE)
  refused(c("  p ~ dirichlet([1, 1, 2, 1, 1])", sm_lines[-1]), "the concentrations of p differ")
  refused(c("  for (k in 1:5) al[k] ~ gamma(2, 1)", "  p ~ dirichlet(al)", sm_lines[-1]), "the concentrations of p are numbers")
  refused(c(sm_lines[1:2], "  for (k in 1:5) mu[k] ~ norm(k, 2)", sm_lines[4:6]), "the distribution of mu[k] reads k")
  refused(c(sm_lines[1:2], "  for (k in 1:4) mu[k] ~ norm(0, 2)", sm_lines[4:6]), "mu has one element per label")
  refused(c(sm_lines, "  w ~ norm(z[1], 1)"), "reads z and is not a closed form")
  refused(sm_lines, "anchor is not a setting of split_merge()", "move s = conditional_smc(z, particles = 3, sequence = split_merge(anchor = 3))")
  refused(sm_lines, "anchors = A is a whole number of at least 2", "move s = conditional_smc(z, particles = 3, sequence = split_merge(anchors = 1))")
  refused(sm_lines, "anchors = 6, but z has 5 points", "move s = conditional_smc(z, particles = 3, sequence = split_merge(anchors = 6))")
  refused(sm_lines, "anneal is true or false", "move s = conditional_smc(z, particles = 3, sequence = split_merge(anneal = 1))")
  # (T1 stage c) every point an anchor (the run is a Gibbs step over all the
  # partitions of the five points; annealing then does nothing, s̄ being the
  # anchors alone), and annealing with two anchors
  Z = sm_run("move s = conditional_smc(z, particles = 20, sequence = split_merge(anchors = 5, anneal = true))", 200)
  expect_gt(length(unique(apply(Z, 1, function(z) length(unique(z))))), 2)
  Z = sm_run("move s = conditional_smc(z, particles = 3, sequence = split_merge(anneal = true))", 200)
  expect_gt(length(unique(apply(Z, 1, function(z) length(unique(z))))), 1)
  refused(sm_lines, "kernel is not a setting of split", "move s = conditional_smc(z, particles = 3, sequence = split_merge(), kernel = g)")
  refused(sm_lines, "particles = N is a whole number of at least 2", "move s = conditional_smc(z, particles = 1, sequence = split_merge())")
})

test_that("split_merge alone and with gibbs, annealed and with three anchors, has the exact posterior over partitions (and labels)", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  all = as.matrix(expand.grid(rep(list(1:5), 5))); h = apply(all, 1, sm_density)
  w = exp(h - max(h)); w = w/sum(w)
  clusters = apply(all, 1, function(z) length(unique(z)))
  check = function(Z, label) {
    # (absolute differences: the probabilities, of pairs sharing a cluster and
    # of the number of clusters)
    for (pair in list(c(1, 3), c(2, 4), c(1, 2), c(3, 5)))
      expect_lt(abs(mean(Z[, pair[1]] == Z[, pair[2]]) - sum(w*(all[, pair[1]] == all[, pair[2]]))), 0.025,
                label = paste(label, paste(pair, collapse = ",")))
    k = apply(Z, 1, function(z) length(unique(z)))
    for (j in 1:3)
      expect_lt(abs(mean(k == j) - sum(w[clusters == j])), 0.025, label = paste(label, "clusters", j))
    # (labels drawn uniformly among the free ones: each label equally likely)
    expect_lt(abs(mean(Z[, 1] == 1) - 0.2), 0.025, label = paste(label, "label"))
  }
  check(sm_run("move s = conditional_smc(z, particles = 2, sequence = split_merge())", 20000), "N = 2")
  check(sm_run("move s = conditional_smc(z, particles = 10, sequence = split_merge(), resampling_scheme = multinomial)", 20000), "N = 10")
  check(sm_run(c("move s = conditional_smc(z, particles = 5, sequence = split_merge())", "  for (i in 1:5) move g = gibbs(z[i])"), 10000),
        "with gibbs")
  # (T1 stage c) the paper's annealed sequence, three anchors, and both
  check(sm_run("move s = conditional_smc(z, particles = 2, sequence = split_merge(anneal = true))", 20000), "anneal")
  check(sm_run("move s = conditional_smc(z, particles = 10, sequence = split_merge(anchors = 3))", 20000), "three anchors")
  check(sm_run(c("move s = conditional_smc(z, particles = 5, sequence = split_merge(anchors = 3, anneal = true))", "  for (i in 1:5) move g = gibbs(z[i])"), 10000),
        "three anchors, anneal, with gibbs")
})

# (the sampler resamples below half its particles: it had never resampled, the
# threshold being half a particle, so that the scheme made no difference) eight
# points and two labels, where most moves resample, against enumeration
test_that("split_merge resamples its particles, and has the exact posterior when it does", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  y = c(-1.4, -0.9, 0.3, 1.1, 1.6, -0.2, 0.7, -1.9)
  run = function(settings, iterations) {
    unlink("conjugate_output", recursive = TRUE)
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  p ~ dirichlet([1, 1])", "  for (i in 1:8) z[i] ~ categorical(p)", "  for (k in 1:2) mu[k] ~ norm(0, 2)",
                 "  for (i in 1:8) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm mcmc {",
                 paste0("  move s = conditional_smc(z, particles = 8, sequence = split_merge()", settings, ")"), paste0("  termination = iterations(", iterations, ")"), "}"), f)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "conjugate_output", seed = 1, initial_values = list(list(z = matrix(1, 8, 1)))))
    o = ilike::load_mcmc_output("conjugate_output")
    matrix(o$Value[o$ParameterName == "z"], ncol = 8, byrow = TRUE)
  }
  expect_false(identical(run("", 200), run(", resampling_scheme = multinomial", 200)))
  all = as.matrix(expand.grid(rep(list(1:2), 8)))
  h = apply(all, 1, function(z) {
    counts = tabulate(z, 2); l = sum(lgamma(1 + counts))
    for (k in which(counts > 0)) { v = y[z == k]; S = 0.25*diag(length(v)) + 4; l = l - 0.5*(length(v)*log(2*pi) + determinant(S)$modulus[1] + sum(v*solve(S, v))) }
    l })
  w = exp(h - max(h)); w = w/sum(w)
  for (settings in c("", ", resampling_scheme = multinomial", ", resampling_scheme = systematic", ", resampling_scheme = residual")) {
    Z = run(settings, 20000)
    for (pair in list(c(1, 3), c(2, 6), c(3, 7), c(4, 7), c(3, 6)))
      expect_lt(abs(mean(Z[, pair[1]] == Z[, pair[2]]) - sum(w*(all[, pair[1]] == all[, pair[2]]))), 0.02, label = paste(settings, paste(pair, collapse = ",")))
  }
})

# (T1 stage d) partition priors on the labels 1..n: z ~ dirichlet_process(alpha,
# n), z ~ pitman_yor(alpha, discount, n); density the EPPF times a uniform
# choice of the blocks' labels, (n - J)!/n!
dp_lines = function(prior) c(prior, "  for (k in 1:5) mu[k] ~ norm(0, 2)", "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate mu with conjugate")
dp_density = function(z, a, d) {
  n = length(z); nb = tabulate(z, n); nb = nb[nb > 0]; J = length(nb)
  l = lgamma(a + 1) - lgamma(a + n) + sum(lgamma(nb - d) - lgamma(1 - d)) - (lgamma(n + 1) - lgamma(n - J + 1))
  if (J > 1) l = l + sum(log(a + (1:(J - 1))*d))
  for (k in unique(z)) {
    yy = conjugate_y[z == k]; S = 0.25*diag(length(yy)) + 4
    l = l - 0.5*length(yy)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(yy*solve(S, yy))
  }
  l
}
dp_run = function(prior, moves, iterations, extra = list(), seed = 1) {
  unlink("conjugate_output", recursive = TRUE)
  r = suppressMessages(ilike::compile(conjugate_file(dp_lines(prior), moves, iterations = iterations)))
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = seed, initial_values = list(c(list(z = matrix(1, 5, 1)), extra))))
  ilike::load_mcmc_output("conjugate_output")
}
dp_z = function(o) matrix(o$Value[o$ParameterName == "z"], ncol = 5, byrow = TRUE)

test_that("dirichlet_process and pitman_yor: densities, the grouped plate against plates off, short runs, the refusals", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  r = suppressMessages(ilike::compile(conjugate_file(dp_lines("  z ~ dirichlet_process(1.3, 5)"), "for (i in 1:5) move g = gibbs(z[i])")))
  for (z in list(c(1, 1, 1, 1, 1), c(2, 5, 2, 1, 3)))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(z = matrix(z, 5, 1)))), dp_density(z, 1.3, 0), tolerance = 1e-10)
  r = suppressMessages(ilike::compile(conjugate_file(dp_lines("  z ~ pitman_yor(0.7, 0.4, 5)"), "for (i in 1:5) move g = gibbs(z[i])")))
  expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(z = matrix(c(4, 4, 1, 1, 4), 5, 1)))), dp_density(c(4, 4, 1, 1, 4), 0.7, 0.4),
               tolerance = 1e-10)
  # alpha a parameter moved by MH (its groups and terms read it), gibbs on z
  # (one free label for all, in place): passes check_factor_index, and the
  # chain is the same with plates off
  prior = c("  alpha ~ gamma(2, 1)", "  z ~ pitman_yor(alpha, 0.3, 5)")
  moves = c("move a = metropolis(norm_rw(alpha, 0.8))", "  for (i in 1:5) move g = gibbs(z[i])")
  a = dp_run(prior, moves, 300, list(alpha = 1))$Value
  expect_identical(suppressMessages({
    unlink("conjugate_output", recursive = TRUE)
    r = ilike::compile(conjugate_file(dp_lines(prior), moves, iterations = 300))
    ilike::MCMC(r, results_name = "conjugate_output", seed = 1, initial_values = list(list(z = matrix(1, 5, 1), alpha = 1)), check_factor_index = TRUE)
    ilike::load_mcmc_output("conjugate_output")$Value }), a)
  options(ilike.plate_factors = FALSE)
  expect_identical(dp_run(prior, moves, 300, list(alpha = 1))$Value, a)
  options(ilike.plate_factors = NULL)
  Z = dp_z(dp_run("  z ~ dirichlet_process(1.3, 5)", "move s = conditional_smc(z, particles = 3, sequence = split_merge(anchors = 3, anneal = true))", 200))
  expect_gt(length(unique(apply(Z, 1, function(z) length(unique(z))))), 1)
  refused = function(prior, message, more = character(0))
    expect_error(ilike::compile(conjugate_file(c(dp_lines(prior), more), "for (i in 1:5) move g = gibbs(z[i])")), message, fixed = TRUE)
  refused(c("  m ~ unif(1, 6)", "  z ~ dirichlet_process(1, m)"), "the number of points is a whole number known when compiling")
  refused("  z ~ pitman_yor(1, 1, 5)", "the discount is in [0, 1)")
  refused("  z ~ dirichlet_process(0, 5)", "the concentration is above minus the discount")
  refused("  z ~ dirichlet_process(1)", "dirichlet_process(alpha, n) takes the concentration and the number of points")
  refused("  z ~ dirichlet_process(1, 5)", "z has one statement, its partition prior", "  z[1] ~ categorical([0.5, 0.5])")
})

test_that("dirichlet_process and pitman_yor: gibbs (free labels) and split_merge against enumeration, alpha with a prior, SMC evidence", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  all = as.matrix(expand.grid(rep(list(1:5), 5)))
  clusters = apply(all, 1, function(z) length(unique(z)))
  check = function(Z, w, label) {
    for (pair in list(c(1, 3), c(2, 4), c(1, 2), c(3, 5)))
      expect_lt(abs(mean(Z[, pair[1]] == Z[, pair[2]]) - sum(w*(all[, pair[1]] == all[, pair[2]]))), 0.025,
                label = paste(label, paste(pair, collapse = ",")))
    k = apply(Z, 1, function(z) length(unique(z)))
    for (j in 1:4)
      expect_lt(abs(mean(k == j) - sum(w[clusters == j])), 0.025, label = paste(label, "clusters", j))
    expect_lt(abs(mean(Z[, 1] == 1) - 0.2), 0.025, label = paste(label, "label"))
  }
  exact = function(a, d) { h = apply(all, 1, dp_density, a = a, d = d); w = exp(h - max(h)); list(w = w/sum(w), log_evidence = max(h) + log(sum(exp(h - max(h))))) }
  dp = exact(1.3, 0); py = exact(0.7, 0.4)
  check(dp_z(dp_run("  z ~ dirichlet_process(1.3, 5)", "for (i in 1:5) move g = gibbs(z[i])", 20000)), dp$w, "DP gibbs")
  check(dp_z(dp_run("  z ~ pitman_yor(0.7, 0.4, 5)", "for (i in 1:5) move g = gibbs(z[i])", 20000)), py$w, "PY gibbs")
  # (split_merge alone with two particles mixes slowly here: exact in long runs, but 20,000 iterations are too few for 0.025)
  check(dp_z(dp_run("  z ~ dirichlet_process(1.3, 5)", "move s = conditional_smc(z, particles = 10, sequence = split_merge())", 20000)), dp$w, "DP split_merge")
  check(dp_z(dp_run("  z ~ pitman_yor(0.7, 0.4, 5)", "move s = conditional_smc(z, particles = 10, sequence = split_merge(anchors = 3, anneal = true))", 20000)),
        py$w, "PY split_merge")
  # alpha ~ gamma(2, 1): z's marginal and alpha's mean by quadrature over alpha
  grid = seq(0.0005, 30, length.out = 3000)
  # (2026-12-09, CI time) with d = 0, alpha enters dp_density only through
  # lgamma(a + 1) - lgamma(a + 5) + (J - 1) log(a), J the number of clusters,
  # so the density at every alpha is its value at alpha = 1, shifted (before,
  # dp_density was called 9.4 million times here: 200 s of this test's 230)
  h1 = apply(all, 1, dp_density, a = 1, d = 0)
  shift = function(a) lgamma(a + 1) - lgamma(a + 5) - (lgamma(2) - lgamma(6))
  M = outer(h1, rep(1, length(grid))) + outer(clusters - 1, log(grid)) +
    matrix(shift(grid) + dgamma(grid, 2, 1, log = TRUE), nrow(all), length(grid), byrow = TRUE)
  for (j in c(1, 1000, 3000))
    expect_equal(M[, j], apply(all, 1, dp_density, a = grid[j], d = 0) + dgamma(grid[j], 2, 1, log = TRUE), tolerance = 1e-10)
  W = exp(M - max(M)); w = rowSums(W)/sum(W)
  o = dp_run(c("  alpha ~ gamma(2, 1)", "  z ~ dirichlet_process(alpha, 5)"),
             c("move a = metropolis(norm_rw(alpha, 0.8))", "  move s = conditional_smc(z, particles = 5, sequence = split_merge(anneal = true))",
               "  for (i in 1:5) move g = gibbs(z[i])"), 20000, list(alpha = 1))
  check(dp_z(o), w, "alpha with a prior")
  expect_equal(mean(o$Value[o$ParameterName == "alpha"]), sum(sweep(W, 2, grid, "*"))/sum(W), tolerance = 0.05)
  # SMC from the prior (the Chinese restaurant draw), annealing the data
  f = conjugate_file(dp_lines("  z ~ dirichlet_process(1.3, 5)"), "for (i in 1:5) move g = gibbs(z[i])", iterations = 3, algorithm = "smc",
                     settings = "  sequence = annealing(power, [0, 0.1, 0.4, 1])")
  unlink("conjugate_output", recursive = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "conjugate_output", number_of_particles = 2000, seed = 1))
  expect_lt(abs(z - dp$log_evidence), 0.1)
})

# (T1 stage e) the other conjugate families: count, binary and positive data
family_data = list(cnt = c(3, 0, 5, 1, 2), e = c(1, 2, 0.5, 1.5, 1), m = c(5, 4, 6, 3, 5), b = c(1, 0, 1, 1, 0),
                   x = c(0.3, 1.9, -0.4, 2.2, 0.1), t = c(0.5, 1.2, 0.1, 2.0, 0.7), s = c(1, 1, 2, 0.5, 1))
family_prior = c("  p ~ dirichlet([1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  integrate p with conjugate")
family_file = function(lines, moves = "for (i in 1:5) move g = gibbs(z[i])", iterations = 10, prior = family_prior) {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  ", names(family_data), " = [", sapply(family_data, paste, collapse = ", "), "]"), "}",
               "model {", prior, lines, "}", "algorithm mcmc {", paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
family_run = function(lines, moves, iterations, init, prior = family_prior, check = FALSE) {
  unlink("conjugate_output", recursive = TRUE)
  r = suppressMessages(ilike::compile(family_file(lines, moves, iterations, prior)))
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = 1, initial_values = list(init), check_factor_index = check))
  ilike::load_mcmc_output("conjugate_output")
}
# the collapsed density by hand: the Dirichlet-multinomial probability of z,
# and each component's likelihood integrated numerically over its parameter
family_density = function(z, lik, prior, lower, upper) {
  n = tabulate(z, 3)
  l = lgamma(3) - lgamma(8) + sum(lgamma(1 + n))
  for (k in unique(z)) {
    i = which(z == k)
    g = function(th) sapply(th, function(u) lik(u, i) + log(prior(u)))
    top = optimize(g, c(max(lower, 1e-8), min(upper, 50)), maximum = TRUE)$objective
    l = l + top + log(integrate(function(th) exp(g(th) - top), lower, upper, rel.tol = 1e-12, subdivisions = 2000)$value)
  }
  l
}
family_nig = c("  for (k in 1:3) v[k] ~ invgamma(3, 2)", "  for (j in 1:3) mu[j] ~ norm(0, sqrt(v[j]/0.5))", "  for (i in 1:5) x[i] ~ norm(mu[z[i]], s[i]*sqrt(v[z[i]]))")

# (step 2a, dev/algorithms/conditional-smc.md) the closed forms' gradients in
# every continuous parameter they read (hyperparameters, a Dirichlet's
# concentration vector, a partition prior's alpha and discount, the data
# model's sd, shape, location and rate coefficient), against central finite
# differences of evaluate_log, with plates on and off. Two models cover every
# family: a finite mixture with eight closed forms, and Pitman–Yor with the
# normal–inverse-gamma pair.
gradient_data = list(x = c(0.3, 1.9, -0.4, 2.2, 0.1), cnt = c(3, 0, 5, 1, 2), e = c(1, 2, 0.5, 1.5, 1), m = c(5, 4, 6, 3, 5),
                     t = c(0.5, 1.2, 0.1, 2.0, 0.7), x2 = c(-1.1, 0.4, 0.9, -0.2, 1.6), t2 = c(1.3, 0.6, 2.4, 0.9, 1.1),
                     t3 = c(0.2, 0.8, 1.5, 0.4, 0.3), s = c(1, 1, 2, 0.5, 1))
gradient_check = function(lines, parameters, z) {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  ", names(gradient_data), " = [", sapply(gradient_data, paste, collapse = ", "), "]"), "}",
               "model {", lines, "}", "algorithm mcmc {", "  for (i in 1:5) move g = gibbs(z[i])", "  termination = iterations(1)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  P = c(list(z = z), parameters)
  for (plates in list(NULL, FALSE)) {
    options(ilike.plate_factors = plates)
    for (v in names(parameters)) {
      g = as.numeric(ilike:::evaluate_gradient_log(r, P, v))
      fd = sapply(seq_along(parameters[[v]]), function(k) {
        h = 1e-5*max(1, abs(parameters[[v]][k])); up = P; down = P
        up[[v]][k] = up[[v]][k] + h; down[[v]][k] = down[[v]][k] - h
        (suppressMessages(ilike::evaluate_log(r, parameters = up)) - suppressMessages(ilike::evaluate_log(r, parameters = down)))/(2*h)
      })
      expect_equal(g, fd, tolerance = 1e-6, label = paste(v, if (is.null(plates)) "(plates on)" else "(plates off)"))
    }
  }
  options(ilike.plate_factors = NULL)
}
test_that("the closed forms' gradients in every continuous parameter they read, against finite differences", {
  on.exit(options(ilike.plate_factors = NULL), add = TRUE)
  gradient_check(c("  for (k in 1:3) al[k] ~ gamma(2, 1)", "  p ~ dirichlet(al)", "  for (i in 1:5) z[i] ~ categorical(p)", "  integrate p with conjugate",
                   "  m0 ~ norm(0, 1)", "  tt ~ gamma(2, 1)", "  sg ~ gamma(2, 2)", "  for (k in 1:3) mu[k] ~ norm(m0, tt)",
                   "  for (i in 1:5) x[i] ~ norm(mu[z[i]], sg)", "  integrate mu with conjugate",
                   "  a ~ gamma(2, 1)", "  b ~ gamma(2, 1)", "  g ~ gamma(2, 2)", "  for (k in 1:3) lam[k] ~ gamma(a, b)",
                   "  for (i in 1:5) cnt[i] ~ pois(e[i]*g*lam[z[i]])", "  integrate lam with conjugate",
                   "  for (k in 1:3) th[k] ~ beta(a, b)", "  for (i in 1:5) m[i] ~ binom(6, th[z[i]])", "  integrate th with conjugate",
                   "  sh ~ gamma(2, 1)", "  for (k in 1:3) ra[k] ~ gamma(2, b)", "  for (i in 1:5) t[i] ~ gamma(sh, ra[z[i]])", "  integrate ra with conjugate",
                   "  for (k in 1:3) rb[k] ~ gamma(a, 1)", "  for (i in 1:5) t3[i] ~ exp(g*rb[z[i]])", "  integrate rb with conjugate",
                   "  loc ~ norm(0, 1)", "  for (k in 1:3) v[k] ~ invgamma(a, b)", "  for (i in 1:5) x2[i] ~ norm(loc, s[i]*sqrt(v[z[i]]))", "  integrate v with conjugate",
                   "  for (k in 1:3) w[k] ~ invgamma(3, b)", "  for (i in 1:5) t2[i] ~ lnorm(loc, sqrt(w[z[i]]))", "  integrate w with conjugate"),
                 list(al = c(1.2, 0.7, 2.1), m0 = 0.3, tt = 1.4, sg = 0.8, a = 1.5, b = 0.8, g = 1.1, sh = 1.7, loc = 0.4), c(1, 2, 1, 3, 2))
  gradient_check(c("  alpha ~ gamma(2, 1)", "  d ~ unif(0, 0.9)", "  z ~ pitman_yor(alpha, d, 5)",
                   "  aa ~ gamma(3, 1)", "  bb ~ gamma(2, 1)", "  m0 ~ norm(0, 1)", "  kap ~ gamma(2, 2)", "  for (k in 1:5) v[k] ~ invgamma(aa, bb)",
                   "  for (j in 1:5) mu[j] ~ norm(m0, sqrt(v[j]/kap))", "  for (i in 1:5) x[i] ~ norm(mu[z[i]], s[i]*sqrt(v[z[i]]))", "  integrate [mu, v] with conjugate"),
                 list(alpha = 1.3, d = 0.3, aa = 3.2, bb = 1.4, m0 = 0.2, kap = 0.7), c(1, 2, 1, 3, 2))
})

# (step 2a) gradient moves on what the closed forms read, in a chain with gibbs
# on the allocations (C391's model): Langevin on the concentrations and the sd.
# Fast: the chain passes check_factor_index and is the same with plates off.
# skip_on_cran: its posterior means against the random-walk chain's.
mala_lines = c("  for (k in 1:3) al[k] ~ gamma(2, 1)", "  p ~ dirichlet(al)", "  for (i in 1:5) z[i] ~ categorical(p)",
               "  for (k in 1:3) mu[k] ~ norm(0, 2)", "  s ~ unif(0.2, 2)", "  for (i in 1:5) y[i] ~ norm(mu[z[i]], s)",
               "  integrate p with conjugate", "  integrate mu with conjugate")
mala_run = function(moves, iterations, ...) {
  unlink("conjugate_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(conjugate_file(mala_lines, c(moves, "  for (i in 1:5) move g = gibbs(z[i])"), iterations = iterations))),
                               results_name = "conjugate_output", seed = 2, initial_values = list(list(al = matrix(1, 3, 1), s = 1, z = matrix(1, 5, 1))), ...))
  ilike::load_mcmc_output("conjugate_output")
}
mala_moves = c("move a = metropolis_hastings(langevin(al, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))", "  move t = metropolis_hastings(langevin(s, 1, 0.2))")
test_that("gradient moves on a closed form's hyperparameters and sd: check_factor_index, and the same chain with plates off", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  a = mala_run(mala_moves, 300, check_factor_index = TRUE)$Value
  options(ilike.plate_factors = FALSE)
  expect_identical(mala_run(mala_moves, 300)$Value, a)
})
# (C410) an item's own check (here the sd) marks it outside without an
# exception: a chain whose moves often propose a negative sd (Langevin with a
# long step, a wide random walk) keeps the plate's carried value right and is
# the same with plates off
test_that("a closed form's items outside their range (a negative sd): check_factor_index, and the same chain with plates off", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  moves = c("move t = metropolis_hastings(langevin(s, 1, 1.5))", "  move w = metropolis(norm_rw(s, 2))")
  a = mala_run(moves, 200, check_factor_index = TRUE)$Value
  expect_gt(length(unique(a)), 10)
  options(ilike.plate_factors = FALSE)
  expect_identical(mala_run(moves, 200)$Value, a)
})
test_that("gradient moves on a closed form's hyperparameters and sd give the random-walk chain's posterior", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  means = function(o) sapply(c("al", "s"), function(v) mean(o$Value[(o$ParameterName == v) & (o$Iteration > 2000)]))
  expect_equal(means(mala_run(mala_moves, 20000)), means(mala_run(c("move a = metropolis(norm_rw(al, 0.5))", "  move t = metropolis(norm_rw(s, 0.2))"), 20000)),
               tolerance = 0.05)
})

# (step 1c, examples.md; the book's section "Split–merge on two clusters") two
# clusters of 100 points in ten dimensions, every point started in one
# cluster: a lone point pays the new cluster's cost in each dimension, more
# than it gains, so single-site gibbs stays; the annealed split–merge move
# splits the cluster at once. The ten dimensions' means are integrated out
# one variable each (no closed form for a mean with two indices yet).
test_that("two clusters in ten dimensions: gibbs stays in one cluster, annealed split_merge splits it", {
  on.exit(unlink("two_clusters_output", recursive = TRUE), add = TRUE)
  set.seed(2)
  Y = round(matrix(rnorm(2000), 200, 10) + rep(c(-1.5, 1.5), each = 100)/sqrt(10), 3)
  f = tempfile(fileext = ".ilike")
  # (step 2b) the means as one variable with two indices, mu[k, d]
  writeLines(c("data {", paste0("  y = [", paste0("[", apply(Y, 1, paste, collapse = ", "), "]", collapse = ", "), "]"), "}", "model {",
               "  z ~ dirichlet_process(1, 200)", "  for (k in 1:200) for (d in 1:10) mu[k, d] ~ norm(0, 10)",
               "  for (i in 1:200) for (d in 1:10) y[i, d] ~ norm(mu[z[i], d], 1)", "  integrate mu with conjugate", "}",
               "algorithm gibbs {", "  for (i in 1:200) move g = gibbs(z[i])", "  termination = iterations(200)", "}",
               "algorithm annealed {", "  move s = conditional_smc(z, particles = 10, sequence = split_merge(anneal = true))",
               "  termination = iterations(5)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  clusters = function(algorithm) {
    unlink("two_clusters_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(r, algorithm = algorithm, results_name = "two_clusters_output", seed = 1,
                                 initial_values = list(list(z = matrix(1, 200, 1)))))
    o = ilike::load_mcmc_output("two_clusters_output")
    apply(matrix(o$Value[o$ParameterName == "z"], ncol = 200, byrow = TRUE), 1, function(z) length(unique(z)))
  }
  expect_true(all(clusters("gibbs") == 1))
  expect_true(any(clusters("annealed") == 2))
})

# (step 2b, dev/algorithms/conditional-smc.md) more closed forms: components
# with two indices u[k, d] (every scalar family, each d a block of
# statistics), Dirichlet–categorical rows theta[k, ] (categorical and
# multinomial data) and multivariate normal rows mu[k, ] with a known
# covariance; rows x[e, ] in the language.
rows_data = list(X = matrix(c(0.3, 1.9, -0.4, 2.2, 0.1, -1.1, 0.4, 0.9, -0.2, 1.6, 0.5, 1.2, 0.1, 2.0, 0.7), 5, 3),
                 C = matrix(c(3, 0, 5, 1, 2, 1, 2, 0, 4, 1, 0, 0, 2, 3, 1), 5, 3),
                 M = matrix(c(1, 0, 2, 1, 0, 2, 3, 2, 0, 1, 1, 0, 1, 1, 3), 5, 3),
                 Y = matrix(c(0.3, 1.9, -0.4, 2.2, 0.1, -1.1, 0.4, 0.9, -0.2, 1.6), 5, 2),
                 y = c(1, 3, 2, 3, 3), N = c(4, 3, 5, 2, 4), s = c(1, 1, 2, 0.5, 1))
rows_text = function(v) if (is.matrix(v)) paste0("[", paste0("[", apply(v, 1, paste, collapse = ", "), "]", collapse = ", "), "]") else paste0("[", paste(v, collapse = ", "), "]")
rows_file = function(lines, moves = "for (i in 1:5) move g = gibbs(z[i])", iterations = 10, prior = family_prior, data = rows_data) {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  ", names(data), " = ", sapply(data, rows_text)), "}",
               "model {", prior, lines, "}", "algorithm mcmc {", paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}
rows_one_index = function(d) c(
  sprintf("  for (k in 1:3) mu%d[k] ~ norm(m0, 2)", d), sprintf("  for (i in 1:5) X%d[i] ~ norm(mu%d[z[i]], sg*s[i])", d, d), sprintf("  integrate mu%d with conjugate", d),
  sprintf("  for (k in 1:3) v%d[k] ~ invgamma(aa, 1.4)", d), sprintf("  for (j in 1:3) nu%d[j] ~ norm(m0, sqrt(v%d[j]/0.7))", d, d),
  sprintf("  for (i in 1:5) X%d[i] ~ norm(nu%d[z[i]], s[i]*sqrt(v%d[z[i]]))", d, d, d), sprintf("  integrate [nu%d, v%d] with conjugate", d, d),
  sprintf("  for (k in 1:3) lam%d[k] ~ gamma(a, b)", d), sprintf("  for (i in 1:5) C%d[i] ~ pois(s[i]*lam%d[z[i]])", d, d), sprintf("  integrate lam%d with conjugate", d),
  sprintf("  for (k in 1:3) th%d[k] ~ beta(a, b)", d), sprintf("  for (i in 1:5) C%d[i] ~ binom(6, th%d[z[i]])", d, d), sprintf("  integrate th%d with conjugate", d))
rows_hyper = c("  m0 ~ norm(0, 1)", "  sg ~ gamma(2, 2)", "  aa ~ gamma(3, 1)", "  a ~ gamma(2, 1)", "  b ~ gamma(2, 1)")
rows_two_index = c(
  "  for (k in 1:3) for (d in 1:3) mu[k, d] ~ norm(m0, 2)", "  for (i in 1:5) for (d in 1:3) X[i, d] ~ norm(mu[z[i], d], sg*s[i])", "  integrate mu with conjugate",
  "  for (k in 1:3) for (d in 1:3) v[k, d] ~ invgamma(aa, 1.4)", "  for (j in 1:3) for (e in 1:3) nu[j, e] ~ norm(m0, sqrt(v[j, e]/0.7))",
  "  for (i in 1:5) for (d in 1:3) X[i, d] ~ norm(nu[z[i], d], s[i]*sqrt(v[z[i], d]))", "  integrate [nu, v] with conjugate",
  "  for (k in 1:3) for (d in 1:3) lam[k, d] ~ gamma(a, b)", "  for (i in 1:5) for (d in 1:3) C[i, d] ~ pois(s[i]*lam[z[i], d])", "  integrate lam with conjugate",
  "  for (k in 1:3) for (d in 1:3) th[k, d] ~ beta(a, b)", "  for (i in 1:5) for (d in 1:3) C[i, d] ~ binom(6, th[z[i], d])", "  integrate th with conjugate")
rows_vectors = c(
  "  for (c in 1:3) be[c] ~ gamma(2, 1)", "  for (k in 1:3) q[k, ] ~ dirichlet(be)", "  for (i in 1:5) y[i] ~ categorical(q[z[i], ])", "  integrate q with conjugate",
  "  for (k in 1:3) r[k, ] ~ dirichlet([1, 2, 1.5])", "  for (i in 1:5) M[i, ] ~ multinom(N[i], r[z[i], ])", "  integrate r with conjugate",
  "  for (d in 1:2) m[d] ~ norm(0, 1)", "  for (a1 in 1:2) for (a2 in 1:2) Sg[a1, a2] ~ norm(0, 10)",
  "  for (k in 1:3) w[k, ] ~ mvnorm(m, [[4, 1], [1, 3]])", "  for (i in 1:5) Y[i, ] ~ mvnorm(w[z[i], ], Sg)", "  integrate w with conjugate")
test_that("two-index, Dirichlet-categorical and multivariate normal closed forms: densities against hand values, plates off, gradients", {
  on.exit(options(ilike.plate_factors = NULL), add = TRUE)
  ev = function(r, P) suppressMessages(ilike::evaluate_log(r, parameters = P))
  two = suppressMessages(ilike::compile(rows_file(c(rows_hyper, rows_two_index, rows_vectors))))
  columns = c(setNames(lapply(1:3, function(d) rows_data$X[, d]), paste0("X", 1:3)), setNames(lapply(1:3, function(d) rows_data$C[, d]), paste0("C", 1:3)))
  one = suppressMessages(ilike::compile(rows_file(c(rows_hyper, unlist(lapply(1:3, rows_one_index))), data = c(rows_data, columns))))
  z = c(1, 2, 1, 3, 2)
  P = list(z = z, m0 = 0.3, sg = 0.8, aa = 3.2, a = 1.5, b = 0.8, be = c(1.2, 0.7, 2.1), m = c(0.2, -0.3), Sg = matrix(c(0.8, 0.2, 0.2, 1.3), 2))
  # the vector closed forms by hand: Dirichlet-multinomial and the normal marginal of each group's rows
  gk = function(n, b) lgamma(sum(b)) - sum(lgamma(b)) + sum(lgamma(b + n)) - lgamma(sum(b) + sum(n))
  dmvn = function(x, m, S) -0.5*length(x)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum((x - m)*solve(S, x - m))
  D = rows_data
  hand = sum(dgamma(P$be, 2, 1, log = TRUE)) + sum(dnorm(P$m, 0, 1, log = TRUE)) + sum(dnorm(P$Sg, 0, 10, log = TRUE)) +
    sum(lgamma(D$N + 1) - rowSums(lgamma(D$M + 1)))
  for (k in unique(z)) {
    i = which(z == k); n = length(i)
    hand = hand + gk(tabulate(D$y[i], 3), P$be) + gk(colSums(D$M[i, , drop = FALSE]), c(1, 2, 1.5)) +
      dmvn(as.vector(t(D$Y[i, , drop = FALSE])), rep(P$m, n), kronecker(matrix(1, n, n), matrix(c(4, 1, 1, 3), 2)) + kronecker(diag(n), P$Sg))
  }
  value = ev(two, P)
  expect_equal(value, ev(one, P[names(P) %in% c("z", "m0", "sg", "aa", "a", "b")]) + hand, tolerance = 1e-12)
  options(ilike.plate_factors = FALSE)
  expect_equal(ev(two, P), value, tolerance = 1e-12)
  # the gradients against central differences (a covariance's diagonal only:
  # an off-diagonal element moved alone leaves it not symmetric)
  for (plates in list(NULL, FALSE)) {
    options(ilike.plate_factors = plates)
    for (v in c("m0", "sg", "aa", "a", "b", "be", "m", "Sg")) {
      g = as.numeric(ilike:::evaluate_gradient_log(two, P, v))
      at = if (v == "Sg") c(1, 4) else seq_along(P[[v]])
      fd = sapply(at, function(k) {
        h = 1e-5*max(1, abs(P[[v]][k])); up = P; down = P
        up[[v]][k] = up[[v]][k] + h; down[[v]][k] = down[[v]][k] - h
        (ev(two, up) - ev(two, down))/(2*h)
      })
      expect_equal(g[at], fd, tolerance = 1e-6, label = paste(v, if (is.null(plates)) "(plates on)" else "(plates off)"))
    }
  }
})
test_that("rows x[e, ] in model statements: densities, a chain, and the refusals", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  ev = function(r, P) suppressMessages(ilike::evaluate_log(r, parameters = P))
  dmvn = function(x, m, S) -0.5*length(x)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum((x - m)*solve(S, x - m))
  ddir = function(p, a) lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1)*log(p))
  g = c(1, 2, 1, 2, 2); D = rows_data
  lines = c("  for (k in 1:2) q[k, ] ~ dirichlet([1, 2, 3])", "  for (i in 1:5) y[i] ~ categorical(q[g[i], ])",
            "  for (k in 1:2) w[k, ] ~ mvnorm([0, 0], [[4, 0], [0, 4]])", "  for (i in 1:5) Y[i, ] ~ mvnorm(w[g[i], ], [[1, 0.3], [0.3, 2]])")
  data = c(rows_data, list(g = g))
  r = suppressMessages(ilike::compile(rows_file(lines, "move m = metropolis(norm_rw(w, 0.3))", 100, prior = character(0), data = data)))
  q = rbind(c(0.2, 0.3, 0.5), c(0.6, 0.1, 0.3)); w = rbind(c(0.5, -0.2), c(1.1, 0.7)); S = matrix(c(1, 0.3, 0.3, 2), 2)
  hand = ddir(q[1, ], 1:3) + ddir(q[2, ], 1:3) + sum(log(q[cbind(g, D$y)])) + dmvn(w[1, ], c(0, 0), diag(4, 2)) + dmvn(w[2, ], c(0, 0), diag(4, 2)) +
    sum(sapply(1:5, function(i) dmvn(D$Y[i, ], w[g[i], ], S)))
  expect_equal(ev(r, list(q = q, w = w)), hand, tolerance = 1e-12)
  options(ilike.plate_factors = FALSE)
  expect_equal(ev(r, list(q = q, w = w)), hand, tolerance = 1e-12)
  options(ilike.plate_factors = NULL)
  # a chain started from the prior (rows drawn into their matrices), checked against plates off
  unlink("conjugate_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(r, results_name = "conjugate_output", seed = 1, check_factor_index = TRUE))
  o = ilike::load_mcmc_output("conjugate_output")
  qs = matrix(o$Value[(o$ParameterName == "q") & (o$Iteration == max(o$Iteration))], 2)
  expect_equal(rowSums(qs), c(1, 1), tolerance = 1e-12)
  refused = function(lines, moves, pattern, prior = character(0))
    expect_error(suppressMessages(ilike::compile(rows_file(lines, moves, 2, prior = prior, data = data))), pattern)
  refused(lines[1:2], "move m = gibbs(q)", "written by rows")
  refused("  for (k in 1:2) w[k, ] ~ norm(0, 1)", "move m = metropolis(norm_rw(w, 0.1))", "an empty index")
  refused(c("  for (k in 1:2) for (d in 1:2) w[k, d] ~ norm(0, 1)", "  for (i in 1:5) Y[i, 1] ~ norm(w[g[i], ], 1)"), "move m = metropolis(norm_rw(w, 0.1))", "an empty index")
  # closed forms: one covariance for the data; terms of the family; the same range for the second index
  refused(c("  for (k in 1:3) w[k, ] ~ mvnorm([0, 0], [[4, 0], [0, 4]])", "  for (i in 1:5) Y[i, ] ~ mvnorm(w[z[i], ], [[1, 0], [0, s[i]]])", "  integrate w with conjugate"),
          "move g = gibbs(z[1])", "one covariance", prior = family_prior)
  refused(c("  for (k in 1:3) q[k, ] ~ dirichlet([1, 1, 1])", "  for (i in 1:5) y[i] ~ pois(q[z[i], 1])", "  integrate q with conjugate"),
          "move g = gibbs(z[1])", "categorical", prior = family_prior)
  refused(c("  for (k in 1:3) for (d in 1:3) mu[k, d] ~ norm(0, 2)", "  for (i in 1:5) for (d in 1:2) X[i, d] ~ norm(mu[z[i], d], 1)", "  integrate mu with conjugate"),
          "move g = gibbs(z[1])", "same range", prior = family_prior)
})
test_that("two-index, Dirichlet-categorical and multivariate normal mixtures: gibbs and split_merge against enumeration", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  lines = c("  for (k in 1:3) q[k, ] ~ dirichlet([1, 1, 1])", "  for (i in 1:5) y[i] ~ categorical(q[z[i], ])", "  integrate q with conjugate",
            "  for (k in 1:3) w[k, ] ~ mvnorm([0, 0], [[4, 1], [1, 3]])", "  for (i in 1:5) Y[i, ] ~ mvnorm(w[z[i], ], [[0.5, 0], [0, 0.5]])", "  integrate w with conjugate",
            "  for (k in 1:3) for (d in 1:3) mu[k, d] ~ norm(0, 2)", "  for (i in 1:5) for (d in 1:3) X[i, d] ~ norm(mu[z[i], d], 1)", "  integrate mu with conjugate")
  all = as.matrix(expand.grid(rep(list(1:3), 5)))
  r = suppressMessages(ilike::compile(rows_file(lines)))
  h = apply(all, 1, function(z) suppressMessages(ilike::evaluate_log(r, parameters = list(z = matrix(z, 5, 1)))))
  w = exp(h - max(h)); w = w/sum(w)
  run = function(moves) {
    unlink("conjugate_output", recursive = TRUE)
    rr = suppressMessages(ilike::compile(rows_file(lines, moves, 20000)))
    suppressMessages(ilike::MCMC(rr, results_name = "conjugate_output", seed = 1, initial_values = list(list(z = matrix(1, 5, 1)))))
    dp_z(ilike::load_mcmc_output("conjugate_output"))
  }
  for (moves in list("for (i in 1:5) move g = gibbs(z[i])", "move s = conditional_smc(z, particles = 5, sequence = split_merge())")) {
    Z = run(moves)
    for (pair in list(c(1, 3), c(2, 4), c(1, 2), c(3, 5), c(4, 5)))
      expect_lt(abs(mean(Z[, pair[1]] == Z[, pair[2]]) - sum(w*(all[, pair[1]] == all[, pair[2]]))), 0.025, label = paste(moves, paste(pair, collapse = ",")))
  }
})

test_that("beta, gamma, invgamma and normal-inverse-gamma closed forms: densities, the list and pair forms, plates off, the refusals", {
  on.exit({ options(ilike.plate_factors = NULL); unlink("conjugate_output", recursive = TRUE) }, add = TRUE)
  D = family_data
  dinvg = function(v, a, b) exp(a*log(b) - lgamma(a) - (a + 1)*log(v) - b/v)
  same = function(lines, z, lik, prior, lower, upper) {
    r = suppressMessages(ilike::compile(family_file(lines)))
    expect_equal(suppressMessages(ilike::evaluate_log(r, parameters = list(z = matrix(z, 5, 1)))), family_density(z, lik, prior, lower, upper), tolerance = 1e-10)
  }
  same(c("  for (k in 1:3) th[k] ~ beta(2, 3)", "  for (i in 1:5) cnt[i] ~ binom(m[i], th[z[i]])", "  for (i in 1:5) b[i] ~ bern(th[z[i]])", "  integrate th with conjugate"),
       c(2, 3, 2, 1, 3), function(u, i) sum(dbinom(D$cnt[i], D$m[i], u, log = TRUE)) + sum(dbinom(D$b[i], 1, u, log = TRUE)), function(u) dbeta(u, 2, 3), 0, 1)
  same(c("  for (k in 1:3) lam[k] ~ gamma(2, 1)", "  for (i in 1:5) cnt[i] ~ pois(e[i]*lam[z[i]])", "  for (i in 1:5) t[i] ~ exp(2*lam[z[i]])",
         "  for (i in 1:5) e[i] ~ gamma(1.5, lam[z[i]]/2)", "  for (i in 1:5) x[i] ~ norm(1, 0.5/sqrt(lam[z[i]]))", "  for (i in 1:5) m[i] ~ lnorm(1, 2/sqrt(lam[z[i]]))",
         "  integrate lam with conjugate"),
       c(1, 1, 1, 1, 1), function(u, i) sum(dpois(D$cnt[i], D$e[i]*u, log = TRUE)) + sum(dexp(D$t[i], 2*u, log = TRUE)) + sum(dgamma(D$e[i], 1.5, u/2, log = TRUE)) +
         sum(dnorm(D$x[i], 1, 0.5/sqrt(u), log = TRUE)) + sum(dlnorm(D$m[i], 1, 2/sqrt(u), log = TRUE)), function(u) dgamma(u, 2, 1), 0, Inf)
  same(c("  for (k in 1:3) v[k] ~ invgamma(3, 2)", "  for (i in 1:5) cnt[i] ~ pois(e[i]/v[z[i]])", "  for (i in 1:5) t[i] ~ exp(1/v[z[i]])",
         "  for (i in 1:5) e[i] ~ gamma(2, 3/v[z[i]])", "  for (i in 1:5) x[i] ~ norm(0, sqrt(v[z[i]]))", "  for (i in 1:5) m[i] ~ lnorm(0, 2*sqrt(v[z[i]]))",
         "  integrate v with conjugate"),
       c(1, 2, 3, 3, 1), function(v, i) sum(dpois(D$cnt[i], D$e[i]/v, log = TRUE)) + sum(dexp(D$t[i], 1/v, log = TRUE)) + sum(dgamma(D$e[i], 2, 3/v, log = TRUE)) +
         sum(dnorm(D$x[i], 0, sqrt(v), log = TRUE)) + sum(dlnorm(D$m[i], 0, 2*sqrt(v), log = TRUE)), function(v) dinvg(v, 3, 2), 0, Inf)
  # normal-inverse-gamma: mu integrated given v by hand, v numerically; the
  # list form and the two statements (either order) give the same density
  nig = function(v, i) { y = D$x[i]; S = v*(diag(D$s[i]^2, length(i)) + 2*matrix(1, length(i), length(i)))
    -0.5*length(i)*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(y*solve(S, y)) }
  for (form in list("  integrate [mu, v] with conjugate", c("  integrate mu with conjugate", "  integrate v with conjugate"),
                    c("  integrate v with conjugate", "  integrate mu with conjugate")))
    same(c(family_nig, form), c(2, 3, 2, 1, 3), nig, function(v) dinvg(v, 3, 2), 0, Inf)
  # a hyperparameter moved by MH, gibbs on z: check_factor_index, and the same chain with plates off
  lines = c("  bb ~ gamma(2, 1)", sub("invgamma(3, 2)", "invgamma(3, bb)", family_nig, fixed = TRUE), "  integrate [mu, v] with conjugate")
  moves = c("move a = metropolis(norm_rw(bb, 0.5))", "for (i in 1:5) move g = gibbs(z[i])")
  a = family_run(lines, moves, 300, list(z = matrix(1, 5, 1), bb = 1), check = TRUE)$Value
  options(ilike.plate_factors = FALSE)
  expect_identical(family_run(lines, moves, 300, list(z = matrix(1, 5, 1), bb = 1))$Value, a)
  options(ilike.plate_factors = NULL)
  refused = function(lines, message) expect_error(ilike::compile(family_file(lines)), message, fixed = TRUE)
  refused(c("  for (k in 1:3) th[k] ~ beta(2, 3)", "  for (i in 1:5) cnt[i] ~ binom(m[i], th[z[i]]^2)", "  integrate th with conjugate"), "not of the form needed")
  refused(c("  for (k in 1:3) lam[k] ~ gamma(2, 1)", "  for (i in 1:5) cnt[i] ~ pois(e[i]*lam[z[i]])", "  for (i in 1:5) t[i] ~ exp(1/lam[z[i]])",
            "  integrate lam with conjugate"), "not of the form needed")
  refused(c("  for (k in 1:3) lam[k] ~ gamma(2, 1)", "  for (i in 1:5) x[i] ~ norm(lam[z[i]], 1)", "  integrate lam with conjugate"),
          "an argument other than the standard deviation reads lam")
  indep = c("  for (k in 1:3) v[k] ~ invgamma(3, 2)", "  for (k in 1:3) mu[k] ~ norm(0, 2)", "  for (i in 1:5) x[i] ~ norm(mu[z[i]], sqrt(v[z[i]]))")
  refused(c(indep, "  integrate mu with conjugate", "  integrate v with conjugate"), "independent priors have no closed form")
  refused(c(indep, "  integrate [mu, v] with conjugate"), "is not one of such a pair")
  refused(c(family_nig[1:2], "  for (i in 1:5) x[i] ~ norm(mu[z[i]], sqrt(v[i]))", "  integrate [mu, v] with conjugate"), "the same element of both")
  refused(c(family_nig, "  integrate [mu, v] with is(points = 10)"), "with conjugate (in closed form) or with laplace(") # (C582: laplace too)
})

test_that("normal-inverse-gamma and gamma-Poisson mixtures: gibbs and split_merge against enumeration", {
  skip_on_cran()
  on.exit(unlink("conjugate_output", recursive = TRUE), add = TRUE)
  check = function(Z, all, w, label) {
    for (pair in list(c(1, 3), c(2, 4), c(1, 2), c(3, 5), c(4, 5)))
      expect_lt(abs(mean(Z[, pair[1]] == Z[, pair[2]]) - sum(w*(all[, pair[1]] == all[, pair[2]]))), 0.025,
                label = paste(label, paste(pair, collapse = ",")))
    k = apply(Z, 1, function(z) length(unique(z))); ka = apply(all, 1, function(z) length(unique(z)))
    for (j in 1:3)
      expect_lt(abs(mean(k == j) - sum(w[ka == j])), 0.025, label = paste(label, "clusters", j))
  }
  weights = function(lines, all, prior) {
    r = suppressMessages(ilike::compile(family_file(lines, prior = prior)))
    h = apply(all, 1, function(z) suppressMessages(ilike::evaluate_log(r, parameters = list(z = matrix(z, 5, 1)))))
    w = exp(h - max(h)); w/sum(w)
  }
  start = list(z = matrix(1, 5, 1))
  # the normal-inverse-gamma mixture (symmetric Dirichlet, K = 3)
  nig = c(family_nig, "  integrate [mu, v] with conjugate")
  all = as.matrix(expand.grid(rep(list(1:3), 5)))
  w = weights(nig, all, family_prior)
  check(dp_z(family_run(nig, "for (i in 1:5) move g = gibbs(z[i])", 20000, start)), all, w, "NIG gibbs")
  check(dp_z(family_run(nig, "move s = conditional_smc(z, particles = 5, sequence = split_merge())", 20000, start)), all, w, "NIG split_merge")
  # a gamma-Poisson mixture under a Dirichlet process (labels 1..5)
  pois = c("  for (k in 1:5) lam[k] ~ gamma(2, 1)", "  for (i in 1:5) cnt[i] ~ pois(e[i]*lam[z[i]])", "  integrate lam with conjugate")
  dpp = "  z ~ dirichlet_process(1.3, 5)"
  all = as.matrix(expand.grid(rep(list(1:5), 5)))
  w = weights(pois, all, dpp)
  check(dp_z(family_run(pois, c("move s = conditional_smc(z, particles = 5, sequence = split_merge(anneal = true))", "for (i in 1:5) move g = gibbs(z[i])"),
                        20000, start, prior = dpp)), all, w, "DP gamma-Poisson")
})

test_that("conditional_smc along a parameter is exact whatever its first value, and with data that do not read the parameter", {
  skip_on_cran()
  # (multinomial resampling: the stratified scheme has a small bias of its own in a conditional run, see dev/bugs.md)
  # the first particles are draws from u's own distribution. They were weighted as draws from the target at the first value:
  # wrong when some data have a say there (the variance was 0.249 for 0.2 in the first case, the mean 0.71 for 0.18 in the second)
  d = tempfile()
  dir.create(d)
  old = setwd(d)
  on.exit({ setwd(old); unlink(d, recursive = TRUE) })
  run = function(name, data, lines, options)
  {
    writeLines(c(paste("data {", data, "}"), "model {", "  u ~ norm(0, 1)", lines, "}", "algorithm mcmc {", "  move g = metropolis(norm_rw(u, 0.05))",
                 paste0("  move c = conditional_smc(u, particles = ", options, ", kernel = g)"), "  termination = iterations(20000)", "}"), "m.ilike")
    ilike::MCMC(ilike::compile("m.ilike"), results_name = name, seed = 1, initial_values = list(list(u = 0.5, epsilon = 0.5)))
    o = ilike::load_mcmc_output(name)
    u = o$Value[o$ParameterName == "u"][-(1:200)]
    batches = colMeans(matrix(u[1:19800], ncol = 50))
    list(mean = mean(u), error = sd(batches) / sqrt(50), variance = var(u))
  }
  check = function(r, precision, weighted, label)
  {
    expect_lt(abs(r$mean - weighted / precision) / r$error, 4, label = label)
    expect_equal(r$variance, 1 / precision, tolerance = 0.08, label = label)
  }
  kernel = "  y ~ abc_gaussian(u, epsilon)"
  other = "  z ~ norm(u, 0.6)"
  check(run("a", "y = 0.9", kernel, "3, resampling_scheme = multinomial, sequence = parameter(epsilon, [1, 0.7, 0.5])"), 1 + 4, 4 * 0.9, "finite first value")
  both = c(1 + 4 + 1 / 0.36, 4 * 0.9 - 0.8 / 0.36)
  check(run("b", "y = 0.9; z = -0.8", c(kernel, other), "3, resampling_scheme = multinomial, sequence = parameter(epsilon, [Inf, 1, 0.5])"), both[1], both[2], "other data")
  check(run("c", "y = 0.9; z = -0.8", c(kernel, other), "6, waste_free = 2, sequence = parameter(epsilon, [2, 1, 0.5])"), both[1], both[2], "waste-free chains")
  check(run("d", "y = 0.9", c("  v ~ norm(u, 0.4)", "  y ~ abc_gaussian(v, epsilon)", "  integrate v with is(points = 3)"), "3, resampling_scheme = multinomial, sequence = parameter(epsilon, [1, 0.5])"),
        1 + 1 / 0.41, 0.9 / 0.41, "an estimated factor")
})

test_that("conditional runs resample systematically unless told, and stratified resampling on shuffled particles, exactly", {
  skip_on_cran()
  # with stratified resampling on unshuffled particles, the held one always first, this mean was 0.188 for 0.177 (5.5 standard errors)
  d = tempfile()
  dir.create(d)
  old = setwd(d)
  on.exit({ setwd(old); unlink(d, recursive = TRUE) })
  precision = 1 + 4 + 1 / 0.36
  chain = function(name, scheme)
  {
    writeLines(c("data { y = 0.9; z = -0.8 }", "model {", "  u ~ norm(0, 1)", "  y ~ abc_gaussian(u, epsilon)", "  z ~ norm(u, 0.6)", "}", "algorithm mcmc {",
                 "  move g = metropolis(norm_rw(u, 0.05))", paste0("  move c = conditional_smc(u, particles = 3, kernel = g, sequence = parameter(epsilon, [Inf, 1, 0.5])", scheme, ")"),
                 "  sweep = deterministic(c)", "  termination = iterations(150000)", "}"), "m.ilike")
    ilike::MCMC(ilike::compile("m.ilike"), results_name = name, seed = 1, initial_values = list(list(u = 0.2, epsilon = 0.5)))
    o = ilike::load_mcmc_output(name)
    o$Value[o$ParameterName == "u"][-(1:200)]
  }
  runs = list(default = chain("a", ""), systematic = chain("b", ", resampling_scheme = systematic"), stratified = chain("c", ", resampling_scheme = stratified"))
  expect_identical(runs$default, runs$systematic)
  for (name in c("default", "stratified"))
  {
    u = runs[[name]]
    batches = colMeans(matrix(u[1:149800], ncol = 100))
    expect_lt(abs(mean(u) - (4 * 0.9 - 0.8 / 0.36) / precision) / (sd(batches) / 10), 3.5, label = name)
    expect_equal(var(u), 1 / precision, tolerance = 0.03, label = name)
  }
})

test_that("a run that conditional_smc runs again has one scheme in all its runs", {
  skip_on_cran()
  d = tempfile()
  dir.create(d)
  old = setwd(d)
  on.exit({ setwd(old); unlink(d, recursive = TRUE) })
  inner = function(scheme) writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = a, covariance = 0.5)", "  factor obs = linear_gaussian(y, x, 1, 0.3)",
                                        "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "algorithm filter {", "  particles = 6", scheme, "}"), "inner.ilike")
  chain = function(name, own = character(0), move = "", second = character(0))
  {
    inner(own)
    writeLines(c("import \"inner.ilike\" as inner", "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(-1, 1)", "  factor f = pf(inner, path = x)", "}", "algorithm mcmc {",
                 "  move p = metropolis(norm_rw(a, 0.5))", paste0("  move c = conditional_smc(x", move, ")"), second, "  termination = iterations(300)", "}"), "outer.ilike")
    ilike::MCMC(ilike::compile("outer.ilike"), results_name = name, seed = 2, initial_values = list(list(a = 0.3, x = matrix(0, 5, 1))))
    o = ilike::load_mcmc_output(name)
    o$Value
  }
  # the default is systematic, in the proposed runs as in the conditional ones
  default = chain("a")
  expect_identical(default, chain("b", "  resampling_scheme = systematic"))
  # a scheme given to the move is that of the proposed runs too
  for (scheme in c("multinomial", "stratified"))
  {
    given = paste("resampling_scheme =", scheme)
    moved = chain(paste0("m_", scheme), move = paste(",", given))
    expect_identical(moved, chain(paste0("i_", scheme), own = paste0("  ", given)))
    expect_false(identical(moved, default))
  }
  expect_error(chain("z", move = ", resampling_scheme = multinomial", second = "  move e = conditional_smc(x, resampling_scheme = residual)"), "two moves run the same factor with different schemes")
})

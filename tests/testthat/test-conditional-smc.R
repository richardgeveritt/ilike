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
  writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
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
csmc_inner_xv = c("ilike 1.0", "model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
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
  writeLines(sub("ssm(i, 0, 4,", paste0("ssm(i, 0, ", T - 1, ","), inner, fixed = TRUE), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  # (E, C369) and with a gradient move on a: the complete-data density's
  # gradient by finite differences shapes the proposal only
  for (move in c("metropolis(norm_rw(a, 0.15))", "metropolis_hastings(langevin(a, 0.01, 1))"))
  {
    writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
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

# (E, C369) the gradient of the complete-data density in a parameter, by
# central differences: against the exact one,
# sum_t (x_t - a x_{t-1}) x_{t-1} / 0.5; gradients in the path, and
# unadjusted moves (which need exact gradients), refused
test_that("ssm(inner, path = x): the gradient in a parameter; gradients in the path and unadjusted moves refused", {
  f = csmc_model("metropolis(norm_rw(a, 0.15))")
  x = c(0.1, 0.4, -0.2, 0.3, 0.5)
  g = suppressMessages(ilike:::evaluate_gradient_log(f, list(a = 0.3, x = matrix(x, 5, 1)), "a", index = 2L))
  expect_equal(as.numeric(g), sum((x[-1] - 0.3*x[-5])*x[-5])/0.5, tolerance = 1e-6)
  expect_error(suppressMessages(ilike:::evaluate_gradient_log(f, list(a = 0.3, x = matrix(x, 5, 1)), "x", index = 2L)),
               "gradients in the path x are not available")
  # (C375) the inner model's transition and data model are C++ functions
  # (not templates): those blocks are differenced, so an unadjusted move is
  # refused when it runs (the inner model is compiled then)
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("unadjusted(langevin(a, 0.01, 1))", iterations = 5))),
                                            results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.3, x = matrix(x, 5, 1))))),
               "unadjusted moves need exact gradients, but the gradient of ssm(…, path = x) in a is computed in part by finite differences", fixed = TRUE)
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
csmc_exact_inner = function(transition, obs) c("ilike 1.0", "data { vector y }", "model {", "  x ~ norm(0, 1)",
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
  c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"), "model {",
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
  two = function(matrix, extra = "") c("ilike 1.0", "data { vector y }", "model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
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
csmc_two_state = function(covariance) c("ilike 1.0", "data { vector y }", "model {", "  for (k in 1:2) x[k] ~ norm(0, 1)",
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
  writeLines(c("ilike 1.0", "data { vector y }", "model {", "  x ~ norm(0, 1)", "  transition x = nonlinear_gaussian(function = a*x, covariance = 0.5)",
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
  writeLines(c("ilike 1.0", "data { vector y \n vector w }", "model {", "  x ~ norm(0, 1)", "  transition x = nonlinear_gaussian(function = a*x, covariance = 0.5)",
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
  outer = function(priors) c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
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
  writeLines(append(model, "  for (i in 1:2) for (j in 1:2) Q[i, j] <- s2^(i + j) + 0.5*i*j", after = 4), inner)
  Q = matrix(c(0.8^2 + 0.5, 0.8^3 + 1, 0.8^3 + 1, 0.8^4 + 2), 2, 2); Qi = solve(Q); G = matrix(0, 2, 2)
  for (t in 1:4) { rr = c(R1[t], R2[t]); G = G + (Qi %*% rr %*% t(rr) %*% Qi - Qi)/2 }
  expect_equal(csmc_gradient(f, at, "s2", 4L), sum(G*matrix(c(1.6, 1.92, 1.92, 2.048), 2, 2)), tolerance = 1e-10)
})

test_that("Gaussian matrices: the refusals of matrix arithmetic", {
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = file.path(dir, "inner.ilike")
  refused = function(covariance, message) {
    writeLines(csmc_two_state(covariance), inner)
    expect_error(suppressMessages(ilike::compile(inner)), message, fixed = TRUE)
  }
  refused("diag([s1, s2]) * diag([s1, s2])", "a product of two matrices is not available here")
  refused("diag([s1, s2]) + diag([s1, s2, s1])", "are matrices of different sizes (2 x 2 and 3 x 3)")
  refused("diag(2)^s1", "is available on scalars only")
  refused("diag(2) / diag([s1, s1])", "a matrix can be divided only by a scalar")
})

# (C376) an expression and the template it replaces give the same chains;
# a matrix that reads the time index (no reads cache) gives the Kalman
# filter's likelihood computed by hand
test_that("Gaussian matrices written as expressions: the template's chains, and a matrix varying with time", {
  skip_on_cran()
  dir = tempfile("expr"); dir.create(dir)
  on.exit(unlink(c(dir, "expr_output"), recursive = TRUE), add = TRUE)
  inner = function(matrix) c("ilike 1.0", "data { vector y }", "model {", "  x ~ norm(0, 1)",
    paste0("  transition x = linear_gaussian(matrix = ", matrix, ", covariance = s)"),
    "  factor obs = linear_gaussian(y, x, matrix = 1, covariance = 1)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
    "template <class T> MatrixT<T> A(const ParametersT<T> &parameters) { MatrixT<T> m(1, 1); m(0, 0) = parameters[\"a\"][0]; return m; }",
    "}", "algorithm filter { particles = 50 }")
  outer = function(filter) c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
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
    writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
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
  writeLines(c("ilike 1.0", "data { y = [1, 2] }", "model {", "  theta ~ norm(0, 3)", "  for (t in 1:2) z[t] ~ norm(theta, 1)",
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
  writeLines(c("ilike 1.0", "data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)",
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
  writeLines(c("ilike 1.0", "data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}",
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
  writeLines(c("ilike 1.0", "data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  w ~ norm(u, 1)", "  y ~ norm(w, 1)", "}",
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
  writeLines(c("ilike 1.0", "data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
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
  writeLines(c("ilike 1.0", paste0("data { ", g$data, "; x = [", paste(x, collapse = ", "), "] }"), "model {",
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
  o = run(c(g = "metropolis(norm_rw(u, 0.3))", c = "conditional_smc(u, particles = 6, bridges = 3, kernel = g, waste_free = 2)"), 40000)
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(m, sum(p*g^2) - m^2), tolerance = 0.03)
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
  writeLines(c("ilike 1.0", "data { y = 1.5 }", "model {", "  w ~ norm(0, 1)",
               "  integrate u with smc(particles = 5, move = metropolis(norm_rw(u, 1)), sequence = annealing(power, [0, 0.5, 1]), termination = iterations(1))",
               "  u ~ norm(w, 1)", "  y ~ norm(u, 1)", "}", "algorithm mcmc {", moves("w", 0.05), "}"), f)
  expect_equal(moments(f, list(w = 0.5), "w"), c(0.5, 2/3), tolerance = 0.06)
  # sbi(sl(5), …) with x ~ N(u, 1) simulated, x = 1, u ~ N(theta, 1), theta fixed at 0.5: the synthetic
  # likelihood's expectation is E[N(1; u, W/4 + 1/5)] over W ~ chi-squared(4)
  esl = function(u) integrate(function(w) dnorm(1, u, sqrt(w/4 + 0.2))*dchisq(w, 4), 0, Inf)$value
  g = seq(-5, 6, length.out = 2001); p = dnorm(g, 0.5, 1)*sapply(g, esl); p = p/sum(p)
  writeLines(c("ilike 1.0", "data { x = 1.0 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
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
  writeLines(c("ilike 1.0", if (is.null(epsilon_line)) "data { y = 0.9 }" else c("data {", "  y = 0.9", epsilon_line, "}"),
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
  inner = c("ilike 1.0", "model {", "  x ~ norm(0, 1)", "  v ~ norm(0, 1)",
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
               "resampling_scheme = multinomial, stratified (the default), systematic or residual", fixed = TRUE)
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
  writeLines(c("ilike 1.0", paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"), "model {", lines, "}",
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
          "x may be read only as x[t - 1] in x[t]'s statement and as x[t] in a measurement at t")
  refused(c(standard, "  for (t in 2:5) y[t] ~ norm(x[t], 1)"), "a measurement reading x is for (t in 1:5) y[t] ~ …")
  refused(c(standard, "  for (t in 1:5) m[t] <- x[t]", "  for (t in 1:5) y[t] ~ norm(m[t], 1)"), "the deterministic node m reads x")
  refused(c(standard, "  b ~ norm(x[2], 1)", "  for (t in 1:5) y[t] ~ norm(x[t], 1)"), "b ~ … reads x but b is not data")
  refused(c("  a ~ unif(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], 1)", "  for (t in 1:5) y[t] ~ norm(x[t], 1)"),
          "x needs both x[1] ~ … (the first state) and for (t in 2:T) x[t] ~ …")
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
  writeLines(c("ilike 1.0", paste0("data { y = [", paste(conjugate_y, collapse = ", "), "] }"), "model {", lines, "}",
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
  M = sapply(grid, function(a) apply(all, 1, dp_density, a = a, d = 0) + dgamma(a, 2, 1, log = TRUE))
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
  writeLines(c("ilike 1.0", "data {", paste0("  ", names(family_data), " = [", sapply(family_data, paste, collapse = ", "), "]"), "}",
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
  refused(c(family_nig, "  integrate [mu, v] with is(points = 10)"), "in closed form only")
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

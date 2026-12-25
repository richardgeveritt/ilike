# write_algorithm() for filters whose state has several variables, each with a transition of its own, and for simulated
# data whose noise is quasi-random: the steps in the text are made here in R, and have to give the same likelihood (KF) or
# the same distribution of estimates.

in_new_folder = function(lines, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "m.ilike")
  suppressMessages(body("m.ilike"))
}
all_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
y = c(0.5, 1, 0.2, -0.3, 0.8)
state_space = function(transitions, measurement, cpp = NULL)
  c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  x ~ norm(0, 1)", "  v ~ norm(0.4, 0.7)", transitions, measurement, "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", cpp, "algorithm f { }")
linear = c("  transition v = linear_gaussian(state = [x, v], matrix = [[0.4, 0.5]], covariance = 0.2, given = [x])", "  transition x = linear_gaussian(state = [v, x], matrix = [[0.3, 0.7]], covariance = 0.5)")
observed = "  factor o = linear_gaussian(data = y, state = [v, x], matrix = [[1, 0.5]], covariance = 0.4)"

# the log likelihood, by the text's formulas; order: which variable is first
kalman = function(M, L, D, H, R, m, P)
{
  A = solve(diag(2) - L) %*% M
  Q = solve(diag(2) - L) %*% D %*% t(solve(diag(2) - L))
  log_L = 0
  for (t in seq_along(y))
  {
    if (t > 1) { m = A %*% m; P = A %*% P %*% t(A) + Q }
    S = H %*% P %*% t(H) + R
    K = P %*% t(H) / S[1]
    log_L = log_L + dnorm(y[t], H %*% m, sqrt(S[1]), log = TRUE)
    m = m + K * (y[t] - (H %*% m)[1])
    P = P - K %*% S %*% t(K)
  }
  log_L
}

test_that("write_algorithm(): the Kalman filter for a state with several transitions", {
  in_new_folder(state_space(linear, observed), function(file)
  {
    # (x comes first: v reads its new value)
    text = ilike::write_algorithm(KF(file), format = "markdown")
    all_written(text, "`x`, `v` in the file, in this order", "\\begin{pmatrix} x_{t}^{\\left(1\\right)} \\\\ x_{t - 1}^{\\left(2\\right)} \\end{pmatrix}", "A &= \\left(\\mathbf{I} - L\\right)^{-1} M", "its columns in the places of the variables")
    made = kalman(rbind(c(0.7, 0.3), c(0, 0.5)), rbind(c(0, 0), c(0.4, 0)), diag(c(0.5, 0.2)), t(c(0.5, 1)), 0.4, c(0, 0.4), diag(c(1, 0.49)))
    expect_equal(as.numeric(ilike::KF(file)), made, tolerance = 1e-10)
  })
})

test_that("write_algorithm(): particle and ensemble Kalman filters for a state with several transitions", {
  skip_on_cran()
  runs = 400
  function_of_both = c("cpp {", "Parameters a(const Parameters &p) { return Parameters(\"x\", arma::mat(arma::sin(2.0 * p[\"x\"]) - 4.0 * p[\"v\"])); }", "}")
  nonlinear = c("  transition x = nonlinear_gaussian(function = cpp::a, covariance = 0.3, given = [v])", "  transition v = norm_rw(v, 0.5)")
  move = list(linear = function(s, new = TRUE) { x = 0.7 * s[, 1] + 0.3 * s[, 2] + sqrt(0.5) * rnorm(nrow(s)); cbind(x, 0.4 * (if (new) x else s[, 1]) + 0.5 * s[, 2] + sqrt(0.2) * rnorm(nrow(s))) },
              nonlinear = function(s, new = TRUE) { v = s[, 2] + 0.5 * rnorm(nrow(s)); cbind(sin(2 * s[, 1]) - 4 * (if (new) v else s[, 2]) + sqrt(0.3) * rnorm(nrow(s)), v) })
  particle = function(P, f, new = TRUE)
  {
    s = cbind(rnorm(P), rnorm(P, 0.4, 0.7)); W = rep(1 / P, P); log_Z = 0
    for (t in seq_along(y))
    {
      if (t > 1)
      {
        # (stratified resampling, unless the weights are equal)
        a = pmin(findInterval((1:P - 1 + runif(P)) / P, cumsum(W), left.open = TRUE) + 1, P)
        s = f(s[a, , drop = FALSE], new); W = rep(1 / P, P)
      }
      w = dnorm(y[t], s[, 2] + 0.5 * s[, 1], sqrt(0.4))
      log_Z = log_Z + log(sum(W * w)); W = W * w / sum(W * w)
    }
    log_Z
  }
  ensemble = function(N, f, new = TRUE)
  {
    s = cbind(rnorm(N), rnorm(N, 0.4, 0.7)); log_L = 0
    for (t in seq_along(y))
    {
      if (t > 1) s = f(s, new)
      h = s[, 2] + 0.5 * s[, 1]
      S = var(h) + 0.4
      log_L = log_L + dnorm(y[t], mean(h), sqrt(S), log = TRUE)
      s = s + ((y[t] - h - sqrt(0.4) * rnorm(N)) %o% as.vector(cov(s, h))) / S
    }
    log_L
  }
  set.seed(1)
  for (kind in c("linear", "nonlinear"))
    in_new_folder(state_space(get(kind), observed, if (kind == "nonlinear") function_of_both), function(file)
    {
      recipe = ilike::compile(file)
      all_written(ilike::write_algorithm(PF(file, number_of_particles = 10), format = "markdown"), "A draw from it is made in their order, each given the draws before it",
                  if (kind == "nonlinear") c("`v`, `x` in the file, in this order", "a_{2}\\left(x_{t - 1}, x_{t}^{\\left(1\\right)}\\right)"))
      all_written(ilike::write_algorithm(EnKF(file, number_of_ensemble_members = 10), format = "markdown"), "$h_{j} = H X_{j}$")
      seen = vapply(1:runs, function(seed) as.numeric(suppressWarnings(ilike::PF(recipe, number_of_particles = 30, seed = seed))), 1)
      expect_gt(ks.test(seen, replicate(4000, particle(30, move[[kind]])))$p.value, 1e-3)
      if (kind == "nonlinear")
        expect_lt(ks.test(seen, replicate(4000, particle(30, move[[kind]], FALSE)))$p.value, 1e-3)
      seen = vapply(1:runs, function(seed) as.numeric(ilike::EnKF(recipe, number_of_ensemble_members = 10, seed = seed)), 1)
      expect_gt(ks.test(seen, replicate(4000, ensemble(10, move[[kind]])))$p.value, 1e-3)
    })
})

# --- quasi-random noise in sbi(...) ---------------------------------------------------------------------

test_that("write_algorithm(): simulated data whose noise is quasi-random", {
  skip_on_cran()
  model = function(rule, extra) c("data { y = [0.5, -0.2] }", "model {", "  mu ~ unif(0.3, 0.3000001)", paste0("  factor s = sbi(", rule, ", generator = cpp::h, noise = normal(2), random_numbers = ", extra, ", data = y)"), "}", "cpp {",
                                  "template <class T>", "std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u)", "{", "  return std::vector<T>{parameters[\"mu\"][0] + u(0), parameters[\"mu\"][0] + 0.5 * u(0) + u(1)};", "}", "}", "algorithm g { }")
  # (four points of the Sobol' sequence in two dimensions, with a random digital shift: 32 binary digits, the first two of
  # which decide the quarter that a coordinate is in)
  sobol = cbind(c(0, 0.5, 0.75, 0.25), c(0, 0.5, 0.25, 0.75))
  shifted = function() vapply(1:2, function(k) { shift = runif(1); quarter = floor(4 * shift); (bitwXor(as.integer(4 * sobol[, k]), as.integer(quarter)) + (4 * shift - quarter)) / 4 }, numeric(4))
  synthetic = function(u) { z = cbind(0.3 + u[, 1], 0.3 + 0.5 * u[, 1] + u[, 2]); m = colMeans(z); C = cov(z); -log(2 * pi) - 0.5 * log(det(C)) - 0.5 * sum((c(0.5, -0.2) - m) * solve(C, c(0.5, -0.2) - m)) }
  in_new_folder(model("sl(4)", "rqmc(scramble = shift)"), function(file)
  {
    all_written(ilike::write_algorithm(IS(file, number_of_importance_points = 3000), format = "markdown"), "$2$ standard normal numbers", "one point for each simulation", "a random digital shift")
    ilike::IS(file, number_of_importance_points = 3000, seed = 1, results_name = "r")
    o = ilike::load_smc_output("r")
    seen = o$LogWeight[o$ParameterName == "mu"] + o$NormalisingConstant[1] + log(3000)
    set.seed(2)
    expect_gt(suppressWarnings(ks.test(seen, replicate(6000, synthetic(qnorm(shifted())))))$p.value, 1e-3)
    expect_lt(suppressWarnings(ks.test(seen, replicate(6000, synthetic(matrix(rnorm(8), 4)))))$p.value, 1e-3)
  })
  in_new_folder(model("sl(4)", "rqmc"), function(file)
    all_written(ilike::write_algorithm(IS(file, number_of_importance_points = 10), format = "markdown"), "nested uniform scrambling"))
})

test_that("write_algorithm(): a filter that is a likelihood, with matrices that read the outer model's parameters", {
  in_new_folder(character(0), function(file)
  {
    inner = function(transitions) writeLines(c("model {", "  x ~ norm(0, 1)", if (length(transitions) > 1) "  v ~ norm(0.4, 0.7)", transitions,
                                               "  factor o = linear_gaussian(data = y, state = x, matrix = b, covariance = 0.4)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}"), "inner.ilike")
    outer = function(filter) writeLines(c("import \"inner.ilike\" as inner", "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ norm(0, 1)", "  b ~ norm(1, 1)", paste0("  factor l = ", filter), "}",
                                          "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(5)", "}"), file)
    inner("  transition x = linear_gaussian(matrix = a, covariance = exp(b))")
    outer("kf(inner)")
    all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), "$A$: an expression in the file, which reads the parameters", "$H$: an expression in the file")
    inner(sub("0.7, 0.3|0.3, 0.7", "0.3, a", linear))
    for (filter in c("kf(inner)", "pf(inner, particles = 10)", "enkf(inner, ensemble_members = 10, shifter = stochastic)", "pf(inner, particles = 10, random_numbers = rqmc)"))
    {
      outer(filter)
      all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), "A draw from it is made in their order", "$A_{1}$: an expression in the file")
    }
    # (the likelihood by the text's matrices, at a = 0.7, b = 1)
    outer("kf(inner)")
    made = kalman(rbind(c(0.7, 0.3), c(0, 0.5)), rbind(c(0, 0), c(0.4, 0)), diag(c(0.5, 0.2)), t(c(1, 0)), 0.4, c(0, 0.4), diag(c(1, 0.49)))
    expect_equal(as.numeric(ilike::evaluate_log(file, parameters = list(a = 0.7, b = 1))), made + dnorm(0.7, log = TRUE) + dnorm(1, 1, log = TRUE), tolerance = 1e-10)
  })
})

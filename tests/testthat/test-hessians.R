# Second derivatives (dev/engine.md 3.10b): stage D1 (C501), the engine's
# Hessian path with second_gradient written by the user.

# y ~ N(m, exp(t)^2) with m, t ~ N(0, 2^2): as one vector theta = (m, t), or
# as two scalars m and t (blocks across variables)
hessian_model = function(split = FALSE, second = TRUE)
{
  prior_second = if (is.character(second)) second else "cpp::prior_second"
  lik_second = if (is.character(second)) second else "cpp::lik_second"
  second = !isFALSE(second)
  read = if (split) c("parameters[\"m\"][0]", "parameters[\"t\"][0]") else c("parameters[\"theta\"][0]", "parameters[\"theta\"][1]")
  c("data { y = [1.2, 0.4, 2.1] }", "model {",
    paste0("  prior p = density(log = cpp::log_prior, simulate = cpp::sim_prior, gradient = cpp::prior_gradient",
           if (second) paste0(", second_gradient = ", prior_second) else "", ")"),
    paste0("  factor lik = density(log = cpp::log_lik, gradient = cpp::lik_gradient",
           if (second) paste0(", second_gradient = ", lik_second) else "", ")"), "}",
    "cpp {",
    paste0("double log_prior(const Parameters &parameters) { return dnorm(", read[1], ", 0, 2) + dnorm(", read[2], ", 0, 2); }"),
    if (split) "Parameters sim_prior(RandomNumberGenerator &rng) { Parameters p; p[\"m\"] = rnorm(rng, 0, 2); p[\"t\"] = rnorm(rng, 0, 2); return p; }"
    else "Parameters sim_prior(RandomNumberGenerator &rng) { arma::colvec t(2); t(0) = rnorm(rng, 0, 2); t(1) = rnorm(rng, 0, 2); return Parameters(\"theta\", t); }",
    "double log_lik(const Parameters &parameters, const Data &data)",
    paste0("{ double out = 0; arma::colvec y = data[\"y\"]; double m = ", read[1], ", s = exp(", read[2], ");"),
    "  for (size_t i = 0; i < y.n_elem; ++i) out += dnorm(y(i), m, s); return out; }",
    # the gradient and second derivatives of the stack (m, t), then the block asked for
    "arma::mat lik_stack_gradient(double m, double t, const arma::colvec &y)",
    "{ double s = exp(t); arma::mat g(2, 1); g(0) = arma::sum(y - m) / (s * s); g(1) = arma::sum(-1.0 + arma::square(y - m) / (s * s)); return g; }",
    "arma::mat lik_stack_hessian(double m, double t, const arma::colvec &y)",
    "{ double s2 = exp(2 * t); arma::mat h(2, 2); h(0, 0) = -double(y.n_elem) / s2; h(0, 1) = h(1, 0) = -2 * arma::sum(y - m) / s2;",
    "  h(1, 1) = -2 * arma::sum(arma::square(y - m)) / s2; return h; }",
    if (split) c(
      "arma::uword position(const std::string &v) { return (v == \"m\") ? 0 : 1; }",
      "arma::mat prior_gradient(const std::string &variable, const Parameters &parameters) { return -parameters[variable] / 4.0; }",
      "arma::mat lik_gradient(const std::string &variable, const Parameters &parameters, const Data &data)",
      "{ arma::mat g = lik_stack_gradient(parameters[\"m\"][0], parameters[\"t\"][0], data[\"y\"]); return g.row(position(variable)); }",
      "arma::mat prior_second(const std::string &v1, const std::string &v2, const Parameters &parameters)",
      "{ return arma::mat(1, 1, arma::fill::value((v1 == v2) ? -0.25 : 0.0)); }",
      "arma::mat lik_second(const std::string &v1, const std::string &v2, const Parameters &parameters, const Data &data)",
      "{ arma::mat h = lik_stack_hessian(parameters[\"m\"][0], parameters[\"t\"][0], data[\"y\"]); return arma::mat(1, 1, arma::fill::value(h(position(v1), position(v2)))); }")
    else c(
      "arma::mat prior_gradient(const std::string &variable, const Parameters &parameters) { return -parameters[\"theta\"] / 4.0; }",
      "arma::mat lik_gradient(const std::string &variable, const Parameters &parameters, const Data &data)",
      "{ return lik_stack_gradient(parameters[\"theta\"][0], parameters[\"theta\"][1], data[\"y\"]); }",
      "arma::mat prior_second(const std::string &v1, const std::string &v2, const Parameters &parameters) { return -arma::eye(2, 2) / 4.0; }",
      "arma::mat lik_second(const std::string &v1, const std::string &v2, const Parameters &parameters, const Data &data)",
      "{ return lik_stack_hessian(parameters[\"theta\"][0], parameters[\"theta\"][1], data[\"y\"]); }"),
    "}", "algorithm mcmc {", if (split) "  move m1 = metropolis(norm_rw(m, 0.5))\n  move m2 = metropolis(norm_rw(t, 0.5))" else "  move m1 = metropolis(mvnorm_rw(theta, [[0.1, 0], [0, 0.1]]))",
    "  termination = iterations(10)", "}")
}

hessian_exact = function(m, t)
{
  y = c(1.2, 0.4, 2.1); s2 = exp(2 * t)
  matrix(c(-length(y) / s2 - 0.25, -2 * sum(y - m) / s2, -2 * sum(y - m) / s2, -2 * sum((y - m)^2) / s2 - 0.25), 2, 2)
}

test_that("second_gradient written in C++ gives the Hessian, summed over the factors, and check_hessian agrees", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(hessian_model(), f)
  model = ilike::compile(f)
  p = list(theta = c(0.7, -0.3))
  expect_equal(ilike:::evaluate_hessian_log(model, p, "theta"), hessian_exact(0.7, -0.3), tolerance = 1e-12)
  # one factor (the prior, factor 1)
  expect_equal(ilike:::evaluate_hessian_log(model, p, "theta", index = 1), -diag(2) / 4, tolerance = 1e-12)
  checked = ilike::check_hessian(model, p)
  expect_equal(nrow(checked), 4)
  expect_true(all(checked$error < 1e-6))
})

test_that("Hessians across variables: the blocks are stacked in the order asked for", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(hessian_model(split = TRUE), f)
  model = ilike::compile(f)
  p = list(m = 0.7, t = -0.3)
  expect_equal(ilike:::evaluate_hessian_log(model, p, c("m", "t")), hessian_exact(0.7, -0.3), tolerance = 1e-12)
  swapped = hessian_exact(0.7, -0.3)[2:1, 2:1]
  expect_equal(ilike:::evaluate_hessian_log(model, p, c("t", "m")), swapped, tolerance = 1e-12)
  expect_true(all(ilike::check_hessian(model, p, c("m", "t"))$error < 1e-6))
})

test_that("a factor without second derivatives is refused with a clear message", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(hessian_model(second = FALSE), f)
  model = ilike::compile(f)
  expect_error(ilike:::evaluate_hessian_log(model, list(theta = c(0.7, -0.3)), "theta"), "second_gradient")
})

# stage D2 (C502): second_gradient = autodiff on log densities written as
# templates (hyper-dual numbers), and autodiff(finite_difference)

hessian_template_model = function(second = "autodiff")
  c("data { y = [1.2, 0.4, 2.1] }", "model {",
    paste0("  prior p = density(log = cpp::log_prior, simulate = cpp::sim_prior, gradient = autodiff, second_gradient = ", second, ")"),
    paste0("  factor lik = density(log = cpp::log_lik, gradient = autodiff, second_gradient = ", second, ")"), "}",
    "cpp {",
    "template <class T> T log_prior(const ParametersT<T> &parameters) { return dnorm(parameters[\"theta\"][0], 0, 2) + dnorm(parameters[\"theta\"](1), 0, 2); }",
    "Parameters sim_prior(RandomNumberGenerator &rng) { arma::colvec t(2); t(0) = rnorm(rng, 0, 2); t(1) = rnorm(rng, 0, 2); return Parameters(\"theta\", t); }",
    "template <class T> T log_lik(const ParametersT<T> &parameters, const Data &data)",
    "{ arma::colvec y = data[\"y\"]; T m = parameters[\"theta\"][0]; T s = exp(parameters[\"theta\"][1]); T out = 0;",
    "  for (size_t i = 0; i < y.n_elem; ++i) out += dnorm(y(i), m, s); return out; }",
    "}", "algorithm mcmc {", "  move m1 = metropolis(mvnorm_rw(theta, [[0.1, 0], [0, 0.1]]))", "  termination = iterations(10)", "}")

test_that("second_gradient = autodiff gives the exact Hessian of a log density written as a template", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(hessian_template_model(), f)
  expect_silent(model <- ilike::compile(f)) # (exact: no note)
  expect_equal(ilike:::evaluate_hessian_log(model, list(theta = c(0.7, -0.3)), "theta"), hessian_exact(0.7, -0.3), tolerance = 1e-12)
  writeLines(hessian_template_model("autodiff(forward)"), f)
  expect_equal(ilike:::evaluate_hessian_log(ilike::compile(f), list(theta = c(0.7, -0.3)), "theta"), hessian_exact(0.7, -0.3), tolerance = 1e-12)
  # (C1510) autodiff(reverse): forward-over-reverse, one sweep per column
  writeLines(hessian_template_model("autodiff(reverse)"), f)
  expect_silent(model <- ilike::compile(f))
  expect_equal(ilike:::evaluate_hessian_log(model, list(theta = c(0.7, -0.3)), "theta"), hessian_exact(0.7, -0.3), tolerance = 1e-12)
})

test_that("the functions and densities of the hyper-dual numbers have the right second derivatives", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model {", "  factor lik = density(log = cpp::log_lik, gradient = autodiff, second_gradient = autodiff)", "}", "cpp {",
               "template <class T> T log_lik(const ParametersT<T> &parameters)", "{",
               "  T a = parameters[\"a\"][0], b = parameters[\"b\"][0], c = parameters[\"b\"][1];",
               "  T out = pow(a, 2.5) + pow(2.0, b) + pow(a, b) + sqrt(a) * log1p(b) + expm1(c) - sin(a) * cos(b) + tan(c / 4)",
               "        + tanh(a - b) + atan(c) + abs(b - a) + lgamma(a + b) + 1.0 / (a + c) - a / 3.0 + sinh(c) * cosh(b / 2);",
               "  out += dnorm(1.1, a, b) + dlnorm(a, c, b) + dexp(a, b) + dgamma(a, b, c) + dpois(3, a) + dunif(c, -a, b) + dnorm(c - 1);",
               "  out *= 1.5; out -= a; out /= b;",
               "  return (a < b) ? out : out - 1.0;", "}", "}"), f)
  model = ilike::compile(f)
  # across the variables a (one element) and b (two): the 3 x 3 Hessian against differences of the exact gradient
  checked = ilike::check_hessian(model, list(a = 1.3, b = c(0.8, 0.4)), c("a", "b"))
  expect_equal(nrow(checked), 9)
  expect_true(all(checked$error < 1e-6))
  h = ilike:::evaluate_hessian_log(model, list(a = 1.3, b = c(0.8, 0.4)), c("a", "b"))
  expect_equal(h, t(h), tolerance = 1e-12)
  # (C1510) the same functions on forward-over-reverse numbers: the same Hessian, a with itself, b with
  # itself and across (an element of b both a leaf of the tape and carrying the derivative)
  lines = readLines(f)
  lines[2] = "  factor lik = density(log = cpp::log_lik, gradient = autodiff(reverse), second_gradient = autodiff(reverse))"
  writeLines(lines, f)
  expect_equal(ilike:::evaluate_hessian_log(ilike::compile(f), list(a = 1.3, b = c(0.8, 0.4)), c("a", "b")), h, tolerance = 1e-12)
})

test_that("by default, second_gradient = autodiff uses forward-over-reverse for a variable of 10 elements or more", {
  # (C1520) the generated Hessian chooses by the size of the first variable, as gradients do; the modes agree
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  model = function(second)
    c("model {", paste0("  factor lik = density(log = cpp::log_lik, gradient = autodiff, second_gradient = ", second, ")"), "}", "cpp {",
      "template <class T> T log_lik(const ParametersT<T> &parameters)",
      "{ const auto &a = parameters[\"a\"]; const auto &b = parameters[\"b\"]; T s = 0, out = 0;",
      "  for (arma::uword j = 0; j < b.n_elem; ++j) { s += exp(b[j] * 0.3 * a[j % a.n_elem]); out -= 0.5 * b[j] * b[j] * (j + 1.0); }",
      "  return out + log(s) + a[0] * a[a.n_elem - 1]; }", "}")
  p = list(a = c(0.2, -0.4, 0.7), b = seq(-1, 1, length.out = 12))
  hessians = list()
  for (second in c("autodiff", "autodiff(forward)", "autodiff(reverse)"))
  {
    writeLines(model(second), f)
    hessians[[second]] = ilike:::evaluate_hessian_log(ilike::compile(f), p, c("a", "b"))
  }
  expect_equal(hessians[["autodiff"]], hessians[["autodiff(forward)"]], tolerance = 1e-12)
  expect_equal(hessians[["autodiff"]], hessians[["autodiff(reverse)"]], tolerance = 1e-12)
  expect_equal(dim(hessians[["autodiff"]]), c(15, 15))
})

test_that("second_gradient = autodiff(finite_difference) differences a gradient written in C++", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(hessian_model(second = "autodiff(finite_difference)"), f)
  expect_message(model <- ilike::compile(f), "finite differences of its gradient")
  expect_equal(ilike:::evaluate_hessian_log(model, list(theta = c(0.7, -0.3)), "theta"), hessian_exact(0.7, -0.3), tolerance = 1e-7)
})

test_that("second_gradient = autodiff is refused where it cannot be used", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # (not a template)
  writeLines(hessian_model(second = "autodiff"), f)
  expect_error(ilike::compile(f), "needs the log density written in C++ as a template", fixed = TRUE)
})

# stage D3 (C503): second derivatives of model statements, generated (the
# gradient code run on dual numbers)

test_that("the Hessian of model statements is exact: the smoothing model's is minus its posterior precision", {
  model = ilike::compile(system.file("extdata", "lang_model_smooth.ilike", package = "ilike"))
  K = 6
  L = matrix(0, K, K)
  for (k in 1:(K - 1)) L[c(k, k + 1), c(k, k + 1)] = L[c(k, k + 1), c(k, k + 1)] + matrix(c(1, -1, -1, 1), 2)
  Q = diag(K)/100 + 2*L + diag(K)
  theta = c(0.3, -0.2, 1.1, 0.5, -0.7, 0.9)
  expect_equal(ilike:::evaluate_hessian_log(model, list(theta = theta), "theta"), -Q, tolerance = 1e-12)
})

test_that("the generated Hessians of every function and distribution, through nodes, agree with differences of the gradient", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.3, 1.4, 0.9]; z = [2, 0, 5]; b01 = [1, 0, 1]; cnt = [1, 2, 3]; w = [0.7, 2.1]; u = [0.2, 0.6] }",
               "model {",
               "  mu ~ norm(0, 2)", "  sigma ~ lnorm(0, 0.5)", "  a ~ gamma(2, 1.5)", "  r ~ exp(1)", "  p ~ beta(2, 3)",
               "  g ~ invgamma(3, 2)", "  h ~ halfnorm(1)", "  c ~ halfcauchy(1)", "  e ~ halft(3, 1)", "  k ~ chisq(4)",
               "  wb ~ weibull(2, 1.5)", "  lp ~ laplace(0, 1)", "  lg ~ logis(0, 1)", "  tt ~ t(4, 0, 1)", "  cy ~ cauchy(0, 2)",
               "  for (j in 1:3) th[j] ~ norm(mu, sigma)",
               "  for (i in 1:3) {",
               "    m[i] <- th[i] * exp(-a) + log1p(r) + sqrt(a) - abs(lp) + pow(sigma, 2) / (1 + sin(mu)) + cos(lg) * tanh(mu) +",
               "            lgamma(a + 1) + expm1(0.1 * r) + max(tt, mu) + min(mu, 1)^2 + log(g) / 3",
               "    y[i] ~ norm(m[i], sigma)",
               "    z[i] ~ pois(exp(mu + 0.1 * th[i]))",
               "    b01[i] ~ bern(inv_logit(mu + th[i]))",
               "    cnt[i] ~ binom(5, ilogit(e + 0.2 * th[i]))",
               "  }",
               "  for (j in 1:2) w[j] ~ gamma(a, r)",
               "  for (j in 1:2) u[j] ~ beta(h + 1, c + 1)",
               "  factor pot += -0.5 * logit(p)^2 + log(p) + k^3 / 30 + wb * cy / 10",
               "}"), f)
  model = ilike::compile(f)
  P = list(mu = 0.3, sigma = 0.8, a = 1.2, r = 0.7, p = 0.35, g = 0.9, h = 0.6, c = 1.3, e = 0.8, k = 2.5, wb = 1.1,
           lp = -0.4, lg = 0.5, tt = 0.2, cy = -0.6, th = c(0.1, -0.4, 0.6))
  checked = ilike::check_hessian(model, P)
  expect_equal(nrow(checked), 18^2)
  expect_lt(max(checked$error), 1e-6)
  h = ilike:::evaluate_hessian_log(model, P, names(P))
  expect_equal(h, t(h), tolerance = 1e-10)
})

test_that("mvnorm statements have their exact Hessian in the target and the mean (C506)", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  A = matrix(c(1, 0.5, 0.5, 2), 2)
  B = matrix(c(1, 0.2, 0.2, 1), 2)
  writeLines(c("data { obs = [0.4, -0.3] }", "model {", "  v ~ mvnorm([0, 0], [[1, 0.5], [0.5, 2]])",
               "  obs ~ mvnorm(v, [[1, 0.2], [0.2, 1]])", "}"), f)
  model = ilike::compile(f)
  expect_equal(ilike:::evaluate_hessian_log(model, list(v = c(0.1, 0.2)), "v"), -solve(A) - solve(B), tolerance = 1e-12)
  # rows x[i, ] as targets and as means, and a whole mean, across variables
  writeLines(c("data { y = [[0.4, -0.3], [1.0, 0.2], [0.1, 0.5]] }", "model {", "  mu ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
               "  for (i in 1:3) x[i, ] ~ mvnorm(mu, [[1, 0.5], [0.5, 2]])",
               "  for (i in 1:3) y[i, ] ~ mvnorm(x[i, ], [[1, 0.2], [0.2, 1]])", "}"), f)
  model = ilike::compile(f)
  P = list(mu = c(0.2, -0.1), x = matrix(c(0.3, 0.8, -0.2, 0.1, 0.4, -0.5), 3))
  h = ilike:::evaluate_hessian_log(model, P, c("mu", "x"))
  # (the joint precision: x's rows independent given mu; x's elements column by column)
  K = solve(A); L = solve(B); E = diag(3)
  exact = rbind(cbind(-diag(2) - 3 * K, t(kronecker(K, matrix(1, 3, 1)))),
                cbind(kronecker(K, matrix(1, 3, 1)), -kronecker(K + L, E)))
  expect_equal(h, exact, tolerance = 1e-12)
  expect_lt(max(ilike::check_hessian(model, P, c("mu", "x"))$error), 1e-6)
  # (a lone mvnorm prior is the built-in Gaussian factor: -A^-1)
  writeLines(c("model {", "  v ~ mvnorm([0, 0], [[1, 0.5], [0.5, 2]])", "}"), f)
  model = ilike::compile(f)
  expect_equal(ilike:::evaluate_hessian_log(model, list(v = c(0.1, 0.2)), "v"), -solve(A), tolerance = 1e-12)
  # (a lone tnorm prior, the built-in factor: -1/sd^2 inside the limits, NaN outside)
  writeLines(c("model {", "  theta ~ tnorm(0, 2, -1, 3)", "}"), f)
  model = ilike::compile(f)
  expect_equal(ilike:::evaluate_hessian_log(model, list(theta = 0.5), "theta"), matrix(-0.25), tolerance = 1e-12)
  expect_true(is.nan(ilike:::evaluate_hessian_log(model, list(theta = 4), "theta")[1, 1]))
})

test_that("statements through vectors or matrices have no second derivatives, with a clear message", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # (a covariance that reads a parameter)
  writeLines(c("data { obs = [0.4, -0.3] }", "model {", "  v ~ mvnorm([0, 0], [[1, 0.5], [0.5, 2]])", "  s ~ gamma(2, 1)",
               "  obs ~ mvnorm(v, [[s, 0], [0, s]])", "}"), f)
  model = ilike::compile(f)
  expect_error(ilike:::evaluate_hessian_log(model, list(v = c(0.1, 0.2), s = 1.5), "v"), "Second derivatives are not available")
  # (verify504: a matrix distribution's gradient made dual code that did not compile)
  writeLines(c("model {", "  S ~ wishart(4, [[1, 0], [0, 1]])", "}"), f)
  model = ilike::compile(f)
  expect_error(ilike:::evaluate_hessian_log(model, list(S = diag(2)), "S"), "Second derivatives are not available")
})

test_that("a sum whose bounds and indices are read from data (neighbour sums) has its exact Hessian", {
  # (verify504: the bounds' std::lround of a dual number did not compile)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { nn = [2, 1, 1]; nb = [[2, 3], [1, 1], [1, 1]] }", "model {", "  for (j in 1:3) x[j] ~ norm(0, 1)",
               "  factor f += 0.1 * sum(i in 1:3, x[i] * sum(k in 1:nn[i], x[nb[i, k]]))", "}"), f)
  model = ilike::compile(f)
  # (f = 0.1 (2 x1 x2 + 2 x1 x3), with the prior's -1 on the diagonal)
  H = -diag(3)
  H[1, 2] = H[2, 1] = H[1, 3] = H[3, 1] = 0.2
  expect_equal(ilike:::evaluate_hessian_log(model, list(x = c(0.3, -0.2, 0.5)), "x"), H, tolerance = 1e-12)
})

# (C3260) dirichlet with concentrations that are data: a loop over the elements, not
# their sum written out, which for hundreds of them never finished compiling
test_that("the second derivatives of dirichlet draws with many concentrations given as data", {
  set.seed(1)
  a = round(rgamma(300, 2, 1) + 0.1, 3); b = c(0.4, 2, 1.7)
  f = tempfile(fileext = ".ilike"); on.exit(unlink(f), add = TRUE)
  writeLines(c("data {", paste0("  a = [", paste(a, collapse = ", "), "]"), "  b = [0.4, 2, 1.7]", "}", "model {",
               "  w ~ dirichlet(a)", "  for (h in 1:2) q[h, ] ~ dirichlet(b)", "}"), f)
  recipe = ilike::compile(f)
  w = rexp(300) + 0.01; w = w/sum(w)
  q = rbind(c(0.2, 0.3, 0.5), c(0.6, 0.1, 0.3))
  p = list(w = w, q = q)
  expect_equal(ilike:::evaluate_hessian_log(recipe, p, "w"), diag(-(a - 1)/w^2), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(ilike:::evaluate_hessian_log(recipe, p, "q"), diag(-(rep(b, each = 2) - 1)/as.vector(q)^2), tolerance = 1e-12, ignore_attr = TRUE)
})

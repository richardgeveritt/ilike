# A state that follows an SDE (SD1, dev/algorithms/state-space.md):
# x ~ sde(linear = A, nonlinear = cpp::gamma, diffusion = Sigma, flow = …),
# stepped by the algorithm's scheme = euler_maruyama() | lie_trotter(…) |
# strang(). Models in inst/extdata/lang_ssm_sde.ilike and written below.

sde_file <- function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

# an Ornstein–Uhlenbeck state dx = -0.5 x dt + 0.8 dW observed at t = 0, …, 4
ou_model <- function(transition, algorithms)
{
  sde_file(c("data {", "  y = [0.5, 1.0, 0.2, -0.3, 0.8]", "}", "model {", "  x ~ norm(0, 1)", transition,
             "  factor obs = linear_gaussian(y, x, 1, 1)",
             "  time = ssm(index = i, first_index = 0, last_index = 4, time = t, initial_time = 0,",
             "             time_difference = dt, time_step = 1, predictions_per_update = 1)",
             "}", algorithms))
}

test_that("Lie–Trotter is exact for an Ornstein–Uhlenbeck state, so a twisted filter gives the exact likelihood", {

  # the exact transition: x' = e^{-h/2} x + N(0, 0.64 (1 - e^{-h})) with h = 1
  a = exp(-0.5)
  q = 0.64*(1 - exp(-1))
  exact = ilike::compile(ou_model(sprintf("  transition x = linear_gaussian(%.17g, %.17g)", a, q), "algorithm kalman { }"))
  truth = suppressMessages(ilike::KF(exact, algorithm = "kalman"))
  sde = ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)",
                                c("algorithm lie_trotter {", "  particles = 20", "  twisting = controlled(iterations = 1)", "}",
                                  "algorithm euler_maruyama {", "  particles = 20", "  scheme = euler_maruyama()",
                                  "  twisting = controlled(iterations = 1)", "}")))
  # Lie–Trotter's step (no nonlinear part) is the exact transition, a
  # Gaussian, so one fit of the policy is the optimal twist (TW5)
  for (seed in 1:2)
    expect_equal(as.numeric(suppressMessages(ilike::PF(sde, algorithm = "lie_trotter", seed = seed))), truth, tolerance = 1e-8)
  # Euler–Maruyama's is not (x' = 0.5 x + N(0, 0.64) at h = 1): exact for its own model, a different likelihood
  em = suppressMessages(ilike::PF(sde, algorithm = "euler_maruyama", seed = 1))
  expect_gt(abs(em - truth), 0.1)
})

test_that("without flow = …, Lie–Trotter integrates the nonlinear part by RK4; Strang refuses to run without the flow", {

  file = system.file("extdata", "lang_ssm_sde.ilike", package = "ilike")
  with_flow = ilike::compile(file)
  lines = readLines(file)
  lines = sub("diffusion = 0.7,", "diffusion = 0.7)", lines, fixed = TRUE)
  lines = lines[!grepl("^ *flow = cpp::cubic_flow", lines)]
  lines = c(lines, "algorithm rk4 {", "  particles = 200", "  bridges = 4", "  scheme = lie_trotter(flow_steps = 20)", "}")
  without_flow = ilike::compile(sde_file(lines))
  # the same draws: the flow of dx/dt = -x^3 by RK4 is the exact one up to RK4's error
  expect_equal(suppressMessages(ilike::PF(without_flow, algorithm = "rk4", seed = 1)),
               suppressMessages(ilike::PF(with_flow, algorithm = "lie_trotter", seed = 1)), tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(without_flow, algorithm = "strang", seed = 1)), "inverse")
  # refusals in the file
  model = function(sde) sde_file(c("model {", "  x ~ norm(0, 1)", sde,
                                   "  time = ssm(index = i, first_index = 0, last_index = 1, time = t, initial_time = 0,",
                                   "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"))
  expect_error(ilike::compile(model("  x ~ sde(linear = -1)")), "diffusion")
  expect_error(ilike::compile(model("  x ~ sde(diffusion = 1)")), "drift")
  expect_error(ilike::compile(model("  x ~ sde(linear = -1, diffusion = 1, flow = cpp::f, inverse_flow = cpp::g)")), "together")
})

test_that("the schemes agree as the step shrinks, and the splitting schemes are closer at a coarse step", {

  skip_on_cran()
  lines = readLines(system.file("extdata", "lang_ssm_sde.ilike", package = "ilike"))
  estimates = function(K)
  {
    recipe = ilike::compile(sde_file(sub("bridges = 4", paste("bridges =", K), lines, fixed = TRUE)))
    sapply(c("lie_trotter", "strang", "euler_maruyama"), function(a)
      mean(sapply(1:40, function(seed) suppressMessages(ilike::PF(recipe, algorithm = a, seed = seed)))))
  }
  fine = estimates(16)   # h = 1/16 (bridges = 16) (Monte Carlo standard error about 0.01 each)
  expect_lt(max(fine) - min(fine), 0.06)
  coarse = estimates(1)  # h = 1
  reference = mean(fine)
  expect_lt(abs(coarse[["lie_trotter"]] - reference), abs(coarse[["euler_maruyama"]] - reference))
  expect_lt(abs(coarse[["strang"]] - reference), abs(coarse[["euler_maruyama"]] - reference))
})

# (SD2) bridges = B: B filter steps per observation interval, each a
# generation (weighted, resampled, stored), the measurements only at the
# observation times; the twisting policy has a step for each
test_that("with bridges, a twisted filter is still exact on an Ornstein–Uhlenbeck state; refusals", {

  a = exp(-0.5)
  q = 0.64*(1 - exp(-1))
  exact = ilike::compile(ou_model(sprintf("  transition x = linear_gaussian(%.17g, %.17g)", a, q), "algorithm kalman { }"))
  truth = suppressMessages(ilike::KF(exact, algorithm = "kalman"))
  # four Lie–Trotter steps of h = 1/4 make the exact step of h = 1, and one
  # fit gives the optimal policy at every bridge step
  sde = ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)",
                                c("algorithm incremental {", "  particles = 20", "  bridges = 4", "  twisting = controlled(iterations = 1)", "}",
                                  "algorithm direct {", "  particles = 20", "  bridges = 4",
                                  "  twisting = controlled(iterations = 1, refine = \"direct\")", "}",
                                  "algorithm lookahead {", "  particles = 20", "  bridges = 4", "  lookahead = predictive_mean()", "}")))
  expect_equal(as.numeric(suppressMessages(ilike::PF(sde, algorithm = "incremental", seed = 1))), truth, tolerance = 1e-8)
  expect_equal(as.numeric(suppressMessages(ilike::PF(sde, algorithm = "direct", seed = 2))), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(sde, algorithm = "lookahead", seed = 1)), "bridges")
  expect_error(ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)", c("algorithm a {", "  bridges = 0", "}"))), "bridges")
})

test_that("the coarse start: with bridges, the first policy fitted on points from the filter without them; refusals", {

  a = exp(-0.5)
  q = 0.64*(1 - exp(-1))
  exact = ilike::compile(ou_model(sprintf("  transition x = linear_gaussian(%.17g, %.17g)", a, q), "algorithm kalman { }"))
  truth = suppressMessages(ilike::KF(exact, algorithm = "kalman"))
  # with no pilot runs after it, the coarse start's own fit is the policy:
  # the class holds the optimal one, so the estimate is exact
  sde = ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)",
                                c("algorithm coarse {", "  particles = 20", "  bridges = 4",
                                  "  twisting = controlled(iterations = 0, start = \"coarse\")", "}",
                                  "algorithm coarse_fits {", "  particles = 20", "  bridges = 4",
                                  "  twisting = controlled(iterations = 1, start = \"coarse\")", "}",
                                  "algorithm unbridged {", "  particles = 20",
                                  "  twisting = controlled(iterations = 1, start = \"coarse\")", "}",
                                  "algorithm other {", "  particles = 20", "  bridges = 4",
                                  "  twisting = controlled(start = \"fine\")", "}")))
  expect_equal(as.numeric(suppressMessages(ilike::PF(sde, algorithm = "coarse", seed = 1))), truth, tolerance = 1e-8)
  expect_equal(as.numeric(suppressMessages(ilike::PF(sde, algorithm = "coarse_fits", seed = 2))), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(sde, algorithm = "unbridged", seed = 1)), "filter with bridges")
  expect_error(suppressMessages(ilike::PF(sde, algorithm = "other", seed = 1)), "\"none\" or \"coarse\"")
  # FitzHugh–Nagumo with bridges: the bootstrap pilot from psi = 1 can
  # collapse (the latent variable jumps when a bridge ends far from the
  # observed one); the example's coarse start runs
  lines = readLines(system.file("extdata", "lang_ssm_sde_fhn.ilike", package = "ilike"))
  fhn = ilike::compile(sde_file(lines))
  one = suppressMessages(ilike::PF(fhn, algorithm = "bridged", seed = 1))
  expect_true(is.finite(one))
  expect_equal(as.numeric(suppressMessages(ilike::PF(fhn, algorithm = "bridged", seed = 2))), as.numeric(one), tolerance = 1e-3)
})

test_that("with bridges, the bootstrap filter is unbiased for the scheme's model", {

  skip_on_cran()
  # Euler–Maruyama with h = 1/4 on the OU state: a linear-Gaussian model of
  # its own, whose likelihood the twisted filter gives exactly
  sde = ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)",
                                c("algorithm twisted {", "  particles = 20", "  bridges = 4", "  scheme = euler_maruyama()",
                                  "  twisting = controlled(iterations = 1)", "}",
                                  "algorithm bootstrap {", "  particles = 50", "  bridges = 4", "  scheme = euler_maruyama()", "}")))
  exact = suppressMessages(ilike::PF(sde, algorithm = "twisted", seed = 1))
  ratios = exp(sapply(1:1000, function(seed) suppressMessages(ilike::PF(sde, algorithm = "bootstrap", seed = seed))) - exact)
  expect_equal(mean(ratios), 1, tolerance = 0.02) # (standard error about 0.004)
})

# (SD3) exact observations: [y, u] ~ sde(…) and y ~ sde(…), y a data name.
# The exact likelihood of the linear SDE's observations: a Kalman filter
# with no measurement noise, written here
exact_ou_log_likelihood <- function(y)
{
  A = matrix(c(-0.5, -0.2, 0.3, -0.4), 2)
  Q = diag(c(0.36, 0.64))
  M = matrix(0, 4, 4)
  M[1:2, 1:2] = -A
  M[1:2, 3:4] = Q
  M[3:4, 3:4] = t(A)
  # e^M by scaling and squaring a Taylor series (no package needed)
  squarings = max(0, ceiling(log2(max(abs(M))*4)) + 1)
  X = M/2^squarings
  E = diag(4)
  term = diag(4)
  for (k in 1:20)
  {
    term = term %*% X/k
    E = E + term
  }
  for (i in seq_len(squarings))
    E = E %*% E
  F = t(E[3:4, 3:4])          # e^{A h}, h = 1 (Van Loan: the block is e^{A' h})
  C = F %*% E[1:2, 3:4]       # C(h) = int_0^h e^{A s} Q e^{A' s} ds
  m = c(y[1], 0)
  P = diag(c(0, 1))
  ll = 0
  for (k in 2:length(y))
  {
    m = F %*% m
    P = F %*% P %*% t(F) + C
    ll = ll + dnorm(y[k], m[1], sqrt(P[1, 1]), log = TRUE)
    K = P[, 1]/P[1, 1]
    m = m + K*(y[k] - m[1])
    P = P - K %*% t(P[1, ])
  }
  ll
}

test_that("an SDE observed exactly in full gives the product of its transition densities; refusals", {

  y = c(0.4, 0.9, 0.1, -0.5, -0.2, 0.6)
  model = function(algorithms) sde_file(c("data {", "  y = [0.4, 0.9, 0.1, -0.5, -0.2, 0.6]", "}", "model {",
                                          "  y ~ sde(linear = -0.5, diffusion = 0.8)",
                                          "  time = ssm(index = i, first_index = 0, last_index = 5, time = t, initial_time = 0,",
                                          "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", algorithms))
  recipe = ilike::compile(model(c("algorithm one {", "  particles = 10", "}",
                                  "algorithm strang {", "  particles = 10", "  scheme = strang()", "}",
                                  "algorithm twisted {", "  particles = 10", "  twisting = controlled(iterations = 1)", "}")))
  # with one step per interval every particle is the data: the likelihood exactly
  truth = sum(dnorm(y[-1], exp(-0.5)*y[-6], sqrt(0.64*(1 - exp(-1))), log = TRUE))
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "one", seed = 1))), truth, tolerance = 1e-8)
  # (with no nonlinear part Strang's step is the same, exact one)
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "strang", seed = 1))), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(recipe, algorithm = "twisted", seed = 1)))
  expect_error(ilike::compile(sde_file(c("model {", "  [a, b] ~ norm(0, 1)", "}"))), "sde")
})

test_that("exact observations of part of the state: the filter is unbiased, with and without bridges", {

  skip_on_cran()
  recipe = ilike::compile(system.file("extdata", "lang_ssm_sde_exact.ilike", package = "ilike"))
  truth = exact_ou_log_likelihood(c(0.4, 0.9, 0.1, -0.5, -0.2, 0.6))
  ratios = function(algorithm) exp(sapply(1:300, function(seed) suppressMessages(ilike::PF(recipe, algorithm = algorithm, seed = seed))) - truth)
  expect_equal(mean(ratios("filter")), 1, tolerance = 0.015)  # (standard error about 0.003)
  expect_equal(mean(ratios("bridges")), 1, tolerance = 0.04)  # (standard error about 0.011)
})

# (SD3b) twisting with exact observations: on the linear model one fit gives
# the optimal policy, so the estimate is the exact likelihood
test_that("controlled SMC with exact observations is exact on a linear SDE, with and without bridges", {

  lines = readLines(system.file("extdata", "lang_ssm_sde_exact.ilike", package = "ilike"))
  at = which(lines == "cpp {")
  lines = c(lines[1:(at - 1)], "algorithm direct {", "  particles = 20", "  twisting = controlled(iterations = 1, refine = \"direct\")", "}",
            "algorithm lookahead {", "  particles = 20", "  lookahead = predictive_mean()", "}",
            lines[at:length(lines)])
  recipe = ilike::compile(sde_file(lines))
  truth = exact_ou_log_likelihood(c(0.4, 0.9, 0.1, -0.5, -0.2, 0.6))
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "controlled", seed = 1))), truth, tolerance = 1e-8)
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "direct", seed = 2))), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(recipe, algorithm = "lookahead", seed = 1)), "observes variables exactly")
})

# (FN1) Strang with exact observations: the flow given per variable, so the
# step w = flow^{-1}(x') can be inverted on the observed variables alone.
fhn_step_lines <- function(v0, v1, u0, flows = "flow = [cpp::fv, cpp::fu], inverse_flow = [cpp::iv, cpp::iu], log_jacobian = [cpp::jv, cpp::ju]",
                           algorithm = c("algorithm f { particles = 10", "  scheme = strang()", "}"))
{
  c(sprintf("data { v = [%.12f, %.12f] }", v0, v1), "model {", sprintf("  u ~ norm(%.12f, 1e-9)", u0),
    sprintf("  [v, u] ~ sde(linear = cpp::A, diffusion = cpp::Sigma, %s)", flows),
    "  time = ssm(index = i, first_index = 0, last_index = 1, time = t, initial_time = 0, time_difference = dt, time_step = 0.02, predictions_per_update = 1)",
    "}", algorithm, "cpp {",
    "arma::mat A(const Parameters &p) { arma::mat a = {{0.0, -10.0}, {1.5, -1.0}}; return a; }",
    "arma::mat Sigma(const Parameters &p) { arma::mat s = {{0.0, 0.0}, {0.0, 0.3}}; return s; }",
    "arma::colvec fv(const arma::colvec &x, double h, const Parameters &p) { double e = exp(-20.0*h); return x/arma::sqrt(e + x % x*(1.0 - e)); }",
    "arma::colvec iv(const arma::colvec &x, double h, const Parameters &p) { double e = exp(-20.0*h); return arma::sign(x) % arma::sqrt(e*x % x/(1.0 - (1.0 - e)*x % x)); }",
    "double jv(const arma::colvec &w, double h, const Parameters &p) { double e = exp(-20.0*h); return log(e) - 1.5*log(e + w(0)*w(0)*(1.0 - e)); }",
    "arma::colvec fu(const arma::colvec &x, double h, const Parameters &p) { return x + 0.8*h; }",
    "arma::colvec iu(const arma::colvec &x, double h, const Parameters &p) { return x - 0.8*h; }",
    "double ju(const arma::colvec &w, double h, const Parameters &p) { return 0.0; }",
    "arma::colvec fx(const arma::colvec &x, double h, const Parameters &p) { arma::colvec y = {fv(x.subvec(0, 0), h, p)(0), x(1) + 0.8*h}; return y; }",
    "}")
}

test_that("Strang with exact observations: one step's estimate is the density of the data, Jacobian included", {

  # FitzHugh–Nagumo (eps = 0.1, gamma = 1.5, beta = 0.8, sigma = (0, 0.3)), h = 0.02;
  # u0 fixed by a tight prior, so the estimate is log p(v1 | v0, u0) =
  # log N(w; m_v, C_vv) - log|dflow/dv|(w), w = flow_{h/2}^{-1}(v1)
  h = 0.02; v0 = -0.6; u0 = 0.1
  A = matrix(c(0, 1.5, -10, -1), 2); S = diag(c(0, 0.3))
  M = rbind(cbind(-A, S %*% t(S)), cbind(matrix(0, 2, 2), t(A)))*h
  E = diag(4); term = diag(4); for (i in 1:30) { term = term %*% M/i; E = E + term }
  eAh = t(E[3:4, 3:4]); C = eAh %*% E[1:2, 3:4]
  fv = function(x, t) { e = exp(-20*t); x/sqrt(e + x^2*(1 - e)) }
  iv = function(x, t) { e = exp(-20*t); sign(x)*sqrt(e*x^2/(1 - (1 - e)*x^2)) }
  m = eAh %*% c(fv(v0, h/2), u0 + 0.8*h/2)
  v1 = fv(m[1] + 0.7*sqrt(C[1, 1]), h/2)
  w = iv(v1, h/2); e = exp(-20*h/2)
  truth = dnorm(w, m[1], sqrt(C[1, 1]), log = TRUE) - (log(e) - 1.5*log(e + w^2*(1 - e)))
  recipe = ilike::compile(sde_file(fhn_step_lines(v0, v1, u0)))
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "f", seed = 1))), truth, tolerance = 1e-6)
  # twisted in the step's coordinates w = flow^{-1}(x'): the same density
  twisted = ilike::compile(sde_file(fhn_step_lines(v0, v1, u0, algorithm = c("algorithm f { particles = 10", "  scheme = strang()",
                                                                          "  twisting = controlled(iterations = 1)", "}"))))
  expect_equal(as.numeric(suppressMessages(ilike::PF(twisted, algorithm = "f", seed = 1))), truth, tolerance = 1e-6)
})

test_that("Strang with exact observations is unbiased (flows that are shifts make the scheme linear-Gaussian)", {
  skip_on_cran()
  # x' = G(e^{A} G(x) + xi), G(x) = x + c/2, xi ~ N(0, C(1)); y observed, u latent
  A = matrix(c(-0.5, -0.2, 0.3, -0.4), 2); Sig = diag(c(0.6, 0.8)); cc = c(0.3, -0.2)
  M = rbind(cbind(-A, Sig %*% t(Sig)), cbind(matrix(0, 2, 2), t(A)))
  E = diag(4); term = diag(4); X = M/16; for (i in 1:30) { term = term %*% X/i; E = E + term }; for (i in 1:4) E = E %*% E
  eA = t(E[3:4, 3:4]); C = eA %*% E[1:2, 3:4]; C = (C + t(C))/2
  y = c(0.4, 0.9, 0.1, -0.5, -0.2, 0.6)
  mu = 0; P = 1; truth = 0
  for (t in 2:length(y))
  {
    m = eA %*% (c(y[t - 1], mu) + cc/2) + cc/2; S = eA %*% diag(c(0, P)) %*% t(eA) + C
    truth = truth + dnorm(y[t], m[1], sqrt(S[1, 1]), log = TRUE)
    mu = m[2] + S[2, 1]/S[1, 1]*(y[t] - m[1]); P = S[2, 2] - S[2, 1]^2/S[1, 1]
  }
  recipe = ilike::compile(sde_file(c(sprintf("data { y = [%s] }", paste(y, collapse = ", ")), "model {", "  u ~ norm(0, 1)",
    "  [y, u] ~ sde(linear = cpp::A, diffusion = cpp::Sigma, flow = [cpp::fy, cpp::fu], inverse_flow = [cpp::iy, cpp::iu], log_jacobian = [cpp::j, cpp::j])",
    "  time = ssm(index = i, first_index = 0, last_index = 5, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)", "}",
    "algorithm filter { particles = 1000", "  scheme = strang()", "}", "cpp {",
    "arma::mat A(const Parameters &p) { arma::mat a = {{-0.5, 0.3}, {-0.2, -0.4}}; return a; }",
    "arma::mat Sigma(const Parameters &p) { arma::mat s = {{0.6, 0.0}, {0.0, 0.8}}; return s; }",
    "arma::colvec fy(const arma::colvec &x, double h, const Parameters &p) { return x + 0.3*h; }",
    "arma::colvec fu(const arma::colvec &x, double h, const Parameters &p) { return x - 0.2*h; }",
    "arma::colvec iy(const arma::colvec &x, double h, const Parameters &p) { return x - 0.3*h; }",
    "arma::colvec iu(const arma::colvec &x, double h, const Parameters &p) { return x + 0.2*h; }",
    "double j(const arma::colvec &x, double h, const Parameters &p) { return 0.0; }", "}")))
  z = exp(sapply(1:200, function(s) suppressMessages(ilike::PF(recipe, algorithm = "filter", seed = s))) - truth)
  expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)) + 0.002)
})

test_that("flows per variable: Strang twisted in its coordinates is exact for FitzHugh–Nagumo; per-variable flows equal the joint flow; refusals", {

  # given the observed v the model is linear-Gaussian in u (the flow of u is
  # a shift), so the twisted filter (policy in w = flow^{-1}(x')) is exact:
  # the same estimate for every seed and both refinements
  lines = readLines(system.file("extdata", "lang_ssm_sde_fhn.ilike", package = "ilike"))
  recipe = ilike::compile(sde_file(c(lines, "algorithm direct { particles = 10", "  scheme = strang()",
                                     "  twisting = controlled(iterations = 1, refine = \"direct\")", "}")))
  expect_true(is.finite(suppressMessages(ilike::PF(recipe, algorithm = "strang", seed = 1))))
  exact = suppressMessages(ilike::PF(recipe, algorithm = "controlled", seed = 1))
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "controlled", seed = 2))), as.numeric(exact), tolerance = 1e-9)
  expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "direct", seed = 3))), as.numeric(exact), tolerance = 1e-9)
  # the same Lie–Trotter step from flow = [cpp::fv, cpp::fu] and from the joint cpp::fx
  lt = c("algorithm f { particles = 50 }")
  per = ilike::compile(sde_file(fhn_step_lines(-0.6, -0.65, 0.1, flows = "flow = [cpp::fv, cpp::fu]", algorithm = lt)))
  joint = ilike::compile(sde_file(fhn_step_lines(-0.6, -0.65, 0.1, flows = "flow = cpp::fx", algorithm = lt)))
  expect_identical(suppressMessages(ilike::PF(per, algorithm = "f", seed = 3)), suppressMessages(ilike::PF(joint, algorithm = "f", seed = 3)))
  # refusals: Strang with exact observations and a joint flow; a list of the wrong length; twisting with Strang
  joint_strang = c("algorithm f { particles = 10", "  scheme = strang()", "}")
  expect_error(suppressMessages(ilike::PF(ilike::compile(sde_file(fhn_step_lines(-0.6, -0.65, 0.1,
    flows = "flow = cpp::fx, inverse_flow = cpp::fx, log_jacobian = cpp::jv", algorithm = joint_strang))), algorithm = "f", seed = 1)), "flow given per variable")
  expect_error(suppressMessages(ilike::PF(ilike::compile(sde_file(fhn_step_lines(-0.6, -0.65, 0.1,
    flows = "flow = [cpp::fv], inverse_flow = [cpp::iv], log_jacobian = [cpp::jv]"))), algorithm = "f", seed = 1)), "one per variable")
})

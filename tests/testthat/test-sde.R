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
    expect_equal(suppressMessages(ilike::PF(sde, algorithm = "lie_trotter", seed = seed)), truth, tolerance = 1e-8)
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
  expect_equal(suppressMessages(ilike::PF(sde, algorithm = "incremental", seed = 1)), truth, tolerance = 1e-8)
  expect_equal(suppressMessages(ilike::PF(sde, algorithm = "direct", seed = 2)), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(sde, algorithm = "lookahead", seed = 1)), "bridges")
  expect_error(ilike::compile(ou_model("  x ~ sde(linear = -0.5, diffusion = 0.8)", c("algorithm a {", "  bridges = 0", "}"))), "bridges")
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
  expect_equal(suppressMessages(ilike::PF(recipe, algorithm = "one", seed = 1)), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(recipe, algorithm = "strang", seed = 1)), "strang")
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
  expect_equal(suppressMessages(ilike::PF(recipe, algorithm = "controlled", seed = 1)), truth, tolerance = 1e-8)
  expect_equal(suppressMessages(ilike::PF(recipe, algorithm = "direct", seed = 2)), truth, tolerance = 1e-8)
  expect_error(suppressMessages(ilike::PF(recipe, algorithm = "lookahead", seed = 1)), "observes variables exactly")
})

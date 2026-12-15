# Twisted particle filters (TW3, dev/algorithms/state-space.md): a
# log-quadratic policy, -log psi_k(x) = A_k x^2 + b_k x + c_k, twists the
# transition (proposal f^psi proportional to f psi_k), the state's prior
# (mu^psi proportional to mu psi_0), and gives the look-ahead
# H_k = f(psi_{k+1}). Until the policy is fitted (TW4, TW5) it is given
# through an internal entry point. Model: lang_ssm_apf.ilike.

twisted_pf <- function(A, b, c, particles, seed)
{
  recipe = ilike::compile(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  prepared = ilike:::prepare_recipe(recipe, "bootstrap", list())
  model = prepared$recipe
  model$twisting = list(type = "given")
  ilike:::do_particle_filter_with_policy(model, prepared$model_parameter_list, list(), particles,
                                         A, b, c, seed)
}

# the optimal policy psi*_k = p(y_{k:T} | x_k) = g_k(x) beta_k(x), with
# log beta_k(x) = -P_k x^2/2 + h_k x + const by the backward information filter
optimal_policy <- function(y, a = 0.9, q = 0.5, r = 1)
{
  n = length(y)
  P = numeric(n)
  h = numeric(n)
  for (k in (n - 1):1)
  {
    A = 1/r + P[k + 1]
    B = y[k + 1]/r + h[k + 1]
    K = 1/q + A
    P[k] = a^2/q - a^2/(q^2*K)
    h[k] = a*B/(q*K)
  }
  list(A = lapply(1:n, function(k) matrix(0.5*(1/r + P[k]))),
       b = lapply(1:n, function(k) -(y[k]/r + h[k])),
       c = rep(0, n))
}

test_that("a twisted filter: no twist is the bootstrap filter, the optimal twist the exact likelihood", {

  y = c(0.5, 1.0, 0.2, -0.3, 0.8)
  recipe = ilike::compile(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  zero = list(A = rep(list(matrix(0)), 5), b = rep(list(0), 5), c = rep(0, 5))
  for (seed in 1:2)
    expect_equal(twisted_pf(zero$A, zero$b, zero$c, 100, seed),
                 as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = seed))), tolerance = 1e-8)
  # with psi*, every weight is the same: the estimate is exact whatever the particles
  truth = kf_log_likelihood(y)
  optimal = optimal_policy(y)
  for (seed in 1:2)
    expect_equal(twisted_pf(optimal$A, optimal$b, optimal$c, 20, seed), truth, tolerance = 1e-8)
  # the constants c_k change nothing (the estimate is invariant to scaling psi_k)
  expect_equal(twisted_pf(optimal$A, optimal$b, c(1, -2, 0.5, 3, -1), 20, 1), truth, tolerance = 1e-8)
})

# (TW4, TW5) twisting = controlled(…) | iapf(…): pilot runs fit the policy.
# On the linear-Gaussian model the fit after a bootstrap run is exact (the
# values fitted are quadratic in x), so every rule returns the exact
# likelihood once it has fitted; with no fit it is the bootstrap filter.
test_that("controlled SMC and the iterated APF: exact after one fit on a linear-Gaussian model", {

  y = c(0.5, 1.0, 0.2, -0.3, 0.8)
  truth = kf_log_likelihood(y)
  recipe = ilike::compile(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  for (algorithm in c("controlled", "controlled_direct", "controlled_ess", "iterated_apf"))
    for (seed in 1:2)
      expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = algorithm, seed = seed))), truth, tolerance = 1e-7,
                   label = paste(algorithm, seed))
  expect_equal(suppressMessages(ilike::PF(recipe, algorithm = "controlled_none", seed = 1)),
               suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = 1)), tolerance = 1e-8)
  # refusals: a transition proposal of its own, an unknown twisting
  dir = tempfile("csmc")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  lines = readLines(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  at = which(lines == "  twisting = controlled(iterations = 1)")
  f = file.path(dir, "proposal.ilike")
  writeLines(append(lines, "  transition_proposal = density(simulate = cpp::simulate_adapted, log = cpp::log_adapted)", after = at), f)
  expect_error(suppressMessages(ilike::PF(ilike::compile(f), algorithm = "controlled", seed = 1)),
               "a transition proposal of its own is not available")
  lines[at] = "  twisting = norm(x, 0, 1)"
  f = file.path(dir, "unknown.ilike")
  writeLines(lines, f)
  expect_error(ilike::compile(f), "twisting is controlled\\(…\\) or iapf\\(…\\)")
})

test_that("controlled SMC is unbiased, with less variance than the bootstrap filter at the same cost", {

  skip_on_cran()
  recipe = ilike::compile(system.file("extdata", "lang_ssm_csmc.ilike", package = "ilike"))
  # a reference: the bootstrap filter with many particles
  reference = log(mean(exp(sapply(1:20, function(s)
    suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", number_of_particles = 20000, seed = 1000 + s))))))
  runs = 200
  controlled = sapply(1:runs, function(s) suppressMessages(ilike::PF(recipe, algorithm = "controlled", seed = s)))
  # the same cost: 4 runs of 50 particles against one of 200
  bootstrap = sapply(1:runs, function(s) suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = s)))
  expect_lt(abs(mean(exp(controlled - reference)) - 1), 0.05)
  # (measured: 0.0018 against 0.040; at equal time, about 7 times less)
  expect_lt(var(controlled), var(bootstrap)/5)
})

# (C616) a fit with fewer points than the policy's coefficients is refused and
# that step is not twisted: warned about once, with the number needed. A 2-d
# linear-Gaussian model: the full policy has 2*3/2 + 2 + 1 = 6 coefficients,
# the diagonal one 2*2 + 1 = 5.
test_that("controlled SMC warns when its fits have too few particles", {
  f = tempfile("csmc_few", fileext = ".ilike")
  writeLines(c("data { y = [[0.5, -0.2], [1.0, 0.3], [0.2, 0.8], [-0.3, 0.1], [0.8, -0.5]] }",
               "model {",
               "  x ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
               "  transition x = linear_gaussian(matrix = [[0.5, 0.2], [0.1, 0.4]], covariance = [[1, 0], [0, 1]])",
               "  factor obs = linear_gaussian(y, x, matrix = [[1, 0], [0, 1]], covariance = [[1, 0], [0, 1]])",
               "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)",
               "}",
               "algorithm few { particles = 4",
               "  twisting = controlled(iterations = 1)", "}",
               "algorithm few_diagonal { particles = 4",
               "  twisting = controlled(iterations = 1, diagonal = true)", "}",
               "algorithm enough { particles = 20",
               "  twisting = controlled(iterations = 1)", "}"), f)
  recipe = ilike::compile(f)
  expect_warning(ilike::PF(recipe, algorithm = "few", seed = 1),
                 "has d\\(d \\+ 1\\)/2 \\+ d \\+ 1 = 6 coefficients.*diagonal = true")
  expect_warning(ilike::PF(recipe, algorithm = "few_diagonal", seed = 1), "2d \\+ 1 = 5 coefficients")
  expect_no_warning(ilike::PF(recipe, algorithm = "enough", seed = 1))
})

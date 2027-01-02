# Combinations of settings that had been run once by hand and agreed with an
# independent value: two integrate statements of different kinds in one model,
# EnKF (and the enkf(inner) factor) with a state that follows an SDE, bridges
# with a transition proposal, bridges with a transition that does not read the
# time step, and what integrate u with is(...) stores without keep = true.
# Every reference is computed here in R (closed forms and a Kalman filter).

# ---- helpers shared by the tests below ----

d_file <- function(lines, dir = NULL)
{
  f = if (is.null(dir)) tempfile(fileext = ".ilike") else file.path(dir, "model.ilike")
  writeLines(lines, f)
  f
}

d_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# the exact log likelihood of a scalar linear-Gaussian state-space model,
# x_0 ~ N(0, 1), x_k = A x_{k-1} + N(0, Q), y_k ~ N(x_k, 1): a Kalman filter
d_kalman <- function(y, A, Q, R = 1, m = 0, P = 1)
{
  ll = 0
  for (k in seq_along(y))
  {
    if (k > 1)
    {
      m = A*m
      P = A*A*P + Q
    }
    S = P + R
    ll = ll + dnorm(y[k], m, sqrt(S), log = TRUE)
    K = P/S
    m = m + K*(y[k] - m)
    P = (1 - K)*P
  }
  ll
}

d_y <- c(0.5, 1.0, 0.2, -0.3, 0.8)

d_ssm_lines <- function(transition, last = 4, predictions = 1)
  c("  x ~ norm(0, 1)", transition, "  factor obs = linear_gaussian(y, x, 1, 1)",
    sprintf("  time = ssm(index = i, first_index = 0, last_index = %d, time = t, initial_time = 0,", last),
    sprintf("             time_difference = dt, time_step = 1, predictions_per_update = %d)", predictions))

# a transition proposal N(0.9 x, 0.6^2) for the particle filters
d_proposal_cpp <- c("cpp {",
  "Parameters d_sim(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) {",
  "  return Parameters(\"x\", rnorm(rng, 0.9*parameters[\"x\"][0], 0.6));", "}",
  "double d_lq(const Parameters &proposed_parameters, const Parameters &parameters, const Data &data) {",
  "  return dnorm(proposed_parameters[\"x\"][0], 0.9*parameters[\"x\"][0], 0.6);", "}", "}")

# an Ornstein-Uhlenbeck state dx = -0.5 x dt + 0.8 dW observed at t = 0, ..., 4
# with N(0, 1) noise; its exact transition over a step h is
# x' = exp(-h/2) x + N(0, 0.64 (1 - exp(-h)))
d_ou_file <- function()
  d_file(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", d_ssm_lines("  x ~ sde(linear = -0.5, diffusion = 0.8)"), "}",
           "algorithm exact_step { }",
           "algorithm euler { scheme = euler_maruyama() }",
           "algorithm proposal_bridges {", "  particles = 2000", "  bridges = 4",
           "  transition_proposal = density(simulate = cpp::d_sim, log = cpp::d_lq)", "}",
           d_proposal_cpp))

# x' = 0.9 x + N(0, 0.5): a transition that does not read the time step
d_ar_file <- function(predictions = 1)
  d_file(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {",
           d_ssm_lines("  transition x = linear_gaussian(0.9, 0.5)", predictions = predictions), "}",
           "algorithm plain { particles = 2000 }",
           "algorithm bridges { particles = 2000", "  bridges = 4 }",
           "algorithm kalman { }"))

# blocks of a model in mu, each with a variable integrated out in its own way
# and a marginal likelihood known in closed form
d_blocks <- function(mu)
{
  ya = c(0.4, 1.3, -0.5, 0.9); ys = c(0.7, -0.2, 1.1); yl = c(0.1, 0.8, 1.9, -0.7)
  ye = c(-1.1, 2.3, 0.2, 1.7, -0.4); yf = c(-1.2, -0.7, 0.4, 2.1, 1.8, 2.4); yc = c(0.6, 1.4, 0.2)
  vec = function(x) paste0("[", paste(x, collapse = ", "), "]")
  w = c(0.2, 0.5, 0.3); centres = c(-1, 0.5, 2)
  forward = function()
  {
    P = matrix(0.1, 3, 3) + 0.7*diag(3)
    a = c(0.5, 0.3, 0.2)*dnorm(yf[1], mu + centres, 1)
    for (t in 2:6) a = as.numeric(a %*% P)*dnorm(yf[t], mu + centres, 1)
    log(sum(a))
  }
  mvn = function(y, m, S) { d = y - m; -0.5*(length(y)*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(d*solve(S, d))) }
  list(
    # u[i] ~ N(mu, 1), ya[i] ~ N(u[i], 1): ya[i] ~ N(mu, 2)
    is = list(data = paste0("ya = ", vec(ya)),
              model = c("for (i in 1:4) u[i] ~ norm(mu, 1)", "for (i in 1:4) ya[i] ~ norm(u[i], 1)",
                        "integrate u with is(points = 1024, by = element, random_numbers = rqmc)"),
              exact = sum(dnorm(ya, mu, sqrt(2), log = TRUE))),
    smc = list(data = paste0("ys = ", vec(ys)),
               model = c("for (i in 1:3) us[i] ~ norm(mu, 1)", "for (i in 1:3) ys[i] ~ norm(us[i], 1)",
                         paste0("integrate us with smc(particles = 2000, move = metropolis(norm_rw(us, 0.7)), ",
                                "sequence = annealing(power, [0, 0.5, 1]), termination = iterations(1))")),
               exact = sum(dnorm(ys, mu, sqrt(2), log = TRUE))),
    # a Gaussian field with Gaussian observations: the Laplace approximation is exact
    laplace = list(data = paste0("yl = ", vec(yl)),
                   model = c("for (i in 1:4) x[i] ~ norm(mu, 1)", "for (i in 1:4) yl[i] ~ norm(x[i], 1)", "integrate x with laplace()"),
                   exact = sum(dnorm(yl, mu, sqrt(2), log = TRUE))),
    # a mixture: ye[j] ~ sum_k w_k N(mu + centres_k, 1)
    enumeration = list(data = paste0("ye = ", vec(ye), "; w = [0.2, 0.5, 0.3]; me = [-1, 0.5, 2]"),
                       model = c("for (j in 1:5) z[j] ~ categorical(w)", "for (j in 1:5) ye[j] ~ norm(mu + me[z[j]], 1)",
                                 "integrate z with enumeration"),
                       exact = sum(sapply(ye, function(v) log(sum(w*dnorm(v, mu + centres, 1)))))),
    # a hidden Markov chain: the forward recursion
    forward = list(data = paste0("yf = ", vec(yf), "; mf = [-1, 0.5, 2]; P = [[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]]"),
                   model = c("h[1] ~ categorical([0.5, 0.3, 0.2])", "for (t in 2:6) h[t] ~ categorical(P[h[t - 1], ])",
                             "for (t in 1:6) yf[t] ~ norm(mu + mf[h[t]], 1)", "integrate h with forward"),
                   exact = forward()),
    # b ~ N(mu, 2^2), yc[j] ~ N(b, 1): yc ~ N(mu, I + 4 J)
    conjugate = list(data = paste0("yc = ", vec(yc)),
                     model = c("b ~ norm(mu, 2)", "for (j in 1:3) yc[j] ~ norm(b, 1)", "integrate b with conjugate"),
                     exact = mvn(yc, mu, diag(3) + 4)))
}

# the model made of the blocks named, and its exact log density at mu (prior mu ~ N(0, 3^2))
d_integrate_pair <- function(kinds, mu)
{
  blocks = d_blocks(mu)[kinds]
  list(file = d_file(c(paste0("data { ", paste(sapply(blocks, `[[`, "data"), collapse = "; "), " }"), "model {", "  mu ~ norm(0, 3)",
                       paste0("  ", unlist(lapply(blocks, `[[`, "model"))), "}")),
       exact = dnorm(mu, 0, 3, log = TRUE) + sum(sapply(blocks, `[[`, "exact")))
}

# mu ~ N(0, 3^2), u[i] ~ N(mu, 1), y[i] ~ N(u[i], 1), u integrated out by importance sampling
d_is_file <- function(settings = "", moves = character(0), iterations = 50)
  d_file(c("data { y = [0.4, 1.3, -0.5, 0.9] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:4) u[i] ~ norm(mu, 1)",
           "  for (i in 1:4) y[i] ~ norm(u[i], 1)", paste0("  integrate u with is(points = 10", settings, ")"), "}",
           "algorithm mcmc {", "  move m = metropolis(norm_rw(mu, 0.8))", moves, sprintf("  termination = iterations(%d)", iterations), "}"))

# ---- (a) integrate statements of different kinds in one model ----

test_that("two integrate statements of different kinds: the density is the prior times both marginal likelihoods", {
  mu = 0.3
  # laplace (exact for a Gaussian field) with conjugate: no random numbers
  pair = d_integrate_pair(c("laplace", "conjugate"), mu)
  on.exit(unlink(pair$file), add = TRUE)
  expect_equal(as.numeric(d_quiet(ilike::evaluate_log(pair$file, parameters = list(mu = mu), seed = 1))), pair$exact, tolerance = 1e-8)

  # importance sampling (1,024 quasi-random points for each element) with enumeration:
  # sd over 20 seeds 1.4e-4 (largest error 2.9e-4), so 5e-5 relative is 8e-4, about 6 sd;
  # leaving either block out changes the value by 6 or more
  pair = d_integrate_pair(c("is", "enumeration"), mu)
  on.exit(unlink(pair$file), add = TRUE)
  expect_equal(as.numeric(d_quiet(ilike::evaluate_log(pair$file, parameters = list(mu = mu), seed = 1))), pair$exact, tolerance = 5e-5)

  # an inner SMC sampler (2,000 particles) with the forward algorithm: sd of one
  # estimate over 20 seeds 0.024, so the mean of 10 has sd 0.008; 2e-3 relative is 0.031, 4 sd
  pair = d_integrate_pair(c("smc", "forward"), mu)
  on.exit(unlink(pair$file), add = TRUE)
  recipe = ilike::compile(pair$file)
  estimates = sapply(1:10, function(seed) as.numeric(d_quiet(ilike::evaluate_log(recipe, parameters = list(mu = mu), seed = seed))))
  expect_equal(mean(estimates), pair$exact, tolerance = 2e-3)
})

test_that("two of is, smc and laplace in one model are refused when compiling", {
  for (kinds in list(c("is", "laplace"), c("smc", "is")))
  {
    pair = d_integrate_pair(kinds, 0.3)
    expect_error(d_quiet(ilike::compile(pair$file)), "only one variable can be integrated out")
    unlink(pair$file)
  }
})

# ---- (b), (c) a state that follows an SDE: EnKF, and bridges with a transition proposal ----

test_that("EnKF with a state that follows an SDE uses the section's scheme: the exact step, and Euler-Maruyama's model", {
  file = d_ou_file()
  on.exit(unlink(file), add = TRUE)
  recipe = ilike::compile(file)
  # Lie-Trotter (the default) is exact for a linear drift; the model is linear and
  # Gaussian, so the EnKF's likelihood tends to the Kalman filter's as the ensemble grows
  exact = d_kalman(d_y, exp(-0.5), 0.64*(1 - exp(-1)))
  # Euler-Maruyama with h = 1 is another model: x' = 0.5 x + N(0, 0.64)
  euler = d_kalman(d_y, 0.5, 0.64)
  expect_gt(abs(exact - euler), 0.2)
  run = function(algorithm) mean(sapply(1:10, function(seed)
    as.numeric(d_quiet(ilike::EnKF(recipe, algorithm = algorithm, number_of_ensemble_members = 2000, seed = seed)))))
  # sd of one estimate over 20 seeds 0.022 (0.025 for Euler), so the mean of 10 has
  # sd 0.008; 5e-3 relative is 0.032, 4 sd, and the two models are 0.205 apart
  expect_equal(run("exact_step"), exact, tolerance = 5e-3)
  expect_equal(run("euler"), euler, tolerance = 5e-3)
})

test_that("PF with bridges and a transition proposal: the proposal is weighted at every bridge step", {
  file = d_ou_file()
  on.exit(unlink(file), add = TRUE)
  recipe = ilike::compile(file)
  # four steps of length 1/4 of the exact scheme are the exact transition over 1
  exact = d_kalman(d_y, exp(-0.5), 0.64*(1 - exp(-1)))
  log_estimates = sapply(1:20, function(seed) as.numeric(d_quiet(ilike::PF(recipe, algorithm = "proposal_bridges", seed = seed))))
  # sd of one log estimate (2,000 particles) over 20 seeds 0.051, so the mean of 20
  # has sd 0.011, and its bias (minus half the variance) is 0.001; 7e-3 relative is
  # 0.045, 4 sd. A proposal drawn from but not divided out moves the value by far more
  expect_equal(mean(log_estimates), exact, tolerance = 7e-3)
})

# ---- (d) bridges with a transition that does not read the time step ----

test_that("bridges = B with a transition that does not read the time step applies it B times, as predictions_per_update = B", {
  file = d_ar_file()
  file4 = d_ar_file(predictions = 4)
  on.exit(unlink(c(file, file4)), add = TRUE)
  # x' = 0.9 x + N(0, 0.5) four times: x' = 0.9^4 x + N(0, 0.5 (1 + 0.81 + 0.81^2 + 0.81^3))
  fourfold = d_kalman(d_y, 0.9^4, 0.5*sum(0.81^(0:3)))
  once = d_kalman(d_y, 0.9, 0.5)
  expect_gt(abs(fourfold - once), 0.6)
  recipe = ilike::compile(file)
  run = function(algorithm) mean(sapply(1:10, function(seed) as.numeric(d_quiet(ilike::PF(recipe, algorithm = algorithm, seed = seed)))))
  # sd of one log estimate (2,000 particles) over 20 seeds 0.032, so the mean of 10
  # has sd 0.010; 6e-3 relative is 0.044, 4 sd; the two models are 0.63 apart
  expect_equal(run("bridges"), fourfold, tolerance = 6e-3)
  expect_equal(run("plain"), once, tolerance = 6e-3)
  # the same model written with predictions_per_update = 4: the Kalman filter gives it exactly
  expect_equal(as.numeric(d_quiet(ilike::KF(file4, algorithm = "kalman"))), fourfold, tolerance = 1e-8)
})

# ---- (e) what integrate u with is(...) stores without keep = true ----

test_that("integrate u with is(...) without keep = true stores the estimates only, and sample_path(u) is refused", {
  skip_if_not_installed("hdf5r")
  file = d_is_file()
  results = tempfile("d_is_results")
  dir.create(results)
  on.exit(unlink(c(file, results), recursive = TRUE), add = TRUE)
  d_quiet(ilike::MCMC(file, results_path = results, results_name = "run", seed = 1, initial_values = list(list(mu = 0.5))))
  output = ilike::load_mcmc_output(file.path(results, "run"))
  # the chain has mu only: u is not a variable of the chain
  expect_identical(unique(as.character(output$ParameterName)), "mu")
  expect_identical(nrow(output), 50L)
  # the factor's files hold the estimate of each iteration and no points
  files = list.files(file.path(results, "run"), pattern = "output\\.h5$", recursive = TRUE, full.names = TRUE)
  files = files[grepl("factor2_smc", files, fixed = TRUE)]
  expect_gt(length(files), 0)
  stored = 0
  for (f in files)
  {
    h = hdf5r::H5File$new(f, "r")
    expect_identical(h$ls(recursive = TRUE)$name, "log_likelihood")
    stored = stored + h[["log_likelihood"]]$dims
    h$close_all()
  }
  # (the first file holds the starting point's estimate)
  expect_identical(as.numeric(stored), 51)
  # a move that draws u needs the points
  with_move = d_is_file(moves = "  move p = sample_path(u)")
  on.exit(unlink(with_move), add = TRUE)
  expect_error(d_quiet(ilike::compile(with_move)), "integrated out without its points kept")
})

# ---- the enkf(inner) factor over an inner model whose state follows an SDE ----

test_that("the enkf(inner) factor with an inner state that follows an SDE agrees with the exact Kalman filter", {
  dir = tempfile("d_enkf_inner")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines(c("model {", d_ssm_lines("  x ~ sde(linear = -0.5, diffusion = 0.8)"), "}"), file.path(dir, "inner_sde.ilike"))
  outer = file.path(dir, "outer.ilike")
  writeLines(c("import \"inner_sde.ilike\" as inner", "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)",
               "  factor f = enkf(inner, ensemble_members = 2000, shifter = \"stochastic\")", "}"), outer)
  recipe = ilike::compile(outer)
  # a's prior density is 1, so the log density is the filter's log likelihood
  exact = d_kalman(d_y, exp(-0.5), 0.64*(1 - exp(-1)))
  estimates = sapply(1:10, function(seed) as.numeric(d_quiet(ilike::evaluate_log(recipe, parameters = list(a = 0.5), seed = seed))))
  # sd of one estimate over 20 seeds 0.022, so the mean of 10 has sd 0.007; 5e-3
  # relative is 0.032, over 4 sd; Euler-Maruyama's model would give -6.590, 0.205 away
  expect_equal(mean(estimates), exact, tolerance = 5e-3)
})

test_that("integrate u with is(..., keep = true) and no move that draws u: u is not in the chain's output", {
  file = d_is_file(", keep = true", iterations = 30)
  with_move = d_is_file(", keep = true", moves = "  move p = sample_path(u)", iterations = 30)
  results = tempfile("d_keep_results")
  dir.create(results)
  on.exit(unlink(c(file, with_move, results), recursive = TRUE), add = TRUE)
  d_quiet(ilike::MCMC(file, results_path = results, results_name = "kept", seed = 1, initial_values = list(list(mu = 0.5))))
  output = ilike::load_mcmc_output(file.path(results, "kept"))
  # no move draws u, so the chain has no u (it had one value, drawn at the start, in every row)
  expect_identical(unique(as.character(output$ParameterName)), "mu")
  # the points of every iteration are still in the factor's output: 10 points of 4 elements
  nested = ilike::load_smc_output(file.path(results, "kept"), nesting_level = 1, factor = 2, as.mcmc = TRUE)
  expect_identical(as.vector(table(nested$ExternalIndex[nested$ParameterName == "u"])), rep(40L, 30))
  # with a move that draws u, u is in the chain and changes
  d_quiet(ilike::MCMC(with_move, results_path = results, results_name = "drawn", seed = 1, initial_values = list(list(mu = 0.5))))
  output = ilike::load_mcmc_output(file.path(results, "drawn"))
  u1 = output$Value[(output$ParameterName == "u") & (output$Dimension == 1)]
  expect_identical(length(u1), 30L)
  expect_gt(length(unique(u1)), 10)
})

# ssm(first_index = f): the filters start at observation f + 1, with the
# state's prior at its time. The particle filter used every observation
# whatever first_index was.
test_that("the filters start at first_index", {
  skip_on_cran()
  for (first in 0:2)
  {
    f = d_file(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {",
                 sub("first_index = 0", paste0("first_index = ", first), d_ssm_lines("  transition x = linear_gaussian(0.9, 0.5)")), "}"))
    r = d_quiet(ilike::compile(f))
    unlink(f)
    exact = d_kalman(d_y[(first + 1):5], 0.9, 0.5)
    expect_equal(as.numeric(d_quiet(ilike::KF(r))), exact, tolerance = 1e-8)
    expect_lt(abs(as.numeric(d_quiet(ilike::PF(r, number_of_particles = 20000, seed = 1))) - exact), 0.03)
    expect_lt(abs(as.numeric(d_quiet(ilike::EnKF(r, number_of_ensemble_members = 20000, seed = 1))) - exact), 0.04)
  }
})

test_that("the filters refuse a missing observation, no predictions, and an SDE in KF, saying why", {
  lines = function(transition = "  transition x = linear_gaussian(0.9, 0.5)", y = "[0.5, 1.0, NaN, -0.3, 0.8]", predictions = 1)
    d_file(c(paste0("data { y = ", y, " }"), "model {", d_ssm_lines(transition, predictions = predictions), "}"))
  r = d_quiet(ilike::compile(lines()))
  expect_error(d_quiet(ilike::KF(r)), "row 3 of the data y is NaN")
  expect_error(d_quiet(ilike::EnKF(r, number_of_ensemble_members = 20, seed = 1)), "row 3 of the data y is NaN")
  expect_error(d_quiet(ilike::KF(lines(y = "[0.5, 1.0, 0.2, -0.3, 0.8]", predictions = 0))), "predictions_per_update")
  expect_error(d_quiet(ilike::KF(d_ou_file(), algorithm = "exact_step")), "the state follows an sde")
})

# forward(inner) with several predictions between observations: each has its
# share of the interval (it was given the whole interval each time)
test_that("the forward algorithm with several predictions agrees with an exact recursion", {
  P = function(dt) { a = 0.5*(1 + exp(-dt)); matrix(c(a, 1 - a, 1 - a, a), 2) }
  y = c(1, 0, 0, 1)
  e = function(v) if (v == 1) c(0.8, 0.3) else c(0.2, 0.7)
  alpha = c(0.5, 0.5)*e(y[1])
  for (t in 2:4) alpha = as.vector(alpha %*% P(1/3) %*% P(1/3) %*% P(1/3))*e(y[t])
  expect_true(is.finite(log(sum(alpha))))
  dir = tempfile()
  dir.create(dir)
  old = setwd(dir)
  on.exit({ setwd(old); unlink(dir, recursive = TRUE) })
  writeLines(c("model {", "  x ~ categorical([0.5, 0.5])",
               "  transition x = density(simulate = cpp::next_x, log = cpp::log_next_x)", "  factor obs = cpp::log_emission",
               "  time = ssm(index = i, first_index = 0, last_index = 3, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 3)", "}",
               "cpp {", "double log_emission(const Parameters &p, const Data &d) { double q = (p[\"x\"][0] == 1.0) ? 0.8 : 0.3; return std::log((d[\"y\"][0] == 1.0) ? q : 1.0 - q); }",
               "double stay(const Parameters &p) { return 0.5*(1.0 + std::exp(-p[\"dt\"][0])); }",
               "Parameters next_x(RandomNumberGenerator &rng, const Parameters &p) { double x = p[\"x\"][0]; return Parameters(\"x\", (runif(rng) < stay(p)) ? x : 3.0 - x); }",
               "double log_next_x(const Parameters &proposed, const Parameters &p) { return std::log((proposed[\"x\"][0] == p[\"x\"][0]) ? stay(p) : 1.0 - stay(p)); }", "}"), "inner.ilike")
  writeLines(c('import "inner.ilike" as inner', "data { y = [1, 0, 0, 1] }", "model {", "  a ~ norm(0, 1)", "  factor f = forward(inner, states = 2)", "}"), "outer.ilike")
  expect_equal(d_quiet(ilike::evaluate_log("outer.ilike", parameters = list(a = 0), index = 2)), log(sum(alpha)), tolerance = 1e-8)
})

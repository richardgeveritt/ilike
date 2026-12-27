# The combinations that the inventory ranked as most likely to hide a wrong
# answer (dev/inventory/hand/ranked.md), and the kinds of factor whose evidence
# had not been compared. Each against an exact value, or against another
# algorithm for a target known only through its estimates.

# theta ~ N(0, 1) and y = 1.5 ~ N(theta/2, 1.25), u or the simulation's noise integrated out
rk_exact = c(evidence = dnorm(1.5, 0, sqrt(1.5), log = TRUE), mean = 0.5, sd = sqrt(1/1.2))
rk_nested = function(line) c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", line, "  u ~ norm(0.5*theta, 1)", "  y ~ norm(u, 0.5)", "}")
rk_simulated = function(factor, extra = NULL) c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", paste0("  factor f = ", factor), "}", "cpp {",
  "Data sim(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.5*p[\"theta\"][0], 1.0)))); }",
  extra, "}")
rk_file = function(lines, ..., directory = tempdir()) { f = tempfile("ranked", directory, ".ilike"); writeLines(c(lines, ...), f); f }
rk_quiet = function(expr) suppressWarnings(suppressMessages(expr))
rk_smc = c("algorithm smc {", "  move m = metropolis(norm_rw(theta, 1))", "  sequence = annealing(power, [0, 0.3, 1])", "  termination = iterations(3)", "}")
# the mean over seeds of the log evidence (a folder only when asked)
rk_evidence = function(recipe, particles, seeds, sampler = "smc", folder = FALSE)
  mean(vapply(seeds, function(seed) {
    directory = if (folder) tempfile("ranked") else ""
    if (folder) on.exit(unlink(directory, recursive = TRUE))
    as.numeric(rk_quiet(if (sampler == "is") ilike::IS(recipe, algorithm = "is", number_of_importance_points = particles, seed = seed) else
      if (sampler == "backward") ilike::SMC(recipe, algorithm = "backward", number_of_particles = particles, seed = seed) else
        ilike::SMC_with_MCMC(recipe, algorithm = "smc", number_of_particles = particles, seed = seed, results_name = basename(directory), results_path = dirname(directory))))
  }, 1))

test_that("multiple_try and delayed_rejection beside an estimated likelihood keep the exact posterior", {
  skip_on_cran()
  directory = tempfile("ranked_filter"); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  file.copy(system.file("extdata", "test_algorithmic_inner_ssm.ilike", package = "ilike"), file.path(directory, "inner.ilike"))
  # the filter's exact likelihood: x[1] ~ N(0, 1), x[t] ~ N(a x[t - 1], 0.5), y[t] ~ N(x[t], 1) (variances)
  a = seq(0.0005, 0.9995, by = 0.001)
  l = vapply(a, function(a) {
    m = 0; P = 1; total = 0
    for (y in c(0.5, 1, 0.2, -0.3, 0.8)) { total = total + dnorm(y, m, sqrt(P + 1), log = TRUE); K = P/(P + 1); m = a*(m + K*(y - m)); P = a^2*(1 - K)*P + 0.5 }
    total }, 1)
  w = exp(l - max(l)); w = w/sum(w)
  models = list(
    list(lines = rk_nested("  integrate u with is(points = 5)"), variable = "theta", steps = c(2.5, 0.7), exact = rk_exact[2:3]),
    list(lines = c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", "  factor f = pf(inner, particles = 10)", "}"),
         variable = "a", steps = c(0.5, 0.15), exact = c(sum(w*a), sqrt(sum(w*a^2) - sum(w*a)^2))))
  for (model in models)
  {
    walk = paste0("norm_rw(", model$variable, ", ", model$steps, ")")
    for (move in c(paste0("multiple_try(", walk[1], ", tries = 4)"), paste0("delayed_rejection(", walk[1], ", ", walk[2], ")")))
    {
      f = rk_file(model$lines, "algorithm m {", paste("  move m =", move), "  termination = iterations(30000)", "}", directory = directory)
      name = basename(tempfile("run"))
      rk_quiet(ilike::MCMC(ilike::compile(f), results_name = name, results_path = directory, seed = 1, initial_values = list(stats::setNames(list(0.5), model$variable))))
      o = ilike::load_mcmc_output(file.path(directory, name))
      expect_lt(abs(mean(o$Value) - model$exact[1])/model$exact[2], 0.05, label = paste(model$variable, move, "mean"))
      expect_equal(sd(o$Value), unname(model$exact[2]), tolerance = 0.04, label = paste(model$variable, move, "sd"))
    }
  }
})

test_that("the evidence with uniform, Wasserstein and multifidelity ABC, the synthetic likelihood and an integral by Laplace", {
  skip_on_cran()
  # the uniform kernel: P(|simulation - y| < 0.5), averaged over the prior (one value: the Wasserstein distance is the same)
  t = seq(-8, 8, by = 0.001)
  uniform = log(sum(dnorm(t)*(pnorm(2 - 0.5*t) - pnorm(1 - 0.5*t)))*0.001)
  setting = "tolerance_variable = epsilon, tolerance = 0.5"
  low = "Data low(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.5*p[\"theta\"][0] + 0.3, 1.1)))); }"
  level = function(name, simulate) paste0(name, " = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e_", name, ", tolerance = 0.5), simulate = cpp::", simulate, ", data = y)")
  models = list(
    uniform = list(rk_simulated(paste0("sbi(euclidean_uniform_abc(number_of_points = 5, ", setting, "), simulate = cpp::sim, data = y)")), uniform),
    wasserstein = list(rk_simulated(paste0("sbi(wasserstein_abc(5, ", setting, "), simulate = cpp::sim, data = y)")), uniform),
    laplace = list(rk_nested("  integrate u with laplace()"), rk_exact[[1]]),
    sl = list(sub("0], 1.0", "0], std::sqrt(1.25)", rk_simulated("sbi(sl(10, unbiased = true), simulate = cpp::sim, data = y)"), fixed = TRUE), rk_exact[[1]]))
  for (name in names(models))
  {
    recipe = rk_quiet(ilike::compile(rk_file(models[[name]][[1]], "algorithm is {", "}", rk_smc)))
    expect_lt(abs(rk_evidence(recipe, 3000, 1:3) - models[[name]][[2]]), 0.05, label = paste(name, "SMC_with_MCMC"))
    expect_lt(abs(rk_evidence(recipe, 30000, 1, "is") - models[[name]][[2]]), 0.05, label = paste(name, "IS"))
  }
  # multifidelity's estimates can be negative: the signs are in the evidence, with a results folder and without
  recipe = rk_quiet(ilike::compile(rk_file(rk_simulated(paste0("multifidelity(", level("low", "low"), ", ", level("high", "sim"), ", continuation = [0.6, 0.4])"), low),
                                           "algorithm is {", "}", rk_smc)))
  expect_lt(abs(rk_evidence(recipe, 40000, 1, "is") - uniform), 0.06)
  expect_lt(abs(rk_evidence(recipe, 6000, 1:4) - uniform), 0.1)
  expect_lt(abs(rk_evidence(recipe, 6000, 1:4, folder = TRUE) - uniform), 0.1)
})

test_that("SMC with a scoring rule or a kernel on the maximum mean discrepancy has the evidence that IS gives", {
  skip_on_cran()
  for (factor in c("sbi(kernel_score(10, bandwidth = 1), simulate = cpp::sim, data = y)", "sbi(mmd(10, bandwidth = 1), simulate = cpp::sim, data = y)",
                   "sbi(mmd_abc(10, tolerance_variable = epsilon, tolerance = 0.5, kernel = gaussian, bandwidth = 1), simulate = cpp::sim, data = y)"))
  {
    recipe = rk_quiet(ilike::compile(rk_file(rk_simulated(factor), "algorithm is {", "}", rk_smc)))
    expect_lt(abs(rk_evidence(recipe, 3000, 1:3) - rk_evidence(recipe, 40000, 1, "is")), 0.05, label = factor)
  }
})

test_that("the evidence with pro, and SMC with weighting = backward with a variable integrated in closed form", {
  skip_on_cran()
  # pro(y, copies = 2): the mean of the two copies' densities of each y, over mu_1, mu_2 ~ N(0, 1)
  y = c(0.3, 1.1, -0.4)
  m = seq(-6, 6, by = 0.02)
  each = outer(m, y, function(m, y) dnorm(y, m, 1))
  total = matrix(1, length(m), length(m))
  for (i in seq_along(y)) total = total*outer(each[, i], each[, i], "+")/2
  exact = log(sum(total*outer(dnorm(m), dnorm(m)))*0.02^2)
  recipe = rk_quiet(ilike::compile(rk_file(c("data { y = [0.3, 1.1, -0.4] }", "constants { int n = 3 }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:n) y[i] ~ norm(mu, 1)",
                                             "  factor f = pro(y, copies = 2, rate = 1)", "}"), "algorithm is {", "}")))
  expect_lt(abs(rk_evidence(recipe, 40000, 1, "is") - exact), 0.03)
  # y_i ~ N(u, theta^2), u ~ N(0, 2^2) in closed form, log theta ~ N(0, 0.5^2)
  l = vapply(m, function(z) { V = 4 + exp(2*z)*diag(3); dnorm(z, 0, 0.5, log = TRUE) - 1.5*log(2*pi) - 0.5*as.numeric(determinant(V)$modulus) - 0.5*sum(y*solve(V, y)) }, 1)
  exact = log(sum(exp(l))*0.02)
  recipe = rk_quiet(ilike::compile(rk_file(c("data { y = [0.3, 1.1, -0.4] }", "model {", "  theta ~ lnorm(0, 0.5)", "  for (k in 1:2) u[k] ~ norm(0, 2)", "  for (i in 1:3) y[i] ~ norm(u[1], theta)",
                                             "  integrate u with conjugate", "}"),
                                           "algorithm backward {", "  weighting = backward", "  kernel = norm_rw(theta, 0.4)", "  sequence = annealing(power, [0, 0.3, 1])", "}")))
  expect_lt(abs(rk_evidence(recipe, 4000, 1:4, "backward") - exact), 0.08)
})

test_that("tempering gives the evidence that annealing gives, the exact one", {
  skip_on_cran()
  lines = c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(0.5*theta, sqrt(1.25))", "}")
  recipe = rk_quiet(ilike::compile(rk_file(lines, sub("annealing(", "tempering(", rk_smc, fixed = TRUE),
                                           "algorithm backward {", "  weighting = backward", "  kernel = norm_rw(theta, 0.7)", "  sequence = tempering(power, [0, 0.3, 1])", "}")))
  expect_lt(abs(rk_evidence(recipe, 4000, 1:3) - rk_exact[[1]]), 0.05)
  expect_lt(abs(rk_evidence(recipe, 4000, 1:4, "backward") - rk_exact[[1]]), 0.08)
})

test_that("unbiased_MCMC with each kind of estimated likelihood: every pair meets, and the two first moments are exact", {
  skip_on_cran()
  setting = "number_of_points = 5, tolerance_variable = epsilon, tolerance = 0.5"
  t = seq(-8, 8, by = 0.001); w = dnorm(t)*(pnorm(2 - 0.5*t) - pnorm(1 - 0.5*t)); w = w/sum(w)
  exact = c(0.5, 1/1.2 + 0.25)
  # (a Gaussian kernel of sd 0.5 on a simulation of sd 1)
  models = list(
    laplace = list(rk_nested("  integrate u with laplace()"), exact),
    sl = list(sub("0], 1.0", "0], std::sqrt(1.25)", rk_simulated("sbi(sl(10, unbiased = true), simulate = cpp::sim, data = y)"), fixed = TRUE), exact),
    gaussian = list(rk_simulated(paste0("sbi(gaussian_abc(", setting, "), simulate = cpp::sim, data = y)")), exact),
    uniform = list(rk_simulated(paste0("sbi(euclidean_uniform_abc(", setting, "), simulate = cpp::sim, data = y)")), c(sum(w*t), sum(w*t^2))))
  directory = tempfile("ranked_unbiased"); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  file.copy(system.file("extdata", "test_algorithmic_inner_ssm.ilike", package = "ilike"), file.path(directory, "inner.ilike"))
  for (name in names(models))
  {
    recipe = rk_quiet(ilike::compile(rk_file(models[[name]][[1]], "algorithm u {", "  move m = metropolis(norm_rw(theta, 1.5))", "}")))
    rk_quiet(ilike::unbiased_MCMC(recipe, results_name = name, results_path = directory, pairs = 3000, burn_in = 5, length = 30, lag = 5, cap = 20000, seed = 3))
    o = ilike::load_unbiased_mcmc_output(file.path(directory, name))
    expect_true(all(ilike::meeting_times(o)$Met), label = name)
    for (k in 1:2)
    {
      e = ilike::unbiased_estimate(o, "theta", h = if (k == 1) function(x) x else function(x) x^2)
      expect_lt(abs(e$Estimate - models[[name]][[2]][k]), 4*e$StandardError, label = paste(name, "moment", k))
      expect_lt(e$StandardError, 0.1*k, label = paste(name, "standard error", k))
    }
  }
  # the ensemble's likelihood and the filter's exact one
  for (factor in c("kf(inner)", "enkf(inner, ensemble_members = 200, shifter = stochastic)"))
  {
    recipe = rk_quiet(ilike::compile(rk_file(c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", paste0("  factor f = ", factor), "}"),
                                             "algorithm u {", "  move m = metropolis(norm_rw(a, 0.4))", "}", directory = directory)))
    name = sub("\\(.*", "", factor)
    rk_quiet(ilike::unbiased_MCMC(recipe, results_name = name, results_path = directory, pairs = 400, burn_in = 5, length = 30, lag = 5, seed = 3))
    e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output(file.path(directory, name)), "a")
    expect_lt(abs(e$Estimate - 0.4676), 4*e$StandardError, label = name) # (0.4676: the posterior mean on a grid, as above)
    expect_lt(e$StandardError, 0.02)
  }
})

test_that("coupling_bounds is above the exact distance of the chain's law from the target", {
  skip_on_cran()
  # random walk Metropolis on N(0, 1), steps of sd 1, from 3: the law at each time on a grid
  h = 0.05; x = seq(-6, 8, by = h); p = dnorm(x)/sum(dnorm(x))
  move = outer(x, x, function(from, to) dnorm(to, from, 1)*h*pmin(1, exp(0.5*(from^2 - to^2))))
  diag(move) = diag(move) + 1 - rowSums(move)
  law = as.numeric(abs(x - 3) < h/2)
  exact = numeric(16)
  for (t in 1:16) { exact[t] = 0.5*sum(abs(law - p)); law = drop(law %*% move) }
  f = rk_file(c("model {", "  theta ~ norm(0, 1)", "}"), "algorithm u {", "  move m = metropolis(norm_rw(theta, 1))", "}")
  pairs = rk_quiet(ilike::unbiased_MCMC(f, pairs = 3000, lag = 40, length = 60, seed = 1, initial_values = list(list(theta = 3))))
  bounds = ilike::coupling_bounds(pairs, k = 0:15)
  expect_true(all(bounds$TVBound + 3*bounds$TVStandardError >= exact))
  # with a long lag it is not far above
  expect_lt(max(bounds$TVBound - exact), 0.35)
  expect_lt(bounds$TVBound[16], 0.5)
})

test_that("active_subspace finds the one direction that a likelihood reads, with its exact eigenvalue", {
  # log p(y | theta) = -(a' theta - y)^2/(2 s^2), theta ~ N(0, I): E[grad grad'] = a a' (|a|^2 + y^2)/s^4
  a = c(1, -0.5, 2); y = 0.8; s = 1.5
  f = rk_file(c("data { y = 0.8 }", "model {", "  theta ~ mvnorm([0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])", "  y ~ norm(theta[1] - 0.5 * theta[2] + 2 * theta[3], 1.5)", "}"))
  found = ilike::active_subspace(rk_quiet(ilike::compile(f)), "theta", draws = 20000, seed = 1)
  expect_identical(as.integer(found$k), 1L)
  expect_equal(abs(sum(found$A[, 1]*a))/sqrt(sum(a^2)), 1, tolerance = 1e-8)
  expect_equal(found$values[1], sum(a^2)*(sum(a^2) + y^2)/s^4, tolerance = 0.05)
  expect_lt(max(abs(found$values[-1])), 1e-8)
})

# one chain's mean and sd of a variable (given = the lines before the algorithm)
rk_chain = function(lines, moves, variable = "theta", start = 0.5, iterations = 30000)
{
  f = rk_file(lines, "algorithm m {", paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"), "}")
  directory = tempfile("ranked_chain")
  on.exit(unlink(c(f, directory), recursive = TRUE))
  rk_quiet(ilike::MCMC(ilike::compile(f), results_name = basename(directory), results_path = dirname(directory), seed = 1, initial_values = list(if (is.list(start)) start else stats::setNames(list(start), variable))))
  o = ilike::load_mcmc_output(directory)
  o = o[o$ParameterName == variable, ]
  c(mean(o$Value), sd(o$Value))
}
rk_near = function(found, exact, label)
{
  expect_lt(abs(found[1] - exact[1])/exact[2], 0.05, label = paste(label, "mean"))
  expect_lt(abs(found[2]/exact[2] - 1), 0.04, label = paste(label, "sd"))
}

test_that("moves of several evaluations with ABC, preconditioned and independent proposals beside an estimate, grid_rw on a discrete prior", {
  skip_on_cran()
  t = seq(-8, 8, by = 0.001); w = dnorm(t)*(pnorm(2 - 0.5*t) - pnorm(1 - 0.5*t)); w = w/sum(w)
  exact = c(sum(w*t), sqrt(sum(w*t^2) - sum(w*t)^2))
  abc = rk_simulated("sbi(euclidean_uniform_abc(number_of_points = 5, tolerance_variable = epsilon, tolerance = 0.5), simulate = cpp::sim, data = y)")
  for (move in c("multiple_try(norm_rw(theta, 2.5), tries = 4)", "delayed_rejection(norm_rw(theta, 2.5), norm_rw(theta, 0.7))"))
    rk_near(rk_chain(abc, paste("move m =", move)), exact, paste("ABC", move))
  estimated = rk_nested("  integrate u with is(points = 5)")
  for (move in c("metropolis_hastings(pcn(theta, 0, 1, 0.6))", "metropolis_hastings(mirror(theta, 0.5, 0.8, 1))", "independent_mh(norm(theta, 0.5, 1.2))"))
    rk_near(rk_chain(estimated, paste("move m =", move)), rk_exact[2:3], paste("is", move))
  # an annealed move on theta that takes a latent v along, whose ABC factor is an estimate
  latent = sub("  theta ~ norm(0, 1)", "  theta ~ norm(0, 1)\n  v ~ norm(theta, 0.3)", sub('0.5*p["theta"][0]', 'p["v"][0]', abc, fixed = TRUE), fixed = TRUE)
  # y - v is uniform on (-0.5, 0.5) after the simulation's N(0, 1) noise, and v ~ N(theta, 0.09)
  w = dnorm(t)*(pnorm((2 - t)/sqrt(1.09)) - pnorm((1 - t)/sqrt(1.09))); w = w/sum(w)
  rk_near(rk_chain(latent, c("move g = metropolis(norm_rw(v, 0.5))", "move m = annealed(norm_rw(theta, 1), bridges = 2, kernel = g)"), start = list(theta = 0.5, v = 1), iterations = 150000),
          c(sum(w*t), sqrt(sum(w*t^2) - sum(w*t)^2)), "annealed with ABC")
  p = dbinom(0:4, 4, 0.4)*dnorm(1.2, 0:4); p = p/sum(p)
  rk_near(rk_chain(c("data { y = 1.2 }", "model {", "  k ~ binom(4, 0.4)", "  y ~ norm(k, 1)", "}"), "move m = metropolis(grid_rw(k, [0, 1, 2, 3, 4]))", "k", 1),
          c(sum(p*0:4), sqrt(sum(p*(0:4)^2) - sum(p*0:4)^2)), "grid_rw")
})

test_that("SMC with hug and sghmc tuned from the particles, and level_set, against exact answers", {
  skip_on_cran()
  # y ~ N(t1 + t2/2, 1), t ~ N(0, I): the evidence N(1.5; 0, 1 + 1.25)
  lines = c("data { y = 1.5 }", "model {", "  t ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  y ~ norm(t[1] + 0.5 * t[2], 1)", "}")
  tail = c("  sequence = annealing(power, [0, 0.2, 0.5, 1])", "  termination = iterations(3)", "}")
  for (move in c("metropolis_hastings(hug(t, 0.5, 5), smc_adapt = gaussian())", "metropolis_hastings(hug(t, 0.5, 5), smc_adapt = esjd(step = [0.05, 1]))"))
  {
    recipe = rk_quiet(ilike::compile(rk_file(lines, "algorithm smc {", paste("  move m =", move), "  move h = metropolis(mvnorm_rw(t, diag(2)))", tail)))
    expect_lt(abs(rk_evidence(recipe, 4000, 1:3) - dnorm(1.5, 0, 1.5, log = TRUE)), 0.05, label = move)
  }
  # an unadjusted move has the bias of its step, small at 0.05
  recipe = rk_quiet(ilike::compile(rk_file(lines, "algorithm smc {", "  move m = unadjusted(sghmc(t, step = 0.05, friction = 1), smc_adapt = gaussian())",
                                           sub("iterations(3)", "iterations(20)", tail, fixed = TRUE))))
  expect_lt(abs(rk_evidence(recipe, 3000, 1:3) - dnorm(1.5, 0, 1.5, log = TRUE)), 0.08)
  # level sets close in on the maximum of the posterior: (1.5/2.25)(1, 0.5)
  f = rk_file(lines, "algorithm ls {", "  move m = metropolis(mvnorm_rw(t, diag(2)), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
              "  sequence = level_set(gamma, objective = posterior)", "  target = cess(0.5)", "  termination = stable(1e-6, 3)", "}")
  directory = tempfile("ranked_levels")
  on.exit(unlink(directory, recursive = TRUE))
  rk_quiet(ilike::SMC_with_MCMC(ilike::compile(f), number_of_particles = 500, results_name = basename(directory), results_path = dirname(directory), seed = 1))
  o = ilike::load_smc_output(directory)
  o = o[o$Target == max(o$Target), ]
  expect_equal(as.vector(tapply(o$Value, o$Dimension, mean)), c(1.5, 0.75)/2.25, tolerance = 0.03)
})

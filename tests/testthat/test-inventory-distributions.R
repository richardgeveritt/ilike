# Tests from the audit (letter b): gibbs on a grid prior, second derivatives of
# the partition priors, the ensemble Kalman filter with quasi-random numbers
# and a simulator written in C++. (The test of the refusal of a continuous
# proposal on a discrete parameter is in tests_b_after_patch.R: it fails
# until the patch is applied.)

# a model file from lines, in a temporary file
audit_b_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

# the values of one variable of a short MCMC run, the results in a temporary folder
audit_b_chain = function(file, variable, initial, seed = 1)
{
  d = tempfile(); dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(file)), results_path = d, results_name = "r", seed = seed,
                               initial_values = list(initial)))
  o = ilike::load_mcmc_output(file.path(d, "r"))
  o$Value[o$ParameterName == variable]
}

test_that("gibbs(x, values = ...) on a parameter with a grid prior draws from the grid's weights, alone and with a likelihood", {
  skip_on_cran() # (two runs of 20,000 iterations)
  values = c(-1, 0, 0.5, 2); log_weights = c(0, 0.5, 1, 0)
  prior = "  x ~ grid([-1, 0, 0.5, 2], [0, 0.5, 1, 0])"
  algorithm = c("algorithm a {", "  move m = gibbs(x, values = [-1, 0, 0.5, 2])", "  termination = iterations(20000)", "}")
  # a grid prior is available only beside priors with fixed arguments, so the likelihood is a function in C++
  files = c(audit_b_file(c("model {", prior, "}", algorithm)),
            audit_b_file(c("data { y = 0.3 }", "cpp {",
                           "double ll(const Parameters &p, const Data &d) { return dnorm(d[\"y\"][0], p[\"x\"][0], 1.0); }", "}",
                           "model {", prior, "  factor f = density(log = cpp::ll)", "}", algorithm)))
  on.exit(unlink(files), add = TRUE)
  exact = list(exp(log_weights), exp(log_weights) * dnorm(0.3, values, 1))
  for (k in 1:2)
  {
    x = audit_b_chain(files[k], "x", list(x = 0))
    expect_true(all(x %in% values))
    p = exact[[k]] / sum(exact[[k]])
    # (each draw is from the full conditional, so the draws are independent: the standard error of a frequency is at
    # most sqrt(0.25/20000) = 0.0035; 0.015 is 4 of them. Ignoring the log weights would give 0.25 each; ignoring the
    # likelihood would give the first model's frequencies, up to 0.11 away)
    expect_lt(max(abs(sapply(values, function(v) mean(x == v)) - p)), 0.015)
  }
})

test_that("gibbs on a grid prior: a value off the grid is never visited, and gibbs without values finds them", {
  f = audit_b_file(c("model {", "  x ~ grid([-1, 0, 0.5, 2], [0, 0.5, 1, 0])", "}",
                     "algorithm a {", "  move m = gibbs(x, values = [-1, 0, 0.25, 2])", "  termination = iterations(300)", "}"))
  on.exit(unlink(f), add = TRUE)
  x = audit_b_chain(f, "x", list(x = 0))
  # (0.25 has no weight under the prior; the three others are all seen in 300 draws: the rarest has probability 0.27)
  expect_setequal(unique(x), c(-1, 0, 2))
  writeLines(sub("gibbs(x, values = [-1, 0, 0.25, 2])", "gibbs(x)", readLines(f), fixed = TRUE), f)
  expect_setequal(unique(audit_b_chain(f, "x", list(x = 0))), c(-1, 0, 0.5, 2))
  writeLines(sub("gibbs(x)", "metropolis(norm_rw(x, 1))", readLines(f), fixed = TRUE), f)
  expect_error(suppressMessages(ilike::compile(f)), "x is discrete (x ~ grid(...))", fixed = TRUE)
})

# grid beside loops, data and priors that read parameters
test_that("grid in any model: the density, the draws, the evidence and the posterior are exact", {
  v = c(-1, 0, 0.5, 2); w = c(5, 5.5, 6, 5); p = exp(w)/sum(exp(w)); y = c(0.3, 1.4)
  model = c("data { y = [0.3, 1.4]; v = [-1, 0, 0.5, 2] }", "model {", "  for (j in 1:2) x[j] ~ grid(v, [5, 5.5, 6, 5])", "  mu ~ norm(x[1], 1)",
            "  y[1] ~ norm(mu, 1)", "  y[2] ~ norm(x[2], 1)", "}")
  f = audit_b_file(c(model, "algorithm a {", "  for (j in 1:2) move g = gibbs(x[j])", "  move m = gibbs(mu)", "  termination = iterations(20000)", "}",
                     "algorithm s {", "  for (j in 1:2) move g = gibbs(x[j])", "  move m = metropolis(norm_rw(mu, 1))", "  sequence = annealing(power, [0, 0.5, 1])",
                     "  termination = iterations(2)", "}"))
  on.exit(unlink(f), add = TRUE)
  recipe = suppressMessages(ilike::compile(f))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(x = c(0.5, 2), mu = 0.1), algorithm = "a"),
               log(p[3]) + log(p[4]) + dnorm(0.1, 0.5, log = TRUE) + dnorm(0.3, 0.1, log = TRUE) + dnorm(1.4, 2, log = TRUE), tolerance = 1e-10)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(x = c(0.4, 2), mu = 0.1), algorithm = "a"), -Inf)
  first = p*dnorm(0.3, v, sqrt(2)); second = p*dnorm(1.4, v, 1)
  z = as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "s", number_of_particles = 4000, seed = 1)))
  expect_lt(abs(z - log(sum(first)) - log(sum(second))), 0.06)
  directory = tempfile(); dir.create(directory); on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(recipe, algorithm = "a", results_name = "r", results_path = directory, seed = 1, number_of_chains = 1, initial_values = list(list(x = c(0, 0), mu = 0))))
  o = ilike::load_mcmc_output(file.path(directory, "r")); o = o[o$ParameterName == "x", ]
  frequency = function(j) vapply(v, function(k) mean(o$Value[o$Dimension == j] == k), 1)
  expect_lt(max(abs(frequency(1) - first/sum(first)), abs(frequency(2) - second/sum(second))), 0.025)
  g = audit_b_file(sub("norm(x[1], 1)", "norm(0, 1)", sub("grid(v, [5, 5.5, 6, 5])", "grid(v, [mu, 0, 0, 0])", model, fixed = TRUE), fixed = TRUE))
  expect_error(suppressMessages(ilike::compile(g)), "the log weights are numbers, data or constants, and read no parameter", fixed = TRUE)
  g = audit_b_file(c(model, "algorithm a {", "  for (j in 1:2) move g = metropolis(norm_rw(x[j], 1))", "  termination = iterations(5)", "}"))
  expect_error(suppressMessages(ilike::compile(g)), "x is discrete (x ~ grid(...))", fixed = TRUE)
  expect_match(paste(ilike::write_model(f, format = "markdown"), collapse = "\n"), "\\mathrm{Grid}", fixed = TRUE)
})

test_that("a grid prior divides its weights by their sum: the evidence is the same with and without a proposal", {
  f = audit_b_file(c("model {", "  x ~ grid([-1, 0, 0.5, 2], [5, 5.5, 6, 5])", "  factor lik = cpp::l", "}", "algorithm prior { importance_points = 20000 }",
                     "algorithm even {", "  proposal = grid(x, [-1, 0, 0.5, 2], [0, 0, 0, 0])", "  importance_points = 20000", "}", "cpp {",
                     "double l(const Parameters &p, const Data &d) { return dnorm(0.3, p[\"x\"][0], 1.0); }", "}"))
  on.exit(unlink(f), add = TRUE)
  p = exp(c(5, 5.5, 6, 5)); exact = log(sum(p*dnorm(0.3, c(-1, 0, 0.5, 2)))/sum(p))
  for (a in c("prior", "even"))
    expect_lt(abs(as.numeric(suppressMessages(ilike::IS(f, algorithm = a, seed = 1))) - exact), 0.02)
})

test_that("the partition priors: first derivatives in their own parameters are exact, second derivatives are refused", {
  z = c(1, 1, 2, 3, 2)
  # the log of the Pitman-Yor partition probability times the uniform choice of the blocks' labels, (n - J)!/n!
  eppf = function(a, d) {
    n = length(z); nb = tabulate(z, n); nb = nb[nb > 0]; J = length(nb)
    lgamma(a + 1) - lgamma(a + n) + sum(lgamma(nb - d) - lgamma(1 - d)) - (lgamma(n + 1) - lgamma(n - J + 1)) +
      (if (J > 1) sum(log(a + (1:(J - 1)) * d)) else 0)
  }
  h = 1e-5
  f = audit_b_file(c("model {", "  alpha ~ gamma(2, 1)", "  z ~ dirichlet_process(alpha, 5)", "}"))
  g = audit_b_file(c("model {", "  alpha ~ gamma(2, 1)", "  d ~ unif(0, 0.9)", "  z ~ pitman_yor(alpha, d, 5)", "}"))
  on.exit(unlink(c(f, g)), add = TRUE)
  dp = suppressMessages(ilike::compile(f)); py = suppressMessages(ilike::compile(g))
  at = list(alpha = 1.3, z = matrix(z, 5, 1)); at2 = c(at, list(d = 0.4))
  # the value and the first derivatives, against the density written here (the gamma(2, 1) prior's derivative
  # is 1/alpha - 1; central differences of step 1e-5 are right to about 1e-9)
  expect_equal(as.numeric(ilike::evaluate_log(dp, parameters = at)), dgamma(1.3, 2, 1, log = TRUE) + eppf(1.3, 0), tolerance = 1e-10)
  expect_equal(as.numeric(ilike::evaluate_log(py, parameters = at2)),
               dgamma(1.3, 2, 1, log = TRUE) + dunif(0.4, 0, 0.9, log = TRUE) + eppf(1.3, 0.4), tolerance = 1e-10)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(dp, at, "alpha")),
               1 / 1.3 - 1 + (eppf(1.3 + h, 0) - eppf(1.3 - h, 0)) / (2 * h), tolerance = 1e-6)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(py, at2, "alpha")),
               1 / 1.3 - 1 + (eppf(1.3 + h, 0.4) - eppf(1.3 - h, 0.4)) / (2 * h), tolerance = 1e-6)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(py, at2, "d")), (eppf(1.3, 0.4 + h) - eppf(1.3, 0.4 - h)) / (2 * h), tolerance = 1e-6)
  # second derivatives: refused, naming the factor (not zeros, which would make a Laplace approximation wrong)
  message = "Second derivatives are not available for the factor z"
  expect_error(ilike:::evaluate_hessian_log(dp, at, "alpha"), message, fixed = TRUE)
  expect_error(ilike:::evaluate_hessian_log(py, at2, c("alpha", "d")), message, fixed = TRUE)
  expect_error(ilike::check_hessian(dp, at, "alpha"), message, fixed = TRUE)
  expect_error(suppressMessages(ilike::Laplace(dp, initial_values = at, draws = 10)), "a factor has no second derivatives", fixed = TRUE)
  # integrating the concentration out by a Laplace approximation is refused when compiling
  writeLines(c("model {", "  alpha ~ gamma(2, 1)", "  z ~ dirichlet_process(alpha, 5)", "  integrate alpha with laplace()", "}"), f)
  expect_error(suppressMessages(ilike::compile(f)), "the prior of z depends on alpha, which is integrated out", fixed = TRUE)
})

test_that("EnKF with quasi-random numbers refuses a prior or a transition simulated by a function in C++", {
  # (test-enkf-rqmc.R has the built-in uniform prior; a function in C++ is refused even when its draws are normal,
  # since they come from the ordinary generator and not from the quasi-random points)
  model = function(prior, transition)
    audit_b_file(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", prior, transition,
                   "  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = 1)",
                   "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "cpp {",
                   "double log_prior(const Parameters &parameters) { return dnorm(parameters[\"x\"][0], 0.0, 1.0); }",
                   "Parameters draw_prior(RandomNumberGenerator &rng) { return Parameters(\"x\", rnorm(rng, 0.0, 1.0)); }",
                   "Parameters draw_state(RandomNumberGenerator &rng, const Parameters &parameters) {",
                   "  return Parameters(\"x\", rnorm(rng, 0.9*parameters[\"x\"][0], sqrt(0.5))); }",
                   "double log_transition(const Parameters &proposed_parameters, const Parameters &parameters) {",
                   "  return dnorm(proposed_parameters[\"x\"][0], 0.9*parameters[\"x\"][0], sqrt(0.5)); }", "}"))
  built_in_prior = "  x ~ norm(0, 1)"; built_in_transition = "  transition x = linear_gaussian(0.9, 0.5)"
  files = c(model(built_in_prior, built_in_transition),
            model(built_in_prior, "  transition x = density(simulate = cpp::draw_state, log = cpp::log_transition)"),
            model("  prior p = density(log = cpp::log_prior, simulate = cpp::draw_prior)", built_in_transition))
  on.exit(unlink(files), add = TRUE)
  recipes = lapply(files, function(f) suppressMessages(ilike::compile(f)))
  run = function(r, ...) suppressMessages(ilike::EnKF(r, number_of_ensemble_members = 32, seed = 1, ...))
  # the three files are the same model: with independent numbers the same value, the built-in draws or not
  plain = run(recipes[[1]])
  expect_true(is.finite(plain))
  expect_identical(run(recipes[[2]]), plain)
  expect_identical(run(recipes[[3]]), plain)
  expect_true(is.finite(run(recipes[[1]], random_numbers = "rqmc")))
  for (k in 2:3)
    expect_error(run(recipes[[k]], random_numbers = "rqmc"), "needs every draw of the inner model to be a built-in Gaussian", fixed = TRUE)
})

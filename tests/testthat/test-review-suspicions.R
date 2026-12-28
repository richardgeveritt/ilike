# (C4930-C4990) what the review of the algorithms suspected from reading the
# code and had not run: each case here gave a wrong answer without a message

suspicion_file = function(...) {
  f = tempfile(fileext = ".ilike")
  writeLines(c(...), f)
  f
}

# a run's stored draws, wide
suspicion_draws = function(lines, start, seed = 1) {
  f = suspicion_file(lines)
  on.exit(unlink(c(f, "suspicion_output"), recursive = TRUE), add = TRUE)
  unlink("suspicion_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "suspicion_output", seed = seed, initial_values = list(start))
  ilike::load_mcmc_output("suspicion_output", wide = TRUE)
}

test_that("birth_death and involution beside a synthetic likelihood simulate at the new state, not at the one before the map", {
  skip_on_cran()
  # k is 1 or 2, mu[j] ~ N(0, 1), one simulated datum ~ N(2 (mu[1] + ... + mu[k]), 0.5^2)
  jump = function(move) c("data {", "  y = 3", "}", "cpp {", "Data draw(RandomNumberGenerator &rng, const Parameters &parameters)", "{",
    "  double m = 0.0; const int k = (int)std::lround(parameters[\"k\"][0]);", "  for (int j = 0; j < k; ++j) m += 2.0*parameters[\"mu\"][j];",
    "  return Data(\"y\", rnorm(rng, m, 0.5));", "}", "}", "model {", "  k ~ categorical([0.5, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1)",
    "  factor l = sbi(sl(20), simulate = cpp::draw, data = y)", "}", "algorithm a {", "  for (j in 1:2) move w = metropolis(norm_rw(mu[j], 0.7))",
    paste0("  move bd = ", move), "  termination = iterations(60000)", "}")
  # the target has the estimate's expectation in place of the likelihood: here by simulation in R
  set.seed(1)
  n = 4e5
  evidence = sapply(1:2, function(k) {
    centre = rnorm(n, 0, 2*sqrt(k))
    mean(dnorm(3, rnorm(n, centre, 0.5/sqrt(20)), sqrt(0.25*rchisq(n, 19)/19))) })
  exact = evidence[1]/sum(evidence)
  # (0.969 and 0.962 before)
  for (move in c("birth_death(k, [mu])", "birth_death(k, [mu], points = 3)")) {
    k = suspicion_draws(jump(move), list(k = 1, mu = c(0, 0)))
    k = k$k[k$Iteration > 2000]
    expect_equal(mean(k == 1), exact, tolerance = 0.06)
  }
  # involution: a random walk through an auxiliary variable, against the ordinary random walk's target
  walk = c("data {", "  y = 3", "}", "cpp {", "Data draw(RandomNumberGenerator &rng, const Parameters &parameters)", "{",
    "  return Data(\"y\", rnorm(rng, 2.0*parameters[\"theta\"][0], 0.5));", "}",
    "Parameters draw_v(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { Parameters u; u[\"v\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.0, 1.0))); return u; }",
    "double log_v(const Parameters &parameters, const Data &data) { return dnorm(parameters[\"v\"][0], 0.0, 1.0); }",
    "Parameters walk(const Parameters &parameters, const Data &data) { Parameters o; o[\"theta\"] = arma::mat(1, 1, arma::fill::value(parameters[\"theta\"][0] + parameters[\"v\"][0])); o[\"v\"] = arma::mat(1, 1, arma::fill::value(-parameters[\"v\"][0])); return o; }", "}",
    "model {", "  theta ~ norm(0, 1)", "  factor l = sbi(sl(20), simulate = cpp::draw, data = y)", "}", "algorithm a {",
    "  move w = involution(theta, auxiliary = cpp::draw_v, log_auxiliary = cpp::log_v, map = cpp::walk)", "  termination = iterations(60000)", "}")
  theta = rnorm(n)
  weight = dnorm(3, rnorm(n, 2*theta, 0.5/sqrt(20)), sqrt(0.25*rchisq(n, 19)/19))
  x = suspicion_draws(walk, list(theta = 1))
  # (-0.92, never moving, before)
  expect_equal(mean(x$theta[x$Iteration > 2000]), sum(weight*theta)/sum(weight), tolerance = 0.03)
})

test_that("ienki_abc that stops its sequence early applies what is left of it, once", {
  skip_on_cran()
  lines = function(level) c("data { y = [0.6, -0.4] }", "cpp {", "Data draw(RandomNumberGenerator &rng, const Parameters &p)", "{", "  arma::colvec x(2);",
    "  x[0] = rnorm(rng, p[\"theta\"][0], 1.0);", "  x[1] = rnorm(rng, p[\"theta\"][0], 1.0);", "  return Data(\"y\", x);", "}", "}", "model {", "  theta ~ norm(0, 1)",
    paste0("  factor one = sbi(ienki_abc(number_of_points = 200, tolerance_variable = e, estimator = gaussian, epsilon = 0.5, shifter = stochastic, ",
           "number_of_targets = 4, significance_level = ", level, "), simulate = cpp::draw, data = y)"), "}")
  exact = sum(dnorm(c(0.6, -0.4), 0.3, sqrt(1.25), log = TRUE))
  # (-2.105 at 0.01 and -2.164 at 0.5 before, for -2.293)
  for (level in c(0.01, 0.5)) {
    f = suspicion_file(lines(level))
    r = ilike::compile(f)
    unlink(f)
    z = sapply(1:60, function(s) ilike::evaluate_log(r, parameters = list(theta = 0.3), index = 2, seed = s))
    expect_lt(abs(mean(z) - exact), 0.05)
  }
})

test_that("a prior given only by its simulator is refused where the prior is evaluated", {
  f = suspicion_file("data {", "  y = 1.5", "}", "model {", "  prior p = density(simulate = cpp::s)", "  y ~ norm(m, 1)", "}", "cpp {",
                     "Parameters s(RandomNumberGenerator &rng) { return Parameters(\"m\", rnorm(rng, 0.0, 1.0)); }", "}",
                     "algorithm mcmc {", "  move w = metropolis(norm_rw(m, 1))", "  termination = iterations(20)", "}",
                     "algorithm smc {", "  move w = metropolis(norm_rw(m, 1))", "  sequence = annealing(power, [0, 1], factors = [y])", "  particles = 20", "}",
                     "algorithm is {", "  importance_points = 20000", "}")
  on.exit(unlink(c(f, "suspicion_output"), recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(f))
  expect_error(ilike::MCMC(r, results_name = "suspicion_output", algorithm = "mcmc", seed = 1, initial_values = list(list(m = 0))), "given only by its simulator")
  expect_error(suppressMessages(ilike::SMC(r, results_name = "suspicion_output", algorithm = "smc", seed = 1)), "given only by its simulator")
  # importance sampling from it needs no density
  z = suppressMessages(ilike::IS(r, results_name = "suspicion_output", algorithm = "is", seed = 1))
  expect_equal(as.numeric(z), dnorm(1.5, 0, sqrt(2), log = TRUE), tolerance = 0.02)
})

test_that("data that a function gives and the file does not name are not taken for parameters", {
  lines = function(name) c("data {", "  data = cpp::d", name, "}", "model {", "  m ~ norm(0, 1)", "  y ~ norm(m, 1)", "}", "cpp {",
                           "Data d() { return Data(\"y\", 1.5); }", "}")
  f = suspicion_file(lines(NULL))
  g = suspicion_file(lines("  real y"))
  on.exit(unlink(c(f, g)), add = TRUE)
  expect_error(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(m = 0.5)), "Name it in the data section")
  expect_equal(ilike::evaluate_log(ilike::compile(g), parameters = list(m = 0.5)), dnorm(0.5, log = TRUE) + dnorm(1.5, 0.5, log = TRUE))
})

test_that("messages for a range that goes down and for elements without a distribution", {
  f = suspicion_file("data {", "  y = [1, 2, 3]", "}", "model {", "  m ~ norm(0, 1)", "  for (i in 3:1) y[i] ~ norm(m, 1)", "}")
  on.exit(unlink(f), add = TRUE)
  expect_message(ilike::compile(f), "for (i in 3:1) is empty", fixed = TRUE)
  writeLines(c("data {", "  y = 1", "  a = [1, 2, 3]", "}", "model {", "  m ~ norm(0, 1)", "  y ~ norm(m*sum(k in 3:1, a[k]), 1)", "}"), f)
  expect_message(ilike::compile(f), "sum(k in 3:1, ...) is empty", fixed = TRUE)
  writeLines(c("data {", "  y = [1, 2]", "}", "model {", "  x[1] ~ norm(0, 1)", "  x[3] ~ norm(0, 1)", "  y[1] ~ norm(x[1] + x[2], 1)", "  y[2] ~ norm(x[3], 1)", "}"), f)
  expect_message(ilike::compile(f), "x[2] has no distribution", fixed = TRUE)
  # nothing is said of a loop that a size of 1 leaves out, or of a vector in two statements
  writeLines(c("constants { n = 1 }", "data {", "  y = [1, 2, 3]", "}", "model {", "  x[1] ~ norm(0, 1)", "  for (t in 2:3) x[t] ~ norm(x[t - 1], 1)",
               "  for (i in 2:n) y[i] ~ norm(0, 1)", "  for (i in 1:3) y[i] ~ norm(x[i], 1)", "}"), f)
  expect_no_message(ilike::compile(f), message = "is empty|no distribution")
})

test_that("settings that would be passed over or give the wrong density are refused", {
  f = suspicion_file("data {", "  y = 1.5", "}", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}", "algorithm a {",
                     "  move m = multiple_try(langevin(theta, 1, 1.2, gradient = spsa(factors = all, c = 0.4)), tries = 3)", "}")
  on.exit(unlink(f), add = TRUE)
  expect_error(ilike::compile(f), "each try would need the density of its own draw")
  r = suppressMessages(ilike::compile(system.file("extdata", "lang_dc_smc.ilike", package = "ilike")))
  expect_error(ilike::SMC(r, results_name = "suspicion_output", algorithm = "dc_smc", number_of_particles = 100, initial_points = 50, seed = 1),
               "initial_points is not available with a tree")
})

test_that("pc_bym2_phi: the density integrates to 1 up to the largest phi that is drawn, with P(phi < u) = alpha there", {
  # (a path of 40 areas: 0.03 of the prior is beyond it)
  n = 40
  f = suspicion_file("data {", paste0("  E = [", paste0("[", 1:(n - 1), ", ", 2:n, "]", collapse = ", "), "]"), "}", "model {", paste0("  phi ~ pc_bym2_phi(E, ", n, ")"), "}")
  on.exit(unlink(f), add = TRUE)
  r = ilike::compile(f)
  # on the logit scale, by the midpoint rule
  h = 0.05
  z = seq(-20 + h/2, 27.6, by = h)
  density = sapply(z, function(q) exp(ilike::evaluate_log(r, parameters = list(phi = plogis(q))))*dlogis(q))
  expect_equal(sum(density)*h, 1, tolerance = 2e-3)
  # (0.713 with the rate of the law that is not cut)
  expect_equal(sum(density[z < 0])*h, 2/3, tolerance = 1e-3)
  suppressMessages(ilike::IS(r, results_name = "review_phi", number_of_importance_points = 20000, seed = 1))
  on.exit(unlink("review_phi", recursive = TRUE), add = TRUE)
  expect_lt(abs(mean(ilike::load_smc_output("review_phi", wide = TRUE)$phi < 0.5) - 2/3), 0.0135)
  # the prior falls with the distance, so a small alpha has no solution: d(0.5) is 0.40 of the largest distance
  writeLines(sub("(E, 40)", "(E, 40, 0.5, 0.3)", readLines(f), fixed = TRUE), f)
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = list(phi = 0.5)), "alpha must be above 0.40")
})

test_that("a move that draws a path from its state-space model is refused when another factor reads the path", {
  inner = file.path(tempdir(), "suspicion_inner.ilike")
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), inner, overwrite = TRUE)
  finite = file.path(tempdir(), "suspicion_finite.ilike")
  file.copy(system.file("extdata", "lang_finite_state_inner.ilike", package = "ilike"), finite, overwrite = TRUE)
  f = tempfile(fileext = ".ilike", tmpdir = tempdir())
  on.exit(unlink(c(f, inner, finite)), add = TRUE)
  model = function(holds, move, extra, discrete = FALSE)
    writeLines(c(paste0("import \"suspicion_", if (discrete) "finite" else "inner", ".ilike\" as inner"), "data {",
                 if (discrete) "  y = [-1.2, -0.7, 0.4, 2.1, 1.8, 2.4]" else "  y = [0.5, 1.0, 0.2, -0.3, 0.8]", "  d = -2", "}", "cpp {",
                 "double reads(const Parameters &parameters, const Data &data) { return dnorm(data[\"d\"][0], parameters[\"x\"][2], 0.5); }",
                 "double other(const Parameters &parameters, const Data &data) { return 0.0; }", "}", "model {",
                 paste0("  ", if (discrete) "p" else "a", " ~ unif(0, 1)"), paste0("  factor f = ", holds), extra, "}", "algorithm a {", paste0("  move w = ", move), "}"), f)
  # (each was left out of the draw: the mean of x[3] 0.27 for -1.07, and 1.94 for 2.77 with d = 3)
  for (extra in c("  d ~ norm(x[3], 0.5)", "  factor l = density(log = cpp::reads)")) {
    model("ssm(inner, path = x)", "conditional_smc(x, particles = 5)", extra)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
    model("pf(inner, particles = 5, path = x)", "conditional_smc(x)", extra)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
    model("pf(inner, particles = 5, path = x)", "sample_path(x)", extra)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
    model("ssm(inner, path = x)", "averaged(unif_rw(a, 0.3), latent = x, points = 5)", extra)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
    model("ssm(inner, path = x)", "ffbs(x)", extra, TRUE)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
    model("forward(inner, path = x)", "sample_path(x)", extra, TRUE)
    expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
  }
  # a factor that does not read the path is no obstacle
  model("ssm(inner, path = x)", "conditional_smc(x, particles = 5)", "  factor l = density(log = cpp::other)")
  expect_no_error(suppressMessages(ilike::compile(f)))
  # a path written as model statements, and a simulator that reads it
  writeLines(c("data {", "  y = [1, 2, 1]", "  d = 2", "}", "cpp {",
               "Data draw(RandomNumberGenerator &rng, const Parameters &parameters) { return Data(\"d\", rnorm(rng, arma::accu(parameters[\"x\"]), 0.5)); }", "}", "model {",
               "  x[1] ~ norm(0, 1)", "  for (t in 2:3) x[t] ~ norm(0.9*x[t - 1], 1)", "  for (i in 1:3) y[i] ~ norm(x[i], 1)",
               "  factor l = sbi(sl(20), simulate = cpp::draw, data = d)", "}", "algorithm a {", "  move w = conditional_smc(x, particles = 20)", "}"), f)
  expect_error(ilike::compile(f), "reads x too, and this move would leave it out")
})

# C5140: a step in every element of a probability vector does not keep its sum
test_that("steps on a probability vector: refused when unadjusted, a message otherwise, and right on the transformed scale", {
  simplex_model = function(move)
    suspicion_file("data {", "  n = [3, 2, 5]", "}", "model {", "  p ~ dirichlet([1, 1, 1])", "  n ~ multinom(10, p)", "}",
                   "algorithm a {", paste0("  move w = ", move), "  termination = iterations(20000)", "}")
  expect_error(ilike::compile(simplex_model("unadjusted(langevin(p, 0.01*diag(3), 0.5))")), "would leave the values that p can take")
  expect_error(ilike::compile(simplex_model("unadjusted(adaptive_langevin(p, step = 0.05))")), "would leave the values that p can take")
  expect_message(ilike::compile(simplex_model("metropolis(mvnorm_rw(p, 0.01*diag(3)))")), "the move is never accepted")
  # with the transform: no message, and the posterior Dirichlet(4, 3, 6)
  expect_no_message(recipe <- ilike::compile(simplex_model("metropolis(mvnorm_rw(p, 0.5*diag(2)), transform = auto)")))
  suppressMessages(ilike::MCMC(recipe, results_name = "review_simplex", algorithm = "a", seed = 1, initial_values = list(list(p = c(0.3, 0.3, 0.4)))))
  on.exit(unlink("review_simplex", recursive = TRUE))
  p = as.matrix(ilike::load_mcmc_output("review_simplex", wide = TRUE)[, paste0("p_", 1:3)])
  expect_equal(unname(colMeans(p)), c(4, 3, 6)/13, tolerance = 0.03)
})

# C5170: a proposal or moves with no model
test_that("a file with no model is refused by IS, SMC and MCMC, and runs when the model is in another file", {
  f = suspicion_file("algorithm a {", "  proposal = norm(x, 0, 2)", "  move m = metropolis(norm_rw(x, 1))", "  termination = iterations(100)", "}")
  g = suspicion_file("model {", "  x ~ norm(0, 1)", "}")
  on.exit(unlink(c(f, g, "review_no_model"), recursive = TRUE), add = TRUE)
  r = ilike::compile(f)
  expect_error(suppressMessages(ilike::IS(r, number_of_importance_points = 50, seed = 1)), "there is no model")
  expect_error(suppressMessages(ilike::IS(r, results_name = "review_no_model", number_of_importance_points = 50, seed = 1)), "there is no model")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, results_name = "review_no_model", number_of_particles = 50, seed = 1)), "there is no model")
  expect_error(suppressMessages(ilike::MCMC(r, results_name = "review_no_model", seed = 1, initial_values = list(list(x = 0)))), "there is no model")
  # (the model is normalised: the evidence is 1; the weights' sd is 0.8, so four standard errors are 0.05)
  log_z = suppressMessages(ilike::IS(ilike::compile(c(g, f)), number_of_importance_points = 5000, seed = 1))
  expect_lt(abs(as.numeric(log_z)), 0.05)
})

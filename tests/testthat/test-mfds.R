# MFDS (Huang, Huang, Reich & Stuart, arXiv-2204.04386; dev/plan.md 3.16): for
# linear-Gaussian problems the ensemble converges to the posterior.

mfds_model = c("/***data***/",
               "Data set_data() { return Data(\"y\", 1.0); }", "",
               "/***simulate_data_model***/",
               "Data simulate_data_model(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ return Data(\"y\", rnorm(rng, parameters[\"theta\"][0], 1.0)); }", "",
               "/***data_variable***/",
               "std::string data_variable() { return \"y\"; }", "")

mfds_run = function(lines, iterations = 15, members = 2000, ...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(lines, mfds_model), f)
  name = basename(tempfile("mfds_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  ilike::MFDS(compile_old(f), results_name = name, number_of_ensemble_members = members,
              number_of_iterations = iterations, seed = 1, ...)
  o = ilike::load_enk_output(name)
  o[o$Target == max(o$Target), ]
}

test_that("MFDS converges to the posterior of a conjugate model, with either update", {
  skip_on_cran()
  # theta ~ N(0,1), y = 1 ~ N(theta,1): the posterior is N(0.5, 0.5)
  for (shifter in c("", "/***enk_shifter,ilike::adjustment()***/"))
  {
    final = mfds_run(c("/***prior,ilike::norm(theta,0,1)***/", "", shifter, ""))
    expect_equal(length(unique(final$Particle)), 2000)
    expect_equal(mean(final$Value), 0.5, tolerance = 0.1)
    expect_equal(var(final$Value), 0.5, tolerance = 0.1)
  }
})

test_that("MFDS refuses models and settings it cannot use", {
  skip_on_cran()
  expect_error(mfds_run("/***prior,ilike::gamma(theta,1,1)***/", iterations = 2, members = 10),
               "MFDS requires a Gaussian prior")
  expect_error(mfds_run(c("/***prior,ilike::norm(theta,0,1)***/", "/***enk_shifter,ilike::sqrt()***/"),
                        iterations = 2, members = 10),
               "ilike::sqrt is not available for MFDS")
  expect_error(mfds_run("/***prior,ilike::norm(theta,0,1)***/", iterations = 2, members = 10, delta_t = 1),
               "delta_t must be a number between 0 and 1")
})

# MFDS from the ilike language (dev/plan.md 3.16): a simulator alone (sbi
# without a method), likelihoods from model statements and Gaussian data
# models, Gaussian and log-normal priors, and a transformation of the user's.

# (noise = "estimated": these compare a model's generated simulator with others)
mfds_language = function(lines, members = 2000, iterations = 15, noise = "estimated")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(lines), f)
  name = basename(tempfile("mfds_language_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  ilike::MFDS(compile_old(f), results_name = name, number_of_ensemble_members = members,
              number_of_iterations = iterations, seed = 1, noise = noise)
  o = ilike::load_enk_output(name)
  o[o$Target == max(o$Target), ]
}

lognormal_simulator = c("cpp {",
  "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
  "{",
  "  arma::colvec y(3);",
  "  for (int i = 0; i < 3; ++i) y[i] = rnorm(rng, std::log(parameters[\"theta\"][0]), 1.0);",
  "  return Data(\"y\", y);",
  "}",
  "Parameters to_positive(const Parameters &parameters) { return Parameters(\"theta\", arma::exp(parameters[\"theta\"])); }",
  "}")

test_that("MFDS runs from the language: a simulator alone, statements, Gaussian data models", {
  skip_on_cran()
  y = c(0.3, 1.4, 0.9)
  # theta ~ N(0, 1), y_i ~ N(theta, 1): the posterior is N(sum(y)/4, 1/4)
  statements = mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                               "model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ norm(theta, 1) }"))
  expect_equal(mean(statements$Value), sum(y)/4, tolerance = 0.05)
  expect_equal(var(statements$Value), 1/4, tolerance = 0.1)
  # the same model with its likelihood as a simulator alone
  simulator = mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                              "model { theta ~ norm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }",
                              "cpp {", "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
                              "{ arma::colvec y(3); for (int i = 0; i < 3; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0);",
                              "  return Data(\"y\", y); }", "}"))
  expect_identical(simulator$Value, statements$Value)
  # a linear-Gaussian data model with a correlated prior
  linear = mfds_language(c("data { y = [1.0, -0.5] }", "model {",
                           "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
                           "  factor obs = linear_gaussian(data = y, state = theta, matrix = [[1, 0.5], [0, 1]], covariance = [[0.5, 0], [0, 0.8]])",
                           "}"), members = 4000, iterations = 20)
  P0 = matrix(c(1, 0.3, 0.3, 1), 2); H = matrix(c(1, 0, 0.5, 1), 2); R = diag(c(0.5, 0.8))
  P = solve(solve(P0) + t(H) %*% solve(R) %*% H)
  m = P %*% t(H) %*% solve(R) %*% c(1, -0.5)
  expect_equal(as.numeric(tapply(linear$Value, linear$Dimension, mean)), as.numeric(m), tolerance = 0.1)
  # statements and a Gaussian data model together
  joint = mfds_language(c("data { y = [0.3, 1.4, 0.9]; z = 0.5 }", "model {", "  theta ~ norm(0, 1)",
                          "  for (i in 1:3) y[i] ~ norm(theta, 1)",
                          "  factor obs = linear_gaussian(data = z, state = theta, matrix = 2, covariance = 0.25)", "}"),
                        members = 4000, iterations = 20)
  precision = 1 + 3 + 4/0.25
  expect_equal(mean(joint$Value), (sum(y) + 2*0.5/0.25)/precision, tolerance = 0.05)
  expect_equal(var(joint$Value), 1/precision, tolerance = 0.1)
})

test_that("MFDS moves log-normal priors and the user's transformation on the Gaussian scale", {
  skip_on_cran()
  y = c(0.3, 1.4, 0.9)
  # theta ~ logN(0, 1), y_i ~ N(log theta, 1): log theta's posterior is N(sum(y)/4, 1/4)
  lognormal = mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                              "model { theta ~ lnorm(0, 1); for (i in 1:3) y[i] ~ norm(log(theta), 1) }"))
  expect_true(all(lognormal$Value > 0))
  expect_equal(mean(log(lognormal$Value)), sum(y)/4, tolerance = 0.05)
  expect_equal(var(log(lognormal$Value)), 1/4, tolerance = 0.1)
  # a simple log-normal prior with a simulator, and a normal prior with the
  # user's transformation exp: the same ensembles on the Gaussian scale
  simple = mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                           "model { theta ~ lnorm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }",
                           lognormal_simulator))
  expect_equal(simple$Value, lognormal$Value)
  transformed = mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                                "model { theta ~ norm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }",
                                lognormal_simulator,
                                "algorithm mfds { transform = cpp::to_positive }"))
  expect_equal(transformed$Value, lognormal$Value)
})

test_that("MFDS says why a model written in the language cannot be used", {
  skip_on_cran()
  expect_error(mfds_language(c("data { y = [0.3, 1.4, 0.9] }", "model {", "  mu ~ norm(0, 1)",
                               "  for (i in 1:3) theta[i] ~ norm(mu, 1)", "  for (i in 1:3) y[i] ~ norm(theta[i], 1)", "}"),
                             members = 10, iterations = 1, noise = "auto"),
               "the prior of theta depends on mu, so this is a hierarchical model")
  expect_error(mfds_language(c("model { theta ~ norm(0, 1); factor pot += -theta^2 }"), members = 10, iterations = 1),
               "the factor pot is made of \\+= terms")
  expect_error(mfds_language(c("data { y = [0.3, 1.4, 0.9] }",
                               "model { theta ~ lnorm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }",
                               lognormal_simulator, "algorithm mfds { transform = cpp::to_positive }"),
                             members = 10, iterations = 1),
               "the prior gives the Gaussian on the scale the ensemble moves on") # (ASCII only)
  # other algorithms ask for a method
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.3, 1.4, 0.9] }",
               "model { theta ~ norm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }",
               lognormal_simulator, "algorithm mcmc { move m = metropolis(norm_rw(theta, 1)); termination = iterations(10) }"), f)
  expect_error(ilike::MCMC(compile_old(f), results_name = "mfds_mcmc_refused", initial_values = list(list(theta = 1))),
               "is a simulator without a method")
  unlink("mfds_mcmc_refused", recursive = TRUE)
})

test_that("MFDS uses deterministic nodes in the prior and the likelihood", {
  skip_on_cran()
  # lang_model_nodes.ilike: alpha[k] ~ N(s[k], 1), y[k] ~ N(alpha[k] - m[k], 1),
  # m = 2 w, s = m + min(1, w): alpha[k]'s posterior is N((s + y + m)/2, 1/2)
  name = basename(tempfile("mfds_nodes_"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  ilike::MFDS(compile_old(system.file("extdata", "lang_model_nodes.ilike", package = "ilike")), results_name = name,
              number_of_ensemble_members = 4000, number_of_iterations = 20, seed = 1)
  o = ilike::load_enk_output(name)
  final = o[o$Target == max(o$Target), ]
  w = 1:3; m = 2 * w; s = m + pmin(1, w); y = c(0.5, 1.5, 2.5)
  expect_equal(as.numeric(tapply(final$Value, final$Dimension, mean)), (s + y + m)/2, tolerance = 0.05)
  expect_equal(as.numeric(tapply(final$Value, final$Dimension, var)), rep(0.5, 3), tolerance = 0.15)
})

# Known noise (dev/algorithms/kalman.md MK): the data's mean and noise
# covariance taken from the model, not estimated from the ensemble.

mfds_noise_run = function(lines, members, iterations = 40, ...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  name = basename(tempfile("mfds_noise_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  ilike::MFDS(compile_old(f), results_name = name, number_of_ensemble_members = members,
              number_of_iterations = iterations, seed = 1, ...)
  o = ilike::load_enk_output(name)
  o[o$Target == max(o$Target), ]
}

mfds_moments = function(o)
{
  m = matrix(o$Value[order(o$ParameterName, o$Dimension, o$Particle)], ncol = length(unique(paste(o$ParameterName, o$Dimension))))
  list(mean = colMeans(m), covariance = unname(cov(m)))
}

linear_known = c("data { y = [1.0, -0.5, 0.7] }", "model {",
                 "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
                 "  factor obs = linear_gaussian(data = y, state = theta, matrix = [[1, 0.5], [0, 1], [1, 1]], covariance = [[0.5, 0, 0], [0, 0.8, 0], [0, 0, 0.3]])",
                 "}")

test_that("MFDS with known noise gives a linear-Gaussian posterior exactly, from d + 1 members", {
  skip_on_cran()
  P0 = matrix(c(1, 0.3, 0.3, 1), 2); H = rbind(c(1, 0.5), c(0, 1), c(1, 1)); R = diag(c(0.5, 0.8, 0.3))
  P = solve(solve(P0) + t(H) %*% solve(R) %*% H)
  m = as.numeric(P %*% t(H) %*% solve(R) %*% c(1, -0.5, 0.7))
  for (members in c(3, 50))
  {
    expect_message(o <- mfds_noise_run(linear_known, members), "using adjustment\\(\\)")
    found = mfds_moments(o)
    expect_equal(found$mean, m, tolerance = 1e-6)
    expect_equal(found$covariance, P, tolerance = 1e-6)
  }
  # the same model as statements: the same ensemble
  statements = mfds_noise_run(c("data { y = [1.0, -0.5, 0.7] }", "model {",
                                "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
                                "  y[1] ~ norm(theta[1] + 0.5 * theta[2], sqrt(0.5))",
                                "  y[2] ~ norm(theta[2], sqrt(0.8))",
                                "  y[3] ~ norm(theta[1] + theta[2], sqrt(0.3))", "}"), 50)
  expect_equal(statements$Value, o$Value)
  # and with a function for the mean, and one for the covariance
  functions = mfds_noise_run(c("data { y = [1.0, -0.5, 0.7] }", "model {",
                               "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
                               "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::noise)", "}", "cpp {",
                               "Data h(const Parameters &parameters)", "{", "  arma::colvec t = parameters[\"theta\"];",
                               "  return Data(\"y\", arma::colvec({t[0] + 0.5*t[1], t[1], t[0] + t[1]}));", "}",
                               "arma::mat noise() { return arma::diagmat(arma::colvec({0.5, 0.8, 0.3})); }", "}"), 50)
  expect_equal(functions$Value, o$Value)
  # the stochastic update, up to Monte Carlo error
  stochastic = mfds_moments(mfds_noise_run(c(linear_known, "algorithm mfds { shifter = stochastic(); noise = known }"), 5000))
  expect_equal(stochastic$mean, m, tolerance = 0.1)
  expect_equal(diag(stochastic$covariance), diag(P), tolerance = 0.1)
})

test_that("MFDS with known noise: matrices of data, several data variables, log-normal priors and transformations", {
  skip_on_cran()
  # rows y[i, ] ~ N([a, a + b], S) and z ~ N(b, 2): a linear model
  S = matrix(c(1, 0.4, 0.4, 0.7), 2); y = rbind(c(0.2, 1.1), c(-0.3, 0.8), c(0.9, 1.9)); z = 0.4
  o = mfds_noise_run(c("data { y = [[0.2, 1.1], [-0.3, 0.8], [0.9, 1.9]]; z = 0.4 }", "model {",
                       "  a ~ norm(0, 1)", "  b ~ norm(0, 2)", "  s <- 2",
                       "  for (i in 1:3) y[i, ] ~ mvnorm([a, a + b], [[1, 0.4], [0.4, 0.7]])", "  z ~ norm(b, s)", "}"), 10)
  H = rbind(c(1, 0), c(1, 1)); Q = solve(S)
  P = solve(diag(c(1, 1/4)) + 3 * t(H) %*% Q %*% H + diag(c(0, 1/4)))
  m = as.numeric(P %*% (t(H) %*% Q %*% colSums(y) + c(0, z/4)))
  found = mfds_moments(o)
  expect_equal(found$mean, m, tolerance = 1e-6)
  expect_equal(found$covariance, P, tolerance = 1e-6)
  # log(theta) ~ N(0, 1), y_i ~ N(log(theta), 1): log(theta) | y ~ N(sum(y)/4, 1/4)
  y = c(0.3, 1.4, 0.9)
  lognormal = mfds_noise_run(readLines(system.file("extdata", "lang_mfds.ilike", package = "ilike")), 10)
  expect_equal(mean(log(lognormal$Value)), sum(y)/4, tolerance = 1e-6)
  expect_equal(var(log(lognormal$Value)), 1/4, tolerance = 1e-6)
  transformed = mfds_noise_run(c("data { y = [0.3, 1.4, 0.9] }",
                                 "model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ norm(log(theta), 1) }",
                                 "cpp { Parameters to_positive(const Parameters &parameters) { return Parameters(\"theta\", arma::exp(parameters[\"theta\"])); } }",
                                 "algorithm mfds { transform = cpp::to_positive }"), 10)
  expect_equal(transformed$Value, lognormal$Value)
})

test_that("MFDS with known noise and adjustment avoids the wide wrong answer at delta_t = 0.5", {
  skip_on_cran()
  # theta ~ N(0, 1), y = 1 ~ N(theta^3, 0.03): the posterior is near N(1, 0.01^2)
  o = mfds_noise_run(c("data { y = 1.0 }", "model { theta ~ norm(0, 1); y ~ norm(theta^3, 0.03) }"), 500)
  expect_equal(mean(o$Value), 1, tolerance = 0.01)
  expect_equal(sd(o$Value), 0.01, tolerance = 0.05)
})

test_that("MFDS: noise = known says why it is not available, and auto estimates the noise there", {
  skip_on_cran()
  y = "data { y = [0.3, 1.4, 0.9] }"
  known = function(model, ...) mfds_noise_run(c(y, model, "algorithm mfds { noise = known }"), 20, 2, ...)
  expect_error(known("model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ pois(exp(theta)) }"), "y has the distribution pois, not norm or mvnorm")
  expect_error(known("model { theta ~ norm(0, 1); s ~ lnorm(0, 1); for (i in 1:3) y[i] ~ norm(theta, s) }"), "the noise of y depends on s")
  expect_error(known("model { theta ~ norm(0, 1); y[1] ~ norm(0, 1); for (i in 2:3) y[i] ~ norm(theta * y[i - 1], 1) }"),
               "the distribution of y reads the data y")
  expect_error(known(c("model { theta ~ norm(0, 1); factor sim = sbi(simulate = cpp::simulate_y, data = y) }", lognormal_simulator)),
               "the likelihood is a simulator")
  expect_error(mfds_noise_run(linear_known, 20, 2, noise = "unknown"), "noise must be auto, known or estimated")
  expect_message(mfds_noise_run(c(y, "model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ pois(exp(theta)) }"), 200, 2),
                 "estimated from the ensemble, since y has the distribution pois")
})

test_that("MFDS stops, or gives a note, when there are too few members", {
  skip_on_cran()
  expect_error(mfds_noise_run(linear_known, 2, 2), "2 ensemble members are too few: more than 2 are needed \\(2 parameter values\\)")
  expect_message(mfds_noise_run(c(linear_known, "algorithm mfds { shifter = stochastic() }"), 9, 2), "9 ensemble members are few for 2 parameter values")
  expect_error(mfds_noise_run(linear_known, 5, 2, noise = "estimated"), "more than 5 are needed \\(2 parameter values \\+ 3 data values\\)")
  # sqrt(1 - (2 + 1 + 1.5*3)/19) = 0.78; 1 + 7.5/(1 - 0.95^2) = 77.9
  expect_message(mfds_noise_run(linear_known, 20, 2, noise = "estimated"), "a factor of about 0.78. About 78 members")
})

test_that("MFDS with the adjustment update settles on a nonlinear model (C2450)", {
  skip_on_cran()
  # y ~ N(a + b^2, 0.3): late iterations hardly move the members (before,
  # each iteration rotated them, and sd(a) went from 0.46 to 0.61)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.0 }", "model { a ~ norm(0, 1); b ~ norm(0, 1); y ~ norm(a + b^2, 0.3) }"), f)
  name = basename(tempfile("mfds_settles_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  ilike::MFDS(compile_old(f), results_name = name, number_of_ensemble_members = 200, number_of_iterations = 200, delta_t = 0.1, seed = 1)
  o = ilike::load_enk_output(name)
  iterations = sort(unique(o$Target))
  expect_equal(o$Value[o$Target == iterations[200]], o$Value[o$Target == iterations[150]], tolerance = 0.01)
})

test_that("MFDS and IENKI keep the shape of a matrix of parameters (C2560)", {
  skip_on_cran()
  # x[i, j] ~ N(0, 1), y[i, j] ~ N(x[i, j] + 0.5 x[1, 3], 0.5): linear, x 2 by 3
  f = tempfile(fileext = ".ilike")
  y = matrix(c(0.2, -0.3, 1.1, 0.8, -0.6, 0.4), 2)
  writeLines(c("data { y = [[0.2, 1.1, -0.6], [-0.3, 0.8, 0.4]] }", "model {",
               "  for (i in 1:2) for (j in 1:3) x[i, j] ~ norm(0, 1)",
               "  for (i in 1:2) for (j in 1:3) y[i, j] ~ norm(x[i, j] + 0.5 * x[1, 3], 0.5)", "}",
               "algorithm e { }"), f)
  H = diag(6)
  H[, 5] = H[, 5] + 0.5
  P = solve(diag(6) + t(H) %*% H/0.25)
  m = as.numeric(P %*% t(H) %*% as.numeric(y)/0.25)
  r = compile_old(f)
  name = basename(tempfile("mfds_matrix_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  moments = function() {
    o = ilike::load_enk_output(name)
    o = o[o$Target == max(o$Target), ]
    unlink(name, recursive = TRUE)
    mfds_moments(o)
  }
  # in one chunk of members, and in several
  for (grain in c(1000, 16))
  {
    ilike::MFDS(r, results_name = name, number_of_ensemble_members = 50, number_of_iterations = 40, seed = 1, grain_size = grain)
    known = moments()
    expect_equal(known$mean, m, tolerance = 1e-6)
    expect_equal(known$covariance, P, tolerance = 1e-6)
  }
  ilike::MFDS(r, results_name = name, number_of_ensemble_members = 5000, number_of_iterations = 20, seed = 1, noise = "estimated")
  expect_lt(max(abs(moments()$mean - m)), 0.05)
  # IENKI, in two steps: the second reads the members moved by the first
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(g), add = TRUE)
  writeLines(c("data { y = [[0.2, 1.1, -0.6], [-0.3, 0.8, 0.4]] }", "model {",
               "  for (i in 1:2) for (j in 1:3) x[i, j] ~ norm(0, 1)",
               "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::noise)", "}", "cpp {",
               "Data h(const Parameters &parameters) { arma::mat x = parameters[\"x\"]; return Data(\"y\", arma::mat(x + 0.5*x(0, 2))); }",
               "arma::mat noise() { return 0.25*arma::eye(6, 6); }", "}",
               "algorithm e { sequence = annealing(power, [0, 0.3, 1]) }"), g)
  suppressMessages(ilike::IENKI(compile_old(g), results_name = name, number_of_ensemble_members = 5000, seed = 1))
  expect_lt(max(abs(moments()$mean - m)), 0.05)
})

# The stopping rule (dev/algorithms/kalman.md MS): tolerance.

mfds_stop_run = function(lines, name, ...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  on.exit(unlink(f))
  unlink(name, recursive = TRUE)
  ilike::MFDS(compile_old(f), results_name = name, seed = 1, ...)
  o = ilike::load_enk_output(name)
  unlink(name, recursive = TRUE)
  o
}

test_that("MFDS with a tolerance stops when the ensemble has settled, and only then", {
  skip_on_cran()
  name = basename(tempfile("mfds_stop_"))
  P0 = matrix(c(1, 0.3, 0.3, 1), 2); H = rbind(c(1, 0.5), c(0, 1), c(1, 1)); R = diag(c(0.5, 0.8, 0.3))
  P = solve(solve(P0) + t(H) %*% solve(R) %*% H)
  m = as.numeric(P %*% t(H) %*% solve(R) %*% c(1, -0.5, 0.7))
  # the error left, in posterior standard deviations, is about the tolerance, whatever delta_t
  for (delta_t in c(0.1, 0.5)) for (tolerance in c(0.05, 0.001))
  {
    expect_message(o <- mfds_stop_run(linear_known, name, number_of_ensemble_members = 50, delta_t = delta_t, tolerance = tolerance), "the ensemble settled after [0-9]+ iterations")
    found = mfds_moments(o[o$Target == max(o$Target), ])
    error = max(sqrt(mean((found$mean - m)^2/diag(P))), max(abs(sqrt(diag(found$covariance)/diag(P)) - 1)))
    expect_lt(error, 2*tolerance)
    expect_gt(error, tolerance/100)
  }
  made = length(unique(o$Target))
  expect_lt(made, 30)
  # the ensembles are those of a run given that number of iterations
  fixed = mfds_stop_run(linear_known, name, number_of_ensemble_members = 50, delta_t = 0.5, number_of_iterations = made)
  expect_identical(o$Value, fixed$Value)
  # with neither argument, tolerance = 0.01
  neither = mfds_stop_run(linear_known, name, number_of_ensemble_members = 50)
  given = mfds_stop_run(c(linear_known, "algorithm mfds { tolerance = 0.01 }"), name, number_of_ensemble_members = 50)
  expect_identical(neither$Value, given$Value)
  # the most iterations reached first
  expect_warning(o <- mfds_stop_run(linear_known, name, number_of_ensemble_members = 50, delta_t = 0.1, tolerance = 0.01, number_of_iterations = 5),
                 "had not settled after 5 iterations")
  expect_equal(length(unique(o$Target)), 5)
})

test_that("MFDS refuses a tolerance for an ensemble that never settles", {
  skip_on_cran()
  name = basename(tempfile("mfds_no_stop_"))
  on.exit(unlink(name, recursive = TRUE))
  counts = c("data { y = [0, 1, 2] }", "model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ pois(exp(theta)) }")
  run = function(lines, ...) mfds_stop_run(lines, name, number_of_ensemble_members = 50, ...)
  stochastic = c(linear_known, "algorithm mfds { shifter = stochastic() }")
  expect_error(run(stochastic, tolerance = 0.01), "tolerance is not available here: the stochastic update")
  expect_error(run(stochastic), "number_of_iterations is needed.*the stochastic update")
  expect_error(run(linear_known, tolerance = 0.01, noise = "estimated"), "the noise covariance is estimated")
  expect_error(run(counts), "number_of_iterations is needed.*y has the distribution pois")
  expect_error(run(linear_known, tolerance = 0), "tolerance must be a positive number")
})

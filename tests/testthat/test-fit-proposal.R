# fit_proposal() (dev/algorithms/kalman.md MP): importance proposals fitted to
# the output of other algorithms.

fp_model = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

# in a folder of its own, removed afterwards
fp_here = function(code)
{
  folder = tempfile("fit_proposal_")
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  force(code)
}

# a ~ N(0, 1), log s ~ N(0, 1), y_i ~ N(a + log s, 0.3^2), z ~ N(a - log s, 0.5^2): linear in (a, log s)
fp_scales = c("data { y = [1.1, 0.8, 1.3]; z = 0.2 }", "model {", "  a ~ norm(0, 1)", "  s ~ lnorm(0, 1)",
              "  for (i in 1:3) y[i] ~ norm(a + log(s), 0.3)", "  z ~ norm(a - log(s), 0.5)", "}",
              "algorithm e { }", "algorithm chain { move m = metropolis(mvnorm_rw(a, 0.1)); move k = metropolis(norm_rw(s, 0.5)); termination = iterations(4000) }")
fp_scales_z = local({
  H = rbind(c(1, 1), c(1, 1), c(1, 1), c(1, -1)); y = c(1.1, 0.8, 1.3, 0.2)
  V = H %*% t(H) + diag(c(0.09, 0.09, 0.09, 0.25))
  -0.5*sum(y*solve(V, y)) - 0.5*log(det(2*pi*V))
})

test_that("a proposal fitted to MFDS, Laplace, MCMC and importance sampling output gives the evidence", {
  skip_on_cran()
  f = fp_model(fp_scales)
  on.exit(unlink(f))
  r = ilike::compile(f)
  fp_here(suppressMessages({
    is_with = function(q, ...) as.numeric(ilike::IS(r, algorithm = "e", results_name = "", number_of_importance_points = 20000, proposal = q, seed = 11, ...))
    ensemble = ilike::MFDS(r, algorithm = "e", results_name = "ensemble", number_of_ensemble_members = 100, number_of_iterations = 30, seed = 1)
    q = ilike::fit_proposal(ensemble)
    expect_s3_class(q, "ilike_fitted_proposal")
    expect_output(print(q), "t with 5 degrees of freedom.*10% of the points from the prior")
    expect_equal(is_with(q), fp_scales_z, tolerance = 0.02)
    # the options, and the scale: each is the same evidence
    for (other in list(ilike::fit_proposal(ensemble, prior_weight = 0), ilike::fit_proposal(ensemble, prior_weight = 0.5, df = 3),
                       ilike::fit_proposal(ensemble, df = Inf)))
      expect_equal(is_with(other), fp_scales_z, tolerance = 0.03)
    # (on the model's scale some points have s < 0: weight zero, with a warning)
    expect_warning(on_model_scale <- is_with(ilike::fit_proposal(ensemble, scale = "none")), "weight zero")
    expect_equal(on_model_scale, fp_scales_z, tolerance = 0.03)
    # the recipe's file gives the same as the compiled recipe
    expect_identical(as.numeric(ilike::IS(f, algorithm = "e", results_name = "", number_of_importance_points = 20000, proposal = q, seed = 11)), is_with(q))
    laplace = ilike::Laplace(r, algorithm = "e", initial_values = list(a = 0, s = 1), draws = 0)
    expect_equal(is_with(ilike::fit_proposal(laplace)), fp_scales_z, tolerance = 0.02)
    # (a posterior Gaussian on that scale: with df = Inf and no prior the weights are all equal, so the density is exact)
    expect_equal(is_with(ilike::fit_proposal(laplace, df = Inf, prior_weight = 0)), fp_scales_z, tolerance = 1e-6)
    ilike::MCMC(r, algorithm = "chain", results_name = "chain", initial_values = q$initial_values(2), seed = 2)
    chain = ilike::fit_proposal("chain", burn_in = 500)
    expect_equal(is_with(chain), fp_scales_z, tolerance = 0.02)
    expect_output(print(chain), "fitted to MCMC \\(7000 points\\)|fitted to MCMC \\(7002 points\\)")
    ilike::IS(r, algorithm = "e", results_name = "points", number_of_importance_points = 5000, seed = 3)
    expect_equal(is_with(ilike::fit_proposal("points")), fp_scales_z, tolerance = 0.02)
  }))
})

test_that("the prior part finds a mode that MFDS missed, and correct = TRUE uses it", {
  skip_on_cran()
  # theta ~ N(0, 1), y = 1.5 ~ N(theta^2, 0.3): modes near -1.2 and 1.2
  f = fp_model(c("data { y = 1.5 }", "model { theta ~ norm(0, 1); y ~ norm(theta^2, 0.3) }"))
  on.exit(unlink(f))
  r = ilike::compile(f)
  exact = log(integrate(function(t) dnorm(t)*dnorm(1.5, t^2, 0.3), -8, 8, subdivisions = 2000)$value)
  fp_here(suppressMessages({
    fit = ilike::MFDS(r, results_name = "fit", number_of_ensemble_members = 200, number_of_iterations = 100, delta_t = 0.1, seed = 1)
    final = ilike::load_enk_output("fit")
    final = final$Value[final$Target == max(final$Target)]
    expect_equal(abs(mean(final)), 1.2, tolerance = 0.05) # (one mode)
    without = ilike::IS(r, results_name = "", number_of_importance_points = 20000, proposal = ilike::fit_proposal(fit, prior_weight = 0), seed = 5)
    expect_equal(as.numeric(without), exact - log(2), tolerance = 0.02)
    corrected = ilike::MFDS(r, results_name = "corrected_fit", number_of_ensemble_members = 200, number_of_iterations = 100, delta_t = 0.1, seed = 1,
                            correct = TRUE, draws = 50000)
    expect_equal(as.numeric(attr(corrected, "importance_log_evidence")), exact, tolerance = 0.04)
    points = ilike::load_smc_output(file.path(corrected, "corrected"))
    points = points[points$ParameterName == "theta", ]
    expect_lt(abs(sum(exp(points$LogWeight)*(points$Value > 0))/sum(exp(points$LogWeight)) - 0.5), 0.1)
    # the ensembles are those of the run without the correction
    expect_identical(ilike::load_enk_output("corrected_fit")$Value, ilike::load_enk_output("fit")$Value)
  }))
})

test_that("SMC annealed from a fitted proposal, and matrices of parameters", {
  skip_on_cran()
  f = fp_model(c("data { y = [[0.2, 1.1], [-0.3, 0.8]] }", "model {", "  for (i in 1:2) for (j in 1:2) x[i, j] ~ norm(0, 1)",
                 "  for (i in 1:2) for (j in 1:2) y[i, j] ~ norm(x[i, j] + 0.5 * x[1, 1], 0.5)", "}",
                 "algorithm smc {", "  sequence = annealing(power, [0, 0.5, 1])", "  move m = metropolis(mvnorm_rw(x, [[0.1, 0, 0, 0], [0, 0.1, 0, 0], [0, 0, 0.1, 0], [0, 0, 0, 0.1]]))",
                 "  termination = iterations(3)", "}"))
  on.exit(unlink(f))
  r = ilike::compile(f)
  H = diag(4); H[, 1] = H[, 1] + 0.5; y = c(0.2, -0.3, 1.1, 0.8); V = H %*% t(H) + 0.25*diag(4)
  exact = -0.5*sum(y*solve(V, y)) - 0.5*log(det(2*pi*V))
  fp_here(suppressMessages({
    plain = r
    plain$algorithms = list()
    ilike::IS(plain, results_name = "points", number_of_importance_points = 5000, seed = 1)
    q = ilike::fit_proposal("points")
    expect_equal(as.numeric(ilike::IS(plain, results_name = "", number_of_importance_points = 20000, proposal = q, seed = 2)), exact, tolerance = 0.02)
    expect_equal(as.numeric(ilike::SMC_with_MCMC(r, algorithm = "smc", results_name = "", number_of_particles = 5000, proposal = q, seed = 2)), exact, tolerance = 0.03)
  }))
})

test_that("fit_proposal says what it cannot use", {
  skip_on_cran()
  expect_error(ilike::fit_proposal("no_such_folder"), "there is no folder")
  expect_error(ilike::fit_proposal(data.frame(a = 1)), "a folder of results")
  points = data.frame(ParameterName = "theta", Dimension = 1, Particle = 1:50, Value = qnorm((1:50 - 0.5)/50))
  expect_error(ilike::fit_proposal(points, prior_weight = 1), "less than 1")
  expect_error(ilike::fit_proposal(points, df = 0), "positive number, or Inf")
  expect_error(ilike::fit_proposal(points, burn_in = 5), "burn_in is for MCMC")
  f = fp_model(c("data { y = [0.3, 1.4, 0.9] }", "model { theta ~ norm(0, 1); for (i in 1:3) y[i] ~ norm(log(theta), 1) }",
                 "cpp { Parameters to_positive(const Parameters &parameters) { return Parameters(\"theta\", arma::exp(parameters[\"theta\"])); } }",
                 "algorithm own { transform = cpp::to_positive }", "algorithm e { }"))
  on.exit(unlink(f))
  r = ilike::compile(f)
  fp_here(suppressMessages({
    own = ilike::MFDS(r, algorithm = "own", results_name = "own", number_of_ensemble_members = 20, number_of_iterations = 2, seed = 1)
    expect_error(ilike::fit_proposal(own), "transform = cpp::f")
    expect_error(ilike::MFDS(r, algorithm = "own", results_name = "own2", number_of_ensemble_members = 20, number_of_iterations = 2, correct = TRUE), "not available with transform")
  }))
  is_points = function(p) suppressMessages(ilike::IS(r, algorithm = "e", results_name = "", number_of_importance_points = 10, proposal = p, seed = 1))
  other = points
  other$ParameterName = "phi"
  expect_error(is_points(ilike::fit_proposal(other)), "has no theta")
  expect_error(is_points(ilike::fit_proposal(points[1, ])), "too few|no value")
  two = rbind(points, transform(points, Dimension = 2))
  expect_error(is_points(ilike::fit_proposal(two)), "2 parameter values, but the model's 1")
  whole = points
  whole$Value = rep(0:4, 10)
  expect_error(is_points(ilike::fit_proposal(whole)), "look discrete")
})

test_that("fit_proposal refuses an improper prior as a part of the proposal", {
  skip_on_cran()
  f = fp_model(c("data { y = [0.3, 1.4, 0.9]; Q = [[1, -1, 0], [-1, 2, -1], [0, -1, 1]] }", "model { x ~ gmrf(Q, 1); for (i in 1:3) y[i] ~ norm(x[i], 1) }"))
  on.exit(unlink(f))
  r = ilike::compile(f)
  set.seed(1)
  points = data.frame(ParameterName = "x", Dimension = rep(1:3, each = 100), Particle = rep(1:100, 3), Value = rnorm(300, rep(c(0.5, 1, 1), each = 100), 0.7))
  is_points = function(...) suppressMessages(ilike::IS(r, results_name = "", number_of_importance_points = 20000, proposal = ilike::fit_proposal(points, ...), seed = 2))
  expect_error(is_points(), "is improper")
  expect_true(is.finite(as.numeric(is_points(prior_weight = 0))))
})

# Faults of the R functions found by the audit of what users can write: a file
# with several algorithm sections, columns that are not variables, a results
# folder elsewhere, and INLA's settings written in an algorithm section.

test_that("zero_variance and forward_backward take algorithm = for a file with several sections", {
  f = tempfile(fileext = ".ilike")
  directory = tempfile()
  dir.create(directory)
  on.exit(unlink(c(f, directory), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [0.3, 1.1, -0.4] }", "model {", "  mu ~ norm(0, 2)", "  for (i in 1:length(y)) y[i] ~ norm(mu, 1.37)", "}",
               "algorithm mcmc {", "  move m = metropolis(norm_rw(mu, 0.6))", "  termination = iterations(300)", "}",
               "algorithm other {", "  move m = metropolis(norm_rw(mu, 1.6))", "  termination = iterations(300)", "}"), f)
  recipe = ilike::compile(f)
  ilike::MCMC(recipe, algorithm = "mcmc", results_path = directory, results_name = "run", seed = 1)
  expect_error(ilike::zero_variance(file.path(directory, "run"), recipe = recipe), "several algorithms", fixed = TRUE)
  z = ilike::zero_variance(file.path(directory, "run"), recipe = recipe, algorithm = "mcmc")
  # the posterior is normal, so the first-degree control variate removes nearly all the variance of the mean
  exact = sum(c(0.3, 1.1, -0.4))/1.37^2/(3/1.37^2 + 1/4)
  expect_equal(z$ZeroVariance, exact, tolerance = 1e-6)
  expect_identical(ilike::zero_variance(file.path(directory, "run"), recipe = recipe, algorithm = "other")$ZeroVariance, z$ZeroVariance)

  folder = tempfile("finite_state_sections")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  extdata = system.file("extdata", package = "ilike")
  file.copy(file.path(extdata, c("lang_finite_state.ilike", "lang_finite_state_inner.ilike")), folder)
  one = suppressMessages(ilike::compile(file.path(folder, "lang_finite_state.ilike")))
  writeLines(c(readLines(file.path(folder, "lang_finite_state.ilike")), "algorithm second {", "  move m = metropolis(norm_rw(p, 0.1))",
               "  termination = iterations(10)", "}"), file.path(folder, "two.ilike"))
  two = suppressMessages(ilike::compile(file.path(folder, "two.ilike")))
  expect_error(ilike::forward_backward(two, parameters = list(p = 0.3)), "several algorithms", fixed = TRUE)
  expect_equal(ilike::forward_backward(two, parameters = list(p = 0.3), algorithm = "second"), ilike::forward_backward(one, parameters = list(p = 0.3)))
})

test_that("ilike_pivot_longer keeps a step's subspace columns and refuses a Kalman filter's covariance columns", {
  wide = data.frame(Target = c(1, 1), Iteration = c(1, 1), Particle = 1:2, LogWeight = log(c(0.4, 0.6)), SubspaceK_s = c(2, 2), SubspaceESS_s = c(1.5, 1.5),
                    theta_1 = c(0.1, 0.2), theta_2 = c(-1, -2))
  long = ilike::ilike_pivot_longer(wide)
  expect_identical(nrow(long), 4L)
  expect_identical(long$ParameterName, rep("theta", 4))
  expect_identical(long$Dimension, c(1L, 2L, 1L, 2L))
  expect_identical(long$Value, c(0.1, -1, 0.2, -2))
  expect_identical(long$SubspaceK_s, rep(2, 4))
  kalman = data.frame(Target = 1, Particle = 1, LogWeight = 0, x_1 = 0.3, Covariance_x_1_x_1 = 0.5)
  expect_error(ilike::ilike_pivot_longer(kalman), "covariance columns of a Kalman filter (Covariance_x_1_x_1", fixed = TRUE)
})

test_that("INLA's own settings may be written in the algorithm section", {
  skip_on_cran() # two runs of INLA
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(system.file("extdata", "lang_inla.ilike", package = "ilike"))
  last = max(which(lines == "}"))
  writeLines(c(lines[seq_len(last - 1)], "  step = 0.5", "  theta_derivatives = \"differences\"", "}"), f)
  start = list(s = 0.2, mu = 0)
  in_section = suppressMessages(ilike::INLA(f, initial_values = start))
  in_call = suppressMessages(ilike::INLA(system.file("extdata", "lang_inla.ilike", package = "ilike"), initial_values = start, step = 0.5, theta_derivatives = "differences"))
  expect_identical(in_section$log_evidence, in_call$log_evidence)
  expect_identical(nrow(in_section$theta), nrow(in_call$theta))
  default = suppressMessages(ilike::INLA(system.file("extdata", "lang_inla.ilike", package = "ilike"), initial_values = start, theta_derivatives = "differences"))
  expect_false(nrow(default$theta) == nrow(in_call$theta))
})

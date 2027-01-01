# Functions in other languages (dev/ilike-language.md, I5): r::, py::, jl::
# calls and code sections; and the test models converted from the old format.

foreign_ext = function(f) system.file("extdata", f, package = "ilike")

foreign_mcmc = function(recipe, name)
{
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  ilike::MCMC(recipe, results_name = name, initial_values = list(list("theta" = 1)), seed = 1)
  ilike::load_mcmc_output(name)$Value
}

test_that("R calls and an r section give the same runs as the old format's R expressions", {
  skip_on_cran()
  new = ilike::compile(foreign_ext("lang_rforms.ilike"))
  expect_true(new$uses_r_functions)
  expect_stored_chain(foreign_mcmc(new, "foreign_new"), 10000, c(0.37354618925766758, 0.55718951347974988, -0.27843909893029728, 1.31684170320749416),
                      1.4753483925896478, 9880.0600534410496)
})

test_that("Python functions imported from a file give the same value as in the old format", {
  skip_on_cran()
  skip_if_not(reticulate::py_available(initialize = TRUE) && reticulate::py_module_available("numpy"))
  truth = dlnorm(1.3, 0, 1, log = TRUE) + 3*dnorm(1, 1.3, 1, log = TRUE)
  expect_equal(ilike::evaluate_log(ilike::compile(foreign_ext("lang_python.ilike")), parameters = list(tau = 1.3)),
               truth, tolerance = 1e-8)
})

test_that("constants used in calls to other languages need values when compiling", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  writeLines(c("constants { real s }", "data { x = 1.0 }",
               "model {", "  prior p = density(log = r::dnorm(theta, 0, s, log = TRUE), simulate = r::list(theta = rnorm(1, 0, s)))",
               "  factor lik = r::dnorm(data$x, theta, 1, log = TRUE)", "}"), f)
  expect_error(ilike::compile(f), "The constant\\(s\\) s are used in a call to another language")
  recipe = ilike::compile(f, constants = list(s = 2))
  truth = dnorm(0.5, 0, 2, log = TRUE) + dnorm(1, 0.5, 1, log = TRUE)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0.5)), truth, tolerance = 1e-10)
})

test_that("the converted test models give the results of the old format's parser", {
  skip_on_cran()
  sets = list(list(c("test_gaussian_posterior.ilike", "test_m_proposal_norm_rw.ilike"), list(theta = 1),
                   10000, c(0.98909161124212441, 1.47761639923950328, 1.00093350871039632, 0.81414473616237892), 1.130767051796324, 9919.355693897156),
              list(c("test_gaussian_posterior_two_params.ilike", "test_gibbs_m_proposal.ilike"), list(theta1 = 1, theta2 = 1),
                   20000, c(0.98909161124212441, 1.48852478799737886, 0.51240872071301757, 1.30173601544936135), 0.43305920381315094, 20030.995345844512),
              list(c("test_rforms_gaussian_posterior.ilike", "test_rforms_mh_proposal.ilike"), list(theta = 1),
                   10000, c(0.37354618925766758, 0.55718951347974988, -0.27843909893029728, 1.31684170320749416), 1.4753483925896478, 9880.0600534410496))
  for (k in seq_along(sets))
  {
    s = sets[[k]]
    converted = suppressMessages(ilike::compile(foreign_ext(s[[1]])))
    name = paste0("via_converter_", k)
    ilike::MCMC(converted, results_name = name, initial_values = list(s[[2]]), seed = 1)
    expect_stored_chain(ilike::load_mcmc_output(name)$Value, s[[3]], s[[4]], s[[5]], s[[6]], label = paste(s[[1]], collapse = " + "))
    unlink(name, recursive = TRUE)
  }
})

test_that("calls to R may use names with \".\" and $ after the call; other names may not", {
  skip_on_cran()
  csv = tempfile(fileext = ".csv")
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(csv, f)), add = TRUE)
  utils::write.csv(data.frame(y = c(1.2, 0.4, 2.2)), csv, row.names = FALSE)
  path = normalizePath(csv, winslash = "/")
  write_model = function(data_line, prior = "mu ~ norm(0, 10)")
    writeLines(c(paste("data {", data_line, "}"), "model {", paste(" ", prior),
                 "  for (i in 1:3) y[i] ~ norm(mu, 1)", "}",
                 "algorithm mcmc { move m = metropolis(norm_rw(mu, 1)); termination = iterations(500) }"), f)
  chain = function(name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = name, initial_values = list(list(mu = 0)), seed = 1)
    ilike::load_mcmc_output(name)$Value
  }
  write_model("y = [1.2, 0.4, 2.2]")
  literal = chain("dotted_literal")
  write_model(paste("y = r::read.csv(\"", path, "\")$y", sep = ""))
  expect_identical(chain("dotted_csv"), literal)
  write_model(paste("y = r::as.numeric(read.csv(\"", path, "\")$y)", sep = ""))
  expect_identical(chain("dotted_numeric"), literal)

  write_model("y = [1.2, 0.4, 2.2]", "my.mu ~ norm(0, 10)")
  expect_error(ilike::compile(f), "\"my.mu\": names cannot contain \".\"")
  write_model("y = py::np.ones(3L)")
  expect_error(ilike::compile(f), "\"np.ones\": names cannot contain \".\"")
})

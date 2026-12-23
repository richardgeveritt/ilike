# Constants read by a file's C++ functions, as parameters["name"]: the values
# are in a table that the read-only lookup of Parameters uses for a name the
# parameters do not have, so every algorithm has them.

cpp_constant_file = function(sections = NULL, constants = "real s = 1", scale = "parameters[\"s\"][0]")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(if (!is.null(constants)) paste("constants {", constants, "}"), "data { y = 1 }", "model {", "  theta ~ norm(0, 1)",
               "  factor f = density(log = cpp::ll)", "}", "cpp {",
               "double ll(const Parameters &parameters, const Data &data)",
               paste0("{ return dnorm(data[\"y\"][0], parameters[\"theta\"][0], ", scale, "); }"), "}",
               "algorithm is { seed = 1 }",
               "algorithm s {", "  sequence = annealing(power, [0, 0.5, 1])", "  move m = metropolis(norm_rw(theta, 1))",
               "  termination = iterations(3)", "}", sections), f)
  f
}
quiet = function(x) suppressMessages(x)

test_that("a constant read by C++ is the default, the run's value, or the value given to compile()", {
  f = cpp_constant_file()
  r = quiet(ilike::compile(f))
  exact = function(s) dnorm(1, 0, sqrt(1 + s^2), log = TRUE)
  is = function(recipe, ...) as.numeric(quiet(ilike::IS(recipe, algorithm = "is", number_of_importance_points = 20000, seed = 1, ...)))
  expect_equal(is(r), exact(1), tolerance = 0.02)
  # (at run time: nothing is compiled again)
  expect_no_message(at_3 <- ilike::IS(r, algorithm = "is", number_of_importance_points = 20000, seed = 1,
                                      constants = list(s = 3)), message = "Compiling")
  expect_equal(as.numeric(at_3), exact(3), tolerance = 0.02)
  expect_equal(is(r), exact(1), tolerance = 0.02) # (the default again)
  expect_equal(is(quiet(ilike::compile(f, constants = list(s = 3)))), exact(3), tolerance = 0.02)
  # in SMC, flat or not, in parallel or not, with the estimator asked for
  smc = function(...) quiet(ilike::SMC_with_MCMC(r, algorithm = "s", number_of_particles = 5000, seed = 1, constants = list(s = 3), ...))
  one = smc()
  expect_equal(as.numeric(one), exact(3), tolerance = 0.05)
  expect_identical(as.numeric(smc(parallel = TRUE)), as.numeric(one))
  expect_equal(attr(smc(estimator = "path"), "estimator"), "path")
  # evaluate_log, and a held value in the parameters before the constant
  at = function(...) ilike::evaluate_log(r, algorithm = "is", ...)
  expect_equal(at(parameters = list(theta = 0.5)), dnorm(0.5, log = TRUE) + dnorm(1, 0.5, 1, log = TRUE))
  expect_equal(at(parameters = list(theta = 0.5), constants = list(s = 3)), dnorm(0.5, log = TRUE) + dnorm(1, 0.5, 3, log = TRUE))
  expect_equal(at(parameters = list(theta = 0.5, s = 2), constants = list(s = 3)), dnorm(0.5, log = TRUE) + dnorm(1, 0.5, 2, log = TRUE))
})

test_that("a run never reads another run's constants, and a constant without a value is named", {
  with_s = quiet(ilike::compile(cpp_constant_file()))
  without = quiet(ilike::compile(cpp_constant_file(constants = NULL)))
  invisible(ilike::evaluate_log(with_s, algorithm = "is", parameters = list(theta = 0)))
  expect_error(ilike::evaluate_log(without, algorithm = "is", parameters = list(theta = 0)), "variable 's' not found")
  missing = quiet(ilike::compile(cpp_constant_file(constants = "real s")))
  expect_error(ilike::evaluate_log(missing, algorithm = "is", parameters = list(theta = 0)), "The constant s is read by the file's C\\+\\+")
})

test_that("a constant is a proposal parameter of the user's C++ proposal", {
  f = cpp_constant_file(c("cpp {", "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters)",
                          "{ return Parameters(\"theta\", rnorm(rng, parameters[\"theta\"][0], proposal_parameters[\"sd\"][0])); }", "}",
                          "algorithm c {", "  move m = metropolis(cpp::step)", "  termination = iterations(200)", "}"),
                        constants = "real s = 1; real sd = 0.5")
  r = quiet(ilike::compile(f))
  on.exit(unlink("cpp_constant_mcmc", recursive = TRUE), add = TRUE)
  chain = function(...)
  {
    unlink("cpp_constant_mcmc", recursive = TRUE)
    quiet(ilike::MCMC(r, algorithm = "c", results_name = "cpp_constant_mcmc", initial_values = list(list(theta = 0)), seed = 1, ...))
    ilike::load_mcmc_output("cpp_constant_mcmc")$Value
  }
  at_2 = chain(constants = list(sd = 2))
  expect_false(identical(chain(), at_2))
  # read but not declared: the value is given for the run, or the lookup says it is missing
  text = readLines(f)
  writeLines(sub("; real sd = 0.5", "", text, fixed = TRUE), f)
  r = quiet(ilike::compile(f))
  expect_identical(chain(constants = list(sd = 2)), at_2)
  expect_error(chain(), "variable 'sd' not found")
  # a name nothing uses, and the arguments that constants replaced
  expect_warning(chain(constants = list(sd = 2, sdd = 1)), "constants: sdd is not used.*declared: s")
  expect_error(chain(model_parameter_list = list(s = 2)), "model_parameter_list is replaced by constants")
  expect_error(ilike::evaluate_log(r, algorithm = "is", parameters = list(theta = 0), fixed_parameter_list = list(s = 2)),
               "fixed_parameter_list is replaced by constants.*data section")
})

test_that("an outer variable overrides the constant of an imported file, which alone uses its value", {
  dir = tempfile("import"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  outer = c("import \"inner.ilike\" as inner", "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ norm(0, 1)",
            "  factor filter = pf(inner, 50)", "}", "algorithm is { seed = 1 }")
  value = function(constants)
  {
    writeLines(c(constants, inner), file.path(dir, "inner.ilike"))
    writeLines(outer, file.path(dir, "outer.ilike"))
    r = quiet(ilike::compile(file.path(dir, "outer.ilike")))
    ilike::evaluate_log(r, algorithm = "is", parameters = list(a = 0.7), seed = 1)
  }
  undeclared = value(NULL)
  expect_identical(value("constants { real a = 0.1 }"), undeclared)
  # the inner file alone: a at its default, or given for the run without a declaration
  writeLines(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "constants { real a = 0.7 }", inner), file.path(dir, "alone.ilike"))
  alone = quiet(ilike::compile(file.path(dir, "alone.ilike")))
  writeLines(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", inner), file.path(dir, "undeclared.ilike"))
  given = quiet(ilike::compile(file.path(dir, "undeclared.ilike")))
  expect_identical(as.numeric(ilike::PF(alone, number_of_particles = 50, seed = 1)),
                   as.numeric(ilike::PF(given, number_of_particles = 50, seed = 1, constants = list(a = 0.7))))
})

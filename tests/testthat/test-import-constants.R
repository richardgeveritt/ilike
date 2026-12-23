# A constant of an imported file with the name of a variable of the file that
# imports it: used in the imported file's statements, it is that variable (as
# a name declared nowhere is), and the constant's value when the file is run
# by itself.

import_quiet = function(x) suppressMessages(x)
import_inner = function(constants, prior = "norm(0, 1)", transition = "linear_gaussian(a, 0.5)", particles = "50", extra = NULL)
  c(if (!is.null(constants)) paste("constants {", constants, "}"), "model {", paste("  x ~", prior), paste("  transition x =", transition),
    "  factor obs = linear_gaussian(y, x, 1, 1)", "  time = ssm(i, 0, 2, t, 0, dt, 1, 1)", "}", extra,
    paste("algorithm filter { particles =", particles, "}"))
import_outer = function(inner, filter = "pf(inner)", variable = "  a ~ norm(0, 1)", extra = NULL)
{
  dir = tempfile("import"); dir.create(dir)
  writeLines(inner, file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c("import \"inner.ilike\" as inner", "data { y = [0.5, 1.0, 0.2] }", "model {", variable, paste("  factor f =", filter), "}", extra,
               "algorithm is { seed = 1 }", "algorithm c {", "  move m = metropolis(norm_rw(a, 0.5))", "  termination = iterations(50)", "}"), f)
  f
}
import_at = function(recipe, a) sapply(a, function(v) ilike::evaluate_log(recipe, algorithm = "is", parameters = list(a = v), seed = 1))

test_that("an importing file's variable replaces an imported file's constant in its statements", {
  expect_message(declared <- ilike::compile(import_outer(import_inner("real a = 0.6"))), "imported file inner, a is the variable")
  undeclared = import_quiet(ilike::compile(import_outer(import_inner(NULL))))
  at = c(-0.5, 0.3, 0.6)
  expect_identical(import_at(declared, at), import_at(undeclared, at))
  # the same chain, the filter run at each proposed value
  chain = function(r)
  {
    on.exit(unlink("import_chain", recursive = TRUE), add = TRUE)
    import_quiet(ilike::MCMC(r, algorithm = "c", results_name = "import_chain", initial_values = list(list(a = 0.1)), seed = 1))
    ilike::load_mcmc_output("import_chain")$Value
  }
  expect_identical(chain(declared), chain(undeclared))
  # no default is needed
  expect_identical(import_at(import_quiet(ilike::compile(import_outer(import_inner("real a")))), at), import_at(undeclared, at))
  # a variable whose prior is written in C++ is known only by its name there
  cpp_prior = import_quiet(ilike::compile(import_outer(import_inner("real a = 0.6"), variable = "  prior p = density(log = cpp::lp, simulate = cpp::sp)",
    extra = c("cpp {", "double lp(const Parameters &parameters) { return dnorm(parameters[\"a\"][0], 0.0, 1.0); }",
              "Parameters sp(RandomNumberGenerator &rng) { return Parameters(\"a\", rnorm(rng, 0.0, 1.0)); }", "}"))))
  expect_equal(import_at(cpp_prior, at), import_at(undeclared, at), tolerance = 1e-12)
})

test_that("the initial state's prior may read the importing file's variable", {
  # one observation, x0 ~ N(a, 1), y ~ N(x0, 1): log p(y | a) = log N(y; a, 2)
  inner = import_inner("real a = 0.6", prior = "norm(a, 1)", transition = "linear_gaussian(0.5, 0.5)", particles = "20000")
  inner = sub("ssm(i, 0, 2,", "ssm(i, 0, 0,", inner, fixed = TRUE)
  f = import_outer(inner)
  writeLines(sub("[0.5, 1.0, 0.2]", "[0.5]", readLines(f), fixed = TRUE), f)
  r = import_quiet(ilike::compile(f))
  at = c(-0.5, 0.6, 2)
  expect_equal(import_at(r, at) - dnorm(at, log = TRUE), dnorm(0.5, at, sqrt(2), log = TRUE), tolerance = 0.02)
})

test_that("a constant with no such variable keeps its own value, and a use that cannot vary is refused", {
  other = import_outer(import_inner("real a = 0.6"), variable = "  b ~ norm(0, 1)")
  r = import_quiet(ilike::compile(other))
  b = function(...) ilike::evaluate_log(r, algorithm = "is", parameters = list(b = 0), seed = 1, ...)
  same = import_quiet(ilike::compile(import_outer(import_inner(NULL, transition = "linear_gaussian(0.6, 0.5)"), variable = "  b ~ norm(0, 1)")))
  expect_identical(b(), ilike::evaluate_log(same, algorithm = "is", parameters = list(b = 0), seed = 1))
  expect_false(identical(b(), import_quiet(b(constants = list(inner = list(a = 0.1))))))
  # the number of particles cannot change during the run
  expect_error(import_quiet(ilike::compile(import_outer(import_inner("int a = 50", transition = "linear_gaussian(0.6, 0.5)", particles = "a")))),
               "a is the variable of the file that imports it.*a setting of its algorithm uses it")
  # nor can the Kalman filter's initial state
  expect_error(import_quiet(ilike::compile(import_outer(import_inner("real a = 0.6", prior = "norm(a, 1)"), filter = "kf(inner)"))),
               "the prior of the initial state reads it")
  # its transition can
  kf = function(constants) import_quiet(ilike::compile(import_outer(import_inner(constants), filter = "kf(inner)")))
  expect_identical(import_at(kf("real a = 0.6"), c(0.3, 0.9)), import_at(kf(NULL), c(0.3, 0.9)))
})

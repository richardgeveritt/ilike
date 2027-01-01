# What a model's C++ may use of ilike and of R, and what of it is handed over
# (inst/include/ilike_model_interface.h). Two compilations.

test_that("a model's own C++: errors and notes by ilike's functions and Rcpp's, and numbers in any vector", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("constants { real way = 0 }", "data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  factor f = density(log = cpp::ll)", "}",
               "algorithm a {", "  weights = cpp::shares", "  move one = metropolis(norm_rw(theta, 1))", "  move two = metropolis(norm_rw(theta, 2))", "  termination = iterations(20)", "}",
               "algorithm b {", "  weights = cpp::as_in_R", "  move one = metropolis(norm_rw(theta, 1))", "  move two = metropolis(norm_rw(theta, 2))", "  termination = iterations(20)", "}",
               # (functions with the names that the code around them might use)
               "algorithm c {", "  weights = cpp::table", "  move one = metropolis(cpp::f)", "  move two = metropolis(norm_rw(theta, 2))", "  termination = iterations(20)", "}",
               "cpp {", "std::vector<double> table() { return {0.5, 0.5}; }", "int stamp, into, name;",
               "Parameters f(RandomNumberGenerator &rng, const Parameters &parameters) { return Parameters(\"theta\", parameters[\"theta\"][0] + rnorm(rng, 0.0, 1.0)); }",
               "arma::colvec shares() { return {0.25, 0.75}; }", "NumericVector as_in_R() { return NumericVector::create(0.25, 0.75); }",
               "double ll(const Parameters &parameters, const Data &data) {", "  const double way = parameters[\"way\"][0];",
               "  if (way == 1) ilike::stop(\"stopped by 100% of ilike\");", "  if (way == 2) Rcpp::stop(\"stopped by Rcpp\");", "  if (way == 3) stop(\"stopped by %s\", \"Rcpp, plainly\");",
               "  if (way == 4) ilike::message(\"a note\");", "  return -0.5*std::pow(parameters[\"theta\"][0] - data[\"y\"][0], 2);", "}", "}"), f)
  r = ilike::compile(f)
  value = function(way) ilike::evaluate_log(r, algorithm = "a", parameters = list(theta = 0.5), index = matrix(2), constants = list(way = way))
  expect_equal(value(0), -0.125)
  expect_error(value(1), "stopped by 100% of ilike", fixed = TRUE)
  expect_error(value(2), "stopped by Rcpp", fixed = TRUE)
  expect_error(value(3), "stopped by Rcpp, plainly", fixed = TRUE)
  expect_message(expect_equal(value(4), -0.125), "a note", fixed = TRUE)
  chain = function(algorithm)
  {
    name = basename(tempfile("weights_"))
    on.exit(unlink(name, recursive = TRUE))
    ilike::MCMC(r, algorithm = algorithm, seed = 1, results_name = name, initial_values = list(list(theta = 0)))
    ilike::load_mcmc_output(name)$Value
  }
  expect_identical(chain("a"), chain("b"))
  expect_gt(length(unique(chain("c"))), 1)
})

test_that("a model whose C++ uses another package says so", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = function(start) c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  factor f = density(log = cpp::ll)", "}", "cpp {", start,
                            "double ll(const Parameters &parameters, const Data &data) { return dqrng::xoshiro256plus(1).operator()() > 0 ? 0.0 : 1.0; }", "}")
  writeLines(lines(character(0)), f)
  expect_error(ilike::compile(f), "// [[Rcpp::depends(dqrng)]] and #include <dqrng_generator.h>", fixed = TRUE)
  writeLines(sub("dqrng::xoshiro256plus", "other::thing", lines("// [[Rcpp::depends(ilike.no.such.package)]]"), fixed = TRUE), f)
  expect_error(ilike::compile(f), "needs the package ilike.no.such.package", fixed = TRUE)
  skip_if_not_installed("dqrng")
  writeLines(lines(c("// [[Rcpp::depends(dqrng)]]", "#include <dqrng_generator.h>")), f)
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(theta = 0), index = matrix(2)), 0)
})

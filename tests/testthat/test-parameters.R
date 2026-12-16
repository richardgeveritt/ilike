# The Parameters class seen from a user's C++ functions (inst/include/parameters.h).

test_that("scale * parameters and pow(parameters, k) leave the parameters unchanged", {
  # (2026-12-16) operator* wrote into a plain copy of its argument, whose
  # matrices are the argument's, so 2.0 * parameters doubled the caller's
  # parameters (a particle's, in a run); its result now has matrices of its own
  f = tempfile(fileext = ".ilike")
  writeLines(c("model {", "  theta ~ norm(0, 1)", "  factor scaled = cpp::scale_and_power", "  factor read = cpp::read_theta", "}",
               "cpp {",
               "double scale_and_power(const Parameters &parameters, const Data &data)",
               "{",
               "  Parameters doubled = 2.0 * parameters;",
               "  Parameters squared = pow(parameters, 2.0);",
               "  // the results are right, and writing into them leaves parameters alone",
               "  if (doubled[\"theta\"](0) != 2.0 * parameters[\"theta\"](0)) return -1e300;",
               "  if (squared[\"theta\"](0) != parameters[\"theta\"](0) * parameters[\"theta\"](0)) return -1e300;",
               "  doubled[\"theta\"](0) = 99.0;",
               "  squared[\"theta\"](0) = 99.0;",
               "  return 0.0;",
               "}",
               "double read_theta(const Parameters &parameters, const Data &data)",
               "{ return parameters[\"theta\"](0); }",
               "}"), f)
  recipe = ilike::compile(f)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0.5), index = c(2, 3)), 0.5)
})

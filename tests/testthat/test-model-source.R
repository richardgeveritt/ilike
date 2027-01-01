# From a model file to the C++ that is compiled (src/model_source.cpp): the check of the
# author's functions against the roles they are used in, and what is written.

model_of = function(use, cpp, more = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1 }", "model {", paste(" ", use), "  factor lik = cpp::log_likelihood", "}", more, "cpp {",
               "double log_likelihood(const Parameters &parameters, const Data &data) { return dnorm(data[\"y\"][0], parameters[\"theta\"][0], 1.0); }", cpp, "}"), f)
  f
}

test_that("a function is called in the form that its arguments' names tell", {
  form = ilike:::function_form
  expect_identical(form("evaluate_log_prior", "double f(const Parameters &parameters)"),
                   list(result = "double", arguments = "const Parameters &parameters", type = 0))
  arguments = c("RandomNumberGenerator &rng", "const Parameters &parameters", "const Parameters &proposal_parameters", "const Data &data")
  for (k in 1:4)
  {
    given = arguments[c(1, 2, if (k %in% c(2, 4)) 3, if (k > 2) 4)]
    expect_identical(form("simulate_m_proposal", paste0("Parameters f(", paste(given, collapse = ", "), ")")),
                     list(result = "Parameters", arguments = paste(given, collapse = ","), type = as.numeric(k)))
  }
  expect_identical(form("linear_gaussian_data_matrix", "arma::mat f()")$type, 1)
  expect_identical(form("linear_gaussian_data_matrix", "arma::mat f(const Parameters &parameters)")$type, 2)
  # as C++ may be written: other spaces, lines and comments
  expect_identical(form("simulate_m_proposal", "Parameters f( RandomNumberGenerator& rng,\n  const Parameters & parameters, // the point\n  /* the\n constants */ const Parameters& proposal_parameters,\n  const Data &data )")$type, 4)
  # what a role cannot have, and arguments of other types or in another order
  expect_error(form("evaluate_log_prior", "double f(const Parameters &parameters, const Data &data)"), "using variables from data not possible in a prior.", fixed = TRUE)
  expect_error(form("simulate_imh_proposal", "Parameters f(RandomNumberGenerator &rng, const Parameters &parameters)"),
               "parameters used, should this have been specified as simulate_mh_proposal?", fixed = TRUE)
  expect_error(form("simulate_mh_proposal", "Parameters f(RandomNumberGenerator &rng)"), "no parameters used, should this have been specified as simulate_imh_proposal?", fixed = TRUE)
  expect_error(form("evaluate_log_likelihood", "double f(const Data &data, const Parameters &parameters)"),
               "it has arguments (const Data &data, const Parameters &parameters), but a evaluate_log_likelihood function must have arguments (const Parameters &parameters, const Data &data)", fixed = TRUE)
  expect_error(form("evaluate_log_likelihood", "double f()"), "it has arguments (no arguments)", fixed = TRUE)
  expect_error(form("nothing", "double f()"), "block is of unknown type")
})

test_that("a model's functions are refused by name, before anything is compiled", {
  expect_error(compile(model_of("prior p = density(log = cpp::g)", "double g(const Parameters &parameters, const Data &data) { return 0.0; }")),
               "cpp::g (used as evaluate_log_prior): using variables from data not possible in a prior.", fixed = TRUE)
  expect_error(compile(model_of("prior p = density(log = cpp::g)", "double g(double theta) { return 0.0; }")),
               "cpp::g (used as evaluate_log_prior): it has arguments (double theta), but a evaluate_log_prior function must have arguments (const Parameters &parameters)", fixed = TRUE)
})

test_that("a constant used in statements is written with its exact value", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("constants { s = 1; vector m = [0, 0] }", "data { y = [0.5, 1.5] }", "model {", "  theta ~ norm(0, s)", "  for (i in 1:2) y[i] ~ norm(theta + m[i], 1)", "}"), f)
  lowered = ilike:::ilike_language_lower(paste(readLines(f), collapse = "\n"), f, NULL)
  values = c(1e5, -0.1, 1/3, 2^60, 2^-40, 12)
  text = ilike:::model_source(lowered, list(s = as.matrix(0.1), m = as.matrix(values)))$text
  written = regmatches(text, gregexpr("(?<=value\\([0-9]\\) = )[^;]+", text, perl = TRUE))[[1]]
  expect_equal(as.numeric(written)[order(as.numeric(written))]/sort(c(0.1, values)), rep(1, 7), tolerance = 1e-15) # (R's own reading may be wrong in the last digit)
  expect_error(ilike:::model_source(lowered, list(s = as.matrix(0.1))), "The constant m is used in the model statements, so its value is needed when compiling")
  expect_error(ilike:::model_source(lowered, list(s = as.matrix("a"), m = as.matrix(values))), "The constant s used in the model statements is not numeric")
})

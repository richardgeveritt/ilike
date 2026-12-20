# The parser of the ilike language (dev/ilike-language.md, I3a): the syntax
# tree of a file, and errors with file:line:column.

language_tree = function(text) ilike:::ilike_language_syntax_tree(text, "test.ilike", FALSE)

test_that("the ilike language is recognised, and old files are not", {
  # (0.0.3.3) no version line: a file is in the old format if it has
  # /***...***/ block lines, and in the language otherwise
  expect_true(ilike:::is_ilike_language_text("// a comment\n/* another */\nmodel { }"))
  expect_true(ilike:::is_ilike_language_text("model { }"))
  expect_true(ilike:::is_ilike_language_text(""))
  old = paste(readLines(system.file("extdata", "old_format", "test_gaussian_posterior.ilike", package = "ilike")), collapse = "\n")
  expect_false(ilike:::is_ilike_language_text(old))
})

test_that("sections, statements and expressions are read into the syntax tree", {
  text = paste(c(
    "import \"ssm.ilike\" as inner",
    "constants {",
    "  matrix Sigma0",
    "  real prior_sd = 10   // a default",
    "  vector[2] m0 = [0, 0]",
    "}",
    "parameters { real<lower=0> sigma; any tree }",
    "model {",
    "  theta ~ norm(0, prior_sd)",
    "  prior p = density(log = cpp::log_prior,",
    "                    simulate = cpp::simulate_prior)",
    "  factor lik = cpp::log_likelihood",
    "}",
    "cpp {",
    "  // a brace in a comment } and in strings \"}\" '}'",
    "  double f(const Parameters &parameters) { return 1.0; }",
    "}",
    "algorithm mcmc_rw {",
    "  move m1 = metropolis(mvnorm_rw(beta, cov = Sigma0), adapt = scaled_am(averaged))",
    "  sweep = deterministic(m1); termination = iterations(2.38^2 / 2)",
    "}"), collapse = "\n")
  tree = language_tree(text)
  expect_equal(sapply(tree$sections, function(s) s$section),
               c("import", "constants", "parameters", "model", "cpp", "algorithm"))
  expect_equal(tree$sections[[1]]$alias, "inner")

  constants = tree$sections[[2]]$statements
  expect_equal(sapply(constants, function(s) s$keyword), c("matrix", "real", "vector"))
  expect_equal(constants[[2]]$value$value, 10)
  expect_equal(constants[[3]]$type_arguments[[1]]$value, 2)
  expect_equal(constants[[3]]$value$expression, "vector")

  parameters = tree$sections[[3]]$statements
  expect_equal(parameters[[1]]$constraints$lower$value, 0)
  expect_equal(parameters[[2]]$keyword, "any")

  model = tree$sections[[4]]$statements
  expect_equal(sapply(model, function(s) s$operator), c("~", "=", "="))
  expect_equal(sapply(model, function(s) s$keyword), c("", "prior", "factor"))
  expect_equal(model[[1]]$value$`function`, "norm")
  expect_equal(names(model[[2]]$value$arguments), c("log", "simulate"))
  expect_equal(model[[2]]$value$arguments$log$namespace, "cpp")
  expect_equal(model[[3]]$line, 12)

  expect_match(tree$sections[[5]]$code, "double f\\(const Parameters &parameters\\) \\{ return 1.0; \\}")
  expect_match(tree$sections[[5]]$code, "'\\}'")

  algorithm = tree$sections[[6]]
  expect_equal(algorithm$name, "mcmc_rw")
  expect_equal(length(algorithm$statements), 3)
  expect_equal(names(algorithm$statements[[1]]$value$arguments), c("", "adapt"))
  expect_equal(algorithm$statements[[3]]$value$arguments[[1]]$operator, "/")
})

test_that("loops and deterministic statements are parsed (I4)", {
  tree = language_tree("model {\n  for (i in 1:n) {\n    mu[i] <- a + b * x[i]\n    y[i] ~ norm(mu[i], 1)\n  }\n  z<-1\n}")
  statements = tree$sections[[1]]$statements
  expect_equal(statements[[1]]$keyword, "for")
  expect_equal(statements[[1]]$index, "i")
  expect_equal(statements[[1]]$range$operator, ":")
  expect_equal(length(statements[[1]]$body), 2)
  expect_equal(statements[[1]]$body[[1]]$operator, "<-")
  expect_equal(statements[[1]]$body[[2]]$operator, "~")
  # "<-" only when the two characters are adjacent
  expect_equal(statements[[2]]$operator, "<-")
  expect_error(language_tree("model {\n  w < -1\n}"), "test.ilike:2:7: expected a constraint")
})

test_that("terms of a named factor are parsed", {
  tree = language_tree("model {\n  for (e in 1:n) factor ising += b * s[e]\n  factor one += 2\n}")
  statements = tree$sections[[1]]$statements
  term = statements[[1]]$body[[1]]
  expect_equal(term$keyword, "factor")
  expect_equal(term$target$name, "ising")
  expect_equal(term$operator, "+=")
  expect_equal(term$value$operator, "*")
  expect_equal(statements[[2]]$operator, "+=")
})

test_that("syntax errors give the file, line and column", {
  expect_error(language_tree("model { theta ~ norm(0, 1 }"), "test.ilike:1:27: expected \",\" or \"\\)\"")
  expect_error(language_tree("modle { }"), "test.ilike:1:1: unknown section \"modle\"")
  expect_error(language_tree("ilike 1.0\nmodel { }"), "test.ilike:1:1: the line \"ilike 1.0\" is no longer used")
  expect_error(language_tree("model {\n  for (i on 1:n) y[i] ~ norm(0, 1)\n}"), "test.ilike:2:10: expected \"in\" after the loop's index")
  expect_error(language_tree("model {\n  for (i in 1:n) {\n y[i] ~ norm(0, 1)\n"), "test.ilike:2:18: the loop's block has no closing brace")
  expect_error(language_tree("cpp { int f() { return 1; }\n"), "the cpp section has no closing brace")
  expect_error(language_tree("model { theta norm(0, 1) }"), "test.ilike:1:21: expected \"=\" or \"~\"|expected")
})

# (S2-a, engine.md item 17) sizes read at run time: length(y) in a likelihood's loop follows the data present
# when the model runs; a size used anywhere else is fixed when compiling, and a data override cannot change it
test_that("a likelihood's loop over length(y) follows the data at run time; fixed sizes cannot change", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0]", "       x = [1, 2, 3, 4] }", "model {", "  a ~ norm(0, 3)", "  b ~ norm(0, 3)",
               "  for (i in 1:length(y)) m[i] <- a + b * x[i]", "  for (i in 1:length(y)) y[i] ~ norm(m[i], 1)", "}"), f)
  recipe = ilike::compile(f)
  expect_null(recipe$fixed_sizes)
  p = list(a = 0.2, b = 0.5)
  value = function(r) ilike::evaluate_log(r, parameters = p, index = 2)
  expect_equal(value(recipe), sum(dnorm(c(0.3, 1.1, -0.4, 2.0), 0.2 + 0.5 * (1:4), 1, log = TRUE)), tolerance = 1e-12)
  # more and fewer observations than when compiling
  longer = recipe; longer$data_override = list(y = c(0.3, 1.1, -0.4, 2.0, 2.4, 3.1), x = 1:6)
  expect_equal(value(longer), sum(dnorm(c(0.3, 1.1, -0.4, 2.0, 2.4, 3.1), 0.2 + 0.5 * (1:6), 1, log = TRUE)), tolerance = 1e-12)
  shorter = recipe; shorter$data_override = list(y = 0.7, x = 2)
  expect_equal(value(shorter), dnorm(0.7, 1.2, 1, log = TRUE), tolerance = 1e-12)
  # its gradient too
  checked = ilike::check_gradient(longer, p)
  expect_true(all(checked$error < 1e-5))
  # a size that also sizes a parameter is fixed
  g = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4] }", "model {", "  for (i in 1:length(y)) theta[i] ~ norm(0, 1)",
               "  for (i in 1:length(y)) y[i] ~ norm(theta[i], 1)", "}"), g)
  fixed = ilike::compile(g)
  expect_identical(fixed$fixed_sizes, "y")
  fixed$data_override = list(y = c(1, 2))
  expect_error(ilike::evaluate_log(fixed, parameters = list(theta = c(0, 0, 0))), "same size")
  fixed$data_override = list(y = c(1, 2, 3)) # (the same size: allowed)
  expect_equal(ilike::evaluate_log(fixed, parameters = list(theta = c(0, 0, 0)), index = 2), sum(dnorm(1:3, 0, 1, log = TRUE)),
               tolerance = 1e-12)
})

# (state-space.md RS, left item) a loop over a number that reads the data to their end fixes their size: an
# override of another size is refused (it would be read only in part); a loop stopping before the end is a part
# chosen on purpose and does not
test_that("a loop over a number that reads data to their end refuses data of another size", {
  numbered = function(range, n = 4) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0] }", if (!is.null(n)) paste0("constants { n = ", n, " }"),
                 "model {", "  a ~ norm(0, 3)", paste0("  for (i in ", range, ") y[i] ~ norm(a, 1)"), "}"), f)
    ilike::compile(f)
  }
  value = function(r) ilike::evaluate_log(r, parameters = list(a = 0.2), index = 2)
  for (range in c("1:4", "1:n"))
  {
    r = numbered(range)
    expect_null(r$fixed_sizes)
    expect_identical(r$loop_sizes, "y")
    r$data_override = list(y = c(0.3, 1.1, -0.4, 2.0, 2.4))
    expect_error(value(r), "same size.*length\\(y\\)")
    r$data_override = list(y = c(1, 2, 3, 4)) # (the same size: allowed)
    expect_equal(value(r), sum(dnorm(1:4, 0.2, 1, log = TRUE)), tolerance = 1e-12)
  }
  # the first three only: a part chosen on purpose, which a longer override leaves as it is
  part = numbered("1:3")
  expect_null(part$loop_sizes)
  part$data_override = list(y = c(1, 2, 3, 4, 5))
  expect_equal(value(part), sum(dnorm(1:3, 0.2, 1, log = TRUE)), tolerance = 1e-12)
})

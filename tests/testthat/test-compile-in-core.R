# compile() as the core does it (src/compiled_recipe.cpp): what R gives it and gets back. (Imports: test-import-constants.R;
# constants given at a run: test-constants.R; functions in R: test-foreign.R; without R: core/run_compiler.cpp.)

test_that("a model file is described without compiling it", {
  text = paste(c("constants { real s = 2; integer n }", "data { y = [1, 2] }", "model {", "  theta ~ norm(0, s)", "  for (i in 1:2) y[i] ~ norm(theta, 1)",
                 "  factor l = r::f(theta)", "}", "algorithm one {", "  importance_points = 100", "}", "// between them",
                 "algorithm two { move m = metropolis(norm_rw(theta, 1)); termination = iterations(10) }"), collapse = "\n")
  d = ilike:::describe_model(text, "m.ilike")
  expect_identical(vapply(d$sections, function(s) s$name, ""), c("one", "two"))
  expect_identical(vapply(d$sections, function(s) s$entry, ""), c("IS", "MCMC"))
  expect_identical(vapply(d$constants, function(k) k$name, ""), c("s", "n"))
  expect_equal(d$constants[[1]]$value, 2)
  expect_null(d$constants[[2]]$value)
  expect_identical(d$variables, "theta")
  expect_identical(d$languages, "r")
})

test_that("values of constants: a data frame is a matrix, and errors of R arrive as they are", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("constants { vector m = [0, 0] }", "data { y = [0.5, 1.5] }", "model {", "  theta ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ norm(theta + m[i], 1)", "}"), f)
  recipe = ilike::compile(f, constants = list(m = data.frame(a = c(1, 2))))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(theta = 0)), dnorm(0, log = TRUE) + sum(dnorm(c(0.5, 1.5), 1:2, log = TRUE)))
  writeLines(c("import \"old.ilike\" as old", "model {", "  a ~ norm(0, 1)", "  factor f = pf(old, 10)", "}"), f)
  old = file.path(dirname(f), "old.ilike")
  on.exit(unlink(old), add = TRUE)
  writeLines("/***prior,ilike::norm(theta,0,1)***/", old)
  expect_error(ilike::compile(f), class = "ilike_old_format_error")
})

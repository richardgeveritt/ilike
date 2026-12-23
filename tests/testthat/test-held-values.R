# IS() with values held for the whole run (recipe$held_values, which
# path_sampling() and bridge_sampling() use for their prior draws): a held
# variable that the prior draws is refused, since the others would be drawn
# given another value of it. And data given by constants; constants fixed when
# compiling, compiled again.

held_file = function(model, constants = NULL, data = "data { y = 1 }")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(data, constants, "model {", model, "}", "algorithm is { seed = 1 }"), f)
  f
}
test_that("a held variable that the first draw makes too is refused by IS", {
  model = c("  mu ~ norm(0, 1)", "  theta ~ norm(mu, 1)", "  y ~ norm(theta, 1)")
  r = suppressMessages(ilike::compile(held_file(model)))
  r$held_values = list(mu = 3)
  expect_error(suppressMessages(ilike::IS(r, algorithm = "is", number_of_importance_points = 100, seed = 1)), "IS: a value is held for mu.*data section")
  # what the message says to do: mu as data (its density counts), and as a constant
  is = function(file) as.numeric(suppressMessages(ilike::IS(suppressMessages(ilike::compile(file)), algorithm = "is",
                                                            number_of_importance_points = 20000, seed = 1)))
  given_mu = dnorm(1, 3, sqrt(2), log = TRUE)
  expect_equal(is(held_file(model, data = "data { y = 1\n mu = 3 }")), given_mu + dnorm(3, 0, 1, log = TRUE), tolerance = 0.02)
  expect_equal(is(held_file(model[-1], constants = "constants { real mu = 3 }")), given_mu, tolerance = 0.02)
})

test_that("data may be given by constants, and a constant fixed when compiling is compiled again with a new value", {
  # y from a constant (whichever section is first), s in a model statement
  f = held_file(c("  theta ~ norm(0, 1)", "  y ~ norm(theta, s)"), data = "data { y = observed }",
                constants = "constants {\n real observed = 1\n real s = 1\n}")
  r = suppressMessages(ilike::compile(f))
  is = function(recipe, ...) as.numeric(suppressMessages(ilike::IS(recipe, algorithm = "is", number_of_importance_points = 20000, seed = 1, ...)))
  expect_equal(is(r), dnorm(1, 0, sqrt(2), log = TRUE), tolerance = 0.02)
  expect_message(ilike::IS(r, algorithm = "is", number_of_importance_points = 10, seed = 1, constants = list(observed = 3)),
                 "Compiling the model again with observed = 3")
  given = list(observed = 3, s = 2)
  x = is(r, constants = given)
  expect_equal(x, dnorm(3, 0, sqrt(5), log = TRUE), tolerance = 0.02)
  # the same as compiled with them, which later runs then use
  again = suppressMessages(ilike::compile(f, constants = given))
  expect_identical(is(again), x)
  expect_equal(again$constants$observed, 3)
  # data without a value
  expect_error(suppressMessages(ilike::compile(held_file(c("  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)"), data = "data { y = observed }",
                                                         constants = "constants { real observed }"))), "needed when compiling")
})

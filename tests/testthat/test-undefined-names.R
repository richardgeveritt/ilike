# A name that a model's statements read and the file does not define: a message
# when compiling, with the line, where the compiler can know; a stop at the run
# that says what to do. In a prior statement it is refused, as before.

undefined_file = function(statements, more = NULL, data = "y = 1.2")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste("data {", data, "}"), "model {", "  x ~ norm(0, 1)", statements, "}", more), f)
  f
}
undefined_messages = function(f)
{
  found = character(0)
  withCallingHandlers(ilike::compile(f), message = function(m) { found <<- c(found, conditionMessage(m)); invokeRestart("muffleMessage") })
  grep("is not defined in the file", found, value = TRUE)
}

test_that("an undefined name in a likelihood statement or a node gives one message, with its line", {
  for (case in list(list("  y ~ norm(xx, 1)", "xx"), list("  factor lik += -0.5 * log(2 * pi) - 0.5 * (y - x)^2 + log(pi)", "pi"),
                    list(c("  m <- x + xx", "  y ~ norm(m, 1)"), "xx")))
  {
    f = undefined_file(case[[1]])
    found = undefined_messages(f)
    expect_length(found, 1)
    expect_match(found, paste0("line 4: ", case[[2]], " is not defined in the file"), fixed = TRUE)
    unlink(f)
  }
  f = undefined_file("  y ~ norm(xx, 1)")
  r = suppressMessages(ilike::compile(f))
  expect_error(ilike::evaluate_log(r, parameters = list(x = 0.3)), "'xx' not found in Parameters. The model or its code reads it, but nothing gives it a value", fixed = TRUE)
  # a value given at the run is still taken
  expect_equal(ilike::evaluate_log(r, parameters = list(x = 0.3, xx = 0.5)), dnorm(0.3, log = TRUE) + dnorm(1.2, 0.5, log = TRUE), tolerance = 1e-12)
  unlink(f)
  f = undefined_file(c("  z ~ norm(xx, 1)", "  y ~ norm(z, 1)"))
  expect_error(ilike::compile(f), "depends on xx, which has no distribution", fixed = TRUE)
  unlink(f)
})

test_that("no message for a name that the file defines, or that may be defined where the compiler does not see", {
  none = list(
    constant = undefined_file("  y ~ norm(x + shift, 1)", "constants { shift = 0.2 }"),
    index = undefined_file("  for (i in 1:2) factor lik += -(y - x * i)^2"),
    # (set by the sequence of a move, or of an integral)
    move = undefined_file(c("  u ~ norm(x, 1)", "  y ~ abc_uniform(u, epsilon)"),
                          c("algorithm a {", "  move g = metropolis(norm_rw(u, 1))", "  move c = conditional_smc(u, particles = 5, sequence = parameter(epsilon, [Inf, 1]), kernel = g)", "}")),
    integral = undefined_file(c("  integrate u with smc(particles = 5, move = metropolis(norm_rw(u, 1)), sequence = parameter(epsilon, [Inf, 1]))",
                                "  u ~ norm(x, 1)", "  y ~ abc_uniform(u, epsilon)")),
    # (its statement goes into the sum; and no distribution at all, but a move)
    summed = undefined_file(c("  for (i in 1:2) m[i] ~ norm(0, 1)", "  for (i in 1:2) z[i] ~ categorical([0.3, 0.7])", "  for (i in 1:2) c[i] <- m[z[i]] + x",
                               "  for (i in 1:2) y[i] ~ norm(c[i], 1)", "  integrate z with enumeration"), data = "y = [1.2, 0.4]"),
    moved = undefined_file("  factor lik += -(y - v)^2", c("algorithm a {", "  move m = metropolis(norm_rw(v, 1))", "}")),
    sequence = undefined_file("  y ~ norm(x + s, 1)", c("algorithm a {", "  move m = metropolis(norm_rw(x, 1))", "  sequence = parameter(s, [2, 1, 0])", "}")))
  # the parameters drawn by a prior written in C++
  none$cpp = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.2 }", "model {", "  prior p = density(log = cpp::lp, simulate = cpp::sp)", "  y ~ norm(x + shift, 1)", "}", "cpp {",
               "double lp(const Parameters &p) { return dnorm(p[\"x\"][0], 0.0, 1.0) + dnorm(p[\"shift\"][0], 0.0, 1.0); }",
               "Parameters sp(RandomNumberGenerator &rng) { Parameters o; o[\"x\"] = rnorm(rng, 0.0, 1.0); o[\"shift\"] = rnorm(rng, 0.0, 1.0); return o; }", "}"), none$cpp)
  for (name in names(none))
  {
    expect_length(undefined_messages(none[[name]]), 0)
    unlink(none[[name]])
  }
})

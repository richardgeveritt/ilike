# Several models loaded in one R session: each keeps its own values between and
# within evaluations. On Linux, g++ would share the generated code's stores
# between all of them (model_compile_flags() in R/parse_ilike_model.R).

model_file <- function(...)
{
  file = tempfile(fileext = ".ilike")
  writeLines(c(...), file)
  file
}

test_that("models with kept nodes of the same names and other layouts do not use each other's storage", {
  data = c("data {", "  y = [0.3, -1, 0.5]", "  X = [[1, 2], [0.5, -1], [3, 0.2]]", "}")
  one = compile(model_file(data, "model {", "  tau ~ lnorm(0, 1)", "  for (k in 1:2) z[k] ~ norm(0, 1)", "  for (k in 1:2) s[k] <- tau * z[k]",
                           "  for (i in 1:3) y[i] ~ norm(X[i, ] %*% s, 1)", "}"))
  # (a, b and c come before s in the store)
  two = compile(model_file(data, "model {", "  tau ~ lnorm(0, 1)", "  for (k in 1:2) z[k] ~ norm(0, 1)", "  for (k in 1:2) a[k] <- tau + z[k]",
                           "  for (k in 1:2) b[k] <- tau * z[k]^2", "  for (k in 1:2) c[k] <- exp(z[k])", "  for (k in 1:2) s[k] <- a[k] - b[k]",
                           "  for (i in 1:3) y[i] ~ norm(X[i, ] %*% s + X[i, ] %*% a + X[i, ] %*% b + X[i, ] %*% c, 1)", "}"))
  X = rbind(c(1, 2), c(0.5, -1), c(3, 0.2))
  y = c(0.3, -1, 0.5)
  prior = function(p) dlnorm(p$tau, 0, 1, log = TRUE) + sum(dnorm(p$z, log = TRUE))
  exact_one = function(p) prior(p) + sum(dnorm(y, X %*% (p$tau*p$z), 1, log = TRUE))
  exact_two = function(p) prior(p) + sum(dnorm(y, X %*% (2*(p$tau + p$z) + exp(p$z)), 1, log = TRUE))
  for (p in list(list(tau = 0.8, z = c(0.4, -0.7)), list(tau = 1.7, z = c(-1.1, 0.2))))
  {
    expect_equal(evaluate_log(one, parameters = p), exact_one(p), tolerance = 1e-10)
    expect_equal(evaluate_log(two, parameters = p), exact_two(p), tolerance = 1e-10)
    expect_equal(evaluate_log(one, parameters = p), exact_one(p), tolerance = 1e-10)
    expect_lt(max(check_gradient(two, parameters = p)$error), 1e-5)
    expect_lt(max(check_gradient(one, parameters = p)$error), 1e-5)
  }
})

test_that("a differential equation's solution kept for one model is not used by another", {
  # (the same names, parameters and times; only the equation differs)
  equation = function(drift) compile(model_file("data {", "  ts = [0.5, 1, 2.5]", "  y = [1.2, 1.9, 3.4]", "}", "model {", "  r ~ lnorm(0, 1)",
    paste0("  z <- ode(drift = [", drift, "], initial = [0.7], times = ts)"), "  for (n in 1:3) y[n] ~ norm(z[n, 1], 0.5)", "}"))
  growth = equation("0.5 * r * z")
  decay = equation("-0.5 * r * z")
  exact = function(r, sign) dlnorm(r, 0, 1, log = TRUE) + sum(dnorm(c(1.2, 1.9, 3.4), 0.7*exp(sign*0.5*r*c(0.5, 1, 2.5)), 0.5, log = TRUE))
  p = list(r = 1.3)
  expect_equal(evaluate_log(growth, parameters = p), exact(1.3, 1), tolerance = 1e-5)
  expect_equal(evaluate_log(decay, parameters = p), exact(1.3, -1), tolerance = 1e-5)
  expect_equal(evaluate_log(growth, parameters = p), exact(1.3, 1), tolerance = 1e-5)
})

test_that("models are compiled so that each keeps its own storage, where the compiler shares it", {
  expect_identical(ilike:::model_compile_flags("Darwin"), character(0))
  expect_identical(ilike:::model_compile_flags("Windows"), character(0))
  # (a compiler that does not know the flag, as clang, is not given it)
  expect_identical(ilike:::model_compile_flags("Linux", compiler = "false"), character(0))
  skip_on_os(c("windows"))
  expect_identical(ilike:::model_compile_flags("Linux", compiler = "true"), "-fno-gnu-unique")
})

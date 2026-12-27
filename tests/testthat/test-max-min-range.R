# max(k in a:b, expression) and min(k in a:b, expression): the largest and
# smallest term over an index, with first and second derivatives.

extreme_model = function(lines, data = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(if (length(data) > 0) c("data {", data, "}"), "model {", lines, "}"), f)
  f
}

test_that("max and min over a range have the right values and gradients", {
  A = matrix(c(0.5, -1, 0.3, 1.2, 0.7, -0.4), 2, 3)
  f = extreme_model(c("  for (j in 1:4) x[j] ~ norm(0, 1)", "  s ~ halfnorm(1)",
                      "  top <- max(j in 1:4, x[j] * s)",                            # a node
                      "  for (i in 1:2) m[i] <- min(k in 1:3, A[i, k] * x[k + 1])",  # in a loop, an index from data beside a parameter
                      "  for (i in 1:2) y[i] ~ norm(top + m[i], 1 + max(j in 1:i, x[j]^2))", # a range that depends on the loop
                      "  factor f += -0.1 * max(i in 1:2, min(k in 1:3, A[i, k] + x[k] * x[i]))", # one in the other
                      "  factor g += -0.2 * (max(j in 1:4, y0[j]) - x[1])^2"),        # data only
                    c("  A = [[0.5, 0.3, 0.7], [-1, 1.2, -0.4]]", "  y = [0.4, -0.9]", "  y0 = [1, 3, -2, 2.5]"))
  on.exit(unlink(f), add = TRUE)
  recipe = ilike::compile(f)
  exact = function(p)
  {
    x = p$x; top = max(x * p$s); m = apply(A, 1, function(a) min(a * x[2:4]))
    log(2) + dnorm(p$s, log = TRUE) + sum(dnorm(x, log = TRUE)) + dnorm(0.4, top + m[1], 1 + x[1]^2, log = TRUE) +
      dnorm(-0.9, top + m[2], 1 + max(x[1:2]^2), log = TRUE) - 0.1 * max(sapply(1:2, function(i) min(A[i, ] + x[1:3] * x[i]))) - 0.2 * (3 - x[1])^2
  }
  set.seed(1)
  for (r in 1:8) # (points where different terms are chosen)
  {
    p = list(x = rnorm(4), s = abs(rnorm(1)) + 0.1)
    expect_equal(ilike::evaluate_log(recipe, parameters = p), exact(p), tolerance = 1e-12)
    d = ilike::check_gradient(recipe, p)
    expect_lt(max(d$error / pmax(1, abs(d$gradient))), 1e-5)
  }
})

test_that("equal terms, no terms and NaN", {
  f = extreme_model(c("  for (j in 1:3) x[j] ~ norm(0, 1)", "  factor f += max(j in 1:3, x[j]) - min(j in 1:3, 2 * x[j])"))
  g = extreme_model(c("  x ~ norm(0, 1)", "  factor f += ifelse(max(j in 1:0, x) < 0 && min(j in 1:0, x) > 0, 5, 7)"))
  h = extreme_model(c("  for (j in 1:3) x[j] ~ norm(0, 1)", "  factor f += max(j in 1:3, log(x[j]))"))
  on.exit(unlink(c(f, g, h)), add = TRUE)
  recipe = ilike::compile(f)
  p = list(x = c(0.5, 0.5, 0.5))
  expect_equal(ilike::evaluate_log(recipe, parameters = p), 3 * dnorm(0.5, log = TRUE) - 0.5, tolerance = 1e-12)
  # (the first of equal terms, for both)
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, p, "x")), c(-1.5, -0.5, -0.5), tolerance = 1e-12)
  # (-Inf and Inf, as R's max and min)
  expect_equal(ilike::evaluate_log(ilike::compile(g), parameters = list(x = 0.2)), dnorm(0.2, log = TRUE) + 5, tolerance = 1e-12)
  # (a NaN anywhere is the answer, not passed over)
  recipe = ilike::compile(h)
  for (j in 1:3) expect_true(is.nan(suppressWarnings(ilike::evaluate_log(recipe, parameters = list(x = replace(c(1, 2, 3), j, -1))))))
})

test_that("max and min over a range have second derivatives", {
  f = extreme_model(c("  for (j in 1:3) x[j] ~ norm(0, 1)", "  factor f += max(j in 1:3, x[j]^3) + min(j in 1:3, x[j] * x[1])"))
  on.exit(unlink(f), add = TRUE)
  recipe = ilike::compile(f)
  # (the largest cube is x[2]'s; the smallest product x[1] x[3])
  H = -diag(3); H[2, 2] = -1 + 6 * 1.4; H[1, 3] = H[3, 1] = 1
  expect_equal(ilike:::evaluate_hessian_log(recipe, list(x = c(0.6, 1.4, -0.7)), "x"), H, tolerance = 1e-12)
})

test_that("limits that are the largest and smallest of many are kept by nuts", {
  skip_on_cran()
  # b between max(-x) and min(1 - x), all x[j] in (0, 1): b + x[j] in (0, 1) for every j
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "max_min_range"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  for (j in 1:3) x[j] ~ unif(0, 1)", "  b ~ flat(max(j in 1:3, -x[j]), min(j in 1:3, 1 - x[j]))", "}",
               "algorithm mcmc {", "  move m = nuts([x, b], step = 0.3, adapt = dual_averaging(until = iterations(500)))",
               "  termination = iterations(10500)", "}"), f)
  recipe = ilike::compile(f)
  ilike::MCMC(recipe, results_name = "max_min_range", seed = 1, initial_values = list(list(x = c(0.2, 0.5, 0.6), b = 0.1)))
  o = ilike::load_mcmc_output("max_min_range", wide = TRUE); o = o[o$Iteration > 500, ]
  x = as.matrix(o[, grep("^x", names(o))])
  expect_true(all(x + o$b > 0) && all(x + o$b < 1))
  # (x's density is proportional to the length of b's interval, 1 - R with R the range of x; b is symmetric about 0)
  set.seed(1)
  u = matrix(runif(3e6), ncol = 3); r = pmax(u[, 1], u[, 2], u[, 3]) - pmin(u[, 1], u[, 2], u[, 3]); w = 1 - r
  R = apply(x, 1, max) - apply(x, 1, min)
  expect_equal(mean(R), sum(w * r) / sum(w), tolerance = 0.03)
  expect_equal(mean(o$b), 0, tolerance = 0.02)
})

test_that("max and min over a range are refused where they cannot be used", {
  check = function(statement, message)
  {
    f = extreme_model(c("  for (i in 1:2) x[i] ~ norm(0, 1)", "  m ~ unif(1, 2)", statement), "  y = [1, 2]; n = 2")
    on.exit(unlink(f))
    expect_error(ilike::compile(f), message, fixed = TRUE)
  }
  check("  for (i in 1:2) y[i] ~ norm(max(k in 1:m, x[k]), 1)", "max's range depends on the parameter m")
  check("  for (i in 1:2) y[i] ~ norm(min(i in 1:n, x[i]), 1)", "min's index i is already the name of a loop index")
  check("  factor f += max(k in y, x[k])", "max's range is a:b, as in max(k in 1:n, x[k]).")
  check("  factor f += max(x)", "max takes two arguments, max(a, b), or a range, max(k in 1:n, x[k]).")
  # (a mean that is a maximum is not linear in x, so not conjugate)
  f = extreme_model(c("  for (i in 1:2) x[i] ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ norm(max(k in 1:2, x[k]), 1)"), "  y = [1, 2]")
  on.exit(unlink(f), add = TRUE)
  cat("algorithm mcmc {\n  move a = gibbs(x)\n  termination = iterations(10)\n}\n", file = f, append = TRUE)
  expect_error(ilike::compile(f), "max(…) of terms depending on x", fixed = TRUE)
})

test_that("write_model writes max and min over a range", {
  f = extreme_model(c("  for (j in 1:3) x[j] ~ norm(0, 1)", "  a <- 2 * max(j in 1:3, x[j] + 1) + min(j in 1:3, x[j])", "  y ~ norm(a, 1)"), "  y = 1")
  on.exit(unlink(f), add = TRUE)
  text = ilike::write_model(f, format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "2 \\, \\max_{j = 1, 2, 3} \\left\\{x_{j} + 1\\right\\} + \\min_{j = 1, 2, 3} \\left\\{x_{j}\\right\\}", fixed = TRUE)
})

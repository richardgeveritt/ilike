# The matrix and the covariance of linear_gaussian(...) as functions of the file, one of which takes the parameters
# and the other no arguments: both used to be called without arguments, which stopped R or gave wrong values.

test_that("functions with and without arguments can be used together", {
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  y = c(0.9, 0.2, -0.6, 0.4)
  # the log evidence at a = 0.65, h = 1.3: x_1 ~ N(0, 1), x_t = a x_{t - 1} + N(0, 0.5), y_t ~ N(h x_t, 0.16)
  m = 0; P = 1; exact = 0
  for (t in 1:4)
  {
    if (t > 1) { m = 0.65 * m; P = 0.65^2 * P + 0.5 }
    S = 1.3^2 * P + 0.16
    exact = exact + dnorm(y[t], 1.3 * m, sqrt(S), log = TRUE)
    K = 1.3 * P / S
    m = m + K * (y[t] - 1.3 * m)
    P = P - K^2 * S
  }
  with = "const Parameters &parameters"
  for (case in list(c(with, "", with, ""), c("", with, "", with)))
  {
    of = function(i, name, free, fixed) paste0("arma::mat ", name, "(", case[i], ") { arma::mat m(1, 1); m(0, 0) = ", if (nzchar(case[i])) free else fixed, "; return m; }")
    writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::A, covariance = cpp::Q)", "  factor obs = linear_gaussian(y, x, matrix = cpp::H, covariance = cpp::V)",
                 "  time = ssm(i, 0, 3, t, 0, dt, 1, 1)", "}", "cpp {", of(1, "A", "parameters[\"a\"][0]", "0.65"), of(2, "Q", "parameters[\"a\"][0] - 0.15", "0.5"),
                 of(3, "H", "2.0*parameters[\"a\"][0]", "1.3"), of(4, "V", "parameters[\"a\"][0] - 0.49", "0.16"), "}"), "inner.ilike")
    writeLines(c("import \"inner.ilike\" as inner", "data { y = [0.9, 0.2, -0.6, 0.4] }", "model {", "  a ~ unif(0, 1)", "  factor f = kf(inner)", "}", "algorithm g { seed = 1 }"), "outer.ilike")
    expect_equal(suppressMessages(ilike::evaluate_log("outer.ilike", parameters = list(a = 0.65))), exact, tolerance = 1e-8)
    text = ilike::write_algorithm(IS("outer.ilike", number_of_importance_points = 5), format = "markdown")
    expect_match(text, "$Q$: the value of the function `Q`", fixed = TRUE)
  }
})

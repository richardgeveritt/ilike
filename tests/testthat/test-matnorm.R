# The matrix normal distribution of model statements, Y ~ matnorm(M, U, V, v):
# rows with covariance U, columns with V, and noise of variance v

matnorm_file <- function(...)
{
  file = tempfile(fileext = ".ilike")
  writeLines(c("data { Y = [[0.3, -0.5], [1.1, 0.2], [0.9, -1.2]]\n  B = [[0.1, 0.2], [0, 0.3], [-0.1, 0.4]]\n  R = [[1, 0.5, 0.2], [0.5, 2, 0.1], [0.2, 0.1, 1.5]] }", "model {", ..., "}"), file)
  file
}
dense <- function(Y, M, U, V, v)
{
  K = kronecker(V, U) + v*diag(length(Y))
  r = as.vector(Y - M)
  -0.5*sum(r*solve(K, r)) - 0.5*as.numeric(determinant(K)$modulus) - 0.5*length(Y)*log(2*pi)
}
Y = matrix(c(0.3, 1.1, 0.9, -0.5, 0.2, -1.2), 3)
B = matrix(c(0.1, 0, -0.1, 0.2, 0.3, 0.4), 3)
R = matrix(c(1, 0.5, 0.2, 0.5, 2, 0.1, 0.2, 0.1, 1.5), 3)

test_that("matnorm has the density of the vector normal with the Kronecker covariance, and its gradients in every argument", {
  recipe = compile(matnorm_file("  a ~ lnorm(0, 1)", "  s ~ lnorm(0, 1)", "  m ~ norm(0, 1)", "  W ~ wishart(4, [[1, 0], [0, 1]])",
                                "  for (i in 1:3) for (j in 1:3) U[i, j] <- a * R[i, j]", "  for (i in 1:3) for (j in 1:2) M[i, j] <- m * B[i, j]", "  Y ~ matnorm(M, U, W, s)"))
  p = list(a = 0.8, s = 0.3, m = 1.4, W = matrix(c(1.2, 0.4, 0.4, 0.9), 2))
  prior = dlnorm(0.8, log = TRUE) + dlnorm(0.3, log = TRUE) + dnorm(1.4, log = TRUE)
  other = evaluate_log(compile(matnorm_file("  W ~ wishart(4, [[1, 0], [0, 1]])", "  Y[1, 1] ~ norm(0, 1)")), parameters = p["W"]) - dnorm(0.3, log = TRUE)
  expect_equal(evaluate_log(recipe, parameters = p), dense(Y, 1.4*B, 0.8*R, p$W, 0.3) + prior + other, tolerance = 1e-10)
  expect_lt(max(check_gradient(recipe, parameters = p, variables = c("a", "s", "m"))$error), 1e-6)
  # (a symmetric matrix: its two elements together)
  g = ilike:::evaluate_gradient_log(recipe, p, "W")
  up = down = p; h = 1e-5
  up$W[1, 2] = up$W[2, 1] = 0.4 + h; down$W[1, 2] = down$W[2, 1] = 0.4 - h
  expect_equal(g[1, 2] + g[2, 1], (evaluate_log(recipe, parameters = up) - evaluate_log(recipe, parameters = down))/(2*h), tolerance = 1e-6)
  # without noise, a mean that is one number, and a covariance that is not one
  none = compile(matnorm_file("  k ~ lnorm(0, 1)", "  m ~ norm(0, 1)", "  for (i in 1:2) for (j in 1:2) V[i, j] <- ifelse(i == j, 1, k)", "  Y ~ matnorm(m, R, V)"))
  expect_equal(evaluate_log(none, parameters = list(k = 0.5, m = 0.2)), dense(Y, 0.2, R, matrix(c(1, 0.5, 0.5, 1), 2), 0) + dlnorm(0.5, log = TRUE) + dnorm(0.2, log = TRUE), tolerance = 1e-10)
  expect_lt(max(check_gradient(none, parameters = list(k = 0.5, m = 0.2))$error), 1e-6)
  expect_identical(evaluate_log(none, parameters = list(k = 1.5, m = 0.2)), -Inf)
})

test_that("a matrix parameter with a matnorm prior is drawn, moved and written", {
  skip_on_cran()
  file = matnorm_file("  X ~ matnorm(B, R, [[1, 0.6], [0.6, 2]], 0.5)", "  Y[1, 1] ~ norm(X[1, 1], 100)")
  expect_match(paste(write_model(file), collapse = "\n"), "X &\\sim \\mathcal{MN}\\left(B, R, ", fixed = TRUE)
  writeLines(c(readLines(file), "algorithm is { importance_points = 20000 }", "algorithm hmc { move m = nuts(X, step = 0.3, adapt = dual_averaging(until = iterations(500)))\n termination = iterations(6000) }"), file)
  directory = withr::local_tempdir()
  K = kronecker(matrix(c(1, 0.6, 0.6, 2), 2), R) + 0.5*diag(6)
  draws = function(o) matrix(o$Value[order(o$Dimension)], ncol = 6)
  suppressMessages(IS(file, algorithm = "is", results_name = "is", results_path = directory, seed = 1))
  suppressMessages(MCMC(file, algorithm = "hmc", initial_values = list(list(X = B)), results_name = "hmc", results_path = directory, seed = 1))
  o = load_smc_output(file.path(directory, "is"))
  expect_lt(max(abs(cov(draws(o[o$ParameterName == "X", ])) - K)), 0.12)
  o = load_mcmc_output(file.path(directory, "hmc"))
  x = draws(o[o$ParameterName == "X" & o$Iteration > 500, ])
  expect_lt(max(abs(cov(x) - K)/sqrt(outer(diag(K), diag(K)))), 0.1)
  expect_lt(max(abs(colMeans(x) - as.vector(B))/sqrt(diag(K))), 0.1)
})

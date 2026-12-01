# (dev/algorithms/conditional-smc.md CS1, C324) conditional importance
# sampling: move m = conditional_is(u, points = N, by = block | element), the
# x-step of Gibbs GIMH (u kept as one of N candidates, the others drawn from
# u's statements given theta, u set to one drawn by the weights), alternated
# with moves on theta

cis_model = function(moves, T = 8, iterations = 10000, data = NULL, extra = NULL, y = NULL)
{
  if (is.null(y)) { set.seed(1); z = rnorm(T, 1.5, 1); y = round(rnorm(T, z, 1), 3) }
  c("ilike 1.0", paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 3)",
    paste0("  for (t in 1:", T, ") u[t] ~ norm(theta, 1)"), extra,
    if (is.null(data)) paste0("  for (t in 1:", T, ") y[t] ~ norm(u[t], 1)") else data, "}",
    "algorithm mcmc {", paste0("  move ", letters[seq_along(moves)], " = ", moves),
    paste0("  termination = iterations(", iterations, ")"), "}")
}

test_that("conditional_is: the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  refused = function(lines, message) { writeLines(lines, f); expect_error(ilike::compile(f), message, fixed = TRUE) }
  refused(cis_model("conditional_is(u)", T = 3), "points = N, the number of candidates")
  refused(cis_model("conditional_is(u, points = 1)", T = 3), "is a whole number of at least 2")
  refused(cis_model("conditional_is(u, points = 5, by = rows)", T = 3), "by = block (u drawn again as a whole) or by = element")
  refused(cis_model("conditional_is(y, points = 5)", T = 3), "y is not a parameter of the model")
  # (B4b) u's distribution reading u (an AR(1) latent): by = block only
  ar = function(move) { x = cis_model(move, T = 3); x[grepl("u\\[t\\] ~ norm\\(theta", x)] = "  u[1] ~ norm(theta, 1)\n  for (t in 2:3) u[t] ~ norm(0.6 * u[t - 1], 1)"; x }
  refused(ar("conditional_is(u, points = 5, by = element)"), "the distribution of u reads u itself")
  refused(ar("averaged(norm_rw(theta, 0.5), latent = u, points = 5)"), "the distribution of u reads u itself")
  # by = element with a data term reading two elements of u
  writeLines(cis_model("conditional_is(u, points = 5, by = element)", T = 3, iterations = 5,
                       data = "  for (t in 1:2) y[t] ~ norm(u[t] + u[t + 1], 1)"), f)
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1,
                           initial_values = list(list(theta = 0, u = rep(0, 3)))),
               "has a term reading more than one element of u", fixed = TRUE)
})

test_that("conditional_is changes only u", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  for (by in c("block", "element")) {
    writeLines(cis_model(paste0("conditional_is(u, points = 5, by = ", by, ")"), T = 3, iterations = 200), f)
    unlink("cis_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1,
                initial_values = list(list(theta = 0.7, u = rep(0, 3))))
    o = ilike::load_mcmc_output("cis_output")
    expect_true(all(o$Value[o$ParameterName == "theta"] == 0.7))
    expect_gt(length(unique(o$Value[(o$ParameterName == "u") & (o$Dimension == 1)])), 20)
  }
})

test_that("Gibbs GIMH: conditional_is with moves on theta gives the joint posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  # by = element, with the exact draw of theta (the collapsed step): theta ~
  # N(0, 9), u_t ~ N(theta, 1), y_t ~ N(u_t, 1), so y_t ~ N(theta, 2)
  T = 8; set.seed(1); z = rnorm(T, 1.5, 1); y = round(rnorm(T, z, 1), 3)
  prec = 1/9 + T/2; m = (sum(y)/2)/prec; v = 1/prec
  writeLines(cis_model(c("conditional_is(u, points = 10, by = element)", "gibbs(theta)"), y = y), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1,
              initial_values = list(list(theta = 0, u = rep(0, T))))
  o = ilike::load_mcmc_output("cis_output")
  a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 500)]
  expect_equal(mean(a), m, tolerance = 0.03)
  expect_equal(sd(a), sqrt(v), tolerance = 0.05)
  # u_t given y: mean (E[theta | y] + y_t)/2, sd sqrt(1/2 + var(theta | y)/4)
  uu = o[(o$ParameterName == "u") & (o$Iteration > 500), ]
  expect_lt(max(abs(tapply(uu$Value, uu$Dimension, mean) - (m + y)/2)), 0.05)
  expect_equal(mean(tapply(uu$Value, uu$Dimension, sd)), sqrt(0.5 + v/4), tolerance = 0.03)
  # by = block (the lecture's move) where element-wise is not available: each
  # y_t reads u_t + u_{t+1}; y ~ N(theta A 1, A A' + I), Gaussian posterior
  T = 4; y = c(2.1, 3.4, 2.6)
  A = cbind(diag(3), 0) + cbind(0, diag(3)); S = A %*% t(A) + diag(3); a1 = A %*% rep(1, T)
  prec = 1/9 + drop(t(a1) %*% solve(S, a1)); m = drop(t(a1) %*% solve(S, y))/prec
  unlink("cis_output", recursive = TRUE)
  writeLines(cis_model(c("conditional_is(u, points = 10)", "metropolis(norm_rw(theta, 1))"), T = T, y = y,
                       data = "  for (t in 1:3) y[t] ~ norm(u[t] + u[t + 1], 1)"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1,
              initial_values = list(list(theta = 0, u = rep(0, T))))
  o = ilike::load_mcmc_output("cis_output")
  a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 500)]
  expect_equal(mean(a), m, tolerance = 0.05)
  expect_equal(sd(a), sqrt(1/prec), tolerance = 0.08)
})

# (dev/algorithms/conditional-smc.md B4a, B4b) the candidates' weights take
# u's own density from u's statements alone, so another statement may read u
# (here w_t ~ N(u_t, 1), y_t ~ N(w_t, 1)); before B4a the weights took the
# prior factor's change, which also held w's statement, and such models were
# refused (C324). And by = block on an AR(1) latent, which the simulator
# draws in loop order. Gaussian posteriors, from the joint precision.
test_that("conditional_is and averaged with another statement reading u, and an AR(1) latent by block", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  y = c(1.2, 2.5, 0.4)
  gaussian = function(P, b) { S = solve(P); list(m = drop(S %*% b), s = sqrt(diag(S))) }
  run = function(lines, initial) {
    unlink("cis_output", recursive = TRUE)
    writeLines(lines, f)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1, initial_values = list(initial))
    o = ilike::load_mcmc_output("cis_output")
    o = o[o$Iteration > 500, ]
    u = o[o$ParameterName == "u", ]
    list(theta = o$Value[o$ParameterName == "theta"], m = tapply(u$Value, u$Dimension, mean), s = tapply(u$Value, u$Dimension, sd))
  }
  # (theta, u, w): theta ~ N(0, 9), u_t ~ N(theta, 1), w_t ~ N(u_t, 1)
  P = matrix(0, 7, 7); b = rep(0, 7); P[1, 1] = 1/9
  for (t in 1:3) {
    P[c(1, 1 + t), c(1, 1 + t)] = P[c(1, 1 + t), c(1, 1 + t)] + matrix(c(1, -1, -1, 1), 2)
    P[c(1 + t, 4 + t), c(1 + t, 4 + t)] = P[c(1 + t, 4 + t), c(1 + t, 4 + t)] + matrix(c(1, -1, -1, 1), 2)
    P[4 + t, 4 + t] = P[4 + t, 4 + t] + 1; b[4 + t] = y[t]
  }
  exact = gaussian(P, b)
  w = "  for (t in 1:3) w[t] ~ norm(u[t], 1)"
  for (moves in list(c("conditional_is(u, points = 10, by = element)", "conditional_is(w, points = 10, by = element)", "metropolis(norm_rw(theta, 1))"),
                     c("averaged(norm_rw(theta, 1), latent = u, points = 5)", "conditional_is(w, points = 10, by = element)"))) {
    o = run(cis_model(moves, T = 3, y = y, extra = w, data = "  for (t in 1:3) y[t] ~ norm(w[t], 1)"), list(theta = 0, u = rep(0, 3), w = rep(0, 3)))
    expect_equal(c(mean(o$theta), sd(o$theta)), c(exact$m[1], exact$s[1]), tolerance = 0.05)
    expect_lt(max(abs(o$m - exact$m[2:4])), 0.06)
    expect_lt(max(abs(o$s - exact$s[2:4])), 0.04)
  }
  # AR(1): u_1 ~ N(theta, 1), u_t ~ N(0.6 u_{t-1}, 1), y_t ~ N(u_t, 1); by = block
  P = matrix(0, 4, 4); b = rep(0, 4); P[1, 1] = 1/9
  P[1:2, 1:2] = P[1:2, 1:2] + matrix(c(1, -1, -1, 1), 2)
  for (t in 2:3) P[t:(t + 1), t:(t + 1)] = P[t:(t + 1), t:(t + 1)] + c(-0.6, 1) %o% c(-0.6, 1)
  for (t in 1:3) { P[1 + t, 1 + t] = P[1 + t, 1 + t] + 1; b[1 + t] = y[t] }
  exact = gaussian(P, b)
  lines = cis_model(c("conditional_is(u, points = 20)", "metropolis(norm_rw(theta, 1))"), T = 3, y = y)
  lines[grepl("u\\[t\\] ~ norm\\(theta", lines)] = "  u[1] ~ norm(theta, 1)\n  for (t in 2:3) u[t] ~ norm(0.6 * u[t - 1], 1)"
  o = run(lines, list(theta = 0, u = rep(0, 3)))
  expect_equal(c(mean(o$theta), sd(o$theta)), c(exact$m[1], exact$s[1]), tolerance = 0.05)
  expect_lt(max(abs(o$m - exact$m[2:4])), 0.05)
  expect_lt(max(abs(o$s - exact$s[2:4])), 0.03)
})

# (dev/algorithms/conditional-smc.md C4) a factor reading u that is an
# estimate (an importance sampler over z, z ~ N(u, 1), y = 0.9 ~
# abc_uniform(z, 0.5)): by = block, each candidate gets its own estimate (new
# random numbers at its value), the current u keeps the chain's, and the
# chosen candidate keeps its own (conditional importance sampling on (u, v)).
# A fresh estimate for the chosen candidate instead gave u's variance 4% low
# with one importance point. A current estimate of zero no longer holds the
# chain: the candidates are then weighted by their own values.
cis_estimated = function(move, iterations, points = 3)
  c("ilike 1.0", "data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
    paste0("  integrate z with is(points = ", points, ")"), "  z ~ norm(u, 1)", "  y ~ abc_uniform(z, 0.5)", "}",
    "algorithm mcmc {", paste0("  move a = ", move), paste0("  termination = iterations(", iterations, ")"), "}")

test_that("conditional_is with an estimated factor: by = element refused", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  initial = list(list(theta = 0.5, u = matrix(0.9, 1, 1)))
  writeLines(cis_estimated("conditional_is(u, points = 5, by = element)", 5), f)
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 1, initial_values = initial),
               "is an estimate, which reads all of u", fixed = TRUE)
})

test_that("conditional_is by block with an estimated factor has the exact posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "cis_output"), recursive = TRUE), add = TRUE)
  y = 0.9; eps = 0.5
  g = seq(-6, 8, length.out = 2001)
  p = dnorm(g, 0.5, 1)*(pnorm(y + eps - g) - pnorm(y - eps - g)); p = p/sum(p)
  writeLines(cis_estimated("conditional_is(u, points = 10)", 30000), f)
  # (seed 6 starts from an estimate of zero)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "cis_output", seed = 6,
              initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1))))
  o = ilike::load_mcmc_output("cis_output")
  u = o$Value[(o$ParameterName == "u") & (o$Iteration > 500)]
  expect_equal(c(mean(u), var(u)), c(sum(p*g), sum(p*g^2) - sum(p*g)^2), tolerance = 0.03)
})

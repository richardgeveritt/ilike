# Active subspaces (dev/algorithms/active-subspaces.md). AS1, C423:
# active_subspace() — gradients of the log-likelihood at many points, the
# weighted outer-product matrix C, its eigendecomposition and the choice of k.
# The model is the plane / banana model of Ripoli & Everitt (d = 25, prior
# N(0, 5000 I), 100 observations with mean ybar, so l(theta) is
# N(ybar; g(theta), 0.1^2) with g = sum(theta) + b (theta_1^2 + theta_2^2 + theta_3^2)).

as_banana_file = function()
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { int d = 25; real b = 0; real s = 70.71067811865476; vector one = rep(1, 25) }",
               "data { ybar = 0.109 }",
               "parameters { vector[d] theta }",
               "model {",
               "  for (j in 1:d) theta[j] ~ norm(0, s)",
               "  g <- t(one) %*% theta",
               "  ybar ~ norm(g[1] + b * (theta[1]^2 + theta[2]^2 + theta[3]^2), 0.1)",
               "}"), f)
  f
}

as_banana_gradient = function(theta, b)
{
  g = sum(theta) + b * sum(theta[1:3]^2)
  (0.109 - g) / 0.01 * (1 + 2 * b * c(theta[1:3], rep(0, 22)))
}

test_that("active_subspace recovers the plane's direction and the banana's four directions", {
  recipe = ilike::compile(as_banana_file())
  plane = ilike::active_subspace(recipe, "theta", draws = 200, seed = 1)
  expect_identical(plane$k, 1L)
  expect_equal(as.vector(plane$A), rep(1 / 5, 25), tolerance = 1e-8)
  expect_true(plane$values[2] / plane$values[1] < 1e-12)
  expect_identical(dim(plane$B), c(25L, 24L))
  expect_equal(crossprod(cbind(plane$A, plane$B)), diag(25), tolerance = 1e-8)
  # the gradients are those of the likelihood only (the prior is left out)
  expect_equal(plane$gradients[3, ], as_banana_gradient(plane$points[3, ], 0), tolerance = 1e-8)

  # (b is used in model statements, so it is fixed when compiling)
  banana_recipe = ilike::compile(as_banana_file(), constants = list(b = 0.001))
  banana = ilike::active_subspace(banana_recipe, "theta", draws = 200, seed = 1)
  expect_equal(banana$gradients[5, ], as_banana_gradient(banana$points[5, ], 0.001), tolerance = 1e-8)
  # C has rank four: the direction of 1 and the curvature in theta_1:3
  expect_true(banana$values[4] / banana$values[1] > 1e-5)
  expect_true(banana$values[5] / banana$values[4] < 1e-10)
  expect_identical(banana$k, 1L)
  expect_identical(ilike::active_subspace(banana_recipe, "theta", draws = 200, seed = 1, k = 0.9999)$k, 4L)
})

test_that("active_subspace uses given points and weights, and refuses bad arguments", {
  recipe = ilike::compile(as_banana_file(), constants = list(b = 0.001))
  drawn = ilike::active_subspace(recipe, "theta", draws = 50, seed = 2, k = 3)
  given = ilike::active_subspace(recipe, "theta", points = drawn$points, k = 3)
  expect_equal(given$C, drawn$C, tolerance = 1e-12)
  expect_equal(given$A, drawn$A, tolerance = 1e-8)
  w = seq_len(50)
  weighted = ilike::active_subspace(recipe, "theta", points = drawn$points, weights = w, k = 3)
  expect_equal(weighted$C, crossprod(drawn$gradients, (w / sum(w)) * drawn$gradients), tolerance = 1e-10)
  expect_error(ilike::active_subspace(recipe, "theta", draws = 10, k = 1.5), "k is a whole number")
  expect_error(ilike::active_subspace(recipe, "theta", draws = 10, k = 26), "k = 26 is larger than the dimension of theta \\(25\\)")
  expect_error(ilike::active_subspace(recipe, "theta", points = drawn$points, weights = 1:3), "weights are 50 non-negative numbers")
  expect_error(ilike::active_subspace(recipe, "theta", points = drawn$points[, 1:3]), "points have 3 columns, but theta")
})

# AS2a, AS2b (C424): reparameterise theta = A %*% a + B %*% i (or =
# active_subspace(…), A and B found when compiling), theta added to the
# results when loading; prior(u), the move drawing u from its own statements.

as_gauss3_file = function(reparameterise)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { matrix A; matrix B; vector mu = [0.5, -1, 2]; matrix S = [[2, 0.8, 0.3], [0.8, 1, -0.4], [0.3, -0.4, 1.5]]; vector h = [1, 2, -1] }",
               "data { y = 1.3 }",
               "model {",
               "  theta ~ mvnorm(mu, S)",
               if (reparameterise) "  reparameterise theta = A %*% a + B %*% i" else character(0),
               "  g <- t(h) %*% theta",
               "  y ~ norm(g[1], 0.3)",
               "}",
               if (reparameterise) c("algorithm mcmc {",
                                     "  move mi = metropolis_hastings(prior(i))",
                                     "  move ma = metropolis(norm_rw(a, 0.15))",
                                     "  termination = iterations(30000)",
                                     "}") else character(0)), f)
  f
}

as_gauss3_basis = function()
{
  A = matrix(c(1, 2, -1) / sqrt(6), 3, 1)
  list(A = A, B = qr.Q(qr(cbind(A, diag(3))))[, 2:3])
}

test_that("reparameterise keeps the target: p(a, i) l(Aa + Bi) = p(theta) l(theta), with a correlated Gaussian prior", {
  basis = as_gauss3_basis()
  original = ilike::compile(as_gauss3_file(FALSE), constants = basis)
  reparameterised = ilike::compile(as_gauss3_file(TRUE), constants = basis)
  expect_identical(reparameterised$reparameterisation$variable, "theta")
  for (point in list(c(0.3, -0.2, 0.9), c(-1.1, 0.4, 2.5)))
  {
    a = drop(crossprod(basis$A, point)); i = drop(crossprod(basis$B, point))
    expect_equal(ilike::evaluate_log(reparameterised, parameters = list(a = a, i = i)),
                 ilike::evaluate_log(original, parameters = list(theta = point)), tolerance = 1e-10)
  }
})

test_that("AS-MwG on a reparameterised correlated Gaussian has the exact posterior, and theta is in the results", {
  skip_on_cran()
  on.exit(unlink("as_gauss3", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(as_gauss3_file(TRUE), constants = as_gauss3_basis())
  ilike::MCMC(recipe, results_name = "as_gauss3", seed = 2, initial_values = list(list(a = 0, i = c(0, 0))))
  o = ilike::load_mcmc_output("as_gauss3")
  theta = matrix(o$Value[o$ParameterName == "theta"], ncol = 3, byrow = TRUE)
  h = c(1, 2, -1); mu = c(0.5, -1, 2); S = matrix(c(2, 0.8, 0.3, 0.8, 1, -0.4, 0.3, -0.4, 1.5), 3)
  V = solve(solve(S) + h %*% t(h) / 0.09); m = drop(V %*% (solve(S) %*% mu + h * 1.3 / 0.09))
  expect_equal(colMeans(theta), m, tolerance = 0.05)
  expect_equal(apply(theta, 2, sd), sqrt(diag(V)), tolerance = 0.05)
})

test_that("reparameterise theta = active_subspace(…) finds A and B when compiling, and AS-MwG accepts every inactive move on the plane", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "as_plane"), recursive = TRUE), add = TRUE)
  writeLines(c(
               "constants { real s = 70.71067811865476; vector one = rep(1, 25) }",
               "data { ybar = 0.109 }",
               "model {",
               "  for (j in 1:25) theta[j] ~ norm(0, s)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 200)",
               "  g <- t(one) %*% theta",
               "  ybar ~ norm(g[1], 0.1)",
               "}",
               "algorithm mcmc {",
               "  move mi = metropolis_hastings(prior(i))",
               "  move ma = metropolis(norm_rw(a, 0.06))",
               "  termination = iterations(300)",
               "}"), f)
  recipe = ilike::compile(f)
  expect_identical(recipe$active_subspace$k, 1L)
  expect_equal(abs(as.vector(recipe$active_subspace$A)), rep(1 / 5, 25), tolerance = 1e-8)
  expect_identical(dim(recipe$reparameterisation$B), c(25L, 24L))
  ilike::MCMC(recipe, results_name = "as_plane", seed = 1, initial_values = list(list(a = 0.02, i = rep(0, 24))))
  o = ilike::load_mcmc_output("as_plane")
  expect_identical(as.vector(table(o$ParameterName)[c("a", "i", "theta")]), c(300L, 300L * 24L, 300L * 25L))
  i1 = o$Value[o$ParameterName == "i" & o$Dimension == 1]
  expect_true(all(diff(i1) != 0))  # the likelihood is flat in i: every draw from p(i) is accepted
  theta = matrix(o$Value[o$ParameterName == "theta"], ncol = 25, byrow = TRUE)
  a = o$Value[o$ParameterName == "a"]; i = matrix(o$Value[o$ParameterName == "i"], ncol = 24, byrow = TRUE)
  expect_equal(theta, outer(a, as.vector(recipe$reparameterisation$A)) + i %*% t(recipe$reparameterisation$B), tolerance = 1e-10)
  wide = ilike::load_mcmc_output("as_plane", wide = TRUE)
  expect_equal(wide$theta_7, theta[, 7], tolerance = 1e-12)
})

test_that("a surrogate beside active_subspace(...) is left out of the gradients that find the subspace", {
  skip_on_cran()
  # (the surrogates vary along (1, -1), the likelihood along (1, 1))
  model = function(surrogate, algorithm = character(0)) c("data { y = 0.4; z = 1 }", "model {", "  for (j in 1:2) theta[j] ~ norm(0, 2)",
    "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 50)", "  y ~ norm(theta[1] + theta[2], 0.5)", surrogate, "}", algorithm,
    "cpp {", "double cheap(const Parameters &p, const Data &d) { return dnorm(p[\"theta\"][0] - p[\"theta\"][1], 0.0, 0.1); }",
    "Data draw(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"z\", rnorm(rng, p[\"theta\"][0] - p[\"theta\"][1], 1.0)); }", "}")
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "as_surrogate"), recursive = TRUE), add = TRUE)
  found = function(...) { writeLines(model(...), f); ilike::compile(f) }
  alone = found(character(0))
  expect_equal(abs(as.vector(alone$reparameterisation$A)), rep(sqrt(0.5), 2), tolerance = 1e-8)
  for (surrogate in c("  surrogate s = cpp::cheap", "  surrogate s = fitted(y, variables = [a, i])"))
    expect_identical(found(surrogate)$reparameterisation, alone$reparameterisation, label = surrogate)
  # and the moves can use it: y | theta has the sum of theta, whose posterior is normal
  recipe = found("  surrogate s = fitted(y, variables = [a, i])", c("algorithm mcmc {", "  move ma = metropolis(norm_rw(a, 1), screen = [s])", "  move mi = metropolis_hastings(prior(i))",
                                                                    "  burn_in = 1000", "  termination = iterations(21000)", "}"))
  suppressMessages(ilike::MCMC(recipe, results_name = "as_surrogate", seed = 1))
  o = ilike::load_mcmc_output("as_surrogate")
  o = o[o$ParameterName == "theta", ]
  total = tapply(o$Value, o$Iteration, sum)
  expect_equal(mean(total), 0.4 * 8 / 8.25, tolerance = 0.1)
  expect_equal(sd(total), sqrt(8 * 0.25 / 8.25), tolerance = 0.1)
})

test_that("prior(u) draws u from its statements given the rest: the exact posterior when u's prior reads another variable", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "as_prior_move"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1.0 }", "model {", "  a ~ norm(0, 1)", "  i ~ norm(0.8 * a, 0.6)", "  y ~ norm(a + i, 0.5)", "}",
               "algorithm mcmc {", "  move mi = metropolis_hastings(prior(i))", "  move ma = metropolis(norm_rw(a, 0.8))",
               "  termination = iterations(40000)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "as_prior_move", seed = 3, initial_values = list(list(a = 0, i = 0)))
  o = ilike::load_mcmc_output("as_prior_move")
  # exact: (a, i) ~ N(0, [[1, 0.8], [0.8, 1]]) a priori, y = a + i + e: both have mean 0.4675, sd 0.3980
  expect_equal(mean(o$Value[o$ParameterName == "i"]), 0.4675, tolerance = 0.05)
  expect_equal(sd(o$Value[o$ParameterName == "i"]), 0.3980, tolerance = 0.05)
  expect_equal(mean(o$Value[o$ParameterName == "a"]), 0.4675, tolerance = 0.05)
})

test_that("reparameterise and prior(u) refuse what they cannot do", {
  lines = function(prior, statement, move = "metropolis_hastings(prior(i))", constants = "matrix A; matrix B")
    c(paste("constants {", constants, "}"), "data { y = 1.3 }", "model {", prior, statement,
      "  y ~ norm(theta[1] + theta[2], 1)", "}", "algorithm mcmc {", paste("  move m =", move), "  termination = iterations(5)", "}")
  refused = function(text, message, constants = list(A = matrix(c(1, 1) / sqrt(2)), B = matrix(c(1, -1) / sqrt(2))))
  {
    f = tempfile(fileext = ".ilike")
    writeLines(text, f)
    expect_error(ilike::compile(f, constants = constants), message)
  }
  ok = "  reparameterise theta = A %*% a + B %*% i"
  refused(lines("  for (j in 1:2) theta[j] ~ unif(-1, 1)", ok), "theta's prior is a Gaussian with arguments known when compiling")
  refused(lines("  for (j in 1:2) theta[j] ~ norm(0, 1)", ok), "the columns of A and B together are not orthonormal",
          list(A = matrix(c(1, 1)), B = matrix(c(1, -1) / sqrt(2))))
  refused(lines("  for (j in 1:2) theta[j] ~ norm(0, 1)", "  reparameterise theta = A %*% a + B %*% i\n  a ~ norm(0, 1)"),
          "a is the name of a new variable, so the model does not define it")
  refused(lines("  for (j in 1:2) theta[j] ~ norm(0, 1)", "  reparameterise theta = A + B"), "reparameterise theta = A %\\*% a \\+ B %\\*% i")
  refused(lines("  for (j in 1:2) theta[j] ~ norm(0, 1)", ok, "metropolis(prior(i))"), "prior\\(u\\) goes in metropolis_hastings")
})

# (C425) kernel-only moves: a move named in another's kernel and left out of
# sweep = deterministic(…) runs only as that kernel. With them, AS-MwPG is the
# corrected sampler of Ripoli & Everitt: the draw of i from its prior, then
# conditional SMC on a (its reference made backwards under the new i).

as_mwpg_file = function(particles, sweep = "  sweep = deterministic(mi, ma)", kernel_move = "metropolis(norm_rw(a, 0.05))", iterations = 300)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { real s = 70.71067811865476; vector one = rep(1, 25) }",
               "data { ybar = 0.109 }",
               "model {",
               "  for (j in 1:25) theta[j] ~ norm(0, s)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 200)",
               "  g <- t(one) %*% theta",
               "  ybar ~ norm(g[1], 0.1)",
               "}",
               "algorithm mcmc {",
               "  move mi = metropolis_hastings(prior(i))",
               paste0("  move ma = conditional_smc(a, particles = ", particles,
                      ", sequence = annealing([0, 0.0007716049, 0.01234568, 0.0625, 0.1975309, 0.4822531, 1]), kernel = g)"),
               paste("  move g =", kernel_move),
               sweep,
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  f
}

test_that("a move left out of the sweep runs only as a kernel", {
  # an annealed move carries x along its path with its kernel g, and is accepted
  # or rejected whole: if g runs only as the kernel, x changes only when theta does
  annealed_file = function(sweep)
  {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 0.7 }", "model {", "  theta ~ norm(0, 1)", "  x ~ norm(theta, 1)", "  y ~ norm(x, 1)", "}",
                 "algorithm mcmc {", "  move m = annealed(norm_rw(theta, 3), bridges = 2, kernel = g)", "  move g = metropolis(norm_rw(x, 0.5))",
                 sweep, "  termination = iterations(300)", "}"), f)
    f
  }
  changes = function(sweep, name)
  {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    recipe = ilike::compile(annealed_file(sweep))
    ilike::MCMC(recipe, results_name = name, seed = 1, initial_values = list(list(theta = 0, x = 0)))
    o = ilike::load_mcmc_output(name)
    list(recipe = recipe, theta = diff(o$Value[o$ParameterName == "theta"]) != 0, x = diff(o$Value[o$ParameterName == "x"]) != 0)
  }
  only = changes("  sweep = deterministic(m)", "as_kernel_only")
  expect_true("kernel_only_moves" %in% names(only$recipe$algorithms[[1]]))
  expect_true(any(!only$theta))                  # some paths are rejected
  # x moves with theta only. (C1026) The kernel, a single Metropolis move, now
  # makes one step per bridge, so an accepted path may leave x where it was:
  # x changes only where theta does, but not at every such iteration
  expect_false(any(only$x & !only$theta))
  expect_true(any(only$x))
  both = changes("", "as_kernel_too")
  expect_true(any(both$x & !both$theta))         # g also runs on its own
  expect_error(ilike::compile(as_mwpg_file(10, sweep = "  sweep = deterministic(ma, g)")), "move mi is not in the sweep")
  expect_error(ilike::compile(as_mwpg_file(10, kernel_move = "metropolis(norm_rw(a, 0.05), adapt = scale())")),
               "move g is left out of the sweep, so it runs only as a kernel")
})

test_that("AS-MwPG (corrected) has the exact posterior on the plane", {
  skip_on_cran()
  on.exit(unlink("as_mwpg", recursive = TRUE), add = TRUE)
  ilike::MCMC(ilike::compile(as_mwpg_file(10, iterations = 3000)), results_name = "as_mwpg", seed = 1,
              initial_values = list(list(a = 0.02, i = rep(0, 24))))
  o = ilike::load_mcmc_output("as_mwpg")
  a = o$Value[o$ParameterName == "a"]
  # exact: a = sum(theta)/5 ~ N(0.0218, 0.02^2)
  expect_equal(mean(a), 0.0218, tolerance = 0.1)
  expect_equal(sd(a), 0.02, tolerance = 0.1)
  theta1 = o$Value[o$ParameterName == "theta" & o$Dimension == 1]
  expect_equal(sd(theta1), 69.28, tolerance = 0.1)
})

# AS3 (C426): AS-MH and AS-PMMH, the inactive variables integrated out by
# importance sampling or by an annealed SMC (integrate i with is | smc);
# with keep = true, every stored iteration's inner points and weights are in
# the nested output (as a particle filter's are in PMMH), with theta at each
# inner point: the estimator using every weighted inactive point.

as_asmh_file = function(method, iterations)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { real s = 70.71067811865476; vector one = rep(1, 25) }",
               "data { ybar = 0.109 }",
               "model {",
               "  for (j in 1:25) theta[j] ~ norm(0, s)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 200)",
               paste("  integrate i with", method),
               "  g <- t(one) %*% theta",
               "  ybar ~ norm(g[1], 0.1)",
               "}",
               "algorithm mcmc {",
               "  move ma = metropolis(norm_rw(a, 0.06))",
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  f
}

as_pmmh_method = paste0("smc(particles = 10, move = metropolis_hastings(prior(i)), sequence = annealing(power, ",
                        "[0, 0.0007716049, 0.01234568, 0.0625, 0.1975309, 0.4822531, 1]), termination = iterations(1), keep = true)")

# the estimate from every weighted inactive point of the final inner generation:
# the mean over iterations of sum_n w_n g(theta_n)
as_all_points = function(nested, g = identity)
{
  theta = nested[(nested$ParameterName == "theta") & (nested$Target == max(nested$Target)), ]
  w = exp(theta$LogWeight)
  n = length(unique(theta$ExternalIndex))
  tapply(g(theta$Value) * w, theta$Dimension, sum) / n
}

test_that("AS-MH's nested output has every iteration's inner points, and theta at each from its outer point", {
  on.exit(unlink("as_mh_nested", recursive = TRUE), add = TRUE)
  recipe = ilike::compile(as_asmh_file("is(points = 10, keep = true)", 30))
  ilike::MCMC(recipe, results_name = "as_mh_nested", seed = 2, initial_values = list(list(a = 0.02)))
  a = ilike::load_mcmc_output("as_mh_nested")
  a = a$Value[a$ParameterName == "a"]
  nested = ilike::load_smc_output("as_mh_nested", nesting_level = 1, factor = 2, as.mcmc = TRUE)
  expect_identical(as.vector(table(nested$ExternalIndex[nested$ParameterName == "i"])), rep(240L, 30))
  # a rejected iteration keeps its state, inner points included
  points = function(e) nested$Value[(nested$ExternalIndex == e) & (nested$ParameterName == "i")]
  expect_identical(sapply(2:30, function(e) identical(points(e), points(e - 1))), diff(a) == 0)
  # the inner weights of each iteration add up to one, and theta = A a + B i at each inner point
  first = nested[(nested$ParameterName == "i") & (nested$Dimension == 1), ]
  expect_equal(as.vector(tapply(exp(first$LogWeight), first$ExternalIndex, sum)), rep(1, 30), tolerance = 1e-10)
  i5 = matrix(nested$Value[(nested$ExternalIndex == 5) & (nested$ParameterName == "i")], ncol = 24, byrow = TRUE)
  theta5 = matrix(nested$Value[(nested$ExternalIndex == 5) & (nested$ParameterName == "theta")], ncol = 25, byrow = TRUE)
  expect_equal(theta5, outer(rep(a[5], 10), as.vector(recipe$reparameterisation$A)) + i5 %*% t(recipe$reparameterisation$B),
               tolerance = 1e-10)
})

test_that("AS-MH and AS-PMMH have the exact posterior on the plane, from every weighted inactive point", {
  skip_on_cran()
  on.exit(unlink(c("as_mh", "as_pmmh"), recursive = TRUE), add = TRUE)
  for (run in list(list(name = "as_mh", method = "is(points = 10, keep = true)", iterations = 5000),
                   list(name = "as_pmmh", method = as_pmmh_method, iterations = 2000)))
  {
    ilike::MCMC(ilike::compile(as_asmh_file(run$method, run$iterations)), results_name = run$name, seed = 1,
                initial_values = list(list(a = 0.02)))
    a = ilike::load_mcmc_output(run$name)
    a = a$Value[a$ParameterName == "a"]
    expect_equal(mean(a), 0.0218, tolerance = 0.15)
    expect_equal(sd(a), 0.02, tolerance = 0.15)
    nested = ilike::load_smc_output(run$name, nesting_level = 1, factor = 2, as.mcmc = TRUE)
    mean_theta = as_all_points(nested)
    sd_theta = sqrt(as_all_points(nested, function(x) x^2) - mean_theta^2)
    # exact: sum(theta) ~ N(0.109, 0.1^2); each theta_j has sd 69.28
    expect_equal(sum(mean_theta), 0.109, tolerance = 0.15)
    expect_equal(mean(sd_theta), 69.28, tolerance = 0.05)
  }
})

# AS4 (C427): integrate i with is | smc(…, anneal = inside) under an annealing
# SMC: the power on the inner likelihood (the factor is the mean of l^power,
# the inner sampler following the outer annealing), as AS-SMC and AS-SMC^2
# need; without it the power stays on the estimate. The 3-d correlated
# Gaussian with A = e1 (the likelihood reads i, and a and i are dependent a
# priori); its tempered targets have closed forms.

as_g3_smc_file = function(integrate, schedule)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { matrix A; matrix B; vector mu = [0.5, -1, 2]; matrix S = [[2, 0.8, 0.3], [0.8, 1, -0.4], [0.3, -0.4, 1.5]]; vector h = [1, 2, -1] }",
               "data { y = 1.3 }",
               "model {",
               "  theta ~ mvnorm(mu, S)",
               "  reparameterise theta = A %*% a + B %*% i",
               paste("  integrate i with", integrate),
               "  g <- t(h) %*% theta",
               "  y ~ norm(g[1], 0.3)",
               "}",
               "algorithm smc {",
               "  move m = metropolis(norm_rw(a, 0.8))",
               "  termination = iterations(5)",
               paste0("  sequence = annealing(power, ", schedule, ")"),
               "}"), f)
  f
}

as_g3_e1 = list(A = matrix(c(1, 0, 0)), B = cbind(c(0, 1, 0), c(0, 0, 1)))

# the exact log evidence and the mean and sd of a = theta_1 at power p
as_g3_tempered = function(p)
{
  mu = c(0.5, -1, 2); S = matrix(c(2, 0.8, 0.3, 0.8, 1, -0.4, 0.3, -0.4, 1.5), 3); h = c(1, 2, -1); v = 0.09 / p
  log_z = -p / 2 * log(2 * pi * 0.09) + 0.5 * log(2 * pi * v) + dnorm(1.3, sum(h * mu), sqrt(drop(t(h) %*% S %*% h) + v), log = TRUE)
  V = solve(solve(S) + h %*% t(h) / v); m = V %*% (solve(S) %*% mu + h * 1.3 / v)
  c(log_z = log_z, mean = m[1], sd = sqrt(V[1, 1]))
}

as_smc_summary = function(recipe, name, particles, seed, theta = FALSE)
{
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  log_z = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = name, number_of_particles = particles, seed = seed))
  o = ilike::load_smc_output(name)
  o = o[(o$Target == max(o$Target)) & (o$ParameterName == "a"), ]
  w = exp(o$LogWeight); w = w / sum(w); m = sum(w * o$Value)
  out = c(log_z = log_z, mean = m, sd = sqrt(sum(w * (o$Value - m)^2)))
  if (theta)
    out = c(out, as_smc_theta(name))
  out
}

# AS6: theta's mean and sd from every kept inner point of the final
# population (the last move iteration at the last target): the outer weight
# times the inner weight, both at the final power
as_smc_theta = function(name)
{
  n = ilike::load_smc_output(name, nesting_level = 1, factor = 2, wide = TRUE)
  n = n[(n$ExternalTarget == max(n$ExternalTarget)) & (n$ExternalIteration == max(n$ExternalIteration)), ]
  w = exp(n$LogWeight); th = as.matrix(n[paste0("theta_", 1:3)])
  m = colSums(w * th)
  c(theta_weight = sum(w), theta_mean = unname(m), theta_sd = unname(sqrt(colSums(w * th^2) - m^2)))
}

# the exact tempered posterior of theta (all three components) at power p
as_g3_tempered_theta = function(p)
{
  mu = c(0.5, -1, 2); S = matrix(c(2, 0.8, 0.3, 0.8, 1, -0.4, 0.3, -0.4, 1.5), 3); h = c(1, 2, -1); v = 0.09 / p
  V = solve(solve(S) + h %*% t(h) / v); m = V %*% (solve(S) %*% mu + h * 1.3 / v)
  c(theta_mean = drop(m), theta_sd = sqrt(diag(V)))
}

test_that("anneal = inside refuses what it cannot do", {
  expect_error(ilike::compile(as_g3_smc_file("is(points = 10, anneal = sideways)", "[0, 0.5, 1]"), constants = as_g3_e1) |>
                 ilike::SMC_with_MCMC(number_of_particles = 10, seed = 1), "anneal is inside or outside")
  expect_error(ilike::compile(as_g3_smc_file(paste("smc(particles = 5, move = metropolis_hastings(prior(i)), sequence = annealing(power, [0, 1]),",
                                                   "termination = iterations(1), anneal = inside)"), "[0, 0.5, 1]"),
                              constants = as_g3_e1) |> ilike::SMC_with_MCMC(number_of_particles = 10, seed = 1),
               "the inner SMC follows the outer annealing, so it has no sequence of its own")
})

# AS6: integrate i with is(…, anneal = inside, keep = true) under an annealing
# SMC: every stored state's inner points written, the final population's (the
# last move iteration at each target) weighted at that target's power
test_that("AS-SMC with keep = true writes each state's inner points, the last iteration's weighted at its target", {
  name = "as_smc_keep_layout"
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  recipe = ilike::compile(as_g3_smc_file("is(points = 10, anneal = inside, keep = true)", "[0, 0.4, 1]"), constants = as_g3_e1)
  suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = name, number_of_particles = 30, seed = 1))
  o = ilike::load_smc_output(name, wide = TRUE)
  n = ilike::load_smc_output(name, nesting_level = 1, factor = 2, wide = TRUE)
  h = c(1, 2, -1); powers = c(0, 0.4, 1)
  for (t in sort(unique(o$Target)))
  {
    ot = o[o$Target == t, ]; nt = n[n$ExternalTarget == t, ]
    # one inner run of 10 points per stored outer state
    expect_identical(as.vector(table(factor(nt$ExternalIndex, levels = seq_len(nrow(ot))))), rep(10L, nrow(ot)))
    expect_identical(nt$ExternalIteration, ot$Iteration[nt$ExternalIndex])
    # theta = A a + B i, a the owning state's
    expect_equal(nt$theta_1, ot$a_1[nt$ExternalIndex], tolerance = 1e-12)
    expect_equal(as.matrix(nt[c("theta_2", "theta_3")]), as.matrix(nt[c("i_1", "i_2")]), tolerance = 1e-12, ignore_attr = TRUE)
    # the inner weights (LogWeight less the outer weight) sum to one for each run; in
    # the last iteration they are l^power at this target, normalised
    inner = nt$LogWeight - ot$LogWeight[nt$ExternalIndex]
    expect_equal(as.vector(tapply(exp(inner), nt$ExternalIndex, sum)), rep(1, nrow(ot)), tolerance = 1e-10)
    last = nt$ExternalIteration == max(ot$Iteration)
    lw = powers[t + 1] * dnorm(1.3, drop(as.matrix(nt[paste0("theta_", 1:3)]) %*% h), 0.3, log = TRUE)
    lw = lw - ave(lw, nt$ExternalIndex, FUN = function(x) max(x) + log(sum(exp(x - max(x)))))
    expect_equal(inner[last], lw[last], tolerance = 1e-8, ignore_attr = TRUE)
  }
})

test_that("sample_path(i) refuses a factor that follows the outer annealing", {
  f = as_g3_smc_file("is(points = 10, anneal = inside, keep = true)", "[0, 0.5, 1]")
  lines = readLines(f)
  lines = append(lines, "  move s = sample_path(i)", after = grep("move m = ", lines))
  lines = append(lines, "  sweep = deterministic(m, s)", after = grep("move s = ", lines))
  writeLines(lines, f)
  expect_error(suppressMessages(ilike::compile(f, constants = as_g3_e1) |>
                                  ilike::SMC_with_MCMC(number_of_particles = 10, seed = 1, constants = as_g3_e1)),
               "follows the outer annealing")
})

test_that("AS-SMC (anneal = inside) reaches the exact tempered target, unlike the power on the estimate", {
  skip_on_cran()
  # at power 0.5 the inside target's marginal is p(a) int p(i | a) l^0.5 di, with the exact evidence; the
  # power on the estimate targets p(a) E[(mean l)^0.5] instead
  exact = as_g3_tempered(0.5)
  inside = as_smc_summary(ilike::compile(as_g3_smc_file("is(points = 10, anneal = inside, keep = true)", "[0, 0.05, 0.15, 0.3, 0.5]"),
                                         constants = as_g3_e1), "as_smc_inside", 2000, 1, theta = TRUE)
  outside = as_smc_summary(ilike::compile(as_g3_smc_file("is(points = 10)", "[0, 0.05, 0.15, 0.3, 0.5]"),
                                          constants = as_g3_e1), "as_smc_outside", 2000, 1)
  expect_lt(abs(inside[["log_z"]] - exact[["log_z"]]), 0.1)
  expect_equal(unname(inside[c("mean", "sd")]), unname(exact[c("mean", "sd")]), tolerance = 0.05)
  # (AS6) theta from every kept inner point, at the tempered target
  exact_theta = as_g3_tempered_theta(0.5)
  expect_equal(unname(inside[["theta_weight"]]), 1, tolerance = 1e-10)
  expect_equal(unname(inside[names(exact_theta)]), unname(exact_theta), tolerance = 0.05)
  expect_true(abs(outside["log_z"] - exact["log_z"]) > 0.5)
  # and at power 1 the posterior and the evidence
  exact = as_g3_tempered(1)
  full = as_smc_summary(ilike::compile(as_g3_smc_file("is(points = 10, anneal = inside, keep = true)", "[0, 0.05, 0.15, 0.3, 0.5, 0.75, 1]"),
                                       constants = as_g3_e1), "as_smc_full", 2000, 2, theta = TRUE)
  expect_lt(abs(full[["log_z"]] - exact[["log_z"]]), 0.1)
  expect_equal(unname(full[c("mean", "sd")]), unname(exact[c("mean", "sd")]), tolerance = 0.05)
  exact_theta = as_g3_tempered_theta(1)
  expect_equal(unname(full[names(exact_theta)]), unname(exact_theta), tolerance = 0.05)
})

test_that("AS-SMC^2 (an inner SMC following the annealing) has the exact posterior and evidence", {
  skip_on_cran()
  exact = as_g3_tempered(1)
  smc2 = as_smc_summary(ilike::compile(as_g3_smc_file(paste("smc(particles = 10, move = metropolis_hastings(prior(i)),",
                                                            "termination = iterations(1), anneal = inside, keep = true)"),
                                                      "[0, 0.05, 0.15, 0.3, 0.5, 0.75, 1]"), constants = as_g3_e1),
                        "as_smc2", 500, 1, theta = TRUE)
  expect_lt(abs(smc2[["log_z"]] - exact[["log_z"]]), 0.2)
  expect_equal(unname(smc2[c("mean", "sd")]), unname(exact[c("mean", "sd")]), tolerance = 0.07)
  # (AS6) theta from the inner SMC's final particles and weights
  exact_theta = as_g3_tempered_theta(1)
  expect_equal(unname(smc2[["theta_weight"]]), 1, tolerance = 1e-10)
  expect_equal(unname(smc2[names(exact_theta)]), unname(exact_theta), tolerance = 0.07)
})

# AS2d (C429): a likelihood written in C++ reads theta in a reparameterised
# model, through generated wrappers (theta added to the parameters; the
# gradient by the chain rule, d/da = A' d/dtheta, d/di = B' d/dtheta)

as_cpp_plane_file = function(gradient = "cpp::gradlik", extra = character(0), algorithm = character(0))
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { real s = 70.71067811865476 }",
               "data { ybar = 0.109 }",
               "model {",
               "  for (j in 1:25) theta[j] ~ norm(0, s)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 200)",
               extra,
               paste0("  factor lik = density(log = cpp::loglik, gradient = ", gradient, ")"),
               "}",
               algorithm,
               "cpp {",
               "double loglik(const Parameters &parameters, const Data &data)",
               "{ return dnorm(data[\"ybar\"][0], arma::accu(parameters[\"theta\"]), 0.1); }",
               "arma::mat gradlik(const std::string &variable, const Parameters &parameters, const Data &data)",
               "{",
               "  const arma::mat &theta = parameters[\"theta\"];",
               "  return arma::mat(theta.n_rows, theta.n_cols, arma::fill::value((data[\"ybar\"][0] - arma::accu(theta)) / 0.01));",
               "}",
               "}"), f)
  f
}

test_that("a likelihood written in C++ reads theta in a reparameterised model, with its gradient through A and B", {
  recipe = ilike::compile(as_cpp_plane_file())
  expect_equal(abs(as.vector(recipe$active_subspace$A)), rep(1 / 5, 25), tolerance = 1e-8)
  A = recipe$reparameterisation$A; B = recipe$reparameterisation$B
  point = list(a = 0.3, i = seq(-10, 10, length = 24))
  theta = drop(A %*% point$a + B %*% point$i)
  exact = sum(dnorm(theta, 0, 70.71067811865476, log = TRUE)) + dnorm(0.109, sum(theta), 0.1, log = TRUE)
  expect_equal(ilike::evaluate_log(recipe, parameters = point), exact, tolerance = 1e-10)
  checked = ilike::check_gradient(recipe, point)
  expect_true(all(checked$error < 1e-5))
  # gradient = autodiff differentiates the user's function in theta, not through the reparameterisation: refused
  expect_error(ilike::compile(as_cpp_plane_file("autodiff(finite_difference)")),
               "write the gradient as a C\\+\\+ function, cpp::g")
})

# A and B are written as datasets: as attributes (limited to 64 KB) the output
# of a model with d = 100 could not be written (B has 100 x 99 numbers)
test_that("the output of a reparameterised model with d = 100 has theta = A a + B i", {
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { vector one = rep(1, 100) }",
               "data { ybar = 0.1 }",
               "model {",
               "  for (j in 1:100) theta[j] ~ norm(0, 1)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 20)",
               "  g <- t(one) %*% theta",
               "  ybar ~ norm(g[1], 0.1)",
               "}",
               "algorithm mcmc {",
               "  move mi = metropolis_hastings(prior(i))",
               "  move ma = metropolis(norm_rw(a, 0.05))",
               "  termination = iterations(20)",
               "}"), f)
  recipe = ilike::compile(f)
  results = tempfile()
  ilike::MCMC(recipe, results_name = basename(results), results_path = dirname(results), seed = 1)
  out = ilike::load_mcmc_output(results, wide = TRUE)
  A = recipe$reparameterisation$A; B = recipe$reparameterisation$B
  theta = as.matrix(out[paste0("a_", 1)]) %*% t(A) + as.matrix(out[paste0("i_", 1:99)]) %*% t(B)
  expect_equal(unname(as.matrix(out[paste0("theta_", 1:100)])), unname(theta), tolerance = 1e-12)
  unlink(results, recursive = TRUE)
})

# AS5 (owner, 2026-12-04: "via theta"): integrate i takes in a likelihood
# written in C++ when it reads the reparameterised theta (theta = A a + B i
# depends on i); AS-MH then runs on a model whose likelihood is C++ (the
# PDE and lensing models of the MCMC paper). Elsewhere such a function's
# reads are unknown, and integrate refuses, saying why.
test_that("integrate i takes in a likelihood written in C++ that reads the reparameterised theta", {
  algorithm = c("algorithm mcmc {", "  move ma = metropolis(norm_rw(a, 0.06))", "  termination = iterations(300)", "}")
  run = function(f)
  {
    results = tempfile()
    ilike::MCMC(ilike::compile(f), results_name = basename(results), results_path = dirname(results), seed = 3)
    out = ilike::load_mcmc_output(results, wide = TRUE)
    unlink(results, recursive = TRUE)
    out$a_1
  }
  statements = run(as_asmh_file("is(points = 10)", 300))
  cpp = run(as_cpp_plane_file(extra = "  integrate i with is(points = 10)", algorithm = algorithm))
  expect_gt(length(unique(cpp)), 20)
  expect_equal(cpp, statements, tolerance = 1e-8)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 0.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
               "  integrate u with is(points = 10)", "  factor lik = density(log = cpp::loglik)", "}",
               "cpp {", "double loglik(const Parameters &parameters, const Data &data)",
               "{ return dnorm(data[\"y\"][0], parameters[\"u\"][0], 1.0); }", "}"), f)
  expect_error(ilike::compile(f), "taken in only when integrating out the model.s only parameter")
})

# R2a (dev/algorithms/active-subspaces.md): a subspace declared in an SMC
# algorithm section (subspace s = active_subspace(theta, …)), estimated before
# each step's moves from the weighted gradients of the likelihood (adaptive)
# or once from the initial particles (prior), and moves on its blocks
# (subspace = s.active | s.inactive): the model stays in theta. The 6-d
# linear-Gaussian model of the SMC paper's new_methods.tex: exact posterior
# and evidence.

as_lg_file = function(moves, sweep = NULL, k = "1", estimate = "adaptive", iterations = 5, prior = NULL)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               paste("constants { vector one = [1, 1, 1, 1, 1, 1]; vector h = [1, -1, 0.5, 0, 2, -0.5]; matrix S0 = [[1]];",
                     "matrix I6 = [[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]];",
                     "vector m0 = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3];",
                     "matrix C0 = [[2,0,0,0,0,0],[0,2,0,0,0,0],[0,0,2,0,0,0],[0,0,0,2,0,0],[0,0,0,0,2,0],[0,0,0,0,0,2]] }"),
               "data { y1 = 1.5; y2 = 0.4 }",
               "model {",
               if (is.null(prior)) "  for (j in 1:6) theta[j] ~ norm(0.3, 1.4142135623730951)" else prior,
               "  g1 <- t(one) %*% theta",
               "  y1 ~ norm(g1[1], 0.1)",
               "  g2 <- t(h) %*% theta",
               "  y2 ~ norm(g2[1], 2)",
               "}",
               "algorithm smc {",
               paste0("  subspace s = active_subspace(theta, k = ", k, ", estimate = ", estimate, ")"),
               paste0("  ", moves),
               if (!is.null(sweep)) paste0("  sweep = deterministic(", sweep, ")"),
               paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 0.003, 0.01, 0.03, 0.1, 0.3, 1])",
               "  resampling = ess(0.5)",
               "}"), f)
  f
}

as_lg_exact = function()
{
  m0 = rep(0.3, 6); S = diag(2, 6); H = rbind(rep(1, 6), c(1, -1, 0.5, 0, 2, -0.5)); R = diag(c(0.01, 4)); y = c(1.5, 0.4)
  V = solve(solve(S) + t(H) %*% solve(R) %*% H); m = V %*% (solve(S) %*% m0 + t(H) %*% solve(R) %*% y)
  C = H %*% S %*% t(H) + R; r = y - drop(H %*% m0)
  list(mean = drop(m), sd = sqrt(diag(V)), log_z = -0.5 * (2 * log(2 * pi) + determinant(C)$modulus[1] + drop(t(r) %*% solve(C) %*% r)))
}

as_lg_run = function(f, particles, seed)
{
  name = paste0("as_lg_", seed)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  log_z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = particles, seed = seed))
  o = ilike::load_smc_output(name, wide = TRUE)
  o = o[o$Target == max(o$Target), ]; o = o[o$Iteration == max(o$Iteration), ]
  w = exp(o$LogWeight - max(o$LogWeight)); w = w / sum(w)
  theta = as.matrix(o[paste0("theta_", 1:6)]); m = colSums(w * theta)
  list(log_z = log_z, mean = m, sd = sqrt(colSums(w * theta^2) - m^2))
}

as_lg_inactive = "move mi = metropolis_hastings(prior(theta, subspace = s.inactive))"
as_lg_rw = "move ma = metropolis(mvnorm_rw(theta, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"

test_that("moves on a subspace refuse what they cannot do", {
  compile_error = function(f, pattern) expect_error(ilike::compile(f), pattern)
  compile_error(as_lg_file(c(as_lg_inactive, "move ma = metropolis(mvnorm_rw(theta, cov = S0, subspace = t.active))"), "mi, ma"),
                "no subspace t in this algorithm")
  compile_error(as_lg_file(c(as_lg_inactive, "move ma = metropolis(mvnorm_rw(theta, cov = S0, subspace = s.middle))"), "mi, ma"),
                "names cannot contain")
  compile_error(as_lg_file("move mi = metropolis_hastings(pcn(theta, 0, 1, 0.5, subspace = s.inactive))"),
                "takes its mean and covariance from theta's prior")
  compile_error(as_lg_file("move mi = metropolis(prior(theta, subspace = s.inactive))"), "goes in metropolis_hastings")
  compile_error(as_lg_file(as_lg_inactive, prior = "  for (j in 1:6) theta[j] ~ unif(-5, 5)"), "needs theta's prior to be a Gaussian")
  compile_error(as_lg_file(as_lg_rw, k = "1.5"), "k is a number in \\(0, 1\\)")
})

test_that("adaptive AS-MwG-SMC runs with the model in theta", {
  r = as_lg_run(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", iterations = 1), 200, 1)
  expect_true(is.finite(r$log_z))
  expect_true(all(is.finite(r$mean)))
})

test_that("moves on a subspace have the exact posterior and evidence: prior draws, pCN, RW, MALA, HMC; adaptive, prior, a k schedule", {
  skip_on_cran()
  exact = as_lg_exact()
  # (three runs averaged: one run's error in a mean is about 0.05 sd)
  check = function(f, seed)
  {
    runs = lapply(seed + c(0, 100, 200), function(s) as_lg_run(f, 2000, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), 0.06)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.08)
  }
  check(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma"), 1)
  check(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "0.9", estimate = "prior"), 2)
  check(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "[1, 1, 2, 2, 3, 3]"), 3)
  check(as_lg_file(c("move mi = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.inactive))", as_lg_rw), "mi, ma"), 4)
  check(as_lg_file(c(as_lg_inactive, "move ma = metropolis_hastings(langevin(theta, S0, 1, subspace = s.active), smc_adapt = gaussian(1.65))"), "mi, ma"), 5)
  # (C1029) HMC's inverse mass is the particles' covariance of the active
  # coordinate at each target, and its step 1.2 d^(-1/4) in those units: the
  # coordinate's posterior sd goes from about 0.75 at the first tempered target
  # to 0.04 at the last, so a fixed step of 0.3 with the identity mass was
  # rejected 99.9% of the time at the end (energy errors of about 10^6)
  check(as_lg_file(c(as_lg_inactive, "move ma = metropolis_hastings(hmc(theta, step = 0.3, steps = 3, subspace = s.active), smc_adapt = gaussian(step_scale = 1.2))"), "mi, ma", iterations = 2), 6)
  # (AS9) k chosen by the inactive ESS (1, then 2 at the last targets)
  check(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(0.9)", iterations = 7), 7)
  # pcn on the active block (theta's prior given the inactive coordinates), its step tuned
  check(as_lg_file(c(as_lg_inactive, "move ma = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.active), smc_adapt = esjd(beta = [0.02, 1]))"), "mi, ma", iterations = 5), 8)
})

test_that("the points T in the output are those of the particles, as the reprojection left them", {
  # (the points of T are also the inner points of theta, written from the particles: the two must be the same)
  f = tempfile(fileext = ".ilike"); name = "as_points_stored"
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  for (order in c("", ", order = after_weighting"))
    for (iterations in 1:2)
    {
      writeLines(c("constants { vector h1 = [1, 1, 0.5]; vector m0 = [0.3, -0.2, 0.5]; matrix I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; matrix one = [[1]] }",
                   "data { y1 = 1.5 }", "model {", "  theta ~ mvnorm(m0, I3)", "  integrate theta with is(points = 4, anneal = inside, keep = true, as = T)",
                   "  g1 <- t(h1) %*% theta", "  y1 ~ norm(g1[1], 0.3)", "}",
                   "algorithm g {", "  subspace s = active_subspace(T, k = 1, estimate = adaptive)", "  move m = metropolis(mvnorm_rw(T, cov = one, subspace = s.active))",
                   paste0("  transformation = reproject(T, s", order, ")"), paste0("  termination = iterations(", iterations, ")"),
                   "  sequence = annealing(power, [0, 0.05, 0.3, 1])", "}"), f)
      suppressMessages(ilike::SMC(f, number_of_particles = 20, seed = 1, results_name = name, progress = FALSE))
      o = ilike::load_smc_output(name, wide = TRUE)
      n = ilike::load_smc_output(name, nesting_level = 1, factor = 2, wide = TRUE)
      T_rows = do.call(rbind, lapply(seq_len(nrow(o)), function(i) matrix(as.numeric(o[i, paste0("T_", 1:12)]), 4)))
      expect_equal(nrow(o), 60)
      expect_equal(T_rows, as.matrix(n[paste0("theta_", 1:3)]), tolerance = 1e-12, ignore_attr = TRUE)
      unlink(name, recursive = TRUE)
    }
})

# AS9: k = ess(floor = 0.2, particles, draws, grid, from): k_t the smallest k on
# the grid whose median (over members drawn from the weighted population) ESS
# fraction of the draws' weights l_t(c + A a + inactive draw from the prior
# given a) reaches the floor; written per target (SubspaceK_s, SubspaceESS_s)

as_lg_k = function(f, particles = 200, seed = 1)
{
  name = paste0("as_lg_k_", seed)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = particles, seed = seed))
  o = ilike::load_smc_output(name, wide = TRUE)
  unique(o[c("Target", "SubspaceK_s", "SubspaceESS_s")])
}

test_that("k = ess(...) refuses what it cannot do", {
  compile_error = function(k, pattern, prior = NULL) expect_error(ilike::compile(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = k, prior = prior)), pattern)
  compile_error("ess(1.5)", "the floor is a number in \\(0, 1\\)")
  compile_error("ess(0.2, grid = [3, 2])", "grid is a list of increasing whole numbers")
  compile_error("ess(0.2, from = 2)", "from = 1")
  compile_error("ess(0.2, draws = 1)", "draws is a whole number, at least 2")
  compile_error("ess(0.2)", "needs a Gaussian prior", prior = "  for (j in 1:6) theta[j] ~ unif(-5, 5)")
})

test_that("k = ess(...) chooses k by the inactive ESS and writes it per target", {
  # the model's likelihood reads two directions: with a high floor k reaches
  # 2 at the last target, where the inactive draws no longer change the
  # likelihood (ESS fraction 1); with a low floor k stays 1
  # (each target's row: the k chosen from its reweighted generation, which
  # approximates it; none at the last target, where the run ends without a move)
  high = as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(0.9)", iterations = 7))
  expect_equal(high$SubspaceK_s, c(1, 1, 1, 1, 2, NA))
  expect_equal(high$SubspaceESS_s[5], 1, tolerance = 1e-12)
  expect_true(all(high$SubspaceESS_s[1:5] >= 0.9))
  low = as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(0.1, from = 1, particles = 20, draws = 50)", iterations = 7))
  expect_equal(low$SubspaceK_s, c(rep(1, 5), NA))
  # no k on the grid reaches the floor: the largest is used, with a warning
  expect_warning(as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(0.99, grid = [1])", iterations = 7)),
                 "no k on the grid up to 1 reached the floor")  # the floor is 0.2 if left out (owner, 2026-12-06): the same run as ess(0.2)
  expect_identical(as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(particles = 20, draws = 50)", iterations = 7), 50),
                   as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "ess(0.2, particles = 20, draws = 50)", iterations = 7), 50))
})

# R2b: the low-rank-plus-prior preconditioner, smc_adapt = low_rank(s): the
# covariance of langevin / the mass of hmc on all of theta set before each
# step to A S_a A' + the prior's scale on the other directions

test_that("low_rank refuses a subspace the algorithm does not have", {
  expect_error(ilike::compile(as_lg_file("move m = metropolis_hastings(langevin(theta, I6, 0.6), smc_adapt = low_rank(t))")) |>
                 ilike::SMC_with_MCMC(number_of_particles = 20, seed = 1), "no subspace t in this algorithm")
})

test_that("SMC-MALA and SMC-HMC with the low-rank-plus-prior preconditioner have the exact posterior and evidence", {
  skip_on_cran()
  exact = as_lg_exact()
  check = function(f, seed)
  {
    runs = lapply(seed + c(0, 100, 200), function(s) as_lg_run(f, 2000, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), 0.06)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.08)
  }
  check(as_lg_file("move m = metropolis_hastings(langevin(theta, I6, 0.6), smc_adapt = low_rank(s))"), 11)
  check(as_lg_file("move m = metropolis_hastings(hmc(theta, step = 0.4, steps = 4), smc_adapt = low_rank(s, sd = 1.4142135623730951))", k = "2", iterations = 2), 12)
})

# R2c (route P): integrate i with is(points = N, as = P): the N points are the
# rows of a model variable P, each drawn from i's statements (P[n, ] ~ …), and
# the factor log (1/N) sum_n l^eta(., P[n, ]) (the power inside under
# anneal = inside): AS-SMC's extended target written as factors. A move on a
# holds the points (they are another variable); the refresh is
# metropolis_hastings(prior(P)); MALA and HMC on a use the factor's gradient
# sum_n w_n grad log l^eta. On the 3-d correlated Gaussian (i's prior reads a:
# its terms are factors of P, so the target stays exact).

as_g3_points_file = function(moves, sweep, iterations = 5, integrate = "is(points = 10, anneal = inside, as = P)")
{
  f = as_g3_smc_file(integrate, "[0, 0.05, 0.15, 0.3, 0.5, 0.75, 1]")
  l = readLines(f)
  l = l[!grepl("move m = ", l)]
  l = append(l, c(paste0("  ", moves), paste0("  sweep = deterministic(", sweep, ")")), after = grep("^algorithm smc", l))
  l = sub("termination = iterations\\(5\\)", paste0("termination = iterations(", iterations, ")"), l)
  writeLines(l, f)
  f
}

test_that("integrate … with is(…, as = P) makes the points a variable, and refuses what it cannot do", {
  name = "as_points_short"
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  f = as_g3_points_file(c("move r = metropolis_hastings(prior(P))", "move ma = metropolis_hastings(langevin(a, 1, 0.6))"), "r, ma", iterations = 1)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f, constants = as_g3_e1), results_name = name,
                                        number_of_particles = 50, seed = 1, constants = as_g3_e1))
  o = ilike::load_smc_output(name, wide = TRUE)
  expect_true(all(paste0("P_", 1:20) %in% names(o)))   # (10 points of a 2-d i)
  expect_error(ilike::compile(as_g3_points_file("move ma = metropolis(norm_rw(a, 0.8))", "ma",
                                                integrate = "smc(particles = 10, move = metropolis_hastings(prior(i)), termination = iterations(1), anneal = inside, as = P)"),
                              constants = as_g3_e1), "goes with is")
  expect_error(ilike::compile(as_g3_points_file("move ma = metropolis(norm_rw(a, 0.8))", "ma", integrate = "is(points = 10, as = 3)"),
                              constants = as_g3_e1), "as names the new variable")
})

# the points are a variable, so the factor draws nothing along a trajectory:
# hmc and nuts are not refused as they are with an estimate that simulates
test_that("hmc and nuts run with the points as a variable, and bps without the warning about estimates", {
  for (move in c("metropolis_hastings(hmc(a, step = 0.4, steps = 3))", "nuts(a, 0.4)", "bps(a, 0.5)"))
  {
    r = ilike::compile(as_g3_points_file(c("move r = metropolis_hastings(prior(P))", paste("move ma =", move)), "r, ma", iterations = 1), constants = as_g3_e1)
    expect_no_warning(expect_no_error(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 50, seed = 1))))
  }
})

test_that("AS-SMC with the points as a variable: refresh with RW, MALA, HMC or NUTS on a has the exact posterior and evidence", {
  skip_on_cran()
  exact = as_g3_tempered(1)
  check = function(moves, iterations, seed)
  {
    r = as_smc_summary(ilike::compile(as_g3_points_file(c("move r = metropolis_hastings(prior(P))", moves), "r, ma", iterations),
                                      constants = as_g3_e1), paste0("as_points_", seed), 2000, seed)
    expect_lt(abs(r[["log_z"]] - exact[["log_z"]]), 0.1)
    expect_equal(unname(r[c("mean", "sd")]), unname(exact[c("mean", "sd")]), tolerance = 0.05)
  }
  check("move ma = metropolis(norm_rw(a, 0.8))", 5, 1)
  check("move ma = metropolis_hastings(langevin(a, 1, 0.6))", 5, 2)
  check("move ma = metropolis_hastings(hmc(a, step = 0.4, steps = 3))", 2, 3)
  check("move ma = nuts(a, 0.4)", 2, 6)
  # (C440) the step tuned by esjd
  check("move ma = metropolis_hastings(langevin(a, 1, 1), smc_adapt = esjd(scale = [0.05, 2]))", 5, 4)
  check("move ma = metropolis_hastings(hmc(a, step = 0.4, steps = 3), smc_adapt = esjd(step = [0.05, 1.5], steps = [3, 3]))", 2, 5)
})

# (C440) esjd with the points as a variable: the factor supports the copies
# mode (it draws only its resampling variables; its rich generation is
# repointed), so sequential and parallel runs are the same
test_that("esjd tunes moves on a with the points as a variable, the same in parallel", {
  f = as_g3_points_file(c("move r = metropolis_hastings(prior(P))",
                          "move ma = metropolis_hastings(langevin(a, 1, 1), smc_adapt = esjd(scale = [0.05, 2]))"), "r, ma", iterations = 2)
  r = ilike::compile(f, constants = as_g3_e1)
  z1 = suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 100, seed = 3, parallel = FALSE))
  z2 = suppressWarnings(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 100, seed = 3, parallel = TRUE)))
  expect_identical(z1, z2)
})

# AS7: adaptive AS-SMC with reprojection, a TSMC transformation
# (transformation = reproject(T, s)): the points T of integrate theta with
# is(…, as = T), sharing their active part in the subspace s of T, which the
# reprojection estimates from every point's gradient and weight; u drawn by
# the points' weights, T_u kept, the other rows drawn again in the new basis
# (weight 1); then refresh and moves on a. On the 6-d linear-Gaussian model.

as_lg_points_file = function(moves, sweep, k = "1", iterations = 5, transformation = "reproject(T, s)", subspace = "T", estimate = "adaptive")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { vector one = [1, 1, 1, 1, 1, 1]; vector h = [1, -1, 0.5, 0, 2, -0.5]; matrix S0 = [[1]] }",
               "data { y1 = 1.5; y2 = 0.4 }",
               "model {",
               "  for (j in 1:6) theta[j] ~ norm(0.3, 1.4142135623730951)",
               "  integrate theta with is(points = 10, anneal = inside, keep = true, as = T)",
               "  g1 <- t(one) %*% theta",
               "  y1 ~ norm(g1[1], 0.1)",
               "  g2 <- t(h) %*% theta",
               "  y2 ~ norm(g2[1], 2)",
               "}",
               "algorithm smc {",
               paste0("  subspace s = active_subspace(", subspace, ", k = ", k, ", estimate = ", estimate, ")"),
               if (!is.null(transformation)) paste0("  transformation = ", transformation),
               paste0("  ", moves), paste0("  sweep = deterministic(", sweep, ")"),
               paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 0.003, 0.01, 0.03, 0.1, 0.3, 1])",
               "  resampling = ess(0.5)",
               "}"), f)
  f
}

as_lg_points_run = function(f, particles, seed)
{
  name = paste0("as_lg_points_", seed)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  log_z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = particles, seed = seed))
  dirs = list.dirs(file.path(name, "ilike_smc", "iteration1"), recursive = FALSE)
  factor = as.integer(sub(".*factor([0-9]+)_smc$", "\\1", dirs[grepl("_smc$", dirs)]))
  n = ilike::load_smc_output(name, nesting_level = 1, factor = factor, wide = TRUE)
  n = n[(n$ExternalTarget == max(n$ExternalTarget)) & (n$ExternalIteration == max(n$ExternalIteration)), ]
  w = exp(n$LogWeight); theta = as.matrix(n[paste0("theta_", 1:6)]); m = colSums(w * theta)
  list(log_z = log_z, mean = m, sd = sqrt(colSums(w * theta^2) - m^2))
}

as_lg_refresh = "move r = metropolis_hastings(prior(T, subspace = s.inactive))"

test_that("reproject refuses what it cannot do, and adaptive AS-SMC runs", {
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  expect_error(ilike::compile(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", transformation = "reproject(T, s, order = sideways)")),
               "order = before_weighting \\| after_weighting")
  r = as_lg_points_run(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", iterations = 2, transformation = "reproject(T, s, order = after_weighting)"), 100, 2)
  expect_true(is.finite(r$log_z))
  expect_error(ilike::compile(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", transformation = "reproject(T, t)")), "no subspace t")
  expect_error(ilike::compile(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", transformation = "rotate(T, s)")), "the only transformation")
  r = as_lg_points_run(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", iterations = 1), 100, 1)
  expect_true(is.finite(r$log_z))
  expect_true(all(is.finite(r$mean)))
})

test_that("k = ess(...) in adaptive AS-SMC chooses k from the kept points", {
  # (AS9) the reprojection's kept points and the particles' weights
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  points = as_lg_k(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "ess(0.5)", iterations = 7), particles = 100)
  expect_equal(points$SubspaceK_s, c(rep(1, 5), NA))
  expect_true(all(points$SubspaceESS_s[1:5] >= 0.5))
})

test_that("a schedule of k is used target by target, for the points of adaptive AS-SMC as for theta", {
  # (the initial reprojection, before the first target, does not use up k_1)
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  points = as_lg_k(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "[1, 2, 3, 4, 5, 5]", iterations = 7), particles = 50)
  expect_equal(points$SubspaceK_s, c(1, 2, 3, 4, 5, NA))
  theta = as_lg_k(as_lg_file(c(as_lg_inactive, as_lg_rw), "mi, ma", k = "[1, 2, 3, 4, 5, 5]", iterations = 7), particles = 50)
  expect_equal(theta$SubspaceK_s, c(1, 2, 3, 4, 5, NA))
})

test_that("integrate theta with is(…, as = T) takes in a likelihood written as a function when theta is the only parameter", {
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  statements = as_lg_points_file(c(as_lg_refresh, rw), "r, ma", iterations = 1)
  l = readLines(statements)
  l = l[!grepl("g1 <-|g2 <-|y1 ~|y2 ~", l)]
  l = append(l, "  factor lik = density(log = cpp::loglik, gradient = cpp::gradlik)", after = grep("integrate theta", l))
  cpp = tempfile(fileext = ".ilike")
  writeLines(c(l, "cpp {", "double loglik(const Parameters &parameters, const Data &data)",
               "{", "  arma::colvec theta = arma::vectorise(parameters[\"theta\"]);",
               "  arma::colvec h = {1, -1, 0.5, 0, 2, -0.5};",
               "  return dnorm(data[\"y1\"][0], arma::accu(theta), 0.1) + dnorm(data[\"y2\"][0], arma::dot(h, theta), 2.0);", "}",
               "arma::mat gradlik(const std::string &variable, const Parameters &parameters, const Data &data)",
               "{", "  const arma::mat &x = parameters[\"theta\"];", "  arma::colvec theta = arma::vectorise(x);",
               "  arma::colvec h = {1, -1, 0.5, 0, 2, -0.5};",
               "  arma::colvec g = (data[\"y1\"][0] - arma::accu(theta)) / 0.01 + (data[\"y2\"][0] - arma::dot(h, theta)) / 4.0 * h;",
               "  return arma::reshape(arma::mat(g), x.n_rows, x.n_cols);", "}", "}"), cpp)
  # one target: the two give the same run in what the likelihood sees (the
  # evidence, and the means of sum(theta) and h'theta). Not elsewhere: the
  # gradients span two directions only, so the basis estimate's null space,
  # where the inactive basis lies, is fixed by rounding, which the generated
  # gradient and this one do differently; the points then differ there (equally
  # exact draws), and over several targets the runs part.
  one_target = function(f) { l = sub("\\[0, 0.003, 0.01, 0.03, 0.1, 0.3, 1\\]", "[0, 1]", readLines(f)); g = tempfile(fileext = ".ilike"); writeLines(l, g); g }
  a = as_lg_points_run(one_target(statements), 100, 5)
  b = as_lg_points_run(one_target(cpp), 100, 5)
  h = c(1, -1, 0.5, 0, 2, -0.5)
  expect_equal(b$log_z, a$log_z, tolerance = 1e-8)
  expect_equal(c(sum(b$mean), sum(h * b$mean)), c(sum(a$mean), sum(h * a$mean)), tolerance = 1e-8)
})

test_that("adaptive AS-SMC with reprojection has the exact posterior and evidence: RW, MALA, HMC on a", {
  skip_on_cran()
  exact = as_lg_exact()
  check = function(f, seed, particles = 1000)
  {
    runs = lapply(seed + c(0, 100, 200), function(s) as_lg_points_run(f, particles, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), 0.05)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.1)
  }
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma"), 21)
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "2"), 22)
  check(as_lg_points_file(c(as_lg_refresh, "move ma = metropolis_hastings(langevin(T, S0, 1, subspace = s.active), smc_adapt = esjd(scale = [0.05, 2]))"), "r, ma"), 23)
  # (C1029) gaussian() sets HMC's inverse mass to the particles' covariance of
  # a at each target (esjd then tunes the step in those units): with the
  # identity mass, 65-75% of the last target's transitions diverged
  check(as_lg_points_file(c(as_lg_refresh, "move ma = metropolis_hastings(hmc(T, step = 0.3, steps = 3, subspace = s.active), smc_adapt = [gaussian(), esjd(step = [0.05, 1.5], steps = [3, 3])])"), "r, ma", iterations = 2), 24, 2000)
  # (HMC, with 2 move iterations, has the noisiest evidence: 12 runs of 1000
  # particles gave an error of -0.052 +- 0.020, of 4000 -0.011 +- 0.010, so
  # 2000 particles here)
  # (AS10) the default is the SMC paper's order (the reprojection before the
  # new weights); the other order, and the paper's order with k by the ESS
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", transformation = "reproject(T, s, order = after_weighting)"), 25)
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "ess(0.9)", iterations = 7), 26)
  # (the paper's order with an adaptive temperature: at the first step the
  # previous target is the start of the schedule)
  f = as_lg_points_file(c(as_lg_refresh, rw), "r, ma")
  l = sub("sequence = annealing\\(power, .*\\)", "sequence = annealing(power, [0, 1])\n  target = cess(0.5)", readLines(f))
  writeLines(l, f)
  check(f, 27)
})

# AS11: prior AS-SMC with the points in theta's coordinates: a fixed subspace
# of T (estimate = prior), estimated once before the first moves from the
# likelihood's gradients at prior draws (draws = n) or at the initial points,
# and no reprojection (the basis and k do not change, so the points need none)

test_that("a fixed subspace of the points needs no reprojection; an adaptive one refuses to run without it", {
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  expect_error(as_lg_points_run(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", iterations = 1, transformation = NULL), 50, 1),
               "estimated again at each target by transformation = reproject\\(T, s\\)")
  for (estimate in c("prior, draws = 200", "prior"))
  {
    r = as_lg_points_run(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", iterations = 1, transformation = NULL, estimate = estimate), 100, 1)
    expect_true(is.finite(r$log_z))
    expect_true(all(is.finite(r$mean)))
  }
  k = as_lg_k(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "2", iterations = 2, transformation = NULL, estimate = "prior, draws = 200"), particles = 50)
  expect_true(all(k$SubspaceK_s[!is.na(k$SubspaceK_s)] == 2))
  expect_gte(sum(!is.na(k$SubspaceK_s)), 5)
})

test_that("prior AS-SMC with the points in theta has the exact posterior and evidence: RW, MALA on a; prior draws or the initial points", {
  skip_on_cran()
  exact = as_lg_exact()
  check = function(f, seed, particles = 1000)
  {
    runs = lapply(seed + c(0, 100, 200), function(s) as_lg_points_run(f, particles, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), 0.05)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.1)
  }
  # (4000 particles: without the reprojection the points change only by the
  # refresh, so the runs are noisier than adaptive AS-SMC's; over 6 runs of
  # 1000 the mean's errors were within 2 standard errors, about 0.025 each,
  # and with 4000 the largest was 0.021)
  rw = "move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active), smc_adapt = gaussian(2.38))"
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", transformation = NULL, estimate = "prior, draws = 1000"), 41, 4000)
  check(as_lg_points_file(c(as_lg_refresh, rw), "r, ma", k = "2", transformation = NULL, estimate = "prior"), 42, 4000)
  check(as_lg_points_file(c(as_lg_refresh, "move ma = metropolis_hastings(langevin(T, S0, 1, subspace = s.active), smc_adapt = esjd(scale = [0.05, 2]))"), "r, ma",
                          transformation = NULL, estimate = "prior, draws = 1000"), 43, 4000)
})

# AS12: the pseudo-marginal move on the points: a' by the proposal and every
# row's inactive part drawn fresh from the prior given a' (fresh = s.inactive),
# one proposal, accepted with p(a') l^(a') / p(a) l^(a)

as_lg_fresh_rw = "move ma = metropolis_hastings(mvnorm_rw(T, cov = S0, subspace = s.active, fresh = s.inactive), smc_adapt = gaussian(2.38))"

test_that("fresh = s.inactive refuses what it cannot do, and runs", {
  points_error = function(move, pattern) expect_error(ilike::compile(as_lg_points_file(move, "ma")), pattern)
  points_error("move ma = metropolis(mvnorm_rw(T, cov = S0, subspace = s.active, fresh = s.inactive), smc_adapt = gaussian(2.38))", "use metropolis_hastings")
  points_error("move ma = metropolis_hastings(hmc(T, step = 0.3, steps = 3, subspace = s.active, fresh = s.inactive))", "random walk or Langevin proposal, not hmc")
  points_error("move ma = metropolis_hastings(mvnorm_rw(T, cov = S0, fresh = s.inactive))", "goes with a move of s.active")
  points_error("move ma = metropolis_hastings(mvnorm_rw(T, cov = S0, subspace = s.active, fresh = s.active))", "fresh = s.inactive, the other block")
  expect_error(ilike::compile(as_lg_file("move ma = metropolis_hastings(mvnorm_rw(theta, cov = S0, subspace = s.active, fresh = s.inactive))", "ma")),
               "is for the points T of integrate theta")
  r = as_lg_points_run(as_lg_points_file(as_lg_fresh_rw, "ma", iterations = 1), 100, 1)
  expect_true(is.finite(r$log_z))
  r = as_lg_points_run(as_lg_points_file(as_lg_fresh_rw, "ma", iterations = 1, transformation = NULL, estimate = "prior, draws = 200"), 100, 1)
  expect_true(is.finite(r$log_z))
})

test_that("the pseudo-marginal move on the points has the exact posterior and evidence: adaptive and prior AS-SMC RW, and MALA", {
  skip_on_cran()
  exact = as_lg_exact()
  check = function(f, seed, particles = 1000)
  {
    runs = lapply(seed + c(0, 100, 200), function(s) as_lg_points_run(f, particles, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), 0.05)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.1)
  }
  # adaptive AS-SMC RW (reprojection), as the paper's: no separate refresh
  check(as_lg_points_file(as_lg_fresh_rw, "ma"), 51)
  # prior AS-SMC RW with the points in theta (AS11; 4000 particles, as above)
  check(as_lg_points_file(as_lg_fresh_rw, "ma", k = "2", transformation = NULL, estimate = "prior, draws = 1000"), 52, 4000)
  # pseudo-marginal MALA: the drift at the current points, the reverse drift at the fresh ones
  check(as_lg_points_file("move ma = metropolis_hastings(langevin(T, S0, 1, subspace = s.active, fresh = s.inactive), smc_adapt = esjd(scale = [0.05, 2]))", "ma"), 53)
})

# AS13 (dev/algorithms/active-subspaces.md): a subspace in an MCMC algorithm
# section, fixed for the chain and estimated once before it from the
# likelihood's gradients at prior draws (estimate = prior, draws = n): the
# MCMC paper's AS-MwG with theta as the variable (no reparameterised model).
# The 6-d linear-Gaussian model above, its exact posterior.

as_lg_mcmc_file = function(subspace, moves, iterations)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { vector one = [1, 1, 1, 1, 1, 1]; vector h = [1, -1, 0.5, 0, 2, -0.5]; matrix S0 = [[0.02]] }",
               "data { y1 = 1.5; y2 = 0.4 }",
               "model {",
               "  for (j in 1:6) theta[j] ~ norm(0.3, 1.4142135623730951)",
               "  g1 <- t(one) %*% theta",
               "  y1 ~ norm(g1[1], 0.1)",
               "  g2 <- t(h) %*% theta",
               "  y2 ~ norm(g2[1], 2)",
               "}",
               "algorithm mcmc {",
               paste0("  subspace s = active_subspace(theta, ", subspace, ")"),
               paste0("  ", moves),
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  f
}

as_lg_mcmc_mwg = c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))",
                   "move ma = metropolis(mvnorm_rw(theta, cov = S0, subspace = s.active))",
                   "sweep = deterministic(mi, ma)")

as_lg_mcmc_run = function(f, seed)
{
  name = paste0("as_lg_mcmc_", seed)
  unlink(name, recursive = TRUE)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = seed))
  o = ilike::load_mcmc_output(name, wide = TRUE)
  as.matrix(o[paste0("theta_", 1:6)])
}

test_that("a subspace in MCMC: refusals, and AS-MwG runs", {
  refused = function(subspace, pattern)
  {
    name = "as_lg_mcmc_refused"
    unlink(name, recursive = TRUE)
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    expect_error(suppressMessages(ilike::MCMC(ilike::compile(as_lg_mcmc_file(subspace, as_lg_mcmc_mwg, 10)), results_name = name, seed = 1)), pattern)
  }
  refused("k = 1, estimate = adaptive", "estimate = adaptive is for SMC")
  refused("k = 1, estimate = prior", "give draws = n")
  refused("k = [1, 2], estimate = prior, draws = 10", "in MCMC give one k")
  refused("k = ess(0.2), estimate = prior, draws = 10", "chooses k from an SMC's particles")
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_mcmc_mwg, 300), 1)
  expect_equal(dim(theta), c(300, 6))
  expect_true(all(is.finite(theta)))
})

test_that("a subspace from prior draws is the same for every seed, and not from the stream of seed 1", {
  # only the inactive part moves, so the active direction is the one that the chain never moves in
  direction = function(seed)
  {
    moves = c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))", "sweep = deterministic(mi)")
    x = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", moves, 50), seed)
    v = svd(diff(x), nv = 6)$v[, 6]
    v * sign(v[1])
  }
  one = direction(1)
  expect_equal(direction(2), one, tolerance = 1e-10)
  # the direction from 200 draws of a generator with seed 1, as a run with seed = 1 has
  shared = c(0.408417871158192, 0.407908897728830, 0.408290627800851, 0.408163384443511, 0.408672357872872, 0.408036141086170)
  expect_gt(max(abs(one - shared)), 1e-5)
  expect_equal(one, shared, tolerance = 0.01)
})

test_that("AS-MwG in MCMC with a prior subspace has the exact posterior", {
  skip_on_cran()
  exact = as_lg_exact()
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_mcmc_mwg, 20000), 61)[-(1:2000), ]
  expect_lt(max(abs(colMeans(theta) - exact$mean) / exact$sd), 0.1)
  expect_equal(unname(apply(theta, 2, sd)), exact$sd, tolerance = 0.1)
})

# AS13 step 3: AS-MwPG with theta as the variable. The inactive part drawn
# from the prior given the active one, then a conditional SMC on the active
# part with the inactive part held: first generation from the prior's a | i,
# the likelihood annealed with the paper's powers (s/6)^4, the kernel a random
# walk on s.active (kernel-only, C425), the reference made backwards.

as_lg_mwpg = function(kernel = "g", extra = "")
  c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive))",
    "move g = metropolis(mvnorm_rw(theta, cov = S0, subspace = s.active))",
    paste0("move ma = conditional_smc(theta, subspace = s.active, particles = 10, ",
           "sequence = annealing([0, 0.0007716049, 0.01234568, 0.0625, 0.1975309, 0.4822531, 1]), kernel = ", kernel, extra, ")"),
    "sweep = deterministic(mi, ma)")

test_that("AS-MwPG in MCMC: refusals, and a short run", {
  refused = function(moves, pattern)
  {
    name = "as_lg_mwpg_refused"
    unlink(name, recursive = TRUE)
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    expect_error(suppressMessages(ilike::MCMC(ilike::compile(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", moves, 10)),
                                              results_name = name, seed = 1)), pattern)
  }
  refused(sub("deterministic(mi, ma)", "deterministic(mi, g, ma)", as_lg_mwpg(kernel = "mi"), fixed = TRUE), "must move s.active")
  refused(sub("subspace = s.active, particles", "subspace = s.inactive, particles", as_lg_mwpg()), "subspace = s.active, the active part")
  refused(as_lg_mwpg(extra = ", waste_free = 2"), "waste_free on a subspace")
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_mwpg(), 200), 2)
  expect_equal(dim(theta), c(200, 6))
  expect_true(all(is.finite(theta)))
  # the inactive step and the conditional SMC both move theta
  expect_gt(mean(rowSums(abs(diff(theta))) > 0), 0.5)
})

test_that("AS-MwPG in MCMC with a prior subspace has the exact posterior", {
  skip_on_cran()
  exact = as_lg_exact()
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_mwpg(), 20000), 62)[-(1:2000), ]
  expect_lt(max(abs(colMeans(theta) - exact$mean) / exact$sd), 0.1)
  expect_equal(unname(apply(theta, 2, sd)), exact$sd, tolerance = 0.1)
})

# C459: pcn_mala on the inactive block (its reference Gaussian theta's prior
# given the active block, from the basis), as AS-MwG's inactive step
as_lg_pcn_mala_mwg = function(delta = "delta = 0.5")
  c(paste0("move mi = metropolis_hastings(pcn_mala(theta, ", delta, ", subspace = s.inactive))"),
    "move ma = metropolis(mvnorm_rw(theta, cov = S0, subspace = s.active))",
    "sweep = deterministic(mi, ma)")

test_that("pcn_mala on a subspace: refusals, and a short run", {
  name = "as_lg_pcn_mala_refused"
  unlink(name, recursive = TRUE)
  expect_error(suppressMessages(ilike::MCMC(ilike::compile(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_pcn_mala_mwg("delta = 0.5, mean = 0"), 10)),
                                            results_name = name, seed = 1)), "takes its mean and covariance from theta's prior")
  unlink(name, recursive = TRUE)
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_pcn_mala_mwg(), 300), 4)
  expect_equal(dim(theta), c(300, 6))
  expect_true(all(is.finite(theta)))
})

test_that("AS-MwG with pcn_mala on the inactive block has the exact posterior", {
  skip_on_cran()
  exact = as_lg_exact()
  theta = as_lg_mcmc_run(as_lg_mcmc_file("k = 1, estimate = prior, draws = 200", as_lg_pcn_mala_mwg(), 20000), 64)[-(1:2000), ]
  expect_lt(max(abs(colMeans(theta) - exact$mean) / exact$sd), 0.1)
  expect_equal(unname(apply(theta, 2, sd)), exact$sd, tolerance = 0.1)
})

# AS13 step 2: AS-MH in MCMC with the points in theta (integrate theta with
# is(…, as = T), a prior subspace of T, the pseudo-marginal move of AS12), and
# the fix of the prior points subspace (dev/bugs.md, 2026-12-08): the rows of
# T share an active part from the start and the prior correction
# -(N - 1) log p_a(a) is in the target with or without a reprojection. With
# k = 2 the subspace is span{1, h} exactly, so 1'theta depends on the active
# part alone: every row of T has the same 1'T_n.

as_lg_asmh_file = function(iterations, subspace = "k = 2, estimate = prior, draws = 1000", rho = "")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(
               "constants { vector one = [1, 1, 1, 1, 1, 1]; vector h = [1, -1, 0.5, 0, 2, -0.5]; matrix S0 = [[0.007, 0], [0, 1.2]] }",
               "data { y1 = 1.5; y2 = 0.4 }",
               "model {",
               "  for (j in 1:6) theta[j] ~ norm(0.3, 1.4142135623730951)",
               "  integrate theta with is(points = 10, as = T)",
               "  g1 <- t(one) %*% theta",
               "  y1 ~ norm(g1[1], 0.1)",
               "  g2 <- t(h) %*% theta",
               "  y2 ~ norm(g2[1], 2)",
               "}",
               "algorithm mcmc {",
               paste0("  subspace s = active_subspace(T, ", subspace, ")"),
               paste0("  move ma = metropolis_hastings(mvnorm_rw(T, cov = S0, subspace = s.active, fresh = s.inactive", rho, "))"),
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  f
}

# the chain's points (iterations x 10 x 6) and the posterior mean and sd from
# every point weighted by its likelihood (the paper's estimator)
as_lg_asmh_run = function(f, seed, burn_in = 0)
{
  name = paste0("as_lg_asmh_", seed)
  unlink(name, recursive = TRUE)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = seed))
  o = ilike::load_mcmc_output(name, wide = TRUE)
  o = o[o$Iteration > burn_in, ]
  P = array(as.matrix(o[paste0("T_", 1:60)]), c(nrow(o), 10, 6))   # T's elements by column
  h = c(1, -1, 0.5, 0, 2, -0.5)
  ll = sapply(1:10, function(n) dnorm(1.5, rowSums(P[, n, ]), 0.1, log = TRUE) + dnorm(0.4, drop(P[, n, ] %*% h), 2, log = TRUE))
  w = exp(ll - apply(ll, 1, max)); w = w / rowSums(w)
  m = sapply(1:6, function(j) mean(rowSums(w * P[, , j])))
  list(points = P, mean = m, sd = sqrt(sapply(1:6, function(j) mean(rowSums(w * P[, , j]^2))) - m^2))
}

test_that("AS-MH in MCMC: the rows of T share an active part from the start", {
  r = as_lg_asmh_run(as_lg_asmh_file(200), 1)
  sums = apply(r$points, c(1, 2), sum)
  expect_lt(max(apply(sums, 1, sd)), 1e-8)
  unlink("as_lg_asmh_refused", recursive = TRUE)
  expect_error(suppressMessages(ilike::MCMC(ilike::compile(as_lg_asmh_file(10, "k = 2, estimate = prior")), results_name = "as_lg_asmh_refused", seed = 1)),
               "give draws = n")
  unlink("as_lg_asmh_refused", recursive = TRUE)
})

test_that("prior AS-SMC: the rows of T share an active part from the start", {
  f = as_lg_points_file(as_lg_fresh_rw, "ma", k = "2", iterations = 1, transformation = NULL, estimate = "prior, draws = 1000")
  name = "as_lg_points_shared"
  unlink(name, recursive = TRUE)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = 50, seed = 1))
  dirs = list.dirs(file.path(name, "ilike_smc", "iteration1"), recursive = FALSE)
  factor = as.integer(sub(".*factor([0-9]+)_smc$", "\\1", dirs[grepl("_smc$", dirs)]))
  n = ilike::load_smc_output(name, nesting_level = 1, factor = factor, wide = TRUE)
  sums = rowSums(as.matrix(n[paste0("theta_", 1:6)]))
  spread = tapply(sums, list(n$ExternalTarget, n$ExternalIteration, n$ExternalIndex), sd)
  expect_lt(max(spread, na.rm = TRUE), 1e-8)
})

# C458: fresh_rho = r, the correlated pseudo-marginal AS-MH (each new point's
# inactive part a pCN step from the current point's)
test_that("AS-MH with fresh_rho: refusals, and rho = 0 is the plain move", {
  refused = function(rho, pattern)
  {
    unlink("as_lg_asmh_refused", recursive = TRUE)
    expect_error(suppressMessages(ilike::MCMC(ilike::compile(as_lg_asmh_file(10, rho = rho)), results_name = "as_lg_asmh_refused", seed = 1)), pattern)
    unlink("as_lg_asmh_refused", recursive = TRUE)
  }
  refused(", fresh_rho = 1", "a number in \\[0, 1\\)")
  plain = as_lg_asmh_run(as_lg_asmh_file(200), 3)$points
  zero = as_lg_asmh_run(as_lg_asmh_file(200, rho = ", fresh_rho = 0"), 3)$points
  expect_identical(zero, plain)
  moved = as_lg_asmh_run(as_lg_asmh_file(200, rho = ", fresh_rho = 0.9"), 3)$points
  expect_false(identical(moved, plain))
})

test_that("correlated pseudo-marginal AS-MH (fresh_rho = 0.9) has the exact posterior", {
  skip_on_cran()
  exact = as_lg_exact()
  r = as_lg_asmh_run(as_lg_asmh_file(60000, rho = ", fresh_rho = 0.9"), 73, burn_in = 5000)
  expect_lt(max(abs(r$mean - exact$mean) / exact$sd), 0.1)
  expect_equal(r$sd, exact$sd, tolerance = 0.03)
})

test_that("AS-MH in MCMC and prior AS-SMC with many moves have the exact posterior", {
  skip_on_cran()
  exact = as_lg_exact()
  r = as_lg_asmh_run(as_lg_asmh_file(60000), 71, burn_in = 5000)
  expect_lt(max(abs(r$mean - exact$mean) / exact$sd), 0.1)
  expect_equal(r$sd, exact$sd, tolerance = 0.03)
  # prior AS-SMC with 50 moves per target: the moves' target, not only the
  # reweighting of the initial points (the case that hid the fault)
  f = as_lg_points_file(as_lg_fresh_rw, "ma", k = "2", iterations = 50, transformation = NULL, estimate = "prior, draws = 1000")
  runs = lapply(72 + c(0, 100, 200), function(s) as_lg_points_run(f, 1000, s))
  sdv = rowMeans(sapply(runs, `[[`, "sd"))
  expect_equal(unname(sdv), exact$sd, tolerance = 0.025)
  expect_lt(max(abs(rowMeans(sapply(runs, `[[`, "mean")) - exact$mean) / exact$sd), 0.08)
})

# C460: esjd tunes pcn's beta = sqrt(1 - rho^2), pcn_mala's delta and the
# correlated pseudo-marginal's beta (esjd(fresh = …)) per particle in SMC, as
# a random walk's scale: pcn and pcn_mala on all of theta (the prior as the
# reference) and on the inactive block, and the fresh points of the
# pseudo-marginal move. On the 6-d linear-Gaussian model.

as_lg_pcn = "move m = metropolis_hastings(pcn(theta, mean = m0, cov = C0, rho = 0.5), smc_adapt = esjd(beta = [0.05, 1]))"
as_lg_pcn_mala = "move m = metropolis_hastings(pcn_mala(theta, mean = m0, cov = C0, delta = 0.5), smc_adapt = esjd(delta = [0.01, 2]))"
as_lg_pcn_inactive = "move mi = metropolis_hastings(pcn(theta, rho = 0.5, subspace = s.inactive), smc_adapt = esjd(beta = [0.05, 1]))"
as_lg_pcn_mala_inactive = "move mi = metropolis_hastings(pcn_mala(theta, delta = 0.5, subspace = s.inactive), smc_adapt = esjd(delta = [0.01, 2]))"
as_lg_fresh_tuned = "move ma = metropolis_hastings(mvnorm_rw(T, cov = S0, subspace = s.active, fresh = s.inactive), smc_adapt = [gaussian(2.38), esjd(fresh = [0.05, 1])])"

test_that("esjd for pcn, pcn_mala and fresh points refuses what it cannot do, and runs", {
  run_error = function(f, pattern) expect_error(as_lg_run(f, 50, 1), pattern)
  run_error(as_lg_file(sub("beta = \\[0.05, 1\\]", "beta = [0.05, 1.5]", as_lg_pcn)), "beta = \\[lower, upper\\] with upper <= 1")
  run_error(as_lg_file(sub("esjd\\(beta = \\[0.05, 1\\]\\)", "esjd(scale = [0.5, 1])", as_lg_pcn)), "pcn is tuned by beta")
  run_error(as_lg_file(sub("delta = \\[0.01, 2\\]", "delta = [0.01, 3]", as_lg_pcn_mala)), "delta = \\[lower, upper\\] with upper <= 2")
  run_error(as_lg_file(sub("esjd\\(delta = \\[0.01, 2\\]\\)", "gaussian()", as_lg_pcn_mala)), "pcn_mala's covariance is its reference")
  run_error(as_lg_file(sub("gaussian\\(2.38\\)", "esjd(beta = [0.1, 1])", as_lg_rw), "ma"), "beta = \\[lower, upper\\] tunes pcn")
  run_error(as_lg_file(sub("gaussian\\(2.38\\)", "esjd(fresh = [0.1, 1])", as_lg_rw), "ma"), "tunes the correlation of a move with fresh = s.inactive")
  expect_error(ilike::compile(as_lg_file(c("move mi = metropolis_hastings(prior(theta, subspace = s.inactive), smc_adapt = esjd(beta = [0.1, 1]))", as_lg_rw), "mi, ma")),
               "has nothing to tune")
  run_error(as_lg_file(sub("beta = \\[0.05, 1\\]", "beta = [0.05, 1], initial = sideways", as_lg_pcn)), "initial is \"uniform\" or \"log_uniform\"")
  expect_true(is.finite(as_lg_run(as_lg_file(sub("beta = \\[0.05, 1\\]", "beta = [0.001, 1], initial = log_uniform", as_lg_pcn), iterations = 1), 100, 1)$log_z))
  for (f in list(as_lg_file(as_lg_pcn, iterations = 1), as_lg_file(as_lg_pcn_mala, iterations = 1),
                 as_lg_file(c(as_lg_pcn_inactive, as_lg_rw), "mi, ma", iterations = 1), as_lg_file(c(as_lg_pcn_mala_inactive, as_lg_rw), "mi, ma", iterations = 1)))
    expect_true(is.finite(as_lg_run(f, 100, 1)$log_z))
  expect_true(is.finite(as_lg_points_run(as_lg_points_file(as_lg_fresh_tuned, "ma", iterations = 1), 100, 1)$log_z))
})

test_that("pcn, pcn_mala and fresh points tuned by esjd have the exact posterior and evidence", {
  skip_on_cran()
  exact = as_lg_exact()
  check = function(runner, f, seed, particles = 2000, runs = 3, mean_tolerance = 0.06)
  {
    runs = lapply(seed + 100 * (seq_len(runs) - 1), function(s) runner(f, particles, s))
    m = rowMeans(sapply(runs, `[[`, "mean")); sdv = rowMeans(sapply(runs, `[[`, "sd")); log_z = mean(sapply(runs, `[[`, "log_z"))
    expect_lt(max(abs(m - exact$mean) / exact$sd), mean_tolerance)
    expect_equal(sdv, exact$sd, tolerance = 0.04, ignore_attr = TRUE)
    expect_lt(abs(log_z - exact$log_z), 0.1)
  }
  check(as_lg_run, as_lg_file(as_lg_pcn), 81)
  # (pcn_mala's drift preconditioned by the prior mixes slowly where y1 pins
  # one direction to sd 0.1: with 5 moves per target the sds are 5% short,
  # with delta fixed as with delta tuned; with 20 its error in a mean is about
  # 0.06 sd per run, so 6 runs; over 12 runs no bias: within 1.5 se of the
  # exact means, sds within 1%, tuned or fixed)
  check(as_lg_run, as_lg_file(as_lg_pcn_mala, iterations = 20), 82, runs = 6, mean_tolerance = 0.08)
  check(as_lg_run, as_lg_file(c(as_lg_pcn_inactive, as_lg_rw), "mi, ma"), 83)
  check(as_lg_run, as_lg_file(c(as_lg_pcn_mala_inactive, as_lg_rw), "mi, ma"), 84)
  check(as_lg_points_run, as_lg_points_file(as_lg_fresh_tuned, "ma"), 85, 1000)
})

# (C5230) MCMC(): moves on a subspace with a screen. It was refused for a reason
# of SMC's (subspaces estimated from each step's particles); in MCMC the
# subspace is estimated once, from draws of the prior, before the chains start
as_screen_run = function(moves, name, iterations, algorithm = ilike::MCMC, ...)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 2 }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "  y ~ norm(theta[1] + theta[2], 0.3)", "  surrogate wide = cpp::wide", "}",
               "cpp {", "double wide(const Parameters &p, const Data &d) { return dnorm(d[\"y\"][0] + 0.4, p[\"theta\"][0] + p[\"theta\"][1], 0.8); }", "}",
               "algorithm m {", "  subspace s = active_subspace(theta, k = 1, estimate = prior, draws = 200)", paste0("  ", moves),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  suppressMessages(algorithm(ilike::compile(f), results_name = name, seed = 1, ...))
  o = ilike::load_mcmc_output(name)
  matrix(o$Value[o$ParameterName == "theta"], ncol = 3, byrow = TRUE)
}
as_screen_active = "move a = metropolis(mvnorm_rw(theta, [[0.5]], subspace = s.active)%s)"
as_screen_inactive = "move i = metropolis_hastings(prior(theta, subspace = s.inactive)%s)"

test_that("MCMC takes a screen beside a subspace; SMC still refuses it", {
  both = sprintf(c(as_screen_active, as_screen_inactive), ", screen = [wide]")
  expect_equal(dim(as_screen_run(both, "as_screen", 50)), c(50, 3))
  # neither the surrogate nor the likelihood changes along the inactive part (theta1 + theta2 stays), so with both
  # stages every draw of that move is accepted
  x = as_screen_run(sprintf(as_screen_inactive, ", screen = [wide]"), "as_screen", 500)
  expect_true(all(rowSums(diff(x) != 0) > 0))
  expect_lt(diff(range(x[, 1] + x[, 2])), 1e-10)
  expect_error(as_screen_run(both, "as_screen", 2, algorithm = ilike::SMC_with_MCMC, number_of_particles = 20), "subspaces are estimated from each step's particles")
})

test_that("MCMC with a screen and a subspace has the exact posterior", {
  skip_on_cran()
  # theta ~ N(0, I), y = 2 ~ N(theta1 + theta2, 0.3)
  v = 1 / 2.09
  for (screened in list(c(", screen = [wide]", ""), rep(", screen = [wide]", 2)))
  {
    x = as_screen_run(c(sprintf(as_screen_active, screened[1]), sprintf(as_screen_inactive, screened[2])), "as_screen_long", 100000)
    expect_lt(max(abs(colMeans(x) - c(2 * v, 2 * v, 0))), 0.03)
    expect_equal(apply(x, 2, sd), sqrt(c(1 - v, 1 - v, 1)), tolerance = 0.02)
  }
})

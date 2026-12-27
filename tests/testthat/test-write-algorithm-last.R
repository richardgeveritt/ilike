# write_algorithm(): score_fit() by each particle of SMC, simulated tempering with moves in random order, the held path of
# a filter whose state has several transitions, and the estimate of an unknown constant along a path of earlier draws.

wll_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wll_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}

test_that("simulated tempering with moves in random order is written, and gives the right answer", {
  skip_on_cran()
  f = wll_file(c("data { y = [0.5, 1.2] }", "model {", "  s ~ norm(0, 1)", "  t ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ norm(s + t, 1)", "}", "algorithm mcmc {", "  move a = metropolis(norm_rw(s, 1))", "  move b = metropolis(norm_rw(t, 1))",
                 "  weights = [0.3, 0.7]", "  termination = iterations(30000)", "  sequence = annealing(power, [0, 1], factors = [y])", "}"))
  grid = c(0, 0.1, 0.4, 1)
  wll_written(ilike::write_algorithm(ilike::path_sampling(f, method = "tempering", grid = grid), format = "markdown"),
              c("One iteration is, each with probability $\\frac{1}{2}$, one of these:", "Change $X$ by one of the moves below, drawn as said there", "$\\left(0.3, 0.7\\right)$"))
  # (before, the move along the path was never made with weights = [...])
  r = suppressMessages(ilike::path_sampling(f, method = "tempering", grid = grid, seed = 1))
  S = matrix(2, 2, 2) + diag(2); y = c(0.5, 1.2)
  expect_lt(abs(r$Estimate + 0.5 * (2 * log(2 * pi) + log(det(S)) + sum(y * solve(S, y)))), 4 * r$StandardError)
  expect_lt(r$StandardError, 0.05)
  visits = attr(r, "visits")$Visits
  expect_gt(min(visits) / sum(visits), 0.1)
})

test_that("score_fit in a chain, and the path of a part of a state, are written out", {
  file = function(sequence = NULL) wll_file(c("model {", "  v ~ norm(0, 3)", "  x ~ norm(0, 1)", "  factor l += -0.5 * exp(-v) * x^2 - 0.5 * v", "}", "algorithm a {",
    "  move m = nuts([v, x], step = 0.2, metric = hierarchical(upper = [v], lower = [x], features = [1, v]), adapt = score_fit())", "  termination = iterations(4)", sequence, "}"))
  wll_written(ilike::write_algorithm(ilike::MCMC(file(), initial_values = list(list(v = 0, x = 0))), format = "markdown"), "Adaptation, by `score_fit`")
  expect_error(suppressMessages(ilike::write_algorithm(ilike::SMC(file("  sequence = annealing(power, [0, 0.5, 1])"), number_of_particles = 50))), "Use smc_adapt")
  dir = tempfile(); dir.create(dir)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  v ~ norm(0.4, 0.7)", "  transition v = linear_gaussian(state = [x, v], matrix = [[0.4, 0.5]], covariance = 0.2, given = [x])", "  transition x = linear_gaussian(state = [v, x], matrix = [[0.9, 0.7]], covariance = 0.5)",
               "  factor o = linear_gaussian(data = y, state = [v, x], matrix = [[1, 0.5]], covariance = 0.4)", "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "algorithm f { }"), file.path(dir, "in.ilike"))
  text = function(path, start)
  {
    writeLines(c('import "in.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", paste0("  factor latent = pf(inner, particles = 10, path = ", path, ")"), "}", "algorithm mcmc {",
                 paste0("  move c = conditional_smc(", path, ")"), "  move r = metropolis(norm_rw(a, 0.2))", "  termination = iterations(4)", "}"), file.path(dir, "out.ilike"))
    ilike::write_algorithm(ilike::MCMC(file.path(dir, "out.ilike"), initial_values = list(start)), format = "markdown")
  }
  zero = matrix(0, 5, 1)
  part = text("x", list(a = 0.5, x = zero)); whole = text("[x, v]", list(a = 0.5, x = zero, v = zero))
  wll_written(part, c("`x`, `v` in the file", "The paths are of the whole state $x_{t}$, and $x$ is a part of it"))
  wll_written(whole, "`x`, `v` in the file")
  expect_false(grepl("is a part of it", whole, fixed = TRUE))
})

test_that("the estimate along a path of earlier draws is the one in the text", {
  f = function(weighting, extra = "") wll_file(c("data { x = [1, 1, 0, 1]; nb = [[2, 3], [1, 4], [1, 4], [2, 3]]; nn = [2, 2, 2, 2] }", "model {", "  beta ~ unif(0, 1)", paste0("  x ~ ising(beta, nb, nn, normaliser = sav(at = adaptive, path = nodes(neighbours = 2, generations = 3", extra, "), normalise = smc(particles = 50)))"), "}",
    "algorithm smc {", if (weighting == "marginal") "  kernel = norm_rw(beta, 0.1)" else "  move m = metropolis(norm_rw(beta, 0.1))", if (weighting == "marginal") "  weighting = marginal", "  sequence = annealing(power, [0, 0.5, 1])", "}"))
  text = function(...) ilike::write_algorithm(ilike::SMC(f(...), number_of_particles = 50), format = "markdown")
  wll_written(text("marginal"), c("Find the path $\\beta \\to c_{j_{1}} \\to \\cdots \\to c_{j_{q}} \\to \\hat{\\beta}$ with the smallest cost", "change before each step of the sampler", "a new draw is made there, shared by all the particles"))
  wll_written(text("invariant", ", exact = false"), c("The estimate of each particle is then made again from the $u$ that it has", "so the result is approximate"))
  # the path with the smallest cost, by every hop that the text allows (Floyd and Warshall)
  set.seed(8)
  for (r in 1:20)
  {
    n = 12; k = 2; C = matrix(rnorm(2 * n), n); root = rnorm(2); V = crossprod(matrix(rnorm(4), 2)) + 0.1 * diag(2); b = rnorm(2, 0, 2)
    P = rbind(C, root); cost = function(a, c) c((c - a) %*% V %*% (c - a))
    K = outer(1:(n + 1), 1:(n + 1), Vectorize(function(i, j) cost(P[i, ], P[j, ])))
    beyond = function(a, c) c((c - a) %*% V %*% (root - c)) > 0
    G = matrix(Inf, n + 1, n + 1)
    for (i in 1:(n + 1))
    {
      near = setdiff(order(K[i, ]), i)[1:k]; G[i, near] = K[i, near]; G[near, i] = K[i, near]
      if (i <= n)
      {
        G[i, n + 1] = G[n + 1, i] = K[i, n + 1]
        inside = Filter(function(j) j != i && beyond(C[i, ], C[j, ]), 1:n)
        if (length(inside) > 0) { j = inside[which.min(K[i, inside])]; G[i, j] = G[j, i] = K[i, j] }
      }
    }
    diag(G) = 0
    for (m in 1:(n + 1)) G = pmin(G, outer(G[, m], G[m, ], "+"))
    to = vapply(1:n, function(j) cost(b, C[j, ]), 1)
    inside = Filter(function(j) beyond(b, C[j, ]), 1:n)
    first = unique(c(order(to)[1:k], if (length(inside) > 0) inside[which.min(to[inside])]))
    tree = ilike:::path_tree_check(C, root, V, k, matrix(b, 1))
    expect_equal(as.numeric(tree$cost), G[1:n, n + 1], tolerance = 1e-6)
    expect_equal(tree$total, min(cost(b, root), to[first] + G[first, n + 1]), tolerance = 1e-6)
  }
})

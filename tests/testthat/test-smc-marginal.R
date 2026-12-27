# Marginal SMC (SMC_marginal; M1, dev/algorithms/unnormalised.md): each
# particle drawn from K around a resampled particle of the previous
# generation, weighted by the target over the mixture sum_j w_j K(. | theta_j)
# of the previous generation's own weights and positions.

marginal_smc_file = function() system.file("extdata", "lang_marginal_smc.ilike", package = "ilike")

# the model's exact values: y ~ N(0, I + 2), s = theta[1] + theta[2] | y ~ N(sum(y)/5.5, 1/5.5)
marginal_smc_exact = function() {
  y = c(1.2, 0.4, 2.1, 1.5, 0.9); n = length(y)
  S = diag(n) + 2
  list(log_evidence = -0.5*n*log(2*pi) - 0.5*as.numeric(determinant(S)$modulus) - 0.5*as.numeric(t(y) %*% solve(S) %*% y),
       mean = sum(y)/(0.5 + n), sd = sqrt(1/(0.5 + n)))
}

test_that("marginal SMC: the evidence and the posterior against the conjugate normal model's exact values", {
  skip_on_cran() # one long run
  on.exit(unlink("smc_marginal_normal", recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(marginal_smc_file()))
  exact = marginal_smc_exact()
  log_z = suppressMessages(ilike::SMC_marginal(recipe, number_of_particles = 2000, algorithm = "adaptive", seed = 1,
                                               results_name = "smc_marginal_normal"))
  expect_equal(as.numeric(log_z), exact$log_evidence, tolerance = 0.01)
  output = ilike::load_smc_output("smc_marginal_normal")
  last = output[output$Target == max(output$Target), ]
  expect_equal(unique(last$TargetParameters), "power=1;")
  first = last[last$Dimension == 1, ]
  second = last[last$Dimension == 2, ]
  w = exp(first$LogWeight - max(first$LogWeight)); w = w/sum(w)
  s = first$Value + second$Value
  m = sum(w*s)
  expect_equal(m, exact$mean, tolerance = 0.05)
  expect_equal(sqrt(sum(w*(s - m)^2)), exact$sd, tolerance = 0.1)
})

test_that("marginal SMC: the evidence estimate is unbiased (replicates against the exact evidence)", {
  skip_on_cran() # 60 short runs
  recipe = suppressMessages(ilike::compile(marginal_smc_file()))
  exact = marginal_smc_exact()
  # on the scale of Z: E[Z-hat] = Z (the log is biased down by Jensen)
  for (algorithm in c("adaptive", "fixed")) {
    z = sapply(1:30, function(s) exp(as.numeric(suppressMessages(
      ilike::SMC_marginal(recipe, number_of_particles = 100, algorithm = algorithm, seed = s))) - exact$log_evidence))
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)))
  }
})

test_that("marginal SMC: parallel = TRUE gives exactly the sequential run (random-walk and Langevin kernels)", {
  # the mixture's rows in parallel threads: each row the same sum in the same
  # order, so the runs are identical (600 particles: several chunks of rows).
  # mvnorm_rw, norm_rw and langevin take the whitened route; langevin with a
  # position-dependent metric (expanded_mean) the per-pair one
  random_walk = suppressMessages(ilike::compile(marginal_smc_file()))
  langevin = suppressMessages(ilike::compile(system.file("extdata", "lang_smc_backward.ilike", package = "ilike")))
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model { sigma ~ gamma(2, 1)", "  for (i in 1:3) y[i] ~ norm(0, sigma) }", "data { y = [0.5, -1.2, 0.8] }",
               "algorithm per_pair {", "  kernel = langevin(sigma, 1, 0.3, expanded_mean = TRUE)",
               "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
  per_pair = suppressMessages(ilike::compile(f))
  for (case in list(list(random_walk, "adaptive"), list(random_walk, "fixed"), list(langevin, "marginal"),
                    list(per_pair, "per_pair"))) {
    run = function(parallel) suppressMessages(ilike::SMC_marginal(case[[1]], algorithm = case[[2]], number_of_particles = 600,
                                                                  seed = 2, parallel = parallel))
    expect_identical(run(TRUE), run(FALSE))
  }
})

test_that("marginal SMC: the refusals", {
  recipe = suppressMessages(ilike::compile(marginal_smc_file()))
  # (target = ess(...) was refused here; everywhere since C3370. With cess the section runs)
  expect_true(is.finite(suppressMessages(ilike::SMC_marginal(recipe, number_of_particles = 100, algorithm = "by_cess", seed = 1))))
  # moves are not a kernel; a kernel is not a move
  expect_error(suppressMessages(ilike::SMC_marginal(recipe, number_of_particles = 10, algorithm = "moves", seed = 1)), "kernel = ")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(recipe, number_of_particles = 10, algorithm = "adaptive", seed = 1)), "SMC_marginal")
  # a kernel whose density is not checked, and a kernel with moves
  bad = function(algorithm) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("model { theta ~ norm(0, 1)", "  y ~ norm(theta, 1) }", "data { y = 1 }", algorithm), f)
    f
  }
  expect_error(suppressMessages(ilike::compile(bad("algorithm a { kernel = slice(theta) }"))), "norm_rw")
  # (TW-S2) moves beside a kernel rejuvenate with weighting = backward; marginal SMC refuses them when run
  with_moves = suppressMessages(ilike::compile(bad("algorithm a { kernel = norm_rw(theta, 1)\n move m = metropolis(norm_rw(theta, 1)) }")))
  expect_error(suppressMessages(ilike::SMC_marginal(with_moves, number_of_particles = 10, seed = 1)), "rejuvenat")
})

# (M1, dev/algorithms/unnormalised.md) Algorithm 1 of Everitt, Prangle,
# Maybank & Bell (2017, arXiv 1710.04382): marginal SMC with a SAV estimate of 1/Z
# whose auxiliary distribution is at the weighted mean of the previous
# generation, normaliser = sav(at = adaptive), on a 4 x 4 ising field,
# against enumeration. normalise = smc(…) removes log Z at each mean, so the
# evidence is the evidence itself.
marginal_ising = function(with_field, extra = "")
{
  g = lattice(4); e = unnormalised_edges(g)
  x = if (with_field) c(1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 0) else c(1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0)
  states = as.matrix(expand.grid(rep(list(0:1), 16)))
  S = apply(states, 1, function(z) { s = 2*z - 1; sum(s[e[, 1]] * s[e[, 2]]) }); M = rowSums(2*states - 1)
  tab = aggregate(rep(1, length(S)), list(S = S, M = M), sum)
  lse = function(v) max(v) + log(sum(exp(v - max(v))))
  sx = sum((2*x[e[, 1]] - 1) * (2*x[e[, 2]] - 1)); mx = sum(2*x - 1)
  if (with_field) {
    bg = seq(0.0025, 0.9975, by = 0.005); hg = seq(-3, 3, by = 0.005)
    lp = outer(bg, hg, Vectorize(function(b, h) b * sx + h * mx - lse(b * tab$S + h * tab$M + log(tab$x)) + dnorm(h, log = TRUE)))
    p = exp(lp - lse(lp))
    exact = list(log_evidence = lse(lp) + 2 * log(0.005), beta = sum(p * bg), h = sum(t(p) * hg))
    lines = c("  beta ~ unif(0, 1)", "  h ~ norm(0, 1)",
              paste0("  x ~ ising(beta, nb, nn, field = h, normaliser = sav(at = adaptive, normalise = smc(particles = 1000)", extra, "))"), "}",
              "algorithm msmc {", "  kernel = mvnorm_rw([beta, h], diag(2), smc_adapt = gaussian())")
  } else {
    bg = seq(0.00005, 0.99995, by = 0.0001)
    ll = sapply(bg, function(b) b * sx - lse(b * tab$S + log(tab$x)))
    exact = list(log_evidence = lse(ll) - log(length(ll)), beta = sum(exp(ll - lse(ll)) * bg))
    lines = c("  beta ~ unif(0, 1)",
              paste0("  x ~ ising(beta, nb, nn, normaliser = sav(at = adaptive, normalise = smc(particles = 1000)", extra, "))"), "}",
              "algorithm msmc {", "  kernel = norm_rw(beta, 0.1, smc_adapt = gaussian())")
  }
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { ", g$data, "; x = [", paste(x, collapse = ", "), "] }"), "model {", lines,
               "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "}",
               "algorithm mcmc {", "  move b = metropolis(norm_rw(beta, 0.3))", "  termination = iterations(10)", "}"), f)
  list(file = f, exact = exact)
}

marginal_weighted_means = function(results_name)
{
  output = ilike::load_smc_output(results_name)
  last = output[output$Target == max(output$Target), ]
  if ("Iteration" %in% names(last))
    last = last[last$Iteration == max(last$Iteration), ]
  sapply(split(last, last$ParameterName), function(l) { w = exp(l$LogWeight - max(l$LogWeight)); sum(w * l$Value) / sum(w) })
}

test_that("marginal SMC with sav(at = adaptive) (Algorithm 1): the evidence is unbiased and beta's posterior right, on a 4 x 4 ising field", {
  skip_on_cran() # 20 runs of about a second
  m = marginal_ising(FALSE)
  on.exit(unlink(c(m$file, "smc_marginal_ising"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(m$file))
  runs = lapply(1:20, function(s) {
    unlink("smc_marginal_ising", recursive = TRUE)
    z = as.numeric(suppressMessages(ilike::SMC_marginal(recipe, number_of_particles = 1000, algorithm = "msmc", seed = s,
                                                         results_name = "smc_marginal_ising")))
    c(z = exp(z - m$exact$log_evidence), beta = marginal_weighted_means("smc_marginal_ising")[["beta"]])
  })
  runs = do.call(rbind, runs)
  expect_lt(abs(mean(runs[, "z"]) - 1), 3*sd(runs[, "z"])/sqrt(nrow(runs)))
  expect_lt(abs(mean(runs[, "beta"]) - m$exact$beta), 0.02)
})

test_that("marginal SMC with sav(at = adaptive): beta and an external field h, against enumeration", {
  skip_on_cran() # one run of about 6 s
  m = marginal_ising(TRUE)
  on.exit(unlink(c(m$file, "smc_marginal_ising_field"), recursive = TRUE), add = TRUE)
  z = as.numeric(suppressMessages(ilike::SMC_marginal(suppressMessages(ilike::compile(m$file)), number_of_particles = 2000,
                                                       algorithm = "msmc", seed = 1, results_name = "smc_marginal_ising_field")))
  means = marginal_weighted_means("smc_marginal_ising_field")
  expect_lt(abs(z - m$exact$log_evidence), 0.2)
  expect_lt(abs(means[["beta"]] - m$exact$beta), 0.05)
  expect_lt(abs(means[["h"]] - m$exact$h), 0.04)
})

test_that("sav(at = adaptive) is refused outside SMC_marginal", {
  m = marginal_ising(FALSE)
  on.exit(unlink(c(m$file, "smc_marginal_ising_mcmc"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(m$file))
  expect_error(suppressMessages(ilike::MCMC(recipe, algorithm = "mcmc", results_name = "smc_marginal_ising_mcmc", seed = 1,
                                            initial_values = list(list(beta = 0.3)))), "SMC_marginal", fixed = TRUE)
  expect_error(suppressMessages(ilike::evaluate_log(recipe, parameters = list(beta = 0.3), algorithm = "mcmc", seed = 1)), "at = adaptive", fixed = TRUE)
})

# (M2, dev/algorithms/unnormalised.md) the path estimate of Everitt,
# Prangle, Maybank & Bell (2017, Algorithm 2): the search (a neighbour graph
# and Dijkstra), the estimate along a path with fresh draws at its points, and
# path marginal SMC with the cached draws
test_that("the path search finds the least score over all paths (Dijkstra against brute force)", {
  set.seed(3)
  points = matrix(runif(12), 6, 2); root = c(0.5, 0.5); V = matrix(c(2, 0.5, 0.5, 1), 2)
  score = function(a, b) { d = b - a; as.numeric(t(d) %*% V %*% d) }
  orders = function(v) if (length(v) <= 1) matrix(v, 1) else do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], orders(v[-i]))))
  brute = sapply(1:6, function(i) {
    best = score(points[i, ], root)
    for (m in 1:5) for (s in combn(setdiff(1:6, i), m, simplify = FALSE)) {
      o = orders(s)
      for (r in 1:nrow(o)) {
        p = c(i, o[r, ])
        best = min(best, sum(sapply(1:(length(p) - 1), function(j) score(points[p[j], ], points[p[j + 1], ]))) + score(points[p[length(p)], ], root))
      }
    }
    best
  })
  tree = ilike:::path_tree_check(points, root, V, 6, matrix(c(0.1, 0.9), 1))
  expect_lt(max(abs(tree$cost - brute)), 1e-8)
  # a new point: its best first point and the score of its whole path
  q = c(0.1, 0.9)
  expect_equal(tree$total, min(score(q, root), sapply(1:6, function(n) score(q, points[n, ]) + brute[n])), tolerance = 1e-8)
  # (C477) a point whose best path is the direct hop, though the root is not
  # among its nearest: with one neighbour, B's nearest is A and the root's is A,
  # so through the neighbour graph alone B would go B -> A -> root (score 2.16)
  far = ilike:::path_tree_check(rbind(c(1, 0), c(0.6, 1)), c(0, 0), diag(2), 1, matrix(c(0, 0), 1))
  expect_equal(far$cost, c(1, 1.36), tolerance = 1e-8)
  expect_equal(far$parent, c(0L, 0L))
})

test_that("the path estimate with fresh draws is unbiased for Z(root)/Z(theta), with the variance its hops give (4 x 4 ising)", {
  skip_on_cran() # 3000 estimates, each 10 exact draws
  m = marginal_ising(FALSE)
  on.exit(unlink(m$file), add = TRUE)
  g = lattice(4); e = unnormalised_edges(g)
  S = apply(as.matrix(expand.grid(rep(list(0:1), 16))), 1, function(z) { s = 2*z - 1; sum(s[e[, 1]] * s[e[, 2]]) })
  lZ = function(b) { a = b * S; max(a) + log(sum(exp(a - max(a)))) }
  VS = function(b) { w = exp(b * S - lZ(b)); sum(w * S^2) - sum(w * S)^2 }
  # from beta = 0.7 to 0.2 through 9 points on the way (in one dimension the
  # least score passes through all of them, in order)
  path = c(0.7, seq(0.65, 0.25, by = -0.05), 0.2)
  writeLines(c(readLines(m$file)[1:3], "  x ~ ising(beta, nb, nn, normaliser = sav(at = 0.3))", "}"), m$file)
  o = ilike:::path_estimate_check(suppressMessages(ilike::compile(m$file)), "x", list(beta = 0.7), matrix(path[2:10]), 0.2,
                                  matrix(VS(0.4)), neighbours = 20, reps = 3000, fresh = TRUE, seed = 1)
  expect_equal(o$hops, 10L)
  w = exp(o$log_estimates - (lZ(0.2) - lZ(0.7)))
  expect_lt(abs(mean(w) - 1), 3 * sd(w) / sqrt(length(w)))
  expect_equal(var(o$log_estimates), sum(diff(path)^2 * sapply(path[1:10], VS)), tolerance = 0.1)
})

test_that("path marginal SMC (sav(…, path = nodes(…)), cached draws): beta and h against enumeration", {
  skip_on_cran() # one run of about 2 s
  m = marginal_ising(TRUE, ", path = nodes(neighbours = 10, generations = 3)")
  on.exit(unlink(c(m$file, "smc_marginal_path"), recursive = TRUE), add = TRUE)
  z = as.numeric(suppressMessages(ilike::SMC_marginal(suppressMessages(ilike::compile(m$file)), number_of_particles = 1000,
                                                       algorithm = "msmc", seed = 1, results_name = "smc_marginal_path")))
  means = marginal_weighted_means("smc_marginal_path")
  expect_lt(abs(z - m$exact$log_evidence), 0.3)
  expect_lt(abs(means[["beta"]] - m$exact$beta), 0.05)
  expect_lt(abs(means[["h"]] - m$exact$h), 0.04)
})

test_that("sav(…, path = …): the refusals", {
  g = lattice(4)
  model = function(statement) {
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { ", g$data, "; x = [1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0] }"), "model {", "  lb ~ norm(-1, 0.5)",
                 "  beta ~ unif(0, 1)", statement, "}", "algorithm msmc {", "  kernel = mvnorm_rw([lb, beta], [[0.01, 0], [0, 0.01]])", "  sequence = annealing(power, [0, 1])",
                 "  target = cess(0.9)", "}"), f)
    f
  }
  expect_error(ilike::compile(model("  x ~ ising(beta, nb, nn, normaliser = sav(at = 0.3, path = nodes()))")), "at = adaptive", fixed = TRUE)
  expect_error(ilike::compile(model("  x ~ ising(beta, nb, nn, normaliser = sav(points = 2, at = adaptive, path = nodes()))")), "points = 1", fixed = TRUE)
  expect_error(ilike::compile(model("  x ~ ising(beta, nb, nn, normaliser = sav(at = adaptive, path = nodes(k = 2)))")), "neighbours", fixed = TRUE)
  # a log density not linear in the constant's parameter: no sufficient statistic
  f = model("  x ~ ising(exp(lb), nb, nn, normaliser = sav(at = adaptive, path = nodes()))")
  on.exit(unlink(c(f, "smc_marginal_nonlinear"), recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::SMC_marginal(suppressMessages(ilike::compile(f)), number_of_particles = 20, seed = 1,
                                                    results_name = "smc_marginal_nonlinear")), "not linear", fixed = TRUE)
})

# (C478) the search also joins each point to its nearest point inside the
# sphere on its hop to the root (the points that lower the score): in one
# dimension the least score runs through every point between, which the k
# nearest alone can miss when a tight cluster is joined only to itself
test_that("the path search reaches the least score in one dimension whatever the number of neighbours", {
  set.seed(1)
  nodes = matrix(c(rnorm(60, 0.4, 0.3), rnorm(60, 0.4, 0.05)))
  root = 0.41
  least = function(x) { between = nodes[(nodes - x) * (nodes - root) < 0]; 40 * sum(diff(sort(c(between, x, root)))^2) }
  tree = ilike:::path_tree_check(nodes, root, matrix(40), 2, matrix(c(0.0, 0.9)))
  expect_equal(tree$cost, sapply(nodes, least), tolerance = 1e-8)
  expect_equal(tree$total, sapply(c(0.0, 0.9), least), tolerance = 1e-8)
})

# (M3) exact = true (the default): the last step's paths remade with fresh
# draws at their points, so that with a fixed schedule the evidence is
# unbiased given the history; the replicates check it against enumeration
test_that("path marginal SMC with exact = true: the evidence is unbiased with a fixed schedule (4 x 4 ising)", {
  skip_on_cran() # 30 runs of about a second
  m = marginal_ising(FALSE, ", path = nodes(neighbours = 10, generations = 3, exact = true)")
  on.exit(unlink(c(m$file, "smc_marginal_exact"), recursive = TRUE), add = TRUE)
  lines = readLines(m$file)
  lines[grepl("sequence = annealing", lines)] = "  sequence = annealing(power, [0, 0.01, 0.04, 0.16, 0.36, 0.64, 1])"
  lines = lines[!grepl("target = cess", lines)]
  writeLines(lines, m$file)
  recipe = suppressMessages(ilike::compile(m$file))
  z = sapply(1:30, function(s) {
    unlink("smc_marginal_exact", recursive = TRUE)
    exp(as.numeric(suppressMessages(ilike::SMC_marginal(recipe, number_of_particles = 500, algorithm = "msmc", seed = s,
                                                         results_name = "smc_marginal_exact"))) - m$exact$log_evidence)
  })
  expect_lt(abs(mean(z) - 1), 3 * sd(z) / sqrt(length(z)))
})

test_that("sav(…, path = nodes(exact = …)) takes true or false", {
  m = marginal_ising(FALSE, ", path = nodes(exact = 1)")
  on.exit(unlink(m$file), add = TRUE)
  expect_error(ilike::compile(m$file), "exact = true | false", fixed = TRUE)
})

# (M4, dev/algorithms/unnormalised.md) the same factor in SMC with MCMC
# moves: the cache, theta_hat and the tree updated at each move stage (the
# particles reweighted for the change at their own draws), and the last step's
# paths remade with fresh draws
smc_moves_ising = function(normaliser)
{
  m = marginal_ising(FALSE)
  lines = readLines(m$file)
  lines[grepl("x ~ ising", lines)] = paste0("  x ~ ising(beta, nb, nn, normaliser = ", normaliser, ")")
  start = which(lines == "algorithm msmc {")
  lines = c(lines[1:(start - 1)], "algorithm smc {", "  move b = metropolis(norm_rw(beta, 0.1))", "  sequence = annealing(power, [0, 1])",
            "  target = cess(0.9)", "}")
  writeLines(lines, m$file)
  m
}

test_that("SMC with MCMC moves and sav(at = adaptive, path = nodes(…)): the evidence and beta against enumeration", {
  skip_on_cran() # 20 runs of under a second
  m = smc_moves_ising("sav(at = adaptive, path = nodes(), normalise = smc(particles = 1000))")
  on.exit(unlink(c(m$file, "smc_moves_path"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(m$file))
  runs = do.call(rbind, lapply(1:20, function(s) {
    unlink("smc_moves_path", recursive = TRUE)
    z = as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe, number_of_particles = 1000, seed = s, results_name = "smc_moves_path")))
    c(z = exp(z - m$exact$log_evidence), beta = marginal_weighted_means("smc_moves_path")[["beta"]])
  }))
  expect_lt(abs(mean(runs[, "z"]) - 1), 3*sd(runs[, "z"])/sqrt(nrow(runs)))
  expect_lt(abs(mean(runs[, "beta"]) - m$exact$beta), 0.01)
})

test_that("SMC with MCMC moves refuses sav(at = adaptive) without path", {
  m = smc_moves_ising("sav(at = adaptive)")
  on.exit(unlink(c(m$file, "smc_moves_refused"), recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(m$file)), number_of_particles = 20, seed = 1,
                                                     results_name = "smc_moves_refused")), "path = nodes", fixed = TRUE)
})

# SMC with moves and an adapting 1/Z: the weights gain an increment when
# theta_hat moves, and a step that does not resample carries them on
test_that("SMC with sav(at = adaptive, path = nodes(...)) and a rule that skips resampling has the exact evidence", {
  skip_on_cran()
  m = marginal_ising(FALSE, ", path = nodes(neighbours = 10, generations = 3)")
  L = readLines(m$file)
  unlink(m$file)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(L[seq_len(grep("^algorithm", L)[1] - 1)], "algorithm z {", "  move m = metropolis(norm_rw(beta, 0.15))",
               "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])", "  termination = iterations(2)", "  resampling = ess(0.5)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  z = sapply(1:2, function(s) as.numeric(suppressMessages(ilike::SMC(r, algorithm = "z", number_of_particles = 1000, seed = s))))
  expect_lt(abs(mean(z) - m$exact$log_evidence), 0.1)
})

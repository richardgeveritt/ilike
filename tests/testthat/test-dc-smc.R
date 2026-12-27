# Divide-and-conquer SMC (dev/algorithms/smc.md Q2, DC-a): SMC() with
# tree = node(…) in the section, on the hierarchical Gaussian model of
# lang_dc_smc.ilike, whose evidence and posterior are known exactly.

dc_file = system.file("extdata", "lang_dc_smc.ilike", package = "ilike")
dc_log_evidence = -31.46661
dc_posterior_mean = c(mu0 = -2.456630, mu1 = -1.869438, mu2 = -3.839438, mu3 = -3.117772, mu4 = -1.024438)
dc_posterior_sd = c(mu0 = 0.5469028, mu = 0.4183002)

# a copy of the model file with the algorithm sections given
dc_variant = function(sections)
{
  lines = readLines(dc_file)
  first = grep("^algorithm ", lines)[1]
  f = tempfile(fileext = ".ilike")
  writeLines(c(lines[seq_len(first - 1)], sections), f)
  f
}

test_that("divide-and-conquer SMC: a run is repeatable, and its tree is reported", {
  recipe = ilike::compile(dc_file)
  a = ilike::SMC(recipe, algorithm = "dc_sir", number_of_particles = 200, seed = 3)
  b = ilike::SMC(recipe, algorithm = "dc_sir", number_of_particles = 200, seed = 3)
  expect_identical(as.numeric(a), as.numeric(b))
  nodes = attr(a, "nodes")
  expect_equal(nrow(nodes), 5)
  expect_equal(nodes$parent, c(NA, 1L, 1L, 1L, 1L))
  expect_equal(nodes$elements, c("mu0", "mu[1]", "mu[2]", "mu[3]", "mu[4]"))
  # the evidence is the root's (the leaves' and the root's own)
  expect_equal(as.numeric(a), nodes$log_evidence[1])
  expect_true(is.finite(as.numeric(a)))
})

test_that("divide-and-conquer SMC: trees that are not decompositions, and settings it does not take, are refused", {
  refuse = function(tree, pattern, extra = character(0), ...)
  {
    f = dc_variant(c("algorithm a {", paste0("  tree = ", tree), extra, "  sequence = annealing(power, [0, 1])", "}"))
    on.exit(unlink(f))
    expect_error(ilike::SMC(f, number_of_particles = 20, seed = 1, ...), pattern)
  }
  refuse("node(mu0, nodes(mu), node(mu[2]))", "in two nodes")
  refuse("node(mu0, node(mu[1]), node(mu[2]))", "in no node")
  refuse("node(mu0, nodes(sigma))", "not drawn by the model's prior")
  refuse("node(mu0, nodes(mu))", "the weighting is each node's", weighting = "backward")
})

test_that("divide-and-conquer SMC: named nodes give the same run, and wrong node settings are refused", {
  run = function(lines, ...)
  {
    f = dc_variant(c("algorithm a {", lines, "  move m0 = metropolis(norm_rw(mu0, 0.5))",
                     "  for (j in 1:4) move m = metropolis(norm_rw(mu[j], 0.5))", "  sequence = annealing(power, [0, 0.5, 1])", "}"))
    on.exit(unlink(f))
    ilike::SMC(f, number_of_particles = 50, seed = 2, ...)
  }
  # a node named and used by name is the same node
  a = run("  tree = node(mu0, nodes(mu, prior = norm(0, 10)))")
  b = run(c("  node groups = nodes(mu, prior = norm(0, 10))", "  tree = node(mu0, groups)"))
  expect_identical(as.numeric(a), as.numeric(b))
  expect_identical(attr(a, "nodes"), attr(b, "nodes"))
  refuse = function(lines, pattern) expect_error(run(lines), pattern)
  refuse("  tree = node(mu0, nodes(mu), prior = norm(0, 10))", "the root has no artificial prior")
  refuse("  tree = node(mu0, nodes(mu, moves = [m0]))", "outside its subtree")
  refuse(c("  node g = nodes(mu)", "  tree = node(mu0, nodes(mu))"), "not used in the tree")
  refuse("  tree = node(mu0, nodes(mu, prior = norm(mu0, 1)))", "takes numbers")
  refuse("  tree = node(mu0, nodes(mu, steps = 3))", "no setting called steps")
  refuse("  tree = node(mu0, nodes(mu, moves = [m9]))", "not a move of the section")
})

test_that("divide-and-conquer SMC: tree = automatic builds the hierarchy's tree from the model", {
  recipe = ilike::compile(dc_file)
  # the same tree as the written one, and the same run
  expect_identical(ilike::dc_tree(recipe, "dc_automatic"), ilike::dc_tree(recipe, "dc_smc"))
  a = ilike::SMC(recipe, algorithm = "dc_automatic", number_of_particles = 50, seed = 4)
  b = ilike::SMC(recipe, algorithm = "dc_smc", number_of_particles = 50, seed = 4)
  expect_identical(as.numeric(a), as.numeric(b))
  # three levels: m, then a[s], then each school's b[c]
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [1.1, 0.8, 1.9, 2.2, -0.3, 0.1, 0.4, 0.2]; cls = [1, 1, 2, 2, 3, 3, 4, 4]; school = [1, 1, 2, 2] }",
               "model {", "  m ~ norm(0, 5)", "  for (s in 1:2) a[s] ~ norm(m, 1)", "  for (c in 1:4) b[c] ~ norm(a[school[c]], 1)",
               "  for (i in 1:8) y[i] ~ norm(b[cls[i]], 1)", "}",
               "algorithm a {", "  tree = automatic", "  sequence = annealing(power, [0, 1])", "}"), f)
  tree = ilike::dc_tree(f)
  expect_equal(tree$elements, c("m", "a[1]", "b[1]", "b[2]", "a[2]", "b[3]", "b[4]"))
  expect_equal(tree$parent, c(NA, 1L, 2L, 2L, 1L, 5L, 5L))
  expect_equal(sum(tree$terms), 15)
  expect_error(ilike::dc_tree(recipe, "dc_sir_missing"))
})

test_that("divide-and-conquer SMC: sibling nodes run in parallel give the same run", {
  recipe = ilike::compile(dc_file)
  for (algorithm in c("dc_smc", "dc_nodes"))
  {
    a = ilike::SMC(recipe, algorithm = algorithm, number_of_particles = 100, seed = 5)
    b = ilike::SMC(recipe, algorithm = algorithm, number_of_particles = 100, seed = 5, parallel = TRUE)
    expect_identical(as.numeric(a), as.numeric(b))
    expect_identical(attr(a, "nodes"), attr(b, "nodes"))
  }
})

test_that("divide-and-conquer SMC: a node with the backward or marginal weighting, and its refusals", {
  recipe = ilike::compile(dc_file)
  a = ilike::SMC(recipe, algorithm = "dc_backward", number_of_particles = 100, seed = 6)
  b = ilike::SMC(recipe, algorithm = "dc_backward", number_of_particles = 100, seed = 6)
  expect_identical(as.numeric(a), as.numeric(b))
  expect_true(is.finite(as.numeric(a)))
  run = function(lines, particles = 50)
  {
    f = dc_variant(c("algorithm a {", "  move k = metropolis_hastings(langevin(mu0, 1, 0.3))", "  move r = metropolis_hastings(norm_rw(mu0, 0.5))",
                     "  for (j in 1:4) move m = metropolis(norm_rw(mu[j], 0.5))", lines, "  sequence = annealing(power, [0, 0.5, 1])", "}"))
    on.exit(unlink(f))
    ilike::SMC(f, number_of_particles = particles, seed = 2)
  }
  # the marginal weighting (no moves beside its kernel) needs a kernel on all the node holds: with one on mu0
  # alone the root's evidence was 0.46 of the exact value
  expect_error(run("  tree = node(mu0, nodes(mu), weighting = marginal, kernel = r)"), "does not move mu")
  expect_error(run("  tree = node(mu0, nodes(mu), weighting = backward)"), "goes with kernel")
  expect_error(run("  tree = node(mu0, nodes(mu), weighting = backward, kernel = m)"), "metropolis_hastings")
  expect_error(run("  tree = node(mu0, nodes(mu, weighting = backward, kernel = k))"), "subtree only")
  all = "  move w = metropolis_hastings(mvnorm_rw([mu0, mu], [[0.2, 0, 0, 0, 0], [0, 0.1, 0, 0, 0], [0, 0, 0.1, 0, 0], [0, 0, 0, 0.1, 0], [0, 0, 0, 0, 0.1]]))"
  z = as.numeric(run(c(all, "  tree = node(mu0, nodes(mu), weighting = marginal, kernel = w)"), 2000))
  expect_lt(abs(z + 31.46661), 0.5)
  expect_error(run(c(all, "  tree = node(mu0, nodes(mu), weighting = marginal, kernel = w, moves = [m])")), "rejuvenation")
})

test_that("divide-and-conquer SMC inside a factor: an estimate given the outer parameters, and its refusals", {
  pmmh_file = system.file("extdata", "lang_dc_pmmh.ilike", package = "ilike")
  variant = function(from, to)
  {
    f = tempfile(fileext = ".ilike")
    writeLines(sub(from, to, readLines(pmmh_file), fixed = TRUE), f)
    f
  }
  at = list(mu0 = -2.5, tau = 1)
  written = ilike::compile(pmmh_file)
  automatic = ilike::compile(variant("tree = node(nodes(mu))", "tree = automatic"))
  a = ilike::evaluate_log(written, parameters = at, seed = 3)
  b = ilike::evaluate_log(automatic, parameters = at, seed = 3)
  # (the automatic tree: the root holds nothing and joins a leaf per group)
  expect_identical(as.numeric(a), as.numeric(b))
  expect_true(is.finite(as.numeric(a)))
  f = variant("sequence = annealing", "keep = true, sequence = annealing")
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1), "keep = true")
})

test_that("divide-and-conquer SMC: mixture resampling at a merge", {
  run = function(tree, schedule = "[0, 0.5, 1]", seed = 4)
  {
    f = dc_variant(c("algorithm a {", paste0("  tree = ", tree), "  move m0 = metropolis(norm_rw(mu0, 0.5))",
                     "  for (j in 1:4) move m = metropolis(norm_rw(mu[j], 0.5))",
                     paste0("  sequence = annealing(power, ", schedule, ")"), "}"))
    on.exit(unlink(f))
    ilike::SMC(f, number_of_particles = 50, seed = seed)
  }
  # mixture = 1 is the ordinary merge
  expect_identical(as.numeric(run("node(mu0, nodes(mu), mixture = 1)")), as.numeric(run("node(mu0, nodes(mu))")))
  # with a mixture at the root and at the leaves: repeatable, and not the
  # ordinary merge's run
  a = run("node(mu0, nodes(mu, mixture = 2), mixture = 3)")
  expect_identical(as.numeric(a), as.numeric(run("node(mu0, nodes(mu, mixture = 2), mixture = 3)")))
  expect_false(identical(as.numeric(a), as.numeric(run("node(mu0, nodes(mu))"))))
  expect_true(is.finite(as.numeric(a)))
  # with no point between 0 and 1, the node runs on k times its particles
  expect_true(is.finite(as.numeric(run("node(mu0, nodes(mu), mixture = 3)", schedule = "[0, 1]"))))
  expect_error(run("node(mu0, nodes(mu), mixture = 0)"), "whole number, at least 1")
  expect_error(run("node(mu0, nodes(mu), mixture = 1.5)"), "whole number, at least 1")
})

test_that("divide-and-conquer SMC: the evidence is unbiased and the posterior exact (hierarchical Gaussian)", {
  skip_on_cran()
  recipe = ilike::compile(dc_file)
  # the basic algorithm: Z-hat/Z averages to 1 over independent runs
  ratios = sapply(1:40, function(s) exp(as.numeric(ilike::SMC(recipe, algorithm = "dc_sir", number_of_particles = 500,
                                                                  seed = 100 + s)) - dc_log_evidence))
  expect_lt(abs(mean(ratios) - 1), 4*sd(ratios)/sqrt(length(ratios)) + 0.02)
  # annealed nodes with moves: the evidence and the posterior
  results = tempfile("dc_smc")
  on.exit(unlink(results, recursive = TRUE), add = TRUE)
  log_evidence = as.numeric(ilike::SMC(recipe, algorithm = "dc_smc", number_of_particles = 2000, seed = 1,
                                       results_name = basename(results), results_path = dirname(results)))
  expect_equal(log_evidence, dc_log_evidence, tolerance = 0.005)
  # nodes with settings of their own (dc_nodes: the leaves' artificial
  # priors and particles, the root's proposal from the leaves' means):
  # unbiased too
  ratios = sapply(1:30, function(s) exp(as.numeric(ilike::SMC(recipe, algorithm = "dc_nodes", number_of_particles = 500,
                                                                  seed = 200 + s)) - dc_log_evidence))
  expect_lt(abs(mean(ratios) - 1), 4*sd(ratios)/sqrt(length(ratios)) + 0.02)
  # mixture resampling at the root's merge: unbiased too
  ratios = sapply(1:30, function(s) exp(as.numeric(ilike::SMC(recipe, algorithm = "dc_mixture", number_of_particles = 500,
                                                                  seed = 400 + s)) - dc_log_evidence))
  expect_lt(abs(mean(ratios) - 1), 4*sd(ratios)/sqrt(length(ratios)) + 0.02)
  # a backward-weighted root (Langevin kernel on mu0, rejuvenation of the
  # group means): unbiased too
  ratios = sapply(1:30, function(s) exp(as.numeric(ilike::SMC(recipe, algorithm = "dc_backward", number_of_particles = 500,
                                                                  seed = 300 + s)) - dc_log_evidence))
  expect_lt(abs(mean(ratios) - 1), 4*sd(ratios)/sqrt(length(ratios)) + 0.02)
  output = ilike::load_smc_output(results)
  # the last target (Iteration counts the move sweeps within a target)
  last = output[(output$Target == max(output$Target)) & (output$Iteration == max(output$Iteration)), ]
  for (variable in c("mu0", "mu1", "mu2", "mu3", "mu4"))
  {
    draws = if (variable == "mu0") last[last$ParameterName == "mu0", ] else
      last[(last$ParameterName == "mu") & (last$Dimension == as.numeric(sub("^mu", "", variable))), ]
    w = exp(draws$LogWeight - max(draws$LogWeight))
    w = w/sum(w)
    m = sum(w*draws$Value)
    s = sqrt(sum(w*(draws$Value - m)^2))
    expect_lt(abs(m - dc_posterior_mean[[variable]]), 0.05)
    expect_equal(s, if (variable == "mu0") dc_posterior_sd[["mu0"]] else dc_posterior_sd[["mu"]], tolerance = 0.15)
  }
  # inside a factor: pseudo-marginal MCMC on (mu0, tau) with the group means
  # integrated by a tree, against the exact posterior (a grid)
  pmmh = tempfile("dc_pmmh")
  on.exit(unlink(pmmh, recursive = TRUE), add = TRUE)
  ilike::MCMC(system.file("extdata", "lang_dc_pmmh.ilike", package = "ilike"), results_name = basename(pmmh),
              results_path = dirname(pmmh), seed = 1, initial_values = list(list(tau = 1, mu0 = -2)))
  chain = ilike::load_mcmc_output(pmmh)
  for (v in list(list("tau", 1.400, 0.511), list("mu0", -2.450, 0.766)))
  {
    x = chain$Value[chain$ParameterName == v[[1]]]
    x = x[-seq_len(length(x)/10)]
    expect_lt(abs(mean(x) - v[[2]]), 0.15)
    expect_equal(sd(x), v[[3]], tolerance = 0.15)
  }
})

# (C2870) a node below the root that draws its elements from a proposal: its artificial prior was in none of
# its weights, and the parent divided by it (log evidence -23.06 for the exact -31.47)
test_that("divide-and-conquer SMC: proposals below the root leave the evidence and the posterior right", {
  skip_on_cran()
  moves = c("  move m0 = metropolis(norm_rw(mu0, 0.5))", "  for (j in 1:4) move m = metropolis(norm_rw(mu[j], 0.5))")
  for (case in list(list("nodes(mu, prior = norm(-2, 3), proposal = norm(-2.5, 1.5))", "[0, 1]", character(0)),
                    list("nodes(mu, proposal = norm(-2.5, 1.5))", "[0, 0.3, 1]", moves)))
  {
    f = dc_variant(c("algorithm a {", paste0("  tree = node(mu0, ", case[[1]], ")"), case[[3]], paste0("  sequence = annealing(power, ", case[[2]], ")"), "}"))
    recipe = ilike::compile(f)
    unlink(f)
    ratios = sapply(1:30, function(s) exp(as.numeric(ilike::SMC(recipe, number_of_particles = 500, seed = 500 + s)) - dc_log_evidence))
    expect_lt(abs(mean(ratios) - 1), 4*sd(ratios)/sqrt(length(ratios)) + 0.02)
    results = tempfile("dc_smc")
    ilike::SMC(recipe, number_of_particles = 4000, seed = 1, results_name = basename(results), results_path = dirname(results))
    o = ilike::load_smc_output(results)
    unlink(results, recursive = TRUE)
    o = o[o$Target == max(o$Target), ]
    W = exp(o$LogWeight)
    means = sapply(1:5, function(k) { i = if (k == 1) o$ParameterName == "mu0" else (o$ParameterName == "mu") & (o$Dimension == k - 1); sum(W[i]*o$Value[i])/sum(W[i]) })
    expect_lt(max(abs(means - dc_posterior_mean)/dc_posterior_sd[c(1, 2, 2, 2, 2)]), 0.2)
  }
})

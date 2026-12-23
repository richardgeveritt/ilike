# write_algorithm() for SMC() with tree = ... (divide-and-conquer SMC): the targets, weights and evidence in the
# text are recomputed here in R. The model is that of lang_dc_smc.ilike.

dc_lines = readLines(system.file("extdata", "lang_dc_smc.ilike", package = "ilike"))
dc_model = dc_lines[seq_len(grep("^algorithm ", dc_lines)[1] - 1)]
dc_y = matrix(c(-2.68, -0.42, -1.12, -1.79, -2.75, -4.12, -3.64, -4.83, -3.55, -4.44, -3.12, -3.36, -2.25, -3.73, -3.79, -1.28, -0.61, -1.04, -0.24, -0.52), nrow = 5)
dc_moves = c("move m0 = metropolis(norm_rw(mu0, 0.5))", "for (j in 1:4) move m = metropolis(norm_rw(mu[j], 0.5))")
in_dc_folder = function(section, body, model = dc_model)
{
  file = tempfile(fileext = ".ilike")
  writeLines(c(model, "algorithm a {", paste0("  ", section), "}"), file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
# a run: the root's generations (mu0, mu[1..4], weights, evidence) and the table of the nodes
dc_run = function(section, expected, particles = 40, ...)
  in_dc_folder(section, function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = particles, seed = 3), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in expected) expect_match(text, part, fixed = TRUE)
    expect_length(list.files(), 0)
    value = ilike::SMC(file, number_of_particles = particles, seed = 3, results_name = "r", progress = FALSE)
    o = ilike::load_smc_output("r")
    o = o[order(o$Target, o$Particle, o$Dimension), ]
    generations = lapply(unname(split(o, o$Target)), function(g)
    {
      first = g[g$ParameterName == "mu0", ]
      list(x = cbind(first$Value, matrix(g$Value[g$ParameterName == "mu"], ncol = 4, byrow = TRUE)), log_W = first$LogWeight, Z = first$NormalisingConstant[1], parent = first$AncestorIndex)
    })
    list(value = as.numeric(value), nodes = attr(value, "nodes"), generations = generations)
  })
dc_log_mean = function(l) max(l) + log(mean(exp(l - max(l))))
# the terms of the root (the priors of mu0 and the mu[j]) and of the leaves (their data)
root_terms = function(x) dnorm(x[, 1], 0, 10, log = TRUE) + rowSums(sapply(1:4, function(j) dnorm(x[, j + 1], x[, 1], 1, log = TRUE)))
leaf_terms = function(x) rowSums(sapply(1:4, function(j) sapply(x[, j + 1], function(m) sum(dnorm(dc_y[, j], m, 1, log = TRUE)))))
# log gamma_t at the root, with log q and the sum of the log a's
root_target = function(x, l, q, a) l * root_terms(x) + leaf_terms(x) + (1 - l) * (q(x) + a(x))
leaf_prior = function(m, s) function(x) rowSums(sapply(1:4, function(j) dnorm(x[, j + 1], m, s, log = TRUE)))

test_that("the root's weights and evidence, from the targets in the text", {
  skip_on_cran()
  a = leaf_prior(-2, 3)
  cases = list(
    list(tree = "node(mu0, nodes(mu, prior = norm(-2, 3), particles = 60), proposal = norm(-2, 1.5))", schedule = c(0, 0.3, 1), q = function(x) dnorm(x[, 1], -2, 1.5, log = TRUE),
         expected = c("- Node 1 (the root) holds $\\mu_{0}$; 5 of the terms; moves 1, 2; $q$ is $\\mathcal{N}\\left(-2, 1.5^{2}\\right)$",
                      "- Nodes 2 to 5 hold one each of $\\mu_{1}, \\mu_{2}, \\mu_{3}, \\mu_{4}$; each a child of node 1; 5 of the terms each; move 2; $60$ particles; $a = $ $\\mathcal{N}\\left(-2, 3^{2}\\right)$")),
    # a proposal that reads the children's parameters, and a schedule of the root's own
    list(tree = "node(mu0, nodes(mu, prior = norm(-2, 3)), proposal = norm(sum(j in 1:4, mu[j]) / 4, 0.7), schedule = [0, 0.2, 0.6, 1])", schedule = c(0, 0.2, 0.6, 1),
         q = function(x) dnorm(x[, 1], rowMeans(x[, -1]), 0.7, log = TRUE), expected = c("the distribution given as its proposal in the file", "values of $\\lambda_{t}$ $0.2, 0.6, 1$")),
    # one target: a mixture merge is a run with more particles
    list(tree = "node(mu0, nodes(mu, prior = norm(-2, 3)), proposal = norm(-2, 1.5), mixture = 3, schedule = [0, 1])", schedule = c(0, 1), q = function(x) dnorm(x[, 1], -2, 1.5, log = TRUE), times = 3,
         expected = "it is run with $3 P$ particles in place of $P$"))
  for (case in cases)
  {
    run = dc_run(c(paste("tree =", case$tree), dc_moves, "sequence = annealing(power, [0, 0.3, 1])"), case$expected)
    expect_length(run$generations, length(case$schedule) - 1)
    # the evidence starts from the product of the children's
    Z = sum(run$nodes$log_evidence[-1])
    for (t in seq_along(run$generations))
    {
      g = run$generations[[t]]
      expect_equal(nrow(g$x), 40 * (if (is.null(case$times)) 1 else case$times))
      # (all are resampled at each target, so the weights are those of this step)
      l = root_target(g$x, case$schedule[t + 1], case$q, a) - root_target(g$x, case$schedule[t], case$q, a)
      expect_equal(g$log_W - dc_log_mean(g$log_W), l - dc_log_mean(l), tolerance = 1e-6)
      Z = Z + dc_log_mean(l)
      expect_equal(g$Z, Z, tolerance = 1e-6)
    }
    expect_equal(run$value, Z, tolerance = 1e-6)
  }
})

test_that("a mixture merge: the first target's weights are used in the merge, and the loop begins after it", {
  skip_on_cran()
  q = function(x) dnorm(x[, 1], -2, 1.5, log = TRUE)
  a = leaf_prior(-2, 3)
  run = dc_run(c("tree = node(mu0, nodes(mu, prior = norm(-2, 3)), proposal = norm(-2, 1.5), mixture = 4)", dc_moves, "sequence = annealing(power, [0, 0.2, 0.6, 1])"),
               c("its first step makes $4 P$ particles", "the loop begins at $t = 2$"), particles = 3000)
  expect_length(run$generations, 2)
  schedule = c(0.2, 0.6, 1)
  step = lapply(1:2, function(t) root_target(run$generations[[t]]$x, schedule[t + 1], q, a) - root_target(run$generations[[t]]$x, schedule[t], q, a))
  for (t in 1:2)
    expect_equal(run$generations[[t]]$log_W - dc_log_mean(run$generations[[t]]$log_W), step[[t]] - dc_log_mean(step[[t]]), tolerance = 1e-6)
  expect_equal(run$generations[[2]]$Z - run$generations[[1]]$Z, dc_log_mean(step[[2]]), tolerance = 1e-6)
  # at the end of the merge the evidence is that of gamma_1, a normal integral
  M = 1.5^-2 * 0.8 + 0.2 / 100 + 4 * 0.2
  P = rbind(c(M, rep(-0.2, 4)), cbind(-0.2, diag(0.2 + 5 + 0.8 / 9, 4)))
  b = c(-2 * 0.8 / 1.5^2, colSums(dc_y) - 2 * 0.8 / 9)
  mode = matrix(solve(P, b), 1)
  exact = root_target(rbind(mode, mode), 0.2, q, a)[1] + 2.5 * log(2 * pi) - 0.5 * log(det(P))
  # (over 40 seeds its standard deviation was 0.06)
  expect_lt(abs(run$generations[[1]]$Z - dc_log_mean(step[[1]]) - exact), 0.25)
})

test_that("the fitted artificial priors, and the root's distribution", {
  skip_on_cran()
  run = dc_run(c("tree = automatic", dc_moves, "sequence = annealing(power, [0, 0.4, 1])"), c("tree = automatic", "to 1000 draws from the prior", "$\\mu_{1}, \\mu_{2}, \\mu_{3}, \\mu_{4}$"), particles = 60)
  # log w = 0.4 (log of the root's terms - log q - the log a's), and those are quadratics in the elements
  g = run$generations[[1]]
  excess = root_terms(g$x) - g$log_W / 0.4
  fit = lm(excess ~ g$x + I(g$x^2))
  expect_lt(max(abs(residuals(fit))), 1e-6)
  b = unname(coef(fit))
  variances = -1 / (2 * b[7:11])
  means = b[2:6] * variances
  # the prior: mu0 has sd 10, and each mu[j] has variance 101 (1000 draws)
  expect_true(all(abs(means) < 4 * 10 / sqrt(1000)))
  expect_true(all(abs(sqrt(variances) / c(10, rep(sqrt(101), 4)) - 1) < 4 / sqrt(2000)))
})

test_that("a tree of three levels: the evidence of the targets below the root", {
  skip_on_cran()
  y = c(1.1, 0.8, 1.9, 2.2, -0.3, 0.1, 0.4, 0.2)
  model = c(paste0("data { y = [", paste(y, collapse = ", "), "]; cls = [1, 1, 2, 2, 3, 3, 4, 4]; school = [1, 1, 2, 2] }"), "model {", "  m ~ norm(0, 5)", "  for (s in 1:2) a[s] ~ norm(m, 1)",
            "  for (c in 1:4) b[c] ~ norm(a[school[c]], 1)", "  for (i in 1:8) y[i] ~ norm(b[cls[i]], 1)", "}")
  section = c("node one = node(a[1], node(b[1], b[2], prior = norm(1, 2)), prior = norm(0.5, 1.5))", "node two = node(a[2], node(b[3], prior = norm(0, 2)), node(b[4], prior = norm(0, 2), proposal = norm(0.4, 1)), prior = norm(0, 1.5), proposal = norm(0.3, 1.2))",
              "tree = node(m, one, two)", "for (s in 1:2) move u = metropolis(norm_rw(a[s], 1))", "for (c in 1:4) move v = metropolis(norm_rw(b[c], 1))", "sequence = annealing(power, [0, 0.3, 1])", "termination = iterations(2)")
  in_dc_folder(section, model = model, function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 4000), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("- Node 2 holds $a_{1}$; a child of node 1; 2 of the terms; moves 1, 2; $a = $ $\\mathcal{N}\\left(0.5, 1.5^{2}\\right)$", "- Node 3 holds $b_{1}, b_{2}$; a child of node 2; 4 of the terms; move 2;", "for each of its elements",
                   "\\text{below it, with a proposal}", "(from $q$ at the root and for a node with a proposal)", "$q$ is $\\mathcal{N}\\left(0.4, 1^{2}\\right)$"))
      expect_match(text, part, fixed = TRUE)
    nodes = attr(ilike::SMC(file, number_of_particles = 4000, seed = 1, progress = FALSE), "nodes")
    normal = function(v, mean, S) -0.5 * (length(v) * log(2 * pi) + log(det(S)) + sum((v - mean) * solve(S, v - mean)))
    same = function(k) outer(rep(seq_len(k), each = 2), rep(seq_len(k), each = 2), "==") * 1
    # a leaf: its artificial prior and its data; above it, the b's have the prior that reads a instead
    expect_equal(nodes$log_evidence[nodes$elements == "b[1], b[2]"], normal(y[1:4], 1, 4 * same(2) + diag(4)), tolerance = 0.02)
    expect_equal(nodes$log_evidence[nodes$elements == "a[1]"], normal(y[1:4], 0.5, 1.5^2 + same(2) + diag(4)), tolerance = 0.02)
    expect_equal(nodes$log_evidence[nodes$elements == "a[2]"], normal(y[5:8], 0, 1.5^2 + same(2) + diag(4)), tolerance = 0.02)
    expect_equal(nodes$log_evidence[1], normal(y, 0, 25 + rbind(cbind(matrix(1, 4, 4), 0 * diag(4)), cbind(0 * diag(4), matrix(1, 4, 4))) + same(4) + diag(8)), tolerance = 0.02)
  })
})

test_that("a node with a kernel: its weights are those in the text", {
  skip_on_cran()
  q = function(x) dnorm(x[, 1], -2, 1.5, log = TRUE)
  a = leaf_prior(-2, 3)
  run = dc_run(c("move k = metropolis_hastings(norm_rw(mu0, 0.5))", "tree = node(mu0, nodes(mu, prior = norm(-2, 3)), proposal = norm(-2, 1.5), weighting = backward, kernel = k)", "sequence = annealing(power, [0, 0.3, 1])"),
               c("weighting backward, with a kernel; no moves", "The steps of node 1, with the kernel $K$ of move 1", "$\\tilde{Z}_{0} = \\prod", "The steps of a node without a kernel", "The kernel is symmetric"))
  target = function(x, l) root_target(x, l, q, a)
  g = run$generations[[1]]
  l = target(g$x, 0.3) - target(g$x, 0)
  expect_equal(g$log_W - dc_log_mean(g$log_W), l - dc_log_mean(l), tolerance = 1e-6)
  expect_equal(g$Z, sum(run$nodes$log_evidence[-1]) + dc_log_mean(l), tolerance = 1e-6)
  # all resampled, so the next generation is weighted by gamma_1(X') / gamma_1(X_A), then by gamma_2(X') / gamma_1(X')
  h = run$generations[[2]]
  from = vapply(seq_len(40), function(i) which.min(rowSums(abs(sweep(g$x[, -1], 2, h$x[i, -1])))), integer(1))
  l2 = target(h$x, 1) - target(cbind(g$x[from, 1], h$x[, -1]), 0.3)
  expect_equal(h$log_W - dc_log_mean(h$log_W), l2 - dc_log_mean(l2), tolerance = 1e-6)
  expect_equal(run$value, g$Z + dc_log_mean(l2), tolerance = 1e-6)
})

test_that("what stops the run stops the text, and the LaTeX compiles", {
  skip_on_cran()
  written = function(tree, extra = "sequence = annealing(power, [0, 1])", format = "markdown", ...)
    in_dc_folder(c(paste("tree =", tree), dc_moves, extra), function(file) ilike::write_algorithm(SMC(file, number_of_particles = 20), format = format, ...))
  expect_error(written("node(mu0, nodes(mu, moves = [m0]))"), "outside its subtree")
  expect_error(written("node(mu0, node(mu[1]))"), "in no node")
  # an adaptive target takes no values from the section's schedule
  text = written("node(mu0, nodes(mu))", c("sequence = annealing(power, [0, 0.5, 1])", "target = cess(0.9)"))
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "chosen as the sampler goes, from $0$ to $1$", fixed = TRUE)
  expect_no_match(text, "taking in every one", fixed = TRUE)
  skip_if(Sys.which("pdflatex") == "")
  for (section in c("dc_nodes", "dc_backward", "dc_mixture", "dc_automatic"))
  {
    file = tempfile(fileext = ".tex")
    writeLines(suppressMessages(ilike::write_algorithm(SMC(system.file("extdata", "lang_dc_smc.ilike", package = "ilike"), algorithm = section), standalone = TRUE)), file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
    unlink(sub("tex$", "*", file))
  }
})

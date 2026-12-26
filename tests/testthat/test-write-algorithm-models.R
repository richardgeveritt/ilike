# write_algorithm(): what a run takes from particular statements of the model
# (reparameterise, prior(u), interchangeable labels, locally balanced moves,
# multifidelity likelihoods), each checked by recomputing a run from the text.

wam_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}
# the values after one iteration of many chains that all start at one point
wam_after_one = function(recipe, start, variable, chains = 20000, ...)
{
  old = setwd(tempfile_directory())
  on.exit(setwd(old))
  ilike::MCMC(recipe, results_name = "out", number_of_chains = chains, initial_values = rep(list(start), chains), seed = 5, ...)
  out = ilike::load_mcmc_output("out")
  out = out[(out$ParameterName == variable) & (out$Iteration == max(out$Iteration)), ]
  out = out[order(out$Dimension, out$Chain), ]
  matrix(out$Value, nrow = chains)
}
tempfile_directory = function() { d = tempfile(); dir.create(d); d }
wam_text = function(recipe, text = ilike::write_algorithm(MCMC(recipe), format = "markdown"))
{
  expect_length(attr(text, "not_described"), 0)
  text
}
# counts of the points against their probabilities
wam_agree = function(values, points, probabilities)
{
  key = function(m) apply(m, 1, paste, collapse = " ")
  counts = table(factor(key(values), levels = key(points)))
  expect_equal(sum(counts), nrow(values))
  possible = probabilities > 1e-12
  expect_true(all(counts[!possible] == 0))
  expect_gt(suppressWarnings(chisq.test(counts[possible], p = probabilities[possible] / sum(probabilities)))$p.value, 1e-3)
}

test_that("a locally balanced move has the transition probabilities in the text", {
  skip_on_cran()
  y = c(0.4, 1.7)
  start = c(1, 3)
  target = function(z) prod(c(0.5, 0.3, 0.2)[z] * dnorm(y, z, 0.9)) * exp(0.6 * (z[1] == z[2]))
  for (balance in c("barker", "sqrt"))
  {
    recipe = ilike::compile(wam_file(c("data { y = [0.4, 1.7] }", "model {", "  for (i in 1:2) z[i] ~ categorical([0.5, 0.3, 0.2])", "  for (i in 1:2) y[i] ~ norm(z[i], 0.9)",
                                       "  factor f += 0.6 * equals(z[1], z[2])", "}",
                                       "algorithm mcmc {", paste0("  move m = metropolis_hastings(locally_balanced(z, balance = ", balance, "))"), "  termination = iterations(1)", "}")))
    text = wam_text(recipe)
    expect_match(text, "R &= \\frac{Z\\left(z\\right)}{Z\\left(z'\\right)}", fixed = TRUE)
    expect_match(text, if (balance == "sqrt") "g\\left(r\\right) &= \\sqrt{r}" else "g\\left(r\\right) &= \\frac{r}{1 + r}", fixed = TRUE)
    g = if (balance == "sqrt") sqrt else function(r) r / (1 + r)
    points = as.matrix(expand.grid(1:3, 1:3))
    neighbours = function(z) points[rowSums(points != rep(z, each = 9)) == 1, ]
    Z = function(z) sum(apply(neighbours(z), 1, function(q) g(target(q) / target(z))))
    move = apply(points, 1, function(q) if (sum(q != start) != 1) 0 else g(target(q) / target(start)) / Z(start) * min(1, Z(start) / Z(q)))
    move[apply(points, 1, function(q) all(q == start))] = 1 - sum(move)
    wam_agree(wam_after_one(recipe, list(z = start), "z"), points, move)
  }
})

test_that("Gibbs moves on interchangeable labels draw from the full conditional in the text", {
  skip_on_cran()
  recipe = ilike::compile(wam_file(c("data { y = [0.3, 1.9, -0.4, 2.2] }", "model {", "  z ~ dirichlet_process(1.3, 4)", "  for (k in 1:4) mu[k] ~ norm(0, 2)",
                                     "  for (i in 1:4) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate mu with conjugate", "}",
                                     "algorithm mcmc {", "  move g = gibbs(z[2])", "  termination = iterations(1)", "}")))
  text = wam_text(recipe)
  expect_match(text, "The labels that no other element has all give the same density", fixed = TRUE)
  start = c(1, 1, 1, 3)
  y = c(0.3, 1.9, -0.4, 2.2)
  target = function(z)
  {
    m = as.vector(table(z)); J = length(m)
    prior = factorial(4 - J) / factorial(4) * 1.3^J / prod(1.3 + 0:3) * prod(factorial(m - 1))
    prior * prod(sapply(unique(z), function(k) { v = y[z == k]; n = length(v); C = 0.25 * diag(n) + 4; exp(-0.5 * sum(v * solve(C, v))) / sqrt(det(2 * pi * C)) }))
  }
  points = t(sapply(1:4, function(k) replace(start, 2, k)))
  p = apply(points, 1, target)
  wam_agree(wam_after_one(recipe, list(z = start), "z"), points, p / sum(p))
})

test_that("prior(u) draws from the statements of the model, and the ratio in the text accepts it", {
  skip_on_cran()
  recipe = ilike::compile(wam_file(c("data { y = 1.4 }", "model {", "  m ~ norm(0, 1)", "  u ~ norm(2 * m, 0.7)", "  y ~ norm(u, 0.6)", "}",
                                     "algorithm mcmc {", "  move a = metropolis_hastings(prior(u))", "  termination = iterations(1)", "}")))
  text = wam_text(recipe)
  expect_match(text, "## Move 1: $u$, `prior`", fixed = TRUE)
  expect_match(text, "R &= \\frac{\\pi\\left(u'\\right) \\, q\\left(u\\right)}{\\pi\\left(u\\right) \\, q\\left(u'\\right)}", fixed = TRUE)
  m = 0.4
  u = 1.1
  pi_of = function(v) dnorm(v, 2 * m, 0.7) * dnorm(1.4, v, 0.6)
  q = function(v) dnorm(v, 2 * m, 0.7)
  accept = function(v) pmin(1, pi_of(v) * q(u) / (pi_of(u) * q(v)))
  values = as.vector(wam_after_one(recipe, list(m = m, u = u), "u"))
  stayed = 1 - integrate(function(v) q(v) * accept(v), -6, 8, rel.tol = 1e-8)$value
  expect_lt(abs(mean(values == u) - stayed), 4 * sqrt(stayed * (1 - stayed) / 20000))
  moved = values[values != u]
  distribution = Vectorize(function(v) integrate(function(s) q(s) * accept(s), -6, v, rel.tol = 1e-8)$value / (1 - stayed))
  expect_gt(ks.test(moved, distribution)$p.value, 1e-3)
})

test_that("a reparameterised model says what its variables are, and a surrogate that no move uses is told apart", {
  skip_on_cran()
  unused = ilike::compile(wam_file(c("model {", "  x ~ norm(0, 2)", "  surrogate s = cpp::s", "}", "algorithm mcmc {", "  move a = metropolis(norm_rw(x, 0.5))", "  termination = iterations(3)", "}",
                                     "cpp { double s(const Parameters &p, const Data &d) { return 0.0; } }")))
  expect_match(wam_text(unused), "## In the file, but not used\n\n- `s`: it is a surrogate, not part of the target, and no move here uses it.")
  recipe = ilike::compile(wam_file(c("data { y = 0.4 }", "model {", "  for (j in 1:2) theta[j] ~ norm(0, 2)", "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 20)",
                                     "  y ~ norm(theta[1] + theta[2], 0.5)", "}",
                                     "algorithm mcmc {", "  move a = metropolis(norm_rw(a, 0.5))", "  termination = iterations(3)", "}")))
  text = wam_text(recipe)
  expect_match(text, "take the place of a parameter $\\theta$, by $\\theta = A \\, a + B \\, i$", fixed = TRUE)
  expect_match(text, "$A$ has the one with the largest eigenvalue, and $B$ the others", fixed = TRUE)
  old = setwd(tempfile_directory())
  on.exit(setwd(old))
  ilike::MCMC(recipe, results_name = "out", seed = 1)
  out = ilike::load_mcmc_output("out")
  at = function(name) { x = out[out$ParameterName == name, ]; matrix(x$Value[order(x$Iteration, x$Dimension)], nrow = length(unique(x$Iteration)), byrow = TRUE) }
  r = recipe$reparameterisation
  expect_equal(at("theta"), at("a") %*% t(r$A) + at("i") %*% t(r$B), tolerance = 1e-10)
})

test_that("a multifidelity likelihood is estimated as the text says, with probabilities given or fitted", {
  skip_on_cran()
  # (levels that are exact, so that the estimate at a point is one of two numbers)
  a_of = function(x) ifelse(x > -0.3, 0.8, 0)
  b_of = function(x) ifelse(x > 0.2, exp(-x^2), ifelse(x < -1, 0.5, 0))
  run = function(continuation, points)
  {
    recipe = ilike::compile(wam_file(c("model {", "  theta ~ norm(0, 1)", paste0("  factor mf = multifidelity(low = cpp::low, high = cpp::high, continuation = ", continuation, ", scale = 2)"), "}",
      "algorithm is { }", "cpp {",
      "double low(const Parameters &p, const Data &d) { return (p[\"theta\"][0] > -0.3) ? log(0.4) : R_NegInf; }",
      "double high(const Parameters &p, const Data &d) { double x = p[\"theta\"][0]; return (x > 0.2) ? -x*x : ((x < -1.0) ? log(0.5) : R_NegInf); }", "}")))
    text = wam_text(recipe, ilike::write_algorithm(IS(recipe, number_of_importance_points = points), format = "markdown"))
    old = setwd(tempfile_directory())
    on.exit(setwd(old))
    ilike::IS(recipe, results_name = "out", number_of_importance_points = points, seed = 3)
    out = ilike::load_smc_output("out")
    out = out[order(out$Particle), ]
    # (the weights are known up to a factor, which a point with a > 0 and b not found has as a)
    list(text = text, x = out$Value, value = out$Sign * exp(out$LogWeight))
  }
  check = function(x, value, eta)
  {
    a = a_of(x); b = b_of(x); e = ifelse(a > 0, eta[1], eta[2])
    corrected = a + (b - a) / e
    # one constant puts every value on its place
    scale = median(ifelse(a > 0 & corrected != a & sign(value) < 0, value / corrected, NA), na.rm = TRUE)
    v = value / scale
    found = abs(v - corrected) < 1e-8
    expect_true(all(found | abs(v - a) < 1e-8))
    told = a != b
    for (k in 1:2)
    {
      these = told & (if (k == 1) a > 0 else a == 0)
      if (sum(these) > 50)
        expect_lt(abs(mean(found[these]) - eta[k]), 4 * sqrt(eta[k] * (1 - eta[k]) / sum(these)) + 1e-9)
    }
  }
  given = run("[0.4, 0.3]", 4000)
  expect_match(given$text, "\\hat{f_{\\mathrm{mf}}}\\left(X\\right) &= a + \\frac{b - a}{\\eta}", fixed = TRUE)
  expect_match(given$text, "and multiply it by 2", fixed = TRUE)
  check(given$x, given$value, c(0.4, 0.3))
  fitted = run("optimal(pilot = 200, cost = [1, 20], floor = [0.05, 0.02])", 4000)
  expect_match(fitted$text, "They are found once, after the first $200$ estimates, and then stay.", fixed = TRUE)
  first = 1:200
  a = a_of(fitted$x[first]); b = b_of(fitted$x[first])
  p1 = mean(a > 0 & b != 0); p2 = mean(a > 0 & b == 0); p3 = mean(a == 0 & b != 0)
  move = function(e) pmin(1, pmax(c(0.05, 0.02), e))
  pairs = list(c(1, 1), move(c(1, 20 * 0 + sqrt(p3 * 21 / (p1 * 20)))), move(c(sqrt(p2 * 21 / ((p1 - p2 + p3) * 20)), 1)), c(0.05, 0.02), c(1, 0.02), c(0.05, 1))
  if (p1 > p2) pairs = append(pairs, list(move(sqrt(c(p2, p3) / ((p1 - p2) * 20)))), 1)
  phi = sapply(pairs, function(e) (p1 - p2 + p2 / e[1] + p3 / e[2]) * (1 + 20 * e[1] + 20 * e[2]))
  eta = pairs[[which.min(phi)]]
  expect_lt(eta[1], 1)
  check(fitted$x[-first], fitted$value[-first], eta)
  # (an estimate: its value at a point is not one number)
  bridged = ilike::compile(wam_file(c("model {", "  theta ~ norm(0, 1)", "  factor mf = multifidelity(low = cpp::l, high = cpp::l, continuation = [0.5, 0.5])", "}",
                                      "algorithm mcmc {", "  move a = metropolis(norm_rw(theta, 1))", "  termination = iterations(100)", "}", "cpp { double l(const Parameters &p, const Data &d) { return 0.0; } }")))
  expect_error(suppressMessages(ilike::bridge_sampling(bridged)), "the factor mf is an estimate, whose value changes", fixed = TRUE)
})

test_that("a filter with a local Whittle likelihood, the variables stored, and settings that IS() does not use", {
  file = system.file("extdata", "lang_local_whittle_chirp.ilike", package = "ilike")
  text = ilike::write_algorithm(PF(file, number_of_particles = 100), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "the recursive estimate after $4 \\, t$ values of `y`, with forgetting factor $\\rho = 0.97$", fixed = TRUE)
  expect_false(grepl("The steps are not written out", text, fixed = TRUE))
  recipe = ilike::compile(wam_file(c("model {", "  x ~ norm(0, 2)", "  z ~ norm(x, 1)", "  y ~ norm(z, 1)", "}", "data { y = 1 }",
                                     "algorithm s {", "  move a = metropolis(norm_rw(x, 0.5))", "  sequence = annealing(power, [0, 1])", "  target = cess(0.9)", "  resampling = ess(0.5)", "}")))
  text = wam_text(recipe, ilike::write_algorithm(IS(recipe, number_of_importance_points = 50, store = "z"), format = "markdown"))
  expect_match(text, "The results have only $z$, as asked by `store`.", fixed = TRUE)
  expect_match(text, "settings for SMC, which IS() does not use: `smc_sequence`", fixed = TRUE)
})

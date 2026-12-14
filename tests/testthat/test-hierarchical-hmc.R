# hmc(…, metric = hierarchical(…)) (C508; dev/algorithms/hmc.md V2, stage HR1; Kailas, Vihola &
# Wallin, arXiv:2604.09832): RMHMC with masses 1 for the upper variables and M_i(x_A) =
# exp(phi' features_i(x_A)) for the lower ones, by the paper's explicit leapfrog.

hier_run = function(lines, move, name, start, iterations, diagnostics = FALSE)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(start))
  if (diagnostics)
    return(ilike::load_mcmc_diagnostics(name))
  ilike::load_mcmc_output(name)
}

hier_lines = c("data { y = [0.4, -1.1, 0.7] }", "model {", "  v ~ norm(0, 1)", "  for (j in 1:3) x[j] ~ norm(0.3 * v, 1.5)",
               "  for (j in 1:3) y[j] ~ norm(x[j], 1)", "}")
# Neal's funnel: v ~ N(0, 3^2), x_j | v ~ N(0, e^v); the conditional information of x_j is e^-v,
# so features [1, v] with phi = [0, -1] give the paper's oracle masses
funnel_lines = c("model {", "  v ~ norm(0, 3)", "  for (j in 1:5) x[j] ~ norm(0, exp(v / 2))", "}")
funnel_move = function(step, steps)
  sprintf("metropolis_hastings(hmc([v, x], step = %g, steps = %d, metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0, -1])))",
          step, steps)

test_that("with constant features the hierarchical metric is hmc with that diagonal mass", {
  # (M_i = exp(log 4) = 4 for x: hmc's inverse mass 1/4)
  a = hier_run(hier_lines, "metropolis_hastings(hmc([v, x], step = 0.2, steps = 5, metric = hierarchical(upper = [v], lower = [x], features = [1], phi = [1.3862943611198906])))",
               "hier_const", list(v = 0, x = c(0, 0, 0)), 200)
  b = hier_run(hier_lines, "metropolis_hastings(hmc([v, x], step = 0.2, steps = 5, mass = [[1, 0, 0, 0], [0, 0.25, 0, 0], [0, 0, 0.25, 0], [0, 0, 0, 0.25]]))",
               "hier_const_hmc", list(v = 0, x = c(0, 0, 0)), 200)
  # (the same chain, up to the order of the arithmetic)
  expect_equal(a$Value, b$Value, tolerance = 1e-6)
})

test_that("the hierarchical leapfrog is second order: halving the step quarters the energy error", {
  d1 = hier_run(funnel_lines, funnel_move(0.2, 10), "hier_order1", list(v = 0, x = rep(0.5, 5)), 2000, diagnostics = TRUE)
  d2 = hier_run(funnel_lines, funnel_move(0.1, 20), "hier_order2", list(v = 0, x = rep(0.5, 5)), 2000, diagnostics = TRUE)
  ratio = mean(abs(d1$energy_error))/mean(abs(d2$energy_error))
  expect_gt(ratio, 3.2)
  expect_lt(ratio, 5)
  # (the ratio is H's change, including log|M(x)| / 2)
  expect_equal(d1$accept_stat, pmin(1, exp(-d1$energy_error)))
})

test_that("metric = hierarchical is refused where it does not apply", {
  run = function(move) hier_run(hier_lines, move, "hier_refused", list(v = 0, x = c(0, 0, 0)), 5)
  h = function(...) paste0("metric = hierarchical(", ..., ")")
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, mass = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], ",
                          h("upper = [v], lower = [x], features = [1]"), "))")), "give no mass")
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, ", h("upper = [v], lower = [x], features = [1, x[1]]"), "))")),
               "variables of other blocks") # (C542: a feature is any expression of the other blocks' variables)
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, ", h("upper = [v], lower = [x], features = [1, v], phi = [0]"), "))")),
               "one value for each feature")
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, ", h("upper = [v], lower = [], features = [1]"), "))")),
               "in one of the metric's blocks")
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, ", h("upper = [v], lower = [x], features = [1]"), "), adapt = am())")),
               "no covariance to adapt")
})

test_that("on Neal's funnel the oracle hierarchical metric reaches the neck: v's marginal is N(0, 9)", {
  skip_on_cran()
  o = hier_run(funnel_lines, funnel_move(0.2, 10), "hier_funnel", list(v = 0, x = rep(0.5, 5)), 10000)
  v = o$Value[o$ParameterName == "v"]
  expect_lt(abs(mean(v))/3, 0.1)
  expect_lt(abs(sd(v)/3 - 1), 0.1)
})

test_that("nuts with constant features is nuts with that diagonal mass, in both variants (C510)", {
  for (variant in c("stan", "paper"))
  {
    a = hier_run(hier_lines, paste0("nuts([v, x], step = 0.3, variant = ", variant, ", metric = hierarchical(upper = [v], lower = [x], features = [1], phi = [1.3862943611198906]))"),
                 "hier_nuts_const", list(v = 0, x = c(0, 0, 0)), 200)
    b = hier_run(hier_lines, paste0("nuts([v, x], step = 0.3, variant = ", variant, ", mass = [[1, 0, 0, 0], [0, 0.25, 0, 0], [0, 0, 0.25, 0], [0, 0, 0, 0.25]])"),
                 "hier_nuts_const_mass", list(v = 0, x = c(0, 0, 0)), 200)
    expect_equal(a$Value, b$Value, tolerance = 1e-6)
  }
})

test_that("nuts with the oracle hierarchical metric has the funnel's marginal of v (d = 20)", {
  skip_on_cran()
  lines = c("model {", "  v ~ norm(0, 3)", "  for (j in 1:20) x[j] ~ norm(0, exp(v / 2))", "}")
  o = hier_run(lines, "nuts([v, x], step = 0.2, metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0, -1]))",
               "hier_nuts_funnel", list(v = 0, x = rep(0.5, 20)), 10000)
  v = o$Value[o$ParameterName == "v"]
  expect_lt(abs(mean(v))/3, 0.1)
  expect_lt(abs(sd(v)/3 - 1), 0.1)
})

# adapt = score_fit(…) (C509–C513; algorithms/hmc.md V2 HR2): the hierarchical metric learned from the scores
test_that("score_fit records phi and the upper masses, and is refused where it does not apply", {
  run = function(move, iterations = 20) hier_run(hier_lines, move, "hier_score", list(v = 0, x = c(0, 0, 0)), iterations)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hier_score_out"), recursive = TRUE), add = TRUE)
  writeLines(c(hier_lines, "algorithm mcmc {",
               "  move m = nuts([v, x], step = 0.2, metric = hierarchical(upper = [v], lower = [x], features = [1, v]), adapt = score_fit())",
               "  termination = iterations(50)", "}"), f)
  unlink("hier_score_out", recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = "hier_score_out", seed = 1, initial_values = list(list(v = 0, x = c(0, 0, 0))))
  a = ilike::load_mcmc_adaptation("hier_score_out")
  # (block 1, the upper variables: constant masses, features [1]; block 2, the lower ones: features [1, v])
  expect_true(all(c("phi[1,1,1]", "phi[2,1,1]", "phi[2,1,2]") %in% unique(a$trace$Parameter)))
  expect_true(all(c("phi[1,1,1,1]", "phi[2,1,1,1]", "phi[2,1,3,2]") %in% a$final$Parameter))
  expect_error(run("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3), adapt = score_fit())"), "score_fit learns the metric")
  expect_error(run(paste0("metropolis_hastings(hmc([v, x], step = 0.1, steps = 3, metric = hierarchical(upper = [v], lower = [x], features = [1, v])), ",
                          "adapt = score_fit(step_rule = kesten))")), "is for nuts")
  expect_error(run("metropolis_hastings(norm_rw(v, 0.5), adapt = score_fit())"), "applies to ilike::hmc, ilike::nuts and ilike::langevin")
})

test_that("nuts with score_fit learns the funnel's oracle masses from phi = 0 and has v's marginal (d = 20)", {
  skip_on_cran()
  lines = c("model {", "  v ~ norm(0, 3)", "  for (j in 1:20) x[j] ~ norm(0, exp(v / 2))", "}")
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "hier_score_funnel"), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {",
               "  move m = nuts([v, x], step = 0.2, metric = hierarchical(upper = [v], lower = [x], features = [1, v]), adapt = score_fit())",
               "  termination = iterations(40000)", "}"), f)
  unlink("hier_score_funnel", recursive = TRUE)
  # (a handful of divergences in 40,000 transitions while the metric is still poor early on)
  suppressWarnings(ilike::MCMC(ilike::compile(f), results_name = "hier_score_funnel", seed = 1, initial_values = list(list(v = 0, x = rep(0.5, 20)))))
  o = ilike::load_mcmc_output("hier_score_funnel")
  final = ilike::load_mcmc_adaptation("hier_score_funnel")$final
  phi = final[grepl("^phi\\[2,", final$Parameter), ]
  # (the oracle: M_i = exp(-v), phi = [0, -1], for every lower element)
  expect_lt(max(abs(phi$Value[grepl(",1]$", phi$Parameter)])), 0.25)
  expect_lt(max(abs(phi$Value[grepl(",2]$", phi$Parameter)] + 1)), 0.15)
  v = tail(o$Value[o$ParameterName == "v"], 20000)
  expect_lt(abs(mean(v))/3, 0.1)
  expect_lt(abs(sd(v)/3 - 1), 0.1)
})

# metric = hierarchical(blocks = [block(…), …]) (C514; algorithms/hmc.md V2 HR4): more than two
# blocks, by the paper's general splitting integrator (its Algorithm 5)
three_lines = c("data { y = [0.4, -1.1, 0.7] }", "model {", "  v ~ norm(0, 1)", "  w ~ norm(0.5 * v, 2)",
                "  for (j in 1:3) x[j] ~ norm(0.3 * v + w, 1.5)", "  for (j in 1:3) y[j] ~ norm(x[j], 1)", "}")
# a three-level funnel: a ~ N(0, 1), v | a ~ N(0, e^a), x_j | v ~ N(0, e^v); the oracle masses e^-a for v
# (from its prior) and e^-v for x
funnel3_lines = c("model {", "  a ~ norm(0, 1)", "  v ~ norm(0, exp(a / 2))", "  for (j in 1:5) x[j] ~ norm(0, exp(v / 2))", "}")
funnel3_metric = "metric = hierarchical(blocks = [block([a]), block([v], features = [1, a], phi = [0, -1]), block([x], features = [1, v], phi = [0, -1])])"

test_that("three blocks with constant masses give hmc with that diagonal mass", {
  a = hier_run(three_lines, "metropolis_hastings(hmc([v, w, x], step = 0.2, steps = 5, metric = hierarchical(blocks = [block([v]), block([w]), block([x], features = [1], phi = [1.3862943611198906])])))",
               "hier_three_const", list(v = 0, w = 0, x = c(0, 0, 0)), 200)
  b = hier_run(three_lines, "metropolis_hastings(hmc([v, w, x], step = 0.2, steps = 5, mass = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0.25, 0, 0], [0, 0, 0, 0.25, 0], [0, 0, 0, 0, 0.25]]))",
               "hier_three_const_hmc", list(v = 0, w = 0, x = c(0, 0, 0)), 200)
  expect_equal(a$Value, b$Value, tolerance = 1e-6)
})

test_that("the integrator with three blocks is second order", {
  move = function(step, steps) sprintf("metropolis_hastings(hmc([a, v, x], step = %g, steps = %d, %s))", step, steps, funnel3_metric)
  d1 = hier_run(funnel3_lines, move(0.1, 20), "hier_three_order1", list(a = 0, v = 0, x = rep(0.5, 5)), 2000, diagnostics = TRUE)
  d2 = hier_run(funnel3_lines, move(0.05, 40), "hier_three_order2", list(a = 0, v = 0, x = rep(0.5, 5)), 2000, diagnostics = TRUE)
  ratio = mean(abs(d1$energy_error))/mean(abs(d2$energy_error))
  expect_gt(ratio, 3.2)
  expect_lt(ratio, 5)
})

test_that("blocks(…) is refused where it does not apply", {
  run = function(metric) hier_run(three_lines, paste0("metropolis_hastings(hmc([v, w, x], step = 0.1, steps = 3, metric = ", metric, "))"),
                                  "hier_three_refused", list(v = 0, w = 0, x = c(0, 0, 0)), 5)
  expect_error(run("hierarchical(blocks = [block([v]), block([w], phi = [1])])"), "a block without features has constant masses")
  expect_error(run("hierarchical(blocks = [block([v]), block([w, x], features = [1, w])])"), "variables of other blocks")
  expect_error(run("hierarchical(upper = [v], blocks = [block([v]), block([w, x], features = [1, v])])"), "not with upper")
  expect_error(run("hierarchical(blocks = [block([v]), block([x], features = [1, v])])"), "in one of the metric's blocks")
})

test_that("nuts with three oracle blocks, and score_fit from phi = 0, have the three-level funnel's marginals", {
  skip_on_cran()
  start = list(a = 0, v = 0, x = rep(0.5, 5))
  o = hier_run(funnel3_lines, paste0("nuts([a, v, x], step = 0.2, ", funnel3_metric, ")"), "hier_three_funnel", start, 20000)
  a = o$Value[o$ParameterName == "a"]
  v = o$Value[o$ParameterName == "v"]
  # (a ~ N(0, 1); v's variance E[e^a] = e^(1/2))
  expect_lt(abs(mean(a)), 0.1)
  expect_lt(abs(sd(a) - 1), 0.1)
  expect_lt(abs(sd(v)/exp(0.25) - 1), 0.1)
  learned = "metric = hierarchical(blocks = [block([a]), block([v], features = [1, a]), block([x], features = [1, v])]), adapt = score_fit()"
  o = suppressWarnings(hier_run(funnel3_lines, paste0("nuts([a, v, x], step = 0.2, ", learned, ")"), "hier_three_score", start, 40000))
  a = tail(o$Value[o$ParameterName == "a"], 20000)
  v = tail(o$Value[o$ParameterName == "v"], 20000)
  expect_lt(abs(mean(a)), 0.1)
  expect_lt(abs(sd(a) - 1), 0.1)
  expect_lt(abs(sd(v)/exp(0.25) - 1), 0.1)
})

test_that("the paper's horseshoe logistic regression: nuts with a learned sum_exp metric agrees with a non-centred reference", {
  # (Kailas, Vihola & Wallin, section 6.2: n = 100, p = 20, predictors correlated 0.8, the first five
  # coefficients 1; beta_j ~ N(0, (tau lambda_j)^2), lambda_j ~ halfcauchy(1), with tau = 1, sigma0 = 2 (the paper
  # does not give them). The metric: blocks (lambda, beta0) and beta, masses exp(phi1 + phi2 log lambda_i) + exp(phi3).)
  skip_on_cran()
  set.seed(1)
  n = 100; p = 20
  S = matrix(0.8, p, p); diag(S) = 1
  X = round(matrix(rnorm(n*p), n, p) %*% chol(S), 3)
  y = rbinom(n, 1, plogis(drop(X %*% c(rep(1, 5), rep(0, p - 5)))))
  rows = paste0("[", paste(apply(X, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  head = c(paste0("data { y = [", paste(y, collapse = ", "), "]; X = ", rows, " }"), "model {", "  beta0 ~ norm(0, 2)",
           "  for (j in 1:20) lambda[j] ~ halfcauchy(1)")
  likelihood = "  for (i in 1:100) y[i] ~ bern(inv_logit(beta0 + sum(k in 1:20, X[i, k] * beta[k])))"
  centred = c(head, "  for (j in 1:20) beta[j] ~ norm(0, lambda[j])", likelihood, "}")
  noncentred = c(head, "  for (j in 1:20) z[j] ~ norm(0, 1)", "  for (j in 1:20) beta[j] <- lambda[j] * z[j]", likelihood, "}")
  ref = suppressWarnings(hier_run(noncentred, "nuts([beta0, lambda, z], step = 0.1, adapt = dual_averaging(until = iterations(2000)))",
                                  "hier_hs_ref", list(beta0 = 0, lambda = rep(1, p), z = rep(0, p)), 20000))
  hier = suppressWarnings(hier_run(centred, paste0("nuts([lambda, beta0, beta], step = 0.1, metric = hierarchical(upper = [lambda, beta0], lower = [beta], ",
                                                   "form = sum_exp, features = [[1, lambda[i]], [1]]), adapt = score_fit())"),
                                   "hier_hs", list(beta0 = 0, lambda = rep(1, p), beta = rep(0, p)), 20000))
  value = function(o, name, j, n_last) tail(o$Value[o$ParameterName == name & o$Dimension == j], n_last)
  for (j in 1:p)
  {
    l = value(ref, "lambda", j, 18000)
    b_ref = l*value(ref, "z", j, 18000)
    b = value(hier, "beta", j, 10000)
    # (posterior means within 0.25 reference sds, for beta and log lambda)
    expect_lt(abs(mean(b) - mean(b_ref))/sd(b_ref), 0.25)
    expect_lt(abs(mean(log(value(hier, "lambda", j, 10000))) - mean(log(l)))/sd(log(l)), 0.25)
  }
})

# (C542, mcmc-kernels.md L5) features as expressions of the other blocks' variables, their values and gradients
# generated: 2 * v with phi -1/2 is the oracle metric (features [1, v], phi [0, -1]) exactly, so the same chain
test_that("a feature written as an expression gives the metric it equals", {
  a = hier_run(funnel_lines, funnel_move(0.2, 5), "hier_feature_a", list(v = 0, x = rep(0.5, 5)), 200)
  b = hier_run(funnel_lines, "metropolis_hastings(hmc([v, x], step = 0.2, steps = 5, metric = hierarchical(upper = [v], lower = [x], features = [1, 2 * v], phi = [0, -0.5])))",
               "hier_feature_b", list(v = 0, x = rep(0.5, 5)), 200)
  expect_equal(a$Value, b$Value)
  expect_error(hier_run(funnel_lines, "metropolis_hastings(hmc([v, x], step = 0.2, steps = 5, metric = hierarchical(upper = [v], lower = [x], features = [1, x[1] + v])))",
                        "hier_feature_c", list(v = 0, x = rep(0.5, 5)), 5), "other blocks")
})

test_that("a nonlinear feature keeps the funnel's marginal of v (its gradient enters the integrator)", {
  skip_on_cran()
  o = hier_run(funnel_lines, "metropolis_hastings(hmc([v, x], step = 0.2, steps = 10, metric = hierarchical(upper = [v], lower = [x], features = [1, v - 0.02 * v^2], phi = [0, -1])))",
               "hier_feature_nl", list(v = 0, x = rep(0.5, 5)), 10000)
  v = o$Value[o$ParameterName == "v"][-(1:1000)]
  expect_lt(abs(mean(v)), 0.3)
  expect_lt(abs(sd(v)/3 - 1), 0.1)
})

# (C542, L5) smc_adapt = score_fit(…): the masses fitted to each generation's scores at the tempered target
smc_funnel_file = function(particles, adapt = ", smc_adapt = score_fit()")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(funnel_lines, "algorithm smc {",
               paste0("  move = metropolis_hastings(hmc([v, x], step = 0.3, steps = 8, metric = hierarchical(upper = [v], lower = [x], features = [1, v]))", adapt, ")"),
               "  termination = iterations(5)", "  sequence = annealing(power, [0, 0.1, 0.3, 0.6, 1])",
               paste0("  particles = ", particles), "}"), f)
  f
}

test_that("score_fit in SMC runs, and is refused without the hierarchical metric", {
  f = smc_funnel_file(50)
  on.exit(unlink(c(f, "hier_smc_fit"), recursive = TRUE), add = TRUE)
  unlink("hier_smc_fit", recursive = TRUE)
  expect_silent(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hier_smc_fit", seed = 1)))
  g = tempfile(fileext = ".ilike")
  writeLines(c(funnel_lines, "algorithm smc {", "  move = metropolis_hastings(hmc([v, x], step = 0.3, steps = 8), smc_adapt = score_fit())",
               "  termination = iterations(5)", "  sequence = annealing(power, [0, 1])", "  particles = 20", "}"), g)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(g), seed = 1), "hierarchical")
  unlink(g)
})

test_that("SMC with score_fit has the funnel's marginal of v", {
  skip_on_cran()
  f = smc_funnel_file(2000)
  on.exit(unlink(c(f, "hier_smc_fit_long"), recursive = TRUE), add = TRUE)
  unlink("hier_smc_fit_long", recursive = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "hier_smc_fit_long", seed = 1))
  o = ilike::load_smc_output("hier_smc_fit_long")
  o = o[(o$Target == max(o$Target)) & (o$ParameterName == "v"), ]
  o = o[o$Iteration == max(o$Iteration), ]
  w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
  m = sum(w*o$Value)
  expect_lt(abs(m), 0.3)
  expect_lt(abs(sqrt(sum(w*(o$Value - m)^2))/3 - 1), 0.15)
})

# (C590, RL in dev/algorithms/mcmc-kernels.md) langevin(…, metric = hierarchical(…)): Riemannian MALA (under
# metropolis_hastings) and SGLD (under unadjusted) with V2's metric; its masses depend only on the other blocks, so the
# Riemannian correction is 0 and the step is x + (s/2) M(x)^-1 g + sqrt(s) M(x)^-1/2 xi
test_that("langevin with the hierarchical metric: MALA reaches the funnel's neck; score_fit learns the oracle", {
  metric = "metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0, -1])"
  o = hier_run(funnel_lines, paste0("metropolis_hastings(langevin([v, x], 1, 0.3, ", metric, "))"), "rl_short", list(v = 0, x = rep(0.5, 5)), 200)
  expect_true(all(is.finite(o$Value)))
  o = hier_run(funnel_lines, paste0("unadjusted(langevin([v, x], 1, 0.02, ", metric, "))"), "rl_short_u", list(v = 0, x = rep(0.5, 5)), 200)
  expect_true(all(is.finite(o$Value)))
  expect_error(hier_run(funnel_lines, paste0("metropolis(norm_rw([v, x], 1, ", metric, "))"), "rl_refused", list(v = 0, x = rep(0.5, 5)), 5))
  skip_on_cran()
  # (measured, 300,000 iterations: with the oracle metric v's sd 2.945 and P(v < -3) 0.168, exact 3 and 0.159; with a
  # fixed mass 2.642 and 0.065: it does not reach the neck)
  v = function(o) o$Value[o$ParameterName == "v"][-(1:2000)]
  oracle = v(hier_run(funnel_lines, paste0("metropolis_hastings(langevin([v, x], 1, 0.3, ", metric, "))"), "rl_oracle", list(v = 0, x = rep(0.5, 5)), 100000))
  fixed = v(hier_run(funnel_lines, "metropolis_hastings(langevin([v, x], diag(6), 0.3))", "rl_fixed", list(v = 0, x = rep(0.5, 5)), 100000))
  expect_lt(abs(mean(oracle < -3) - pnorm(-1)), 0.05)
  expect_lt(mean(fixed < -3), 0.11)
  # score_fit learns phi from the scores (measured: the slopes -0.94 to -0.97 after 20,000 iterations; oracle -1)
  d = tempfile()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(d, f), recursive = TRUE), add = TRUE)
  dir.create(d)
  writeLines(c(funnel_lines, "algorithm mcmc {", "  move m = metropolis_hastings(langevin([v, x], 1, 0.3, metric = hierarchical(upper = [v], lower = [x], features = [1, v])), adapt = score_fit(until = iterations(20000)))",
               "  termination = iterations(20000)", "}"), f)
  suppressMessages(ilike::MCMC(ilike::compile(f), results_name = "o", results_path = d, seed = 1, initial_values = list(list(v = 0, x = rep(0.5, 5)))))
  a = ilike::load_mcmc_adaptation(file.path(d, "o"))$final
  slopes = a$Value[grepl("^phi\\[2,1,[0-9]+,2\\]$", a$Parameter)]
  expect_equal(length(slopes), 5)
  expect_lt(max(abs(slopes + 1)), 0.15)
})

# (C591, RS) langevin(…, metric = expanded_mean) (Patterson & Teh 2013): the metric diag(theta)^-1 of a positive theta,
# Riemannian correction 1, mirrored at 0; on the expanded-mean form of a probability vector, theta[k] ~ gamma(alpha[k], 1)
# with p = theta / sum(theta), whose exact posterior of p is Dirichlet(alpha + n)
test_that("metric = expanded_mean: MALA against the Dirichlet posterior; refusals", {
  set.seed(2)
  y = sample(1:5, 2000, TRUE, c(0.5, 0.3, 0.15, 0.04, 0.01))
  n = tabulate(y, 5)
  alpha = c(0.5, 0.5, 0.5, 0.1, 0.1)
  a = alpha + n
  lines = function(move, iterations, prior = "gamma(alpha[k], 1)") c(paste0("data { y = [", paste(y, collapse = ", "), "]; alpha = [", paste(alpha, collapse = ", "), "] }"),
    "model {", paste0("  for (k in 1:5) theta[k] ~ ", prior), "  for (i in 1:2000) factor lik += log(theta[y[i]]) - log(sum(j in 1:5, theta[j]))", "}",
    "algorithm m {", paste0("  move = ", move), paste0("  termination = iterations(", iterations, ")"), "}")
  f = tempfile(fileext = ".ilike")
  d = tempfile()
  dir.create(d)
  on.exit(unlink(c(f, d), recursive = TRUE), add = TRUE)
  run = function(move, iterations, prior = "gamma(alpha[k], 1)") {
    writeLines(lines(move, iterations, prior), f)
    name = basename(tempfile("o")) # (a fresh results folder for each run)
    suppressMessages(ilike::MCMC(ilike::compile(f), algorithm = "m", results_name = name, results_path = d, seed = 1, initial_values = list(list(theta = (n + 1)/2000))))
    o = ilike::load_mcmc_output(file.path(d, name))
    th = sapply(1:5, function(k) o$Value[(o$ParameterName == "theta") & (o$Dimension == k)])
    th[-(1:(nrow(th) %/% 10)), , drop = FALSE]/rowSums(th[-(1:(nrow(th) %/% 10)), , drop = FALSE])
  }
  p = run("metropolis_hastings(langevin(theta, 1, 0.002, metric = expanded_mean))", 300)
  expect_true(all(p > 0))
  expect_error(run("metropolis_hastings(langevin(theta, 1, 0.002, metric = flat))", 5), "expanded_mean")
  expect_error(run("metropolis_hastings(langevin(theta, 1, 0.002, metric = expanded_mean))", 5, prior = "norm(0, 1)"), "must be positive by its prior")
  skip_on_cran()
  # (measured, 40,000 iterations, 5.5 s: every mean within 1e-4 of the exact and every sd within 5%)
  p = run("metropolis_hastings(langevin(theta, 1, 0.002, metric = expanded_mean))", 40000)
  expect_lt(max(abs(colMeans(p) - a/sum(a))), 0.002)
  expect_lt(max(abs(apply(p, 2, sd)/sqrt(a*(sum(a) - a)/(sum(a)^2*(sum(a) + 1))) - 1)), 0.15)
})

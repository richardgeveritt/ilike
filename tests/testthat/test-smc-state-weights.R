# (dev/algorithms/smc.md WS) SMC with MCMC moves whose chains store several
# states: each stored state is a draw for the target its move was made under,
# and, reweighted to the next target by its own incremental weight, is
# properly weighted for it (as in waste-free SMC). So every stored state has
# its own LogWeight, the weights of a target's rows sum to 1, and an estimate
# may use every row. Where the earlier states' weights would need new factor
# evaluations (data tempering), only each particle's final state is written.

ws_annealed_file = function(iterations, particles)
{
  # theta ~ N(1, 1), y_i ~ N(theta, 1), the likelihood annealed: at power p
  # the target is N((1 + p sum(y))/(1 + 3p), 1/(1 + 3p))
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.9, 1.1, 0.4] }", "model {", "  theta ~ norm(1, 1)", "  for (i in 1:3) y[i] ~ norm(theta, 1)", "}",
               "algorithm smc {", "  move a = metropolis(norm_rw(theta, 0.5))", paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 0.3, 0.7, 1])", paste0("  particles = ", particles), "}"), f)
  f
}

ws_rows_per_target = function(output) as.vector(table(output$Target))
ws_weight_sums = function(output) as.vector(tapply(exp(output$LogWeight), output$Target, sum))

# the weighted mean and variance of theta from every row of each target
ws_moments = function(output)
{
  t(sapply(sort(unique(output$Target)), function(target) {
    o = output[output$Target == target, ]
    w = exp(o$LogWeight)
    m = sum(w*o$Value)/sum(w)
    c(mean = m, var = sum(w*(o$Value - m)^2)/sum(w))
  }))
}

ws_has_state_weights = function(results_name, target)
{
  h = hdf5r::H5File$new(file.path(results_name, "ilike_smc", "output.h5"), "r")
  on.exit(h$close_all())
  "state_log_weights" %in% names(h[[paste0("iteration/", target)]])
}

test_that("a move storing one state per particle writes no state weights, and its weights are unchanged", {
  on.exit(unlink(c("ws_one", "ws_three"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(ws_annealed_file(1, 200)))
  ilike::SMC_with_MCMC(recipe, results_name = "ws_one", seed = 1)
  o = ilike::load_smc_output("ws_one")
  expect_false(ws_has_state_weights("ws_one", max(o$Target)))
  expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
  recipe = suppressMessages(ilike::compile(ws_annealed_file(3, 200)))
  ilike::SMC_with_MCMC(recipe, results_name = "ws_three", seed = 1)
  o = ilike::load_smc_output("ws_three")
  expect_true(ws_has_state_weights("ws_three", max(o$Target)))
  # three rows per particle after the first target, weights summing to 1
  expect_identical(max(ws_rows_per_target(o)), 600L)
  expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
  # the final state's weight is the particle's (relative to the other
  # particles' final states)
  last = o[(o$Target == max(o$Target)) & (o$Iteration == 3), ]
  h = hdf5r::H5File$new(file.path("ws_three", "ilike_smc", "output.h5"), "r")
  particle_weights = h[[paste0("iteration/", max(o$Target))]][["unnormalised_log_weights"]]$read()
  h$close_all()
  expect_equal(last$LogWeight - max(last$LogWeight), particle_weights - max(particle_weights), tolerance = 1e-12)
})

test_that("every stored state's weight: all rows give each annealed target's moments, on the flat and per-particle paths", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally
  on.exit(unlink(c("ws_flat", "ws_rich"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(ws_annealed_file(3, 3000)))
  rich = recipe
  rich$force_rich_generations = TRUE
  ilike::SMC_with_MCMC(recipe, results_name = "ws_flat", seed = 2)
  ilike::SMC_with_MCMC(rich, results_name = "ws_rich", seed = 2)
  y = c(0.9, 1.1, 0.4)
  for (name in c("ws_flat", "ws_rich"))
  {
    o = ilike::load_smc_output(name)
    expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
    powers = as.numeric(sub("^power=([^;]*);.*$", "\\1", unique(o[, c("Target", "TargetParameters")])$TargetParameters))
    moments = ws_moments(o)
    expect_equal(unname(moments[, "mean"]), (1 + powers*sum(y))/(1 + 3*powers), tolerance = 0.05)
    expect_equal(unname(moments[, "var"]), 1/(1 + 3*powers), tolerance = 0.1)
  }
})

test_that("where the earlier states' weights would need new factor evaluations, only each particle's final state is written", {
  on.exit(unlink("ws_data", recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.9, 1.1, 0.4, 1.7] }", "model {", "  mu ~ norm(0, 10)", "  for (i in 1:4) y[i] ~ norm(mu, 1)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(mu, 0.3))", "  termination = iterations(3)",
               "  sequence = data(fraction, [0, 0.5, 1])", "  particles = 200", "}"), f)
  ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "ws_data", seed = 1)
  o = ilike::load_smc_output("ws_data")
  expect_identical(unique(o$Iteration), 1L)
  expect_identical(ws_rows_per_target(o), rep(200L, length(unique(o$Target))))
  expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
})

test_that("an inner SMC's stored states are weighted in the nested output (AS-PMMH, two states per inner particle)", {
  on.exit(unlink("ws_nested", recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("constants { real s = 70.71067811865476; vector one = rep(1, 25) }", "data { ybar = 0.109 }", "model {",
               "  for (j in 1:25) theta[j] ~ norm(0, s)",
               "  reparameterise theta = active_subspace(active = a, inactive = i, k = 1, draws = 200)",
               paste0("  integrate i with smc(particles = 10, move = metropolis_hastings(prior(i)), sequence = annealing(power, ",
                      "[0, 0.0007716049, 0.01234568, 0.0625, 0.1975309, 0.4822531, 1]), termination = iterations(2), keep = true)"),
               "  g <- t(one) %*% theta", "  ybar ~ norm(g[1], 0.1)", "}",
               "algorithm mcmc {", "  move ma = metropolis(norm_rw(a, 0.06))", "  termination = iterations(20)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "ws_nested", seed = 2, initial_values = list(list(a = 0.02)))
  nested = ilike::load_smc_output("ws_nested", nesting_level = 1, factor = 2, as.mcmc = TRUE)
  first = nested[(nested$ParameterName == "i") & (nested$Dimension == 1) & (nested$Target == max(nested$Target)), ]
  # each outer iteration's final inner generation: two states per inner particle, weights summing to 1
  expect_identical(as.vector(table(first$ExternalIndex)), rep(20L, 20))
  expect_equal(as.vector(tapply(exp(first$LogWeight), first$ExternalIndex, sum)), rep(1, 20), tolerance = 1e-10)
})

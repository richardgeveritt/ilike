# (dev/algorithms/smc.md WS, WP; owner, 2026-12-17) SMC with MCMC moves: each
# particle is its chain's final state, in the output and for the adaptors, on
# the flat and the per-particle path. The chain's earlier states were made
# under the previous target, which the particle's weight does not cover, so
# they are not kept. With waste-free chains every state is a particle, with
# its own weight, in the output and for the adaptors.

ws_annealed_file = function(iterations, particles, extra = NULL, move = "metropolis(norm_rw(theta, 0.5))")
{
  # theta ~ N(1, 1), y_i ~ N(theta, 1), the likelihood annealed: at power p
  # the target is N((1 + p sum(y))/(1 + 3p), 1/(1 + 3p))
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.9, 1.1, 0.4] }", "model {", "  theta ~ norm(1, 1)", "  for (i in 1:3) y[i] ~ norm(theta, 1)", "}",
               "algorithm smc {", paste0("  move a = ", move), paste0("  termination = iterations(", iterations, ")"),
               "  sequence = annealing(power, [0, 0.3, 0.7, 1])", paste0("  particles = ", particles), extra, "}"), f)
  f
}

ws_rows_per_target = function(output) as.vector(table(output$Target))
ws_weight_sums = function(output) as.vector(tapply(exp(output$LogWeight), output$Target, sum))
ws_without_time = function(name) { o = ilike::load_smc_output(name); o[, setdiff(names(o), "Time")] }

test_that("a move of several iterations writes each particle's final state only, on both paths", {
  on.exit(unlink(c("ws_one", "ws_three", "ws_three_rich", "ws_adapting"), recursive = TRUE), add = TRUE)
  one = suppressMessages(ilike::compile(ws_annealed_file(1, 200)))
  three = suppressMessages(ilike::compile(ws_annealed_file(3, 200)))
  rich = three
  rich$force_rich_generations = TRUE
  z1 = ilike::SMC_with_MCMC(one, results_name = "ws_one", seed = 1)
  # (one chunk: the per-particle path has a single random-number stream)
  z3 = ilike::SMC_with_MCMC(three, results_name = "ws_three", seed = 1, grain_size = 200)
  z3r = ilike::SMC_with_MCMC(rich, results_name = "ws_three_rich", seed = 1, grain_size = 200)
  for (name in c("ws_one", "ws_three"))
  {
    o = ilike::load_smc_output(name)
    expect_identical(unique(o$Iteration), 1L)
    expect_identical(ws_rows_per_target(o), rep(200L, length(unique(o$Target))))
    expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
  }
  # the flat and per-particle paths give the same run and output
  expect_identical(z3r, z3)
  expect_identical(ws_without_time("ws_three_rich"), ws_without_time("ws_three"))
  # a move that adapts records every state in its chain; the output keeps the final one
  adapting = suppressMessages(ilike::compile(ws_annealed_file(3, 100, move = "metropolis(norm_rw(theta, 0.5), adapt = scale())")))
  ilike::SMC_with_MCMC(adapting, results_name = "ws_adapting", seed = 1)
  o = ilike::load_smc_output("ws_adapting")
  expect_identical(unique(o$Iteration), 1L)
  expect_identical(ws_rows_per_target(o), rep(100L, length(unique(o$Target))))
})

test_that("a population adaptor reads the particles' final states: the flat and per-particle paths agree", {
  on.exit(unlink(c("ws_adaptor", "ws_adaptor_rich"), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(ws_annealed_file(3, 200, move = "metropolis(norm_rw(theta, 0.5), smc_adapt = gaussian(2.38))")))
  rich = recipe
  rich$force_rich_generations = TRUE
  z = ilike::SMC_with_MCMC(recipe, results_name = "ws_adaptor", seed = 1, grain_size = 200)
  z_rich = ilike::SMC_with_MCMC(rich, results_name = "ws_adaptor_rich", seed = 1, grain_size = 200)
  expect_identical(z_rich, z)
  expect_identical(ws_without_time("ws_adaptor_rich"), ws_without_time("ws_adaptor"))
})

test_that("with waste-free chains every state is a particle with its own weight", {
  on.exit(unlink("ws_waste_free", recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(ws_annealed_file(1, 200, extra = "  waste_free_chains = 50")))
  ilike::SMC_with_MCMC(recipe, results_name = "ws_waste_free", seed = 1)
  o = ilike::load_smc_output("ws_waste_free")
  last = o[o$Target == max(o$Target), ]
  expect_identical(nrow(last), 200L)
  expect_gt(length(unique(round(last$LogWeight, 12))), 50)
  expect_equal(ws_weight_sums(o), rep(1, length(unique(o$Target))), tolerance = 1e-10)
})

test_that("the final states give each annealed target's moments, on the flat and per-particle paths", {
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
    powers = as.numeric(sub("^power=([^;]*);.*$", "\\1", unique(o[, c("Target", "TargetParameters")])$TargetParameters))
    moments = t(sapply(sort(unique(o$Target)), function(target) {
      r = o[o$Target == target, ]
      w = exp(r$LogWeight)
      m = sum(w*r$Value)
      c(mean = m, var = sum(w*(r$Value - m)^2))
    }))
    expect_equal(unname(moments[, "mean"]), (1 + powers*sum(y))/(1 + 3*powers), tolerance = 0.05)
    expect_equal(unname(moments[, "var"]), 1/(1 + 3*powers), tolerance = 0.1)
  }
})

test_that("data tempering writes each particle's final state", {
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

test_that("an inner SMC's particles are its chains' final states in the nested output (AS-PMMH, two iterations per move)", {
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
  expect_identical(as.vector(table(first$ExternalIndex)), rep(10L, 20))
  expect_equal(as.vector(tapply(exp(first$LogWeight), first$ExternalIndex, sum)), rep(1, 20), tolerance = 1e-10)
})

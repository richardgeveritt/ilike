# (C5180, C5190) MCMC() and unbiased_MCMC() run their chains with no sequence of
# targets (SMCMCMCMove::run_chains), so no variable called power is set in
# them; and the name of the power in SMC, which is power unless the section
# gives another.

# y ~ N(v, 1), v ~ N(0, 1), the variable called v
pc_file = function(v, algorithm, model = NULL)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 3 }", "model {", paste0("  ", v, " ~ norm(0, 1)"), if (is.null(model)) paste0("  y ~ norm(", v, ", 1)") else model, "}",
               if (!is.null(algorithm)) c("algorithm a {", paste0("  ", algorithm), "}")), f)
  suppressMessages(ilike::compile(f))
}

pc_start = function(v, value) { s = list(value); names(s) = v; s }

pc_values = function(v, move, name, ...)
{
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(pc_file(v, c(paste0("move m = ", gsub("V", v, move, fixed = TRUE)), "termination = iterations(200)")),
                               initial_values = list(pc_start(v, 0.2), pc_start(v, -1)), results_name = name, seed = 1, ...))
  ilike::load_mcmc_output(name)$Value
}

test_that("a parameter called power is moved as any other", {
  # numbers in one table, numbers for each chain, whole particles' moves
  for (move in c("metropolis(norm_rw(V, 1))", "metropolis(norm_rw(V, 1), adapt = scale())", "nuts(V, step = 0.5)", "gibbs(V)"))
    expect_identical(pc_values("power", move, "pc_power"), pc_values("theta", move, "pc_theta"))
  expect_identical(pc_values("power", "metropolis(norm_rw(V, 1))", "pc_power", parallel = TRUE), pc_values("theta", "metropolis(norm_rw(V, 1))", "pc_theta"))
})

test_that("a parameter called power that no move changes keeps its starting value", {
  on.exit(unlink("pc_held", recursive = TRUE), add = TRUE)
  recipe = pc_file("power", c("move m = metropolis(norm_rw(x, 1.5))", "termination = iterations(10000)"), c("  x ~ norm(power, 1)", "  y ~ norm(x, 1)"))
  suppressMessages(ilike::MCMC(recipe, initial_values = list(list(power = -2, x = 0)), results_name = "pc_held", seed = 1))
  o = ilike::load_mcmc_output("pc_held")
  expect_true(all(o$Value[o$ParameterName == "power"] == -2))
  # x | power = -2, y = 3 ~ N(0.5, 0.5) (it was N(2, 0.5), power being held at 1)
  expect_equal(mean(o$Value[o$ParameterName == "x"]), 0.5, tolerance = 0.15)
})

test_that("unbiased MCMC with a parameter called power", {
  on.exit(unlink(c("pc_pairs_power", "pc_pairs_theta"), recursive = TRUE), add = TRUE)
  run = function(v, name) {
    suppressMessages(ilike::unbiased_MCMC(pc_file(v, paste0("move m = metropolis(norm_rw(", v, ", 1))")), pairs = 5, burn_in = 5, length = 30, lag = 2,
                                          results_name = name, seed = 3))
    ilike::load_unbiased_mcmc_output(name)$Value
  }
  expect_identical(run("power", "pc_pairs_power"), run("theta", "pc_pairs_theta"))
})

test_that("SMC refuses a sequence variable that is a variable of the model, and takes another name", {
  smc = function(v, sequence)
    suppressMessages(as.numeric(ilike::SMC(pc_file(v, c(paste0("move m = metropolis(norm_rw(", v, ", 1))"), sequence, "termination = iterations(2)")),
                                           number_of_particles = 500, seed = 1)))
  # the automatic name (no sequence), and the name given
  expect_error(smc("power", NULL), "also a variable of this model")
  expect_error(smc("power", "sequence = annealing(power, [0, 1])"), "power is a variable of the model")
  expect_error(smc("power", "sequence = tempering(power, [0, 1])"), "power is a variable of the model")
  # another name: the evidence of the model with its variable renamed
  expect_identical(smc("power", "sequence = annealing(beta, [0, 0.5, 1])"), smc("theta", "sequence = annealing(power, [0, 0.5, 1])"))
  expect_identical(smc("theta", NULL), smc("theta", "sequence = tempering(beta, [0, 1])"))
  # an inner SMC
  inner = function(name) c(paste0("  integrate u with smc(particles = 10, move = metropolis(norm_rw(u, 1)), termination = iterations(1), sequence = annealing(", name,
                                  ", [0, 0.5, 1]))"), "  u ~ norm(power, 1)", "  y ~ norm(u, 1)")
  expect_error(pc_file("power", NULL, inner("power")), "power is a variable of the model")
  expect_error(pc_file("power", NULL, inner("beta")), NA)
})

test_that("repeat(T, variable = beta) names the power", {
  marginal = function(v, sequence)
    suppressMessages(as.numeric(ilike::SMC_marginal(pc_file(v, c(paste0("kernel = norm_rw(", v, ", 1)"), sequence)), number_of_particles = 200, seed = 1)))
  expect_error(marginal("power", "sequence = repeat(3)"), "repeat\\(T, variable = beta\\)")
  expect_identical(marginal("power", "sequence = repeat(3, variable = beta)"), marginal("theta", "sequence = repeat(3)"))
  expect_error(marginal("theta", "sequence = repeat(3, variable = 2)"), "variable is a name")
})

test_that("MCMC ignores smc_adapt, with a message", {
  # (C5210) the moves were set from the starting points, weighted by the posterior: from eight draws of the prior the
  # chains then stayed near a line (mean of a 0.06, exact 0.746)
  run = function(move, name, chains = 3) {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 1.5 }", "model {", "  a ~ norm(0, 1)", "  b ~ norm(0, 1)", "  y ~ norm(a + b, 0.1)", "}", "algorithm m {", paste0("  ", move),
                 "  termination = iterations(100)", "}"), f)
    recipe = suppressMessages(ilike::compile(f))
    said = character(0)
    withCallingHandlers(ilike::MCMC(recipe, number_of_chains = chains, results_name = name, seed = 1),
                        message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
    list(values = ilike::load_mcmc_output(name)$Value, told = any(grepl("smc_adapt = ... is ignored", said, fixed = TRUE)))
  }
  moves = c("move m = metropolis(mvnorm_rw([a, b], [[1, 0], [0, 1]])%s)" = "gaussian(2.38)",
            "move m = metropolis_hastings(hmc([a, b], step = 0.05, steps = 5)%s)" = "esjd(step = [0.01, 0.2], steps = [2, 10])",
            "move m = metropolis_hastings(hmc([a, b], step = 0.05, steps = 5)%s)" = "pretune(max_steps = 10)")
  for (k in seq_along(moves)) {
    adapted = run(sprintf(names(moves)[k], paste0(", smc_adapt = ", moves[[k]])), "pc_smc_adapt")
    plain = run(sprintf(names(moves)[k], ""), "pc_no_adapt")
    expect_identical(adapted$values, plain$values)
    expect_true(adapted$told)
    expect_false(plain$told)
  }
  # moves on the elements of a variable
  recipe = function(adapt) pc_file("theta", c(paste0("for (j in 1:2) move m = metropolis(norm_rw(x[j], 1)", adapt, ")"), "termination = iterations(50)"),
                                   c("  for (j in 1:2) x[j] ~ norm(theta, 1)", "  y ~ norm(x[1] + x[2], 1)"))
  on.exit(unlink("pc_elements", recursive = TRUE), add = TRUE)
  values = lapply(c("", ", smc_adapt = gaussian(2.38)"), function(adapt) {
    unlink("pc_elements", recursive = TRUE)
    suppressMessages(ilike::MCMC(recipe(adapt), number_of_chains = 3, results_name = "pc_elements", seed = 1))
    ilike::load_mcmc_output("pc_elements")$Value
  })
  expect_identical(values[[1]], values[[2]])
})

# (C5240) a prior written as a function: the compiler does not know its
# variables, so the clash is found at the run's trial draw, before it starts
pc_function_file = function(v, algorithm = NULL, likelihood = "  factor l = density(log = cpp::ll)")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 3 }", "model {", "  prior p = density(log = cpp::lp, simulate = cpp::sp)", likelihood, "}", "cpp {",
               sprintf("double lp(const Parameters &p) { return dnorm(p[\"%s\"][0], 0.0, 1.0) + dnorm(p[\"x\"][0], 0.0, 1.0); }", v),
               sprintf("Parameters sp(RandomNumberGenerator &rng) { Parameters out(\"%s\", rnorm(rng, 0.0, 1.0)); out[\"x\"] = rnorm(rng, 0.0, 1.0); return out; }", v),
               sprintf("double ll(const Parameters &p, const Data &d) { return dnorm(d[\"y\"][0], p[\"%s\"][0], 1.0); }", v), "}",
               if (!is.null(algorithm)) c("algorithm a {", paste0("  ", algorithm), "}")), f)
  suppressMessages(ilike::compile(f))
}

test_that("a sequence variable with the name of a variable of a prior written in C++ is refused at the run", {
  clash = "is also a variable of this model"
  # (the move is on x alone: the variable called power was held at the power, and the evidence was wrong with no message)
  smc = function(v, sequence, move = "move m = metropolis(norm_rw(x, 1))")
    suppressMessages(as.numeric(ilike::SMC(pc_function_file(v, c(move, sequence)), number_of_particles = 300, seed = 1)))
  expect_error(smc("power", NULL), clash)
  expect_error(smc("power", NULL), "no sequence calls it power")
  expect_error(smc("power", "sequence = annealing(power, [0, 0.5, 1])"), clash)
  expect_error(smc("level", c("sequence = nested_sampling(level)", "target = cess(0.5)", "termination = remaining(1e-2)")), clash)
  for (weighting in c("backward", "marginal"))
    expect_error(smc("power", c(paste0("weighting = ", weighting), "sequence = annealing(power, [0, 0.5, 1])"), "kernel = mvnorm_rw([power, x], [[1, 0], [0, 1]])"), clash)
  expect_error(smc("power", "sequence = repeat(3)", "kernel = mvnorm_rw([power, x], [[1, 0], [0, 1]])"), clash)
  expect_error(suppressMessages(ilike::IENKI(pc_function_file("power", likelihood = "  factor o = linear_gaussian(data = y, state = power, matrix = 1, covariance = 1)"),
                                             number_of_ensemble_members = 50, seed = 1)), clash)
  # with another name: the numbers of the model with its variable renamed
  expect_identical(smc("power", "sequence = annealing(beta, [0, 0.5, 1])"), smc("theta", "sequence = annealing(power, [0, 0.5, 1])"))
  expect_equal(smc("power", "sequence = annealing(beta, [0, 0.5, 1])"), dnorm(3, 0, sqrt(2), log = TRUE), tolerance = 0.1)
  # no sequence, no clash
  expect_error(suppressMessages(ilike::IS(pc_function_file("power"), number_of_importance_points = 50, seed = 1)), NA)
  on.exit(unlink("pc_function", recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::MCMC(pc_function_file("power", c("move m = metropolis(norm_rw(power, 1))", "termination = iterations(20)")),
                                            initial_values = list(list(power = 0, x = 0)), results_name = "pc_function", seed = 1)), NA)
})

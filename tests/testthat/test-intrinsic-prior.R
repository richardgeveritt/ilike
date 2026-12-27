# An intrinsic field (x ~ besag(...), or gmrf(Q, s) with a singular Q) has an
# improper prior, whose simulator returns zeros so that an MCMC chain can
# start. Algorithms whose first points are draws of the prior refuse it.

intrinsic_file = function(prior, data = "E = [[1, 2], [2, 3], [3, 4]]") {
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { ", data), "  y = [0.5, -0.3, 0.8, 1.2] }", "model {", paste0("  x ~ ", prior),
               "  for (i in 1:4) y[i] ~ norm(x[i], 0.5)", "}",
               "algorithm is { importance_points = 2000 }",
               "algorithm smc {", "  sequence = annealing(power, [0, 0.5, 1])", "  move m = metropolis(norm_rw(x, 0.3))", "  termination = iterations(1)", "}",
               "algorithm backward {", "  weighting = backward", "  kernel = norm_rw(x, 0.3)", "  sequence = annealing(power, [0, 0.5, 1])", "}",
               "algorithm mcmc {", "  move m = metropolis(norm_rw(x, 0.3))", "  termination = iterations(50)", "}"), f)
  f
}

test_that("importance sampling and SMC refuse to draw their first points from an intrinsic prior; MCMC still starts", {
  message_of = "is an intrinsic field (besag, or gmrf with a singular precision matrix), which is improper and cannot be drawn from"
  chain = "[[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]"
  singular = "[[1, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 1]]"
  for (f in c(intrinsic_file("besag(E, 1, 4)"), intrinsic_file("gmrf(Q, 1)", paste0("Q = ", singular))))
  {
    recipe = ilike::compile(f)
    expect_error(suppressMessages(ilike::IS(recipe, algorithm = "is", seed = 1)), message_of, fixed = TRUE)
    expect_error(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "smc", number_of_particles = 20, seed = 1)), message_of, fixed = TRUE)
    expect_error(suppressMessages(ilike::SMC(recipe, algorithm = "backward", number_of_particles = 20, seed = 1)), message_of, fixed = TRUE)
    # a chain may start at the zeros (the posterior is proper)
    directory = tempfile()
    ilike::MCMC(recipe, algorithm = "mcmc", results_path = dirname(directory), results_name = basename(directory), seed = 1)
    output = ilike::load_mcmc_output(directory)
    expect_true(all(is.finite(output$Value)))
    unlink(c(f, directory), recursive = TRUE)
  }
  # a gmrf with a positive definite Q is proper: importance sampling from it gives the evidence, N(y; 0, Q^-1 + 0.25 I)
  f = intrinsic_file("gmrf(Q, 1)", paste0("Q = ", chain))
  Q = matrix(c(2, -1, 0, 0, -1, 2, -1, 0, 0, -1, 2, -1, 0, 0, -1, 2), 4)
  y = c(0.5, -0.3, 0.8, 1.2)
  V = solve(Q) + 0.25*diag(4)
  exact = -0.5*(4*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(y*solve(V, y)))
  expect_equal(as.numeric(suppressMessages(ilike::IS(f, algorithm = "is", seed = 1))), exact, tolerance = 0.05)
  unlink(f)
})

# x[i] seen with sd 1: the moves and the integral that draw x from its prior
# took the simulator's zeros for draws (a chain of zeros for ever; the density
# at x = 0 for the integral)
test_that("prior(x), conditional_is(x) and integrate x with is(...) refuse an intrinsic field", {
  file = function(prior, move = NULL, integrate = NULL, Q = "[[1, -1, 0], [-1, 2, -1], [0, -1, 1]]") {
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = [0.3, 1.4, 0.9]; Q = ", Q, "; E = [[1, 2], [2, 3]] }"), "model {", "  a ~ norm(0, 1)", paste("  x ~", prior),
                 "  for (i in 1:3) y[i] ~ norm(x[i] + a, 1)", integrate, "}",
                 if (!is.null(move)) c("algorithm mcmc {", paste("  move m =", move), "  termination = iterations(5)", "}")), f)
    f
  }
  run = function(f) suppressMessages(ilike::MCMC(ilike::compile(f), initial_values = list(list(a = 0, x = c(0, 0, 0))), seed = 1))
  for (move in c("metropolis_hastings(prior(x))", "conditional_is(x, points = 5, by = block)"))
  {
    expect_error(ilike::compile(file("besag(E, 1, 3)", move)), "is an intrinsic field, whose prior is improper and cannot be drawn from", fixed = TRUE)
    expect_error(run(file("gmrf(Q, 1)", move)), "with a singular Q is an intrinsic field, whose prior is improper", fixed = TRUE)
    # a Q that is not singular still runs
    expect_error(run(file("gmrf(Q, 1)", move, Q = "[[2, -1, 0], [-1, 2, -1], [0, -1, 2]]")), NA)
  }
  integrate = "  integrate x with is(points = 5000)"
  expect_error(ilike::compile(file("besag(E, 1, 3)", integrate = integrate)), "integrate x with is(...): x ~ besag(...) is an intrinsic field", fixed = TRUE)
  expect_error(suppressMessages(ilike::evaluate_log(ilike::compile(file("gmrf(Q, 1)", integrate = integrate)), parameters = list(a = 0), seed = 1)),
               "integrate x with is(...): x ~ gmrf(Q, s) with a singular Q is an intrinsic field", fixed = TRUE)
  # laplace(...) takes only x's shape, and is exact here
  S = matrix(c(1, -1, 0, -1, 2, -1, 0, -1, 1), 3); y = c(0.3, 1.4, 0.9); P = S + diag(3)
  exact = dnorm(0, log = TRUE) - 1.5*log(2*pi) - log(2*pi) + 0.5*log(3) + 1.5*log(2*pi) - 0.5*log(det(P)) - 0.5*sum(y^2) + 0.5*sum(y*solve(P, y))
  for (prior in c("besag(E, 1, 3)", "gmrf(Q, 1)"))
    expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(ilike::compile(file(prior, integrate = "  integrate x with laplace()")), parameters = list(a = 0)))),
                 exact - if (grepl("besag", prior)) 0.5*log(3) else 0, tolerance = 1e-8) # (besag leaves out the constant 0.5 log |Q|+)
})

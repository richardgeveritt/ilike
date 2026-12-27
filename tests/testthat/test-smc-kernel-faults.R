# Faults of the kernel samplers and of moves with estimates or threads, each
# against an exact value: marginal SMC with a kernel on some of the variables,
# controlled SMC with a resampling rule that skips steps, slice and elliptical
# moves in several threads, a tree of samplers as a factor, exchange with a
# vector parameter, Barker's proposal density, and hmc with an estimate.

k_quiet = function(expr) suppressWarnings(suppressMessages(expr))
k_file = function(...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(...), f)
  f
}

test_that("marginal SMC refuses a kernel that leaves a variable, and is right with one on all", {
  model = c("data { y = [1.0, 0.4, 1.8] }", "model {", "  a ~ norm(0, 1)", "  b ~ norm(a, 0.5)", "  for (i in 1:3) y[i] ~ norm(b, 1)", "}")
  section = function(kernel, weighting) c("algorithm s {", paste0("  kernel = ", kernel), "  sequence = annealing(power, [0, 0.3, 1])",
                                          paste0("  weighting = ", weighting), "}")
  expect_error(k_quiet(ilike::SMC(k_file(model, section("norm_rw(a, 0.4)", "marginal")), number_of_particles = 50, seed = 1)), "does not move b")
  expect_error(k_quiet(ilike::SMC_marginal(k_file(model, section("norm_rw(a, 0.4)", "marginal")), number_of_particles = 50, seed = 1)), "does not move b")
  skip_on_cran()
  y = c(1, 0.4, 1.8)
  S = matrix(1.25, 3, 3) + diag(3)
  exact = -0.5*sum(y*solve(S, y)) - 0.5*log(det(2*pi*S))
  z = as.numeric(k_quiet(ilike::SMC(k_file(model, section("mvnorm_rw([a, b], [[0.16, 0], [0, 0.16]])", "marginal")), number_of_particles = 3000, seed = 1)))
  expect_lt(abs(z - exact), 0.1)
})

# the look-ahead was added to the weights without the constant they are
# normalised by, so a step that did not resample counted it again (-104)
test_that("controlled SMC's evidence is right with a resampling rule that skips steps", {
  skip_on_cran()
  L = readLines(system.file("extdata", "lang_smc_controlled.ilike", package = "ilike"))
  L[length(L) + 1] = paste("algorithm rule { weighting = backward\n  kernel = langevin(b, diag(2), 0.05)\n  sequence = annealing(power,",
                           "[0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1])\n  twisting = controlled(iterations = 3)\n  resampling = ess(0.5) }")
  r = ilike::compile(k_file(L))
  z = sapply(1:4, function(s) as.numeric(k_quiet(ilike::SMC(r, algorithm = "rule", number_of_particles = 200, seed = s))))
  expect_lt(abs(log(mean(exp(z + 21.10535)))), 0.5)
})

# the candidate was kept in the move, which the threads share
test_that("slice and elliptical moves in SMC give the same run at any number of threads", {
  f = k_file("data { y = [1.2, 0.4, 2.1, 1.5, 0.9] }", "model {", "  theta ~ mvnorm([0, 0, 0], diag(3))",
             "  for (i in 1:5) y[i] ~ norm(theta[1] + theta[2], 1)", "}",
             "algorithm sl {", "  move m = slice(theta, 1)", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.3, 1])", "}",
             "algorithm el {", "  move m = elliptical(theta)", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.3, 1])", "}")
  r = ilike::compile(f)
  for (a in c("sl", "el"))
  {
    z = sapply(c(FALSE, TRUE, TRUE), function(p) as.numeric(k_quiet(ilike::SMC(r, algorithm = a, number_of_particles = 2000, seed = 5, parallel = p))))
    expect_identical(z[2], z[1], label = a)
    expect_identical(z[3], z[1], label = a)
  }
})

# nodes of consecutive estimates shared all but one of their random-number
# streams, moved by one node: with four groups that have the same data, the
# estimates of seeds s and s + 1 had correlation about 3/4
test_that("consecutive estimates of a tree of samplers are independent", {
  skip_on_cran()
  r = k_quiet(ilike::compile(k_file("data { y = [0.5, 1.5, 0.5, 1.5, 0.5, 1.5, 0.5, 1.5]; group = [1, 1, 2, 2, 3, 3, 4, 4] }", "model {",
    "  mu0 ~ norm(0, 1)", "  integrate mu with smc(particles = 20, tree = node(nodes(mu)), sequence = annealing(power, [0, 1]))",
    "  for (j in 1:4) mu[j] ~ norm(mu0, 1)", "  for (i in 1:8) y[i] ~ norm(mu[group[i]], 1)", "}")))
  z = sapply(1:300, function(s) k_quiet(ilike::evaluate_log(r, parameters = list(mu0 = 0.2), seed = s)))
  expect_lt(abs(cor(z[-1], z[-300])), 4/sqrt(300))
})

# only the first element of the vector was used, as a 1 x 1 matrix. Exact:
# beta[1] | x ~ gamma(3, 1.5), beta[2] | x ~ gamma(4, 3.2)
test_that("exchange with a vector in given = [...] has the exact posterior", {
  skip_on_cran()
  f = k_file("cpp {",
             "double potential(const arma::mat &field, const Parameters &p, const Data &d) { return -p[\"beta\"][0]*field(0) - p[\"beta\"][1]*(field(1) + field(2)); }",
             "Parameters draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters out; arma::mat x(3, 1); x(0) = rexp(rng, p[\"beta\"][0]); x(1) = rexp(rng, p[\"beta\"][1]); x(2) = rexp(rng, p[\"beta\"][1]); out[\"x\"] = x; return out; }",
             "}", "data { x = [0.5, 1.5, 0.7] }", "model {", "  for (k in 1:2) beta[k] ~ gamma(2, 1)",
             "  x ~ unnormalised(log = cpp::potential, given = [beta], simulate = exact(cpp::draw))", "}",
             "algorithm g {", "  move m = exchange(mvnorm_rw(beta, diag(2)*0.6))", "  termination = iterations(60000)", "}")
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  k_quiet(ilike::MCMC(f, results_name = "r", results_path = d, seed = 1, number_of_chains = 1, initial_values = list(list(beta = c(1, 1)))))
  o = ilike::load_mcmc_output(file.path(d, "r"))
  expect_equal(as.vector(tapply(o$Value, o$Dimension, mean)), c(3/1.5, 4/3.2), tolerance = 0.06)
  expect_equal(as.vector(tapply(o$Value, o$Dimension, sd)), c(sqrt(3)/1.5, 2/3.2), tolerance = 0.08)
})

# Barker's density left out its Gaussian part, which cancels in a
# Metropolis-Hastings ratio but not between two chains (2.34 for 1.017)
test_that("unbiased_MCMC with barker estimates the exact posterior mean", {
  skip_on_cran()
  y = c(1.2, 0.4, 2.1, 1.5, 0.9)
  f = k_file("data { y = [1.2, 0.4, 2.1, 1.5, 0.9] }", "model {", "  theta ~ norm(0, 1)", "  for (i in 1:5) y[i] ~ norm(theta, 1)", "}",
             "algorithm u { move m = metropolis_hastings(barker(theta, 1, 0.8)) }")
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  k_quiet(ilike::unbiased_MCMC(f, results_name = "u", results_path = d, pairs = 300, cap = 500, seed = 3,
                               initial_values = list(list(theta = 3))))
  e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output(file.path(d, "u")), "theta")
  expect_lt(e$StandardError, 0.2)
  expect_lt(abs(e$Estimate - sum(y)/6), 4*e$StandardError)
})

test_that("hmc is refused with a factor whose value is an estimate; langevin is not", {
  L = readLines(system.file("extdata", "lang_energy_score_gradient.ilike", package = "ilike"))
  L = sub("energy_score(200)", "energy_score(4)", L, fixed = TRUE)
  f = k_file(L, "algorithm h {", "  move m = metropolis_hastings(hmc(theta, step = 0.3, steps = 1))", "  termination = iterations(20)", "}")
  r = ilike::compile(f)
  start = list(list(theta = 2))
  expect_error(k_quiet(ilike::MCMC(r, algorithm = "h", seed = 1, initial_values = start)), "trajectory must be the same when followed back")
  expect_no_error(k_quiet(ilike::MCMC(r, algorithm = "mala", seed = 1, initial_values = start)))
})

# the scoring rule of lang_energy_score_gradient.ilike with few simulations: nuts
# is refused as hmc is; the PDMP moves run, with a warning (their chain spreads
# wider: sd 0.62 with 30 simulations, where langevin has 0.354)
test_that("nuts is refused with an estimated factor, and the PDMP moves warn; exact factors do neither", {
  L = readLines(system.file("extdata", "lang_energy_score_gradient.ilike", package = "ilike"))
  section = function(name, move) c(paste0("algorithm ", name, " {"), paste0("  move m = ", move), "  termination = iterations(20)", "}")
  r = ilike::compile(k_file(sub("energy_score(200)", "energy_score(4)", L, fixed = TRUE), section("n", "nuts(theta, 0.3)"), section("b", "bps(theta, 1)"),
                            section("z", "zig_zag(theta, time = 1)")))
  run = function(r, a) suppressMessages(ilike::MCMC(r, algorithm = a, seed = 1, number_of_chains = 1, initial_values = list(list(theta = 2))))
  expect_error(run(r, "n"), "trajectory must be the same when followed back")
  expect_warning(run(r, "b"), "spreads wider than the posterior")
  expect_warning(run(r, "z"), "spreads wider than the posterior")
  exact = ilike::compile(k_file("model { theta ~ norm(0, 1) }", section("n", "nuts(theta, 0.3)"), section("b", "bps(theta, 1)")))
  expect_no_warning(run(exact, "n"))
  expect_no_warning(run(exact, "b"))
})

# (a chain adapting afresh in each particle at each step gave a log evidence
# 0.13 too low with scaled_am(), on five Gaussian observations)
test_that("adapt on a move is refused when its section runs as SMC, names smc_adapt, and still runs with MCMC", {
  section = function(name, extra) c(paste0("algorithm ", name, " {"), paste0("  move m = metropolis(norm_rw(theta, 1), ", extra, ")"),
                                    "  termination = iterations(3)", "  sequence = annealing(power, [0, 1])", "}")
  r = ilike::compile(k_file("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}", section("a", "adapt = scale()"),
                            section("s", "smc_adapt = gaussian()")))
  run = function(a) suppressMessages(ilike::SMC(r, algorithm = a, number_of_particles = 50, seed = 1))
  expect_error(run("a"), "Use smc_adapt")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "a", number_of_particles = 50, seed = 1)), "Use smc_adapt")
  expect_no_warning(run("s"))
  # the same section with MCMC(), which leaves its sequence out
  expect_no_error(suppressWarnings(suppressMessages(ilike::MCMC(r, algorithm = "a", seed = 1, initial_values = list(list(theta = 0))))))
  # moves on elements, and write_algorithm(), which has no such run to describe
  f = k_file("data { y = 3 }", "model {", "  for (k in 1:2) t[k] ~ norm(0, 1)", "  y ~ norm(t[1] + t[2], 0.5)", "}", "algorithm e {",
             "  for (k in 1:2) move m = metropolis(norm_rw(t[k], 1), adapt = scale())", "  termination = iterations(3)", "  sequence = annealing(power, [0, 1])", "}")
  elements = ilike::compile(f)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(elements, number_of_particles = 50, seed = 1)), "Use smc_adapt")
  expect_error(suppressMessages(ilike::write_algorithm(SMC_with_MCMC(elements, number_of_particles = 50))), "Use smc_adapt")
  # the moves inside an integral's SMC
  f = k_file("data { y = 1 }", "model {", "  theta ~ norm(0, 1)",
             "  integrate u with smc(particles = 10, move = metropolis(norm_rw(u, 1), adapt = scaled_am()), sequence = annealing(power, [0, 1]))",
             "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}")
  expect_error(suppressMessages(ilike::evaluate_log(ilike::compile(f), parameters = list(theta = 0), seed = 1)), "Use smc_adapt")
})

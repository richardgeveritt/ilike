# A proposal made for continuous variables (a random walk, a gradient-based move) on a discrete
# parameter is refused when the file is compiled; the moves meant for discrete variables still compile.

# a model file from lines, in a temporary file
audit_b_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

# the values of one variable of a short MCMC run, the results in a temporary folder
audit_b_chain = function(file, variable, initial, seed = 1)
{
  d = tempfile(); dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(file)), results_path = d, results_name = "r", seed = seed,
                               initial_values = list(initial)))
  o = ilike::load_mcmc_output(file.path(d, "r"))
  o$Value[o$ParameterName == variable]
}

# FAILS until the lowering refuses a continuous proposal on a discrete parameter (the patch in REPORT2.md)
test_that("a continuous proposal on a discrete parameter is refused when compiling; the discrete moves are not", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  write = function(model, moves)
    writeLines(c("model {", model, "}", "algorithm a {", moves, "  termination = iterations(200)", "}"), f)
  refused = function(model, moves, proposal, variable)
  {
    write(model, moves)
    expect_error(suppressMessages(ilike::compile(f)),
                 paste0(proposal, " is a proposal for continuous variables, and ", variable, " is discrete"), fixed = TRUE)
  }
  # (before: the chain of n held numbers that are not whole)
  refused("  n ~ pois(25)", "  move m = metropolis(norm_rw(n, 3))", "norm_rw", "n")
  refused("  n ~ pois(25)", "  move m = nuts(n, step = 0.5)", "nuts", "n")
  refused("  n ~ pois(25)", "  move m = slice(n, 3)", "slice", "n")
  # (before: these ran and never moved, without a message)
  refused("  n ~ geom(0.2)", "  move m = metropolis(unif_rw(n, 3))", "unif_rw", "n")
  refused("  s ~ binom(10, 0.3)", "  move m = metropolis_hastings(langevin(s, 1, 0.5))", "langevin", "s")
  refused(c("  a ~ norm(0, 1)", "  z ~ categorical([0.2, 0.3, 0.5])"), "  move m = metropolis(mvnorm_rw([a, z], diag(2)))", "mvnorm_rw", "z")
  refused("  for (k in 1:3) s[k] ~ bern(0.3)", "  for (k in 1:3) move m = metropolis(norm_rw(s[k], 1))", "norm_rw", "s")
  # (independent proposals never proposed a whole number; optimisers moved through numbers that are not whole)
  refused("  s ~ binom(10, 0.3)", "  move m = independent_mh(norm(s, 2, 1.5))", "norm", "s")
  refused("  s ~ binom(10, 0.3)", "  move m = independent_mh(gamma(s, 2, 1))", "gamma", "s")
  refused("  s ~ binom(10, 0.3)", "  move m = adam(s)", "adam", "s")
  refused("  n ~ pois(4)", "  move m = zig_zag(n, time = 1)", "zig_zag", "n")
  # what stays: a continuous parameter beside a discrete one, and the moves made for discrete variables
  kept = function(model, moves) { write(model, moves); expect_no_error(suppressMessages(ilike::compile(f))) }
  kept(c("  a ~ norm(0, 1)", "  z ~ categorical([0.2, 0.3, 0.5])"), c("  move m = metropolis(norm_rw(a, 1))", "  move g = gibbs(z)"))
  kept("  for (k in 1:3) s[k] ~ bern(0.3)", "  for (k in 1:3) move m = metropolis(flip(s[k]))")
  kept("  n ~ pois(3)", "  move m = metropolis(grid_rw(n, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]))")
  # the discrete move's chain holds whole numbers only, and its mean is the Poisson's on 0 to 10 (2.9971; the
  # chain of 200 is too short to check more than that it is on the grid)
  x = audit_b_chain(f, "n", list(n = 3))
  expect_true(all(x == round(x)))
})

# a latent block whose elements' values are declared: the random walk took them
# to values between and beyond 0 and 1 (its terms are defined there)
test_that("a block declared with x[i] in {...} refuses moves for continuous variables, and has density 0 off its values", {
  y = c(1, 0.2, 0.9)
  f = tempfile(fileext = ".ilike"); directory = tempfile(); dir.create(directory)
  on.exit(unlink(c(f, directory), recursive = TRUE), add = TRUE)
  write = function(move, n = 20000) writeLines(c("data { y = [1, 0.2, 0.9]; from = [1, 2]; to = [2, 3] }", "model {", "  x ~ unnormalised() {", "    for (i in 1:3) x[i] in {0, 1}",
    "    for (i in 1:3) log += 0.2 * x[i]", "    for (k in 1:2) log += 0.4 * x[from[k]] * x[to[k]]", "  }", "  for (i in 1:3) y[i] ~ norm(x[i], 1)", "}",
    "algorithm a {", paste0("  ", move), paste0("  termination = iterations(", n, ")"), "}", "cpp {",
    "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters) {", "  arma::mat x = parameters[\"x\"];", "  const arma::uword i = (arma::uword)std::floor(3.0*runif(rng));",
    "  x(i) = (runif(rng) < 0.5) ? 1.0 - x(i) : x(i) + 0.5;", "  Parameters q;", "  q[\"x\"] = x;", "  return q;", "}", "}"), f)
  for (move in c("metropolis(mvnorm_rw(x, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]))", "metropolis_hastings(langevin(x, cov = 1, scale = 0.1))", "nuts(x, 0.1)"))
  {
    write(paste("move m =", move), 5)
    expect_error(suppressMessages(ilike::compile(f)), "x is discrete (x[...] in {...})", fixed = TRUE)
  }
  states = as.matrix(expand.grid(0:1, 0:1, 0:1))
  p = apply(states, 1, function(x) exp(0.2*sum(x) + 0.4*(x[1]*x[2] + x[2]*x[3]) + sum(dnorm(y, x, 1, log = TRUE))))
  exact = colSums(states*p)/sum(p)
  # a proposal of the user's that leaves the values half of the time, and gibbs
  for (move in c("move m = metropolis(cpp::step)", "for (i in 1:3) move m = gibbs(x[i], values = [0, 1])"))
  {
    write(move)
    unlink(file.path(directory, "*"), recursive = TRUE)
    suppressMessages(ilike::MCMC(f, results_name = "r", results_path = directory, seed = 1, number_of_chains = 1, initial_values = list(list(x = c(1, 0, 1)))))
    o = ilike::load_mcmc_output(file.path(directory, "r")); o = o[o$ParameterName == "x", ]
    expect_setequal(unique(o$Value), c(0, 1))
    expect_lt(max(abs(as.numeric(tapply(o$Value, o$Dimension, mean)) - exact)), 0.035)
  }
})

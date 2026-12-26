# write_algorithm(): the noise of a zeroth-order gradient in sghmc, a policy kept between the runs of an SMC sampler, and the
# combinations that stop because the run would.

war_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
war_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
war_model = function(move) war_file(c("data { y = [1.2, 0.4, 2.1] }", "model {", "  for (j in 1:2) x[j] ~ norm(0, 1)", "  factor lik = density(log = cpp::ll)", "}", "cpp {", "double ll(const Parameters &parameters, const Data &data)",
  "{ double o = 0; arma::colvec y = data[\"y\"]; for (size_t i = 0; i < y.n_elem; ++i) o += dnorm(y(i), parameters[\"x\"][0] + 2.0 * parameters[\"x\"][1], 1.0); return o; }", "}", "algorithm a {", paste0("  move m = ", move), "  termination = iterations(1)", "}"))
war_start = list(x = c(0.4, -0.3))

test_that("sghmc: the noise of a zeroth-order gradient is estimated as the text says", {
  skip_on_cran()
  y = c(1.2, 0.4, 2.1); x = war_start$x
  slope = sum(y - x[1] - 2 * x[2]) * c(1, 2)
  noise = function(gradient, expected)
  {
    f = war_model(paste0("unadjusted(sghmc(x, step = 0.1, friction = 1, noise = estimate, gradient = ", gradient, "))"))
    war_written(ilike::write_algorithm(ilike::MCMC(f, initial_values = list(war_start)), format = "markdown"), expected)
    name = basename(tempfile("war")); on.exit(unlink(name, recursive = TRUE))
    n = 1500
    suppressMessages(ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, number_of_chains = n, initial_values = rep(list(war_start), n)))
    ilike::load_mcmc_diagnostics(name)$noise
  }
  set.seed(6)
  # (the log density is quadratic, so that a central difference along u is its slope along u, exactly)
  one = function() { u = rnorm(2); sum(slope * u) * u }
  # four directions: from the spread of the estimates that they give
  b = noise("zeroth_order(mu = 0.1, repeats = 4, directions = gaussian)", c("\\frac{h}{2 d} \\sum_{i} C_{ii} \\frac{S_{i}^{2}}{4}", "its $4$ directions $u_{r}$", "(divisor $3$)"))
  own = replicate(5000, 0.1 / 4 * sum(apply(replicate(4, one()), 1, var) / 4))
  expect_gt(ks.test(b, own)$p.value, 1e-4)
  # one direction: from two estimates
  b = noise("zeroth_order(mu = 0.1, directions = gaussian)", c("F_{a}", "each a $g$, with directions of its own"))
  own = replicate(5000, 0.1 / 16 * sum((one() - one())^2))
  expect_gt(ks.test(b, own)$p.value, 1e-4)
  # the coordinates are not random, so there is no noise
  expect_lt(max(noise("zeroth_order(mu = 0.1, directions = coordinates)", "each a $g$, made again from new values")), 1e-12)
})

test_that("a policy kept from one run of an SMC sampler to the next is written", {
  model = function(warm) war_file(c("data { y = 0.8 }", "model {", "  w ~ norm(0, 1)", "  u ~ norm(w, 1)", "  y ~ norm(u, 0.7)", paste0("  integrate u with smc(particles = 30, weighting = backward, kernel = langevin(u, 1, 0.5), sequence = annealing(power, [0, 0.3, 0.6, 1]), twisting = controlled(iterations = 1", warm, "))"), "}",
                                    "algorithm mcmc {", "  move m = metropolis(norm_rw(w, 1))", "  termination = iterations(4)", "}"))
  text = function(warm) ilike::write_algorithm(ilike::MCMC(model(warm), initial_values = list(list(w = 0.5))), format = "markdown")
  war_written(text(", warm_start = \"fixed\""), "every later run, at other values of $X$, is one run with it (warm start: fixed)")
  war_written(text(", warm_start = \"previous\""), "Later, at other values of $X$, it starts from the last policy found")
  # (the first run is the same with each of them)
  first = vapply(c("", ", warm_start = \"fixed\"", ", warm_start = \"previous\""), function(warm) suppressMessages(ilike::evaluate_log(ilike::compile(model(warm)), parameters = list(w = 0.5), seed = 3)), 1)
  expect_equal(max(first) - min(first), 0)
})

test_that("combinations that a run would refuse are refused by the description", {
  text = function(move) ilike::write_algorithm(ilike::MCMC(war_model(move), initial_values = list(war_start)), format = "markdown")
  expect_error(text("newton(x, gradient = zeroth_order(mu = 0.1), hessian = stein())"), "factors = all")
  expect_error(text("sgd(x, gradient = spsa(c = 0.1), subsample = 2)"), "does not go with subsample")
  f = function(weighting, moves) war_file(c("data { y = 0.8 }", "model {", "  u ~ norm(0, 1)", "  y ~ norm(u, 0.7)", "}", "algorithm s {", moves, "  sequence = annealing(power, [0, 0.3, 0.6, 1])", paste0("  weighting = ", weighting), "  twisting = controlled(iterations = 1)", "}"))
  expect_error(ilike::write_algorithm(ilike::SMC(f("marginal", "  kernel = langevin(u, 1, 0.5)"), number_of_particles = 30)), "weighting = backward")
  expect_error(ilike::write_algorithm(ilike::SMC(f("invariant", c("  move m = metropolis(norm_rw(u, 1))", "  termination = iterations(2)")), number_of_particles = 30)), "weighting = backward")
})

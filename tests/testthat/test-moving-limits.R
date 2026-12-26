# Transforms whose limits are data or read other parameters (dev/engine.md TL)

# (iterations: put in the algorithm section, which ends the file)
limits_file = function(..., iterations = NULL)
{
  f = tempfile(fileext = ".ilike")
  lines = c(...)
  if (!is.null(iterations))
    lines = c(lines[-length(lines)], paste0("  termination = iterations(", iterations, ")"), "}")
  writeLines(lines, f)
  f
}

limits_run = function(file, start, iterations)
{
  name = basename(tempfile("limits_"))
  on.exit(unlink(c(file, name), recursive = TRUE))
  ilike::MCMC(ilike::compile(file), results_name = name, seed = 1, initial_values = list(start))
  o = ilike::load_mcmc_output(name)
  o = o[o$Iteration > iterations/10, ]
  key = if (is.null(o$Dimension)) o$ParameterName else paste0(o$ParameterName, o$Dimension)
  split(o$Value, key)
}

# (a, b) uniform on the triangle a + b < 1: means 1/3, correlation -1/2, variances 1/18.
# The marginal of a is beta(1, 2) times its own prior: a ~ beta(1, 2), b | a ~ unif(0, 1 - a)
triangle = c("model {", "  a ~ beta(1, 2)", "  b ~ unif(0, 1 - a)", "}")

test_that("a limit that reads another parameter: exact moments, moved together and apart", {
  skip_on_cran()
  sections = list(nuts = "move m = nuts([a, b], step = 0.8)",
                  hmc = "move m = metropolis_hastings(hmc([b, a], step = 0.6, steps = 5))",
                  langevin = "move m = metropolis_hastings(langevin([a, b], diag(2), 1.2), transform = auto)",
                  walk = "move m = metropolis(norm_rw([a, b], 1.5), transform = auto)",
                  apart = c("move m = nuts(b, step = 1)", "move n = metropolis(norm_rw(a, 0.4))"),
                  apart_scaled = c("move n = metropolis(norm_rw(a, 1.5), transform = auto)", "move m = metropolis_hastings(hmc(b, step = 0.7, steps = 4))"),
                  process = "move m = bps([a, b], time = 2, transform = auto)",
                  barker = "move m = metropolis_hastings(barker([a, b], diag(2), 1.2), transform = [logit(a), logit(b, 0, 1 - a)]) ")
  for (name in names(sections))
  {
    file = limits_file(triangle, "algorithm mcmc {", paste0("  ", sections[[name]]), "}", iterations = 40000)
    v = limits_run(file, list(a = 0.2, b = 0.3), 40000)
    v = setNames(v, substr(names(v), 1, 1))
    expect_equal(mean(v$a), 1/3, tolerance = 0.04, label = paste(name, "mean of a"))
    expect_equal(mean(v$b), 1/3, tolerance = 0.04, label = paste(name, "mean of b"))
    expect_equal(sd(v$a), sqrt(1/18), tolerance = 0.04, label = paste(name, "sd of a"))
    expect_equal(sd(v$b), sqrt(1/18), tolerance = 0.04, label = paste(name, "sd of b"))
    expect_equal(cor(v$a, v$b), -0.5, tolerance = 0.1, label = paste(name, "correlation"))
    expect_true(all(v$a + v$b < 1), label = name)
  }
})

test_that("nuts has no divergent transitions at a limit that moves, and has them without the transform", {
  skip_on_cran()
  count = function(extra)
  {
    file = limits_file(triangle, "algorithm mcmc {", paste0("  move m = nuts([a, b], step = 0.4", extra, ")"), "}", iterations = 1000)
    name = basename(tempfile("limits_"))
    on.exit(unlink(c(file, name), recursive = TRUE))
    suppressWarnings(ilike::MCMC(ilike::compile(file), results_name = name, seed = 1, initial_values = list(list(a = 0.2, b = 0.3))))
    sum(ilike::load_mcmc_diagnostics(name)$divergent)
  }
  expect_equal(count(""), 0)
  expect_gt(count(", transform = none"), 100)
})

test_that("a chain of limits, limits on one side, and limits for each element", {
  skip_on_cran()
  # x[1] < x[2] < x[3] through their limits; z above mu and w below z, all exact:
  # mu ~ N(0, 1), z - mu ~ half normal, z - w ~ half normal; v[i] ~ unif(-1, c[i])
  file = limits_file("data { c = [0, 1, 3] }", "model {", "  mu ~ norm(0, 1)", "  z ~ tnorm(mu, 1, mu, Inf)", "  w ~ tnorm(z, 1, -Inf, z)",
                     "  for (i in 1:3) v[i] ~ unif(-1, c[i])", "  q ~ unif(mu - v[2]^2 - 1, mu + 2)", "}",
                     "algorithm mcmc {", "  move m = nuts([q, w, z, mu, v], step = 0.4)", "}", iterations = 30000)
  v = limits_run(file, list(mu = 0, z = 1, w = 0.5, v = c(-0.5, 0, 1), q = 0.2), 30000)
  half = sqrt(2/pi)
  at = function(name) v[[grep(paste0("^", name), names(v))[1]]]
  expect_equal(mean(at("mu")), 0, tolerance = 0.05)
  expect_equal(sd(at("mu")), 1, tolerance = 0.05)
  expect_equal(mean(at("z") - at("mu")), half, tolerance = 0.05)
  expect_equal(mean(at("z") - at("w")), half, tolerance = 0.05)
  rows = v[grep("^v", names(v))]
  expect_equal(unname(vapply(rows, mean, 1)), c(-0.5, 0, 1), tolerance = 0.05)
  expect_equal(unname(vapply(rows, sd, 1)), c(1, 2, 4)/sqrt(12), tolerance = 0.05)
  # E q = mu + (2 - v^2 - 1)/2, v ~ unif(-1, 1)
  expect_equal(mean(at("q") - at("mu")), (1 - 1/3)/2, tolerance = 0.1)
  expect_true(all(at("w") < at("z") & at("z") > at("mu")))
})

test_that("the gradient includes the limits' part: hmc's energy error falls as the step squared", {
  skip_on_cran()
  # (the accept step hides a wrong gradient from every test of a posterior)
  model = c("model {", "  mu ~ norm(0, 1)", "  z ~ tnorm(mu, 1, mu, Inf)", "  w ~ tnorm(0, 1, -Inf, z)", "  for (i in 1:3) v[i] ~ unif(w - i, z^2 + 1)", "  q ~ tnorm(mu, 1, w - 4, mu + 2)", "}")
  error = vapply(c(5, 20), function(steps) {
    file = limits_file(model, "algorithm mcmc {", paste0("  move m = metropolis_hastings(hmc([q, v, w, z, mu], step = 1/", steps, ", steps = ", steps, "))"), "}", iterations = 1000)
    name = basename(tempfile("limits_"))
    on.exit(unlink(c(file, name), recursive = TRUE))
    ilike::MCMC(ilike::compile(file), results_name = name, seed = 1, initial_values = list(list(mu = 0, z = 1, w = 0, v = c(0.1, 0.2, 0.3), q = 0.5)))
    mean(abs(ilike::load_mcmc_diagnostics(name)$energy_error)) }, 1)
  # a step 4 times smaller: 16 times less
  expect_gt(error[1]/error[2], 10)
  expect_lt(error[2], 0.01)
})

test_that("elements with different supports each have their own scale", {
  skip_on_cran()
  file = limits_file("model {", "  x[1] ~ exp(1)", "  x[2] ~ norm(0, 1)", "  x[3] ~ unif(2, 5)", "}", "algorithm mcmc {", "  move m = nuts(x, step = 0.6)", "}", iterations = 20000)
  v = limits_run(file, list(x = c(1, 0.5, 3)), 20000)
  expect_equal(unname(vapply(v, mean, 1)), c(1, 0, 3.5), tolerance = 0.05)
  expect_equal(unname(vapply(v, sd, 1)), c(1, 1, 3/sqrt(12)), tolerance = 0.05)
})

test_that("SMC moves on limits that read a parameter are right at an intermediate target too", {
  skip_on_cran()
  # the prior on the triangle, and a likelihood in a + b, whose density is 2 t on (0, 1); by quadrature
  file = limits_file("data { y = 1.4 }", triangle[-4], "  y ~ norm(3*(a + b), 0.5)", "}", "algorithm smc {", "  sequence = annealing(p, [0, 0.3, 1])",
                     "  move m = metropolis_hastings(hmc([a, b], step = 0.4, steps = 5))", "}")
  name = basename(tempfile("limits_"))
  on.exit(unlink(c(file, name), recursive = TRUE))
  n = 40000
  evidence = suppressMessages(ilike::SMC(file, number_of_particles = n, results_name = name, seed = 2, smc_iterations_to_store = 50))
  o = ilike::load_smc_output(name, wide = TRUE)
  moment = function(k, p) integrate(function(t) t^k*2*t*dnorm(1.4, 3*t, 0.5)^p, 0, 1)$value
  # the generation after the moves at the intermediate target (resampled particles: hence 6 standard errors)
  t = with(o[o$Target == 2, ], a_1 + b_1)
  m = moment(1, 0.3)/moment(0, 0.3)
  v = moment(2, 0.3)/moment(0, 0.3) - m^2
  expect_lt(abs(mean(t) - m)/sqrt(v/n), 6)
  expect_lt(abs(var(t)/v - 1)/sqrt(2/n), 6)
  expect_equal(as.numeric(evidence), log(moment(0, 1)), tolerance = 0.02)
})

test_that("limits that cannot be used are refused or left alone, and a start outside them is explained", {
  run = function(model, move, start)
  {
    file = limits_file("model {", model, "}", "algorithm mcmc {", paste0("  move m = ", move), "}", iterations = 5)
    name = basename(tempfile("limits_"))
    on.exit(unlink(c(file, name), recursive = TRUE))
    ilike::MCMC(ilike::compile(file), results_name = name, seed = 1, initial_values = list(start))
  }
  both = c("  a ~ beta(1, 2)", "  b ~ unif(0, 1 - a)")
  expect_error(run(both, "nuts([a, b], step = 0.4)", list(a = 0.35, b = 0.7)), "b = 0.7.*between 0 and 0.65, its limits at this start")
  expect_error(run(both, "metropolis(norm_rw([a, b], 0.5), transform = [logit(a, 0, 1 - b), logit(b, 0, 1 - a)])", list(a = 0.2, b = 0.3)), "read it back")
  expect_error(run(both, "metropolis(norm_rw(b, 0.5), transform = [logit(b, 0, 1 - g)])", list(a = 0.2, b = 0.3)), "g, which is not a parameter")
  expect_error(run(both, "metropolis(norm_rw(b, 0.5), transform = [upper(b, 2*b)])", list(a = 0.2, b = 0.3)), "they read b itself")
  # (x[t] limited by x[t - 1]: moved on its own scale, as with transform = none)
  expect_error(run(c("  x[1] ~ unif(0, 1)", "  for (t in 2:3) x[t] ~ unif(x[t - 1], 2)"), "nuts(x, step = 0.1)", list(x = c(0.2, 0.5, 0.9))), NA)
})

test_that("write_algorithm() describes limits that move, with where they come from", {
  skip_on_cran()
  file = limits_file(triangle, "algorithm mcmc {", "  move m = metropolis(norm_rw([a, b], 0.7), transform = auto)", "}", iterations = 500)
  on.exit(unlink(file))
  text = ilike::write_algorithm(MCMC(file, initial_values = list(list(a = 0.2, b = 0.3)), seed = 3), format = "markdown")
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "\\operatorname{logit}\\left(\\frac{b - a_{b}}{b_{b} - a_{b}}\\right)", fixed = TRUE)
  expect_match(text, "The move changes $a$ too", fixed = TRUE)
})

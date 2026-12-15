# SAEM (ML2, dev/algorithms/optimisation.md): move t = saem(theta, ...) in a section of moves on the latent
# variables, run by maximise(). theta is held fixed across a population of particles (an SMC with MCMC moves,
# not reweighted) and replaced after each generation's moves by the mode of the stochastically averaged
# coefficients of its full conditional (the fits the conjugate gibbs moves use, in conjugate_fit.h).

saem_file = system.file("extdata", "lang_saem.ilike", package = "ilike")
saem_y = c(-2.104, -1.938, -0.321, -2.577, -1.87, 2.485, -1.186, 0.546, 1.389, -1.348, -2.637, -0.98, 2.892, 1.127,
           2.89, -1.344, -3.187, -0.12, -0.276, -0.78, -0.21, -1.23, -1.819, -0.5, -0.841, -0.457, -1.157, -0.561,
           0.488, -0.94, -1.849, 1.34, -1.121, -2.95, 2.539, 0.694, -1.791, -2.075, -1.608, -0.246, -0.547, -1.123,
           -1.763, -0.772, 0.119, 2.157, -1.689, -0.547, -2.068, 2.402, -1.065, -0.685, -1.606, -1.908, 1.262,
           -1.603, -2.298, 2.506, -1.853, -2.506)
saem_start = list(mu = c(-2, 3), p = 0.5)

# EM for the same posterior mode (priors p ~ beta(2, 2), mu[k] ~ N(0, 10^2)), from the same start
saem_em = function(y, mu, p, iterations = 2000)
{
  for (k in seq_len(iterations))
  {
    a = p*dnorm(y, mu[2], 1)
    r = a/(a + (1 - p)*dnorm(y, mu[1], 1))
    p = (sum(r) + 1)/(length(y) + 2)
    mu = c(sum((1 - r)*y)/(sum(1 - r) + 1/100), sum(r*y)/(sum(r) + 1/100))
  }
  list(mu = mu, p = p)
}

saem_text = function(model_lines, section_lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(model_lines, "algorithm fit {", section_lines, "}"), f)
  f
}
saem_model = c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 10)", "  s ~ unif(0, 5)",
               "  for (j in 1:5) x[j] ~ norm(mu, 1)", "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}")

test_that("saem: a short run, its path and reproducibility; refusals", {
  r = ilike::compile(saem_file)
  short = function(seed) ilike::maximise(r, algorithm = "fit", initial_values = list(saem_start), seed = seed,
                                         model_parameter_list = list())
  # (iterations as in the file: 200, a few seconds; the path has the start and one row per step)
  a = short(1)
  expect_equal(a$method, "saem")
  expect_equal(nrow(a$path), 201)
  expect_equal(names(a$path), c("step", "gain", "mu[1]", "mu[2]", "p"))
  expect_equal(unname(unlist(a$path[1, c("mu[1]", "mu[2]", "p")])), c(-2, 3, 0.5))
  expect_true(all(a$path$gain[2:41] == 1))
  expect_equal(a$path$gain[42], 1)
  expect_equal(a$path$gain[43], 2^-0.7)
  expect_equal(names(a$optimum[[1]]), c("mu", "p"))
  expect_identical(short(1)$path, a$path)

  # refusals
  expect_error(ilike::MCMC(r, algorithm = "fit"), "run it with maximise")
  expect_error(ilike::maximise(r, algorithm = "fit"), "give its starting values")
  expect_error(ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = c(-2, 3)))), "no starting value for p")
  expect_error(ilike::SMC_with_MCMC(r, algorithm = "fit"), "maximise")
  expect_error(ilike::compile(saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])",
                                                      "  move t = saem(s, iterations = 10)"))),
               "closed form only when s's full conditional")
  expect_error(ilike::compile(saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])",
                                                      "  move t = saem(mu, iterations = 10)",
                                                      "  move u = saem(mu, iterations = 10)"))),
               "at most one saem")
  expect_error(ilike::compile(saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])",
                                                      "  move t = saem(mu, iterations = 10)",
                                                      "  sequence = annealing(power, [0, 1])"))),
               "sequence = ")
  expect_error(ilike::compile(saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])", "  move a = gibbs(mu)",
                                                      "  move t = saem(mu, iterations = 10)"))),
               "changes mu, which saem")
  expect_error(ilike::compile(saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])",
                                                      "  move t = saem(mu, iterations = 10, decay = 0.4)"))),
               "decay is in")
})

test_that("saem: the posterior mode of a two-component mixture, as EM's", {
  skip_on_cran()
  r = ilike::compile(saem_file)
  em = saem_em(saem_y, saem_start$mu, saem_start$p)
  m = ilike::maximise(r, algorithm = "fit", initial_values = list(saem_start), seed = 2)
  expect_lt(max(abs(m$average[[1]]$mu - em$mu)), 0.05)
  expect_lt(abs(m$average[[1]]$p - em$p), 0.02)
  expect_lt(max(abs(m$optimum[[1]]$mu - em$mu)), 0.1)
})

test_that("saem: a hierarchical normal model's mode, in closed form", {
  skip_on_cran()
  # x[j] ~ N(mu, 1), y[j] ~ N(x[j], 1), mu ~ N(0, 10^2): y[j] ~ N(mu, 2), so the mode is sum(y)/2/(J/2 + 1/100)
  y = c(0.5, -1.2, 2.3, 0.1, 1.7)
  exact = sum(y)/2/(length(y)/2 + 1/100)
  f = saem_text(saem_model, c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = saem(mu, iterations = 300, burnin = 30)",
                              "  particles = 50"))
  m = ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_lt(abs(m$average[[1]]$mu - exact), 0.03)
})

test_that("gibbs: the shared conjugate fits give the same draws as before", {
  # (the fits moved into conjugate_fit.h, shared with saem: the same arithmetic; normal, gamma and beta
  # conditionals)
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1.2, 0.4, 2.1, 1.7, 0.9, 1.4, 0.2, 1.1] }", "model {", "  mu ~ norm(0, 10)", "  tau ~ gamma(2, 1)",
               "  p ~ beta(2, 2)", "  for (j in 1:8) x[j] ~ norm(mu, 1)", "  for (j in 1:8) y[j] ~ norm(x[j], 1)",
               "  for (j in 1:8) b[j] ~ bern(p)", "}", "algorithm g {", "  for (j in 1:8) move m = gibbs(x[j])",
               "  move a = gibbs(mu)", "  move t = gibbs(tau)", "  move q = gibbs(p)", "  termination = iterations(200)", "}"), f)
  d = tempfile()
  ilike::MCMC(ilike::compile(f), results_name = basename(d), results_path = dirname(d), seed = 3,
              initial_values = list(list(mu = 0, tau = 1, p = 0.5, x = rep(0, 8), b = rep(0, 8))), algorithm = "g")
  o = ilike::load_mcmc_output(d)
  unlink(d, recursive = TRUE)
  # the sum of every value of the same run with the previous version (0.0.59.0), before the fits were shared
  expect_equal(nrow(o), 3800)
  expect_equal(sum(o$Value), 2507.5325024205204, tolerance = 1e-14)
})

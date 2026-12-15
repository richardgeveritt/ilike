# The score step (ML1, dev/algorithms/optimisation.md): move t = pgd(theta, ...) in a section of moves on the
# latent variables, run by maximise(). theta is held fixed across a population of particles (an SMC with MCMC
# moves, not reweighted, as for saem) and moved by the particles' mean gradient of the log joint in theta (Fisher's
# identity), preconditioned by the inverse of their mean complete-data information (precondition = fisher, the
# default) or not (Kuntz, Lim & Johansen's particle gradient descent), with noise = true the interacting particle
# Langevin algorithm.

# x[j] ~ N(mu, 1), y[j] ~ N(x[j], 1), mu ~ N(0, 10^2): y[j] ~ N(mu, 2), so the mode is sum(y)/2/(J/2 + 1/100)
pgd_y = c(0.5, -1.2, 2.3, 0.1, 1.7)
pgd_exact = sum(pgd_y)/2/(length(pgd_y)/2 + 1/100)
pgd_file = function(section_lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 10)", "  for (j in 1:5) x[j] ~ norm(mu, 1)",
               "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}", "algorithm fit {", section_lines, "}"), f)
  f
}

test_that("pgd: a short run, its path and reproducibility; refusals", {
  r = ilike::compile(pgd_file(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 20)", "  particles = 10")))
  expect_equal(r$algorithms$fit$pgd$precondition, "fisher")
  a = ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_equal(a$method, "pgd")
  expect_equal(nrow(a$path), 21)
  expect_equal(names(a$path), c("step", "gain", "mu"))
  expect_equal(a$path$mu[1], -3)
  expect_true(all(a$path$gain[-1] == 1))
  expect_identical(ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)$path, a$path)
  # with the gibbs draws exact and rate 1, the Fisher-preconditioned step is Monte Carlo EM's: from mu = -3 it goes
  # to the mean of the draws of x shrunk by the prior, sum(E[x[j] | mu, y])/(5 + 1/100) with E[x[j] | mu, y] =
  # (y[j] + mu)/2: EM covers half the distance to the mode in this model, so one step is not near the mode. The
  # mean of 10 particles' draws has standard deviation about 0.1.
  em_step = (sum(pgd_y) + length(pgd_y)*(-3))/2/(length(pgd_y) + 1/100)
  expect_lt(abs(a$path$mu[2] - em_step), 0.4)

  # the example file's two sections compile
  example = ilike::compile(system.file("extdata", "lang_pgd.ilike", package = "ilike"))
  expect_equal(example$algorithms$langevin$pgd$precondition, "none")
  expect_equal(example$algorithms$em$pgd$rate, 1)
  expect_equal(example$algorithms$em$pgd$stop_score, 1)
  expect_error(ilike::MCMC(r, algorithm = "fit"), "run it with maximise")
  expect_error(ilike::compile(pgd_file(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 20, precondition = adam)"))),
               "precondition = fisher")
  expect_error(ilike::compile(pgd_file(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 20, noise = 1)"))),
               "noise = true or false")
  expect_error(ilike::compile(pgd_file(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 20, rate = 0)"))),
               "rate is a number above 0")
  expect_error(ilike::compile(pgd_file(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 20)",
                                         "  move u = saem(mu, iterations = 20)"))),
               "at most one saem")
})

test_that("pgd: the mode of a hierarchical normal model, by each form of the step", {
  skip_on_cran()
  run = function(lines, seed = 1) ilike::maximise(ilike::compile(pgd_file(lines)), algorithm = "fit",
                                                  initial_values = list(list(mu = -3)), seed = seed)
  # Fisher-preconditioned, exact draws of x
  fisher = run(c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd(mu, iterations = 400)", "  particles = 50"))
  expect_lt(abs(fisher$average[[1]]$mu - pgd_exact), 0.03)
  # Kuntz et al.'s particle gradient descent: unadjusted Langevin on x, the plain mean gradient in mu
  plain = run(c("  move m = unadjusted(langevin(x, diag(5), 0.5))", "  move t = pgd(mu, iterations = 1000, rate = 0.1, precondition = none)",
                "  particles = 50"))
  expect_lt(abs(plain$average[[1]]$mu - pgd_exact), 0.05)
  # IPLA: the same with noise in mu, sqrt(2 rate / N) per step
  ipla = run(c("  move m = unadjusted(langevin(x, diag(5), 0.5))",
               "  move t = pgd(mu, iterations = 1000, rate = 0.1, precondition = none, noise = true)", "  particles = 50"))
  expect_lt(abs(ipla$average[[1]]$mu - pgd_exact), 0.1)
})

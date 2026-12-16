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

# (ML1b) transform = [log(s)]: the steps on log(s). x[j] ~ N(0, s), y[j] ~ N(x[j], 1), so y[j] ~ N(0, s^2 + 1); the
# posterior mode of s is near its boundary
transform_y = c(0.9, -0.8, 1.1, 0.2, -1.2, 0.7, -0.3, 0.6)
transform_log_posterior = function(s) sum(dnorm(transform_y, 0, sqrt(s^2 + 1), log = TRUE)) + dgamma(s, 2, 2, log = TRUE)

test_that("pgd with a transform: the steps stay inside the support; refusals", {
  file = system.file("extdata", "lang_pgd_transform.ilike", package = "ilike")
  r = ilike::compile(file)
  expect_equal(r$algorithms$fit$pgd$transform[[1]]$kind, "log")
  lines = readLines(file)
  short = sub("iterations = 300, transform = [log(s)]", "iterations = 20, transform = [log(s)], information = 0", lines, fixed = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(short, f)
  a = ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(list(s = 2)), seed = 1)
  expect_true(all(a$path$s > 0))
  # the average is taken on log(s)
  expect_equal(a$average[[1]]$s, exp(mean(log(a$path$s[a$path$step > 10]))))
  # on s itself the first step goes below 0
  writeLines(sub(", transform = [log(s)]", "", short, fixed = TRUE), f)
  expect_error(ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(list(s = 2)), seed = 1))
  expect_error(ilike::maximise(r, algorithm = "fit", initial_values = list(list(s = -1)), seed = 1), "outside the support")
  writeLines(sub("pgd(s, iterations = 300, transform = [log(s)])", "saem(s, iterations = 30, transform = [log(s)])", lines, fixed = TRUE), f)
  expect_error(ilike::compile(f), "transform")
})

test_that("pgd with a transform: the mode of a scale near its boundary", {
  skip_on_cran()
  mode = optimize(transform_log_posterior, c(0.001, 10), maximum = TRUE, tol = 1e-10)$maximum
  h = 1e-4
  exact_se = 1/sqrt(-(transform_log_posterior(mode + h) - 2*transform_log_posterior(mode) + transform_log_posterior(mode - h))/h^2)
  a = ilike::maximise(system.file("extdata", "lang_pgd_transform.ilike", package = "ilike"), algorithm = "fit",
                      initial_values = list(list(s = 2)), seed = 1)
  expect_lt(abs(a$average[[1]]$s - mode), 0.05) # seeds 1-3: within 0.023
  expect_equal(unname(a$standard_errors), exact_se, tolerance = 0.15)
})

test_that("saem and pgd with parallel = TRUE: the same results as sequentially", {
  # (ML1c) the moves on the latent variables in parallel chunks, each with its own stream, and the update's
  # per-particle evaluations in parallel chunks, summed afterwards in the particles' order
  same = function(file, algorithm, start, edit = identity)
  {
    f = tempfile(fileext = ".ilike")
    writeLines(edit(readLines(system.file("extdata", file, package = "ilike"))), f)
    r = ilike::compile(f)
    a = ilike::maximise(r, algorithm = algorithm, initial_values = list(start), seed = 2)
    b = expect_silent(ilike::maximise(r, algorithm = algorithm, initial_values = list(start), seed = 2, parallel = TRUE))
    expect_identical(b$path, a$path)
    expect_identical(b$standard_errors, a$standard_errors)
    expect_identical(b$standard_errors_mc_error, a$standard_errors_mc_error)
  }
  shorter = function(lines) gsub("iterations = [0-9]+", "iterations = 15", lines)
  same("lang_pgd.ilike", "em", list(mu = -3), shorter)
  same("lang_pgd.ilike", "langevin", list(mu = -3), shorter)
  same("lang_pgd_transform.ilike", "fit", list(s = 2), shorter)
  same("lang_pgd_ratio.ilike", "continuation", list(theta = 0), function(l) sub("pgd(theta, iterations = 200", "pgd(theta, iterations = 30", l, fixed = TRUE))
  same("lang_saem.ilike", "fit", list(mu = c(-2, 3), p = 0.5),
       function(l) sub("iterations = 200, burnin = 40)", "iterations = 30, burnin = 10, information = averaged)", l, fixed = TRUE))
})

# (ML1d) subsample = m: each particle's score from minibatches of m terms of each likelihood plate. theta in the
# plate: x[i] ~ N(0, 1), y[i] ~ N(theta + x[i], 1), so y[i] ~ N(theta, 2) and the mode is sum(y)/2/(n/2 + 1/100)
minibatch_file = function(line, particles = 20, extra = NULL)
{
  y = round(stats::qnorm((1:100 - 0.5)/100, 1.5, sqrt(2)), 3)
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
               "  for (i in 1:100) x[i] ~ norm(0, 1)", "  for (i in 1:100) y[i] ~ norm(theta + x[i], 1)", "}", "algorithm fit {",
               "  for (i in 1:100) move m = gibbs(x[i])", paste0("  move t = ", line), extra, paste0("  particles = ", particles), "}"), f)
  list(file = f, mode = sum(y)/2/(100/2 + 1/100))
}

test_that("pgd with subsample = m: minibatch scores; m at least the terms is the exact score", {
  run = function(line, ...) ilike::maximise(ilike::compile(minibatch_file(line)$file), algorithm = "fit",
                                            initial_values = list(list(theta = -2)), seed = 1, ...)
  base = "pgd(theta, iterations = 15, precondition = none, rate = 0.01, information = 0"
  exact = run(paste0(base, ")"))
  all = run(paste0(base, ", subsample = 100)"))
  expect_identical(run(paste0(base, ", subsample = 1000)"))$path, all$path)
  expect_equal(all$path$theta, exact$path$theta, tolerance = 1e-12)
  some = run(paste0(base, ", subsample = 10)"))
  expect_false(isTRUE(all.equal(some$path$theta, exact$path$theta)))
  expect_identical(run(paste0(base, ", subsample = 10)"), parallel = TRUE)$path, some$path)
  expect_error(ilike::compile(minibatch_file(paste0(base, ", subsample = 0)"))$file), "subsample is a whole number")
})

# (ML1e) under annealing (weights = ratio with the likelihood annealed alongside) the minibatches reach the
# plates: before, the annealed factors passed subsample = m over and the score was exact
test_that("pgd with subsample = m under annealing: minibatch scores", {
  run = function(line) ilike::maximise(ilike::compile(minibatch_file(line, extra = c("  sequence = annealing(power, [0, 1])",
                                                                                      "  target = cess(0.9)"))$file),
                                       algorithm = "fit", initial_values = list(list(theta = -2)), seed = 1)
  base = "pgd(theta, iterations = 10, precondition = none, rate = 0.01, information = 0, weights = ratio"
  exact = run(paste0(base, ")"))
  all = run(paste0(base, ", subsample = 100)"))
  expect_equal(all$path$theta, exact$path$theta, tolerance = 1e-12)
  some = run(paste0(base, ", subsample = 10)"))
  expect_false(isTRUE(all.equal(some$path$theta, exact$path$theta)))
})

test_that("pgd with subsample = m: the mode", {
  skip_on_cran()
  model = minibatch_file("pgd(theta, iterations = 200, precondition = none, rate = 0.01, decay = 0.3, subsample = 10, information = 0)")
  a = ilike::maximise(ilike::compile(model$file), algorithm = "fit", initial_values = list(list(theta = -2)), seed = 1)
  expect_lt(abs(a$average[[1]]$theta - model$mode), 0.05)
})

# (C915) mirror = …: the step on the dual coordinate of a mirror map (SMCs-LVM, arXiv-2501.15896v2): a log barrier
# on bounds taken from the variable's distribution, or the entropic map for a probability vector
mirror_edit = function(file, from, to)
{
  lines = sub(from, to, readLines(file), fixed = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

test_that("pgd with mirror = …: short runs stay inside the bounds and on the simplex; refusals", {
  mixture = system.file("extdata", "lang_saem.ilike", package = "ilike")
  dirichlet = system.file("extdata", "lang_saem_dirichlet.ilike", package = "ilike")
  saem_line = "move t = saem([mu, p], iterations = 200, burnin = 40)"
  a = ilike::maximise(ilike::compile(mirror_edit(mixture, saem_line,
                                                 "move t = pgd([mu, p], iterations = 20, information = 0, mirror = [log_barrier(p)])")),
                      algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 0.5)), seed = 1)
  expect_true(all(a$path$p > 0 & a$path$p < 1))
  b = ilike::maximise(ilike::compile(mirror_edit(dirichlet, "move t = saem([mu, w], iterations = 200, burnin = 40)",
                                                 "move t = pgd([mu, w], iterations = 20, information = 0, mirror = [entropic(w)])")),
                      algorithm = "fit", initial_values = list(list(mu = c(-3, 0, 3), w = c(1, 1, 1)/3)), seed = 1)
  w = as.matrix(b$path[, c("w[1]", "w[2]", "w[3]")])
  expect_true(all(w > 0))
  expect_lt(max(abs(rowSums(w) - 1)), 1e-12)
  # (C916) transform = [simplex(w)] beside another variable (before, the transformed scale was laid out with the model's
  # shapes, and the run stopped: "The transform of [mu, w] does not match its gradient")
  c = ilike::maximise(ilike::compile(mirror_edit(dirichlet, "move t = saem([mu, w], iterations = 200, burnin = 40)",
                                                 "move t = pgd([mu, w], iterations = 20, information = 0, transform = [simplex(w)], precondition = none, rate = 0.002)")),
                      algorithm = "fit", initial_values = list(list(mu = c(-3, 0, 3), w = c(1, 1, 1)/3)), seed = 1)
  w = as.matrix(c$path[, c("w[1]", "w[2]", "w[3]")])
  expect_true(all(w > 0))
  expect_lt(max(abs(rowSums(w) - 1)), 1e-12)
  expect_lt(abs(sum(c$average[[1]]$w) - 1), 1e-12)
  # refusals
  refuse = function(line, message, file = mixture) expect_error(ilike::compile(mirror_edit(file, saem_line, line)), message, fixed = TRUE)
  refuse("move t = pgd([mu, p], iterations = 5, mirror = log_barrier)", "needs bounds for mu")
  refuse("move t = pgd([mu, p], iterations = 5, mirror = [entropic(p)])", "is for a probability vector")
  refuse("move t = pgd([mu, p], iterations = 5, mirror = [log_barrier(p)], transform = [logit(p)])", "cannot be given together")
  refuse("move t = pgd([mu, p], iterations = 5, mirror = [log_barrier(p)], noise = true, precondition = none)", "noise = true")
  refuse("move t = pgd([mu, p], iterations = 5, mirror = barrier)", "mirror = log_barrier or entropic")
  refuse("move t = pgd([mu, p], iterations = 5, mirror = [log_barrier(q)])", "q is not one of the variables")
  expect_error(ilike::compile(mirror_edit(dirichlet, "move t = saem([mu, w], iterations = 200, burnin = 40)",
                                          "move t = pgd([mu, w], iterations = 5, mirror = [log_barrier(w)])")), "use mirror = [entropic(w)]",
               fixed = TRUE)
  r = ilike::compile(mirror_edit(mixture, saem_line, "move t = pgd([mu, p], iterations = 5, mirror = [log_barrier(p)])"))
  expect_error(ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 1.5)), seed = 1), "not inside its bounds")
})

test_that("pgd with mirror = …: the mixture's mode, and the Dirichlet weights with constrained standard errors", {
  skip_on_cran()
  # the 60-point mixture: EM's posterior mode (seeds 1-10 with Fisher preconditioning: mean error below 0.001, sd 0.002)
  em = c(-1.2437, 1.8946, 0.2083) # (EM's mode from mu = (-2, 3), p = 0.5, as test-saem.R's saem_em)
  a = ilike::maximise(ilike::compile(mirror_edit(system.file("extdata", "lang_saem.ilike", package = "ilike"),
                                                 "move t = saem([mu, p], iterations = 200, burnin = 40)",
                                                 "move t = pgd([mu, p], iterations = 300, mirror = [log_barrier(p)])")),
                      algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 0.5)), seed = 1)
  expect_lt(max(abs(c(a$average[[1]]$mu, a$average[[1]]$p) - em)), 0.01)
  # the three-component mixture: saem's answer (500 particles: w = 0.2235, 0.4588, 0.3177, standard errors 0.056, 0.067,
  # 0.061; seeds 1-10 of the entropic step within 0.002 and the same standard errors to 0.002)
  dirichlet = system.file("extdata", "lang_saem_dirichlet.ilike", package = "ilike")
  b = ilike::maximise(ilike::compile(mirror_edit(dirichlet, "move t = saem([mu, w], iterations = 200, burnin = 40)",
                                                 "move t = pgd([mu, w], iterations = 300, mirror = [entropic(w)])")),
                      algorithm = "fit", initial_values = list(list(mu = c(-3, 0, 3), w = c(1, 1, 1)/3)), seed = 1)
  expect_lt(max(abs(b$average[[1]]$w - c(0.2235, 0.4588, 0.3177))), 0.005)
  expect_equal(unname(b$standard_errors[c("w[1]", "w[2]", "w[3]")]), c(0.056, 0.067, 0.061), tolerance = 0.1)
  # (C916) the same with transform = [simplex(w)] (plain steps; seeds 1-10 within 0.004 of saem's weights in 300 steps, and
  # the standard errors along the simplex, as the entropic map's)
  d = ilike::maximise(ilike::compile(mirror_edit(dirichlet, "move t = saem([mu, w], iterations = 200, burnin = 40)",
                                                 "move t = pgd([mu, w], iterations = 300, transform = [simplex(w)], precondition = none, rate = 0.002)")),
                      algorithm = "fit", initial_values = list(list(mu = c(-3, 0, 3), w = c(1, 1, 1)/3)), seed = 1)
  expect_lt(max(abs(d$average[[1]]$w - c(0.2235, 0.4588, 0.3177))), 0.01)
  expect_equal(unname(d$standard_errors[c("w[1]", "w[2]", "w[3]")]), c(0.056, 0.067, 0.061), tolerance = 0.1)
})

# Standard errors and stopping for saem(…) and pgd(…) (ML3, dev/algorithms/optimisation.md): after the steps, theta
# is held at the average for information = L generations, and Louis' identity estimates the observed information
# from each, I = -sum W H - [sum W psi psi^T - psibar psibar^T] (psi, H: a particle's gradient and Hessian of the log
# joint in theta); maximise() reports hessian = -I and standard_errors = sqrt(diag(I^-1)). stop = converged(score =
# z, window = m) ends the steps when the particles' mean score, averaged over the last m steps, is within z standard
# errors of 0.

# x[j] ~ N(mu, 1), y[j] ~ N(x[j], 1), mu ~ N(0, 10^2): y[j] ~ N(mu, 2), so the observed information of the posterior
# in mu is J/2 + 1/100, exactly, at every mu
info_y = c(0.5, -1.2, 2.3, 0.1, 1.7)
info_exact = length(info_y)/2 + 1/100
info_mode = sum(info_y)/2/info_exact
info_file = function(section_lines, particles = 10)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 10)", "  for (j in 1:5) x[j] ~ norm(mu, 1)",
               "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}", "algorithm fit {", "  for (j in 1:5) move m = gibbs(x[j])",
               section_lines, paste0("  particles = ", particles), "}"), f)
  f
}
info_run = function(line, seed = 1) ilike::maximise(ilike::compile(info_file(line)), algorithm = "fit",
                                                     initial_values = list(list(mu = -3)), seed = seed)

test_that("held information: its output, the path unchanged by it, the score stop; refusals", {
  none = info_run("  move t = pgd(mu, iterations = 20, information = 0)")
  expect_null(none$hessian)
  expect_null(none$standard_errors)
  expect_equal(none$information_generations, 0L)
  some = info_run("  move t = pgd(mu, iterations = 20, information = 3)")
  # the generations held at the average come after the steps: the path is the same
  expect_identical(some$path, none$path)
  expect_identical(some$average, none$average)
  expect_equal(some$information_generations, 3L)
  expect_equal(dim(some$hessian), c(1L, 1L))
  expect_equal(rownames(some$hessian), "mu")
  expect_equal(names(some$standard_errors), "mu")
  expect_equal(unname(some$standard_errors), 1/sqrt(-some$hessian[1, 1]))
  # (ML3b) information = averaged: Louis' terms averaged through the steps, no generations held after them, so the
  # path is that of information = 0 (the terms use no random numbers); the estimate is from the steps in the average
  averaged = info_run("  move t = pgd(mu, iterations = 20, information = averaged)")
  expect_identical(averaged$path, none$path)
  expect_true(averaged$information_averaged)
  expect_false(some$information_averaged)
  expect_equal(averaged$information_generations, 9L) # the rows after 10 with a population moved there: 11 to 19
  expect_equal(dim(averaged$hessian), c(1L, 1L))
  expect_error(ilike::compile(info_file("  move t = saem(mu, iterations = 20, information = all)")), "or averaged")
  # (ML3c) the Monte Carlo errors: labelled, positive, and for one parameter the standard error's is I's through
  # se = I^(-1/2), d se = -d I / (2 I^(3/2)); none without an estimate
  for (run in list(some, averaged))
  {
    expect_equal(dimnames(run$information_mc_error), list("mu", "mu"))
    expect_gt(run$information_mc_error[1, 1], 0)
    information = -run$hessian[1, 1]
    expect_equal(unname(run$standard_errors_mc_error), run$information_mc_error[1, 1]/(2*information^1.5))
  }
  expect_null(none$information_mc_error)
  expect_null(none$standard_errors_mc_error)
  # the C++ average is the rule maximise() used: the steps after burnin + (steps - burnin)/2
  expect_equal(some$average[[1]]$mu, mean(some$path$mu[some$path$step > 10]))
  # saem: the same output
  saem = info_run("  move t = saem(mu, iterations = 20, information = 3)")
  expect_equal(dim(saem$hessian), c(1L, 1L))
  # a stop that passes as soon as the window is full (z large, window 2): the test at the start and after one step,
  # so one step
  stopped = info_run("  move t = pgd(mu, iterations = 20, information = 0, stop = converged(score = 1000, window = 2))")
  expect_true(stopped$stopped_by_score)
  expect_equal(stopped$iterations, 1)
  expect_equal(nrow(stopped$path), 2)
  expect_false(none$stopped_by_score)

  expect_error(ilike::compile(info_file("  move t = pgd(mu, iterations = 20, information = -1)")), "information is a whole number")
  expect_error(ilike::compile(info_file("  move t = pgd(mu, iterations = 20, stop = iterations(5))")), "stop = converged")
  expect_error(ilike::compile(info_file("  move t = saem(mu, iterations = 20, stop = converged(window = 5))")), "score = z")
  expect_error(ilike::compile(info_file("  move t = saem(mu, iterations = 20, stop = converged(score = 1, window = 0))")),
               "window = m")
})

test_that("held information: Louis' estimate against the exact information; the score stop", {
  skip_on_cran()
  # hierarchical normal: exact information 2.51 at every mu
  r = ilike::compile(info_file("  move t = pgd(mu, iterations = 200, information = 50)", particles = 100))
  fit = ilike::maximise(r, algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_lt(abs(-fit$hessian[1, 1] - info_exact), 0.15) # seeds 1-5: within 0.035
  expect_lt(abs(fit$standard_errors[["mu"]] - 1/sqrt(info_exact)), 0.02)

  # the mixture (lang_saem.ilike) by SAEM: discrete latent variables, three parameters. Against the Hessian of the
  # exact log posterior (the allocations summed out) at EM's mode
  y = c(-2.104, -1.938, -0.321, -2.577, -1.87, 2.485, -1.186, 0.546, 1.389, -1.348, -2.637, -0.98, 2.892, 1.127,
        2.89, -1.344, -3.187, -0.12, -0.276, -0.78, -0.21, -1.23, -1.819, -0.5, -0.841, -0.457, -1.157, -0.561,
        0.488, -0.94, -1.849, 1.34, -1.121, -2.95, 2.539, 0.694, -1.791, -2.075, -1.608, -0.246, -0.547, -1.123,
        -1.763, -0.772, 0.119, 2.157, -1.689, -0.547, -2.068, 2.402, -1.065, -0.685, -1.606, -1.908, 1.262,
        -1.603, -2.298, 2.506, -1.853, -2.506)
  log_posterior = function(t) sum(log((1 - t[3])*dnorm(y, t[1], 1) + t[3]*dnorm(y, t[2], 1))) +
    dbeta(t[3], 2, 2, log = TRUE) + sum(dnorm(t[1:2], 0, 10, log = TRUE))
  mode = stats::optim(c(-1.2, 1.9, 0.2), function(t) -log_posterior(t), method = "L-BFGS-B",
                      lower = c(-Inf, -Inf, 0.01), upper = c(Inf, Inf, 0.99))$par
  exact_se = sqrt(diag(solve(-stats::optimHess(mode, log_posterior))))
  m = ilike::compile(system.file("extdata", "lang_saem.ilike", package = "ilike"))
  mixture = ilike::maximise(m, algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 0.5)), seed = 1)
  expect_equal(unname(mixture$standard_errors), exact_se, tolerance = 0.15) # seeds 1-5: within 8%
  # (ML3b) the same with Louis' terms averaged through the steps (SAEM's gains): seeds 1-5 within 3.5%
  f = tempfile(fileext = ".ilike")
  writeLines(sub("burnin = 40)", "burnin = 40, information = averaged)",
                 readLines(system.file("extdata", "lang_saem.ilike", package = "ilike")), fixed = TRUE), f)
  averaged = ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 0.5)), seed = 1)
  expect_true(averaged$information_averaged)
  expect_equal(unname(averaged$standard_errors), exact_se, tolerance = 0.07)
  # (ML3c) the reported Monte Carlo error against the spread over seeds (over 20 seeds the two agreed within 10-30%
  # for every standard error, held and averaged; 8 seeds here, so a factor of 2)
  runs = lapply(1:8, function(s) ilike::maximise(m, algorithm = "fit", initial_values = list(list(mu = c(-2, 3), p = 0.5)), seed = s))
  spread = apply(sapply(runs, function(a) a$standard_errors), 1, stats::sd)
  reported = rowMeans(sapply(runs, function(a) a$standard_errors_mc_error))
  expect_true(all(reported > spread/2 & reported < 2*spread))

  # the score stop: from -3, the Fisher step with a cap of 2000 steps stops long before it, near the mode
  stop = info_run("  move t = pgd(mu, iterations = 2000, stop = converged(score = 1, window = 20))")
  expect_true(stop$stopped_by_score)
  expect_lt(stop$iterations, 2000)
  expect_lt(abs(stop$average[[1]]$mu - info_mode), 0.15) # seeds 1-5: 22-23 steps, within 0.054
})

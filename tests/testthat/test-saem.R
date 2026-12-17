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
  # (C905) the trial values evaluated in place (only the terms reading each element, then undone): the same path
  # as when every trial evaluated the factors whole (the sum of the path with 0.0.127.0)
  # (1e-10, not 1e-14: a build compiled with other flags, e.g. the AddressSanitizer one, rounds differently, C1022)
  expect_equal(sum(as.matrix(a$path[, c("mu[1]", "mu[2]", "p")])), 172.45730696583306, tolerance = 1e-10)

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

# (C896) objective = likelihood: the held variables' own prior left out, for the maximum likelihood estimate. With
# a tight prior, mu ~ N(0, 0.5^2), y[j] ~ N(mu, 2) has its maximum likelihood at mean(y) = 0.68, standard error
# sqrt(2/5) = 0.632, against the posterior mode 0.262 (standard error 0.392)
likelihood_model = c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  mu ~ norm(0, 0.5)", "  s ~ unif(0.1, 5)",
                     "  for (j in 1:5) x[j] ~ norm(mu, 1)", "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}")

test_that("saem and pgd with objective = likelihood: refusals; objective = posterior is the default", {
  gibbs = "  for (j in 1:5) move m = gibbs(x[j])"
  short = function(line) ilike::maximise(ilike::compile(saem_text(likelihood_model, c(gibbs, line, "  particles = 10"))),
                                         algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  expect_identical(short("  move t = saem(mu, iterations = 20, information = 0, objective = posterior)")$path,
                   short("  move t = saem(mu, iterations = 20, information = 0)")$path)
  expect_identical(short("  move t = pgd(mu, iterations = 20, information = 0, objective = posterior)")$path,
                   short("  move t = pgd(mu, iterations = 20, information = 0)")$path)
  expect_false(isTRUE(all.equal(short("  move t = saem(mu, iterations = 20, information = 0, objective = likelihood)")$path,
                                short("  move t = saem(mu, iterations = 20, information = 0)")$path)))
  expect_error(ilike::compile(saem_text(likelihood_model, c(gibbs, "  move t = saem(mu, iterations = 10, objective = prior)"))),
               "objective = posterior")
  tied = c(likelihood_model[1:2], "  mu ~ norm(0, s)", likelihood_model[4:7])
  expect_error(ilike::compile(saem_text(tied, c(gibbs, "  move t = pgd(mu, iterations = 10, objective = likelihood)"))),
               "the distribution of mu reads s")
})

test_that("saem and pgd with objective = likelihood: the maximum likelihood estimate and its standard error", {
  skip_on_cran()
  y = c(0.5, -1.2, 2.3, 0.1, 1.7)
  gibbs = "  for (j in 1:5) move m = gibbs(x[j])"
  run = function(line) ilike::maximise(ilike::compile(saem_text(likelihood_model, c(gibbs, line, "  particles = 50"))),
                                       algorithm = "fit", initial_values = list(list(mu = -3)), seed = 1)
  for (line in c("  move t = saem(mu, iterations = 300, burnin = 30, objective = likelihood)",
                 "  move t = pgd(mu, iterations = 400, objective = likelihood)"))
  {
    m = run(line)
    expect_lt(abs(m$average[[1]]$mu - mean(y)), 0.03)
    expect_equal(unname(m$standard_errors[["mu"]]), sqrt(2/5), tolerance = 0.1)
  }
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

# (ML2b, dev/algorithms/optimisation.md) the block fits: a Dirichlet-distributed probability vector, fitted as
# one block, and a normal-inverse-gamma pair saem([[mu, v]]), fitted together (the fits gibbs(p) and
# gibbs([mu, v]) use, now shared in conjugate_fit.h)
saem_dirichlet_file = system.file("extdata", "lang_saem_dirichlet.ilike", package = "ilike")
saem_nig_file = system.file("extdata", "lang_saem_nig.ilike", package = "ilike")
saem_dirichlet_start = list(mu = c(-2, 0, 2), w = c(1, 1, 1)/3)
# a copy of an example file with some of its text replaced (fixed strings)
saem_variant = function(file, ...)
{
  text = readLines(file)
  changes = list(...)
  for (k in seq_along(changes))
    text = gsub(names(changes)[k], changes[[k]], text, fixed = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(text, f)
  f
}

test_that("gibbs: the shared Dirichlet and normal-inverse-gamma fits give the same draws as before", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { c = [1, 2, 2, 3, 2, 1]; y = [1.3, 0.2, 2.1, 1.7, 0.9, 1.4] }", "model {", "  p ~ dirichlet([1, 2, 1.5])",
               "  for (i in 1:6) c[i] ~ categorical(p)", "  v ~ invgamma(3, 2)", "  mu ~ norm(1, 2 * sqrt(v))",
               "  for (i in 1:6) y[i] ~ norm(mu, sqrt(v))", "}", "algorithm mcmc {", "  move a = gibbs(p)", "  move b = gibbs([mu, v])",
               "  termination = iterations(200)", "}"), f)
  d = tempfile()
  ilike::MCMC(ilike::compile(f), results_name = basename(d), results_path = dirname(d), seed = 3,
              initial_values = list(list(p = c(1, 1, 1)/3, mu = 0, v = 1)))
  o = ilike::load_mcmc_output(d)
  unlink(d, recursive = TRUE)
  # the sum of every value of the same run with the previous version (0.0.121.3), before the fits were shared
  expect_equal(nrow(o), 1000)
  expect_equal(sum(o$Value), 576.31145828902231, tolerance = 1e-14)
})

test_that("saem: Dirichlet and normal-inverse-gamma blocks: short runs, reproducibility; refusals", {
  r = ilike::compile(saem_variant(saem_dirichlet_file, "iterations = 200, burnin = 40" = "iterations = 5, information = 0"))
  short = function(seed) ilike::maximise(r, algorithm = "fit", initial_values = list(saem_dirichlet_start), seed = seed)
  a = short(1)
  expect_identical(a$path, short(1)$path)
  w = as.matrix(a$path[, c("w[1]", "w[2]", "w[3]")])
  expect_equal(rowSums(w), rep(1, nrow(w)), tolerance = 1e-12)
  expect_true(all(w > 0))
  n = ilike::maximise(ilike::compile(saem_variant(saem_nig_file, "iterations = 300, burnin = 50" = "iterations = 5, information = 0")),
                      algorithm = "fit", initial_values = list(list(mu = 0, v = 1)), seed = 1)
  expect_equal(colnames(n$path)[3:4], c("mu", "v"))
  expect_true(all(n$path$v > 0))
  model = c("data { y = [0.5, -1.2, 2.3, 0.1, 1.7] }", "model {", "  v ~ invgamma(2, 1)", "  mu ~ norm(0, 10)",
            "  for (j in 1:5) x[j] ~ norm(mu, sqrt(v))", "  for (j in 1:5) y[j] ~ norm(x[j], 1)", "}")
  expect_error(ilike::compile(saem_text(model, c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = saem([[mu, v]], iterations = 10)"))),
               "the full conditional is not normal-inverse-gamma")
  expect_error(ilike::compile(saem_text(model, c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = saem([[mu, x]], iterations = 10)"))),
               "one of the two needs an invgamma distribution")
  expect_error(ilike::compile(saem_text(model, c("  for (j in 1:5) move m = gibbs(x[j])", "  move t = pgd([[mu, v]], iterations = 10)"))),
               "a list of variables' names is needed")
  poisson = c("data { y = [1, 2, 0] }", "model {", "  p ~ dirichlet([1, 1])", "  for (i in 1:3) y[i] ~ pois(p[1])", "}")
  expect_error(ilike::compile(saem_text(poisson, "  move t = saem(p, iterations = 10)")), "the full conditional of p is not Dirichlet")
})

test_that("saem: a three-component mixture's posterior mode (Dirichlet weights) and its standard errors", {
  skip_on_cran()
  y = c(4.39, -0.223, -2.375, 1.863, -0.611, 3.156, -4.538, -2.973, 4.38, -3.256, 3.343, -3.828, -1.577, -4.004,
        3.939, -0.592, -3.348, -1.676, 4.043, -4.363, 3.52, -0.221, 3.72, 0.353, -0.938, -0.186, -3.934, -3.046,
        3.56, -3.591, 0.012, 4.988, 1.546, 2.627, 0.888, -0.766, 4.224, 0.679, -1.822, -0.984, 0.007, 3.659,
        -0.443, 1.313, -0.87, 2.681, -4.517, 0.073, 4.29, -1.104, -0.348, -0.656, -0.016, 0.485, -4.15, -0.188,
        4, 4.392, -0.683, 3.27)
  # EM for the posterior mode (w ~ Dirichlet(2, 2, 2), mu[k] ~ N(0, 10^2))
  mu = saem_dirichlet_start$mu; w = saem_dirichlet_start$w
  for (k in 1:3000)
  {
    a = sapply(1:3, function(j) w[j]*dnorm(y, mu[j], 1))
    r = a/rowSums(a)
    w = (colSums(r) + 1)/(length(y) + 3)
    mu = colSums(r*y)/(colSums(r) + 1/100)
  }
  # the observed information of the marginal log posterior in (mu, w[1], w[2]), w[3] = 1 - w[1] - w[2]
  log_post = function(q)
  {
    m = q[1:3]; p = c(q[4:5], 1 - sum(q[4:5]))
    sum(log(sapply(1:3, function(j) p[j]*dnorm(y, m[j], 1)) %*% rep(1, 3))) + sum(log(p)) + sum(dnorm(m, 0, 10, log = TRUE))
  }
  q = c(mu, w[1:2]); h = 1e-4; H = matrix(0, 5, 5)
  for (i in 1:5) for (j in 1:5)
  {
    e = diag(5)[, i]*h; f = diag(5)[, j]*h
    H[i, j] = (log_post(q + e + f) - log_post(q + e - f) - log_post(q - e + f) + log_post(q - e - f))/(4*h*h)
  }
  covariance = solve(-H)
  se_w3 = sqrt(sum(covariance[4:5, 4:5]))
  exact_se = c(sqrt(diag(covariance)), se_w3)
  f = saem_variant(saem_dirichlet_file, "burnin = 40)" = "burnin = 40, information = 50)", "particles = 20" = "particles = 100")
  m = ilike::maximise(ilike::compile(f), algorithm = "fit", initial_values = list(saem_dirichlet_start), seed = 2)
  expect_lt(max(abs(m$average[[1]]$mu - mu)), 0.05)
  expect_lt(max(abs(m$average[[1]]$w - w)), 0.01)
  expect_equal(as.numeric(m$standard_errors), exact_se, tolerance = 0.1)
})

test_that("saem: a mean and variance fitted together (normal-inverse-gamma), against the exact posterior mode", {
  skip_on_cran()
  y = c(0.11, 6.804, -0.198, -0.664, -1.832, 1.043, 1.729, 0.432, 2.614, 1.737, 0.758, -1.397, 1.228, 0.425, 1.428,
        1.231, 3.082, 2.78, 3.61, 0.999, 2.345, 5.364, 4.21, 3.496, -0.827, 2.272, 2.194, 0.913, 2.002, 2.941)
  # the marginal model y[j] ~ N(mu, v + 1), v ~ invgamma(2, 1), mu ~ N(0, 100 v)
  log_post = function(q) sum(dnorm(y, q[1], sqrt(q[2] + 1), log = TRUE)) + dnorm(q[1], 0, 10*sqrt(q[2]), log = TRUE) -
    3*log(q[2]) - 1/q[2]
  exact = optim(c(1, 2), function(q) if (q[2] <= 0) Inf else -log_post(q), method = "BFGS", control = list(reltol = 1e-14))$par
  m = ilike::maximise(ilike::compile(saem_variant(saem_nig_file, "particles = 20" = "particles = 100")), algorithm = "fit",
                      initial_values = list(list(mu = 0, v = 1)), seed = 1)
  expect_lt(abs(m$average[[1]]$mu - exact[1]), 0.03)
  expect_lt(abs(m$average[[1]]$v - exact[2]), 0.1)
})

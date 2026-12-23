# write_algorithm() for MFDS() on hierarchical models. With a mean of the data
# that is linear in the groups' parameters, the ensemble of stage 1 settles at a
# posterior that is known exactly, so the density that the points are drawn from,
# their weights and the target of stage 2 can all be worked out from the text.

log_sum = function(l) max(l) + log(sum(exp(l - max(l))))
log_t = function(u, m, C, nu) # rows of u
{
  d = length(m)
  z = colSums(solve(t(chol(C)), t(u) - m)^2)
  if (is.infinite(nu)) return(-0.5 * z - 0.5 * d * log(2 * pi) - 0.5 * log(det(C)))
  lgamma((nu + d) / 2) - lgamma(nu / 2) - 0.5 * d * log(nu * pi) - 0.5 * log(det(C)) - (nu + d) / 2 * log(1 + z / nu)
}

# the text (all described), and a run: the points, the target at rows of phi, and the chains
hierarchical_run = function(lines, names, phi, expected, ..., body = NULL)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages({
    text = ilike::write_algorithm(MFDS(file, ...), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in expected) expect_match(text, part, fixed = TRUE)
    expect_length(list.files(), 0)
    suppressWarnings(ilike::MFDS(file, results_name = "r", seed = 2, ...))
  })
  stored = readRDS(file.path("r", "groups.rds"))
  value = as.vector(ilike:::do_mfds_groups_log_target(names, phi))
  prepared = suppressMessages(ilike:::prepare_recipe(ilike::compile(file), NULL, list(), transform_allowed = TRUE))
  if (!is.null(body)) body(stored, prepared)
  list(stored = stored, value = value, text = text)
}
# the target of the text: log_prior(phi), and for each group the points' log weights without the data's density or with it (a function of phi)
expect_target = function(run, phi, log_prior, log_terms, tolerance = 1e-5)
{
  target = apply(phi, 1, function(f) log_prior(f) + sum(vapply(log_terms(f), function(l) log_sum(l) - log(length(l)), 1)))
  expect_equal(run$value - run$value[1], target - target[1], tolerance = tolerance)
}

y5 = c(2.1, 0.3, 1.9, 3.8, -0.4)
moves = c("  move a = metropolis(norm_rw(mu, 1))", "  move b = metropolis(norm_rw(tau, 0.8), transform = auto)", "  termination = iterations(300)")
phi = cbind(c(0, 1, -0.5, 2), c(1, 0.4, 2.5, 0.9))

test_that("hierarchical MFDS(): the points' density, their weights and the target of stage 2 in the text are the engine's", {
  skip_on_cran()
  model = function(theta, mean) c(paste0("data { y = [", paste(y5, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)", paste0("  for (k in 1:5) theta[k] ~ ", theta),
                                  paste0("  for (k in 1:5) y[k] ~ norm(", mean, ", 0.7)"), "}", "algorithm h {", moves, "}")
  log_prior = function(f) dnorm(f[1], 0, 2, log = TRUE) + dlnorm(f[2], 0, 1, log = TRUE)
  # the working prior given: N(1, 3^2). The ensemble settles at N(m, C), the posterior for y = 2 theta + noise
  C = 1 / (1 / 9 + 4 / 0.49)
  m = C * (1 / 9 + 2 * y5 / 0.49)
  q = function(u, k, nu, rho) log(exp(log(1 - rho) + log_t(cbind(u), m[k], matrix(C), nu)) + rho * dnorm(u, 1, 3))
  for (nu in c(5, Inf))
  {
    rho = if (nu == 5) 0.1 else 0.3
    run = hierarchical_run(model("norm(mu, tau)", "2 * theta[k]"), c("mu", "tau"), phi,
                           c("mean $1$, standard deviation $3$", if (nu == 5) "$\\nu = 5$" else "(df = Inf)", "\\rho = ", "Points for each group: $N = 200$", "Chains for the hyperparameters: $2$", "\\prod_{k = 1}^{K} \\frac{1}{N}"),
                           number_of_ensemble_members = 12, draws = 200, working_prior = list(theta = c(1, 3)), tolerance = 1e-9, df = nu, prior_weight = rho, number_of_chains = 2)
    points = run$stored$points$theta
    expect_equal(dim(points), c(200, 5))
    expect_target(run, phi, log_prior, function(f) lapply(1:5, function(k) dnorm(y5[k], 2 * points[, k], 0.7, log = TRUE) - q(points[, k], k, nu, rho) + dnorm(points[, k], f[1], f[2], log = TRUE)))
  }
  # a positive parameter: the ensemble and the points are on its log scale, and the weights have the Jacobian
  run = hierarchical_run(model("lnorm(mu, tau)", "2 * log(theta[k])"), c("mu", "tau"), phi, c("&= \\log \\theta", "\\left|\\frac{d \\theta_{k i}}{d u_{k i}}\\right|"),
                         number_of_ensemble_members = 12, draws = 200, working_prior = list(theta = c(1, 3)), tolerance = 1e-9)
  points = run$stored$points$theta
  expect_target(run, phi, log_prior, function(f) lapply(1:5, function(k)
    dnorm(y5[k], 2 * log(points[, k]), 0.7, log = TRUE) - q(log(points[, k]), k, 5, 0.1) + log(points[, k]) + dlnorm(points[, k], f[1], f[2], log = TRUE)))
})

test_that("hierarchical MFDS(): groups of several parameters, the draws of theta, and how the chains start, in the text are the engine's", {
  skip_on_cran()
  y = rbind(c(1.1, 0.4, 2.0), c(0.2, -0.5, 0.6), c(1.9, 1.2, 2.2))
  lines = c(paste0("data { y = [", paste(apply(y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)",
            "  for (k in 1:3) for (j in 1:2) theta[k, j] ~ norm(mu, tau)", "  for (k in 1:3) y[k, 1] ~ norm(theta[k, 1], 0.7)", "  for (k in 1:3) y[k, 2] ~ norm(theta[k, 2], 0.7)", "  for (k in 1:3) y[k, 3] ~ norm(theta[k, 1] + theta[k, 2], 0.7)", "}",
            "algorithm h {", moves, "}")
  H = rbind(c(1, 0), c(0, 1), c(1, 1))
  C = solve(diag(2) / 4 + t(H) %*% H / 0.49)
  terms = NULL
  run = hierarchical_run(lines, c("mu", "tau"), phi, "two elements are in one group", number_of_ensemble_members = 12, draws = 150, working_prior = list(theta = c(0.5, 2)), tolerance = 1e-9, body = function(stored, prepared)
  {
    points = stored$points$theta # (columns: theta[1, 1], theta[2, 1], theta[3, 1], theta[1, 2], ...)
    terms <<- function(f) lapply(1:3, function(k)
    {
      u = points[, c(k, k + 3)]
      m = as.vector(C %*% (rep(0.5, 2) / 4 + t(H) %*% y[k, ] / 0.49))
      l = colSums(dnorm(y[k, ], H %*% t(u), 0.7, log = TRUE)) + dnorm(u[, 1], f[1], f[2], log = TRUE) + dnorm(u[, 2], f[1], f[2], log = TRUE)
      l - log(0.9 * exp(log_t(u, m, C, 5)) + 0.1 * exp(log_t(u, c(0.5, 0.5), 4 * diag(2), Inf)))
    })
    # theta given phi: a whole point of each group, with the probabilities of the text
    drawn = ilike:::do_mfds_groups_theta(c("mu", "tau"), matrix(c(1, 0.8), 4000, 2, byrow = TRUE), 5)
    for (k in 1:3)
    {
      l = terms(c(1, 0.8))[[k]]
      p = exp(l - log_sum(l))
      chosen = match(paste(drawn$theta[, k], drawn$theta[, k + 3]), paste(points[, k], points[, k + 3]))
      expect_false(anyNA(chosen))
      f = tabulate(chosen, 150) / 4000
      expect_true(all(abs(f - p) < 5 * sqrt(p * (1 - p) / 4000) + 1e-3))
      expect_equal(drawn$ess[k], 1 / sum(p^2), tolerance = 1e-5)
    }
    # the start: draws of the prior, weighted by the target over the prior
    start = do.call(rbind, lapply(1:400, function(s) unlist(ilike:::do_mfds_groups_start(prepared$recipe, prepared$constants, 1, s))))
    set.seed(1)
    prior = cbind(rnorm(20000, 0, 2), rlnorm(20000, 0, 1))
    lw = as.vector(ilike:::do_mfds_groups_log_target(c("mu", "tau"), prior)) - dnorm(prior[, 1], 0, 2, log = TRUE) - dlnorm(prior[, 2], 0, 1, log = TRUE)
    W = exp(lw - log_sum(lw))
    expect_lt(abs(mean(start[, 1]) - sum(W * prior[, 1])), 5 * sd(start[, 1]) / 20)
    expect_lt(abs(mean(log(start[, 2])) - sum(W * log(prior[, 2]))), 5 * sd(log(start[, 2])) / 20)
  })
  expect_target(run, phi, function(f) dnorm(f[1], 0, 2, log = TRUE) + dlnorm(f[2], 0, 1, log = TRUE), terms)
})

test_that("hierarchical MFDS(): a noise that depends on the hyperparameters", {
  skip_on_cran()
  # (an improper prior for s, so the levels of the noise are 0.1 and 10 times that at the starting values)
  lines = c(paste0("data { y = [", paste(y5, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)", "  s ~ flat(0, Inf)", "  for (k in 1:5) theta[k] ~ norm(mu, tau)",
            "  for (k in 1:5) y[k] ~ norm(theta[k], s)", "}", "algorithm h {", moves, "  move c = metropolis(norm_rw(s, 0.3), transform = auto)", "}")
  phi = cbind(phi, c(1, 0.5, 2, 0.8))
  start = list(list(mu = 0, tau = 1, s = 0.8, theta = rep(0, 5)), list(mu = 1, tau = 1, s = 1, theta = rep(0, 5)))
  run = hierarchical_run(lines, c("mu", "tau", "s"), phi, c("R_{k}\\left(\\phi\\right)", "$c_{0} = 1$, and $c_{1}$ and $c_{2}$ are $0.1$ and $10$", "the first starting value given", "w_{k i}\\left(\\phi\\right)"),
                         number_of_ensemble_members = 12, draws = 200, working_prior = list(theta = c(1, 3)), tolerance = 1e-9, initial_values = start)
  points = run$stored$points$theta
  C = function(c) 1 / (1 / 9 + 1 / (0.64 * c))
  q = function(u, k) log(0.1 * dnorm(u, 1, 3) + 0.9 / 3 * rowSums(sapply(c(1, 0.1, 10), function(c) exp(log_t(cbind(u), C(c) * (1 / 9 + y5[k] / (0.64 * c)), matrix(C(c)), 5)))))
  expect_target(run, phi, function(f) dnorm(f[1], 0, 2, log = TRUE) + dlnorm(f[2], 0, 1, log = TRUE),
                function(f) lapply(1:5, function(k) dnorm(y5[k], points[, k], f[3], log = TRUE) - q(points[, k], k) + dnorm(points[, k], f[1], f[2], log = TRUE)))
})

test_that("hierarchical MFDS(): what stops the run stops the text, and the text of the shipped file", {
  skip_on_cran()
  file = system.file("extdata", "lang_mfds_hierarchical.ilike", package = "ilike")
  suppressMessages({
    text = ilike::write_algorithm(MFDS(file, seed = 1))
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "central 99\\\\% of its draws")
    expect_error(ilike::write_algorithm(MFDS(file, noise = "estimated")), "noise = estimated is not available", fixed = TRUE)
    if (Sys.which("pdflatex") != "")
    {
      tex = tempfile(fileext = ".tex")
      on.exit(unlink(sub("tex$", "*", tex)))
      writeLines(ilike::write_algorithm(MFDS(file), standalone = TRUE), tex)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(tex)), tex), stdout = FALSE, stderr = FALSE), 0)
    }
  })
})

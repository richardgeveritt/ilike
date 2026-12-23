# write_algorithm() for Laplace() and find_root(), and for gradients from minibatches: the formulas in the
# text are recomputed here in R and compared with runs.

laplace_y = c(1.3, 0.2, 0.9, 2.0, 0.7, 1.1)
laplace_model = c(paste0("data { y = [", paste(laplace_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 3)", "  s ~ gamma(2, 1)", "  for (i in 1:6) y[i] ~ norm(mu, s)", "}")
in_a_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
says = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# the log density on z = (mu, log s), with the log Jacobian, or on the model's scale
laplace_target = function(z, transformed = TRUE)
{
  s = if (transformed) exp(z[2]) else z[2]
  dnorm(z[1], 0, 3, log = TRUE) + dgamma(s, 2, rate = 1, log = TRUE) + sum(dnorm(laplace_y, z[1], s, log = TRUE)) + if (transformed) z[2] else 0
}
second_derivatives = function(f, m, h = 1e-3)
  outer(1:2, 1:2, Vectorize(function(i, j)
  {
    e = function(k) h * (1:2 == k)
    (f(m + e(i) + e(j)) - f(m + e(i) - e(j)) - f(m - e(i) + e(j)) + f(m - e(i) - e(j))) / (4 * h^2)
  }))

test_that("Laplace(): the mode, the normal distribution, the evidence, the draws and their weights", {
  skip_on_cran()
  start = list(mu = 1, s = 1)
  for (transformed in c(TRUE, FALSE))
    in_a_folder(laplace_model, function(file)
    {
      transform = if (transformed) "auto" else "none"
      text = suppressWarnings(ilike::write_algorithm(Laplace(file, initial_values = start, transform = transform, correct = TRUE, draws = 400), format = "markdown"))
      says(text, "$X = \\left(\\mu, s\\right)$", "\\Sigma = \\left(-H\\right)^{-1}", "\\frac{d}{2} \\log\\left(2 \\pi\\right)", "\\hat{Z}_{\\mathrm{IS}}", if (transformed) "z_{s} &= \\log s" else "the model's own")
      expect_length(list.files(), 0)
      r = suppressWarnings(ilike::Laplace(file, initial_values = start, transform = transform, correct = TRUE, draws = 400, results_name = "r"))
      f = function(z) laplace_target(z, transformed)
      m = suppressWarnings(optim(c(1, if (transformed) 0 else 1), function(z) -f(z), method = "BFGS", control = list(reltol = 1e-15))$par)
      sigma = solve(-second_derivatives(f, m))
      expect_equal(as.numeric(r$mode_transformed), m, tolerance = 1e-4)
      expect_equal(unname(as.matrix(r$covariance_transformed)), sigma, tolerance = 1e-3)
      evidence = f(m) + log(2 * pi) + 0.5 * log(det(sigma))
      expect_equal(r$log_evidence, evidence, tolerance = 1e-4)
      J = diag(c(1, if (transformed) exp(m[2]) else 1))
      expect_equal(unname(as.matrix(r$covariance)), J %*% sigma %*% t(J), tolerance = 1e-3)
      o = ilike::load_smc_output("r")
      mu = o[o$ParameterName == "mu", ]
      s = o$Value[o$ParameterName == "s"]
      z = cbind(mu$Value, if (transformed) log(s) else s)
      # the Gaussian of the draws, from the run's own mode and covariance
      S = as.matrix(r$covariance_transformed)
      e = sweep(z, 2, as.numeric(r$mode_transformed))
      log_q = -log(2 * pi) - 0.5 * log(det(S)) - 0.5 * rowSums((e %*% solve(S)) * e)
      inside = is.finite(mu$LogWeight)
      log_w = suppressWarnings(apply(z, 1, f)) - log_q
      expect_equal((mu$LogWeight - mu$LogWeight[which(inside)[1]])[inside], (log_w - log_w[which(inside)[1]])[inside], tolerance = 1e-6)
      expect_equal(as.numeric(unlist(r$importance_log_evidence))[1], log(sum(exp(log_w[inside])) / 400), tolerance = 1e-6)
    })
})

test_that("Laplace(): the optimisers that run first are written out, not run", {
  in_a_folder(c(laplace_model, "algorithm a {", "  move m = lbfgs([mu, s], transform = [log(s)])", "  termination = iterations(20)", "}"), function(file)
  {
    text = ilike::write_algorithm(Laplace(file, initial_values = list(mu = 1, s = 1), derivatives = "differences"), format = "markdown")
    says(text, "## Where the search starts", "Start $z$ at the last point of those moves", "`lbfgs`", "10^{-3} \\max")
    expect_length(list.files(), 0)
  })
  # a section for a sampler: its moves are not used, and nothing is missing
  in_a_folder(c(laplace_model, "algorithm a {", "  move m = metropolis(norm_rw(mu, 1))", "  termination = iterations(20)", "}"), function(file)
    says(ilike::write_algorithm(Laplace(file, initial_values = list(mu = 1, s = 1)), format = "markdown"), "The moves of the algorithm section are not used"))
})

# a root of 2 - x^3
root_file = function(section)
  c("cpp {", "Parameters h(RandomNumberGenerator &rng, const Parameters &p) {", "  double t = p[\"mu\"][0];", "  Parameters out;", "  out[\"mu\"] = arma::mat(1, 1, arma::fill::value(2.0 - t*t*t));",
    "  return out;", "}", "}", laplace_model, "algorithm a {", paste0("  ", section), "}")

test_that("find_root(): both recursions, and when they stop", {
  skip_on_cran()
  h = function(x) 2 - x^3
  start = list(mu = 0.8, s = 1)
  run = function(section, step, expected, iterations)
    in_a_folder(root_file(section), function(file)
    {
      says(ilike::write_algorithm(find_root(file, initial_values = list(start)), format = "markdown"), "is sought at which the function $h$", "g_{n} &= h\\left(\\mu\\right)", expected)
      r = ilike::find_root(file, initial_values = list(start))
      x = start$mu
      J = 0
      path = numeric(0)
      for (n in seq_len(iterations))
      {
        g = h(x)
        new = step(x, n, J)
        x = new$x
        J = new$J
        path = c(path, x)
        if (grepl("converged", paste(section, collapse = " ")) && (abs(g) < 1e-3)) break
      }
      expect_equal(r$root[[1]]$mu, x, tolerance = 1e-8)
      expect_equal(as.numeric(r$h_norm), abs(g), tolerance = 1e-6)
      length(path)
    })
  run(c("move m = robbins_monro(mu, h = cpp::h, rate = 0.3, decay = 0.7, offset = 2, scale = [[0.5]])", "termination = iterations(15)"),
      function(x, n, J) list(x = x + 0.3 * (n + 2)^-0.7 * 0.5 * h(x), J = 0), c("a_{n} \\, C \\, g_{n}", "\\left(n + A\\right)^{-\\kappa}"), 15)
  steps = run(c("move m = robbins_monro(mu, h = cpp::h, rate = 0.1, decay = 0)", "termination = converged(gradient = 1e-3, max_iterations = 200)"),
              function(x, n, J) list(x = x + 0.1 * h(x), J = 0), "\\left\\|g_{n}\\right\\| < \\eta", 200)
  expect_lt(steps, 200)
  run(c("move m = robbins_monro(mu, h = cpp::h, rate = 0.9, decay = 0.2, regularise = 0.05, jacobian = spsa(c = 0.2, repeats = 2), warmup = 3, warmup_rate = 0.1)", "termination = iterations(12)"),
      function(x, n, J)
      {
        c_n = 0.2 * n^-0.101
        J = (1 - 1 / n) * J + (h(x + c_n) - h(x - c_n)) / (2 * c_n) / n
        list(x = if (n <= 3) x + 0.1 * n^-0.2 * h(x) else x - 0.9 * n^-0.2 * h(x) / (J - 0.05 * abs(J)), J = J)
      }, c("J_{n} &= \\left(1 - \\frac{1}{n}\\right) J_{n - 1}", "For the first 3 iterations", "largest singular value"), 12)
  # what the engine refuses is refused here
  in_a_folder(root_file(c("move m = robbins_monro(mu, h = cpp::h, jacobian = spsa(c = 0.1), warmup = 5)", "termination = iterations(5)")), function(file)
    expect_error(ilike::write_algorithm(find_root(file, initial_values = list(start))), "give warmup_rate"))
})

# observations so far apart that a step tells which terms were in its minibatch
batch_y = c(0, 10, 23, 51, 87, 160)
batch_model = c(paste0("data { y = [", paste(batch_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(5, 2)", "  for (i in 1:6) y[i] ~ norm(mu, 1)", "}")
batches = combn(6, 2)
# every value that the estimate can have at mu
batch_gradients = function(mu) -(mu - 5) / 4 + (6 / 2) * apply(batches, 2, function(k) sum(batch_y[k] - mu))

test_that("a gradient from a minibatch: terms drawn without replacement, the sum scaled up, the prior exact", {
  skip_on_cran()
  in_a_folder(c(batch_model, "algorithm a {", "  move m = sgd(mu, rate = 0.001, decay = 0, subsample = 2)", "  termination = iterations(1)", "}"), function(file)
  {
    says(ilike::write_algorithm(maximise(file, initial_values = list(list(mu = 1))), format = "markdown"), "$2$ terms are drawn without replacement, afresh at each iteration", "$n / 2$", "\\hat{\\nabla} \\ell")
    # (one iteration from each of 150 starts at the same point)
    r = ilike::maximise(file, initial_values = rep(list(list(mu = 1)), 150), number_of_chains = 150)
    seen = (vapply(r$optimum, function(o) o$mu, numeric(1)) - 1) / 0.001
    expect_length(seen, 150)
    possible = batch_gradients(1)
    which_one = vapply(seen, function(g) which.min(abs(possible - g)), integer(1))
    expect_equal(seen, possible[which_one], tolerance = 1e-8)
    # every minibatch is as likely as another
    expect_gt(suppressWarnings(chisq.test(tabulate(which_one, 15)))$p.value, 1e-4)
  })
  in_a_folder(c(batch_model, "algorithm a {", "  move m = unadjusted(langevin(mu, 1, 0.01, subsample = 2))", "  termination = iterations(2000)", "}"), function(file)
  {
    says(ilike::write_algorithm(MCMC(file, initial_values = list(list(mu = 1))), format = "markdown"), "\\frac{s}{2} \\, C \\, \\hat{\\nabla} \\log \\pi", "afresh for each step")
    ilike::MCMC(file, initial_values = list(list(mu = 1)), results_name = "r", seed = 1)
    x = c(1, ilike::load_mcmc_output("r")$Value)
    from = x[-length(x)]
    gradient = vapply(from, batch_gradients, numeric(15))
    residual = matrix(diff(x), 15, length(from), byrow = TRUE) - 0.005 * gradient
    # the noise is much smaller than the gaps between most of the minibatches' means: the nearest is the one used
    z = apply(residual, 2, function(r) r[which.min(abs(r))]) / 0.1
    expect_lt(max(abs(z)), 5)
    # and the average step is the exact gradient's
    exact = -(from - 5) / 4 + sum(batch_y) - 6 * from
    expect_lt(abs(mean(diff(x) - 0.005 * exact)), 4 * sd(diff(x) - 0.005 * exact) / sqrt(length(from)))
  })
})

test_that("the LaTeX compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(text)
  {
    file = tempfile(fileext = ".tex")
    writeLines(text, file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
    unlink(sub("tex$", "*", file))
  }
  start = list(mu = 1, s = 1)
  in_a_folder(c(laplace_model, "algorithm a {", "  move m = adam(mu, subsample = 2)", "  termination = iterations(20)", "}"), function(file)
    compiles(ilike::write_algorithm(Laplace(file, initial_values = start, correct = TRUE, derivatives = "differences"), standalone = TRUE)))
  in_a_folder(root_file(c("move m = robbins_monro(mu, h = cpp::h, jacobian = spsa(c = 0.1, repeats = 2), warmup = 5, warmup_rate = 0.1)", "termination = iterations(5)")), function(file)
    compiles(ilike::write_algorithm(find_root(file, initial_values = list(start)), standalone = TRUE)))
})

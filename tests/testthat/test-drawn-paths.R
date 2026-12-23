# A path that the factor ssm(inner, path = x) draws itself (no value given) in
# runs that weight their points: IS and SMC. The factor's value is the density
# of the path and the data, and the path comes from a filter's run given the
# data, so the point's weight needs the density of that draw:
# p(x, y | a)/Zhat(a). Before, it was left out, and the evidence and the
# posterior were wrong without a message.

dp_y = c(0.5, 1.0, 0.2, -0.3, 0.8)
dp_z = 1.5

# x_1 ~ N(0, 1), x_t ~ N(a x_{t-1}, 0.5), y_t ~ N(x_t, 1), a ~ N(0, 0.5^2), and
# z ~ N(a, 0.5^2) when with_z: the log evidence, and the posterior means of a
# and of x_3, from the Gaussian given a and a grid over a
dp_exact = function(with_z)
{
  a = seq(-4, 4, length.out = 4001)
  one = function(v)
  {
    A = diag(5)
    for (t in 2:5) A[t, t - 1] = -v
    precision = t(A) %*% diag(1/c(1, rep(0.5, 4))) %*% A
    S = solve(precision) + diag(5)
    c(-0.5*(5*log(2*pi) + determinant(S)$modulus[1] + sum(dp_y*solve(S, dp_y))), solve(precision + diag(5), dp_y)[3])
  }
  m = sapply(a, one)
  l = m[1, ] + dnorm(a, 0, 0.5, log = TRUE) + (if (with_z) dnorm(dp_z, a, 0.5, log = TRUE) else 0)
  w = exp(l - max(l))
  c(log_z = max(l) + log(sum(w)*(a[2] - a[1])), a = sum(w*a)/sum(w), x3 = sum(w*m[2, ])/sum(w))
}

dp_model = function(factor, algorithm, with_z = FALSE)
{
  dir = tempfile("drawn"); dir.create(dir)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(a, 0.5)", "  factor obs = linear_gaussian(y, x, 1, 1)",
               "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "algorithm filter { particles = 20 }"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c("import \"inner.ilike\" as inner", "data {", paste0("  y = [", paste(dp_y, collapse = ", "), "]"), if (with_z) paste("  z =", dp_z), "}",
               "model {", "  a ~ norm(0, 0.5)", if (with_z) "  z ~ norm(a, 0.5)", paste("  factor f =", factor), "}", algorithm), f)
  suppressMessages(ilike::compile(f))
}
dp_smc = function(sequence, target = NULL)
  c("algorithm s {", "  move m = metropolis(norm_rw(a, 0.5))", "  move mx = conditional_smc(x, particles = 20)", "  termination = iterations(3)",
    paste("  sequence =", sequence), target, "}")

# the final generation's weighted means of a and of x_3, and the log evidence
dp_run = function(r, seed, n = 1000)
{
  name = basename(tempfile("drawn_"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = n, seed = seed, results_name = name))
  o = ilike::load_smc_output(name)
  o = o[o$Target == max(o$Target), ]
  o = o[o$Iteration == max(o$Iteration), ]
  mean_of = function(p) { q = o[p, ]; w = exp(q$LogWeight - max(q$LogWeight)); sum(w*q$Value)/sum(w) }
  c(log_z = as.numeric(z), a = mean_of(o$ParameterName == "a"), x3 = mean_of(o$ParameterName == "x" & o$Dimension == 3))
}

test_that("importance sampling with a drawn path gives the evidence", {
  r = dp_model("ssm(inner, path = x, particles = 50)", "algorithm is { seed = 1 }")
  is = function(...) as.numeric(suppressMessages(ilike::IS(r, number_of_importance_points = 5000, seed = 1, ...)))
  z = is()
  expect_equal(z, dp_exact(FALSE)[["log_z"]], tolerance = 0.03/6.5)
  expect_identical(is(parallel = TRUE), z)
})

test_that("SMC with a drawn path whose factor the sequence leaves alone gives the evidence and the posterior", {
  exact = dp_exact(TRUE)
  fixed = dp_model("ssm(inner, path = x, particles = 50)", dp_smc("annealing(power, [0, 0.3, 1], factors = [z])"), with_z = TRUE)
  # (one run's sd, measured: log Z about 0.05, the means about 0.02)
  x = rowMeans(sapply(1:3, function(k) dp_run(fixed, k)))
  expect_lt(abs(x[["log_z"]] - exact[["log_z"]]), 0.12)
  expect_lt(abs(x[["a"]] - exact[["a"]]), 0.05)
  expect_lt(abs(x[["x3"]] - exact[["x3"]]), 0.08)
  skip_on_cran()
  adaptive = dp_model("ssm(inner, path = x, particles = 50)", dp_smc("annealing(power, [0, 1], factors = [z])", "  target = cess(0.8)"), with_z = TRUE)
  x = rowMeans(sapply(1:3, function(k) dp_run(adaptive, k)))
  expect_lt(abs(x[["log_z"]] - exact[["log_z"]]), 0.12)
  expect_lt(abs(x[["a"]] - exact[["a"]]), 0.05)
})

test_that("a path factor that the sequence anneals says what to do", {
  r = dp_model("ssm(inner, path = x, particles = 20)", dp_smc("annealing(power, [0, 0.3, 1])"))
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 20, seed = 1)), "the factor is annealed.*Leave the factor out of the annealing")
})

# (C2910) forward(inner, path = x) and integrate x with laplace(): the factor's value is the integral over what it
# draws (the likelihood of the parameters), which does not read it, so the draw needs no density of its own. (Another
# factor is annealed: sample_path() cannot draw from an annealed one, and says so)
expect_drawn_right = function(r, exact, smc, latent)
{
  is = function(...) { name = basename(tempfile("drawn_")); on.exit(unlink(name, recursive = TRUE)); z = as.numeric(suppressMessages(ilike::IS(r, number_of_importance_points = 5000, seed = 1, results_name = name))); list(z, ilike::load_smc_output(name)) }
  runs = list(is(), local({ name = basename(tempfile("drawn_")); on.exit(unlink(name, recursive = TRUE)); z = as.numeric(suppressMessages(ilike::SMC(r, algorithm = smc, number_of_particles = 5000, seed = 1, results_name = name))); list(z, ilike::load_smc_output(name)) }))
  for (run in runs)
  {
    expect_lt(abs(run[[1]] - exact[["log_z"]]), 0.08)
    o = run[[2]]
    o = o[o$Target == max(o$Target), ]
    mean_of = function(p, f = identity) { q = o[p, ]; w = exp(q$LogWeight - max(q$LogWeight)); sum(w*f(q$Value))/sum(w) }
    expect_lt(abs(mean_of(o$ParameterName == names(exact)[2]) - exact[[2]]), 0.03)
    expect_lt(abs(mean_of(o$ParameterName == "x" & o$Dimension == latent$element, latent$f) - exact[[3]]), latent$tolerance)
  }
}

test_that("forward(inner, path = x) with a drawn path, in IS and SMC", {
  skip_on_cran()
  lines = readLines(system.file("extdata", "lang_finite_state_paths.ilike", package = "ilike"))
  lines = sub("\"lang_finite_state_inner.ilike\"", paste0("\"", system.file("extdata", "lang_finite_state_inner.ilike", package = "ilike"), "\""), lines, fixed = TRUE)
  y = c(-1.2, -0.7, 0.4, 2.1, 1.8, 2.4)
  # every path of the three states
  paths = as.matrix(expand.grid(rep(list(1:3), 6)))
  changes = rowSums(paths[, -1] != paths[, -6])
  emission = rowSums(sapply(1:6, function(t) dnorm(y[t], c(-1, 0.5, 2)[paths[, t]], 1, log = TRUE)))
  p = (seq_len(2000) - 0.5)/2000
  joint = sapply(p, function(v) dnorm(0.9, v, 0.4)*c(0.5, 0.3, 0.2)[paths[, 1]]*(v/2)^changes*(1 - v)^(5 - changes)*exp(emission))
  total = colSums(joint)
  exact = c(log_z = log(mean(total)), p = sum(p*total)/sum(total), x4 = sum(joint[paths[, 4] == 3, ])/sum(joint))
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  lines = sub("data { ", "data { z = 0.9; ", sub("  factor lik", "  z ~ norm(p, 0.4)\n  factor lik", lines[seq_len(grep("^algorithm", lines)[1] - 1)], fixed = TRUE), fixed = TRUE)
  writeLines(c(lines, "algorithm s {", "  move m = metropolis(unif_rw(p, 0.3))", "  move s = sample_path(x)",
               "  sequence = annealing(power, [0, 0.5, 1], factors = [z])", "}"), f)
  r = suppressMessages(ilike::compile(f))
  expect_drawn_right(r, exact, "s", list(element = 4, f = function(x) x == 3, tolerance = 0.03))
})

test_that("integrate x with laplace() with a drawn x, in IS and SMC", {
  skip_on_cran()
  # a normal model, for which the approximation is exact: m ~ N(0, 1), x[i] ~ N(m, 1), y[i] ~ N(x[i], 0.5^2), z ~ N(m, 0.5^2)
  y = c(0.4, 1.7, 1.1)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  writeLines(c("data { y = [0.4, 1.7, 1.1]; z = 0.2 }", "model {", "  m ~ norm(0, 1)", "  z ~ norm(m, 0.5)", "  for (i in 1:3) x[i] ~ norm(m, 1)", "  for (i in 1:3) y[i] ~ norm(x[i], 0.5)", "  integrate x with laplace()", "}",
               "algorithm s {", "  move a = metropolis(norm_rw(m, 0.5))", "  move p = sample_path(x)", "  sequence = annealing(power, [0, 0.5, 1], factors = [z])", "}"), f)
  S = matrix(1, 4, 4) + diag(c(1.25, 1.25, 1.25, 0.25))
  all = c(y, 0.2)
  m = sum(solve(S, all))
  exact = c(log_z = as.numeric(-0.5*(4*log(2*pi) + determinant(S)$modulus + sum(all*solve(S, all)))), m = m, x2 = (m + 4*y[2])/5)
  expect_drawn_right(suppressMessages(ilike::compile(f)), exact, "s", list(element = 2, f = identity, tolerance = 0.04))
})

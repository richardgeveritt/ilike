# Elliptical slice sampling, move m = elliptical(f) (C507; dev/algorithms/mcmc-kernels.md P1;
# Murray, Adams & MacKay 2010): a slice of pi(f)/N(f; m, S) on an ellipse through f.

elliptical_run = function(lines, move, name, start, iterations = 10000)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(start))
  o = ilike::load_mcmc_output(name)
  d = max(o$Dimension)
  sapply(1:d, function(k) o$Value[o$Dimension == k])
}

# a d = 10 AR(1) prior (correlation 0.7) and Gaussian observations of each element
ess_d = 10
ess_S = 0.7^abs(outer(1:ess_d, 1:ess_d, "-"))
ess_y = round(sin(1:ess_d), 2)
ess_text = function(m) paste0("[", paste(apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
ess_lines = c(paste0("data { y = [", paste(ess_y, collapse = ", "), "] }"), "model {",
              paste0("  f ~ mvnorm([", paste(rep(0, ess_d), collapse = ", "), "], ", ess_text(round(ess_S, 6)), ")"),
              paste0("  for (j in 1:", ess_d, ") y[j] ~ norm(f[j], 0.5)"), "}")
ess_P = solve(solve(round(ess_S, 6)) + diag(ess_d)/0.25)
ess_mean = drop(ess_P %*% (ess_y/0.25))

test_that("elliptical moves every element at once and never rejects", {
  x = elliptical_run(ess_lines, "elliptical(f)", "ess_short", list(f = rep(0, ess_d)), iterations = 200)
  expect_equal(dim(x), c(200, ess_d))
  expect_true(all(apply(x, 2, function(v) length(unique(v))) == 200))
})

test_that("elliptical is refused where it does not apply", {
  run = function(move, lines = ess_lines) elliptical_run(lines, move, "ess_refused", list(f = rep(0, ess_d)), iterations = 5)
  expect_error(run("elliptical(f, mean = [0, 0])"), "give both mean and cov, or neither")
  expect_error(run("elliptical(f, transform = auto)"), "nothing to tune")
  expect_error(run("metropolis_hastings(elliptical(f))"), "elliptical is a move of its own")
  no_gaussian = c("data { y = [0.5] }", "model {", "  f ~ gamma(2, 1)", "  y ~ norm(f, 1)", "}")
  expect_error(run("elliptical(f)", no_gaussian), "give f a Gaussian prior known when compiling")
  expect_error(run("elliptical(f, mean = [0, 0], cov = [[1, 0], [0, 1]])"), "must conform|element")
})

test_that("elliptical with f's prior as its Gaussian has the exact posterior (d = 10, correlated)", {
  skip_on_cran()
  x = elliptical_run(ess_lines, "elliptical(f)", "ess_exact", list(f = rep(0, ess_d)))
  expect_lt(max(abs(colMeans(x) - ess_mean)/sqrt(diag(ess_P))), 0.1)
  expect_lt(max(abs(apply(x, 2, var)/diag(ess_P) - 1)), 0.1)
})

test_that("elliptical with a Gaussian other than the prior still has the exact posterior", {
  skip_on_cran()
  # (the slice is of pi / N(m, S), so N(m, S) need not be the prior)
  lines = c("data { y = [0.8, -0.4] }", "model {", "  f ~ mvnorm([0, 0], [[1, 0.5], [0.5, 1]])", "  for (j in 1:2) y[j] ~ norm(f[j], 0.5)", "}")
  x = elliptical_run(lines, "elliptical(f, mean = [0.5, 0], cov = [[2, 0], [0, 0.5]])", "ess_other", list(f = c(0, 0)))
  P = solve(solve(matrix(c(1, 0.5, 0.5, 1), 2)) + diag(2)/0.25)
  m = drop(P %*% (c(0.8, -0.4)/0.25))
  expect_lt(max(abs(colMeans(x) - m)/sqrt(diag(P))), 0.1)
  expect_lt(max(abs(apply(x, 2, var)/diag(P) - 1)), 0.1)
})

test_that("elliptical with a Poisson likelihood has the posterior found by quadrature", {
  skip_on_cran()
  # (f ~ N(0, 1), counts y ~ Poisson(exp(f)): not Gaussian)
  y = c(3, 5, 2, 4)
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  for (j in 1:1) f[j] ~ norm(0, 1)",
            "  for (i in 1:4) y[i] ~ pois(exp(f[1]))", "}")
  x = elliptical_run(lines, "elliptical(f)", "ess_pois", list(f = 0))
  g = seq(-4, 4, length.out = 4001)
  w = exp(dnorm(g, log = TRUE) + sapply(g, function(v) sum(dpois(y, exp(v), log = TRUE))))
  m = sum(g*w)/sum(w)
  s = sqrt(sum((g - m)^2*w)/sum(w))
  expect_lt(abs(mean(x) - m)/s, 0.1)
  expect_lt(abs(sd(x)/s - 1), 0.1)
})

test_that("SMC with elliptical moves on the tempered targets gives the evidence", {
  skip_on_cran()
  # (the move's target is prior x likelihood^power: its slice of that over the
  # prior Gaussian is exact at every power)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "ess_smc"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [0.8, -0.4] }", "model {", "  f ~ mvnorm([0, 0], [[1, 0.5], [0.5, 1]])", "  for (j in 1:2) y[j] ~ norm(f[j], 0.5)", "}",
               "algorithm smc {", "  move m = elliptical(f)", "  termination = iterations(3)",
               "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", "}"), f)
  unlink("ess_smc", recursive = TRUE)
  z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "ess_smc", number_of_particles = 2000, seed = 1)
  S = matrix(c(1, 0.5, 0.5, 1), 2) + 0.25*diag(2)
  exact = -0.5*(2*log(2*pi) + log(det(S)) + drop(t(c(0.8, -0.4)) %*% solve(S) %*% c(0.8, -0.4)))
  expect_lt(abs(z - exact), 0.05)
})

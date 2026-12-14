# move m = bouncy(x, step = e) (C520; dev/algorithms/pdmp.md W1-7; Sherlock & Thiery 2017): the
# discrete-time bouncy particle sampler, its momentum kept in the particle between iterations.

bp_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
bp_run = function(move, name, iterations, lines = bp_lines)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output(name)
  sapply(1:3, function(k) o$Value[o$Dimension == k])
}

test_that("bouncy is refused where it does not apply", {
  run = function(move) bp_run(move, "bp_refused", 5)
  expect_error(run("bouncy(theta, step = 0.3, persistence = 1)"), "persistence is in")
  expect_error(run("bouncy(theta, step = 0.3, adapt = scale())"), "not available")
  expect_error(run("metropolis_hastings(bouncy(theta, step = 0.3))"), "bouncy is a move of its own")
  expect_error(run("delayed_rejection(bouncy(theta, step = 0.3), norm_rw(theta, 0.1))"), "bouncy is not available")
})

test_that("bouncy keeps its momentum: it moves on in one direction", {
  # with persistence near 1 and a small step the chain keeps going the same
  # way; with no persistence the steps' directions are independent
  x = bp_run("bouncy(theta, step = 0.05, persistence = 0.99)", "bp_persistent", 300)
  y = bp_run("bouncy(theta, step = 0.05, persistence = 0)", "bp_fresh", 300)
  lag1 = function(z) { d = diff(z[, 1]); d = d[d != 0]; cor(d[-1], d[-length(d)]) }
  expect_gt(lag1(x), 0.5)
  expect_lt(abs(lag1(y)), 0.3)
})

test_that("bouncy has the exact posterior, on a Gaussian and a skewed target", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  x = bp_run("bouncy(theta, step = 0.3)", "bp_exact", 20000)
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
  # a skewed target with a large step, so that bounces are taken often:
  # theta[j] ~ gamma-like through exp, against the same target by random walk
  skew = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
           "  for (j in 1:3) y[j] ~ norm(exp(theta[j]), 0.5)", "}")
  b = bp_run("bouncy(theta, step = 0.6)", "bp_skew", 40000, skew)
  r = bp_run("metropolis(mvnorm_rw(theta, [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))", "bp_skew_rw", 200000, skew)
  expect_lt(max(abs(colMeans(b) - colMeans(r))/apply(r, 2, sd)), 0.08)
  expect_lt(max(abs(apply(b, 2, sd)/apply(r, 2, sd) - 1)), 0.08)
})

# (C526) bounce = outer (Sherlock & Thiery), inner (Vanetti et al.'s "Bouncy II") or normal (C520)
bp_corr = c("constants { vector mu = [0, 0, 0]; matrix S = [[1, 0.9, 0], [0.9, 1, 0], [0, 0, 1]] }", "model {", "  theta ~ mvnorm(mu, S)", "}")

test_that("bounce is outer, inner or normal", {
  expect_error(bp_run("bouncy(theta, step = 0.3, bounce = sideways)", "bp_bounce_refused", 5), "bounce is outer, inner or normal")
  # inner bounces never move the point: only first-stage steps do
  x = bp_run("bouncy(theta, step = 0.5, bounce = inner)", "bp_inner_short", 300)
  expect_gt(mean(rowSums(abs(diff(x))) == 0), 0)
})

test_that("outer and inner bounces have the exact posterior, and outer mixes best on a correlated target", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (bounce in c("outer", "inner"))
  {
    x = bp_run(paste0("bouncy(theta, step = 0.3, bounce = ", bounce, ")"), "bp_bounce_exact", 20000)
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = bounce)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = bounce)
  }
  lag1 = function(z) cor(z[-1], z[-length(z)])
  long = sapply(c("normal", "outer", "inner"), function(bounce) {
    x = bp_run(paste0("bouncy(theta, step = 0.5, bounce = ", bounce, ")"), "bp_bounce_mix", 40000, bp_corr)
    expect_lt(abs(cor(x[, 1], x[, 2]) - 0.9), 0.03, label = bounce)
    lag1(x[, 1] + x[, 2])
  })
  # (about 0.98, 0.91 and 0.98 in a simulation of the same kernels, C526)
  expect_lt(long[["outer"]], long[["normal"]] - 0.03)
  expect_lt(long[["outer"]], long[["inner"]] - 0.03)
})

# (C527) bounce = outer is the default from 0.0.3.64; older files keep normal (a version step)
test_that("the version step gives bouncy(…) in older files bounce = normal, and back", {
  old = c("// bouncy(theta) in a comment", "algorithm mcmc {", "  move m = bouncy(theta, step = 0.3)",
          "  move n = ilike::bouncy(theta,", "    step = 0.2)", "  move o = bouncy(theta, step = 0.1, bounce = inner)", "}", "")
  up = ilike:::convert_ilike_version_lines(old, "0.0.3.63", "0.0.3.64")
  expect_equal(up, c("// bouncy(theta) in a comment", "algorithm mcmc {", "  move m = bouncy(theta, step = 0.3, bounce = normal)",
                     "  move n = ilike::bouncy(theta,", "    step = 0.2, bounce = normal)",
                     "  move o = bouncy(theta, step = 0.1, bounce = inner)", "}", ""))
  down = ilike:::convert_ilike_version_lines(c("  move m = bouncy(theta, step = 0.3)"), "0.0.3.64", "0.0.3.63")
  expect_equal(down, "  move m = bouncy(theta, step = 0.3, bounce = outer)")
  # a file written for 0.0.3.63 runs the bounce it was written with
  written = bp_run("bouncy(theta, step = 0.5, bounce = normal)", "bp_version_new", 200)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "bp_version_old"), recursive = TRUE), add = TRUE)
  writeLines(c("// ilike-version: 0.0.3.63", bp_lines, "algorithm mcmc {", "  move m = bouncy(theta, step = 0.5)",
               "  termination = iterations(200)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "bp_version_old", seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output("bp_version_old")
  expect_equal(sapply(1:3, function(k) o$Value[o$Dimension == k]), written)
  # and the new default is not the old bounce (a check that the bounces are told apart)
  expect_false(isTRUE(all.equal(bp_run("bouncy(theta, step = 0.5)", "bp_version_default", 200), written)))
})

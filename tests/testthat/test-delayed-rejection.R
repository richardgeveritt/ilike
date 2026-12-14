# move m = delayed_rejection(q1, q2) (C517; dev/algorithms/mcmc-kernels.md E3; Tierney & Mira 1999):
# after a rejected proposal from q1, a second from q2, accepted with the reverse path's terms.

dr_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
dr_run = function(move, name, iterations)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(dr_lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output(name)
  sapply(1:3, function(k) o$Value[o$Dimension == k])
}
dr_big = "mvnorm_rw(theta, [[4, 0, 0], [0, 4, 0], [0, 0, 4]])"
dr_small = "mvnorm_rw(theta, [[0.04, 0, 0], [0, 0.04, 0], [0, 0, 0.04]])"
dr_langevin = "langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.25)"

test_that("delayed_rejection moves far more often than its first stage alone", {
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  plain = dr_run(paste0("metropolis(", dr_big, ")"), "dr_plain", 2000)
  delayed = dr_run(paste0("delayed_rejection(", dr_big, ", ", dr_small, ")"), "dr_delayed", 2000)
  # (about 0.03 and 0.72)
  expect_gt(moved(delayed), moved(plain) + 0.4)
})

test_that("delayed_rejection is refused where it does not apply", {
  run = function(move) dr_run(move, "dr_refused", 5)
  expect_error(run(paste0("delayed_rejection(", dr_big, ")")), "two to four")
  expect_error(run(paste0("delayed_rejection(", paste(rep(dr_big, 5), collapse = ", "), ")")), "two to four")
  expect_error(run(paste0("delayed_rejection(", dr_big, ", hmc(theta, step = 0.1, steps = 3))")), "hmc is not available")
  # (C545: adapt = … is DRAM now; transform is still refused)
  expect_error(run(paste0("delayed_rejection(", dr_big, ", ", dr_small, ", transform = auto)")), "transform")
})

test_that("delayed_rejection has the exact posterior, with symmetric and asymmetric stages", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (move in c(paste0("delayed_rejection(", dr_big, ", ", dr_small, ")"), paste0("delayed_rejection(", dr_langevin, ", ", dr_big, ")")))
  {
    x = dr_run(move, "dr_exact", 20000)
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
  }
})

# (C542, mcmc-kernels.md L3) three and four stages, with the general ratio (Green & Mira 2001) computed by memoised
# recursion over the reverse paths; asymmetric stages among them
test_that("delayed_rejection with three and four stages has the exact posterior and moves more often", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  dr_medium = "mvnorm_rw(theta, [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]])"
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  two = dr_run(paste0("delayed_rejection(", dr_big, ", ", dr_medium, ")"), "dr_two", 20000)
  for (move in c(paste0("delayed_rejection(", dr_big, ", ", dr_medium, ", ", dr_small, ")"),
                 paste0("delayed_rejection(", dr_big, ", ", dr_langevin, ", ", dr_medium, ", ", dr_small, ")")))
  {
    x = dr_run(move, "dr_more", 20000)
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = move)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = move)
    expect_gt(moved(x), moved(two))
  }
})

# (C545, mcmc-kernels.md F3) DRAM (Haario, Laine, Mira & Saksman 2006): q1 adapted by am() from its stage's acceptance,
# the later stages' covariances following q1's in a fixed ratio
test_that("DRAM has the exact posterior and moves more often than delayed rejection without adaptation", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  moved = function(x) mean(rowSums(abs(diff(x))) > 0)
  fixed = dr_run(paste0("delayed_rejection(", dr_big, ", ", dr_small, ")"), "dr_fixed", 20000)
  x = dr_run(paste0("delayed_rejection(", dr_big, ", ", dr_small, ", adapt = am(until = iterations(2000)))"), "dr_am", 20000)[-(1:2000), ]
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
  expect_gt(moved(x), moved(fixed))
})

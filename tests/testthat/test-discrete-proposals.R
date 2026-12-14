# (C540, dev/algorithms/mcmc-kernels.md Q5-Q8) gradient-informed proposals on discrete spaces:
# locally_balanced (Zanella 2020, exact single-element ratios), gibbs_with_gradients (Grathwohl et al. 2021) and
# discrete_langevin (Zhang, Liu & Liu 2022), checked against enumeration.

dp_run = function(lines, move, iterations, initial, name = "dp", seed = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = seed, initial_values = list(initial))
  ilike::load_mcmc_output(name)
}
dp_values = function(o, variable, d) sapply(seq_len(d), function(k) o$Value[(o$Parameter == variable) & (o$Dimension == k)])

# the Ising model of inst/extdata/lang_model_ising.ilike (3 x 3 grid, field from bern(0.3), beta = 0.4)
dp_ising = c("data { a = [1, 2, 4, 5, 7, 8, 1, 2, 3, 4, 5, 6]; b = [2, 3, 5, 6, 8, 9, 4, 5, 6, 7, 8, 9] }",
             "constants { real beta = 0.4 }", "model {", "  for (k in 1:9) s[k] ~ bern(0.3)",
             "  for (e in 1:12) factor ising += beta * (2 * s[a[e]] - 1) * (2 * s[b[e]] - 1)", "}")
dp_ising_exact = function()
{
  a = c(1, 2, 4, 5, 7, 8, 1, 2, 3, 4, 5, 6); b = c(2, 3, 5, 6, 8, 9, 4, 5, 6, 7, 8, 9)
  states = as.matrix(expand.grid(rep(list(0:1), 9)))
  lp = apply(states, 1, function(s) sum(dbinom(s, 1, 0.3, log = TRUE)) + 0.4*sum((2*s[a] - 1)*(2*s[b] - 1)))
  w = exp(lp - max(lp)); w = w/sum(w)
  list(marginals = colSums(w*states), pair = sum(w*(states[, 1] == states[, 2])))
}

test_that("discrete proposals: refusals", {
  run = function(lines, move) dp_run(lines, move, 5, list(s = rep(0, 9)))
  expect_error(run(dp_ising, "metropolis_hastings(locally_balanced(s, balance = other))"), "balance = sqrt")
  cont = c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}")
  expect_error(dp_run(cont, "metropolis_hastings(locally_balanced(theta))", 5, list(theta = 0.2)), "not discrete")
  expect_error(dp_run(cont, "metropolis_hastings(gibbs_with_gradients(theta))", 5, list(theta = 0.2)), "0/1 elements")
  expect_error(dp_run(cont, "metropolis_hastings(discrete_langevin(theta, step = 0.5))", 5, list(theta = 0.2)), "0/1 elements")
})

test_that("locally balanced, Gibbs with gradients and discrete Langevin proposals have the Ising model's marginals", {
  skip_on_cran()
  exact = dp_ising_exact()
  for (move in c("metropolis_hastings(locally_balanced(s))", "metropolis_hastings(locally_balanced(s, balance = sqrt))",
                 "metropolis_hastings(gibbs_with_gradients(s))", "metropolis_hastings(discrete_langevin(s, step = 0.5))"))
  {
    z = dp_values(dp_run(dp_ising, move, 30000, list(s = rep(0, 9))), "s", 9)[-(1:1000), ]
    expect_lt(max(abs(colMeans(z) - exact$marginals)), 0.02, label = move)
    expect_lt(abs(mean(z[, 1] == z[, 2]) - exact$pair), 0.02, label = move)
  }
})

test_that("a locally balanced proposal on categorical elements has the marginals", {
  skip_on_cran()
  lines = c("model {", "  for (i in 1:4) z[i] ~ categorical([0.2, 0.5, 0.3])",
            "  for (i in 1:3) factor tie += 0.8 * equals(z[i], z[i + 1])", "}")
  states = as.matrix(expand.grid(rep(list(1:3), 4)))
  lp = apply(states, 1, function(s) sum(log(c(0.2, 0.5, 0.3)[s])) + 0.8*sum(s[1:3] == s[2:4]))
  w = exp(lp - max(lp)); w = w/sum(w)
  exact = sapply(1:4, function(i) sapply(1:3, function(k) sum(w*(states[, i] == k))))
  z = dp_values(dp_run(lines, "metropolis_hastings(locally_balanced(z))", 30000, list(z = rep(1, 4))), "z", 4)[-(1:1000), ]
  estimate = sapply(1:4, function(i) sapply(1:3, function(k) mean(z[, i] == k)))
  expect_lt(max(abs(estimate - exact)), 0.02)
})

# On this Ising model each flip's log-ratio is linear in the flipped element (the terms are bilinear in different
# elements), so the gradient's estimate is exact: gibbs_with_gradients is then the locally balanced proposal with
# g = sqrt, the same chain, which checks the generated gradient (the bern target's own derivative included)
test_that("on the Ising model, Gibbs with gradients is the locally balanced sqrt proposal's chain", {
  a = dp_values(dp_run(dp_ising, "metropolis_hastings(locally_balanced(s, balance = sqrt))", 300, list(s = rep(0, 9)), "dp_a"), "s", 9)
  b = dp_values(dp_run(dp_ising, "metropolis_hastings(gibbs_with_gradients(s))", 300, list(s = rep(0, 9)), "dp_b"), "s", 9)
  expect_equal(a, b)
})

test_that("the unadjusted discrete Langevin proposal's bias shrinks with its step", {
  skip_on_cran()
  exact = dp_ising_exact()
  error = function(step) {
    z = dp_values(dp_run(dp_ising, paste0("unadjusted(discrete_langevin(s, step = ", step, "))"), 30000, list(s = rep(0, 9))), "s", 9)[-(1:1000), ]
    max(abs(colMeans(z) - exact$marginals))
  }
  expect_lt(error(0.1), error(0.5))
})

# (C545, mcmc-kernels.md F7) categorical elements in gibbs_with_gradients and discrete_langevin: the generated one-hot
# gradient (Grathwohl et al.'s relaxation: a[z[i]] is sum_k h_ik a[k]); a mixture with known means, each element's
# posterior exact by enumeration
dp_mixture = function()
{
  y = c(-0.8, 0.3, 1.9, 0.6); mu = c(-1, 0, 1.5); p = c(0.2, 0.5, 0.3)
  exact = t(sapply(y, function(v) { w = p*dnorm(v, mu, 0.7); w/sum(w) }))
  list(lines = c(paste0("data { y = [", paste(y, collapse = ", "), "]; mu = [", paste(mu, collapse = ", "), "] }"), "model {",
                 "  for (i in 1:4) z[i] ~ categorical([0.2, 0.5, 0.3])", "  for (i in 1:4) y[i] ~ norm(mu[z[i]], 0.7)", "}"),
       exact = exact)
}

test_that("categorical gradient proposals: z read other than as an index is refused", {
  lines = c("data { y = [0.5, 1.2] }", "model {", "  for (i in 1:2) z[i] ~ categorical([0.3, 0.7])", "  for (i in 1:2) y[i] ~ norm(z[i], 1)", "}")
  expect_error(dp_run(lines, "metropolis_hastings(gibbs_with_gradients(z))", 5, list(z = c(1, 1))), "other than as an index")
})

test_that("categorical gibbs_with_gradients and discrete_langevin have the mixture's posterior", {
  skip_on_cran()
  mx = dp_mixture()
  for (move in c("metropolis_hastings(gibbs_with_gradients(z))", "metropolis_hastings(discrete_langevin(z, step = 1))"))
  {
    z = dp_values(dp_run(mx$lines, move, 30000, list(z = rep(1, 4))), "z", 4)[-(1:1000), ]
    estimate = t(sapply(1:4, function(i) sapply(1:3, function(k) mean(z[, i] == k))))
    expect_lt(max(abs(estimate - mx$exact)), 0.02, label = move)
  }
})

# write_algorithm() for likelihoods known only through a coin (bernoulli_factory), for the mixture over copies of the
# parameters (pro) and for the debiased scoring rules. The text's steps, made here in R, have to give the same numbers
# or the same distribution.

in_new_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
all_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# the first value after one use of the move, in many chains from one point
after_one = function(file, start, name, chains)
{
  suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = 1, results_name = "r", progress = FALSE))
  o = ilike::load_mcmc_output("r")
  o$Value[o$ParameterName == name & o$Iteration == 1]
}

# two coins: L_k(a) with bound c_k; the proposal is a or a + 1 or a - 1 with equal probabilities, on 0, ..., 3
p1 = c(0.9, 0.5, 0.3, 0.8)
p2 = c(0.4, 0.7, 0.9, 0.2)
c1 = c(1, 2, 1.5, 0.7)
c2 = c(1.2, 0.8, 1, 2)
coins = function(bound, accept, points = "")
  c("model {", "  prior p = density(log = cpp::support)", paste0("  factor f = bernoulli_factory(flip = cpp::flip1, log_bound = cpp::bound1, bound = ", bound, points, ")"),
    paste0("  factor g = bernoulli_factory(flip = cpp::flip2, log_bound = cpp::bound2, bound = ", bound, points, ")"), "}", "cpp {",
    "double support(const Parameters &parameters) { double a = parameters[\"a\"][0]; return ((a >= 0.0) && (a <= 3.0)) ? 0.0 : -arma::datum::inf; }",
    unlist(lapply(1:2, function(k)
    {
      table = function(name, v) paste0("  const double ", name, "[4] = {", paste(v, collapse = ", "), "}; int a = std::min(std::max((int)parameters[\"a\"][0], 0), 3);")
      c(paste0("double bound", k, "(const Parameters &parameters, const Data &data)"), "{", table("c", get(paste0("c", k))), "  return std::log(c[a]);", "}",
        paste0("bool flip", k, "(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)"), "{", table("p", get(paste0("p", k))), "  return runif(rng) < p[a];", "}")
    })),
    "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters) { return Parameters(\"a\", parameters[\"a\"][0] + std::floor(3.0*runif(rng)) - 1.0); }", "}",
    "algorithm mcmc {", paste0("  move m = metropolis(cpp::step, accept = ", accept, ")"), "  termination = iterations(1)", "}")

# the decision of the text: with R, the chance that the coins are heads at both points, and beta
accepted = function(n, R, p_new, p_old, lower = FALSE, beta = 1)
  replicate(n, repeat
  {
    if (runif(1) < 1 - beta) return(FALSE)
    if (runif(1) < R / (1 + R)) { if (runif(1) < if (lower) p_old else p_new) return(TRUE) }
    else if (runif(1) < if (lower) p_new else p_old) return(FALSE)
  })

test_that("write_algorithm(): the two-coin decisions are those that are made", {
  skip_on_cran()
  chains = 20000
  set.seed(1)
  for (case in list(list("upper", "barker", 1), list("lower", "barker", 1), list("upper", "portkey(beta = 0.7)", 0.7)))
  {
    lower = case[[1]] == "lower"
    moved = in_new_folder(coins(case[[1]], case[[2]]), function(file)
    {
      all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(a = 1)), results_name = "r"), format = "markdown"),
        "the coins of $f_{\\mathrm{f}}$, $f_{\\mathrm{g}}$, one after another until one is tails", if (lower) "at the current point. If all are heads, accept" else "at the proposed point. If all are heads, accept",
        if (lower) "c\\left(X\\right) \\le L\\left(X\\right)" else "c\\left(X\\right) \\ge L\\left(X\\right)", if (case[[3]] < 1) "reject the proposal, and stop.")
      after_one(file, list(a = 1), "a", chains)
    })
    # (a = 1 is entry 2)
    rate = vapply(c(1, 3), function(new) mean(accepted(chains, c1[new] * c2[new] / (c1[2] * c2[2]), p1[new] * p2[new], p1[2] * p2[2], lower, case[[3]])), 1)
    expect_equal(c(mean(moved == 0), mean(moved == 2)), rate / 3, tolerance = 0.06)
    # with beta = 1 it is Barker's rule for the likelihood
    L = if (lower) c1 * c2 / (p1 * p2) else c1 * c2 * p1 * p2
    if (case[[3]] == 1)
      expect_equal(rate, L[c(1, 3)] / (L[c(1, 3)] + L[2]), tolerance = 0.03)
  }
})

test_that("write_algorithm(): the estimates made from a coin, and a coin made from simulated data", {
  skip_on_cran()
  set.seed(2)
  for (bound in c("upper", "lower"))
  {
    lower = bound == "lower"
    chains = 20000
    moved = in_new_folder(coins(bound, "metropolis", ", points = 3"), function(file)
    {
      all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(a = 1)), results_name = "r"), format = "markdown"),
        "c\\left(X\\right) \\frac{1}{3} \\sum_{i = 1}^{3} h_{i}", if (lower) "is the number of flips, the last one included" else "$h_{i}$ is 1 if it is heads and 0 if not")
      after_one(file, list(a = 1), "a", chains)
    })
    h = function(p) if (lower) rowMeans(matrix(rgeom(3 * chains, p) + 1, chains)) else rbinom(chains, 3, p) / 3
    value = function(i) c1[i] * h(p1[i]) * c2[i] * h(p2[i])
    # (a first estimate of 0: every proposal whose estimate is not 0 is taken)
    rate = vapply(c(1, 3), function(new) { old = value(2); new = value(new); mean(ifelse(old == 0, new > 0, pmin(1, new / old))) }, 1)
    expect_equal(c(mean(moved == 0), mean(moved == 2)), rate / 3, tolerance = 0.06)
  }
  in_new_folder(sub("iterations(10000)", "iterations(1)", readLines(system.file("extdata", "lang_abc_coin.ilike", package = "ilike")), fixed = TRUE), function(file)
  {
    all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(theta = 1)), results_name = "r"), format = "markdown"),
      "the largest value that $K$ can have, $1 / V$", "make $\\hat{L}\\left(X\\right)$ from new simulations")
    moved = after_one(file, list(theta = 1), "theta", 10000)
    p = function(theta) { m = mean(c(1.3, 0.2, 0.9, 1.7, 0.4)); pnorm(m + 0.5, theta, sqrt(1 / 5)) - pnorm(m - 0.5, theta, sqrt(1 / 5)) }
    new = rnorm(10000, 1, 0.5)
    R = dnorm(new, 0, 3) * p(new) / (dnorm(1, 0, 3) * p(1))
    expect_equal(mean(moved != 1), mean(R / (1 + R)), tolerance = 0.05)
    expect_gt(suppressWarnings(ks.test(moved[moved != 1], sample(new, 10000, TRUE, R / (1 + R)))$p.value), 0.001)
  })
})

test_that("write_algorithm(): the score of a mixture over copies of the parameters", {
  file = system.file("extdata", "lang_pro_regression.ilike", package = "ilike")
  b = matrix(c(0.2, -0.3, 1, 0.9, -1.1, 0.4), 3)
  text = suppressMessages(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(b = b)), results_name = "r"), format = "markdown"))
  all_written(text, "\\log f_{\\mathrm{f}}\\left(X\\right) &= \\omega \\sum_{i} \\log \\left(\\frac{1}{3} \\sum_{j = 1}^{3} p\\left(y_{i} \\mid j\\right)\\right)", "copy $j$ is row $j$ of it")
  y = c(-1.9, -1.1, -0.4, 0.1, 1.0, 2.1, 1.8, 1.2, 0.4, -0.2, -1.1, -1.9)
  x = rep(-2:3, 2)
  score = 3 * sum(log(rowMeans(vapply(1:3, function(j) dnorm(y, b[j, 1] + b[j, 2] * x, 1), y))))
  expect_equal(as.numeric(suppressMessages(ilike::evaluate_log(file, parameters = list(b = b)))), score + sum(dnorm(b, 0, 3, log = TRUE)), tolerance = 1e-10)
})

# a scoring rule for y_i ~ N(theta, 1), debiased or over copies
rule = function(settings, data = "y = [0.5, -0.4, 1.2]", prior = "theta ~ unif(0.3, 0.3000001)", more = NULL)
  c(paste("data {", data, "}"), "model {", paste0("  ", prior), paste0("  factor s = sbi(energy_score(number_of_points = 4, rate = 0.8), simulate = cpp::sim, data = y", settings, ")"), more, "}",
    "cpp {", "Data sim(RandomNumberGenerator &rng, const Parameters &parameters) { return Data(\"y\", rnorm(rng, parameters[\"theta\"][0], 1.0)); }", "}",
    "algorithm is {", "  importance_points = 4000", "}")
weights = function(lines, ...)
  in_new_folder(lines, function(file)
  {
    all_written(ilike::write_algorithm(ilike::IS(file, results_name = "r"), format = "markdown"), ...)
    log_z = suppressWarnings(ilike::IS(file, results_name = "r", seed = 1))
    o = ilike::load_smc_output("r")
    first = o$ParameterName == "theta" & o$Dimension == 1
    s = if (is.null(o$Sign)) rep(1, sum(first)) else o$Sign[first]
    w = exp(o$LogWeight[first])
    w = w / sum(w)
    s * w * length(w) * exp(as.numeric(log_z)) / abs(sum(w * s))
  })
loss = function(z, y = c(0.5, -0.4, 1.2)) { M = length(z); sum(vapply(y, function(v) 2 * mean(abs(z - v)) - sum(abs(outer(z, z, "-"))) / (M * (M - 1)), 1)) }

test_that("write_algorithm(): debiased scoring rules, and scoring rules over copies", {
  skip_on_cran()
  set.seed(4)
  a = weights(rule(", debias = block_poisson(blocks = 3, mean = 1.5, pilots = 2)"), "e^{-\\omega \\ell\\left(X\\right)}$ exactly", "a = -\\omega \\bar{\\ell} - 4.5$")
  one = function(n) vapply(seq_len(n), function(i) loss(rnorm(4, 0.3)), 1)
  b = replicate(4000, { low = -0.8 * mean(one(2)) - 4.5; l = one(rpois(1, 4.5)); exp(low + 4.5) * prod((-0.8 * l - low) / 4.5) })
  expect_gt(suppressWarnings(ks.test(a, b)$p.value), 0.001)
  expect_equal(mean(a), mean(b), tolerance = 0.05)
  a = weights(rule("", prior = "theta ~ norm(0.3, 0.0001)", more = "  factor r = pro(s, copies = 2, rate = 1.5)"), "given copy $\\left\\lceil j / 4\\right\\rceil$ of the parameters", "$\\omega$, the learning rate: $1.2$")
  b = replicate(4000, exp(-1.2 * loss(rnorm(8, 0.3))))
  expect_gt(suppressWarnings(ks.test(a, b)$p.value), 0.001)
})

test_that("write_algorithm(): scoring rules on summaries", {
  skip_on_cran()
  set.seed(5)
  lines = rule(", summaries = cpp::square")
  end = grep("^Data sim", lines)
  a = weights(append(lines, "Data square(const Data &d) { return Data(\"y\", arma::mat(arma::square(d[\"y\"]))); }", end), "row $i$ of its summaries", "set $z_{j}$ to their summaries")
  # (many draws share the largest value, which rounding would split)
  same = function(b) suppressWarnings(ks.test(signif(a, 8), signif(b, 8))$p.value)
  expect_gt(same(replicate(4000, exp(-0.8 * loss(rnorm(4, 0.3)^2, c(0.5, -0.4, 1.2)^2)))), 0.001)
  expect_lt(same(replicate(4000, exp(-0.8 * loss(rnorm(4, 0.3))))), 0.001)
})

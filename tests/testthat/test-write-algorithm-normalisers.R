# write_algorithm() for estimates of an unknown normalising constant (normaliser = sav(...) and estimate(smc(...),
# debias = ...)). The parameter is held (almost) fixed by its prior, so that the weights of IS() are draws of the
# estimate; the text's steps, made here in R, have to give the same distribution.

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
# an Ising field on a complete graph of four sites
edges = combn(4, 2)
statistic = function(x) rowSums((2 * x[, edges[1, ], drop = FALSE] - 1) * (2 * x[, edges[2, ], drop = FALSE] - 1))
fields = as.matrix(expand.grid(rep(list(0:1), 4)))
constant = function(b) mean(exp(b * statistic(fields)))
observed = c(1, 1, 0, 1)
model = function(normaliser, extra = NULL, prior = "unif(0.8, 0.8000001)", replicates = 1)
  c(paste0("data { x = ", if (replicates == 1) "[1, 1, 0, 1]" else "[[1, 1, 0, 1], [1, 1, 0, 1]]", "; nb = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]; nn = [3, 3, 3, 3] }"),
    "model {", paste0("  beta ~ ", prior), paste0("  x ~ ising(beta, nb, nn", if (replicates > 1) paste0(", replicates = ", replicates), ", normaliser = ", normaliser, ")"), "}", extra)
# draws of the estimate, with their signs, from the weights of an importance sampler
estimates_drawn = function(normaliser, points, replicates = 1, ...)
  in_new_folder(model(normaliser, c("algorithm is {", paste0("  importance_points = ", points), "}"), replicates = replicates), function(file)
  {
    text = ilike::write_algorithm(ilike::IS(file, results_name = "r"), format = "markdown")
    all_written(text, ...)
    log_z = suppressWarnings(ilike::IS(file, results_name = "r", seed = 1))
    o = ilike::load_smc_output("r")
    o = o[o$ParameterName == "beta", ]
    s = if (is.null(o$Sign)) rep(1, points) else o$Sign
    w = exp(o$LogWeight - max(o$LogWeight))
    w = w / sum(w)
    # (the evidence returned is that of the absolute values times the mean sign)
    average = exp(as.numeric(log_z)) / abs(sum(w * s))
    s * w * points * average / exp(0.8 * statistic(rbind(observed)) - 4 * log(2))^replicates
  })

# --- the text's steps, for n estimates at once: x is n x P x 4, as a matrix with n P rows
sweep_all = function(x, b)
{
  for (i in 1:4)
  {
    p = plogis(2 * b * rowSums(2 * x[, -i, drop = FALSE] - 1))
    x[, i] = as.numeric(runif(nrow(x)) < p)
  }
  x
}
# the weights and draws moved together along b_0, ..., b_m, with resampling below threshold x P
moved_together = function(x, n, P, b, threshold, sweeps)
{
  z = rep(1, n)
  W = matrix(1 / P, n, P)
  for (k in seq_along(b)[-1])
  {
    w = matrix(exp((b[k] - b[k - 1]) * statistic(x)), n, P)
    step = rowSums(W * w)
    z = z * step
    W = W * w / step
    if (k == length(b))
      break
    again = if (threshold < 1) 1 / rowSums(W^2) < threshold * P else rep(TRUE, n)
    for (r in which(again))
    {
      a = pmin(findInterval((1:P - 1 + runif(P)) / P, cumsum(W[r, ]), left.open = TRUE) + 1, P)
      rows = r + n * (0:(P - 1))
      x[rows, ] = x[rows[a], ]
      W[r, ] = 1 / P
    }
    for (s in seq_len(sweeps))
      x = sweep_all(x, b[k])
  }
  z
}
z_hat = function(n, b, P, T, threshold = 1, sweeps = 1)
  moved_together(matrix(as.numeric(runif(4 * n * P) < 0.5), n * P), n, P, (0:T) / T * b, threshold, sweeps)
exact_fields = function(n, b) fields[sample(16, n, TRUE, exp(b * statistic(fields))), , drop = FALSE]

# the largest distance between the two distribution functions, on the scale of the Kolmogorov-Smirnov test. Values that
# differ by less than about 1e-5 of their size count as equal: the prior leaves the parameter a width of 1e-7
distance = function(a, b)
{
  size = median(abs(a))
  a = sign(a) * log1p(abs(a) / size)
  b = sign(b) * log1p(abs(b) / size)
  at = sort(c(a, b))
  at = at[c(diff(at) > 1e-5, TRUE)] + 5e-6
  max(abs(findInterval(at, sort(a)) / length(a) - findInterval(at, sort(b)) / length(b))) * sqrt(length(a) * length(b) / (length(a) + length(b)))
}

sav_estimate = function(n, M, K, b = 0.8, at = 0.3, threshold = NULL, sweeps = 1)
{
  path = b + (0:(K + 1)) / (K + 1) * (at - b)
  x = exact_fields(n * M, b)
  if (!is.null(threshold))
    return(moved_together(x, n, M, path, threshold, sweeps))
  e = rep(1, n * M)
  for (k in 0:K)
  {
    if (k > 0)
      for (s in seq_len(sweeps))
        x = sweep_all(x, path[k + 1])
    e = e * exp((path[k + 2] - path[k + 1]) * statistic(x))
  }
  rowMeans(matrix(e, n, M))
}

test_that("write_algorithm(): the single and multiple auxiliary variable methods give the estimates that are used", {
  skip_on_cran()
  set.seed(1)
  n = 4000
  a = estimates_drawn("sav(at = 0.3)", n, 1, "M\u00f8ller, Pettitt", "Z_{x}\\left(\\hat{\\beta}\\right) / Z_{x}\\left(\\beta\\right)")
  expect_lt(distance(a, sav_estimate(n, 1, 0)), 1.6)
  a = estimates_drawn("sav(points = 3, at = 0.3, bridges = 2, bridge_sweeps = 2)", n, 1, "by $2$ sweeps given $b_{k}$", "b_{k} = \\beta + \\frac{k}{3} \\left(\\hat{\\beta} - \\beta\\right)")
  expect_lt(distance(a, sav_estimate(n, 3, 2, sweeps = 2)), 1.6)
  expect_equal(mean(a), constant(0.3) / constant(0.8), tolerance = 0.05)
  # (other settings give other distributions)
  expect_gt(distance(a, sav_estimate(n, 3, 2, sweeps = 1)), 1.7)
  a = estimates_drawn("sav(points = 6, at = 0.1, bridges = 3, resampling = ess(0.7))", n, 1, "< 0.7 \\times 6$, resample")
  expect_lt(distance(a, sav_estimate(n, 6, 3, at = 0.1, threshold = 0.7)), 1.6)
  # replicates: a product; normalise: one number for the whole run
  a = estimates_drawn("sav(points = 2, at = 0.3, normalise = smc(particles = 50, steps = 20))", n, 1, "is made once, before the run starts")
  b = sav_estimate(n, 2, 0)
  expect_lt(distance(a / min(a), b / min(b)), 1.6)
  expect_equal(mean(a), 1 / constant(0.8), tolerance = 0.15)
  a = estimates_drawn("sav(points = 2, at = 0.3)", n, 2, "product of $2$ independent estimates $E$, one for each replicate")
  expect_lt(distance(a, sav_estimate(n, 2, 0) * sav_estimate(n, 2, 0)), 1.6)
})

roulette = function(n, q, k, P, T)
{
  c0 = 1 / (k * z_hat(n, 0.8, P, T))
  total = product = rep(1, n)
  on = rep(TRUE, n)
  m = 0
  while (any(on))
  {
    m = m + 1
    on = on & (runif(n) < q)
    product = product * (1 - c0 * z_hat(n, 0.8, P, T))
    total = total + ifelse(on, product / q^m, 0)
  }
  c0 * total
}
taylor = function(n, P, T, n0 = 10, level = 0.01, alpha = 0, cycling = TRUE, r = 1)
{
  vapply(seq_len(n), function(i)
  {
    z = z_hat(n0, 0.8, P, T)
    y = z / mean(z)
    v = var(y)
    if (alpha > 0) { x0 = 1 / alpha; p = 1 / (n0 + 1) }
    else
    {
      low = replicate(200, { s = sample(y, n0, TRUE); mean(s) / 2 + var(s) / (2 * mean(s)) })
      x0 = max(sort(low)[ceiling((1 - level) * 200)], 1 + v)
      p = min(1 - v / x0^2 - (1 / x0 - 1)^2, 1 / (n0 + 1))
      if (p <= 0) p = 1 / (n0 + 1)
    }
    N = rgeom(1, p)
    total = 1
    if (N > 0)
    {
      d = z_hat(N, 0.8, P, T) / (x0 * mean(z)) - 1
      for (k in 1:N)
      {
        U = if (cycling) mean(vapply(1:N, function(i) prod(d[(i + 0:(k - 1) - 1) %% N + 1]), 1)) else prod(d[1:k])
        total = total + (-1)^k / (1 - p)^k * choose(r + k - 1, k) * U
      }
    }
    total / (x0 * mean(z))^r
  }, 1)
}
# the numbers of the blocks: chi_l and their estimates, then the value for them
blocks = function(L, m, P, T) lapply(seq_len(L), function(l) { h = rpois(1, m); if (h == 0) numeric(0) else z_hat(h, 0.8, P, T) })
block_value = function(z, m, a, P, T)
{
  L = length(z)
  all = unlist(z)
  centre = if (length(all) == 0) z_hat(1, 0.8, P, T) else mean(all)
  xi = rexp(1)
  exp(xi) / centre * exp(a + m * L) * prod((-xi / centre * all - a) / (m * L))
}

test_that("write_algorithm(): the estimates of the constant by SMC, plugged in and debiased, are those of the text", {
  skip_on_cran()
  set.seed(2)
  n = 3000
  a = estimates_drawn("estimate(smc(particles = 6, steps = 3, resampling = ess(0.6)))", n, 1, "= 1 / \\hat{Z}\\left(\\beta\\right)$", "not an unbiased estimate", "< 0.6 \\times 6$, resample")
  expect_lt(distance(a, 1 / z_hat(n, 0.8, 6, 3, 0.6)), 1.6)
  expect_gt(distance(a, 1 / z_hat(n, 0.8, 6, 2, 0.6)), 1.7)
  E = "estimate(smc(particles = 20, steps = 4), debias = "
  a = estimates_drawn(paste0(E, "roulette(continue = 0.6, scale = 1.3))"), n, 1, "Russian roulette", "\\Pr\\left(N \\ge n\\right) = 0.6^{n}", "multiplied by $\\left|\\sum_{i} W_{i} s_{i}\\right|$")
  expect_lt(distance(a, roulette(n, 0.6, 1.3, 20, 4)), 1.6)
  expect_gt(distance(a, roulette(n, 0.6, 1.6, 20, 4)), 1.7)
  a = estimates_drawn(paste0(E, "taylor(pilot = 5, level = 0.1))"), n, 1, "number $180$ of these $200$", "d_{i} \\, d_{i + 1} \\cdots d_{i + k - 1}")
  expect_lt(distance(a, taylor(n, 20, 4, 5, 0.1)), 1.6)
  expect_gt(distance(a, taylor(n, 20, 4, 5, 0.1, cycling = FALSE)), 1.7)
  a = estimates_drawn(paste0(E, "taylor(cycling = false, pilot = 5, tuning = scale(alpha = 0.6), joint = true))"), n, 2, "\\binom{2 + k - 1}{k}", "U_{k} = d_{1} \\, d_{2} \\cdots d_{k}")
  expect_lt(distance(a, taylor(n, 20, 4, 5, alpha = 0.6, cycling = FALSE, r = 2)), 1.6)
  a = estimates_drawn(paste0(E, "block_poisson(blocks = 3, mean = 0.7, lower = -2))"), n, 1, "\\frac{-\\nu \\hat{Z}_{l, h} - a}{0.7 \\times 3}")
  b = replicate(n, block_value(blocks(3, 0.7, 20, 4), 0.7, -2, 20, 4))
  expect_lt(distance(a, b), 1.6)
  expect_equal(mean(a < 0), mean(b < 0), tolerance = 0.25)
})

test_that("write_algorithm(): correlated block-Poisson estimates keep the numbers of all blocks but one", {
  skip_on_cran()
  chains = 4000
  # (the proposal is all but the current point, and the prior is flat there: only the estimates decide)
  moved = in_new_folder(model("estimate(smc(particles = 4, steps = 2), debias = block_poisson(blocks = 4, mean = 1))", c("algorithm mcmc {", "  move b = metropolis(norm_rw(beta, 0.000001))", "  termination = iterations(1)", "}"), prior = "unif(0, 1)"), function(file)
  {
    all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(beta = 0.8)), results_name = "r"), format = "markdown"), "one of the $4$ blocks is chosen uniformly, and its random numbers are drawn again", "s_{n}")
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(beta = 0.8)), chains), number_of_chains = chains, seed = 3, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    mean(o$Value[o$ParameterName == "beta"] != 0.8)
  })
  set.seed(3)
  rate = function(change) mean(replicate(chains, { z = blocks(4, 1, 4, 2); min(1, abs(block_value(change(z), 1, -5, 4, 2) / block_value(z, 1, -5, 4, 2))) }))
  one = rate(function(z) { l = sample(4, 1); z[[l]] = blocks(1, 1, 4, 2)[[1]]; z })
  all = rate(function(z) blocks(4, 1, 4, 2))
  expect_lt(abs(moved - one), 3 * sqrt(0.5 / chains))
  expect_gt(abs(moved - all), 3 * sqrt(0.5 / chains))
})

test_that("write_algorithm(): correlated estimates in moves with several proposals", {
  skip_on_cran()
  chains = 8000
  set.seed(4)
  new = function(z) { l = sample(4, 1); z[[l]] = blocks(1, 1, 4, 2)[[1]]; z }
  value = function(z) abs(block_value(z, 1, -5, 4, 2))
  tries = function(kept) mean(replicate(chains,
  {
    z = blocks(4, 1, 4, 2)
    change = if (kept) new else function(z) blocks(4, 1, 4, 2)
    y = list(change(z), change(z))
    v = vapply(y, value, 1)
    chosen = sample(2, 1, prob = v)
    min(1, sum(v) / (value(z) + value(change(y[[chosen]]))))
  }))
  stages = function(kept) mean(replicate(chains,
  {
    # (kept has no part here: every stage has new numbers)
    v = c(value(blocks(4, 1, 4, 2)), value(blocks(4, 1, 4, 2)), value(blocks(4, 1, 4, 2)))
    first = min(1, v[2] / v[1])
    back = min(1, v[2] / v[3])
    # (the steps, on the scale of the proposal, for the density of the first)
    y = rnorm(2)
    first + if (first == 1) 0 else (1 - first) * min(1, v[3] * dnorm(y[1] - y[2]) * (1 - back) / (v[1] * dnorm(y[1]) * (1 - first)))
  }))
  for (case in list(list("multiple_try(norm_rw(beta, 0.000001), tries = 2)", tries, "from the numbers of the chosen try"),
                    list("delayed_rejection(norm_rw(beta, 0.000001), norm_rw(beta, 0.000001))", stages, "is made with new random numbers, independent of all the others")))
  {
    moved = in_new_folder(model("estimate(smc(particles = 4, steps = 2), debias = block_poisson(blocks = 4, mean = 1))", c("algorithm mcmc {", paste0("  move b = ", case[[1]]), "  termination = iterations(1)", "}"), prior = "unif(0, 1)"), function(file)
    {
      all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(beta = 0.8)), results_name = "r"), format = "markdown"), case[[3]])
      suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(beta = 0.8)), chains), number_of_chains = chains, seed = 3, results_name = "r", progress = FALSE))
      o = ilike::load_mcmc_output("r")
      mean(o$Value[o$ParameterName == "beta"] != 0.8)
    })
    expect_lt(abs(moved - case[[2]](TRUE)), 3 * sqrt(0.5 / chains))
    if (grepl("multiple_try", case[[1]]))
      expect_gt(abs(moved - case[[2]](FALSE)), 3 * sqrt(0.5 / chains))
  }
})

test_that("write_algorithm(): the exchange algorithm beside an estimated constant, in MCMC() and as whole replicates enter in SMC()", {
  in_new_folder(model("sav(points = 5, at = 0.5)", c("algorithm mcmc {", "  move b = exchange(norm_rw(beta, 0.5))", "  termination = iterations(5)", "}"), prior = "unif(0, 1)"), function(file)
    all_written(ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(beta = 0.3)), results_name = "r"), format = "markdown"), "in this move $e$ is in its place", "auxiliary variable method"))
  smc = function(schedule, anneal = "false") c("algorithm smc {", "  move b = exchange(norm_rw(beta, 0.5), transform = auto)", "  termination = iterations(3)", paste0("  sequence = data(fraction, ", schedule, ", order = given, anneal = ", anneal, ")"), "  particles = 100", "}")
  sav = "sav(points = 5, at = 0.5, normalise = smc(particles = 100))"
  in_new_folder(model(sav, smc("[0, 0.5, 1]"), prior = "unif(0, 1)", replicates = 2), function(file)
    all_written(ilike::write_algorithm(ilike::SMC(file, results_name = "r"), format = "markdown"), "At every target whole replicates have entered", "The estimate for a replicate is made when it enters"))
  in_new_folder(model(sav, smc("[0, 0.25, 1]"), prior = "unif(0, 1)", replicates = 2), function(file)
    expect_error(ilike::write_algorithm(ilike::SMC(file, results_name = "r")), "adds whole replicates", fixed = TRUE))
})

# --- distributions written as a block ------------------------------------------------------------------

# x_i ~ bern(0.3) with a term for each pair of neighbours in a row of four
base_of = function(x) matrix(ifelse(x == 1, 0.3, 0.7), nrow(x))
chain_term = function(x) rowSums((2 * x[, 1:3, drop = FALSE] - 1) * (2 * x[, 2:4, drop = FALSE] - 1))
block_model = function(normaliser, algorithm, prior = "unif(0.8, 0.8000001)")
  c("data { x = [1, 1, 0, 1] }", "model {", paste0("  beta ~ ", prior), paste0("  x ~ unnormalised(simulate = sweeps(2)", normaliser, ") {"), "    for (i in 1:4) x[i] ~ bern(0.3)",
    "    for (i in 1:3) log += beta * (2 * x[i] - 1) * (2 * x[i + 1] - 1)", "  }", "}", algorithm)
# one sweep with the terms times b
chain_sweep = function(x, b, order = 1:4)
{
  for (i in order)
  {
    near = rowSums(2 * x[, intersect(c(i - 1, i + 1), 1:4), drop = FALSE] - 1)
    x[, i] = as.numeric(runif(nrow(x)) < plogis(2 * b * near + log(0.3 / 0.7)))
  }
  x
}
block_draw = function(n, b, sweeps = 2) { x = matrix(as.numeric(runif(4 * n) < 0.3), n); for (s in seq_len(sweeps)) x = chain_sweep(x, b); x }

test_that("write_algorithm(): the estimates for a distribution that is written as a block", {
  skip_on_cran()
  set.seed(5)
  n = 4000
  drawn = function(normaliser, ...) in_new_folder(block_model(paste0(", normaliser = ", normaliser), c("algorithm is {", paste0("  importance_points = ", n), "}")), function(file)
  {
    all_written(ilike::write_algorithm(ilike::IS(file, results_name = "r"), format = "markdown"), ...)
    log_z = suppressWarnings(ilike::IS(file, results_name = "r", seed = 1))
    o = ilike::load_smc_output("r")
    w = exp(o$LogWeight[o$ParameterName == "beta"])
    observed = rbind(c(1, 1, 0, 1))
    w / sum(w) * n * exp(as.numeric(log_z)) / (exp(0.8 * chain_term(observed)) * prod(base_of(observed)))
  })
  # sav, with 2 sweeps for each draw and 1 bridge
  a = drawn("sav(points = 2, at = 0.1, bridges = 1)", "$2$ sweeps from a draw made by the statements of its block alone", "$g_{x}\\left(u \\mid \\beta\\right)$ is the product of the densities")
  sav = function(sweeps) { x = block_draw(2 * n, 0.8, sweeps); e = exp(-0.35 * chain_term(x)); x = chain_sweep(x, 0.45); rowMeans(matrix(e * exp(-0.35 * chain_term(x)), n)) }
  expect_lt(distance(a, sav(2)), 1.6)
  expect_gt(distance(a, sav(0)), 1.7)
  # an SMC sampler that brings in the terms by a power, with the base distribution fixed
  a = drawn("estimate(smc(particles = 5, steps = 3, resampling = ess(0.7)))", "}\\right)^{1 / 3}$", "p\\left(u \\mid b\\right)^{1 - t / 3}")
  smc = function(steps) 1 / replicate(n,
  {
    x = matrix(as.numeric(runif(20) < 0.3), 5); W = rep(0.2, 5); z = 1
    for (t in seq_len(steps))
    {
      w = exp(0.8 / steps * chain_term(x)); z = z * sum(W * w); W = W * w / sum(W * w)
      if (t == steps) break
      if (1 / sum(W^2) < 0.7 * 5) { x = x[pmin(findInterval((0:4 + runif(5)) / 5, cumsum(W), left.open = TRUE) + 1, 5), ]; W = rep(0.2, 5) }
      x = chain_sweep(x, 0.8 * t / steps)
    }
    z
  })
  expect_lt(distance(a, smc(3)), 1.6)
  expect_gt(distance(a, smc(1)), 1.7)
})

test_that("write_algorithm(): the exchange algorithm for a distribution that is written as a block", {
  skip_on_cran()
  chains = 6000
  one = function(b, b_new)
  {
    x = block_draw(length(b), b_new)
    e = 0.5 * (b - b_new) * chain_term(x)
    # (the bridge: a sweep for each chain at its own value, then one in the reverse order)
    middle = (b + b_new) / 2
    x = chain_sweep(chain_sweep(x, middle), middle, 4:1)
    exp(e + 0.5 * (b - b_new) * chain_term(x))
  }
  in_new_folder(block_model("", c("algorithm mcmc {", "  move b = exchange(norm_rw(beta, 1), bridges = 1)", "  termination = iterations(1)", "}"), prior = "norm(0, 2)"), function(file)
  {
    text = ilike::write_algorithm(ilike::MCMC(file, initial_values = list(list(beta = 0.8)), results_name = "r"), format = "markdown")
    all_written(text, "by a sweep and then a sweep in the reverse order", "have to be divided by $Z_{x}\\left(\\beta\\right)$")
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(beta = 0.8)), chains), number_of_chains = chains, seed = 3, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    seen = o$Value[o$ParameterName == "beta"]
    set.seed(6)
    new = rnorm(4 * chains, 0.8)
    observed = chain_term(rbind(c(1, 1, 0, 1)))
    R = dnorm(new, 0, 2) / dnorm(0.8, 0, 2) * exp((new - 0.8) * observed) * one(rep(0.8, 4 * chains), new)
    made = ifelse(runif(4 * chains) < R, new, 0.8)
    expect_equal(mean(seen != 0.8), mean(made != 0.8), tolerance = 0.05)
    expect_gt(ks.test(seen[seen != 0.8], made[made != 0.8])$p.value, 1e-3)
  })
})

# write_algorithm() for estimates whose random numbers are kept from one to the next (correlated = ...) or are
# quasi-random points (random_numbers = rqmc), of pf(), enkf() and is(): the steps in the text are simulated here in
# R, and the estimates, or many chains from one point, have to have the same distribution.

draws_y = c(0.9, 0.2, -0.6, 0.4)
draws_folder = function(lines, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  # x_1 ~ N(0, 1), x_t = a x_{t - 1} + N(0, 0.5), y_t ~ N(x_t, 0.4^2)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::A, covariance = cpp::Q)", "  factor obs = linear_gaussian(y, x, matrix = cpp::H, covariance = cpp::V)",
               "  time = ssm(i, 0, 3, t, 0, dt, 1, 1)", "}", "cpp {", "arma::mat A(const Parameters &parameters) { arma::mat m(1, 1); m(0, 0) = parameters[\"a\"][0]; return m; }",
               "arma::mat Q() { arma::mat m(1, 1); m(0, 0) = 0.5; return m; }", "arma::mat H() { arma::mat m(1, 1); m(0, 0) = 1.0; return m; }",
               "arma::mat V() { arma::mat m(1, 1); m(0, 0) = 0.16; return m; }", "}"), "inner.ilike")
  writeLines(lines, "outer.ilike")
  suppressMessages(body("outer.ilike"))
}
draws_file = function(factor, prior = "unif(0, 1)", section = "seed = 1")
  c('import "inner.ilike" as inner', paste0("data { y = [", paste(draws_y, collapse = ", "), "] }"), "model {", paste0("  a ~ ", prior), paste0("  factor f = ", factor), "}", "algorithm g {", paste0("  ", section), "}")
draws_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
log_mean = function(v) max(v) + log(mean(exp(v - max(v))))

# the first P points of the Sobol' sequence in one or two dimensions, randomised (one row for each point)
sobol = function(P, d, shift = FALSE)
{
  m = max(1, ceiling(log2(P)))
  index = sapply(seq_len(m) - 1, function(b) (0:(P - 1)) %/% 2^b %% 2)
  index = matrix(index, P)
  # digit l of the second coordinate: the direction numbers have rows of Pascal's triangle modulo 2
  digits = list(index, sapply(seq_len(m), function(l) { v = 0; for (k in l:m) v = v + choose(k - 1, l - 1) * index[, k]; v %% 2 }))
  sapply(seq_len(d), function(j)
  {
    x = matrix(digits[[j]], P)
    out = numeric(P)
    before = rep(0, P)
    for (l in seq_len(m))
    {
      flips = if (shift) rep(rbinom(1, 1, 0.5), 2^(l - 1)) else rbinom(2^(l - 1), 1, 0.5)
      out = out + (x[, l] + flips[before + 1]) %% 2 / 2^l
      before = 2 * before + x[, l]
    }
    out + (if (shift) runif(1) else runif(P)) / 2^m
  })
}

# the filter with sorted resampling: z (P numbers for each step) and, for each step but the last, its increasing v
sorted_filter = function(a, z, v)
{
  P = nrow(z)
  X = z[, 1]
  Z = 0
  for (t in seq_along(draws_y))
  {
    w = dnorm(draws_y[t], X, 0.4, log = TRUE)
    Z = Z + log_mean(w)
    if (t == length(draws_y)) return(Z)
    s = order(X)
    W = cumsum(exp(w - max(w))[s]) / sum(exp(w - max(w)))
    X = a * X[s[pmin(P, findInterval(v[, t], W, left.open = TRUE) + 1)]] + sqrt(0.5) * z[, t + 1]
  }
}
kept_filter = function(a, u, P)
{
  v = sapply(1:3, function(t) (seq_len(P) - 1 + pnorm(u[4 * P + t])) / P)
  sorted_filter(a, matrix(u[seq_len(4 * P)], P), v)
}
quasi_filter = function(a, P, shift)
{
  z = matrix(0, P, 4)
  v = matrix(0, P, 3)
  z[, 1] = qnorm(sobol(P, 1, shift))
  for (t in 1:3)
  {
    u = sobol(P, 2, shift)
    u = u[order(u[, 1]), ]
    v[, t] = u[, 1]
    z[, t + 1] = qnorm(u[, 2])
  }
  sorted_filter(a, z, v)
}
# the ensemble filter: z and e (N numbers for each step), the noise e for the stochastic update only
ensemble_filter = function(a, z, e = NULL)
{
  X = z[, 1]
  L = 0
  for (t in seq_along(draws_y))
  {
    if (t > 1) X = a * X + sqrt(0.5) * z[, t]
    S = var(X) + 0.16
    L = L + dnorm(draws_y[t], mean(X), sqrt(S), log = TRUE)
    K = var(X) / S
    X = if (is.null(e)) mean(X) + K * (draws_y[t] - mean(X)) + (1 - var(X) / sqrt(S) / (sqrt(S) + 0.4)) * (X - mean(X)) else X + K * (draws_y[t] - X - 0.4 * e[, t])
  }
  L
}
quasi_ensemble = function(a, N, shift, noise)
{
  z = e = matrix(0, N, 4)
  for (t in 1:4) { u = qnorm(sobol(N, 2, shift))[sample(N), ]; z[, t] = u[, 1]; e[, t] = u[, 2] }
  ensemble_filter(a, z, if (noise) e)
}

# the log estimates of an IS() run
is_estimates = function(file, expected, n = 6000)
{
  draws_written(ilike::write_algorithm(IS(file, number_of_importance_points = n), format = "markdown"), expected)
  ilike::IS(file, number_of_importance_points = n, seed = 2, results_name = "r", progress = FALSE)
  o = ilike::load_smc_output("r")
  o = o[o$ParameterName == o$ParameterName[1] & o$Dimension == 1, ]
  o$LogWeight + o$NormalisingConstant[1] + log(nrow(o))
}
same_law = function(seen, simulated)
{
  expect_gt(suppressWarnings(ks.test(seen, simulated))$p.value, 1e-3)
}

test_that("pf and enkf with quasi-random points: the distribution of the estimates", {
  skip_on_cran()
  set.seed(5)
  sizes = "the first $P$ points of the Sobol' sequence"
  members = "The points are given to the members in a uniformly random order"
  cases = list(list("pf(inner, particles = 8, random_numbers = rqmc)", function() quasi_filter(0.7, 8, FALSE), c("sequential quasi-Monte Carlo", sizes, "nested uniform scrambling")),
               list("pf(inner, particles = 6, random_numbers = rqmc(scramble = shift))", function() quasi_filter(0.7, 6, TRUE), "a random digital shift"),
               list("enkf(inner, 8, stochastic, random_numbers = rqmc)", function() quasi_ensemble(0.7, 8, FALSE, TRUE), c(members, "and then the noise in its update")),
               list("enkf(inner, 5, sqrt, random_numbers = rqmc(scramble = shift))", function() quasi_ensemble(0.7, 5, TRUE, FALSE), members))
  for (case in cases)
    draws_folder(draws_file(case[[1]], "unif(0.69999, 0.70001)"), function(file) same_law(is_estimates(file, case[[3]]), replicate(6000, case[[2]]())))
})

test_that("is with quasi-random points: the distribution of the estimates, whole and by element", {
  skip_on_cran()
  set.seed(6)
  for (case in list(list("", 1, FALSE), list(", by = element", 2, TRUE)))
    draws_folder(c("data { y = [0.4, 1.9] }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:2) u[i] ~ norm(mu, 1)", "  for (i in 1:2) y[i] ~ norm(u[i], 0.5)",
                   paste0("  integrate u with is(points = 4, random_numbers = rqmc", case[[1]], ")"), "}", "algorithm g { seed = 1 }"), function(file)
    {
      seen = is_estimates(file, c("with the quasi-random point $n$, below", "the first $4$ points of the Sobol' sequence"))
      simulated = replicate(6000, { g = matrix(dnorm(c(0.4, 1.9), t(rnorm(1) + qnorm(sobol(4, 2))), 0.5, log = TRUE), 2); if (case[[3]]) log_mean(g[1, ]) + log_mean(g[2, ]) else log_mean(colSums(g)) })
      same_law(seen, simulated)
    })
})

# many chains from one point: the first parameter after each use of a random walk with steps of standard deviation sd
draws_chains = function(file, start, uses, expected, chains = 6000)
{
  draws_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), "The estimates are correlated", expected)
  suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = 3, results_name = "r", progress = FALSE))
  o = ilike::load_mcmc_output("r")
  matrix(o$Value[order(o$Iteration, o$Chain)], chains)
}
walk_chains = function(estimate, new, change, log_prior, start, sd, uses, chains = 6000)
  t(replicate(chains, {
    x = start
    u = new()
    l = estimate(x, u)
    out = numeric(uses)
    for (n in seq_len(uses))
    {
      y = x + sd * rnorm(1)
      v = change(u)
      k = if (is.finite(log_prior(y))) estimate(y, v) else -Inf
      if (log(runif(1)) < k + log_prior(y) - l - log_prior(x)) { x = y; u = v; l = k }
      out[n] = x
    }
    out
  }))
# the values, and how many of the uses changed them (which is what the correlation changes most)
same_chains = function(seen, simulated, start)
{
  moves = function(x) rowSums(cbind(x[, 1] != start, x[, -1] != x[, -ncol(x)]))
  both = cbind(tabulate(moves(seen) + 1, ncol(seen) + 1), tabulate(moves(simulated) + 1, ncol(seen) + 1))
  expect_gt(suppressWarnings(chisq.test(both[rowSums(both) > 20, ]))$p.value, 1e-3)
  same_law(seen[, ncol(seen)], simulated[, ncol(seen)])
}

test_that("correlated estimates by pf and enkf: chains from one point", {
  skip_on_cran()
  set.seed(7)
  uses = 6
  prior = function(a) if ((a > 0) && (a < 1)) 0 else -Inf
  step = function(s) function(u) sqrt(1 - s^2) * u + s * rnorm(length(u))
  members = function(r, N) function(u) { j = sample(N, r); u[j, ] = rnorm(r * ncol(u)); u }
  with_noise = function(a, u) ensemble_filter(a, u[, 1:4], u[, 5:8])
  cases = list(list("pf(inner, particles = 3, correlated = crank_nicolson(sd = 0.3))", function(a, u) kept_filter(a, u, 3), function() rnorm(15), step(0.3), c("\\sqrt{1 - s^{2}} \\, z", "$s$: $0.3$", "The resampling is systematic")),
               list("enkf(inner, 4, stochastic, correlated = crank_nicolson(sd = 0.3))", with_noise, function() matrix(rnorm(32), 4), step(0.3), "\\sqrt{1 - s^{2}} \\, z"),
               list("enkf(inner, 4, sqrt, correlated = true)", ensemble_filter, function() matrix(rnorm(16), 4), members(1, 4), "one member $j$ is chosen uniformly"),
               list("enkf(inner, 4, stochastic, correlated = true, refresh = 2)", with_noise, function() matrix(rnorm(32), 4), members(2, 4), "$2$ different members $j$"))
  for (case in cases)
    draws_folder(draws_file(case[[1]], section = c("move m = metropolis(norm_rw(a, 0.15))", paste0("termination = iterations(", uses, ")"))), function(file)
      same_chains(draws_chains(file, list(a = 0.5), uses, case[[5]]), walk_chains(case[[2]], case[[3]], case[[4]], prior, 0.5, 0.15, uses), 0.5))
})

test_that("correlated estimates by is, in blocks of the elements: chains from one point", {
  skip_on_cran()
  set.seed(8)
  y = c(0.4, 1.9, -0.8, 1.2, 0.1)
  estimate = function(mu, u) sum(apply(dnorm(y, mu + u, 0.3, log = TRUE), 1, log_mean))
  change = function(u) { rows = which(floor((0:4) * 2 / 5) == sample(0:1, 1)); u[rows, ] = rnorm(length(rows) * ncol(u)); u }
  draws_folder(c("data { y = [0.4, 1.9, -0.8, 1.2, 0.1] }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:5) u[i] ~ norm(mu, 1)", "  for (i in 1:5) y[i] ~ norm(u[i], 0.3)", "  integrate u with is(points = 3, by = element, correlated = blocks(2))", "}",
                 "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.2))", "  termination = iterations(6)", "}"), function(file)
    same_chains(draws_chains(file, list(mu = 0.5), 6, c("\\left\\lfloor \\left(j - 1\\right) 2 / T \\right\\rfloor + 1", "one of the $2$ blocks is chosen uniformly")),
                walk_chains(estimate, function() matrix(rnorm(15), 5), change, function(m) dnorm(m, log = TRUE), 0.5, 0.2, 6), 0.5))
})

test_that("random numbers of estimates: what is not written is listed, and what stops the run stops the text", {
  walk = c("move m = metropolis(norm_rw(a, 0.15))", "termination = iterations(3)")
  cn = "pf(inner, particles = 5, correlated = crank_nicolson(sd = 0.3))"
  draws_folder(draws_file(cn, section = c("move m = multiple_try(norm_rw(a, 0.15), tries = 3)", walk[2])), function(file)
  {
    text = ilike::write_algorithm(MCMC(file), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "from the numbers of the chosen try", fixed = TRUE)
  })
  draws_folder(draws_file(cn, section = c(walk[1], "sequence = data(f, [0, 0.25, 0.5, 0.75, 1])")), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "one at a time")
    expect_error(ilike::SMC(file, number_of_particles = 10, results_name = "r"), "one at a time")
  })
  draws_folder(draws_file(cn, section = c(walk[1], "sequence = annealing(p, [0, 0.5, 1])")), function(file)
    draws_written(ilike::write_algorithm(SMC(file, number_of_particles = 10), format = "markdown"), "At the first $X$ of each particle they are new.", "is copied with its numbers"))
})

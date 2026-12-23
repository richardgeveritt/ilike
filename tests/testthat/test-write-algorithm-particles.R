# write_algorithm() for conditional_smc, conditional_is, sample_path and pimh, alone and in pairs of chains: the
# steps in the text are simulated here in R, and many chains from one point are compared with that.

latent_y = c(0.5, 1.0, 0.2, -0.3, 0.8)
latent_import = paste0('import "', system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), '" as inner')
latent_data = paste0("data { y = [", paste(latent_y, collapse = ", "), "] }")
# x_1 ~ N(0, 1), x_t = a x_{t - 1} + N(0, 0.5), y_t ~ N(x_t, 1)
path_file = function(factor, section)
  c(latent_import, latent_data, "model {", "  a ~ unif(0, 1)", paste0("  factor latent = ", factor), "}", "algorithm g {", paste0("  ", section), "}")
statement_file = function(section)
  c(latent_data, "model {", "  a ~ unif(0, 1)", "  x[1] ~ norm(0, 1)", "  for (t in 2:5) x[t] ~ norm(a * x[t - 1], sqrt(0.5))", "  for (t in 1:5) y[t] ~ norm(x[t], 1)", "}", "algorithm g {", paste0("  ", section), "}")
in_latent_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
is_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# many chains from one point: a matrix for each variable named, one row a chain, after each use
many_chains = function(lines, start, uses, expected, chains = 2000, seed = 1)
  in_latent_folder(c(lines[-length(lines)], paste0("  termination = iterations(", uses, ")"), "}"), function(file)
  {
    is_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), expected)
    expect_length(list.files(), 0)
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = seed, results_name = "r"))
    o = ilike::load_mcmc_output("r")
    o = o[order(o$ParameterName, o$Dimension, o$Iteration, o$Chain), ]
    lapply(split(o, o$ParameterName), function(p) array(p$Value, c(chains, uses, max(p$Dimension))))
  })
expect_same_draws = function(seen, simulated)
{
  expect_equal(dim(seen), dim(simulated))
  for (n in seq_len(dim(seen)[2]))
    for (j in seq_len(dim(seen)[3]))
      expect_gt(suppressWarnings(ks.test(seen[, n, j], simulated[, n, j]))$p.value, 1e-4)
}

pick = function(p) sample.int(length(p), 1, prob = p)
smallest = function(W, points) pmin(findInterval(points, cumsum(W), left.open = TRUE) + 1, length(W))
# A_1 = 1 and the others given that, by each scheme
conditional_ancestors = function(W, scheme)
{
  P = length(W)
  if (scheme == "multinomial")
    return(c(1, sample.int(P, P - 1, TRUE, W)))
  c = P * W[1]
  b = floor(c)
  r = c - b
  if (scheme == "residual")
  {
    fixed = rep(seq_len(P), floor(P * W))
    of_the_fixed = runif(1) < b / c
    drawn = P - length(fixed) - !of_the_fixed
    rest = if (of_the_fixed) fixed[-match(1, fixed)] else fixed
    return(c(1, rest, if (drawn > 0) sample.int(P, drawn, TRUE, P * W - floor(P * W))))
  }
  V = if (c <= 1) runif(1, 0, c) else if (runif(1) < r * (b + 1) / c) runif(1, 0, r) else runif(1, r, 1)
  U = if (scheme == "systematic") rep(V, P) else replace(runif(P), if (c <= 1) 1 else b + 1, V)
  A = smallest(W, (seq_len(P) - 1 + U) / P)
  first = sample.int(max(1, sum(A == 1)), 1)
  c(A[first:P], A[seq_len(first - 1)])
}
stratified = function(W) smallest(W, (seq_along(W) - 1 + runif(length(W))) / length(W))
# a run of the filter, conditional on a path if one is given: its particles, weights, ancestors and estimate
filter_run = function(P, a = 0.7, reference = NULL, scheme = "stratified", ancestor_sampling = FALSE)
{
  X = W = A = matrix(0, 5, P)
  x = rnorm(P)
  w = rep(1 / P, P)
  Z = 1
  for (t in 1:5)
  {
    if (!is.null(reference)) x[1] = reference[t]
    v = w * dnorm(latent_y[t], x, 1)
    Z = Z * sum(v)
    w = v / sum(v)
    X[t, ] = x
    W[t, ] = w
    if (t == 5) break
    A[t, ] = if (is.null(reference)) stratified(w) else conditional_ancestors(w, scheme)
    if (ancestor_sampling) A[t, 1] = pick(w * dnorm(reference[t + 1], a * x, sqrt(0.5)))
    x = rnorm(P, a * x[A[t, ]], sqrt(0.5))
    w = rep(1 / P, P)
  }
  list(X = X, W = W, A = A, Z = Z)
}
path_of = function(run, backward = FALSE, a = 0.7)
{
  k = pick(run$W[5, ])
  x = numeric(5)
  x[5] = run$X[5, k]
  for (t in 4:1)
  {
    k = if (backward) pick(run$W[t, ] * dnorm(x[t + 1], a * run$X[t, ], sqrt(0.5))) else run$A[t, k]
    x[t] = run$X[t, k]
  }
  x
}

test_that("conditional_smc on a path: each way to draw it, and each scheme", {
  skip_on_cran()
  start = c(1.5, -1, 0.5, 1, -1.5)
  cases = list(list("path = ancestral", FALSE, "stratified", FALSE, "A_{t, k_{t + 1}}"), list("path = backward, resampling_scheme = systematic", TRUE, "systematic", FALSE, "(backward sampling)"),
               list("path = ancestral, resampling_scheme = residual", FALSE, "residual", FALSE, "conditional residual resampling"), list("path = ancestral, resampling_scheme = multinomial", FALSE, "multinomial", FALSE, "are independent draws"),
               list("path = ancestor_sampling", FALSE, "multinomial", TRUE, "(ancestor sampling)"))
  for (case in cases)
  {
    seen = many_chains(path_file("ssm(inner, path = x)", paste0("move s = conditional_smc(x, particles = 4, ", case[[1]], ")")), list(a = 0.7, x = matrix(start, 5, 1)), 1,
                       c(case[[5]], "with $P = 4$ particles", "f_{\\mathrm{latent}}\\left(X\\right) &= p\\left(x_{1}\\right)", "## The particle filter for $x$"))$x
    set.seed(2)
    simulated = t(replicate(2000, path_of(filter_run(4, reference = start, scheme = case[[3]], ancestor_sampling = case[[4]]), case[[2]])))
    expect_same_draws(seen, array(simulated, c(2000, 1, 5)))
    # how often each step keeps the state of the path
    kept = colMeans(sweep(matrix(seen, 2000), 2, start, "==")) - colMeans(sweep(simulated, 2, start, "=="))
    expect_lt(max(abs(kept)), 4 * sqrt(0.5 / 2000))
  }
  # the same path written as statements
  seen = many_chains(statement_file("move s = conditional_smc(x, particles = 4)"), list(a = 0.7, x = start), 1, c("given by the statement for its first element", "$P = 4$ particles"))$x
  set.seed(3)
  expect_same_draws(seen, array(t(replicate(2000, path_of(filter_run(4, reference = start)))), c(2000, 1, 5)))
})

test_that("on the run of a filter: pimh, sample_path and conditional_smc", {
  skip_on_cran()
  start = list(a = 0.7, x = matrix(0, 5, 1))
  factor = "pf(inner, particles = 5, path = x)"
  seen = many_chains(path_file(factor, "move p = pimh(x)"), start, 2, c("a whole new run of the filter is proposed", "\\min\\left\\{1, \\hat{Z}' / \\hat{Z}\\right\\}"))$x
  set.seed(4)
  simulated = aperm(replicate(2000, { run = filter_run(5); x = rep(0, 5); sapply(1:2, function(n) { new = filter_run(5); if (runif(1) < new$Z / run$Z) { run <<- new; x <<- path_of(new) }; x }) }), c(3, 2, 1))
  expect_same_draws(seen, simulated)
  kept = colMeans(seen[, , 1] == cbind(0, seen[, 1, 1])) - colMeans(simulated[, , 1] == cbind(0, simulated[, 1, 1]))
  expect_lt(max(abs(kept)), 4 * sqrt(0.5 / 2000))
  seen = many_chains(path_file(factor, "move s = sample_path(x, path = backward)"), start, 1, "which is not run again")$x
  set.seed(5)
  expect_same_draws(seen, array(t(replicate(2000, path_of(filter_run(5), TRUE))), c(2000, 1, 5)))
  # the second use is on the run that the first one made
  seen = many_chains(path_file(factor, "move s = conditional_smc(x)"), start, 2, c("Draw a path $\\bar{x}$ from the filter run", "and its $\\hat{Z}$ is the new value of"))$x
  set.seed(6)
  simulated = aperm(replicate(2000, { run = filter_run(5); sapply(1:2, function(n) { run <<- filter_run(5, reference = path_of(run)); path_of(run) }) }), c(3, 2, 1))
  expect_same_draws(seen, simulated)
  kept = mean(seen[, 1, 1] == seen[, 2, 1]) - mean(simulated[, 1, 1] == simulated[, 2, 1])
  expect_lt(abs(kept), 4 * sqrt(0.5 / 2000))
})

# th ~ N(0, 1), u[t] ~ N(th, 1), y[t] ~ N(u[t], 0.5)
u_file = function(section)
  c("data { z = [1.1, 2.3] }", "model {", "  th ~ norm(0, 1)", "  for (t in 1:2) u[t] ~ norm(th, 1)", "  for (t in 1:2) z[t] ~ norm(u[t], 0.5)", "}", "algorithm g {", paste0("  ", section), "}")
u_log = function(u) colSums(dnorm(u, c(1.1, 2.3), 0.5, log = TRUE))

test_that("conditional_is, as a block and by element", {
  skip_on_cran()
  start = list(th = 0.4, u = c(-0.5, 0.2))
  for (element in c(FALSE, TRUE))
  {
    seen = many_chains(u_file(paste0("move c = conditional_is(u, points = 4, by = ", if (element) "element" else "block", ")")), start, 1, c("with 4 points", if (element) "For each element $e$ of $u$"))$u
    set.seed(7)
    simulated = t(replicate(2000, {
      v = cbind(start$u, matrix(rnorm(6, 0.4), 2))
      if (element) sapply(1:2, function(e) v[e, pick(dnorm(c(1.1, 2.3)[e], v[e, ], 0.5))]) else v[, pick(exp(u_log(v)))]
    }))
    expect_same_draws(seen, array(simulated, c(2000, 1, 2)))
    expect_lt(max(abs(colMeans(sweep(matrix(seen, 2000), 2, start$u, "==")) - colMeans(sweep(simulated, 2, start$u, "==")))), 4 * sqrt(0.5 / 2000))
  }
})

test_that("conditional_smc on a variable of the model, with its reference made backwards", {
  skip_on_cran()
  start = list(th = 0.4, u = c(-0.5, 0.2))
  log_target = function(u, l) colSums(dnorm(u, 0.4, 1, log = TRUE)) + l * u_log(u)
  walk = function(u, l) { v = u + rnorm(2, 0, 0.6); if (log(runif(1)) < log_target(cbind(v), l) - log_target(cbind(u), l)) v else u }
  for (listed in c(FALSE, TRUE))
  {
    powers = if (listed) c(0, 0.1, 1) else c(0, 1, 2, 3) / 3
    seen = many_chains(u_file(c(paste0("move s = conditional_smc(u, particles = 4, kernel = g, sweeps = 2, ", if (listed) "sequence = annealing([0, 0.1, 1])" else "bridges = 2", ")"), "move g = metropolis(norm_rw(u, 0.6))")), start, 1,
                       c("The kernel $M_{k}$ is 2 uses of move 2, with", if (listed) "\\left(0, 0.1, 1\\right)" else "\\lambda_{k} = k / 3"))$u
    set.seed(8)
    simulated = t(replicate(2000, {
      last = length(powers) - 2
      M = function(u, k) walk(walk(u, powers[k + 1]), powers[k + 1])
      bar = list()
      bar[[last + 1]] = start$u
      for (k in last:1) bar[[k]] = M(bar[[k + 1]], k)
      X = cbind(bar[[1]], matrix(rnorm(6, 0.4), 2))
      W = rep(1 / 4, 4)
      weigh = function(k) { w = W * exp(log_target(X, powers[k + 1]) - log_target(X, powers[k])); w / sum(w) }
      for (k in 1:last)
      {
        W = weigh(k)
        X = X[, conditional_ancestors(W, "stratified")]
        W = rep(1 / 4, 4)
        for (i in 2:4) X[, i] = M(X[, i], k)
        X[, 1] = bar[[k + 1]]
      }
      # (move 2 runs after it in the sweep, on the model's own target)
      walk(X[, pick(weigh(last + 1))], 1)
    }))
    expect_same_draws(seen, array(simulated, c(2000, 1, 2)))
  }
})

test_that("a chain started without its path: drawn by the filter", {
  skip_on_cran()
  in_latent_folder(path_file("ssm(inner, path = x, particles = 3)", c("move m = metropolis(norm_rw(a, 0.000001))", "termination = iterations(1)")), function(file)
  {
    is_written(ilike::write_algorithm(MCMC(file, initial_values = list(list(a = 0.7))), format = "markdown"), "Then draw $x$ from a run of its particle filter, with 3 particles")
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(a = 0.7)), 2000), number_of_chains = 2000, seed = 1, results_name = "r"))
    o = ilike::load_mcmc_output("r")
    o = o[o$ParameterName == "x", ]
    set.seed(9)
    expect_same_draws(array(o$Value[order(o$Dimension, o$Chain)], c(2000, 1, 5)), array(t(replicate(2000, path_of(filter_run(3)))), c(2000, 1, 5)))
  })
})

test_that("IS() and SMC() with a path that they draw: its run's estimate is in the first weight", {
  skip_on_cran()
  lines = function(factor, section)
    c(latent_import, sub(" }", "; z = 0.9 }", latent_data, fixed = TRUE), "model {", "  a ~ unif(0, 1)", paste0("  factor latent = ", factor), "  z ~ norm(a, 0.4)", "}", "algorithm g {", paste0("  ", section), "}")
  # the points of a generation, with their weights on the scale of the evidence
  points_of = function(o, previous = 0)
  {
    a = o[o$ParameterName == "a", ]
    x = o[o$ParameterName == "x", ]
    list(a = a$Value[order(a$Particle)], log_w = (a$LogWeight + a$NormalisingConstant[1] - previous + log(nrow(a)))[order(a$Particle)], last = x$Value[x$Dimension == 5][order(x$Particle[x$Dimension == 5])])
  }
  set.seed(13)
  simulated = t(replicate(4000, { a = runif(1); run = filter_run(3, a); c(log(run$Z) + c(1, 0.5) * dnorm(0.9, a, 0.4, log = TRUE), path_of(run)[5]) }))
  for (factor in c("ssm(inner, path = x, particles = 3)", "pf(inner, particles = 3, path = x)"))
    in_latent_folder(lines(factor, "seed = 1"), function(file)
    {
      ssm = startsWith(factor, "ssm")
      is_written(ilike::write_algorithm(IS(file, number_of_importance_points = 3000), format = "markdown"), if (ssm) c("then draw its $x$ from a run of the particle filter for $x$", "with $3$ particles", "w_{i} &= \\hat{z}_{i} \\, f_{\\mathrm{z}}\\left(X_{i}\\right)", "It is in the weight in place of", "## The particle filter for $x$")
                 else c("then draw its $x$ from the particles of the filter", "= f_{\\mathrm{latent}}\\left(X_{i}\\right) \\, f_{\\mathrm{z}}"))
      ilike::IS(file, number_of_importance_points = 3000, seed = 1, results_name = "r", progress = FALSE)
      p = points_of(ilike::load_smc_output("r"))
      expect_gt(suppressWarnings(ks.test(p$log_w, simulated[, 1]))$p.value, 1e-4)
      expect_gt(suppressWarnings(ks.test(p$last, simulated[, 3]))$p.value, 1e-4)
    })
  section = c("move m = metropolis(norm_rw(a, 0.2))", "move s = conditional_smc(x, particles = 3)", "sequence = annealing(power, [0, 0.5, 1], factors = [z])")
  in_latent_folder(lines("ssm(inner, path = x, particles = 3)", section), function(file)
  {
    is_written(ilike::write_algorithm(SMC(file, number_of_particles = 3000), format = "markdown"), "In the first reweighting, $w_{i}$ has it in place of $f_{\\mathrm{latent}}\\left(X_{i}\\right)$")
    ilike::SMC(file, number_of_particles = 3000, seed = 1, results_name = "r", progress = FALSE)
    o = ilike::load_smc_output("r")
    p = points_of(o[o$Target == 1, ])
    expect_gt(suppressWarnings(ks.test(p$log_w, simulated[, 2]))$p.value, 1e-4)
  })
  # where the engine stops, so does the text
  in_latent_folder(lines("ssm(inner, path = x, particles = 3)", sub(", factors = [z]", "", section, fixed = TRUE)), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "raises to powers")
    expect_error(ilike::SMC(file, number_of_particles = 10, seed = 1, progress = FALSE), "is annealed")
  })
})

# --- pairs of chains ---------------------------------------------------------------------

# the second chain's index, coupled maximally with the first chain's k
coupled_index = function(k, p, q)
  if (runif(1) < q[k] / p[k]) k else pick(pmax(0, q - p))
meeting_times = function(lines, start, expected, pairs = 1500)
  in_latent_folder(lines, function(file)
  {
    is_written(ilike::write_algorithm(unbiased_MCMC(file, initial_values = list(start)), format = "markdown"), "Coupling of the two chains", expected)
    r = suppressWarnings(ilike::unbiased_MCMC(file, initial_values = list(start), pairs = pairs, burn_in = 0, length = 0, lag = 1, seed = 3, results_name = "u"))
    o = suppressWarnings(ilike::load_unbiased_mcmc_output("u", nonzero = FALSE))
    # (the last time of the first chain is when they met)
    as.numeric(tapply(o$Time[o$Chain == "X"], o$Pair[o$Chain == "X"], max))
  })
expect_same_meetings = function(seen, simulated)
{
  for (t in 1:4)
    expect_lt(abs(mean(seen <= t) - mean(simulated <= t)), 4 * sqrt(0.5 / length(seen)))
  expect_gt(var(seen), 0)
}

test_that("pairs of chains: how soon they meet", {
  skip_on_cran()
  # conditional_is: the same new points in both chains, and one coupled choice
  start = list(th = 0.4, u = c(-0.5, 0.2))
  seen = meeting_times(u_file("move c = conditional_is(u, points = 3)"), start, c("The new points are the same when the other parameters are", "\\max\\left\\{0, q_{j} - p_{j}\\right\\}"))
  set.seed(10)
  chance = function(v) { w = exp(u_log(v)); w / sum(w) }
  one = function(u) { v = cbind(u, matrix(rnorm(4, 0.4), 2)); v[, pick(chance(v))] }
  simulated = replicate(4000, {
    x = one(start$u); y = start$u; t = 1
    while (any(x != y)) { new = matrix(rnorm(4, 0.4), 2); v = cbind(x, new); w = cbind(y, new); k = pick(chance(v)); l = coupled_index(k, chance(v), chance(w)); x = v[, k]; y = w[, l]; t = t + 1 }
    t
  })
  expect_same_meetings(seen, simulated)
  # pimh: the same run proposed to both, and one uniform number
  start = list(a = 0.7, x = matrix(0, 5, 1))
  seen = meeting_times(path_file("pf(inner, particles = 5, path = x)", "move p = pimh(x)"), start, "they have met")
  set.seed(11)
  simulated = replicate(4000, {
    zx = filter_run(5)$Z; zy = filter_run(5)$Z; x = y = 0
    new = filter_run(5)$Z; if (runif(1) < new / zx) { zx = new; x = 1 }
    t = 1
    while (!(x == y && zx == zy)) { new = filter_run(5)$Z; a = runif(1); t = t + 1; if (a < new / zx) { zx = new; x = t }; if (a < new / zy) { zy = new; y = t } }
    t
  })
  expect_same_meetings(seen, simulated)
  # conditional_smc: common numbers in the filters, and coupled indices
  start = list(a = 0.7, x = matrix(c(1.5, -1, 0.5, 1, -1.5), 5, 1))
  seen = meeting_times(path_file("ssm(inner, path = x)", "move s = conditional_smc(x, particles = 6, path = backward, resampling_scheme = multinomial)"), start, c("each $k_{t}$ of the backward sampling", "each of $A_{2}, \\ldots, A_{P}$ is coupled maximally"))
  set.seed(12)
  pair = function(rx, ry)
  {
    P = 6
    X = Y = V = W = matrix(0, 5, P)
    x = y = rnorm(P)
    for (t in 1:5)
    {
      x[1] = rx[t]; y[1] = ry[t]
      v = dnorm(latent_y[t], x, 1); v = v / sum(v)
      w = dnorm(latent_y[t], y, 1); w = w / sum(w)
      X[t, ] = x; Y[t, ] = y; V[t, ] = v; W[t, ] = w
      if (t == 5) break
      A = c(1, sample.int(P, P - 1, TRUE, v))
      B = c(1, vapply(A[-1], coupled_index, 1, p = v, q = w))
      e = rnorm(P, 0, sqrt(0.5))
      x = 0.7 * x[A] + e
      y = 0.7 * y[B] + e
    }
    k = pick(V[5, ]); l = coupled_index(k, V[5, ], W[5, ])
    rx[5] = X[5, k]; ry[5] = Y[5, l]
    for (t in 4:1)
    {
      p = V[t, ] * dnorm(rx[t + 1], 0.7 * X[t, ], sqrt(0.5)); p = p / sum(p)
      q = W[t, ] * dnorm(ry[t + 1], 0.7 * Y[t, ], sqrt(0.5)); q = q / sum(q)
      k = pick(p); l = coupled_index(k, p, q)
      rx[t] = X[t, k]; ry[t] = Y[t, l]
    }
    list(rx, ry)
  }
  simulated = replicate(3000, {
    y = as.numeric(start$x)
    x = path_of(filter_run(6, reference = y, scheme = "multinomial"), TRUE)
    t = 1
    while (any(x != y)) { new = pair(x, y); x = new[[1]]; y = new[[2]]; t = t + 1 }
    t
  })
  expect_same_meetings(seen, simulated)
})

test_that("what is not written out is listed, what stops the run stops the text, and the LaTeX compiles", {
  skip_on_cran()
  written = function(lines, ...) in_latent_folder(lines, function(file) ilike::write_algorithm(MCMC(file, initial_values = list(...)), standalone = TRUE))
  start = list(a = 0.7, x = matrix(0, 5, 1))
  expect_equal(attr(written(u_file(c("move s = conditional_smc(u, particles = 4, bridges = 1, kernel = g, waste_free = 2)", "move g = metropolis(norm_rw(u, 0.6))")), list(th = 0, u = c(0, 0))), "not_described"), "move 1")
  expect_error(written(path_file("pf(inner, particles = 5, path = x)", "move s = conditional_smc(x, particles = 9)"), start), "with the factor's number of particles")
  skip_if(Sys.which("pdflatex") == "")
  texts = list(written(path_file("ssm(inner, path = x)", c("move s = conditional_smc(x, particles = 5, path = ancestor_sampling)", "move r = conditional_smc(x, particles = 9, path = backward)")), start),
               written(path_file("pf(inner, particles = 5, path = x)", c("move s = conditional_smc(x)", "move p = pimh(x)", "move q = sample_path(x)")), start),
               written(statement_file(c("move s = conditional_smc(x, particles = 5)", "move m = metropolis(norm_rw(a, 0.1))"))),
               written(u_file(c("move s = conditional_smc(u, particles = 4, bridges = 3, kernel = [g, h])", "move g = metropolis(norm_rw(u, 0.6))", "move h = metropolis(norm_rw(u, 0.1))", "move c = conditional_is(u, points = 3, by = element)"))),
               in_latent_folder(path_file("pf(inner, particles = 5, path = x)", "move p = pimh(x)"), function(file) ilike::write_algorithm(unbiased_MCMC(file, initial_values = list(start)), standalone = TRUE)))
  for (text in texts)
  {
    is_written(text)
    file = tempfile(fileext = ".tex")
    writeLines(text, file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
    unlink(sub("tex$", "*", file))
  }
})

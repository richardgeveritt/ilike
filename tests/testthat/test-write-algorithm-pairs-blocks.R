# write_algorithm(): the coupling of exchange moves and of moves with a screen in unbiased_MCMC(), jumps between models that
# have an estimated factor, and the options of distributions written as a block (replicates, moves of its own, waste-free
# chains, values that are chosen). Each is worked out again from what the text says.

wpb_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wpb_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
wpb_same = function(x, y, p = 1e-4) expect_gt(suppressWarnings(ks.test(signif(x, 9), signif(y, 9)))$p.value, p)
wpb_differ = function(x, y, p = 1e-3) expect_lt(suppressWarnings(ks.test(signif(x, 9), signif(y, 9)))$p.value, p)

test_that("exchange moves and moves with screens are coupled as the text says", {
  skip_on_cran()
  # how often a pair started at the same point meets at the first coupled step, given where the first chain went
  meets = function(f, start)
  {
    name = basename(tempfile("wpb"))
    on.exit(unlink(name, recursive = TRUE))
    r = suppressWarnings(ilike::unbiased_MCMC(f, algorithm = "u", results_name = name, pairs = 3000, initial_values = list(start), seed = 6, cap = 2))
    o = suppressWarnings(ilike::load_unbiased_mcmc_output(name, nonzero = FALSE, capped = "truncate"))
    list(x1 = o$Value[(o$Chain == "X") & (o$Time == 1)], met = !is.na(r$MeetingTime))
  }
  text = function(f, start) ilike::write_algorithm(ilike::unbiased_MCMC(f, algorithm = "u", initial_values = list(start)), format = "markdown")
  check = function(r, start, meet)
  {
    ok = r$x1 != start
    expect_gt(sum(ok), 400)
    k = findInterval(r$x1[ok], seq(-10, 10, by = 0.05))
    p = vapply(split(r$x1[ok], k), function(v) meet(mean(v)), 1)[as.character(k)]
    expect_lt(abs(mean(r$met[ok]) - mean(p)), 4 * sqrt(0.25 / sum(ok)))
    mean(p)
  }
  # exchange: both chains draw the same u where they propose the same value
  S = as.matrix(expand.grid(rep(list(1:3), 3))); A = (S[, 1] == S[, 2]) + (S[, 2] == S[, 3])
  f = wpb_file(c("data { nb = [[2, 0], [1, 3], [2, 0]]; nn = [1, 2, 1]; x = [1, 1, 2] }", "model {", "  beta ~ unif(0, 3)", "  x ~ potts(beta, 3, nb, nn)", "}", "algorithm u {", "  move b = exchange(norm_rw(beta, 1), simulate = exact)", "}"))
  wpb_written(text(f, list(beta = 1)), c("by `reflection` (default)", "made with the same random numbers in both chains", "The distribution of $x$ given $\\beta$ is known only up to a constant"))
  grid = seq(0.005, 2.995, by = 0.01)
  law = exp(outer(grid, A)); law = law / rowSums(law)
  right = check(meets(f, list(beta = 1)), 1, function(x1)
  {
    a = pmin(1, exp((grid - x1) * (1 - matrix(A, length(grid), length(A), byrow = TRUE)))); b = pmin(1, exp((grid - 1) * (1 - matrix(A, length(grid), length(A), byrow = TRUE))))
    sum(pmin(dnorm(grid, x1), dnorm(grid, 1)) * rowSums(law * pmin(a, b))) * 0.01
  })
  # screens: the uniforms of the stages come from one list
  model = c("data { y = 0.6; z = 1.4 }", "model {", "  th ~ norm(0, 1)", "  y ~ norm(th, 0.7)", "  z ~ norm(th, 0.9)", "}", "algorithm u {")
  prior = function(v) dnorm(v, log = TRUE)
  D = list(function(v) prior(v) + dnorm(0.6, v, 0.7, TRUE), function(v) dnorm(1.4, v, 0.9, TRUE), function(v) prior(v) + dnorm(0.6, v, 0.7, TRUE) + dnorm(1.4, v, 0.9, TRUE))
  for (screen in c("[y]", "[[y], [z]]"))
  {
    f = wpb_file(c(model, paste0("  move m = metropolis(norm_rw(th, 1.5), screen = ", screen, ")"), "}"))
    three = screen != "[y]"
    wpb_written(text(f, list(th = 1.2)), c("Delayed acceptance", if (three) "come from one list" else "At each stage both chains use the same uniform number"))
    stages = if (three) D else D[c(1, 3)]
    grid = seq(-7, 7, by = 0.02)
    set.seed(4)
    U = matrix(log(runif(3 * 1500)), 1500)
    passes = function(from)
    {
      ok = matrix(TRUE, nrow(U), length(grid)); used = matrix(1L, nrow(U), length(grid)); before = 0
      for (k in seq_along(stages))
      {
        now = stages[[k]](grid) - stages[[k]](from); R = matrix(now - before, nrow(U), length(grid), byrow = TRUE); before = now
        needs = (k == 1) | (R < 0)
        u = matrix(U[cbind(rep(seq_len(nrow(U)), length(grid)), c(used))], nrow(U))
        ok = ok & (!needs | (u <= R)); used = used + needs
      }
      ok
    }
    from_y = passes(1.2)
    check(meets(f, list(th = 1.2)), 1.2, function(x1) sum(pmin(dnorm(grid, x1, 1.5), dnorm(grid, 1.2, 1.5)) * colMeans(passes(x1) & from_y)) * 0.02)
  }
  # (a surrogate is refused, and so are moves whose step makes a new state)
  f = wpb_file(c(sub("  z ~ norm(th, 0.9)", "  surrogate g = cpp::s", model, fixed = TRUE)[-8], "  move m = metropolis(norm_rw(th, 1.5), screen = [g])", "}", "cpp { double s(const Parameters &parameters, const Data &data) { return 0.0; } }"))
  expect_error(text(f, list(th = 1.2)), "a screen with a surrogate")
  f = wpb_file(c("model {", "  th ~ norm(0, 1)", "}", "algorithm u {", "  move m = multiple_try(norm_rw(th, 1), tries = 3)", "  move n = metropolis(norm_rw(th, 1))", "}"))
  expect_error(text(f, list(th = 1)), "cannot be coupled")
})

# a chain of three binary elements, as a block
wpb_block = function(options, moves = NULL, x = "[1, 1, 0]", section = NULL)
  wpb_file(c(paste0("data { x = ", x, " }"), "model {", "  beta ~ unif(0, 2)", paste0("  x ~ unnormalised(simulate = sweeps(3)", options, ") {"), "    for (i in 1:3) x[i] ~ bern(0.5)", "    for (k in 1:2) log += beta * (2 * x[k] - 1) * (2 * x[k + 1] - 1)", moves, "  }", "}",
             if (is.null(section)) c("algorithm a {", "  move m = metropolis(norm_rw(beta, 0.5))", "  termination = iterations(1)", "}") else section))
wpb_s = function(u) { s = 2 * u - 1; s[1] * s[2] + s[2] * s[3] }
wpb_sweep = function(u, b)
{
  for (i in 1:3)
  {
    s = 2 * u - 1; near = sum(s[intersect(c(i - 1, i + 1), 1:3)])
    u[i] = as.numeric(runif(1) < plogis(2 * b * near))
  }
  u
}
wpb_draw = function(b, sweep = wpb_sweep) { u = rbinom(3, 1, 0.5); for (k in 1:3) u = sweep(u, b); u }
wpb_estimates = function(f, n, beta = 0.3)
{
  r = suppressMessages(ilike::compile(f))
  vapply(seq_len(n), function(s) suppressMessages(ilike::evaluate_log(r, parameters = list(beta = beta), seed = s)), 1)
}

test_that("the populations of a block, with waste-free chains or values that are chosen, are those of the text", {
  skip_on_cran()
  beta = 0.3; at = 1.5; n = 400
  stratified = function(W, M) pmin(findInterval((seq_len(M) - 1 + runif(M)) / M, cumsum(W)) + 1, length(W))
  # one population from t = 0 to 1: lw(s, t', t) the log weights, given S; move(u, t') a sweep
  run = function(u, waste, chosen, T, lw, move)
  {
    P = length(u); W = rep(1 / P, P); E = 1; t = 0
    repeat
    {
      s = vapply(u, wpb_s, 1)
      new = min(1, (floor(t * T + 1e-9) + 1) / T)
      C = function(v) { w = exp(lw(s, v, t)); P * sum(W * w)^2 / sum(W * w^2) }
      if (!is.null(chosen) && (C(new) < chosen * P))
      {
        a = t; b = new
        for (h in 1:100) { m = (a + b) / 2; if (C(m) >= chosen * P) a = m else b = m }
        new = a
      }
      w = exp(lw(s, new, t)); E = E * sum(W * w); W = W * w / sum(W * w)
      if (new >= 1 - 1e-12) return(E)
      if (is.null(waste)) u = lapply(u[stratified(W, P)], move, new)
      else
      {
        A = stratified(W, waste)
        u = unlist(lapply(A, function(k) { chain = list(u[[k]]); for (l in seq_len(P / waste - 1)) chain[[l + 1]] = move(chain[[l]], new); chain }), recursive = FALSE)
      }
      W = rep(1 / P, P); t = new
    }
  }
  path = function(waste, chosen, T) run(lapply(1:6, function(i) wpb_draw(beta)), waste, chosen, T, function(s, new, old) (new - old) * (at - beta) * s, function(u, t) wpb_sweep(u, beta + t * (at - beta)))
  constant = function(waste, chosen, T) run(lapply(1:12, function(i) rbinom(3, 1, 0.5)), waste, chosen, T, function(s, new, old) (new - old) * at * s, function(u, t) wpb_sweep(u, t * at))
  known = log(0.5) + 3 * log(0.5) + beta * wpb_s(c(1, 1, 0))
  set.seed(9)

  f = wpb_block(", normaliser = sav(points = 6, at = 1.5, bridges = 3, waste_free = 2, normalise = smc(particles = 12, steps = 2))")
  text = ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  wpb_written(text, c("Resample $2$ of them", "$Y_{m, l}$", "\\frac{1}{4}, \\frac{2}{4}, \\ldots, 1", "\\frac{1}{2}, 1"))
  engine = wpb_estimates(f, n)
  own = replicate(n, known + log(path(2, NULL, 4)) - log(constant(2, NULL, 2)))
  wpb_same(engine, own)
  wpb_differ(engine, replicate(n, known + log(path(NULL, NULL, 4)) - log(constant(2, NULL, 2))) + 0.15)

  f = wpb_block(", normaliser = sav(points = 6, at = 1.5, exact = false, target = cess(0.8), resampling = ess(1))")
  text = ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  wpb_written(text, c("Choose $t'$", "0.8 \\times 6", "found by 100 halvings", "approximate"))
  engine = wpb_estimates(f, n)
  wpb_same(engine, replicate(n, known + log(path(NULL, 0.8, 1))))
  # (in one step, as if nothing were chosen, the estimate varies more)
  wpb_differ(engine, replicate(n, known + log(path(NULL, NULL, 1))), 0.02)

  # the sampler of the constant chooses its values too, and does not stop at those of its default number of steps
  f = wpb_block(", normaliser = sav(points = 6, at = 1.5, bridges = 3, waste_free = 2, exact = false, normalise = smc(particles = 12, target = cess(0.6)))")
  text = ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  wpb_written(text, c("$t'$ is 1 if $C \\ge 0.6 \\times 12$ there", "not exactly an unbiased estimate"))
  engine = wpb_estimates(f, 1000)
  wpb_same(engine, replicate(4000, known + log(path(2, NULL, 4)) - log(constant(2, 0.6, 1))))
  wpb_differ(engine, replicate(1000, known + log(path(2, NULL, 4)) - log(constant(2, 0.6, 100))))
})

test_that("a block with moves of its own, and with replicates, is written and estimated as the text says", {
  skip_on_cran()
  beta = 0.3; n = 400; b1 = 1.2
  # moves of its own, on elements that are continuous
  f = wpb_block(", normaliser = sav(points = 1, at = 1.2, bridges = 1)", "    for (i in 1:3) move m = metropolis(norm_rw(x[i], 1))")
  f = wpb_file(sub("x[i] ~ bern(0.5)", "x[i] ~ norm(0, 0.5)", sub("log += beta * (2 * x[k] - 1) * (2 * x[k + 1] - 1)", "log += beta * x[k] * x[k + 1]", sub("x = [1, 1, 0]", "x = [0.5, 0.2, -0.4]", readLines(f), fixed = TRUE), fixed = TRUE), fixed = TRUE))
  text = ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  wpb_written(text, c("A sweep is made by the move of the block of $x$, described below", "A sweep of $x$, by the moves of its block", "\\varrho"))
  lg = function(u, b) sum(dnorm(u, 0, 0.5, log = TRUE)) + b * (u[1] * u[2] + u[2] * u[3])
  move = function(u, b) { for (i in 1:3) { v = u; v[i] = v[i] + rnorm(1); if (log(runif(1)) < lg(v, b) - lg(u, b)) u = v }; u }
  y = c(0.5, 0.2, -0.4)
  one = function()
  {
    u = rnorm(3, 0, 0.5); for (k in 1:3) u = move(u, beta)
    b = (beta + b1) / 2
    v = move(u, b)
    log(0.5) + lg(y, beta) + lg(u, b) - lg(u, beta) + lg(v, b1) - lg(v, b)
  }
  set.seed(2)
  wpb_same(wpb_estimates(f, n), replicate(4000, one()))
  # replicates: the estimate is a product, and exchange takes one draw for each
  f = wpb_block(", replicates = 2, normaliser = sav(points = 2, at = 1.2)", x = "[[1, 1, 0], [0, 1, 1]]")
  text = ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = beta))), format = "markdown")
  wpb_written(text, "The block is written for one replicate: the product is over all $2$ of them, the rows of $u$")
  own = replicate(4000, log(0.5) + 6 * log(0.5) + beta * 0 + log(mean(replicate(2, exp((b1 - beta) * (wpb_s(wpb_draw(beta)) + wpb_s(wpb_draw(beta))))))))
  wpb_same(wpb_estimates(f, n), own)
  f = wpb_block(", replicates = 2", x = "[[1, 1, 0], [0, 1, 1]]", section = c("algorithm a {", "  move b = exchange(norm_rw(beta, 1), simulate = sweeps(3))", "  termination = iterations(1)", "}"))
  wpb_written(ilike::write_algorithm(ilike::MCMC(f, initial_values = list(list(beta = 1))), format = "markdown"), "the product is over all $2$ of them")
  name = basename(tempfile("wpb")); on.exit(unlink(name, recursive = TRUE))
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = name, seed = 1, number_of_chains = 4000, initial_values = rep(list(list(beta = 1)), 4000))
  o = ilike::load_mcmc_output(name)
  G = as.matrix(expand.grid(rep(list(0:1), 3))); SS = apply(G, 1, wpb_s)
  # the three sweeps as a matrix over the 8 states
  sweeps = function(b)
  {
    K = diag(8)
    for (i in 1:3)
    {
      T = matrix(0, 8, 8)
      for (r in 1:8)
      {
        s = 2 * G[r, ] - 1; p = plogis(2 * b * sum(s[intersect(c(i - 1, i + 1), 1:3)]))
        for (v in 0:1) { g = G[r, ]; g[i] = v; k = 1 + sum(g * c(1, 2, 4)); T[r, k] = if (v == 1) p else 1 - p }
      }
      K = K %*% T
    }
    q = rep(1 / 8, 8) %*% K %*% K %*% K
    c(q)
  }
  accept = function(b) { if ((b <= 0) || (b >= 2)) return(0); q = sweeps(b); sum(outer(q, q) * pmin(1, exp((1 - b) * outer(SS, SS, "+")))) }
  p = integrate(Vectorize(function(b) dnorm(b, 1) * accept(b)), 0, 2)$value
  moved = o$Value[(o$ParameterName == "beta") & (o$Iteration == max(o$Iteration))] != 1
  expect_lt(abs(mean(moved) - p), 4 * sqrt(p * (1 - p) / 4000))
})

test_that("a latent field inside SMC, whose constant is one number, is written", {
  f = wpb_file(c("data { nb = [[2, 0], [1, 3], [2, 0]]; nn = [1, 2, 1]; y = [0.2, 1.1, 0.7] }", "model {", "  x ~ potts(0.5, 2, nb, nn)", "  for (i in 1:3) y[i] ~ norm(x[i], 1)", "}", "algorithm s {", "  for (j in 1:3) move m = gibbs(x[j])", "  termination = iterations(2)", "  sequence = annealing(power, [0, 1])", "}"))
  text = ilike::write_algorithm(ilike::SMC(f, number_of_particles = 5000), format = "markdown")
  wpb_written(text, c("$Z_{x}$ is one number", "the estimate of the evidence has the factor $Z_{x}$ too much"))
  G = as.matrix(expand.grid(rep(list(1:2), 3))); y = c(0.2, 1.1, 0.7)
  exact = log(sum(exp(0.5 * ((G[, 1] == G[, 2]) + (G[, 2] == G[, 3]))) / 8 * exp(rowSums(sapply(1:3, function(i) dnorm(y[i], G[, i], 1, log = TRUE))))))
  expect_lt(abs(suppressMessages(ilike::SMC(ilike::compile(f), number_of_particles = 5000, seed = 1)) - exact), 0.05)
})

test_that("jumps between models keep and redraw the random numbers of estimates as the text says", {
  skip_on_cran()
  # k = 1, 2; the likelihood of each mu[j] by importance sampling with 2 points of v, y ~ N(v, 0.5), v ~ N(mu, 1)
  y = c(1.6, -0.8)
  model = function(models) wpb_file(c("data { y = [1.6, -0.8] }", "model {", "  k ~ categorical([0.5, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  integrate v with is(points = 2)", "  for (j in 1:k) v[j] ~ norm(mu[j], 1)", "  for (j in 1:k) y[j] ~ norm(v[j], 0.5)", "}",
    "algorithm smc {", "  for (j in 1:2) move w = metropolis(norm_rw(mu[j], 0.7))", "  termination = iterations(1)", paste0("  sequence = models(k, ", models, ", transform = birth_death(k, [mu]))"), "}"))
  up = model("[1, 2]"); down = model("[2, 1]")
  text = function(f) ilike::write_algorithm(ilike::SMC(f, number_of_particles = 4), format = "markdown")
  wpb_written(text(up), c("random numbers $\\omega$ that are part of the particle", "$\\omega'$ is set to the $\\omega$ that the particle had", "a new $\\omega$ is drawn for the larger model"))
  wpb_written(text(down), c("$\\omega'$ is drawn, for the smaller model", "The particle's $\\omega$ is now its $\\omega'$"))
  N = 4
  stratified = function(W) pmin(findInterval((1:N - 1 + runif(N)) / N, cumsum(W)) + 1, N)
  # the estimate for k elements from the numbers o (2 points, one row each)
  like = function(mu, o) log(mean(apply(o[, seq_along(mu), drop = FALSE], 1, function(z) prod(dnorm(y[seq_along(mu)], mu + z, 0.5)))))
  numbers = function() matrix(rnorm(4), 2)
  prior = function(mu) sum(dnorm(mu, log = TRUE)) # (the prior of k is equal for both)
  sampler = function(ups, fresh = FALSE)
  {
    first = if (ups) 1 else 2
    X = lapply(1:N, function(i) list(mu = rnorm(first), o = numbers()))
    lw = vapply(X, function(p) like(p$mu, p$o), 1); Z = mean(exp(lw)); W = exp(lw) / sum(exp(lw))
    X = X[stratified(W)]
    X = lapply(X, function(p) { for (j in seq_along(p$mu)) { m = p$mu; m[j] = m[j] + rnorm(1, 0, 0.7); o = numbers(); if (log(runif(1)) < prior(m) + like(m, o) - prior(p$mu) - like(p$mu, p$o)) p = list(mu = m, o = o) }; p })
    lw = vapply(X, function(p)
    {
      if (ups)
      {
        small = if (fresh) numbers() else p$o
        j = sample(2, 1); b = rnorm(1); mu = if (j == 1) c(b, p$mu) else c(p$mu, b)
        like(mu, numbers()) - like(p$mu, small)
      }
      else { j = sample(2, 1); like(p$mu[-j], numbers()) - like(p$mu, p$o) }
    }, 1)
    log(Z) + log(mean(exp(lw)))
  }
  set.seed(12)
  n = 500
  for (f in c(up, down))
  {
    r = suppressMessages(ilike::compile(f))
    engine = vapply(seq_len(n), function(s) as.numeric(suppressMessages(ilike::SMC(r, number_of_particles = N, seed = s))), 1)
    own = replicate(5000, sampler(f == up))
    wpb_same(engine, own)
  }
})

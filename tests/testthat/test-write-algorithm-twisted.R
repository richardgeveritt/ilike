# write_algorithm() for sde transitions, bridges, exact observations and twisting: the algorithm that the text describes
# is written here in R, from the text alone, and its estimates are compared with the engine's.

# --- the text's formulas ------------------------------------------------------------------
# A model is list(S, m, V: the first state's; step(x): the mean and covariance matrix of a step from x, in the
# coordinates of omega; state(w), omega(x); log_g(x, s); data(s): NULL or the exact data; o: the elements observed)

tw_solve = function(M) solve(M)
tw_integral = function(m, V, p)
{
  Q = solve(V) + 2 * p$A
  r = solve(V, m) - p$b
  c(-log(det(V)) / 2 - log(det(Q)) / 2 + sum(r * solve(Q, r)) / 2 - sum(m * solve(V, m)) / 2 - p$c)
}
tw_draw = function(m, V, p)
{
  C = solve(solve(V) + 2 * p$A)
  c(C %*% (solve(V, m) - p$b) + t(chol((C + t(C)) / 2)) %*% rnorm(length(m)))
}
tw_log_psi = function(x, p) -sum(x * (p$A %*% x)) - sum(p$b * x) - p$c
tw_given = function(p, o, y)
  list(A = p$A[-o, -o, drop = FALSE], b = p$b[-o] + 2 * c(p$A[-o, o, drop = FALSE] %*% y), c = p$c + sum(y * (p$A[o, o, drop = FALSE] %*% y)) + sum(p$b[o] * y))
tw_conditional = function(d, o, w)
{
  G = d$V[-o, o, drop = FALSE] %*% solve(d$V[o, o, drop = FALSE])
  list(m = d$m[-o] + c(G %*% (w - d$m[o])), V = d$V[-o, -o, drop = FALSE] - G %*% d$V[o, -o, drop = FALSE])
}
tw_zero = function(D) list(A = matrix(0, D, D), b = rep(0, D), c = 0)
tw_product = function(p, q) list(A = p$A + q$A, b = p$b + q$b, c = p$c + q$c)
tw_normal = function(x, m, V) c(-length(x) / 2 * log(2 * pi) - log(det(V)) / 2 - sum((x - m) * solve(V, x - m)) / 2)

# log of the integral of a step's density times psi_{s + 1}, and the density of exact data; both in d
tw_ahead = function(M, x, s)
{
  d = M$step(x)
  y = M$data(s + 1)
  if (is.null(y)) return(list(d = d, f = 0, y = NULL))
  w = M$omega_data(y)
  list(d = tw_conditional(d, M$o, w), f = tw_normal(w, d$m[M$o], d$V[M$o, M$o, drop = FALSE]) - M$log_J_data(w), y = y, w = w)
}
tw_policy = function(M, p, a) if (is.null(a$y)) p else tw_given(p, M$o, a$w)
tw_stratified = function(W) { u = (seq_along(W) - 1 + runif(length(W))) / length(W); pmin(findInterval(u, cumsum(W), left.open = TRUE) + 1, length(W)) }

# one run with the policy psi: the log estimate, and the particles, weights and effective sample size of each step
tw_run = function(M, P, psi)
{
  D = length(psi[[1]]$b)
  y1 = M$data(1)
  p1 = if (is.null(y1)) psi[[1]] else tw_given(psi[[1]], M$o, y1)
  H0 = tw_integral(M$m, M$V, p1)
  X = lapply(1:P, function(i) { l = tw_draw(M$m, M$V, p1); if (is.null(y1)) l else { x = numeric(D); x[M$o] = y1; x[-M$o] = l; x } })
  W = rep(1 / P, P)
  log_Z = 0
  kept = list()
  for (s in 1:M$S)
  {
    ahead = if (s < M$S) lapply(X, function(x) tw_ahead(M, x, s))
    H = if (s < M$S) vapply(ahead, function(a) a$f + tw_integral(a$d$m, a$d$V, tw_policy(M, psi[[s + 1]], a)), 1) else rep(0, P)
    coordinates = lapply(X, function(x) if (s == 1) x else M$omega(x))
    w = vapply(X, M$log_g, 1, s = s) + H - vapply(coordinates, tw_log_psi, 1, p = psi[[s]]) + if (s == 1) H0 else 0
    kept[[s]] = list(X = X, omega = do.call(rbind, coordinates), w = w)
    top = max(log(W) + w)
    log_Z = log_Z + top + log(sum(exp(log(W) + w - top)))
    W = exp(log(W) + w - top)
    W = W / sum(W)
    kept[[s]]$ess = 1 / (P * sum(W^2))
    if (s == M$S) break
    A = tw_stratified(W)
    W = rep(1 / P, P)
    X = lapply(A, function(i)
    {
      a = ahead[[i]]
      l = tw_draw(a$d$m, a$d$V, tw_policy(M, psi[[s + 1]], a))
      if (is.null(a$y)) return(M$state(l))
      w = numeric(D)
      w[M$o] = a$w
      w[-M$o] = l
      M$state(w)
    })
  }
  list(log_Z = log_Z, kept = kept, X = X)
}

# the least-squares fit, and the conditions for using it
tw_quadratic = function(X, v, V, A_present, diagonal = FALSE)
{
  X = X[is.finite(v), , drop = FALSE]
  v = v[is.finite(v)]
  D = ncol(X)
  pairs = if (diagonal) cbind(1:D, 1:D) else which(upper.tri(diag(D), TRUE), arr.ind = TRUE)
  F = cbind(apply(pairs, 1, function(k) X[, k[1]] * X[, k[2]]), X, 1)
  if (nrow(X) < ncol(F)) return(tw_zero(D))
  z = tryCatch(qr.coef(qr(F, tol = 1e-14), v), error = function(e) NA)
  if (anyNA(z)) return(tw_zero(D))
  A = matrix(0, D, D)
  for (k in seq_len(nrow(pairs))) { A[pairs[k, 1], pairs[k, 2]] = A[pairs[k, 1], pairs[k, 2]] + z[k] / 2; A[pairs[k, 2], pairs[k, 1]] = A[pairs[k, 2], pairs[k, 1]] + z[k] / 2 }
  if (any(eigen(solve(V) + 2 * (A + A_present), TRUE)$values <= 0)) return(tw_zero(D))
  list(A = A, b = z[nrow(pairs) + 1:D], c = z[nrow(pairs) + D + 1])
}
tw_fit = function(M, kept, psi, direct, diagonal = FALSE)
{
  D = length(psi[[1]]$b)
  phi = list()
  for (s in M$S:1)
  {
    k = kept[[s]]
    v = vapply(seq_along(k$X), function(i)
    {
      x = k$X[[i]]
      total = if (direct) M$log_g(x, s) else k$w[i]
      if (s == M$S) return(-total)
      a = tw_ahead(M, x, s)
      new = tw_policy(M, phi[[s + 1]], a)
      old = tw_policy(M, psi[[s + 1]], a)
      value = tryCatch(suppressWarnings(if (direct) a$f + tw_integral(a$d$m, a$d$V, new) else tw_integral(a$d$m, a$d$V, tw_product(old, new)) - tw_integral(a$d$m, a$d$V, old)), error = function(e) NaN)
      -total - value
    }, 1)
    V = if (s == 1) M$V else tw_ahead(M, kept[[s - 1]]$X[[1]], s - 1)$d$V
    free = if (is.null(M$data(s))) 1:D else setdiff(1:D, M$o)
    q = tw_quadratic(k$omega[, free, drop = FALSE], v, V, if (direct) matrix(0, length(free), length(free)) else psi[[s]]$A[free, free, drop = FALSE], diagonal)
    phi[[s]] = tw_zero(D)
    phi[[s]]$A[free, free] = q$A
    phi[[s]]$b[free] = q$b
    phi[[s]]$c = q$c
  }
  if (direct) phi else Map(tw_product, psi, phi)
}

# the whole procedure; coarse: the model without bridges, with the number of bridges
tw_estimate = function(M, P, iterations, direct = FALSE, diagonal = FALSE, ess = NULL, iapf = NULL, coarse = NULL, result = FALSE)
{
  D = M$D
  psi = rep(list(tw_zero(D)), M$S)
  if (!is.null(coarse))
  {
    r = tw_estimate(coarse$M, P, iterations, direct, diagonal, ess, iapf, result = TRUE)
    points = list()
    for (t in 1:coarse$M$S)
    {
      X = r$kept[[t]]$X
      for (j in 1:(if (t < coarse$M$S) coarse$B else 1))
      {
        s = length(points) + 1
        points[[s]] = list(X = X, omega = do.call(rbind, lapply(X, function(x) if (s == 1) x else M$omega(x))))
        X = lapply(X, function(x) { d = M$step(x); M$state(c(d$m + t(chol(d$V)) %*% rnorm(D))) })
      }
    }
    psi = tw_fit(M, points, psi, TRUE, diagonal)
  }
  estimates = sizes = numeric(0)
  E = NULL
  rule = !is.null(ess) || !is.null(iapf)
  for (l in seq_len(iterations + rule))
  {
    r = tw_run(M, P, psi)
    estimates[l] = r$log_Z
    sizes[l] = P
    if (!is.null(iapf))
    {
      last = estimates[max(1, l - iapf$k):l]
      if (((l > iapf$k + 1) && (sd(exp(last - max(last))) < iapf$tau * mean(exp(last - max(last))))) || (l == iterations + 1)) break
    }
    if (!is.null(ess))
    {
      now = min(vapply(r$kept, function(k) k$ess, 1))
      if ((now >= ess) || (!is.null(E) && (now <= E)) || (l == iterations + 1)) break
      E = now
    }
    psi = tw_fit(M, r$kept, psi, direct, diagonal)
    if (!is.null(iapf) && (l > iapf$k) && (sizes[l - iapf$k] == P) && any(diff(estimates[(l - iapf$k):l]) < 0)) P = 2 * P
  }
  r = tw_run(M, P, psi)
  if (result) r else r$log_Z
}

# --- the models ------------------------------------------------------------------------------

tw_plain = list(state = identity, omega = identity, data = function(s) NULL, o = NULL)
tw_exponential = function(A) { e = eigen(A); Re(e$vectors %*% diag(exp(e$values), nrow(A)) %*% solve(e$vectors)) }
tw_C = function(A, Q, h) { D = nrow(A); E = expm_block(rbind(cbind(-A, Q), cbind(0 * A, t(A))) * h); t(E[D + 1:D, D + 1:D]) %*% E[1:D, D + 1:D] }
expm_block = function(M) { k = 6; X = diag(nrow(M)); term = X; for (j in 1:18) { term = term %*% (M / 2^k) / j; X = X + term }; for (j in 1:k) X = X %*% X; X }

tw_poisson = local({ y = c(1, 0, 2, 4, 3, 1, 0, 2, 5, 3); c(tw_plain, list(S = 10, D = 1, m = 0, V = matrix(1), step = function(x) list(m = 0.9 * x, V = matrix(0.3)), log_g = function(x, s) dpois(y[s], exp(x), log = TRUE))) })
tw_cubic = function(scheme, B)
{
  y = c(0.8, 0.3, -0.2, 0.1, 0.5, -0.4)
  h = 1 / B
  flow = function(x, u) x / sqrt(1 + 2 * u * x^2)
  C = matrix(0.49 * (1 - exp(-2 * h)) / 2)
  M = c(tw_plain, list(S = 5 * B + 1, D = 1, m = 0, V = matrix(1), log_g = function(x, s) if ((s - 1) %% B == 0) dnorm(y[(s - 1) / B + 1], x, sqrt(0.5), log = TRUE) else 0))
  M$step = switch(scheme, euler_maruyama = function(x) list(m = x + h * (-x - x^3), V = matrix(0.49 * h)), lie_trotter = function(x) list(m = exp(-h) * flow(x, h), V = C), strang = function(x) list(m = exp(-h) * flow(x, h / 2), V = C))
  if (scheme == "strang") { M$state = function(w) flow(w, h / 2); M$omega = function(x) x / sqrt(1 - h * x^2) }
  M
}
tw_fhn = function(B, last = 4)
{
  y = c(0.0, -0.0063, -0.0201, -0.0393, -0.0553)[1:(last + 1)]
  h = 0.02 / B
  A = matrix(c(0, 1.5, -10, -1), 2)
  E = tw_exponential(A * h)
  C = tw_C(A, diag(c(0, 0.09)), h)
  e = function(u) exp(-20 * u)
  flow = function(x, u) c(x[1] / sqrt(e(u) + x[1]^2 * (1 - e(u))), x[2] + 0.8 * u)
  inverse = function(v, u) sign(v) * sqrt(e(u) * v^2 / (1 - (1 - e(u)) * v^2))
  list(S = last * B + 1, D = 2, m = 0, V = matrix(1), o = 1, data = function(s) if ((s - 1) %% B == 0) y[(s - 1) / B + 1], log_g = function(x, s) 0,
       step = function(x) list(m = c(E %*% flow(x, h / 2)), V = C), state = function(w) flow(w, h / 2), omega = function(x) c(inverse(x[1], h / 2), x[2] - 0.8 * h / 2),
       omega_data = function(y) inverse(y, h / 2), log_J_data = function(w) log(e(h / 2)) - 1.5 * log(e(h / 2) + w^2 * (1 - e(h / 2))))
}
tw_linear = function(B)
{
  y = c(0.4, 0.9, 0.1, -0.5, -0.2, 0.6)
  A = matrix(c(-0.5, -0.2, 0.3, -0.4), 2)
  E = tw_exponential(A / B)
  C = tw_C(A, diag(c(0.36, 0.64)), 1 / B)
  c(tw_plain[c("state", "omega")], list(S = 5 * B + 1, D = 2, m = 0, V = matrix(1), o = 1, data = function(s) if ((s - 1) %% B == 0) y[(s - 1) / B + 1], log_g = function(x, s) 0,
                                        step = function(x) list(m = c(E %*% x), V = C), omega_data = identity, log_J_data = function(w) 0))
}

# the algorithm sections given in place of a shipped file's own; body(file)
tw_file = function(name, sections, change = identity)
{
  lines = change(readLines(system.file("extdata", paste0(name, ".ilike"), package = "ilike")))
  starts = grep("^algorithm ", lines)
  ends = vapply(starts, function(s) s - 1 + which(cumsum(lengths(regmatches(lines[s:length(lines)], gregexpr("{", lines[s:length(lines)], fixed = TRUE))) - lengths(regmatches(lines[s:length(lines)], gregexpr("}", lines[s:length(lines)], fixed = TRUE)))) == 0)[1], 1)
  file = tempfile(fileext = ".ilike")
  writeLines(c(lines[-unlist(Map(seq, starts, ends))], paste0("algorithm ", names(sections), " { ", sections, " }")), file)
  file
}
# each section's text, and its estimates against those of the R version
tw_compare = function(file, cases, runs)
{
  on.exit(unlink(file))
  recipe = suppressMessages(ilike::compile(file))
  for (name in names(cases))
  {
    text = suppressMessages(eval(bquote(ilike::write_algorithm(PF(.(file), algorithm = .(name)), format = "markdown"))))
    expect_length(attr(text, "not_described"), 0)
    for (part in cases[[name]]$text)
      expect_match(text, part, fixed = TRUE)
    seen = vapply(1:runs, function(seed) as.numeric(suppressMessages(ilike::PF(recipe, algorithm = name, seed = seed))), 1)
    set.seed(11)
    simulated = replicate(runs, cases[[name]]$estimate())
    # (where one fit gives the best policy, every run gives the likelihood itself)
    if (sd(simulated) < 1e-9)
      expect_lt(max(abs(seen - simulated[1])), 1e-8)
    else
      expect_gt(ks.test(seen, simulated)$p.value, 1e-3, label = paste(name, "p-value"))
  }
}

test_that("sde steps by each scheme, with bridges", {
  skip_on_cran()
  untwisted = function(M, P) tw_run(M, P, rep(list(tw_zero(M$D)), M$S))$log_Z
  tw_compare(tw_file("lang_ssm_sde", c(euler = "particles = 6\n  bridges = 3\n  scheme = euler_maruyama()", lie = "particles = 6\n  bridges = 3", strang = "particles = 6\n  bridges = 3\n  scheme = strang()", one = "particles = 6")),
             list(euler = list(text = c("Euler-Maruyama", "h \\, \\Sigma \\Sigma^{\\top}", "$s = 1, \\ldots, 16$", "$g_{s} = 1$"), estimate = function() untwisted(tw_cubic("euler_maruyama", 3), 6)),
                  lie = list(text = c("Lie-Trotter", "e^{A h} \\, \\Gamma_{h}\\left(x_{s - 1}\\right)"), estimate = function() untwisted(tw_cubic("lie_trotter", 3), 6)),
                  strang = list(text = c("Strang", "x_{s} = \\Gamma_{h / 2}\\left(\\omega\\right)"), estimate = function() untwisted(tw_cubic("strang", 3), 6)),
                  one = list(text = "of length $h = 1$", estimate = function() untwisted(tw_cubic("lie_trotter", 1), 6))), 300)
})

test_that("twisted filters: the refinements and the rules for stopping", {
  skip_on_cran()
  tw_compare(tw_file("lang_ssm_csmc", c(incremental = "particles = 12\n  twisting = controlled(iterations = 2)", direct = "particles = 12\n  twisting = controlled(iterations = 1, refine = direct)",
                                        rule = "particles = 12\n  twisting = controlled(iterations = 4, ess = 0.8)", iterated = "particles = 8\n  twisting = iapf(k = 1, tau = 0.3, max_iterations = 5)")),
             list(incremental = list(text = c("Repeat 2 times:", "\\psi_{t} \\, \\varphi_{t}", "$D \\left(D + 1\\right) / 2 + D + 1$"), estimate = function() tw_estimate(tw_poisson, 12, 2)),
                  direct = list(text = "$\\psi_{t} = \\varphi_{t}$", estimate = function() tw_estimate(tw_poisson, 12, 1, direct = TRUE)),
                  rule = list(text = c("Stop if $E_{l} \\ge e$", "$l = 4 + 1$"), estimate = function() tw_estimate(tw_poisson, 12, 4, ess = 0.8)),
                  iterated = list(text = c("less than $\\tau$ times their mean", "double $P$"), estimate = function() tw_estimate(tw_poisson, 8, 5, direct = TRUE, iapf = list(k = 1, tau = 0.3)))), 120)
})

test_that("a twisted Strang step with bridges", {
  skip_on_cran()
  tw_compare(tw_file("lang_ssm_sde", c(twisted = "particles = 10\n  bridges = 2\n  scheme = strang()\n  twisting = controlled(iterations = 1, diagonal = true)")),
             list(twisted = list(text = c("the policy is a function of $\\omega", "$\\bar{A}$ is diagonal", "$2 D + 1$"), estimate = function() tw_estimate(tw_cubic("strang", 2), 10, 1, diagonal = TRUE))), 150)
})

test_that("exact observations, with bridges", {
  skip_on_cran()
  untwisted = function(M, P)
  {
    # (as the text has it: the density of the data in the weight of the step that they are at)
    X = lapply(1:P, function(i) c(M$data(1), rnorm(1)))
    W = rep(1 / P, P)
    log_Z = 0
    for (s in 2:M$S)
    {
      X = X[tw_stratified(W)]
      a = lapply(X, function(x) tw_ahead(M, x, s - 1))
      w = vapply(a, function(z) z$f, 1)
      top = max(w)
      w = exp(w - top)
      X = lapply(a, function(z) { l = c(z$d$m + t(chol(z$d$V)) %*% rnorm(length(z$d$m))); M$state(if (is.null(z$y)) l else c(z$w, l)) })
      log_Z = log_Z + top + log(mean(w))
      W = w / sum(w)
    }
    log_Z
  }
  tw_compare(tw_file("lang_ssm_sde_exact", c(filter = "particles = 5", bridged = "particles = 5\n  bridges = 3")),
             list(filter = list(text = c("f\\left(y^{\\mathrm{o}} \\mid X_{i}^{-}\\right)", "`y` is its first data"), estimate = function() untwisted(tw_linear(1), 5)),
                  bridged = list(text = "If the next step has no data", estimate = function() untwisted(tw_linear(3), 5))), 300)
  tw_compare(tw_file("lang_ssm_sde_fhn", c(filter = "particles = 5\n  scheme = strang()"), function(l) sub("last_index = 10", "last_index = 4", l, fixed = TRUE)),
             list(filter = list(text = "whose density is divided by $J$ for that part", estimate = function() untwisted(tw_fhn(1), 5))), 300)
})

test_that("twisting with exact observations, and the coarse start", {
  skip_on_cran()
  tw_compare(tw_file("lang_ssm_sde_fhn", c(one = "particles = 8\n  scheme = strang()\n  twisting = controlled(iterations = 1)", direct = "particles = 8\n  scheme = strang()\n  twisting = controlled(iterations = 1, refine = direct)",
                                           coarse = "particles = 10\n  scheme = strang()\n  bridges = 3\n  twisting = controlled(iterations = 1, start = \"coarse\")"),
                     function(l) sub("last_index = 10", "last_index = 4", l, fixed = TRUE)),
             list(one = list(text = c("which then has no factor $f\\left(y^{\\mathrm{o}} \\mid x\\right)$", "the fit is on $x^{\\mathrm{l}}$ alone"), estimate = function() tw_estimate(tw_fhn(1), 8, 1)),
                  direct = list(text = "H'_{t}", estimate = function() tw_estimate(tw_fhn(1), 8, 1, direct = TRUE)),
                  coarse = list(text = c("The coarse start:", "for the filter without bridges"), estimate = function() tw_estimate(tw_fhn(3), 10, 1, coarse = list(M = tw_fhn(1), B = 3)))), 80)
})

test_that("SMC with a twisted backward kernel", {
  skip_on_cran()
  file = tw_file("lang_smc_controlled", c(short = "weighting = backward\n  kernel = langevin(b, diag(2), 0.05)\n  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])\n  twisting = controlled(iterations = 1)"))
  on.exit(unlink(file))
  text = suppressMessages(ilike::write_algorithm(SMC(file, number_of_particles = 20), format = "markdown"))
  expect_length(attr(text, "not_described"), 0)
  for (part in c("for each of the $3$ moves", "Look ahead:", "\\psi_{t}\\left(X'_{i}\\right)}", "is $c_{i} / V_{i}$ there"))
    expect_match(text, part, fixed = TRUE)
  recipe = suppressMessages(ilike::compile(file))
  data = local({ values = readLines(file); eval(parse(text = gsub("]", ")", gsub("[", "c(", paste(values[grep("^  x = ", values) + 0:2], collapse = "\n"), fixed = TRUE), fixed = TRUE))); list(x = x, y = y) })
  powers = c(0.05, 0.2, 0.5, 1)
  likelihood = function(b) sum(dbinom(data$y, 1, plogis(b[1] + b[2] * data$x), log = TRUE))
  target = function(b, t) -sum(b^2) / 8 + powers[t] * likelihood(b)
  K = function(b, t) { e = data$y - plogis(b[1] + b[2] * data$x); list(m = b + 0.025 * (-b / 4 + powers[t] * c(sum(e), sum(e * data$x))), V = 0.05 * diag(2)) }
  run = function(P, psi)
  {
    X = lapply(1:P, function(i) rnorm(2, 0, 2))
    W = rep(1 / P, P)
    log_Z = 0
    kept = list()
    for (t in 1:4)
    {
      w = (powers[t] - c(0, powers)[t]) * vapply(X, likelihood, 1)
      log_Z = log_Z + log(sum(W * exp(w)))
      W = W * exp(w) / sum(W * exp(w))
      if (t > 1) kept[[t - 1]]$G = kept[[t - 1]]$G + w
      if (t == 4) break
      d = lapply(X, K, t = t)
      H = vapply(d, function(k) tw_integral(k$m, k$V, psi[[t]]), 1)
      log_Z = log_Z + log(sum(W * exp(H)))
      W = W * exp(H) / sum(W * exp(H))
      if (t > 1) kept[[t - 1]]$G = kept[[t - 1]]$G + H
      A = tw_stratified(W)
      new = lapply(A, function(i) tw_draw(d[[i]]$m, d[[i]]$V, psi[[t]]))
      ratio = vapply(1:P, function(i) { from = X[[A[i]]]; back = K(new[[i]], t); target(new[[i]], t) + tw_normal(from, back$m, back$V) - target(from, t) - tw_normal(new[[i]], d[[A[i]]]$m, d[[A[i]]]$V) - tw_log_psi(new[[i]], psi[[t]]) }, 1)
      log_Z = log_Z + log(mean(exp(ratio)))
      W = exp(ratio) / sum(exp(ratio))
      kept[[t]] = list(X = new, G = ratio)
      X = new
    }
    list(log_Z = log_Z, kept = kept)
  }
  estimate = function(P)
  {
    psi = rep(list(tw_zero(2)), 3)
    kept = run(P, psi)$kept
    phi = list()
    for (t in 3:1)
    {
      v = -kept[[t]]$G - if (t == 3) 0 else vapply(kept[[t]]$X, function(x) { k = K(x, t + 1); tw_integral(k$m, k$V, phi[[t + 1]]) }, 1)
      phi[[t]] = tw_quadratic(do.call(rbind, kept[[t]]$X), v, 0.05 * diag(2), matrix(0, 2, 2))
    }
    run(P, phi)$log_Z
  }
  seen = vapply(1:200, function(seed) as.numeric(suppressMessages(ilike::SMC(recipe, number_of_particles = 20, seed = seed, progress = FALSE))), 1)
  set.seed(4)
  expect_gt(ks.test(seen, replicate(200, estimate(20)))$p.value, 1e-3)
})

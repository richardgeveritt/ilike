# write_algorithm() for maximise() with saem(...) and pgd(...). Runs are
# recomputed from the formulas in the text: a run stores the particles of every
# round, so each step can be worked out again from them.

# the text (all of it described) and a run: first, the particles at the start; X[[k]], those after the moves of round k (rows particles)
# (what is stored for a target is the particles that are weighted for it, before they are moved)
latent_run = function(model, section, start, expected, particles = 12, x = "x", described = TRUE, code = character(0))
{
  file = tempfile(fileext = ".ilike")
  writeLines(c(code, model, "algorithm m {", paste0("  ", section), "}"), file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages({
    text = ilike::write_algorithm(maximise(file, initial_values = list(start), number_of_particles = particles), format = "markdown")
    if (described) expect_length(attr(text, "not_described"), 0)
    for (part in expected) expect_match(text, part, fixed = TRUE)
    expect_length(list.files(), 0)
    r = suppressWarnings(ilike::maximise(file, initial_values = list(start), number_of_particles = particles, results_name = "r", write_to_file_at_each_iteration = TRUE))
    o = ilike::load_smc_output("r")
  })
  o = o[o$ParameterName == x, ]
  o = o[order(o$Target, o$Dimension, o$Particle), ]
  X = lapply(unname(split(o$Value, o$Target)), matrix, nrow = particles)
  first = o[o$Dimension == 1, ]
  list(result = r, path = r$path, first = X[[1]], X = X[-1], log_W = lapply(unname(split(first$LogWeight, first$Target)), as.vector), Z = vapply(unname(split(first$NormalisingConstant, first$Target)), `[`, 1, 1))
}
saem_gain = function(k, B, kappa) if (k <= B) 1 else (k - B)^-kappa
# SAEM's path from the coefficients of each step (a function of the particles and the value before the step) and their maximum
expect_saem = function(run, start, coefficients, maximum, B, kappa, tolerance = 1e-5)
{
  now = start
  bar = 0
  for (k in seq_len(run$result$iterations))
  {
    bar = bar + saem_gain(k, B, kappa) * (coefficients(run$X[[k]], now) - bar)
    now = maximum(bar)
    expect_equal(unname(unlist(run$path[k + 1, -(1:2)])), now, tolerance = tolerance)
  }
}
# standard errors: Louis' identity from the last rounds
louis = function(X, score, hessian, W = NULL)
{
  if (is.null(W)) W = rep(1 / nrow(X), nrow(X))
  S = score(X)
  m = colSums(W * S)
  -Reduce(`+`, lapply(seq_len(nrow(X)), function(i) W[i] * hessian(X[i, ]))) - (t(S) %*% (W * S) - m %*% t(m))
}

y6 = c(0.5, -1.2, 2.3, 0.1, 1.7, 3)
data6 = paste0("data { y = [", paste(y6, collapse = ", "), "] }")

test_that("saem(): the steps in the text are the engine's, for each family", {
  skip_on_cran()
  moves = "for (j in 1:6) move g = gibbs(x[j])"
  # normal (a mean) and inverse gamma (a variance), each given the other's value before the step
  model = c(data6, "model {", "  v ~ invgamma(3, 2)", "  mu ~ norm(0.5, 2)", "  for (j in 1:6) x[j] ~ norm(mu, sqrt(v))", "  for (j in 1:6) y[j] ~ norm(x[j], 1)", "}")
  separate = function(X, now)
    c(-0.5 * (6 / now[2] + 1 / 4), mean(rowSums(X)) / now[2] + 0.5 / 4, -(3 + 6 / 2 + 1), -(2 + 0.5 * mean(rowSums((X - now[1])^2))))
  run = latent_run(model, c(moves, "move t = saem([mu, v], iterations = 14, burnin = 5, decay = 0.8)"), list(mu = 0, v = 1),
                   c("a \\, \\mu^{2} + b \\, \\mu", "\\frac{b}{v}", "&= \\frac{\\bar{b}}{\\bar{a}}", "$B = 5$", "\\kappa = 0.8", "\\mu$: $0$; $v$: $1$"))
  expect_saem(run, c(0, 1), separate, function(s) c(-s[2] / (2 * s[1]), s[4] / s[3]), 5, 0.8)
  rows = run$path[run$path$step > 5 + 9 / 2, ]
  expect_equal(unlist(run$result$average[[1]]), c(mu = mean(rows$mu), v = mean(rows$v)), tolerance = 1e-8)
  expect_equal(unlist(run$result$optimum[[1]]), c(mu = tail(run$path$mu, 1), v = tail(run$path$v, 1)), tolerance = 1e-8)
  # the two together
  paired = sub("norm(0.5, 2)", "norm(0.5, 2 * sqrt(v))", model, fixed = TRUE)
  run = latent_run(paired, c(moves, "move t = saem([[mu, v]], iterations = 14, burnin = 5)"), list(mu = 0, v = 1), c("a normal-inverse-gamma distribution", "\\bar{g}^{2}"))
  expect_saem(run, c(0, 1), function(X, now) c(-(3 + 6 / 2 + 1) - 0.5, -2 - 0.5 * mean(rowSums(X^2)) - 0.25 / 8, mean(rowSums(X)) + 0.5 / 4, -6 / 2 - 1 / 8),
              function(s) c(-s[3] / (2 * s[4]), (s[2] - s[3]^2 / (4 * s[4])) / s[1]), 5, 0.7)
  # gamma (a rate); the prior left out
  rate = c(data6, "model {", "  r ~ gamma(3, 2)", "  for (j in 1:6) x[j] ~ exp(r)", "  for (j in 1:6) y[j] ~ norm(x[j], 1)", "}")
  walk = "move m = metropolis(mvnorm_rw(x, 0.3*diag(6)))"
  for (likelihood in c(FALSE, TRUE))
  {
    run = latent_run(rate, c(walk, paste0("move t = saem(r, iterations = 8, burnin = 2", if (likelihood) ", objective = likelihood", ")")), list(r = 1.5),
                     c("a \\log r + b \\, r", if (likelihood) c("which is left out", "- \\log p\\left(r\\right)")))
    expect_saem(run, 1.5, function(X, now) if (likelihood) c(6, -mean(rowSums(X))) else c(6 + 2, -mean(rowSums(X)) - 2), function(s) -s[1] / s[2], 2, 0.7)
  }
  # beta and Dirichlet
  mixture = c(data6, "model {", "  p ~ beta(2, 3)", "  for (i in 1:6) z[i] ~ bern(p)", "  for (i in 1:6) y[i] ~ norm(2*z[i], 1)", "}")
  run = latent_run(mixture, c("for (i in 1:6) move g = gibbs(z[i])", "move t = saem(p, iterations = 10, burnin = 3)"), list(p = 0.4), "a \\log p + b \\log\\left(1 - p\\right)", x = "z")
  expect_saem(run, 0.4, function(X, now) c(1 + mean(rowSums(X)), 2 + mean(rowSums(1 - X))), function(s) s[1] / sum(s), 3, 0.7)
  weights = c(data6, "model {", "  w ~ dirichlet([2, 3, 2])", "  for (i in 1:6) z[i] ~ categorical(w)", "  for (i in 1:6) y[i] ~ norm(z[i], 1)", "}")
  run = latent_run(weights, c("for (i in 1:6) move g = gibbs(z[i])", "move t = saem(w, iterations = 10, burnin = 3)"), list(w = c(0.2, 0.3, 0.5)), c("a Dirichlet distribution", "S^{\\top} I S"), x = "z")
  counts = function(X) vapply(1:3, function(v) mean(rowSums(X == v)), 1)
  expect_saem(run, c(0.2, 0.3, 0.5), function(X, now) c(1, 2, 1) + counts(X), function(s) s / sum(s), 3, 0.7)
  # its standard errors, in the directions that keep the sum at 1
  # (6: the terms of z divide w by its sum, so each has -log(sum(w)))
  bar = unlist(run$result$average[[1]])
  I = Reduce(`+`, lapply(tail(run$X, 10), function(X) louis(X, function(X) t(apply(X, 1, function(z) (c(1, 2, 1) + tabulate(z, 3)) / bar - 6)), function(z) 6 - diag((c(1, 2, 1) + tabulate(z, 3)) / bar^2)))) / 10
  S = rbind(diag(2), -1)
  expect_equal(unname(-run$result$hessian), unname(I), tolerance = 1e-5)
  expect_equal(unname(run$result$standard_errors), sqrt(diag(S %*% solve(t(S) %*% I %*% S) %*% t(S))), tolerance = 1e-5)
})

normal_model = c(data6, "model {", "  mu ~ norm(0.5, 2)", "  for (j in 1:6) x[j] ~ norm(mu, 1)", "  for (j in 1:6) y[j] ~ norm(x[j], 1)", "}")
gibbs6 = "for (j in 1:6) move g = gibbs(x[j])"

test_that("pgd(): the steps, the rule for stopping and the standard errors in the text are the engine's", {
  skip_on_cran()
  score = function(X, mu, prior = 1) rowSums(X) - 6 * mu - prior * (mu - 0.5) / 4
  for (fisher in c(TRUE, FALSE))
    for (prior in c(1, 0))
    {
      run = latent_run(normal_model, c(gibbs6, paste0("move t = pgd(mu, iterations = 12, rate = ", if (fisher) 0.9 else 0.05, ", decay = 0.4, offset = 2, information = 4", if (!fisher) ", precondition = none", if (prior == 0) ", objective = likelihood", ")")),
                       list(mu = -1), c("\\left(k + A\\right)^{-\\kappa}", if (fisher) "V \\Lambda V^{\\top}", "$G = 4$"))
      mu = -1
      for (k in 1:12)
      {
        mu = mu + (if (fisher) 0.9 / (6 + prior / 4) else 0.05) * (k + 2)^-0.4 * mean(score(run$X[[k]], mu, prior))
        expect_equal(run$path$mu[k + 1], mu, tolerance = 1e-6)
      }
      bar = run$result$average[[1]]$mu
      expect_equal(bar, mean(run$path$mu[run$path$step > 6]), tolerance = 1e-8)
      I = vapply(tail(run$X, 4), function(X) { s = score(X, bar, prior); 6 + prior / 4 - (mean(s^2) - mean(s)^2) }, 1)
      expect_equal(as.numeric(-run$result$hessian), mean(I), tolerance = 1e-6)
      expect_equal(unname(run$result$standard_errors), 1 / sqrt(mean(I)), tolerance = 1e-6)
    }
  # stopping early, and averages through the steps in place of rounds after them
  run = latent_run(normal_model, c(gibbs6, "move t = pgd(mu, iterations = 300, information = averaged, stop = converged(score = 0.8, window = 5))"), list(mu = -3),
                   c("over the last $M = 5$ steps", "from averages through the steps", "\\bar{\\Delta} \\bar{\\Delta}^{\\top}"), particles = 30)
  steps = run$result$iterations
  expect_true(run$result$stopped_by_score)
  means = variances = G = D = numeric(0)
  for (k in seq_len(steps + 1))
  {
    s = score(run$X[[k]], run$path$mu[k])
    means[k] = mean(s)
    variances[k] = mean((s - mean(s))^2) / 30
    G[k] = -(6 + 1 / 4) + mean(s^2)
    D[k] = mean(s)
  }
  holds = vapply(5:(steps + 1), function(k) abs(mean(means[(k - 4):k])) < 0.8 / 5 * sqrt(sum(variances[(k - 4):k])), TRUE)
  expect_equal(which(holds)[1] + 4, steps + 1)
  used = (seq_len(steps + 1) - 1) > steps / 2
  expect_equal(as.numeric(-run$result$hessian), -mean(G[used]) + mean(D[used])^2, tolerance = 1e-6)
})

test_that("pgd(): steps on a transformed scale, by mirror maps and with noise, in the text are the engine's", {
  skip_on_cran()
  # a scale: the score and second derivative in s of the mean log density
  model = c(data6, "model {", "  s ~ gamma(3, 2)", "  for (j in 1:6) x[j] ~ norm(0, s)", "  for (j in 1:6) y[j] ~ norm(x[j], 1)", "}")
  d1 = function(X, s) mean(rowSums(X^2)) / s^3 - 6 / s + 2 / s - 2
  d2 = function(X, s) -3 * mean(rowSums(X^2)) / s^4 + 6 / s^2 - 2 / s^2
  step_size = function(J, psi) psi / (if (J > 1e-8 * abs(J)) J else abs(J) * (1 + 1e-8))
  cases = list(list(", transform = [log(s)]", 1, function(X, s) exp(log(s) + 0.6 * step_size(-d2(X, s) * s^2 - d1(X, s) * s, d1(X, s) * s)), "D J D - \\operatorname{diag}"),
               list(", precondition = none, transform = [log(s)]", 0.05, function(X, s) exp(log(s) + 0.05 * d1(X, s) * s), "\\bar{\\psi}^{z} &= D"),
               list(", mirror = log_barrier", 1, function(X, s) -1 / (-1 / s + 0.6 * step_size(-d2(X, s), d1(X, s)) / s^2), "- \\frac{1}{s}"),
               list(", precondition = none, mirror = log_barrier", 0.02, function(X, s) -1 / (-1 / s + 0.02 * d1(X, s)), "u\\left(s'\\right)"))
  for (case in cases)
  {
    run = latent_run(model, c(gibbs6, paste0("move t = pgd(s, iterations = 8, rate = ", if (case[[2]] == 1) 0.6 else case[[2]], case[[1]], ")")), list(s = 1.8), case[[4]])
    s = 1.8
    for (k in 1:8)
    {
      s = case[[3]](run$X[[k]], s)
      expect_equal(run$path$s[k + 1], s, tolerance = 1e-5)
    }
    if (grepl("transform", case[[1]]))
      expect_equal(run$result$average[[1]]$s, exp(mean(log(run$path$s[run$path$step > 4]))), tolerance = 1e-8)
  }
  # a vector of probabilities
  weights = c(data6, "model {", "  w ~ dirichlet([2, 3, 2])", "  for (i in 1:6) z[i] ~ categorical(w)", "  for (i in 1:6) y[i] ~ norm(z[i], 1)", "}")
  for (fisher in c(TRUE, FALSE))
  {
    run = latent_run(weights, c("for (i in 1:6) move g = gibbs(z[i])", paste0("move t = pgd(w, iterations = 8, mirror = entropic, ", if (fisher) "rate = 0.7" else "rate = 0.05, precondition = none", ")")),
                     list(w = c(0.2, 0.3, 0.5)), c("entropic mirror map", if (fisher) "S^{\\top} J S"), x = "z")
    w = c(0.2, 0.3, 0.5)
    S = rbind(diag(2), -1)
    for (k in 1:8)
    {
      n = c(1, 2, 1) + vapply(1:3, function(v) mean(rowSums(run$X[[k]] == v)), 1)
      delta = if (fisher) 0.7 * as.vector(S %*% solve(t(S) %*% diag(n / w^2) %*% S, t(S) %*% (n / w))) / w else 0.05 * n / w
      w = w * exp(delta) / sum(w * exp(delta))
      expect_equal(unname(unlist(run$path[k + 1, 3:5])), w, tolerance = 1e-5)
    }
  }
  # noise: what is left of each step is normal with the variance in the text
  run = latent_run(normal_model, c(gibbs6, "move t = pgd(mu, iterations = 600, rate = 0.5, noise = true)"), list(mu = 0), "\\sqrt{\\frac{2 a}{P}} \\, M^{1/2} \\xi")
  left = vapply(1:600, function(k) run$path$mu[k + 1] - run$path$mu[k] - 0.5 / 6.25 * mean(rowSums(run$X[[k]]) - 6 * run$path$mu[k] - (run$path$mu[k] - 0.5) / 4), 1)
  z = left / sqrt(2 * 0.5 / 12 / 6.25)
  expect_lt(abs(mean(z)), 4 / sqrt(600))
  expect_lt(abs(mean(z^2) - 1), 4 * sqrt(2 / 600))
})

test_that("weights = ratio: the powers, the shortened steps, the weights and the running evidence in the text are the engine's", {
  skip_on_cran()
  log_joint = function(X, mu, power) dnorm(mu, 0.5, 2, log = TRUE) + rowSums(dnorm(X, mu, 1, log = TRUE)) + power * colSums(dnorm(y6, t(X), 1, log = TRUE))
  cess = function(l) { w = exp(l - max(l)); mean(w)^2 / mean(w^2) }
  for (kind in c("pgd", "saem"))
    for (annealed in c(TRUE, FALSE))
    {
      P = 25
      run = latent_run(normal_model, c(gibbs6, if (kind == "pgd") "move t = pgd(mu, iterations = 9, decay = 0.2, weights = ratio(cess = 0.8))" else "move t = saem(mu, iterations = 9, burnin = 4, weights = ratio(cess = 0.8))",
                                       if (annealed) c("sequence = annealing(power, [0, 1])", "target = cess(0.9)")), list(mu = -2),
                       c("The step is then shortened", "$c = 0.8$", "\\log \\hat{Z} + \\log p\\left(\\mu_{0}\\right)", if (annealed) "Choose $\\lambda_{k}$"), particles = P)
      path = run$path
      power = if (annealed) path$power else rep(1, 10)
      bar = 0
      for (k in 1:9)
      {
        X = run$X[[k]]
        # (every round is resampled: the weights before each reweighting are equal)
        increment = log_joint(X, path$mu[k], power[k + 1]) - log_joint(X, path$mu[k], power[k])
        if (annealed)
          if (power[k + 1] < 1) expect_equal(cess(increment), 0.9, tolerance = 1e-5) else expect_gte(cess(increment), 0.9 - 1e-8)
        W = exp(increment - max(increment)); W = W / sum(W)
        if (kind == "pgd")
          aim = path$mu[k] + k^-0.2 * sum(W * (rowSums(X) - 6 * path$mu[k] - (path$mu[k] - 0.5) / 4)) / 6.25
        else
        {
          bar = bar + saem_gain(k, 4, 0.7) * (c(-0.5 * 6.25, sum(W * rowSums(X)) + 0.5 / 4) - bar)
          aim = -bar[2] / (2 * bar[1])
        }
        at = function(r) path$mu[k] + r * (aim - path$mu[k])
        whole = function(r) log_joint(X, at(r), power[k + 1]) - log_joint(X, path$mu[k], power[k])
        r = path$fraction[k + 1]
        if (r < 1) expect_equal(cess(whole(r)), 0.8, tolerance = 1e-3) else expect_gte(cess(whole(1)), 0.8 - 1e-8)
        expect_equal(path$mu[k + 1], at(r), tolerance = 1e-5)
        # the weights and the evidence of the next round (after the last step, at the average)
        l = if (k < 9) whole(r) else log_joint(X, run$result$average[[1]]$mu, power[10]) - log_joint(X, path$mu[9], power[9])
        expect_equal(run$log_W[[k + 1]] - run$log_W[[k + 1]][1], l - l[1], tolerance = 1e-5)
        expect_equal(path$log_evidence[k + 1] - path$log_evidence[k], log(mean(exp(l))), tolerance = 1e-5)
      }
      if (power[10] >= 1)
        expect_equal(run$result$objective, path$log_evidence[10])
    }
  # with no rounds after the steps, the last weighting (and so the objective) is at the last value, not the average
  for (information in c("0", "averaged"))
  {
    run = latent_run(normal_model, c(gibbs6, paste0("move t = pgd(mu, iterations = 5, decay = 0.2, weights = ratio, information = ", information, ")")), list(mu = -2), "Its value after the last step is the objective reported")
    change = function(to) log(mean(exp(log_joint(run$X[[5]], to, 1) - log_joint(run$X[[5]], run$path$mu[5], 1))))
    expect_equal(run$result$objective - run$path$log_evidence[5], change(run$path$mu[6]), tolerance = 1e-5)
    expect_gt(abs(change(run$path$mu[6]) - change(run$result$average[[1]]$mu)), 1e-3)
  }
  # with many particles the running evidence is the log marginal density at the average
  run = latent_run(normal_model, c(gibbs6, "move t = pgd(mu, iterations = 30, weights = ratio)", "sequence = annealing(power, [0, 1])", "target = cess(0.9)"), list(mu = -2), "reweighted", particles = 2000)
  last = run$result$average[[1]]$mu
  expect_equal(run$result$objective, sum(dnorm(y6, last, sqrt(2), log = TRUE)) + dnorm(last, 0.5, 2, log = TRUE), tolerance = 0.01)
})

test_that("the first particles are drawn as the text says", {
  skip_on_cran()
  # (moves so small that the particles stay where they start)
  for (ratio in c(FALSE, TRUE))
  {
    run = latent_run(c("data { y = 1 }", "model {", "  mu ~ norm(0.5, 2)", "  x ~ norm(mu, 1)", "  y ~ norm(x, 1000)", "}"),
                     c("move m = metropolis(norm_rw(x, 0.000001))", paste0("move t = pgd(mu, iterations = 1, information = 0", if (ratio) ", weights = ratio", ")")), list(mu = 9),
                     if (ratio) "given $\\mu = \\mu_{0}$, without the data" else "They do not depend on $\\mu_{0}$", particles = 4000)
    x = run$first[, 1]
    expect_lt(abs(mean(x) - (if (ratio) 9 else 0.5)), 4 * sd(x) / sqrt(4000))
    expect_equal(var(x), if (ratio) 1 else 5, tolerance = 0.12)
  }
})

test_that("minibatches in the step, and the LaTeX compiles", {
  skip_on_cran()
  # one particle: each step is that of one of the 15 minibatches of the likelihood's terms
  model = c(data6, "model {", "  mu ~ norm(0.5, 2)", "  for (j in 1:6) x[j] ~ norm(0, 1)", "  for (j in 1:6) y[j] ~ norm(mu + x[j], 1)", "}")
  run = latent_run(model, c(gibbs6, "move t = pgd(mu, iterations = 8, rate = 0.05, decay = 0, precondition = none, subsample = 2)"), list(mu = 0.3), c("\\hat{\\nabla} \\log f", "for each particle at each step", "$n / 2$"), particles = 1)
  for (k in 1:8)
  {
    mu = run$path$mu[k]
    steps = 0.05 * ((0.5 - mu) / 4 + 3 * colSums(matrix((y6 - mu - as.numeric(run$X[[k]]))[combn(6, 2)], nrow = 2)))
    expect_lt(min(abs(run$path$mu[k + 1] - mu - steps)), 1e-6)
  }
  skip_if(Sys.which("pdflatex") == "")
  for (case in list(list("lang_saem_nig.ilike", "fit", list(mu = 0, v = 1)), list("lang_saem_dirichlet.ilike", "fit", list(mu = c(-2, 0, 2), w = c(1, 1, 1) / 3)), list("lang_pgd_ratio.ilike", "continuation", list(theta = 0)),
                    list("lang_pgd_transform.ilike", "fit", list(s = 2))))
  {
    file = tempfile(fileext = ".tex")
    writeLines(suppressMessages(ilike::write_algorithm(maximise(system.file("extdata", case[[1]], package = "ilike"), algorithm = case[[2]], initial_values = list(case[[3]])), standalone = TRUE)), file)
    expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(file)), file), stdout = FALSE, stderr = FALSE), 0)
    unlink(sub("tex$", "*", file))
  }
})

# (dev/algorithms/conditional-smc.md CS4, C327) latent variables from
# pseudo-marginal runs: move m = sample_path(x, path = ancestral | backward)
# draws x from the current run of pf(inner, particles = N, path = x) (PMMH)
# or of integrate x with is(points = N, keep = true) (GIMH): the Gibbs draw
# of the index k on their extended target (lecture 9, property 4)

sp_y = c(0.5, 1.0, 0.2, -0.3, 0.8)

sp_pmmh_model = function(moves, iterations = 2000, particles = 50, factor = NULL)
{
  dir = tempfile("sp")
  dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  if (is.null(factor))
    factor = paste0("  factor f = pf(inner, particles = ", particles, ", path = x)")
  writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(sp_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", factor, "}", "algorithm mcmc {",
               paste0("  move ", letters[seq_along(moves)], " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

sp_gimh_model = function(moves, y, keep = "true", iterations = 10000, method = "is(points = 50")
{
  T = length(y)
  c("ilike 1.0", paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 3)",
    paste0("  integrate u with ", method, ", keep = ", keep, ")"), paste0("  for (t in 1:", T, ") u[t] ~ norm(theta, 1)"),
    paste0("  for (t in 1:", T, ") y[t] ~ norm(u[t], 1)"), "}", "algorithm mcmc {",
    paste0("  move ", letters[seq_along(moves)], " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}")
}

test_that("sample_path: the refusals, and the move changes only the latent variable", {
  on.exit(unlink("sp_output", recursive = TRUE), add = TRUE)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(sp_pmmh_model("sample_path(x)", factor = "  factor f = pf(inner, particles = 50)"),
          "no factor keeps a run to draw x from")
  refused(sp_pmmh_model("sample_path(x, path = forward)"), "path = ancestral (the chosen particle's ancestors) or path = backward")
  f = tempfile(fileext = ".ilike")
  writeLines(sp_gimh_model("sample_path(u)", y = c(1, 2), keep = "false"), f)
  refused(f, "u is integrated out without its points kept")
  # with a fixed, the path changes and a does not
  f = sp_pmmh_model("sample_path(x, path = backward)", iterations = 100)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "sp_output", seed = 1,
                               initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("sp_output")
  expect_true(all(o$Value[o$ParameterName == "a"] == 0.7))
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 5)])), 20)
})

test_that("PMMH and GIMH runs give draws of the latent variables", {
  skip_on_cran()
  on.exit(unlink("sp_output", recursive = TRUE), add = TRUE)
  # PMMH: x_t given y, the Kalman smoother averaged over a's posterior
  T = length(sp_y)
  kf = function(a) {
    m = P = mp = Pp = numeric(T); ll = 0
    for (t in 1:T) {
      if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = a*m[t - 1]; Pp[t] = a^2*P[t - 1] + 0.5 }
      S = Pp[t] + 1; ll = ll + dnorm(sp_y[t], mp[t], sqrt(S), log = TRUE); K = Pp[t]/S
      m[t] = mp[t] + K*(sp_y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
    }
    ms = m; Ps = P
    for (t in (T - 1):1) { J = P[t]*a/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
    list(ll = ll, ms = ms, Ps = Ps)
  }
  grid = seq(0.0005, 0.9995, by = 0.001); res = lapply(grid, kf)
  lp = sapply(res, `[[`, "ll"); p = exp(lp - max(lp)); p = p/sum(p)
  M = sapply(res, `[[`, "ms"); V = sapply(res, `[[`, "Ps"); m = drop(M %*% p); v = drop((V + M^2) %*% p) - m^2
  f = sp_pmmh_model(c("metropolis(unif_rw(a, 0.3))", "sample_path(x, path = backward)"), iterations = 3000)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "sp_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, T, 1)))))
  o = ilike::load_mcmc_output("sp_output")
  xx = o[(o$ParameterName == "x") & (o$Iteration > 300), ]
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - m)), 0.06)
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, var)/v - 1)), 0.12)
  # GIMH: theta ~ N(0, 9), u_t ~ N(theta, 1), y_t ~ N(u_t, 1)
  set.seed(1); y = round(rnorm(8, rnorm(8, 1.5, 1), 1), 3)
  prec = 1/9 + 8/2; mt = (sum(y)/2)/prec; vt = 1/prec
  f = tempfile(fileext = ".ilike")
  # (30,000 iterations: with 10,000 the largest of the eight means' errors was near 0.05; C363)
  writeLines(sp_gimh_model(c("metropolis(norm_rw(theta, 0.8))", "sample_path(u)"), y = y, iterations = 30000), f)
  unlink("sp_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "sp_output", seed = 1,
              initial_values = list(list(theta = 0, u = rep(0, 8))))
  o = ilike::load_mcmc_output("sp_output")
  uu = o[(o$ParameterName == "u") & (o$Iteration > 500), ]
  expect_lt(max(abs(tapply(uu$Value, uu$Dimension, mean) - (mt + y)/2)), 0.05)
  expect_equal(mean(tapply(uu$Value, uu$Dimension, sd)), sqrt(0.5 + vt/4), tolerance = 0.05)
})

# (dev/algorithms/conditional-smc.md CS2b-1) integrate u with smc(…, keep =
# true): an SMC sampler's final generation kept, and sample_path(u) draws u
# from it by the final weights (the model of the GIMH check above)
sp_smc = "smc(particles = 20, move = metropolis(norm_rw(u, 0.7)), sequence = annealing(power, [0, 0.5, 1]), termination = iterations(2)"

test_that("sample_path draws u from an SMC sampler's final generation", {
  on.exit(unlink("sp_output", recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(sp_gimh_model("sample_path(u)", y = c(1, 2), keep = "false", method = sp_smc), f)
  expect_error(suppressMessages(ilike::compile(f)), "or smc(particles = N, …, keep = true)", fixed = TRUE)
  set.seed(1); y = round(rnorm(8, rnorm(8, 1.5, 1), 1), 3)
  prec = 1/9 + 8/2; mt = (sum(y)/2)/prec; vt = 1/prec
  writeLines(sp_gimh_model(c("metropolis(norm_rw(theta, 0.8))", "sample_path(u)"), y = y, method = sp_smc,
                           iterations = if (identical(Sys.getenv("NOT_CRAN"), "true")) 10000 else 100), f)
  unlink("sp_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "sp_output", seed = 1,
                               initial_values = list(list(theta = 0, u = rep(0, 8)))))
  o = ilike::load_mcmc_output("sp_output")
  uu = o[(o$ParameterName == "u") & (o$Iteration > 50), ]
  expect_gt(length(unique(uu$Value[uu$Dimension == 1])), 10)
  skip_on_cran()
  # (before C333 the draws came from the last move's chain states, not its final points: the intermediate target)
  uu = uu[uu$Iteration > 500, ]
  expect_lt(max(abs(tapply(uu$Value, uu$Dimension, mean) - (mt + y)/2)), 0.08)
  expect_equal(mean(tapply(uu$Value, uu$Dimension, sd)), sqrt(0.5 + vt/4), tolerance = 0.05)
})

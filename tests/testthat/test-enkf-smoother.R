# (dev/algorithms/kalman.md QM-13) enkf(inner, …, path = x [, lag = L]): the
# ensemble Kalman smoother kept with each run, and sample_path(x) drawing one
# member's smoothed path (approximate draws of the latent path, as the
# ensemble MCMC paper suggests). On a linear-Gaussian model with many
# members the smoother is close to the Kalman smoother.

es_y = c(0.5, 1.0, 0.2, -0.3, 0.8)

es_model = function(moves, factor, iterations = 2000)
{
  dir = tempfile("es")
  dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(es_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", factor, "}", "algorithm mcmc {",
               paste0("  move ", letters[seq_along(moves)], " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

# the Kalman smoother's means and variances at a
es_kalman_smoother = function(a)
{
  T = length(es_y); m = P = mp = Pp = numeric(T)
  for (t in 1:T) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = a*m[t - 1]; Pp[t] = a^2*P[t - 1] + 0.5 }
    S = Pp[t] + 1; K = Pp[t]/S; m[t] = mp[t] + K*(es_y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) { J = P[t]*a/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  list(ms = ms, Ps = Ps)
}

test_that("enkf(…, path = x): sample_path draws smoothed paths, and the refusals", {
  on.exit(unlink("es_output", recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::compile(es_model("sample_path(x)", "  factor f = enkf(inner, ensemble_members = 20, shifter = stochastic)"))),
               "enkf(inner, ensemble_members = N, …, path = x)", fixed = TRUE)
  f = es_model("sample_path(x)", "  factor f = enkf(inner, ensemble_members = 20, shifter = stochastic, path = x)", iterations = 100)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "es_output", seed = 1,
                               initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("es_output")
  expect_true(all(o$Value[o$ParameterName == "a"] == 0.7))
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 1)])), 10)
  unlink("es_output", recursive = TRUE)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(es_model("sample_path(x)",
                 "  factor f = enkf(inner, ensemble_members = 20, shifter = stochastic, path = x)", iterations = 10))),
                 results_name = "es_output", seed = 1, initial_values = list(list(a = 0.7, x = matrix(0, 3, 1))))),
               "x needs an initial value of 5 x 1", fixed = TRUE)
})

test_that("enkf(…, path = x): the smoothed paths match the Kalman smoother on a linear-Gaussian model", {
  skip_on_cran()
  on.exit(unlink("es_output", recursive = TRUE), add = TRUE)
  ks = es_kalman_smoother(0.7)
  for (shifter in c("stochastic", "sqrt")) {
    f = es_model("sample_path(x)", paste0("  factor f = enkf(inner, ensemble_members = 500, shifter = ", shifter, ", path = x)"), iterations = 3000)
    unlink("es_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "es_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("es_output")
    xx = o[(o$ParameterName == "x") & (o$Iteration > 100), ]
    expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - ks$ms)), 0.06)
    expect_lt(max(abs(tapply(xx$Value, xx$Dimension, var)/ks$Ps - 1)), 0.15)
  }
})

test_that("EnKF(…, smoother = TRUE): the smoothed members, close to the Kalman smoother", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f = rqmc_ar1_file(d, n = 20)
  r = ilike::compile(f)
  run = function(N, seed) suppressMessages(ilike::EnKF(r, number_of_ensemble_members = N, seed = seed, smoother = TRUE,
                                                        write_to_file_at_each_iteration = FALSE))
  s = attr(run(50, 1), "smoothed")
  expect_equal(dim(s), c(50, 20, 1))
  expect_identical(dimnames(s)[[3]], "x[1]")
  expect_null(attr(suppressMessages(ilike::EnKF(r, number_of_ensemble_members = 50, seed = 1, write_to_file_at_each_iteration = FALSE)), "smoothed"))
  expect_error(ilike::EnKF(r, number_of_ensemble_members = 50, smoother = TRUE, lag = -1), "lag is a whole number", fixed = TRUE)
  skip_on_cran()
  # the Kalman smoother of the AR(1) model of rqmc_ar1_file (x0 ~ N(0, 1), A = 0.7, Q = 0.5, H = 1, R = 1)
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", readLines(f)[1]), ",")[[1]]); T = length(y)
  m = P = mp = Pp = numeric(T)
  for (t in 1:T) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = 0.7*m[t - 1]; Pp[t] = 0.49*P[t - 1] + 0.5 }
    K = Pp[t]/(Pp[t] + 1); m[t] = mp[t] + K*(y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) { J = P[t]*0.7/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  s = attr(run(4000, 2), "smoothed")[, , 1]
  # (Monte Carlo error, halving as the members quadruple: the largest over the
  # 20 times 0.046 and 0.059 with 4,000 members, 0.020 and 0.024 with 16,000)
  expect_lt(max(abs(colMeans(s) - ms)), 0.08)
  expect_lt(max(abs(apply(s, 2, var)/Ps - 1)), 0.1)
  # with lag = 1 only the previous time moves: the first time keeps its filtered value's spread
  sl = attr(suppressMessages(ilike::EnKF(r, number_of_ensemble_members = 4000, seed = 2, smoother = TRUE, lag = 1,
                                         write_to_file_at_each_iteration = FALSE)), "smoothed")[, , 1]
  expect_lt(abs(mean(sl[, T - 1]) - ms[T - 1]), 0.05)
  expect_gt(abs(mean(sl[, 1]) - ms[1]), abs(mean(s[, 1]) - ms[1]))
})

test_that("an outer variable named as the inner state does not reach the filters", {
  # (2026-12-19) it reached the inner model as a fixed parameter and collided
  # with the state ("parameter x is fixed", or a size mismatch)
  for (factor in c("enkf(inner, ensemble_members = 20, shifter = stochastic)", "pf(inner, particles = 20)", "kf(inner)")) {
    r = suppressMessages(ilike::compile(es_model("metropolis(unif_rw(a, 0.1))", paste0("  factor f = ", factor), iterations = 10)))
    alone = ilike::evaluate_log(r, parameters = list(a = 0.7), seed = 1)
    for (x in list(matrix(5, 1, 1), matrix(0, 5, 1)))
      expect_identical(ilike::evaluate_log(r, parameters = list(a = 0.7, x = x), seed = 1), alone)
  }
})

test_that("enkf(…, path = x) with a latent Gaussian observation: the smoothed paths", {
  d = tempfile(); dir.create(d); on.exit(unlink(c(d, "es_output"), recursive = TRUE), add = TRUE)
  g = enkf_latent_gaussian(d)
  run = function(members, iterations) {
    f = file.path(d, "outer_gaussian.ilike")
    writeLines(c("import \"inner_gaussian.ilike\" as inner", paste0("data { z = [", paste(g$z, collapse = ", "), "] }"), "model {", "  a ~ unif(-1, 1)",
                 paste0("  factor f = enkf(inner, ensemble_members = ", members, ", shifter = stochastic, path = x)"), "}",
                 "algorithm mcmc {", "  move m = sample_path(x)", paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("es_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "es_output", seed = 1,
                                 initial_values = list(list(a = 0.5, x = matrix(0, g$n, 1)))))
    o = ilike::load_mcmc_output("es_output")
    o[(o$ParameterName == "x") & (o$Iteration > 100), ]
  }
  xx = run(20, 150)
  expect_gt(length(unique(xx$Value[xx$Dimension == 1])), 5)
  skip_on_cran()
  xx = run(500, 3000)
  # (every draw is a member of one run's 500: the plain smoother on the same
  # model, z observed with variance 0.5, was within 0.12-0.15 and 14-18%;
  # through the latent layer 0.19-0.23 and 16-23%)
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - g$smoothed_mean)), 0.35)
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, var)/g$smoothed_variance - 1)), 0.35)
})

# MFDS with an ABC likelihood whose kernel is Gaussian: the kernel's variance is
# known noise, added to the simulator's (dev/algorithms/kalman.md MA).

mfds_abc_y = c(0.9, 1.4, 0.3, 1.1)

# a ~ N(0, 1), x_i = a + sd z_i, and y | x ~ N(x, tolerance^2 scale_i^2)
mfds_abc_file = function(tolerance, sd = 0.5, scale = NULL, method = "gaussian_abc", summaries = FALSE, settings = "iterations = 30", points = 1)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.9, 1.4, 0.3, 1.1] }", "model {", "  a ~ norm(0, 1)",
               paste0("  factor sim = sbi(", method, "(number_of_points = ", points, ", tolerance_variable = epsilon, tolerance = ", tolerance,
                      if (!is.null(scale)) paste0(", scale = [", paste(scale, collapse = ", "), "]"), "), simulate = cpp::s, data = y", if (summaries) ", summaries = cpp::m", ")"),
               "}", "cpp {", "Data s(RandomNumberGenerator &rng, const Parameters &parameters)", "{",
               paste0("  arma::mat x(4, 1); for (int i = 0; i < 4; ++i) x(i, 0) = parameters[\"a\"][0]", if (sd > 0) paste0(" + ", sd, "*rnorm(rng, 0.0, 1.0)"), ";"), "  return Data(\"y\", x);", "}",
               if (summaries) c("Data m(const Data &data)", "{", "  arma::mat m(1, 1); m(0, 0) = arma::accu(data[\"y\"])/4.0;", "  return Data(\"y\", m);", "}"), "}",
               paste("algorithm mfds {", settings, "}")), f)
  f
}

mfds_abc_exact = function(tolerance, sd = 0.5, scale = rep(1, 4))
{
  v = sd^2 + (tolerance*scale)^2
  precision = 1 + sum(1/v)
  c(sum(mfds_abc_y/v)/precision, sqrt(1/precision))
}

mfds_abc_run = function(file, ..., name = basename(tempfile("mfds_abc_")))
{
  on.exit(unlink(c(file, name), recursive = TRUE))
  suppressMessages(ilike::MFDS(ilike::compile(file), results_name = name, seed = 1, ...))
  o = ilike::load_enk_output(name)
  o = o[o$ParameterName == "a", ]
  o$Value[o$Target == max(o$Target)]
}

mfds_abc_close = function(value, exact, bound = 0.1)
{
  expect_lt(abs(mean(value) - exact[1])/exact[2], bound)
  expect_equal(sd(value), exact[2], tolerance = bound)
}

test_that("MFDS adds a Gaussian ABC kernel's variance to the simulator's", {
  for (tolerance in c(0.2, 1))
    for (shifter in c("stochastic", "adjustment"))
      mfds_abc_close(mfds_abc_run(mfds_abc_file(tolerance, settings = paste0("shifter = ", shifter, "(); iterations = 30")), number_of_ensemble_members = 4000), mfds_abc_exact(tolerance))
  scale = c(1, 2, 0.5, 3)
  mfds_abc_close(mfds_abc_run(mfds_abc_file(0.7, scale = scale, settings = "shifter = adjustment(); iterations = 30"), number_of_ensemble_members = 4000), mfds_abc_exact(0.7, scale = scale))
  # (the summary is the mean of the four: noise 0.5/2; with noise = estimated, that of the summary alone)
  mfds_abc_close(mfds_abc_run(mfds_abc_file(0.6, summaries = TRUE, settings = "shifter = adjustment(); iterations = 30"), number_of_ensemble_members = 4000, noise = "estimated"),
                 c(mean(mfds_abc_y)*16/17, sqrt(1/17)))
  v = 0.25/4 + 0.6^2
  mfds_abc_close(mfds_abc_run(mfds_abc_file(0.6, summaries = TRUE, settings = "shifter = adjustment(); iterations = 30"), number_of_ensemble_members = 4000),
                 c(mean(mfds_abc_y)/(1 + v), sqrt(v/(1 + v))))
})

test_that("MFDS with noise = estimated uses the simulator alone, as for other kernels", {
  settings = "iterations = 5"
  estimated = mfds_abc_run(mfds_abc_file(1, settings = settings), number_of_ensemble_members = 50, noise = "estimated")
  expect_identical(estimated, mfds_abc_run(mfds_abc_file(1, method = "euclidean_uniform_abc", settings = settings), number_of_ensemble_members = 50))
  expect_false(identical(estimated, mfds_abc_run(mfds_abc_file(1, settings = settings), number_of_ensemble_members = 50)))
  name = basename(tempfile("mfds_abc_"))
  on.exit(unlink(name, recursive = TRUE))
  expect_message(ilike::MFDS(ilike::compile(mfds_abc_file(1, settings = settings)), results_name = name, seed = 1, number_of_ensemble_members = 50), "that of the ABC kernel .tolerance 1., plus the simulator's")
})

test_that("MFDS with an ABC kernel and a simulator without randomness: noise = known", {
  # (exact with a few members, and it settles)
  value = mfds_abc_run(mfds_abc_file(0.5, sd = 0, settings = ""), number_of_ensemble_members = 10, noise = "known")
  mfds_abc_close(value, mfds_abc_exact(0.5, sd = 0), 0.02)
  expect_error(mfds_abc_run(mfds_abc_file(0.5), number_of_ensemble_members = 50, noise = "known"), "two simulations of y at the same parameters differ")
})

test_that("MFDS with an ABC kernel: what is refused, and few members", {
  expect_error(mfds_abc_run(mfds_abc_file(0), number_of_ensemble_members = 50), "tolerance of gaussian_abc must be positive")
  expect_error(mfds_abc_run(mfds_abc_file(1, scale = c(1, 2)), number_of_ensemble_members = 50), "scale of gaussian_abc has 2 values, but its data have 4")
  # (5 members, 1 parameter and 4 data: too few without the kernel)
  expect_error(mfds_abc_run(mfds_abc_file(5), number_of_ensemble_members = 5, noise = "estimated"), "too few")
  expect_length(mfds_abc_run(mfds_abc_file(5), number_of_ensemble_members = 5), 5)
})

test_that("MFDS with an ABC kernel, corrected to the exact ABC posterior", {
  skip_on_cran()
  name = basename(tempfile("mfds_abc_"))
  f = mfds_abc_file(0.5, points = 20)
  on.exit(unlink(c(f, name), recursive = TRUE))
  expect_no_warning(fit <- suppressMessages(ilike::MFDS(ilike::compile(f), results_name = name, seed = 1, number_of_ensemble_members = 200, correct = TRUE, draws = 10000)))
  expect_gt(attr(fit, "effective_draws"), 100)
  o = ilike::load_smc_output(file.path(name, "corrected"))
  o = o[o$ParameterName == "a", ]
  w = exp(o$LogWeight - max(o$LogWeight))
  w = w/sum(w)
  m = sum(w*o$Value)
  exact = mfds_abc_exact(0.5)
  expect_lt(abs(m - exact[1])/exact[2], 0.06)
  expect_equal(sqrt(sum(w*(o$Value - m)^2)), exact[2], tolerance = 0.06)
})

test_that("MFDS(correct = TRUE) warns when the correction rests on few draws", {
  skip_on_cran()
  name = basename(tempfile("mfds_abc_"))
  # (one simulation a point and a small tolerance: few simulations are near the data)
  f = mfds_abc_file(0.03)
  on.exit(unlink(c(f, name), recursive = TRUE))
  expect_warning(fit <- suppressMessages(ilike::MFDS(ilike::compile(f), results_name = name, seed = 1, number_of_ensemble_members = 100, correct = TRUE, draws = 1000)),
                 "rests on few of its 1000 draws.*fit_proposal")
  expect_lt(attr(fit, "effective_draws"), 50)
})

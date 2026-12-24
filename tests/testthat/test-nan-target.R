# (C570) A NaN target counts as zero density: IS and SMC weights, an MCMC
# chain's start, and one warning per run. Short runs (the posterior itself is
# checked elsewhere; here only that the estimates are finite and near the
# exact value, which the NaN weights used to make NaN).

nan_model = function() ilike::compile(system.file("extdata", "test_nan_target.ilike", package = "ilike"))

nan_exact_log_z = function() {
  y = c(0.5, -1.2, 0.8, 1.9, -0.3)
  f = function(s) sapply(s, function(x) exp(dexp(x, 1, log = TRUE) + sum(dnorm(y, 0, x, log = TRUE))))
  log(integrate(f, 0, Inf)$value)
}

test_that("IS gives points where the target is NaN weight zero, and warns", {
  recipe = nan_model()
  expect_true(is.nan(ilike::evaluate_log(recipe, parameters = list(sigma = -0.5))))
  expect_warning(z <- ilike::IS(recipe, number_of_importance_points = 2000, seed = 1),
                 "target was NaN at some weighted points")
  expect_true(is.finite(z))
  expect_equal(as.numeric(z), nan_exact_log_z(), tolerance = 0.02)
})

test_that("SMC with MCMC moves drops points where the target is NaN", {
  # the weights are NaN at sigma < 0 (-Inf + a power x
  # NaN); a NaN weight used to make every weight, the evidence and the ESS
  # NaN, and an ESS of NaN stopped resampling, so those points stayed to the end
  d = tempfile("nan_smc")
  expect_warning(z <- ilike::SMC_with_MCMC(nan_model(), results_name = basename(d), results_path = dirname(d),
                                              number_of_particles = 500, seed = 1),
                 "target was NaN at some weighted points")
  expect_true(is.finite(z))
  expect_equal(as.numeric(z), nan_exact_log_z(), tolerance = 0.02)
  o = ilike::load_smc_output(d)
  s = o[(o$ParameterName == "sigma") & (o$Target == max(o$Target)) & (o$Iteration == max(o$Iteration[o$Target == max(o$Target)])), ]
  expect_false(any(is.nan(s$LogWeight)))
  expect_true(all(s$LogWeight[s$Value < 0] == -Inf))
  unlink(d, recursive = TRUE)
})

test_that("an MCMC chain started where the target is NaN leaves its start, with a warning", {
  # the ratio from a NaN current target was NaN for every proposal, so the
  # chain never moved; now a NaN current target counts as zero, as -Inf does
  d = tempfile("nan_mcmc")
  expect_warning(ilike::MCMC(nan_model(), results_name = basename(d), results_path = dirname(d),
                             initial_values = list(list(sigma = -0.5)), seed = 1),
                 "target was NaN at some weighted points")
  o = ilike::load_mcmc_output(d)
  s = o$Value[o$ParameterName == "sigma"]
  expect_equal(s[1], -0.5)
  expect_true(all(s[-(1:which(s > 0)[1])] > 0))
  unlink(d, recursive = TRUE)
})

test_that("delayed rejection and bouncy leave a NaN or zero start for a point of positive density (C572)", {
  # sigma ~ exp(1) is -Inf at sigma <= 0 and norm(0, sigma) is NaN at
  # sigma < 0: the target is NaN at -0.5 and -Inf at 0. These moves have their
  # own accept rules, which tested only == -Inf: from NaN they never moved,
  # and from -Inf they moved to a NaN point and stayed there
  f = tempfile(fileext = ".ilike")
  run = function(move, start) {
    d = tempfile("nan_move")
    writeLines(c("data { y = [0.5, -1.2, 0.8, 1.9, -0.3] }", "model {", "  sigma ~ exp(1)",
                 "  for (i in 1:5) y[i] ~ norm(0, sigma)", "}", "algorithm mcmc {",
                 paste0("  move m = ", move), "  termination = iterations(200)", "}"), f)
    suppressWarnings(ilike::MCMC(ilike::compile(f), results_name = basename(d), results_path = dirname(d),
                                 initial_values = list(list(sigma = start)), seed = 1))
    o = ilike::load_mcmc_output(d)
    unlink(d, recursive = TRUE)
    o$Value[o$ParameterName == "sigma"]
  }
  for (move in c("delayed_rejection(norm_rw(sigma, 2), norm_rw(sigma, 0.2))", "bouncy(sigma, step = 0.3)"))
    for (start in c(-0.5, 0))
    {
      s = run(move, start)
      expect_true(all(tail(s, 100) > 0), label = paste(move, "from", start))
    }
  unlink(f)
})

test_that("an ensemble member whose predicted measurement is NaN stops IENKI with an error (C1761)", {
  # sqrt(theta) is NaN for members with theta < 0; the ensemble Kalman update
  # uses every member's measurement, so the whole ensemble became NaN: IENKI
  # returned NaN silently, and with target = cess(...) it never ended
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  run = function(algorithm) {
    writeLines(c("data { y = [0.3, 1.4, 0.9] }",
                 "model { theta ~ norm(0, 1); factor obs = nonlinear_gaussian(data = y, function = cpp::f, covariance = cpp::cv) }",
                 "cpp {",
                 "Data f(const Parameters &parameters) { arma::colvec v(3); v.fill(std::sqrt(parameters[\"theta\"][0])); return Data(\"y\", v); }",
                 "arma::mat cv(const Parameters &parameters) { return arma::eye(3, 3); }",
                 "}", algorithm), f)
    name = basename(tempfile("enki_nan_"))
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    suppressMessages(ilike::IENKI(suppressMessages(ilike::compile(f)), results_name = name, number_of_ensemble_members = 50, seed = 1))
  }
  expect_error(run(character(0)), "is not finite (NaN or infinite)", fixed = TRUE)
  expect_error(run("algorithm enki { target = cess(0.5) }"), "is not finite (NaN or infinite)", fixed = TRUE)
})

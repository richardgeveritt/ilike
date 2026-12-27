# Iterative ensemble Kalman inversion (IENKI) on a conjugate model:
# theta ~ N(0,1), y = 1 ~ N(theta,1). At power phi the tempered posterior is
# N(phi/(1+phi), 1/(1+phi)), and log Z(phi) = -(phi/2) log(2 pi)
# - log(1+phi)/2 - phi/(2(1+phi)); the posterior is N(0.5, 0.5).

enki_log_z = function(phi) -(phi/2)*log(2*pi) - 0.5*log(1+phi) - phi/(2*(1+phi))

enki_run = function(sequence_lines = character(0), members = 4000)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("/***prior,ilike::norm(theta,0,1)***/", "",
               "/***data***/", "Data set_data() { return Data(\"y\", 1.0); }", "",
               "/***linear_gaussian_data_model,ilike::linear_gaussian_data_model(y,theta,1,1)***/", "",
               sequence_lines), f)
  name = basename(tempfile("enki_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  z = ilike::IENKI(compile_old(f), results_name = name, number_of_ensemble_members = members, seed = 1)
  list(z = z, output = ilike::load_enk_output(name))
}

test_that("IENKI moves the ensemble to the posterior and estimates the evidence", {
  skip_on_cran()
  # one step, from the prior to the posterior (the default sequence)
  run = enki_run()
  expect_equal(run$z, enki_log_z(1), tolerance = 0.02)
  final = run$output[run$output$Target == max(run$output$Target), ]
  expect_equal(mean(final$Value), 0.5, tolerance = 0.1)
  expect_equal(var(final$Value), 0.5, tolerance = 0.1)

  # three steps (before the fix of C182 the ensemble never moved, so every
  # stored ensemble was the prior and the later increments were wrong)
  run = enki_run("/***enk_sequence,ilike::annealing(power,c(0,0.25,0.5,1))***/")
  expect_equal(run$z, enki_log_z(1), tolerance = 0.02)
  for (phi in c(0.25, 0.5, 1))
  {
    step = run$output[run$output$TargetParameters == paste0("power=", phi, ";"), ]
    expect_equal(mean(step$Value), phi/(1+phi), tolerance = 0.1)
    expect_equal(var(step$Value), 1/(1+phi), tolerance = 0.1)
    expect_equal(step$NormalisingConstant[1], enki_log_z(phi), tolerance = 0.02)
  }
})

# (IF5 (c), C422) likelihood = [obs1] in an algorithm section: the factors
# whose likelihood the ensemble Kalman update uses (the engine's
# enk_likelihood_index). A run with the second factor left out matches the
# same model without it, for EnKF and IENKI; other algorithms refuse it.
test_that("likelihood = [...] chooses the factors the ensemble Kalman update uses", {
  on.exit(unlink(c("enk_chosen", "enk_alone"), recursive = TRUE), add = TRUE)
  model = function(data, latent, factors, algorithm) {
    f = tempfile(fileext = ".ilike")
    writeLines(c(data, "model {", latent, factors, "}", algorithm), f)
    suppressMessages(compile_old(f))
  }
  ssm = c("  x ~ norm(0, 1)", "  transition x = linear_gaussian(0.9, 0.5)",
          "  time = ssm(index = i, first_index = 0, last_index = 4, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)")
  series = "data { y = [0.5, 1.0, 0.2, -0.3, 0.8]; z = [1.5, 0.1, -0.2, 0.4, 0.9] }"
  both = model(series, ssm, c("  factor obs1 = linear_gaussian(y, x, 1, 1)", "  factor obs2 = linear_gaussian(z, x, 1, 2)"),
               "algorithm e { likelihood = [obs1] }")
  alone = model(series, ssm, "  factor obs1 = linear_gaussian(y, x, 1, 1)", NULL)
  expect_identical(ilike::EnKF(both, number_of_ensemble_members = 200, seed = 1), ilike::EnKF(alone, number_of_ensemble_members = 200, seed = 1))
  expect_error(ilike::PF(both, number_of_particles = 50, seed = 1), "likelihood = \\[...\\] in an algorithm section .* is for EnKF and IENKI")
  sequence = "  sequence = annealing(power, [0, 0.5, 1])"
  both = model("data { y = 0.5; z = 1.5 }", "  theta ~ norm(0, 1)",
               c("  factor obs1 = linear_gaussian(y, theta, 1, 1)", "  factor obs2 = linear_gaussian(z, theta, 1, 2)"),
               c("algorithm e {", "  likelihood = [obs1]", sequence, "}"))
  alone = model("data { y = 0.5; z = 1.5 }", "  theta ~ norm(0, 1)", "  factor obs1 = linear_gaussian(y, theta, 1, 1)",
                c("algorithm e {", sequence, "}"))
  expect_identical(ilike::IENKI(both, results_name = "enk_chosen", number_of_ensemble_members = 200, seed = 1),
                   ilike::IENKI(alone, results_name = "enk_alone", number_of_ensemble_members = 200, seed = 1))
  expect_identical(ilike::load_enk_output("enk_chosen")$Value, ilike::load_enk_output("enk_alone")$Value)
  expect_error(model(series, ssm, "  factor obs1 = linear_gaussian(y, x, 1, 1)", "algorithm e { likelihood = [obs3] }"), "no factor called obs3")
})

# IENKI's evidence when the data are not the parameters plus noise (C2490):
# theta ~ N(0.5, 1), y = 0.9 ~ N(2 theta, 1/3), so y ~ N(1, 4 + 1/3).
enki_scaled = function(simulator, sequence)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0.5, 1)",
               if (simulator) "  factor sim = sbi(sl(20), simulate = cpp::simulate_y, data = y)"
               else "  factor obs = linear_gaussian(y, theta, 2, 0.33333333333)", "}",
               if (simulator) c("cpp {", "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
                                "{ return Data(\"y\", rnorm(rng, 2.0*parameters[\"theta\"][0], std::sqrt(1.0/3.0))); }", "}"),
               paste0("algorithm one { }"),
               paste0("algorithm many { sequence = annealing(power, [", paste(sequence, collapse = ", "), "]) }")), f)
  ilike::compile(f)
}

test_that("IENKI's evidence is right for every estimator, with the noise given or a simulator (C2490)", {
  skip_on_cran()
  exact = dnorm(0.9, 1, sqrt(4 + 1/3), log = TRUE)
  evidence = function(r, algorithm, estimator)
    # (unbiased_gaussian over 20 steps has a standard deviation of 0.025 between
    # seeds, three times the others': the mean of four runs)
    mean(sapply(if (estimator == "unbiased_gaussian") 1:4 else 1, function(seed)
      as.numeric(suppressMessages(ilike::IENKI(r, algorithm = algorithm, number_of_ensemble_members = 20000, seed = seed, estimator = estimator)))))
  for (simulator in c(FALSE, TRUE))
  {
    r = enki_scaled(simulator, round((0:20)^2/400, 4))
    for (e in c("product", "gaussian", "unbiased_gaussian"))
      expect_equal(evidence(r, "one", e), exact, tolerance = 0.02, info = paste(e, simulator))
    for (e in c("product", "gaussian", "unbiased_gaussian", "path", "corrected_path"))
      expect_equal(evidence(r, "many", e), exact, tolerance = 0.03, info = paste(e, simulator))
  }
})

test_that("IENKI's path estimators take data and parameters of different sizes (C2490)", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [1.0, -0.5, 0.7] }", "model {", "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
               "  factor obs = linear_gaussian(data = y, state = theta, matrix = [[1, 0.5], [0, 1], [1, 1]], covariance = [[0.5, 0, 0], [0, 0.8, 0], [0, 0, 0.3]])", "}",
               paste0("algorithm e { sequence = annealing(power, [", paste(round((0:20)^2/400, 4), collapse = ", "), "]) }")), f)
  r = ilike::compile(f)
  H = rbind(c(1, 0.5), c(0, 1), c(1, 1)); y = c(1, -0.5, 0.7)
  V = H %*% matrix(c(1, 0.3, 0.3, 1), 2) %*% t(H) + diag(c(0.5, 0.8, 0.3))
  exact = -0.5*sum(y*solve(V, y)) - 0.5*log(det(2*pi*V))
  for (e in c("path", "corrected_path"))
    expect_equal(as.numeric(suppressMessages(ilike::IENKI(r, number_of_ensemble_members = 20000, seed = 1, estimator = e))), exact, tolerance = 0.02)
})

# (C2510) the same data as one likelihood factor or as two (of sizes 2 and 1), on two parameters
enki_split = function(split)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data {", if (split) c("  y = [1.0, -0.5]", "  z = 0.7") else "  y = [1.0, -0.5, 0.7]", "}", "model {",
               "  theta ~ mvnorm([0, 0], [[1, 0.3], [0.3, 1]])",
               if (split) c("  factor o1 = linear_gaussian(data = y, state = theta, matrix = [[1, 0.5], [0, 1]], covariance = [[0.5, 0], [0, 0.8]])",
                            "  factor o2 = linear_gaussian(data = z, state = theta, matrix = [[1, 1]], covariance = 0.3)")
               else "  factor o = linear_gaussian(data = y, state = theta, matrix = [[1, 0.5], [0, 1], [1, 1]], covariance = [[0.5, 0, 0], [0, 0.8, 0], [0, 0, 0.3]])", "}",
               paste0("algorithm ", c("stochastic", "sqrt", "adjustment"), " { sequence = annealing(power, [0, 0.3, 1])\n  shifter = ", c("stochastic", "sqrt", "adjustment"), "() }")), f)
  r = suppressMessages(ilike::compile(f))
  unlink(f)
  r
}
enki_run = function(r, shifter, estimator, members, seed = 1)
{
  name = "enki_split_run"
  unlink(name, recursive = TRUE)
  on.exit(unlink(name, recursive = TRUE))
  z = as.numeric(suppressMessages(ilike::IENKI(r, algorithm = shifter, results_name = name, number_of_ensemble_members = members, seed = seed, estimator = estimator)))
  o = ilike::load_enk_output(name)
  o = o[o$Target == max(o$Target), ]
  list(z = z, X = matrix(o$Value[order(o$Dimension, o$Particle)], ncol = 2))
}

test_that("IENKI gives the same run whether the data are one likelihood or two (C2510)", {
  one = enki_split(FALSE)
  two = enki_split(TRUE)
  # (the stochastic update's noise is drawn factor by factor: compared in the next test)
  for (shifter in c("sqrt", "adjustment"))
    for (estimator in c("product", "gaussian", "path"))
      expect_equal(enki_run(two, shifter, estimator, 20), enki_run(one, shifter, estimator, 20), tolerance = 1e-8, info = paste(shifter, estimator))
})

test_that("IENKI with two likelihoods goes to the posterior, with every shifter (C2510)", {
  skip_on_cran()
  two = enki_split(TRUE)
  H = rbind(c(1, 0.5), c(0, 1), c(1, 1)); y = c(1, -0.5, 0.7); P = matrix(c(1, 0.3, 0.3, 1), 2); R = diag(c(0.5, 0.8, 0.3))
  S = H %*% P %*% t(H) + R
  exact = -0.5 * sum(y * solve(S, y)) - 0.5 * log(det(2 * pi * S))
  V = solve(solve(P) + t(H) %*% solve(R, H))
  m = as.vector(V %*% t(H) %*% solve(R, y))
  for (shifter in c("stochastic", "sqrt", "adjustment"))
  {
    r = enki_run(two, shifter, if (shifter == "stochastic") "unbiased_gaussian" else "gaussian", 20000)
    expect_lt(max(abs(colMeans(r$X) - m)), 0.02)
    expect_lt(max(abs(cov(r$X) - V)), 0.02)
    expect_equal(r$z, exact, tolerance = 0.01, info = shifter)
  }
})

test_that("the noise of a stochastic update depends on the seed, and not on the members (C2510)", {
  # one step on theta ~ N(0, 1), y = 1.5: the members before it from data with a very large variance, the noise from the update
  run = function(variance, shifter, seed)
  {
    f = tempfile(fileext = ".ilike")
    name = "enki_noise_run"
    unlink(name, recursive = TRUE)
    on.exit(unlink(c(f, name), recursive = TRUE))
    writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", paste0("  factor o = linear_gaussian(y, theta, 1, ", variance, ")"), "}", paste0("algorithm e { shifter = ", shifter, "() }")), f)
    suppressMessages(ilike::IENKI(ilike::compile(f), results_name = name, number_of_ensemble_members = 200, seed = seed))
    o = ilike::load_enk_output(name)
    o$Value[order(o$Particle)]
  }
  noise = lapply(1:2, function(seed)
  {
    x = run("1e14", "sqrt", seed)
    K = var(x) / (var(x) + 1)
    e = 1.5 - x - (run("1", "stochastic", seed) - x) / K
    expect_lt(abs(cor(x, e)), 0.3)
    e
  })
  expect_lt(abs(cor(noise[[1]], noise[[2]])), 0.3)
})

test_that("the noise of an enkf() likelihood does not repeat the members' random numbers, in evaluate_log and in SMC (C2570)", {
  skip_on_cran()
  # one step, x ~ N(0, 1), y = 1.5 with noise variance 1, 6 members: the unbiased estimate is zero with probability
  # 0.1175 (100,000 draws in R), and its mean is the likelihood. With the same numbers for both: 0.198 and 0.97 from
  # evaluate_log, 0.057 and 0.93 from SMC.
  inner = tempfile(fileext = ".ilike")
  outer = tempfile(fileext = ".ilike")
  on.exit(unlink(c(inner, outer)))
  writeLines(c("data { y = [1.5] }", "model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = 1, covariance = 0.5)",
               "  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = 1)",
               "  time = ssm(index = i, first_index = 0, last_index = 0, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"), inner)
  # (forward slashes: in a quoted path a backslash starts an escape, so a Windows path as tempfile() gives it is misread)
  writeLines(c(paste0("import \"", gsub("\\", "/", inner, fixed = TRUE), "\" as inner"), "data { y = [1.5] }", "model {", "  b ~ unif(0, 1)",
               "  factor f = enkf(inner, ensemble_members = 6, shifter = stochastic, estimator = unbiased_gaussian)", "}",
               "algorithm m {", "  move k = metropolis(norm_rw(b, 0.1))", "  termination = iterations(1)", "}"), outer)
  r = suppressMessages(ilike::compile(outer))
  n = 3000
  runs = list(evaluate = function(s) ilike::evaluate_log(r, parameters = list(b = 0.5), seed = s),
              smc = function(s) as.numeric(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 1, seed = s))))
  for (name in names(runs))
  {
    v = exp(sapply(seq_len(n), runs[[name]]) - dnorm(1.5, 0, sqrt(2), log = TRUE))
    expect_lt(abs(mean(v == 0) - 0.1175), 4 * sqrt(0.1175 * 0.8825 / n))
    expect_lt(abs(mean(v) - 1), 4 * sd(v) / sqrt(n))
  }
})

# The gain is computed from predicted measurements, so a model with no factor
# that predicts any is refused before the run (it read a null pointer).
test_that("the ensemble Kalman methods refuse a model with no measurement they can use", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}",
               "algorithm one { }", "algorithm three { sequence = annealing(power, [0, 0.5, 1]) }"), f)
  r = ilike::compile(f)
  for (section in c("one", "three"))
    expect_error(suppressMessages(ilike::IENKI(r, algorithm = section, number_of_ensemble_members = 20, seed = 1)),
                 "needs a likelihood it can predict measurements from")
})

# A simulator compared through a summary of another size than its data, over
# several steps: the noise added at each step is of the summary (it was drawn
# with the data's size, and the sizes did not match). Exact: theta ~ N(0, 1) and
# the mean of five values N(theta, 1), so s ~ N(theta, 1/5).
test_that("IENKI takes summaries of the simulated data over several steps", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  name = basename(tempfile("enki_summaries_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  y = c(1.3, 0.2, 0.9, 1.7, 0.4)
  writeLines(c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }", "model {", "  theta ~ norm(0, 1)",
               "  factor sim = sbi(sl(20), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries)", "}", "cpp {",
               "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec y(5); for (arma::uword i = 0; i < 5; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", y); }",
               "Data summaries(const Data &data)",
               "{ arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }", "}",
               "algorithm e { sequence = annealing(power, [0, 0.25, 0.5, 1]) }"), f)
  z = suppressMessages(ilike::IENKI(ilike::compile(f), results_name = name, number_of_ensemble_members = 20000, seed = 1))
  expect_equal(as.numeric(z), dnorm(mean(y), 0, sqrt(1 + 1/5), log = TRUE), tolerance = 0.03)
  output = ilike::load_enk_output(name)
  final = output$Value[output$Target == max(output$Target)]
  expect_lt(abs(mean(final) - mean(y)/(1 + 1/5)), 0.02)   # (the Monte Carlo error is about 0.003)
  expect_equal(var(final), 1/6, tolerance = 0.05)
})

# An adaptive sequence with a point between 0 and 1: where that point was
# reached without a bisection and the next was not, the bisection started again
# from the point before, so increments of 1.5 in all were applied. Exact:
# theta ~ N(0, 1), y = 0 ~ N(theta, 1), so the posterior is N(0, 1/2).
test_that("an adaptive IENKI applies the likelihood once, whatever the points of its schedule", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  schedules = c("[0, 1]", "[0, 0.5, 1]", "[0, 0.3, 0.6, 1]")
  writeLines(c("data { y = 0 }", "model {", "  theta ~ norm(0, 1)", "  factor o = linear_gaussian(y, theta, 1, 1)", "}",
               paste0("algorithm s", 1:3, " { sequence = annealing(power, ", schedules, ")\n  target = cess(0.93) }")), f)
  r = ilike::compile(f)
  for (k in 1:3)
  {
    name = basename(tempfile("enki_schedule_"))
    z = as.numeric(suppressMessages(ilike::IENKI(r, results_name = name, algorithm = paste0("s", k), number_of_ensemble_members = 20000, seed = 1)))
    output = ilike::load_enk_output(name)
    unlink(name, recursive = TRUE)
    final = output$Value[output$Target == max(output$Target)]
    expect_lt(abs(z - dnorm(0, 0, sqrt(2), log = TRUE)), 0.03)
    expect_lt(abs(var(final) - 0.5), 0.03)
  }
})

# A factor the update cannot use was left out of the likelihood without a
# message (z ~ norm(theta, 1) beside a linear Gaussian factor).
test_that("the Kalman methods refuse a factor they would leave out", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  quiet = function(expr) suppressMessages(expr)
  writeLines(c("data { y = 0.5; z = 2.0 }", "model {", "  theta ~ norm(0, 1)", "  factor o = linear_gaussian(y, theta, 1, 1)",
               "  z ~ norm(theta, 1)", "}", "algorithm all { }", "algorithm chosen { likelihood = [o] }"), f)
  r = ilike::compile(f)
  expect_error(quiet(ilike::IENKI(r, algorithm = "all", number_of_ensemble_members = 20, seed = 1)), "cannot be used by this method, which would leave it out")
  # (left out on purpose: the evidence of y alone)
  expect_lt(abs(as.numeric(quiet(ilike::IENKI(r, algorithm = "chosen", number_of_ensemble_members = 20000, seed = 1))) - dnorm(0.5, 0, sqrt(2), log = TRUE)), 0.03)
  ssm = function(extra) {
    writeLines(c("data { y = [0.5, 1.0, 0.2]; z = [2, 2, 2] }", "cpp {",
                 "double lz(const Parameters &p, const Data &d) { return -0.5*std::pow(d[\"z\"][0] - p[\"x\"][0], 2.0); }",
                 "double nonneg(const Parameters &p) { return (p[\"x\"][0] >= 0.0) ? 0.0 : -arma::datum::inf; }", "}", "model {",
                 "  x ~ norm(0, 1)", extra, "  transition x = linear_gaussian(0.9, 0.5)", "  factor o = linear_gaussian(y, x, 1, 1)",
                 "  time = ssm(index = i, first_index = 0, last_index = 2, time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"), f)
    ilike::compile(f)
  }
  r = ssm("  factor o2 = density(log = cpp::lz)")
  expect_error(quiet(ilike::KF(r)), "o2 cannot be used by this method")
  expect_error(quiet(ilike::EnKF(r, number_of_ensemble_members = 20, seed = 1)), "o2 cannot be used by this method")
  r = ssm("  prior p = density(log = cpp::nonneg)")
  expect_error(quiet(ilike::KF(r)), "p is a prior given by its log density alone")
  expect_error(quiet(ilike::EnKF(r, number_of_ensemble_members = 20, seed = 1)), "p is a prior given by its log density alone")
})

test_that("IENKI says that it does not use an ABC factor's tolerance", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1.2 }", "model {", "  m ~ norm(0, 1)",
               "  factor f = sbi(gaussian_abc(number_of_points = 1, tolerance_variable = epsilon, tolerance = 3), simulate = cpp::s, data = y)", "}",
               "cpp {", "Data s(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", rnorm(rng, p[\"m\"][0], 0.5)); }", "}"), f)
  recipe = ilike::compile(f)
  expect_message(ilike::IENKI(recipe, number_of_ensemble_members = 50, seed = 1), "IENKI: the tolerance of gaussian_abc is not used", fixed = TRUE)
})

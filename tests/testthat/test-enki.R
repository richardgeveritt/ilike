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
  z = ilike::IENKI(ilike::compile(f), results_name = name, number_of_ensemble_members = members, seed = 1)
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
    writeLines(c("ilike 1.0", data, "model {", latent, factors, "}", algorithm), f)
    suppressMessages(ilike::compile(f))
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

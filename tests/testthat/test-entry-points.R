# The core's description of the functions that run a model (src/entry_points.cpp)
# against those functions: neither can change without the other. And the settings
# of an algorithm section, which the core matches with it. No model is compiled.

# arguments that are not options of a run: what is run, and how it is compiled
not_options = c("recipe", "algorithm", "external_packages", "julia_bin_dir", "julia_required_libraries", "verify_cpp_function_types",
                "keep_temporary_recipe_code", "model_parameter_list", "algorithm_parameter_list", "fixed_parameter_list", "...")
# those whose default is the front end's: R's is the working directory, and an option of R's
front_end = c("results_path", "progress")

test_that("the core describes each function's arguments, in order and with their defaults", {
  described = ilike:::entry_points_table()
  expect_setequal(names(described), c("MCMC", "unbiased_MCMC", "IS", "SMC_with_MCMC", "SMC_marginal", "SMC", "PF", "KF", "EnKF", "IENKI", "MFDS", "Laplace",
                                      "INLA", "evaluate_log"))
  # (SMC gives its other arguments to one of the two samplers, so it has the options of both)
  expect_identical(names(described$SMC$options), names(described$SMC_with_MCMC$options))
  expect_true(all(names(described$SMC_marginal$options) %in% names(described$SMC$options)))
  for (entry in setdiff(names(described), "SMC"))
  {
    arguments = formals(getExportedValue("ilike", entry))
    options = described[[entry]]$options
    expect_identical(names(options), setdiff(names(arguments), not_options), label = entry)
    expect_identical(described[[entry]]$passes_others_to != "", "..." %in% names(arguments), label = entry)
    for (name in names(options))
    {
      where = paste0(entry, "(", name, ")")
      option = options[[name]]
      expect_identical(names(option), c("type", "needed", "default", "in_section", "help"), label = where)
      expect_true(option$type %in% c("number", "whole number", "logical", "text", "texts", "numbers", "values", "points"), label = where)
      expect_match(option$help, "^[^ ].*[.]$", label = where)
      expect_identical(option$needed, identical(arguments[[name]], quote(expr = )), label = where)
      if (!option$needed && !(name %in% front_end))
        expect_equal(option$default, eval(arguments[[name]], baseenv()), label = where)
      expect_identical(option$in_section, !(name %in% c("results_name", "results_path", "constants")), label = where)
    }
  }
})

test_that("no setting of a section could mean two options of one function", {
  for (entry in names(described <- ilike:::entry_points_table()))
    expect_identical(anyDuplicated(unlist(lapply(names(described[[entry]]$options), ilike:::setting_aliases))), 0L, label = entry)
})

test_that("a section's setting is matched by an option's name or its short form", {
  expect_identical(ilike:::setting_aliases("number_of_particles"), c("number_of_particles", "particles"))
  expect_identical(ilike:::setting_aliases("smc_iterations_to_store"), c("smc_iterations_to_store", "iterations_to_store"))
  for (name in c("iterations_to_store", "seed", "x1_iterations_to_store", "_iterations_to_store", ""))
    expect_identical(ilike:::setting_aliases(name), name)
  set = function(...) ilike:::options_set_by_section(...)
  expect_identical(set("SMC_with_MCMC", c("particles", "iterations_to_store", "seed", "rounds"), character(0), FALSE),
                   c("number_of_particles", "smc_iterations_to_store", "seed", "rounds"))
  # given in the call; another function's; one that a section may not set
  expect_identical(set("MCMC", c("thin", "particles", "burn_in"), "thin", FALSE), c("", "", "burn_in"))
  expect_identical(set("evaluate_log", c("results_name", "particls", "seed"), character(0), TRUE), c("", "", "seed"))
  expect_identical(set("KF", character(0), character(0), FALSE), character(0))
})

test_that("a setting that no function has is refused as R's own error, with the settings of this one", {
  refusal = function(entry, setting) tryCatch(ilike:::apply_algorithm_settings(entry, stats::setNames(list(1), setting), character(0), new.env()),
                                              error = function(e) e)
  e = refusal("KF", "steady_sate")
  expect_identical(class(e), c("simpleError", "error", "condition"))
  expect_null(conditionCall(e))
  expect_identical(conditionMessage(e), paste0("The setting steady_sate in the algorithm section is not a setting of this algorithm, or of any other ",
                                               "(settings of this one: iterations_to_store, steady_state, write_to_file_at_each_iteration)."))
  # (Laplace gives what it does not know to maximise)
  expect_match(conditionMessage(refusal("Laplace", "drws")), "grain_size, derivatives, ...).", fixed = TRUE)
  # a section may not name the results, nor give the constants
  expect_match(conditionMessage(refusal("MCMC", "results_name")), "The setting results_name in the algorithm section is not a setting", fixed = TRUE)
})

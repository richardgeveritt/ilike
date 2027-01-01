# What the core holds about the functions that run a model (src/entry_points.cpp):
# the options of each, which test-entry-points.R holds against the arguments here.

# What a function of the core returned, or the error that it refused with, raised
# as R's own (or_refusal() in src/r_interface.cpp), after what it had to tell the user
from_core <- function(value, tell = TRUE)
{
  told = if (tell) attr(value, "told")
  for (k in seq_along(told))
    if (names(told)[k] == "warning") warning(told[[k]], call. = FALSE) else message(told[[k]])
  if (inherits(value, "ilike_refusal"))
    stop(value[1], call. = FALSE)
  value
}

# Run-time settings from the chosen algorithm section: each sets the argument of
# the same name (or short name), unless it was given in the call
# (dev/ilike-language.md 4.7). entry: the function, by its name in the core;
# given: the names of the arguments in the call; env: the calling function's
# environment. unknown: "refuse" (an algorithm runner: a setting that no algorithm
# has is a typo) or "ignore" (evaluate_log: it borrows the section of whatever
# algorithm the file runs, so it takes the settings it has, seed above all, and
# leaves the algorithm's own, particles and so on, to that algorithm; C1661).
apply_algorithm_settings <- function(entry, settings, given, env, unknown = "refuse")
{
  if (length(settings) == 0)
    return(invisible(NULL))
  keys = names(settings)
  set = from_core(options_set_by_section(entry, keys, as.character(given), unknown == "ignore"))
  for (k in which(set != ""))
    assign(set[k], settings[[keys[k]]], envir = env)
  invisible(NULL)
}

# The run that a call of one of the package's functions asks for, prepared: what the function runs
# next, and (describe = TRUE) what write_algorithm() writes out.
#
# entry: the function, by its name in the core; call: match.call() of it; frame: its environment (for
# a description, call_frame()'s). Only the arguments given are looked at, each when it is needed.
prepare_call <- function(entry, call, frame, describe = FALSE)
{
  given = names(call)[-1]
  refuse_old_parameter_lists(given)
  constants = if ("constants" %in% given) frame$constants else list()
  algorithm = if ("algorithm" %in% given) frame$algorithm
  recipe = frame$recipe
  # (MIS-1, MIS-2, MIS-5) a proposal given in the call replaces the section's
  replaced = ("proposal" %in% given) && !is.null(frame$proposal)
  if (replaced || !is.list(recipe))
  {
    compiled = function(files) do.call(compile, c(list(filenames = files, constants = constants), mget(intersect(compile_arguments, given), envir = frame)))
    if (replaced)
      recipe = with_proposal_override(recipe, algorithm, frame$proposal, compiled)
    if (is.character(recipe))
      recipe = compiled(recipe)
    else if (!is.list(recipe))
      stop('"recipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.', call. = FALSE)
  }

  # what R adds for some (written out, and not put together, as every short call comes this way)
  starting_values = values = check = NULL
  checked = FALSE
  not_options = not_options_of_a_run
  if (entry == "Laplace")
  {
    not_options = c("recipe", "algorithm", compile_arguments, given[!(given %in% names(formals(Laplace)))])
    values = if ("initial_values" %in% given) frame$initial_values
    checked = isTRUE(.ilike_env$laplace_for_inla)
  }
  else if ("initial_values" %in% given)
    # where chains start: asked for when the core needs it, for MCMC() once the seed is settled
    # (drawn in the call, the values follow it)
    starting_values = if (entry == "MCMC") function(seed) evaluate_with_seed(recipe, seed, frame$initial_values) else function(seed) frame$initial_values
  if (entry == "SMC_with_MCMC")
    check = function(run) check_run_sequence(run, algorithm, constants, "SMC_with_MCMC")
  run = prepare_run(entry, recipe, algorithm, mget(given[!(given %in% not_options)], envir = frame), starting_values, values, check,
                    if (describe) more_described(entry, recipe, values), checked, frame, describe)
  if (!describe && (entry %in% c("MFDS", "Laplace"))) # (which run it in parts)
    run$original = recipe
  run
}

# What write_algorithm() needs besides what every run has: a function of the run and its description
more_described <- function(entry, recipe, values)
  switch(entry,
    unbiased_MCMC = function(run, d) list(initial_values = d$options$initial_values),
    MFDS = function(run, d) if (isTRUE(d$options$hierarchical)) list(original = recipe, initial_values = d$initial_values),
    Laplace = function(run, d)
      list(for_moves = if (d$options$optimisers) laplace_moves_only(recipe, run$front_end_part$section), section = run$front_end_part$section, initial_values = values))

# what compile() is given by the functions that take a file
compile_arguments = c("external_packages", "julia_bin_dir", "julia_required_libraries", "verify_cpp_function_types", "keep_temporary_recipe_code")
not_options_of_a_run = c("recipe", "algorithm", "proposal", "initial_values", compile_arguments)

# A run of an entry point: prepared here, and run by run_prepared(). (INLA() prepares its own.)
#
# entry: its name in the core; recipe: compiled; options: the arguments given in the call, by name.
# starting_values, values: a function that gives them, called when they are needed, and the values at
# which a model is evaluated or a search starts. check: a function of the prepared run, called before
# it is described or run. also_described: a function of the run and its description, giving more of
# what write_algorithm() needs. settings_checked: the section is another method's, which has checked
# its settings. frame: the function that runs it, whose end reports differential equations without a
# solution. describe: nothing is to be run: the result is a list of what the sampler would be given,
# every setting as it would be used.
prepare_run <- function(entry, recipe, algorithm, options, starting_values = NULL, values = NULL, check = NULL, also_described = NULL,
                        settings_checked = FALSE, frame = parent.frame(), describe = FALSE)
{
  if (!isTRUE(getOption("ilike.mixture_gaussian", TRUE)))
    recipe$mixture_gaussian = FALSE # (internal, for tests: as in prepare_recipe())
  if (!is.null(algorithm))
    algorithm = as.character(algorithm)
  # (in the old format, which names no language, a sequence's arguments are expressions of R)
  if (is.null(recipe[["language"]]))
    recipe$ilike_evaluated_sequences = list(smc_sequence = get_smc_sequences(recipe, options$constants), enk_sequence = get_enk_sequences(recipe, options$constants))
  constants = options$constants
  options$constants = NULL
  if (!is.null(options$results_path))
    options$results_path = path.expand(options$results_path)
  if (is.numeric(options$results_name) && !anyNA(options$results_name))
    options$results_name = as.character(options$results_name)
  defaults = list(progress = getOption("ilike.progress", interactive()), results_path = if (!is.null(options$results_name)) getwd(),
                  new_seed = .ilike_env$frozen_seed) # (NULL but in a comparison of two versions, for runs without a seed)
  threads = number_of_threads()
  run = compiled_as_needed(recipe, constants, function(recipe, constants, can_compile_again)
    prepare_run_in_core(entry, recipe, algorithm, constants, options, defaults,
                        list(seed_chosen = if (draws_in_r(recipe)) function(seed) set.seed(r_seed(seed)),
                             starting_values = starting_values,
                             may_replace = if (interactive()) may_replace_results),
                        values, threads, can_compile_again, describe, settings_checked))
  run$recipe = run$recipe_used
  set_model_state(run)
  if (!is.null(check))
    check(run)
  if (describe)
  {
    d = run$description
    number = d$options[["number_of_particles"]]
    for (name in c("number_of_importance_points", "number_of_ensemble_members"))
      if (is.null(number))
        number = d$options[[name]]
    described = list(name = entry, algorithm = algorithm, settings = d$settings, recipe = d$recipe, constants = d$constants,
                     fixed = if (entry == "IS") d$recipe$held_values else list(), number_of_particles = number, initial_values = d$initial_values)
    if (!is.null(also_described))
    {
      also = also_described(run, d)
      described[names(also)] = also
    }
    return(c(described, d$options[!(names(d$options) %in% c("constants", "initial_values", "results_name", "results_path"))]))
  }
  # (a run that may be made several times is held until the function that runs it ends, with its folder)
  if (!is.null(run$front_end_part) && (run$results_directory != ""))
    do.call("on.exit", list(as.call(list(release_prepared, run$run)), add = TRUE), envir = frame)
  if (length(run$ode_solvers) > 0)
    watch_odes(unique(vapply(run$ode_solvers, function(s) s[[1]], character(1))), frame)
  run
}

# What prepare(recipe, constants, can_compile_again) of the core returns, once the model has been
# compiled with the constants it needs: constants that are fixed when compiling and are given other
# values need it compiled again, which is done here. The recipe that was used is added to it.
compiled_as_needed <- function(recipe, constants, prepare)
{
  if (!is.list(constants))
    constants = as.list(constants)
  repeat
  {
    prepared = from_core(prepare(recipe, constants, TRUE))
    if (is.null(prepared$compile_again))
      break
    constants = prepared$given
    again = recompile_with_constants(recipe, constants, vapply(prepared$compile_again, constant_text, character(1), given = constants))
    if (is.null(again))
    {
      prepared = from_core(prepare(recipe, constants, FALSE), tell = FALSE)
      break
    }
    recipe = again
  }
  prepared$recipe_used = recipe
  prepared
}

# What the models' compiled code, which R loaded, is told before a run
set_model_state <- function(prepared)
{
  set_run_constants(prepared$constant_setters, prepared$read_constants)
  for (s in prepared$ode_solvers)
    do.call(model_set_ode_solver, c(list(.ilike_env$ode_models[[s[[1]]]]), s[-1]))
}

# The same once more, after another run was made between the preparation of this one and its start
set_state_again <- function(run, recipe, seed)
{
  set_model_state(run)
  if (draws_in_r(recipe))
    set.seed(r_seed(seed))
}

# The arguments given in a call of an entry function, by name, but for those that are not
# options of the run, and those in but. call: match.call(); frame: the function's environment
options_given <- function(call, frame, but = character(0))
{
  given = names(call)[-1]
  mget(given[!(given %in% c(not_options_of_a_run, but))], envir = frame)
}

# The number of threads that RcppParallel is set to use (RcppParallel::setThreadOptions)
number_of_threads <- function()
{
  threads = suppressWarnings(as.integer(Sys.getenv("RCPP_PARALLEL_NUM_THREADS", "")))
  if (is.na(threads) || (threads < 1)) RcppParallel::defaultNumThreads() else threads
}

may_replace_results <- function(folder)
  isTRUE(utils::askYesNo(paste("Results directory ",folder," already exists.\nDo you want to delete this directory just for the sake of getting some new results?\nCAUTION: this operation is not reversible!",sep="")))

# The recipe that an entry function was given, compiled if it is the name of a file or more.
# ...: what compile() takes besides
compiled_recipe <- function(recipe, constants, ...)
{
  if (is.character(recipe))
    return(compile(filenames = recipe, constants = constants, ...))
  if (!is.list(recipe))
    stop('"recipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.', call. = FALSE)
  recipe
}

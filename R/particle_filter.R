#' Particle filter
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs (the iterationK/factorJ_* files used to load nested output, e.g. the states of a particle filter inside particle marginal MH). FALSE writes only the points, weights and evidence.
#' @param number_of_particles The number of particles.
#' @param parallel (optional) If TRUE, each step's particles are moved and weighted in parallel threads, in chunks of grain_size (the number of threads is set by RcppParallel::setThreadOptions). The results are exactly those of a sequential run. Sharing out each step costs a few tens of microseconds, so a cheap model gains only with about a thousand particles or more (fewer when the threads are limited to the computer's fast cores); a costly transition or measurement gains with fewer particles.
#' @param smc_iterations_to_store (optional) The number of iterations of filter output stored in memory as the algorithm is running (cannot be fewer than 2).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each filtering step (TRUE/FALSE)?
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()): shown in interactive sessions only.
#' @param grain_size (optional) The number of particles moved and weighted together (default 64). Each chunk of particles has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there are more particles than grain_size (and not on whether the run is parallel).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param random_numbers (optional) Where the particles' random numbers come from: "independent" (default) or "rqmc" (sequential quasi-Monte Carlo, Gerber and Chopin 2015: at each step the particles are sorted along a Hilbert curve, and their resampling and moves take the points of a scrambled Sobol' point set, which usually makes the estimate much less variable for the same number of particles; best with a power of 2 particles). Needs the bootstrap filter (no proposal of its own, no look-ahead or twisting) and every random draw of the particles to be a built-in Gaussian (a norm or mvnorm prior on the state, linear_gaussian or nonlinear_gaussian transitions); the particles are resampled at every step, so no resampling scheme may be given; not available with parallel = TRUE. Set in a section with random_numbers = rqmc.
#' @param scramble (optional) With random_numbers = "rqmc": "owen" (default; nested uniform scrambling) or "shift" (a random digital shift, cheaper but usually less accurate).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the log marginal likelihood. Also the attributes "relative_variance", an estimate from this single run of the variance of the evidence estimate divided by the evidence squared (Lee and Whiteley, 2018), valid when the particles are resampled multinomially (resampling_scheme = multinomial) and NA, with a note, when another scheme resampled them (it is then much too small); "distinct_ancestors", the number of distinct initial particles the final particles descend from (when it is 1 the estimate is 1 whatever the run); and, where it applies, "variance_note".
#' @export
PF = function(recipe,
                           results_name = "",
                           results_path = getwd(),
                           write_factor_output = TRUE,
                           number_of_particles,
                           parallel = FALSE,
                           smc_iterations_to_store = 2,
                           write_to_file_at_each_iteration = TRUE,
                           constants = list(),
                           external_packages = c(),
                           julia_bin_dir="",
                           julia_required_libraries=c(),
                           verify_cpp_function_types=FALSE,
                           keep_temporary_recipe_code=FALSE,
                           seed = NULL,
                           grain_size = 64,
                           progress = getOption("ilike.progress", interactive()),
                           algorithm = NULL,
                           random_numbers = "independent",
                           scramble = "owen",
                           model_parameter_list,
                           algorithm_parameter_list,
                           fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))

  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     constants = constants,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop('"Receipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  # a recipe in the ilike language: the algorithm to run, and the constants
  # with the file's defaults (dev/ilike-language.md)
  prepared = prepare_recipe(recipe, algorithm, constants)
  recipe = prepared$recipe
  constants = prepared$constants
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))

  # parallel = TRUE: refuse models that call R; pass the number of threads
  recipe = prepare_parallel(recipe, parallel)
  # progress bar for this run (read in C++, apply_output_options)
  recipe$show_progress = isTRUE(progress)

  # Read in C++ (apply_output_options).
  recipe$write_factor_output = write_factor_output
  # Read in C++ (sequential quasi-Monte Carlo when "rqmc").
  recipe$pf_random_numbers = as.character(random_numbers)
  recipe$pf_scramble = as.character(scramble)

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  seed_given = !is.null(seed)
  if (is.null(seed))
  {
    seed = ilike_rdtsc()
  }

  set.seed(r_seed(seed))

  # Sort filter method.
  filter_method = get_method(recipe,"ssm")

  if (is.null(filter_method))
  {
    stop("No ssm provided: particle filter failed.")
  }

  # # Adaptive resampling method.
  # adaptive_resampling_method = get_method(recipe,"adaptive_resampling")
  #
  # if (is.null(adaptive_resampling_method))
  # {
  #   print("No method set for adaptive resampling: defaulting to resampling whenever the ESS drops below the number of particles.")
  #   adaptive_resampling_method = list(method='ess',values=as.list(paste(number_of_particles)))
  # }

  # (write_algorithm() stops here, and describes the run from these)
  prepared_run("PF", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants,
               algorithm_parameters = list(), fixed = list(), number_of_particles = number_of_particles,
               random_numbers = random_numbers, seed = if (seed_given) seed else NULL)

  return(do_particle_filter(recipe,
                            constants,
                            proposal_constants(recipe, constants),
                            number_of_particles,
                            smc_iterations_to_store,
                            write_to_file_at_each_iteration,
                            parallel,
                            grain_size,
                            results_directory,
                            seed))
}

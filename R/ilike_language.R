# The ilike language in the R binding (dev/ilike-language.md; dev/plan.md
# 3.14, I3b). The parser and the lowering are in C++ (shared by the bindings);
# here the user's C++ functions are compiled (through the same code
# generation and cache as the old format) and put into the recipe.

# TRUE if x is the placeholder of a user function, {ilike_function, role}
is_function_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && identical(sort(names(x)), c("ilike_function", "role"))
}

# The name under which a model hands over a function used in a role
placeholder_name <- function(function_name, role)
{
  paste(function_name, role, sep = "_")
}

# Replace the placeholders of a list by the compiled functions (functions: those of
# model_from_library(), by name); where the role's signature has several forms, set
# the parent's "type" to the form. A function in another language has a C++
# function that stands for it (src/model_source.cpp), named by its number.
replace_placeholders <- function(x, functions, types)
{
  if (!is.list(x))
    return(x)
  for (k in seq_along(x))
  {
    item = x[[k]]
    if (!is.list(item))
      next
    name = NULL
    if (is_function_placeholder(item))
      name = placeholder_name(item$ilike_function, item$role)
    else if (is_foreign_placeholder(item))
      name = if (!is.null(item$cpp_name)) item$cpp_name else paste0("ilike_foreign_", item$number)
    else if (is_finite_difference_placeholder(item))
      name = paste0("ilike_foreign_", item$log$number, "_gradient")
    if (is.null(name))
    {
      x[[k]] = replace_placeholders(item, functions, types)
      next
    }
    # (its name in the file, for write_algorithm(): kept by the pointer, of which there is one for each role)
    x[[k]] = if (is.null(item$ilike_function)) functions[[name]] else structure(functions[[name]], ilike_function = item$ilike_function)
    type = types[[name]]
    if (!is.null(type) && type != 0)
      x[["type"]] = type
  }
  x
}

# compile() for files in the ilike language
compile_ilike_language <- function(filenames, texts, keep_temporary_recipe_code = FALSE, given_values = list(),
                                   external_packages = c(), julia_bin_dir = "", julia_required_libraries = c(),
                                   active_subspace_given = FALSE)
{
  # (C2520) what compiling again with other constants needs (prepare_recipe)
  source = list(filenames = filenames, texts = texts, given = given_values, external_packages = external_packages,
                julia_bin_dir = julia_bin_dir, julia_required_libraries = julia_required_libraries)
  # (named values given for constants: what must be known when compiling,
  # such as the elements of moves on elements, uses them)
  # (C2520: a list is an imported file's constants, by the import's name)
  import_given = given_values[vapply(given_values, is.list, logical(1))]
  given_values = given_values[!vapply(given_values, is.list, logical(1))]
  given_constants = given_values[names(given_values) != ""]
  # (C2650) compiled for a file that imports it: that file's variables
  if (length(.ilike_env$importing_variables) > 0)
    given_constants[["ilike_importing_variables"]] = .ilike_env$importing_variables
  lowered = ilike_language_lower(texts, filenames, if (length(given_constants) > 0) given_constants else NULL)
  # (AS2a) A and B of reparameterise theta = active_subspace(…), given to the
  # second lowering only: not constants of the model
  if (length(given_values) > 0 && !is.null(names(given_values)))
    given_values = given_values[!startsWith(names(given_values), "ilike_active_subspace_")]
  # (notes from the lowering: gradients by finite differences, dev/plan.md 3.10)
  for (note in unlist(lowered$notes))
    message(note)
  # (an imported file's names may be the importing file's)
  if (!isTRUE(.ilike_env$importing))
    for (note in unlist(lowered$undefined))
      message(note)
  # (path-sampling.md PS-8) warnings from the lowering (e.g. a sequence's
  # factors = [...] that leaves out a factor reading its variable)
  for (w in unlist(lowered$warnings))
    warning(w, call. = FALSE)
  # (internal, for tests and as a way out: options(ilike.plate_factors = FALSE)
  # evaluates factors from model statements whole, as in I4a)
  if (!isTRUE(getOption("ilike.plate_factors", TRUE)) && is.list(lowered$recipe$factor))
    for (k in seq_along(lowered$recipe$factor))
      if (is.list(lowered$recipe$factor[[k]]))
        lowered$recipe$factor[[k]]$plate = NULL
  # (internal, for tests: options(ilike.in_place_moves = FALSE) makes scans of
  # moves on elements through proposed particles, as in I4c-1)
  if (!isTRUE(getOption("ilike.in_place_moves", TRUE)))
    lowered$recipe$in_place_moves = FALSE

  # functions in other languages (I5): their code loaded into R (Python
  # through reticulate, Julia through JuliaCall), where the model calls them
  # back (call_r_function() in src/r_interface.cpp)
  load_foreign_code(lowered, julia_bin_dir, julia_required_libraries)
  constants = lowered$constants
  if (is.null(constants)) constants = list()
  given = names(given_values)
  if (length(given_values) > 0 && (is.null(given) || all(given == "")) &&
      length(lowered$declared_constants) > 0 && all(grepl("^p[0-9]+$", lowered$declared_constants)))
    names(given_values) = paste("p", seq_along(given_values), sep = "")
  for (name in names(given_values))
    if (name != "")
      constants[[name]] = given_values[[name]]
  # (a constant's name in a call to another language is replaced by its value)
  foreign = lapply(lowered$foreign, function(p) {
    if (is_finite_difference_placeholder(p))
      p$log$expression = substitute_constants(p$log$expression, constants, p$log$constants)
    else
      p$expression = substitute_constants(p$expression, constants, p$constants)
    p
  })

  # the constants whose values are fixed now, when compiling (those used in
  # model statements, in moves on elements and in calls to other languages),
  # kept with the recipe so that a run given another value can refuse it
  # (prepare_recipe) rather than silently use the compiled one
  fixed_names = unique(c(lowered$model_constants, lowered$element_constants))
  for (p in lowered$foreign)
    fixed_names = union(fixed_names, if (is_finite_difference_placeholder(p)) p$log$constants else p$constants)
  compiled_constants = constants[intersect(fixed_names, names(constants))]

  # (ilike.h included dqrng until 0.0.284.43)
  if (grepl("\\bdqrng::", lowered$user_code) && !grepl("#include *<(dqrng|xoshiro)", lowered$user_code))
    stop("The model's C++ uses dqrng, which ilike no longer includes. Add these two lines at the start of its cpp section: ",
         "// [[Rcpp::depends(dqrng)]] and #include <dqrng_generator.h>. (ilike's own generator, rng, is the same one: it needs neither.)", call. = FALSE)

  # the model's C++, written by the core (src/model_source.cpp), which checks the
  # author's functions against the roles they are used in
  lowered$foreign = foreign
  source_code = model_source(lowered[intersect(c("foreign", "user_code", "generated_code", "functions", "headers", "mentioned", "outer_constants",
                                                 "model_constants", "names_its_file", "solves_odes"), names(lowered))],
                             lapply(constants[intersect(lowered$model_constants, names(constants))], function(value) {
                               value = as.matrix(value)
                               if (is.numeric(value)) storage.mode(value) = "double"
                               value
                             }))
  types = source_code$types
  cpp_constants = source_code$constants # (what the C++ reads as parameters["name"])
  constants_setter = NULL
  ode_setter = NULL
  functions = list()
  if (length(types) > 0)
  {
    model_for_compilation_name = tempfile(pattern = "ilike_language_", fileext = ".cpp")
    if (!keep_temporary_recipe_code)
      on.exit(unlink(model_for_compilation_name), add = TRUE)
    else
      message("Generated C++ code: ", model_for_compilation_name)
    # (what R adds: the address of the model's registration function)
    writeLines(c("// [[Rcpp::depends(ilike)]]",
                 source_code$text,
                 "#ifndef ILIKE_WITHOUT_R // (the address of it)",
                 "// [[Rcpp::export]]",
                 "SEXP ilike_model_entry() { return Rcpp::XPtr<ilike::ModelRegister>(new ilike::ModelRegister(&ilike_model_register), true); }",
                 "#endif",
                 ""),
               model_for_compilation_name)
    source_generated_cpp(model_for_compilation_name, filenames)
    model = model_from_library(get("ilike_model_entry", envir = globalenv())(), lapply(source_code$foreign, foreign_function))
    functions = model$functions
    # the file named in the generated code's messages (C208: kept out of the
    # code, so that the compile cache does not depend on the path)
    if (lowered$names_its_file)
      model_set_file(model$library, lowered$element_file)
    # (the models that are told something before a run, by a key)
    if (lowered$solves_odes)
    {
      ode_setter = paste0("model_", length(.ilike_env$ode_models) + 1)
      .ilike_env$ode_models[[ode_setter]] = model$library
    }
    if (length(cpp_constants) > 0)
    {
      constants_setter = paste0("model_", length(.ilike_env$models_with_constants) + 1)
      .ilike_env$models_with_constants[[constants_setter]] = model$library
    }
  }

  recipe = with_importing_variables(lowered$variables, setdiff(lowered$mentioned, lowered$declared_constants),
                                    resolve_modules(replace_placeholders(lowered$recipe, functions, types), import_given))
  recipe$algorithms = replace_placeholders(lowered$algorithms, functions, types)
  # (the file's defaults, with the values given to compile() (C2520): a run's
  # own values override them)
  recipe$constants = lowered$constants
  for (name in intersect(names(given_values), lowered$declared_constants))
    recipe$constants[[name]] = given_values[[name]]
  recipe$declared_constants = lowered$declared_constants
  recipe$outer_constants = lowered$outer_constants # (C2650)
  recipe$compiled_constants = compiled_constants
  if (!is.null(constants_setter))
    recipe$cpp_constants = list(setter = constants_setter, names = cpp_constants, declared = intersect(cpp_constants, lowered$declared_constants))
  recipe$ode_setter = ode_setter
  # (IF1 (d), (e)) the declared parameters and the constants' types, checked at run time
  recipe$declarations = lowered$declarations
  recipe$factor_names = lowered$factor_names # (GB2) the factors' names by number
  recipe$power_is_a_variable = lowered$power_is_a_variable # (C5190) the model has a variable called power
  recipe$fixed_sizes = lowered$fixed_sizes # (S2-a) the data whose size the model fixes when compiling
  recipe$loop_sizes = lowered$loop_sizes # (state-space.md RS) the data read to their end by loops over a number
  recipe$flat_priors = lowered$flat_priors # (C2600) the parameters with an improper flat prior
  recipe$intrinsic_priors = lowered$intrinsic_priors # the parameters with a besag or gmrf prior (improper when intrinsic: its draws are zeros)
  recipe$variable_supports = lowered$variable_supports # (path-sampling.md PS-4) the parameters' supports, for bridge_sampling
  recipe$constant_types = lowered$constant_types
  recipe$language = "ilike"
  recipe$uses_r_functions = isTRUE(lowered$uses_foreign)
  recipe = resolve_integrations(recipe)

  # (AS2a) reparameterise theta = active_subspace(…): this recipe is the model
  # in theta as written; the subspace is estimated from it (the likelihood's
  # gradients at prior draws, C423), and the file is lowered and compiled
  # again with A and B
  request = lowered$active_subspace_request
  if (!is.null(request) && !active_subspace_given)
  {
    estimate = active_subspace(recipe, request$variable, draws = request$draws, k = request$k, seed = request$seed,
                               constants = given_values)
    given = c(given_values, list(ilike_active_subspace_A = estimate$A, ilike_active_subspace_B = estimate$B))
    recipe = compile_ilike_language(filenames, texts, keep_temporary_recipe_code = keep_temporary_recipe_code,
                                    given_values = given, external_packages = external_packages,
                                    julia_bin_dir = julia_bin_dir, julia_required_libraries = julia_required_libraries,
                                    active_subspace_given = TRUE)
    recipe$active_subspace = estimate[c("values", "vectors", "k", "A", "B", "C")]
  }
  # whether a run draws in R, there or in a file imported (draws_in_r()); its C++ alone is
  # noted apart, for parallel = TRUE (prepare_threads() in src/runs.cpp)
  # (the notes of imported files are inside the recipe: looked for only if there are any)
  imports = any(grepl("import", texts, fixed = TRUE))
  recipe$cpp_draws_in_r = cpp_draws_in_r(lowered$user_code) || (imports && recipe_uses_r_functions(recipe, "cpp_draws_in_r"))
  recipe$draws_in_r = recipe$cpp_draws_in_r || recipe$uses_r_functions || (imports && recipe_uses_r_functions(recipe))
  source$algorithms = names(recipe$algorithms)
  recipe$source = source
  recipe
}

# (C2650) The imported files compiled (code) with the variables of this file, and
# of those that import it: a constant of an imported file with the name of one
# takes its value from it. The names that this file's C++ mentions may be its
# variables too (a prior written as a function), or not: used for a file only
# where it compiles with them.
with_importing_variables <- function(variables, mentioned, code)
{
  before = list(.ilike_env$importing_variables, .ilike_env$importing_mentioned)
  on.exit({ .ilike_env$importing_variables = before[[1]]; .ilike_env$importing_mentioned = before[[2]] }, add = TRUE)
  .ilike_env$importing_variables = union(before[[1]], variables)
  .ilike_env$importing_mentioned = union(before[[2]], mentioned)
  force(code)
}

# (C2650) What of an imported file cannot take a value that changes during the
# run: its algorithm's settings and built-ins' arguments, read once when the run
# is set up, and the Kalman filter's initial state
refuse_varying_uses <- function(inner, settings, type, alias)
{
  names = inner$outer_constants
  if (length(names) == 0)
    return(invisible(NULL))
  refuse = function(name, use)
    stop("In the imported file ", alias, ", ", name, " is the variable of the file that imports it, whose value changes during the run, but ", use,
         ". To keep the constant's own value there, give the constant another name.", call. = FALSE)
  given = function(x) unlist(rapply(list(x), function(v) v, classes = "character", how = "unlist"), use.names = FALSE)
  for (name in names)
  {
    if (name %in% given(settings))
      refuse(name, "a setting of its algorithm uses it, and the settings are read once")
    if (name %in% given(lapply(inner$method, function(m) lapply(m, function(e) if (is.list(e)) e[c("parameters", "values")] else NULL))))
      refuse(name, "an argument of a built-in function of its algorithm or time index uses it, and these are read once")
  }
  if (identical(sub("^ilike::", "", type), "kf") && any(vapply(inner$factor, function(f) is.list(f) && isTRUE(f$prior_reads_sequence), logical(1))))
    refuse(names[1], "the prior of the initial state reads it, and the Kalman filter's initial mean and covariance are numbers (pf(...) can)")
  invisible(NULL)
}

# (C2650) An imported file compiled for the file that imports it
compile_import <- function(path, given, alias)
{
  sure = .ilike_env$importing_variables
  perhaps = setdiff(.ilike_env$importing_mentioned, sure)
  before = .ilike_env$importing
  .ilike_env$importing = TRUE
  on.exit({ .ilike_env$importing_variables = sure; .ilike_env$importing = before }, add = TRUE)
  if (length(perhaps) > 0)
  {
    .ilike_env$importing_variables = c(sure, perhaps)
    inner = tryCatch(suppressMessages(compile(path, constants = given)), error = function(e) NULL)
    if (length(intersect(inner$outer_constants, perhaps)) > 0)
      return(inner)
    .ilike_env$importing_variables = sure
  }
  names_of = function(x) paste0(paste(x, collapse = ", "), if (length(x) == 1) " is" else " are")
  inner = tryCatch(compile(path, constants = given), error = function(e) {
    # (does it compile by itself? then what failed is a use that cannot vary)
    .ilike_env$importing_variables = NULL
    alone = tryCatch(suppressMessages(compile(path, constants = given)), error = function(e) NULL)
    taken = intersect(alone$declared_constants, sure)
    if (length(taken) > 0)
      stop(conditionMessage(e), "\n(", names_of(taken), " both a constant of the imported file ", alias, " and a variable of the file that ",
           "imports it, so the variable's current value is used. A value that changes during the run cannot be used everywhere a ",
           "constant can: to keep the constant's own value, give it another name.)", call. = FALSE)
    stop(e)
  })
  if (length(inner$outer_constants) > 0)
    message("In the imported file ", alias, ", ", names_of(inner$outer_constants), " the variable of the file that imports it, not the constant's value.")
  inner
}

# (C2520) A recipe compiled again with other values of constants that are fixed
# when compiling. What was added to the recipe since it was compiled (e.g.
# another data set) is kept. NULL when that cannot be done: a recipe whose
# algorithms are not those compiled.
recompile_with_constants <- function(recipe, given, changed)
{
  source = recipe$source
  if (is.null(source) || !identical(source$algorithms, names(recipe$algorithms)))
    return(NULL)
  for (f in imported_files(recipe))
    if (!file.exists(f$path) || !identical(unname(tools::md5sum(f$path)), f$md5))
      stop("The imported file ", f$path, " has changed (or gone) since the recipe was compiled, so the recipe cannot be compiled ",
           "again with ", paste(changed, collapse = " and "), ": call compile() again.", call. = FALSE)
  message("Compiling the model again with ", paste(changed, collapse = " and "), " (used where a value is fixed when compiling).")
  all_given = source$given
  for (name in names(given))
    all_given[[name]] = if (is.list(given[[name]]) && is.list(all_given[[name]])) utils::modifyList(all_given[[name]], given[[name]])
                        else given[[name]]
  new = compile_ilike_language(source$filenames, source$texts, given_values = all_given,
                               external_packages = source$external_packages, julia_bin_dir = source$julia_bin_dir,
                               julia_required_libraries = source$julia_required_libraries)
  for (name in setdiff(names(recipe), names(new)))
    new[name] = recipe[name]
  new
}

# The files a recipe imports, as they were when it was compiled
imported_files <- function(x)
{
  if (!is.list(x))
    return(list())
  own = if (!is.null(names(x)) && ("import_path" %in% names(x))) list(list(path = x[["import_path"]], md5 = x[["import_md5"]])) else list()
  c(own, unlist(lapply(unname(x), imported_files), recursive = FALSE))
}

# A constant's value in a message
short_value <- function(value)
{
  if (length(value) == 1) format(value) else paste0("(", length(value), " values)")
}

# integrate u with smc(…) (dev/plan.md 3.21, (c1)): the inner algorithm (its
# moves, sequence, termination, target and resampling, lowered as an algorithm
# section) prepared as SMC_with_MCMC prepares a file's algorithm, with the
# defaults it uses; the engine reads the methods from the factor
resolve_integrations <- function(recipe)
{
  # (dev/plan.md 3.22 U4) the inner models of distributions written as blocks
  # (x ~ unnormalised(...) { ... }): their moves prepared as for an algorithm,
  # for the general engine
  if (!is.null(recipe$unnormalised_engines))
  {
    for (x in names(recipe$unnormalised_engines))
    {
      engine = recipe$unnormalised_engines[[x]]
      if (is.null(engine$inner))
        next
      inner = engine$inner
      inner$constants = recipe$constants
      inner$declared_constants = recipe$declared_constants
      inner$compiled_constants = recipe$compiled_constants
      inner$language = "ilike"
      prepared = prepare_recipe(inner, "main", list(), sets_constants = FALSE)
      p = prepared$recipe
      p$language = NULL
      mcmc_weights = get_method(p, "mcmc_weights")
      recipe$unnormalised_engines[[x]] = list(model = p,
                                              mcmc_weights = if (is.null(mcmc_weights)) list() else mcmc_weights,
                                              normaliser = engine$normaliser)
    }
  }
  if (is.null(recipe$factor))
    return(recipe)
  for (k in seq_along(recipe$factor))
  {
    node = recipe$factor[[k]]$algorithmic_likelihood
    if (is.null(node) || !identical(node$type, "smc") || is.null(node$model$algorithms))
      next
    inner = node$model
    inner$constants = recipe$constants
    inner$declared_constants = recipe$declared_constants
    inner$compiled_constants = recipe$compiled_constants
    inner$language = "ilike"
    prepared = prepare_recipe(inner, names(inner$algorithms)[1], list(), sets_constants = FALSE)
    p = prepared$recipe
    p$language = NULL
    mcmc_termination = get_method(p, "mcmc_termination")
    if (is.null(mcmc_termination))
      mcmc_termination = list(method = "iterations", values = list(as.character(1)))
    adaptive_target = get_method(p, "adaptive_target")
    if (is.null(adaptive_target))
      adaptive_target = list(method = "positive")
    # (none: the inner SMC follows an outer sequence, or the engine refuses it)
    smc_sequence = get_smc_sequences(p, prepared$constants)
    smc_termination = get_method(p, "smc_termination")
    mcmc_weights = get_method(p, "mcmc_weights")
    # (TW-S4) the weighting (weighting = … in smc(…)); without it, a kernel
    # means marginal SMC and moves SMC with MCMC moves, as SMC() decides
    weighting = prepared$settings$weighting
    if (is.null(weighting))
      weighting = if (!is.null(p$smc_kernel)) "marginal" else "invariant"
    node$methods = list(weighting = weighting,
                        mcmc_termination = mcmc_termination,
                        mcmc_weights = if (is.null(mcmc_weights)) list() else mcmc_weights,
                        smc_sequence = if (is.null(smc_sequence)) list() else smc_sequence,
                        adaptive_target = adaptive_target,
                        smc_termination = if (is.null(smc_termination)) list() else smc_termination)
    # (divide-and-conquer SMC) tree = … in smc(…): the inner algorithm's tree
    p$dc_tree = dc_tree_of(p)
    node$model = p
    recipe$factor[[k]]$algorithmic_likelihood = node
  }
  recipe
}

# For a recipe in the ilike language: the algorithm to run (its moves and
# settings put into the recipe as the engine reads them), and the run-time
# constants with the file's defaults filled in. Old-format recipes pass
# through (they hold their algorithm settings directly).
# (C2600) an improper flat prior: the evidence has no meaning on its own
warn_flat_evidence <- function(recipe, who)
{
  flat = recipe$flat_priors
  if (length(flat) > 0)
    warning(who, ": the flat prior of ", paste(flat, collapse = ", "), " is improper, so the evidence is defined only up to a constant factor: ",
            "do not compare it with that of a model with other priors.", call. = FALSE)
}

prepare_recipe <- function(recipe, algorithm, given_values, transform_allowed = FALSE, imports_complete = TRUE,
                           enk_likelihood_allowed = FALSE, sets_constants = TRUE)
{
  if (!identical(recipe$language, "ilike"))
  {
    if (!is.null(algorithm))
      stop("algorithm: only recipes in the ilike language have named algorithms.", call. = FALSE)
    return(list(recipe = recipe, constants = given_values, settings = list()))
  }
  # (internal, for tests: options(ilike.mixture_gaussian = FALSE) evaluates
  # the components of proposal = mixture(...) one by one, not together)
  if (!isTRUE(getOption("ilike.mixture_gaussian", TRUE)))
    recipe$mixture_gaussian = FALSE
  if (!is.null(algorithm))
    algorithm = as.character(algorithm)
  # (C2520) (compiled again, if constants that are fixed when compiling are given other values)
  prepared = compiled_as_needed(recipe, given_values, function(recipe, constants, can_compile_again)
    prepare_recipe_in_core(recipe, algorithm, constants, transform_allowed, enk_likelihood_allowed, imports_complete, sets_constants, can_compile_again))

  # what is kept in R: the models' compiled setters
  if (sets_constants && imports_complete)
    set_model_state(prepared)
  prepared[c("recipe", "constants", "settings")]
}

# "n = 3", or "inner's n = 3" for a constant of an imported file, in a message. path: the
# constant's name, after those of the imported files that lead to it
constant_text <- function(path, given)
{
  value = given
  for (name in path)
    value = value[[name]]
  k = length(path)
  paste0(if (k > 1) paste0(path[k - 1], "'s "), path[k], " = ", short_value(value))
}

# (C2520) The constants that the models' C++ functions read as parameters["name"], put in the
# table that Parameters' read-only lookup uses for a name the parameters do not have: one table
# for the whole run, given to the setter of each model. What an earlier run left in it is
# replaced, so a run never reads another's.
set_run_constants <- function(setters, constants)
{
  if ((length(setters) == 0) && (length(.ilike_env$constants_set_by) == 0))
    return(invisible(NULL)) # (neither this run nor the last has any)
  constants = lapply(constants, function(value) { storage.mode(value) = "double"; value })
  for (key in setdiff(.ilike_env$constants_set_by, setters))
    model_set_constants(.ilike_env$models_with_constants[[key]], list())
  for (key in setters)
    model_set_constants(.ilike_env$models_with_constants[[key]], constants)
  .ilike_env$constants_set_by = setters
  invisible(NULL)
}

# How the differential equations of a recipe, and of the files it imports, are
# solved: the solver = ... of the algorithm chosen, or the default (for write_algorithm(); the core
# finds the same for a run)
ode_solver_settings <- function(node, constants)
{
  if (is.null(node))
    return(list(name = "rk45", tolerance = 1e-6, absolute_tolerance = 1e-6, max_steps = 1e5, steps = 10))
  a = bound_arguments(node$builtin, "solver", constants)
  utils::modifyList(ode_solver_settings(NULL, NULL), c(list(name = a$name), a$values))
}
# The models with differential equations in a recipe (and in the files it imports)
ode_models <- function(x)
{
  if (!is.list(x))
    return(character(0))
  unique(c(if (!is.null(names(x))) x[["ode_setter"]], unlist(lapply(x, ode_models))))
}
# Called just before a run: the counts are set to 0 and, when the function that
# runs it (frame) ends, reported if an equation had no solution at some points
# models: those of the recipe (ode_models())
watch_odes <- function(models, frame)
{
  if (length(models) == 0)
    return(invisible(NULL))
  for (key in models)
    model_ode_counts(.ilike_env$ode_models[[key]], TRUE)
  report = function()
  {
    counts = Reduce(`+`, lapply(models, function(key) model_ode_counts(.ilike_env$ode_models[[key]], TRUE)))
    if (sum(counts[2:3]) == 0)
      return(invisible(NULL))
    number = function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)
    message("The differential equations had no solution in ", number(sum(counts[2:3])), " of the ", number(counts[1]), " times they were solved (",
            paste(c(if (counts[2] > 0) paste(number(counts[2]), "with more than max_steps steps"), if (counts[3] > 0) paste(number(counts[3]), "where the solution is not finite")), collapse = ", "),
            "): the density was taken as 0 at those points. ",
            if (counts[2] > 0) "If there are many, the equation may be stiff there: try solver = implicit(...). " else "",
            "A few are expected at the start of a run, before the moves are adapted.")
  }
  do.call("on.exit", list(as.call(list(report)), add = TRUE), envir = frame)
  invisible(NULL)
}

# (C2580) The proposal parameters of the user's C++ proposals: the numeric
# constants its C++ mentions (an adapted one starts at its value here; the
# target reads the value given, which adaptation does not change)
proposal_constants <- function(recipe, constants)
{
  read = constants[intersect(names(constants), recipe$cpp_constants$names)]
  read[vapply(read, function(value) is.numeric(value) || is.logical(value), logical(1))]
}

# (C2580) The arguments that constants = list(...) replaced, still named in the
# functions for one version so that a call with them says what to do
refuse_old_parameter_lists <- function(given)
{
  old = intersect(c("model_parameter_list", "algorithm_parameter_list", "fixed_parameter_list"), given)
  if (length(old) == 0)
    return(invisible(NULL))
  stop(paste(old, collapse = " and "), if (length(old) == 1) " is" else " are", " replaced by constants = list(name = value, ...), ",
       "which gives every value: the constants of the file, and the values its C++ functions read as parameters[\"name\"] or ",
       "proposal_parameters[\"name\"].", if ("fixed_parameter_list" %in% old)
         " A variable of the model with a distribution is held at a value by giving it in the data section.", call. = FALSE)
}

is_module_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && ("ilike_module" %in% names(x))
}

# The algorithmic likelihoods of a recipe: each imported file is compiled
# (in either format), its algorithm chosen, and the arguments missing from
# the call (pf(inner, ...)) are taken from that algorithm's settings
# (dev/ilike-language.md 4.7).
# import_given: constants for the imported files, by the import's name (C2520)
resolve_modules <- function(x, import_given = list())
{
  if (!is.list(x) || length(x) == 0)
    return(x)
  for (k in seq_along(x))
  {
    item = x[[k]]
    if (is.list(item) && is_module_placeholder(item$model))
      x[[k]] = resolve_algorithmic_likelihood(item, import_given)
    else if (is.list(item))
      x[[k]] = resolve_modules(item, import_given)
  }
  x
}

resolve_algorithmic_likelihood <- function(node, import_given = list())
{
  placeholder = node$model
  path = placeholder$path
  if (!grepl("^(/|[A-Za-z]:)", path))
    path = file.path(dirname(placeholder$importer), path)
  if (!file.exists(path))
    stop(paste(placeholder$importer, ": the imported file ", placeholder$path, " was not found (looked for ", path, ").", sep = ""),
         call. = FALSE)
  given = import_given[[placeholder$ilike_module]]
  inner = compile_import(path, if (is.null(given)) list() else given, placeholder$ilike_module)
  settings = list()
  if (identical(inner$language, "ilike"))
  {
    algorithm = if (is.null(placeholder$algorithm) || placeholder$algorithm == "") NULL else placeholder$algorithm
    prepared = prepare_recipe(inner, algorithm, if (is.null(given)) list() else given, imports_complete = FALSE)
    inner = prepared$recipe
    settings = prepared$settings
    refuse_varying_uses(inner, settings, node$type, placeholder$ilike_module)
    # (IF2, C419) the imported file's own constants: its defaults here,
    # overridden when running by those given for it under the import's name
    # (import_constants)
    node$import_name = placeholder$ilike_module
    node$import_path = path
    node$import_md5 = unname(tools::md5sum(path))
    node$constants = prepared$constants
  }
  node$model = inner

  # settings of the inner algorithm for the arguments not given in the call
  if (length(settings) > 0)
  {
    table = builtin_registry_table()
    entry = table[[node$type]]
    argument_names = names(entry$arguments)[-1] # (the first is the model)
    parameters = node$parameters
    if (is.null(parameters))
      parameters = list()
    keys = names(parameters)
    if (is.null(keys))
      keys = rep("", length(parameters))
    given = c(keys[keys != ""], argument_names[seq_len(sum(keys == ""))])
    for (a in setdiff(argument_names, given))
      for (key in names(settings))
        if (a %in% setting_aliases(key) || key == a)
        {
          parameters[[a]] = settings[[key]]
          # (IF2) a setting from the inner file names the inner file's constants
          node$inner_settings = c(node$inner_settings, a)
        }
    node$parameters = parameters
  }
  node
}

# --- functions in other languages (I5) -------------------------------------------

is_foreign_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && ("ilike_foreign" %in% names(x))
}

# The R function for a call in another language, as the model calls it: its arguments
# are what the call reads, by name (parameters, data, variable, ...), where one variable
# of an object, parameters$theta or data$y, is an argument by itself
foreign_function <- function(call)
{
  single = function(x)
  {
    if (is.call(x))
    {
      if (identical(x[[1]], as.name("$")) && is.name(x[[2]]) && (paste0(x[[2]], "$", x[[3]]) %in% call$arguments))
        return(as.name(paste0(x[[2]], "$", x[[3]])))
      for (k in seq_along(x))
        if (!identical(x[[k]], quote(expr = )))
          x[[k]] = single(x[[k]])
    }
    x
  }
  expression = tryCatch(parse(text = call$expression, keep.source = FALSE)[[1]],
                        error = function(e) stop("Could not parse the R expression ", call$expression, ": ", conditionMessage(e), call. = FALSE))
  formals = stats::setNames(rep(list(quote(expr = )), length(call$arguments)), call$arguments)
  list(f = as.function(c(formals, single(expression)), envir = globalenv()), wanted = call$wanted, names = as.character(call$names))
}

# Code in r, py and jl sections and imported files of those languages,
# loaded into R's global environment (where the generated wrappers find the
# functions), as the old format loads the files next to a recipe
load_foreign_code <- function(lowered, julia_bin_dir, julia_required_libraries)
{
  load = function(language, path)
  {
    if (language == "r")
      sys.source(path, envir = globalenv())
    else if (language == "py")
      reticulate::source_python(path, envir = globalenv())
    else
    {
      if (julia_bin_dir == "")
        stop("Julia binary directory needs to be specified to use Julia functions (julia_bin_dir).", call. = FALSE)
      JuliaCall::julia_setup(julia_bin_dir)
      list2env(my_julia_source(path, julia_required_libraries), .GlobalEnv)
    }
  }
  for (f in lowered$foreign_files)
  {
    path = f$path
    if (!grepl("^(/|[A-Za-z]:)", path))
      path = file.path(dirname(f$importer), path)
    if (!file.exists(path))
      stop(paste(f$importer, ": the imported file ", f$path, " was not found (looked for ", path, ").", sep = ""), call. = FALSE)
    load(f$language, path)
  }
  for (section in lowered$foreign_code)
  {
    path = tempfile(fileext = c(r = ".R", py = ".py", jl = ".jl")[[section$language]])
    writeLines(section$code, path)
    load(section$language, path)
  }
}

# A constant's name in an R expression replaced by its value
substitute_constants <- function(expression, constants, declared)
{
  used = intersect(all.vars(parse(text = expression)), declared)
  if (length(used) == 0)
    return(expression)
  missing = setdiff(used, names(constants))
  if (length(missing) > 0)
    stop(paste("The constant(s) ", paste(missing, collapse = ", "), " are used in a call to another language (",
               expression, "), so their values are needed when compiling: give them defaults in the constants section ",
               "or pass them to compile(constants = list(...)).", sep = ""), call. = FALSE)
  call = do.call("substitute", list(parse(text = expression)[[1]], constants[used]))
  paste(deparse(call, width.cutoff = 500L), collapse = " ")
}

is_finite_difference_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && ("ilike_finite_difference" %in% names(x))
}

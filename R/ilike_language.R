# The ilike language in the R binding (dev/ilike-language.md; dev/plan.md
# 3.14, I3b). The parser and the lowering are in C++ (shared by the bindings);
# here the user's C++ functions are compiled (through the same code
# generation and cache as the old format) and put into the recipe.

# What the core asks of R while it compiles a model file (src/compiled_recipe.h). Each
# function returns its value or the error that stopped it, which the core hands back.
# arguments: those of compile() that are about R
compile_host <- function(arguments)
{
  guarded = function(f) function(...) tryCatch(list(value = f(...)), error = function(e) list(error = e, message = conditionMessage(e)))
  functions = list(
    message = function(text) { message(text); NULL },
    warning = function(text) { warning(text, call. = FALSE); NULL },
    exists = function(path) file.exists(path),
    read_import = function(path) model_file_texts(path),
    build = function(text, names, functions, foreign, user_code, file, solves_equations, reads_constants, quiet)
    {
      build = function() build_model(text, names, functions, foreign, user_code, file, solves_equations, reads_constants, arguments$keep_temporary_recipe_code)
      if (quiet) suppressMessages(build()) else build()
    },
    load_code = function(language, path, code, quiet)
    {
      load = function() load_foreign_code(language, path, code, arguments$julia_bin_dir, arguments$julia_required_libraries)
      if (quiet) suppressMessages(load()) else load()
      NULL
    },
    with_values = substitute_constants,
    notes_on_code = function(code) list(cpp_draws_in_r = cpp_draws_in_r(code)),
    # (reparameterise theta = active_subspace(...): estimated from the likelihood's gradients at
    # draws from the prior)
    find_subspace = function(recipe, request, constants)
      active_subspace(recipe, request$variable, draws = request$draws, k = request$k, seed = request$seed, constants = constants)[c("values", "vectors", "k", "A", "B", "C")])
  c(lapply(functions, guarded),
    list(source = arguments[c("external_packages", "julia_bin_dir", "julia_required_libraries")],
         # (internal, for tests and as a way out: factors from model statements evaluated whole, and scans of
         # moves on elements made through proposed particles)
         whole_factors = !isTRUE(getOption("ilike.plate_factors", TRUE)), moves_in_place = isTRUE(getOption("ilike.in_place_moves", TRUE))))
}

# What compile_in_core() and compile_again_in_core() return: the recipe, or the error to raise
compiled_by_core <- function(value)
{
  if (inherits(value, "ilike_condition"))
    stop(value[[1]])
  from_core(value)
}

# The model's C++ compiled by Rcpp::sourceCpp, and loaded: its functions as the pointers
# that a recipe holds, and a key for what it is told before a run
build_model <- function(text, filenames, functions, foreign, user_code, file, solves_equations, reads_constants, keep_temporary_recipe_code)
{
  # (ilike.h included dqrng until 0.0.284.43)
  if (grepl("\\bdqrng::", user_code) && !grepl("#include *<(dqrng|xoshiro)", user_code))
    stop("The model's C++ uses dqrng, which ilike no longer includes. Add these two lines at the start of its cpp section: ",
         "// [[Rcpp::depends(dqrng)]] and #include <dqrng_generator.h>. (ilike's own generator, rng, is the same one: it needs neither.)", call. = FALSE)
  source_file = tempfile(pattern = "ilike_language_", fileext = ".cpp")
  if (!isTRUE(keep_temporary_recipe_code))
    on.exit(unlink(source_file), add = TRUE)
  else
    message("Generated C++ code: ", source_file)
  # (what R adds: the address of the model's registration function)
  writeLines(c("// [[Rcpp::depends(ilike)]]",
               text,
               "#ifndef ILIKE_WITHOUT_R // (the address of it)",
               "// [[Rcpp::export]]",
               "SEXP ilike_model_entry() { return Rcpp::XPtr<ilike::ModelRegister>(new ilike::ModelRegister(&ilike_model_register), true); }",
               "#endif",
               ""),
             source_file)
  source_generated_cpp(source_file, filenames)
  model = model_from_library(get("ilike_model_entry", envir = globalenv())(), lapply(foreign, foreign_function))
  # the file named in the generated code's messages (C208: kept out of the code, so that the
  # compile cache does not depend on the path)
  if (nzchar(file))
    model_set_file(model$library, file)
  # (the models that are told something before a run, by a key)
  key = ""
  if (solves_equations || reads_constants)
  {
    key = paste0("model_", length(.ilike_env$told_models) + 1)
    .ilike_env$told_models[[key]] = model$library
  }
  # (a function's name in the file, for write_algorithm(): kept by the pointer, of which there is one
  # for each role)
  for (f in functions)
    attr(model$functions[[paste(f[1], f[2], sep = "_")]], "ilike_function") = f[1]
  list(functions = model$functions, key = key)
}

# The texts of model files, which must be in the ilike language. Since 0.0.3.3 (owner,
# 2026-12-09) files in the old format (with /***...***/ block lines) are refused, with how
# to convert them.
model_file_texts <- function(filenames)
{
  texts = vapply(filenames, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1), USE.NAMES = FALSE)
  in_language = vapply(texts, is_ilike_language_text, logical(1))
  if (!all(in_language))
  {
    old = filenames[!in_language]
    stop(structure(class = c("ilike_old_format_error", "error", "condition"), list(call = NULL, message = paste0(if (length(old) == 1) "The file " else "The files ", paste(old, collapse = ", "),
                if (length(old) == 1) " is" else " are",
                " in the old .ilike format (with /***...***/ blocks), which this version of ilike no longer reads. ",
                "Convert the recipe to the ilike language with convert_ilike_file(), e.g. convert_ilike_file(",
                if (length(filenames) == 1) paste0("\"", filenames, "\"") else paste0("c(", paste0("\"", filenames, "\"", collapse = ", "), ")"),
                ", \"recipe.ilike\"), and compile the new file."))))
  }
  texts
}

# Constants given as data frames (also those of an imported file, a list) as matrices
tables_as_matrices <- function(constants)
{
  lapply(constants, function(value) if (is.data.frame(value)) as.matrix(value) else if (is.list(value)) tables_as_matrices(value) else value)
}

# (C2520) A recipe compiled again with other values of constants that are fixed
# when compiling (changed: their names, each after the names of the imports that lead to
# it). NULL when that cannot be done.
recompile_with_constants <- function(recipe, given, changed)
{
  if (is.null(recipe$source))
    return(NULL)
  compiled_by_core(compile_again_in_core(recipe, given, lapply(changed, as.character), compile_host(c(recipe$source, list(keep_temporary_recipe_code = FALSE)))))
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
    model_set_constants(.ilike_env$told_models[[key]], list())
  for (key in setters)
    model_set_constants(.ilike_env$told_models[[key]], constants)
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
    model_ode_counts(.ilike_env$told_models[[key]], TRUE)
  report = function()
  {
    counts = Reduce(`+`, lapply(models, function(key) model_ode_counts(.ilike_env$told_models[[key]], TRUE)))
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

# --- functions in other languages (I5) -------------------------------------------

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

# The code of functions in R, Python or Julia, a file or the text of a section of the model file, loaded
# into R's global environment, where the model's calls find them
load_foreign_code <- function(language, path, code, julia_bin_dir, julia_required_libraries)
{
  if (!nzchar(path))
  {
    path = tempfile(fileext = c(r = ".R", py = ".py", jl = ".jl")[[language]])
    on.exit(unlink(path), add = TRUE)
    writeLines(code, path)
  }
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

# The names of constants (used) in an R expression replaced by their values
substitute_constants <- function(expression, used, constants)
{
  call = do.call("substitute", list(parse(text = expression)[[1]], constants[used]))
  paste(deparse(call, width.cutoff = 500L), collapse = " ")
}

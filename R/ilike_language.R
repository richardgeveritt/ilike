# The ilike language in the R binding (dev/ilike-language.md; dev/plan.md
# 3.14, I3b). The parser and the lowering are in C++ (shared by the bindings);
# here the user's C++ functions are compiled (through the same code
# generation and cache as the old format) and put into the recipe.

# TRUE if x is the placeholder of a user function, {ilike_function, role}
is_function_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && identical(sort(names(x)), c("ilike_function", "role"))
}

# The placeholders of a list (recursively), as a list of (function, role)
collect_placeholders <- function(x, found = list())
{
  if (is_function_placeholder(x))
    return(c(found, list(x)))
  if (is.list(x))
    for (item in x)
      found = collect_placeholders(item, found)
  found
}

# Roles of functions the language generates itself (return type, arguments):
# the plates of model statements (src/plate_likelihood_estimator.h, I4b)
internal_roles <- list(
  # (GB3) a scoring rule's generator: the simulator generated around it, and its Jacobian
  generator_simulate = c("Data", "RandomNumberGenerator &rng, const Parameters &parameters"),
  generator_jacobian = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u"),
  # (GB-19 S2) the summaries' Jacobian at a simulation (rows the summaries, columns the simulation's elements)
  summary_jacobian = c("arma::mat", "const Data &data"),
  # (GB-19 S3) with covariates: the simulator given the data, and the generator's Jacobian given it
  simulate_given_data = c("Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"),
  generator_jacobian_given_data = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data"),
  # (GB4-M) a generator drawing one row at a time: row t's Jacobian at its noise
  forecast_jacobian = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t"),
  # (GB-21) reverse mode: a generator's vector-Jacobian product, adjoint' (d x / d variable)
  generator_vjp = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const arma::colvec &adjoint"),
  generator_vjp_given_data = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, const arma::colvec &adjoint"),
  forecast_vjp = c("arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t, const arma::colvec &adjoint"),
  # (GB4) a prequential scoring rule's one-step-ahead forecast of row t
  forecast_simulate = c("Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t"),
  # (SD1) the functions of x ~ sde(…): A or Sigma, the nonlinear drift, its flow and inverse, the flow's log-Jacobian
  sde_matrix = c("arma::mat", "const Parameters &parameters"),
  # the matrix of transition probabilities of transition x = categorical(matrix = P)
  categorical_transition_matrix = c("arma::mat", "const Parameters &parameters"),
  # (FS7) its second derivatives with an adjoint held fixed
  # (FS15) a transition written as statements: its second derivatives in two parameters
  transition_hessian = c("arma::mat", "const std::string &variable1, const std::string &variable2, const Parameters &proposed_parameters, const Parameters &parameters"),
  categorical_matrix_hvp = c("arma::mat", "const std::string &variable1, const std::string &variable2, const arma::mat &adjoint, const Parameters &parameters"),
  sde_drift = c("arma::colvec", "const arma::colvec &x, const Parameters &parameters"),
  sde_flow = c("arma::colvec", "const arma::colvec &x, double h, const Parameters &parameters"),
  sde_log_jacobian = c("double", "const arma::colvec &x, double h, const Parameters &parameters"),
  mfds_simulate = c("Data", "RandomNumberGenerator &rng, const Parameters &parameters"),
  mfds_prior = c("Data", ""),
  mfds_transform = c("Parameters", "const Parameters &parameters"),
  plate_structure = c("Data", "const Data &data"),
  plate_term = c("double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term"),
  # a grouped plate (C391): an item's label and statistics, a group's value
  plate_item = c("void", "const Parameters &parameters, const Data &data, const arma::mat &items, size_t item, double *label, double *statistics"),
  plate_group = c("double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term, const double *statistics"),
  plate_gradients = c("void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data"),
  # (C532) the gradients of chosen terms of a plate (minibatches)
  plate_rows_gradients = c("void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data, const arma::mat &terms, const arma::uvec &rows"),
  plate_value_gradients = c("double", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data"),
  # (C503) a plate's second derivatives, generated from its terms
  plate_hessian = c("arma::mat", "const std::string &variable1, const std::string &variable2, const Parameters &parameters, const Data &data"),
  # the simulators of unnormalised distributions (dev/plan.md 3.20, S3)
  unnormalised_sweep = c("void", "RandomNumberGenerator &rng, Parameters &parameters, const Data &data"),
  unnormalised_exact = c("Parameters", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"),
  unnormalised_potential = c("double", "const arma::mat &field, const Parameters &parameters, const Data &data"),
  # a move written as an involution (dev/plan.md 3.22 E2)
  involution_auxiliary = c("Parameters", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"),
  involution_log_auxiliary = c("double", "const Parameters &parameters, const Data &data"),
  involution_map = c("Parameters", "const Parameters &parameters, const Data &data"),
  involution_log_jacobian = c("double", "const Parameters &parameters, const Data &data"),
  # (C467) rj(…, route = r, routes = cpp::f) in sequence = models(…): the number of the jump's routes at the larger model's state
  involution_routes = c("double", "const Parameters &parameters, const Data &data"),
  # (C521) zig_zag/bps(…, bound = user(cpp::f)): a bound on the total event rate on [0, t_max] from the parameters at the start of a segment and the velocity
  pdmp_bound = c("double", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data"),
  # (C524) the same returning a matrix: affine (a, b) and/or per-coordinate bounds
  pdmp_bounds = c("arma::mat", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data"),
  # (C536) the same given the control variate's centre (adapt = control_variate(…)): its parameters and the full gradient there
  # (C539) langevin(…, prox = …): a prox map, prox_lambda at y of the factors it covers, lambda one value per element
  # (C542) metric = hierarchical(…, features = [expression, …]): a feature's value for element i and its gradient in the variables it reads
  metric_feature = c("double", "const Parameters &parameters, int i, const std::vector<std::string> &variables, std::vector<arma::mat> &gradients"),
  # (C545) gibbs_with_gradients / discrete_langevin on a categorical: its one-hot gradient, one row per element, one column per category
  onehot_gradient = c("arma::mat", "const Parameters &parameters, const Data &data, arma::uword K"),
  robbins_monro_h = c("Parameters", "RandomNumberGenerator &rng, const Parameters &parameters"),
  # (BA-2) factor f = bernoulli_factory(flip = cpp::f, …): one flip of the factor's coin at the parameters (true: heads)
  bernoulli_factory_flip = c("bool", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"),
  langevin_prox = c("arma::mat", "const std::string &variable, const arma::mat &y, const arma::mat &lambda, const Parameters &parameters, const Data &data"),
  pdmp_bound_centred = c("double", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data, const Parameters &centre"),
  pdmp_bounds_centred = c("arma::mat", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data, const Parameters &centre"),
  # rj(…, gradient = …): the map's vector-Jacobian product and the log densities' gradients (C322)
  involution_vjp = c("arma::mat", "const std::string &variable, const Parameters &gradients, const Parameters &parameters, const Data &data"),
  involution_gradient = c("arma::mat", "const std::string &variable, const Parameters &parameters, const Data &data"),
  # Gaussian transitions and data models whose functions are templates: their vector-Jacobian products (C375)
  gaussian_matrix_vjp = c("arma::mat", "const std::string &variable, const arma::mat &adjoint, const Parameters &parameters"),
  gaussian_function_vjp = c("arma::mat", "const std::string &variable, const Parameters &adjoints, const Parameters &parameters"),
  # the prior of a variable integrated out, given the outer parameters (dev/plan.md 3.21, step (b))
  simulate_prior_given = c("Parameters", "RandomNumberGenerator &rng, const Parameters &ilike_given"),
  # a latent's own log density given the other parameters, element by element (dev/algorithms/conditional-smc.md B4a)
  latent_log_own = c("arma::mat", "const Parameters &parameters"),
  # a birth-death move's new entries, and their log density (dev/plan.md 3.22 U6)
  birth_simulate = c("Parameters", "RandomNumberGenerator &rng, const Parameters &parameters"),
  birth_log = c("double", "const Parameters &ilike_values, const Parameters &parameters"),
  birth_gradient = c("arma::mat", "const std::string &variable, const Parameters &parameters"),
  # an ABC kernel factor's points' summaries, and the kernel from them (dev/plan.md 3.21 (c5))
  abc_summary = c("void", "const Parameters &parameters, const Data &data, double *values"),
  abc_from_summary = c("double", "const double *values, const Parameters &parameters, const Data &data"))

# The getter's name for a function used in a role
placeholder_getter <- function(function_name, role)
{
  paste(function_name, role, "getXPtr", sep = "_")
}

# Replace the placeholders of a list by the compiled functions (pointers from
# the getters); where the role's signature has several forms, set the
# parent's "type" to the form, as the old format does.
replace_placeholders <- function(x, types, foreign_getters = list())
{
  if (!is.list(x))
    return(x)
  if (length(x) > 0)
  {
    for (k in seq_along(x))
    {
      item = x[[k]]
      if (is_function_placeholder(item))
      {
        getter = placeholder_getter(item$ilike_function, item$role)
        # (its name in the file, for write_algorithm(); a getter makes a new pointer each time)
        x[[k]] = structure(get(getter)(), ilike_function = item$ilike_function)
        type = types[[getter]]
        if (!is.null(type) && type != 0)
          x[["type"]] = type
      }
      else if (is_foreign_placeholder(item) || is_finite_difference_placeholder(item))
      {
        wrapper = foreign_getters[[if (is_foreign_placeholder(item)) foreign_key(item) else finite_difference_key(item)]]
        x[[k]] = get(wrapper$getter)()
        if (!is.null(wrapper$type) && wrapper$type != 0)
          x[["type"]] = wrapper$type
      }
      else if (is.list(item))
        x[[k]] = replace_placeholders(item, types, foreign_getters)
    }
  }
  x
}

# compile() for files in the ilike language
compile_ilike_language <- function(filenames, texts, keep_temporary_recipe_code = FALSE, model_parameter_list = list(),
                                   external_packages = c(), julia_bin_dir = "", julia_required_libraries = c(),
                                   active_subspace_given = FALSE)
{
  # (named values given for constants: what must be known when compiling,
  # such as the elements of moves on elements, uses them)
  given_constants = model_parameter_list[names(model_parameter_list) != ""]
  lowered = ilike_language_lower(texts, filenames, if (length(given_constants) > 0) given_constants else NULL)
  # (AS2a) A and B of reparameterise theta = active_subspace(…), given to the
  # second lowering only: not constants of the model
  if (length(model_parameter_list) > 0 && !is.null(names(model_parameter_list)))
    model_parameter_list = model_parameter_list[!startsWith(names(model_parameter_list), "ilike_active_subspace_")]
  # (notes from the lowering: gradients by finite differences, dev/plan.md 3.10)
  for (note in unlist(lowered$notes))
    message(note)
  # (path-sampling.md PS-8) warnings from the lowering (e.g. a sequence's
  # factors = [...] that leaves out a factor reading its variable)
  for (w in unlist(lowered$warnings))
    warning(w, call. = FALSE)
  code_for_signatures = paste(lowered$user_code, lowered$generated_code, sep = "\n")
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
  # through reticulate, Julia through JuliaCall), and the C++ wrappers that
  # call them generated by the old format's code for R expressions
  load_foreign_code(lowered, julia_bin_dir, julia_required_libraries)
  constants = lowered$constants
  if (is.null(constants)) constants = list()
  given = names(model_parameter_list)
  if (length(model_parameter_list) > 0 && (is.null(given) || all(given == "")) &&
      length(lowered$declared_constants) > 0 && all(grepl("^p[0-9]+$", lowered$declared_constants)))
    names(model_parameter_list) = paste("p", seq_along(model_parameter_list), sep = "")
  for (name in names(model_parameter_list))
    if (name != "")
      constants[[name]] = model_parameter_list[[name]]
  foreign = generate_foreign_wrappers(list(lowered$recipe, lowered$algorithms), constants,
                                      lowered$declared_constants, external_packages, julia_bin_dir, julia_required_libraries)

  # the constants whose values are fixed now, when compiling (those used in
  # model statements, in moves on elements and in calls to other languages),
  # kept with the recipe so that a run given another value can refuse it
  # (prepare_recipe) rather than silently use the compiled one
  fixed_names = unique(c(lowered$model_constants, lowered$element_constants))
  for (p in collect_foreign_placeholders(list(lowered$recipe, lowered$algorithms)))
    fixed_names = union(fixed_names, intersect(all.vars(parse(text = p$expression)), lowered$declared_constants))
  compiled_constants = constants[intersect(fixed_names, names(constants))]

  # constants used in model statements: C++ definitions with their values
  # (known when compiling, as for calls to other languages)
  constant_code = character(0)
  for (name in lowered$model_constants)
  {
    if (is.null(constants[[name]]))
      stop(paste("The constant ", name, " is used in the model statements, so its value is needed when compiling: ",
                 "give it a default in the constants section or pass it to compile(model_parameter_list = list(...)).", sep = ""),
           call. = FALSE)
    value = as.matrix(constants[[name]])
    if (!is.numeric(value))
      stop(paste("The constant ", name, " used in the model statements is not numeric.", sep = ""), call. = FALSE)
    constant_code = c(constant_code,
                      paste("static arma::mat ilike_constant_", name, "_make()", sep = ""), "{",
                      paste("  arma::mat value(", nrow(value), ", ", ncol(value), ");", sep = ""),
                      paste("  value(", seq_along(value) - 1, ") = ", format(as.vector(value), digits = 17), ";", sep = ""),
                      "  return value;", "}",
                      paste("static const arma::mat ilike_constant_", name, " = ilike_constant_", name, "_make();", sep = ""), "")
  }

  # the getters of the functions used, with their signatures checked against
  # their roles (the same rules as the old format's blocks)
  placeholders = collect_placeholders(list(lowered$recipe, lowered$algorithms))
  getters = character(0)
  types = list()
  done = character(0)
  for (p in placeholders)
  {
    getter = placeholder_getter(p$ilike_function, p$role)
    if (getter %in% done)
      next
    done = c(done, getter)
    signature = ilike_find_cpp_function_signature(code_for_signatures, p$ilike_function)
    if (signature == "")
      stop(paste("The C++ function ", p$ilike_function, " is not defined.", sep = ""))
    # functions generated for model statements' plates (I4b): fixed signatures
    internal = internal_roles[[p$role]]
    if (!is.null(internal))
    {
      types[[getter]] = 0
      getters = c(getters,
                  "// [[Rcpp::export]]",
                  paste("SEXP ", getter, "() {", sep = ""),
                  paste("  typedef", internal[1], "(*funcPtr)(", internal[2], ");"),
                  paste("  return XPtr<funcPtr>(new funcPtr(&", p$ilike_function, "));"),
                  "}",
                  "")
      next
    }
    # (the old format's checks; their messages are given for the function)
    rt = tryCatch({
      pt = parameter_types_for_cpp(signature)
      rt = return_types_for_cpp(p$role, 0, pt[[1]], pt[[2]], pt[[3]], pt[[4]])
      check_cpp_function_signature(signature, rt[[2]], p$role, 0, p$ilike_function)
      rt
    }, error = function(e) {
      message = sub("^Block [^,]*, line number [0-9]*: ", "", conditionMessage(e))
      message = sub("^function [A-Za-z_0-9]* has", "it has", message)
      stop(paste("cpp::", p$ilike_function, " (used as ", p$role, "): ", message, sep = ""), call. = FALSE)
    })
    types[[getter]] = rt[[4]]
    getters = c(getters,
                "// [[Rcpp::export]]",
                paste("SEXP ", getter, "() {", sep = ""),
                paste("  typedef", rt[[1]], "(*funcPtr)(", rt[[2]], ");"),
                paste("  return XPtr<funcPtr>(new funcPtr(&", p$ilike_function, "));"),
                "}",
                "")
  }

  if (length(getters) > 0 || length(foreign$code) > 0)
  {
    sets_file = grepl("ilike_model_file()", lowered$generated_code, fixed = TRUE)
    model_for_compilation_name = tempfile(pattern = "ilike_language_", fileext = ".cpp")
    if (!keep_temporary_recipe_code)
      on.exit(unlink(model_for_compilation_name), add = TRUE)
    else
      message("Generated C++ code: ", model_for_compilation_name)
    writeLines(c('// [[Rcpp::depends(RcppArmadillo)]]',
                 '// [[Rcpp::depends(ilike)]]',
                 '// [[Rcpp::depends(BH)]]',
                 '// [[Rcpp::depends(dqrng)]]',
                 '// [[Rcpp::depends(sitmo)]]',
                 '#include <RcppArmadillo.h>',
                 '',
                 'using namespace Rcpp;',
                 '#include <ilike.h>',
                 # (log densities written as templates on the number type,
                 # for gradient = autodiff: dev/plan.md 3.10 stage 2)
                 # (and for the second derivatives of model statements, C503)
                 if (grepl("ParametersT", lowered$user_code, fixed = TRUE) || grepl("ilike_model_seed", lowered$generated_code, fixed = TRUE))
                   '#include <ilike_autodiff.h>' else character(0),
                 # (the closed forms' families, C390 and step 2a)
                 if (grepl("ilike::conjugate_", lowered$generated_code, fixed = TRUE)) '#include <ilike_conjugate.h>' else character(0),
                 'using namespace ilike;',
                 '',
                 lowered$user_code,
                 '',
                 constant_code,
                 lowered$generated_code,
                 if (sets_file) c('', '// [[Rcpp::export]]', 'void ilike_model_set_file(std::string file) { ilike_model_file() = file; }') else character(0),
                 '',
                 getters,
                 '',
                 foreign$code),
               model_for_compilation_name)
    source_generated_cpp(model_for_compilation_name, filenames)
    # the file named in the generated code's messages (C208: kept out of the
    # code, so that the compile cache does not depend on the path)
    if (sets_file)
      get("ilike_model_set_file", envir = globalenv())(lowered$element_file)
  }

  recipe = resolve_modules(replace_placeholders(lowered$recipe, types, foreign$getters))
  recipe$algorithms = replace_placeholders(lowered$algorithms, types, foreign$getters)
  recipe$constants = lowered$constants
  recipe$declared_constants = lowered$declared_constants
  recipe$compiled_constants = compiled_constants
  # (IF1 (d), (e)) the declared parameters and the constants' types, checked at run time
  recipe$declarations = lowered$declarations
  recipe$factor_names = lowered$factor_names # (GB2) the factors' names by number
  recipe$fixed_sizes = lowered$fixed_sizes # (S2-a) the data whose size the model fixes when compiling
  recipe$loop_sizes = lowered$loop_sizes # (state-space.md RS) the data read to their end by loops over a number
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
                               model_parameter_list = model_parameter_list)
    given = c(model_parameter_list, list(ilike_active_subspace_A = estimate$A, ilike_active_subspace_B = estimate$B))
    recipe = compile_ilike_language(filenames, texts, keep_temporary_recipe_code = keep_temporary_recipe_code,
                                    model_parameter_list = given, external_packages = external_packages,
                                    julia_bin_dir = julia_bin_dir, julia_required_libraries = julia_required_libraries,
                                    active_subspace_given = TRUE)
    recipe$active_subspace = estimate[c("values", "vectors", "k", "A", "B", "C")]
  }
  recipe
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
      prepared = prepare_recipe(inner, "main", list())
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
    prepared = prepare_recipe(inner, names(inner$algorithms)[1], list())
    p = prepared$recipe
    p$language = NULL
    mcmc_termination = get_method(p, "mcmc_termination")
    if (is.null(mcmc_termination))
      mcmc_termination = list(method = "iterations", values = list(as.character(1)))
    adaptive_target = get_method(p, "adaptive_target")
    if (is.null(adaptive_target))
      adaptive_target = list(method = "positive")
    # (none: the inner SMC follows an outer sequence, or the engine refuses it)
    smc_sequence = get_smc_sequences(p, prepared$model_parameter_list)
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
prepare_recipe <- function(recipe, algorithm, model_parameter_list, transform_allowed = FALSE, imports_complete = TRUE,
                           enk_likelihood_allowed = FALSE)
{
  if (!identical(recipe$language, "ilike"))
  {
    if (!is.null(algorithm))
      stop("algorithm: only recipes in the ilike language have named algorithms.")
    return(list(recipe = recipe, model_parameter_list = model_parameter_list, settings = list()))
  }

  available = names(recipe$algorithms)
  if (is.null(algorithm))
  {
    if (length(available) > 1)
      stop(paste("The recipe has several algorithms (", paste(available, collapse = ", "),
                 "): choose one with algorithm = \"...\".", sep = ""))
    algorithm = if (length(available) == 1) available else NULL
  }
  else if (!(algorithm %in% available))
  {
    stop(paste("The recipe has no algorithm called ", algorithm, " (algorithms: ",
               if (length(available) == 0) "none" else paste(available, collapse = ", "), ").", sep = ""))
  }

  prepared = recipe
  prepared$algorithms = NULL
  # (internal, for tests: options(ilike.mixture_gaussian = FALSE) evaluates
  # the components of proposal = mixture(…) one by one, not together)
  if (!isTRUE(getOption("ilike.mixture_gaussian", TRUE)))
    prepared$mixture_gaussian = FALSE
  # (the engine expects this entry, empty when there are no moves)
  prepared["order_of_mcmc"] = list(NULL)
  settings = list()
  if (!is.null(algorithm))
  {
    chosen = recipe$algorithms[[algorithm]]
    settings = chosen$settings
    if (is.null(settings))
      settings = list()
    chosen$settings = NULL
    for (key in names(chosen))
    {
      # the model's settings (the time index of a state-space model) and the
      # algorithm's are both method entries
      if (key == "method" && !is.null(prepared$method))
        prepared$method = c(prepared$method, chosen$method)
      else
        prepared[key] = list(chosen[[key]]) # ([[<- with NULL would remove the entry)
    }
  }

  # constants: the file's defaults, overridden by those given at run time
  constants = recipe$constants
  # (IF2) values given for an imported file, by the import's name
  aliases = import_names(recipe)
  import_given = list()
  for (alias in intersect(names(model_parameter_list), aliases))
  {
    if (!is.list(model_parameter_list[[alias]]))
      stop(paste("The constants of the imported file ", alias, " are given as a list: ", alias,
                 " = list(name = value, ...).", sep = ""), call. = FALSE)
    import_given[[alias]] = model_parameter_list[[alias]]
    model_parameter_list[[alias]] = NULL
  }
  if (length(model_parameter_list) > 0)
  {
    given = names(model_parameter_list)
    if (is.null(given) || any(given == ""))
    {
      # a converted old file declares p1, p2, ...: an unnamed list is matched
      # to them in order, as in the old format
      declared = recipe$declared_constants
      if ((is.null(given) || all(given == "")) && length(declared) > 0 && all(grepl("^p[0-9]+$", declared)))
      {
        given = paste("p", seq_along(model_parameter_list), sep = "")
        names(model_parameter_list) = given
      }
      else
        stop("For a recipe in the ilike language, the run-time constants are given by name (model_parameter_list = list(name = value, ...)).")
    }
    for (name in given)
    {
      # a constant fixed when compiling cannot take another value now
      fixed = recipe$compiled_constants[[name]]
      if (!is.null(fixed) && !same_constant_value(fixed, model_parameter_list[[name]]))
        stop(paste("The constant ", name, " was fixed when the recipe was compiled (it is used in model statements, ",
                   "moves on elements or calls to other languages), so it cannot be given another value when running: ",
                   "compile again with compile(..., model_parameter_list = list(", name, " = ...)).", sep = ""),
             call. = FALSE)
      constants[[name]] = model_parameter_list[[name]]
    }
  }
  if (is.null(constants))
    constants = list()
  check_constant_types(constants, recipe$constant_types)
  if (length(aliases) > 0)
    prepared = import_constants(prepared, import_given, imports_complete)
  # transform = auto (or a list) in an algorithm section: for IENKI (and MFDS,
  # which says why it cannot use one); MCMC and SMC moves take their own (C209)
  # (IF5 (c), C422) likelihood = [obs1, ...] in an algorithm section: for EnKF and IENKI
  if (!enk_likelihood_allowed && !is.null(algorithm) &&
      any(sapply(recipe$algorithms[[algorithm]]$method, function(m) "enk_likelihood_index" %in% names(m))))
    stop("likelihood = [...] in an algorithm section (the factors the ensemble Kalman update uses) is for EnKF and IENKI.",
         call. = FALSE)
  if (!transform_allowed && !is.null(prepared[["algorithm_transform"]])) # ([[ ]]: not algorithm_transform_none, C552)
    stop("transform = ... in an algorithm section is for IENKI; for MCMC and SMC, give it to each move ",
         "(e.g. move m = metropolis(norm_rw(sigma, 0.5), transform = auto)).", call. = FALSE)
  list(recipe = prepared, model_parameter_list = constants, settings = settings)
}

# (IF2, C419) the names of the files a recipe imports (as pf(inner), kf(inner), ...)
import_names <- function(x)
{
  if (!is.list(x))
    return(character(0))
  if (!is.null(names(x)) && ("import_name" %in% names(x)))
    return(x[["import_name"]])
  unique(unlist(lapply(x, import_names)))
}

# (IF2, C419) each imported file runs with its own constants: its defaults,
# overridden by those given for it from the outer run by the import's name
# (model_parameter_list = list(inner = list(c = 2)); a list within it gives the
# constants of a file the imported file imports). Nothing else passes between
# the files, so a name in both no longer clashes. complete: refuse a constant
# the imported file declares with no default that is not given (FALSE while
# compiling a file that is itself imported: its importer may give it)
import_constants <- function(x, given, complete = TRUE)
{
  if (!is.list(x))
    return(x)
  if (!is.null(names(x)) && ("import_name" %in% names(x)) && is.list(x[["model"]]))
  {
    alias = x[["import_name"]]
    inner = x[["model"]]
    constants = x[["constants"]]
    if (is.null(constants))
      constants = list()
    mine = given[[alias]]
    nested = list()
    declared = inner[["declared_constants"]]
    for (key in names(mine))
    {
      value = mine[[key]]
      if (key %in% import_names(inner))
      {
        nested[[key]] = value
        next
      }
      if (!(key %in% declared))
        stop(paste("model_parameter_list: ", alias, " = list(", key, " = ...): the imported file ", alias, " has no constant ", key,
                   " (its constants: ", if (length(declared) == 0) "none" else paste(declared, collapse = ", "), ").", sep = ""),
             call. = FALSE)
      fixed = inner[["compiled_constants"]][[key]]
      if (!is.null(fixed) && !same_constant_value(fixed, value))
        stop(paste("The constant ", key, " of the imported file ", alias, " was fixed when that file was compiled (it is used in ",
                   "model statements, moves on elements or calls to other languages), so it cannot be given another value.", sep = ""),
             call. = FALSE)
      constants[[key]] = value
    }
    check_constant_types(constants, inner[["constant_types"]], alias)
    missing = setdiff(declared, names(constants))
    if (complete && length(missing) > 0)
      stop(paste("The imported file ", alias, " has constants with no default that are not given: ", paste(missing, collapse = ", "),
                 ". Give them from the run as model_parameter_list = list(", alias, " = list(", missing[1], " = ...)).", sep = ""),
           call. = FALSE)
    x["constants"] = list(constants)
    # the settings taken from the imported file's algorithm section
    # (particles = n) read its constants (the call's own arguments read the
    # importer's, in the engine); a constant still missing is reported there
    for (a in x[["inner_settings"]])
    {
      value = x[["parameters"]][[a]]
      if (is.character(value) && length(value) == 1 && !is.null(constants[[value]]))
        x[["parameters"]][[a]] = constants[[value]]
    }
    x[["model"]] = import_constants(inner, nested, complete)
    return(x)
  }
  for (k in seq_along(x))
    if (is.list(x[[k]]))
      x[k] = list(import_constants(x[[k]], given, complete))
  x
}

# (IF1 (e)) the constants (the file's defaults and those given at run time)
# against the types declared in the constants section
check_constant_types <- function(constants, types, import = NULL)
{
  for (name in intersect(names(types), names(constants)))
  {
    value = constants[[name]]
    type = types[[name]]
    ok = switch(type,
                real = is.numeric(value) && length(value) == 1,
                int = is.numeric(value) && length(value) == 1 && !is.na(value) && value == round(value),
                logical = is.logical(value) && length(value) == 1,
                string = is.character(value) && length(value) == 1,
                vector = is.numeric(value) && (is.null(dim(value)) || (length(dim(value)) == 2 && min(dim(value)) == 1)),
                matrix = is.numeric(value) && (is.null(dim(value)) || length(dim(value)) == 2),
                TRUE)
    if (!ok)
      stop(paste("The constant ", name, if (!is.null(import)) paste(" of the imported file", import), " is declared ", type, ", but its value is ",
                 if (is.character(value)) "a string" else if (is.logical(value)) "logical" else if (!is.numeric(value)) class(value)[1]
                 else if (length(value) == 1) value else if (is.null(dim(value))) paste(length(value), "numbers")
                 else paste("a", paste(dim(value), collapse = " x "), "matrix"),
                 ".", sep = ""), call. = FALSE)
  }
  invisible(NULL)
}

# (IF1 (d)) initial values against the declarations of the parameters section
# (kind, sizes, range), the sizes named by constants taken from the run's
# constants. Variables not declared, or not given, are not checked.
check_initial_values <- function(initial_values, declarations, constants)
{
  if (length(declarations) == 0)
    return(invisible(NULL))
  for (chain in seq_along(initial_values))
  {
    point = initial_values[[chain]]
    for (name in intersect(names(declarations), names(point)))
    {
      d = declarations[[name]]
      if (identical(d$type, "any"))
        next
      value = point[[name]]
      where = paste("initial_values (chain ", chain, "): ", name, sep = "")
      sizes = lapply(d$sizes, function(s) if (is.character(s)) constants[[s]] else s)
      dims = if (is.null(dim(value))) c(length(value), 1) else dim(value)
      if (!is.numeric(value))
        stop(paste(where, " is not numeric.", sep = ""), call. = FALSE)
      if (d$type %in% c("real", "int") && length(value) != 1)
        stop(paste(where, " is declared ", d$type, ", but has ", length(value), " values.", sep = ""), call. = FALSE)
      if (identical(d$type, "int") && any(value != round(value), na.rm = TRUE))
        stop(paste(where, " is declared int, but is not a whole number.", sep = ""), call. = FALSE)
      if (identical(d$type, "vector"))
      {
        if (min(dims) != 1)
          stop(paste(where, " is declared a vector, but is a ", paste(dims, collapse = " x "), " matrix.", sep = ""), call. = FALSE)
        if (length(sizes) >= 1 && is.numeric(sizes[[1]]) && length(value) != sizes[[1]])
          stop(paste(where, " is declared vector[", sizes[[1]], "], but has ", length(value), " values.", sep = ""), call. = FALSE)
      }
      if (identical(d$type, "matrix"))
        for (k in seq_along(sizes))
          if (is.numeric(sizes[[k]]) && dims[k] != sizes[[k]])
            stop(paste(where, " is declared matrix[", paste(sapply(sizes, function(s) if (is.null(s)) "" else s), collapse = ", "),
                       "], but is ", paste(dims, collapse = " x "), ".", sep = ""), call. = FALSE)
      if (any(value < d$lower | value > d$upper, na.rm = TRUE))
        stop(paste(where, " is declared on [", d$lower, ", ", d$upper, "], but has a value outside it.", sep = ""), call. = FALSE)
    }
  }
  invisible(NULL)
}

# Whether a constant's value given when running is the value it was compiled with
same_constant_value <- function(compiled, given)
{
  if (is.numeric(compiled) && is.numeric(given))
    return(length(compiled) == length(given) && NROW(compiled) == NROW(given) &&
           all(as.numeric(compiled) == as.numeric(given)))
  identical(compiled, given)
}

# The names a run-time setting may have: the R argument's name, or its short
# form (number_of_particles: particles; smc_iterations_to_store:
# iterations_to_store) (dev/ilike-language.md 4.7)
setting_aliases <- function(name)
{
  unique(c(name, sub("^number_of_", "", name), sub("^[a-z]+_iterations_to_store$", "iterations_to_store", name)))
}

# The arguments of an algorithm function that a file may set
settable_arguments <- function(formal_names)
{
  setdiff(formal_names, c("recipe", "results_name", "results_path", "model_parameter_list", "algorithm_parameter_list",
                          "external_packages", "julia_bin_dir", "julia_required_libraries",
                          "verify_cpp_function_types", "keep_temporary_recipe_code", "algorithm"))
}

# Run-time settings from the chosen algorithm section: each sets the
# argument of the same name (or short name), unless it was given in the call
# (dev/ilike-language.md 4.7). given: the names of the arguments in the call;
# env: the calling function's environment; formal_names: its arguments.
# unknown: "refuse" (an algorithm runner: a setting it does not have is a typo,
# or a section written for another algorithm) or "ignore" (evaluate_log: it
# borrows the section of whatever algorithm the file runs, so it takes the
# settings it has, seed above all, and leaves the algorithm's own, particles
# and so on, to that algorithm; C1661).
apply_algorithm_settings <- function(settings, given, env, formal_names, unknown = c("refuse", "ignore"))
{
  unknown = match.arg(unknown)
  if (length(settings) == 0)
    return(invisible(NULL))
  settable = settable_arguments(formal_names)
  for (key in names(settings))
  {
    target = NULL
    for (f in settable)
      if (key %in% setting_aliases(f))
        target = f
    if (is.null(target) && (unknown == "ignore"))
      next
    if (is.null(target))
      stop(paste("The setting ", key, " in the algorithm section is not a setting of this algorithm (settings: ",
                 paste(sapply(settable, function(f) setting_aliases(f)[length(setting_aliases(f))]), collapse = ", "),
                 ").", sep = ""), call. = FALSE)
    if (!(target %in% given))
      assign(target, settings[[key]], envir = env)
  }
  invisible(NULL)
}

is_module_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && ("ilike_module" %in% names(x))
}

# The algorithmic likelihoods of a recipe: each imported file is compiled
# (in either format), its algorithm chosen, and the arguments missing from
# the call (pf(inner, ...)) are taken from that algorithm's settings
# (dev/ilike-language.md 4.7).
resolve_modules <- function(x)
{
  if (!is.list(x) || length(x) == 0)
    return(x)
  for (k in seq_along(x))
  {
    item = x[[k]]
    if (is.list(item) && is_module_placeholder(item$model))
      x[[k]] = resolve_algorithmic_likelihood(item)
    else if (is.list(item))
      x[[k]] = resolve_modules(item)
  }
  x
}

resolve_algorithmic_likelihood <- function(node)
{
  placeholder = node$model
  path = placeholder$path
  if (!grepl("^(/|[A-Za-z]:)", path))
    path = file.path(dirname(placeholder$importer), path)
  if (!file.exists(path))
    stop(paste(placeholder$importer, ": the imported file ", placeholder$path, " was not found (looked for ", path, ").", sep = ""),
         call. = FALSE)
  inner = compile(path)
  settings = list()
  if (identical(inner$language, "ilike"))
  {
    algorithm = if (is.null(placeholder$algorithm) || placeholder$algorithm == "") NULL else placeholder$algorithm
    prepared = prepare_recipe(inner, algorithm, list(), imports_complete = FALSE)
    inner = prepared$recipe
    settings = prepared$settings
    # (IF2, C419) the imported file's own constants: its defaults here,
    # overridden when running by those given for it under the import's name
    # (import_constants)
    node$import_name = placeholder$ilike_module
    node$constants = prepared$model_parameter_list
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

foreign_key <- function(p)
{
  # (generalised-bayes.md GB-18) a generator's simulator also by its noise
  paste(p$role, p$output, p$expression, if (!is.null(p$noise_dimension)) paste(p$noise_dimension, p$noise_function, p$noise_rows),
        if (!is.null(p$cpp_name)) p$cpp_name, sep = "\r")
}

# (GB-18) a scoring rule's generator in another language (role
# generator_simulate: x = h(parameters, u), with u drawn by ilike, normal(d),
# or by a C++ function) or its Jacobian (role generator_jacobian: dx/d variable
# at u, one row per element of x, one column per element of the variable): an R
# function of variable, parameters and u evaluating the call (in R, or calling
# the Python or Julia function loaded into R), and the C++ function calling it,
# with the signature of the role
# (GB-19 S3b3) with covariates, given the data: the simulator f(parameters,
# data) (role simulate_given_data), the generator h(parameters, u, data) (role
# generator_simulate_given_data; normal(d) draws d normals per row of the first
# covariate) and its Jacobian J(variable, parameters, u, data), the data a named
# list (a dict in Python)
generator_foreign_wrapper <- function(p, expression, number)
{
  r_name = paste("ilike_generator_function_", number, sep = "")
  given_data = p$role %in% c("simulate_given_data", "generator_simulate_given_data", "generator_jacobian_given_data")
  # (GB4-M) one row at a time: the row t too
  per_row = p$role %in% c("forecast_simulate", "forecast_generator_simulate", "forecast_jacobian")
  arguments = if (p$role == "summary_jacobian") "function(data) "
              else if (p$role == "simulate_given_data") "function(parameters, data) "
              else if (p$role == "forecast_simulate") "function(parameters, data, t) "
              else if (per_row) "function(variable, parameters, u, data, t) "
              else if (given_data) "function(variable, parameters, u, data) "
              else "function(variable, parameters, u) "
  assign(r_name, eval(parse(text = paste(arguments, expression, sep = "")), envir = globalenv()), envir = globalenv())
  name = paste(p$role, number, sep = "")
  call_r = paste('Function f(Environment::global_env()["', r_name, '"]); Function as_matrix("as.matrix");', sep = "")
  u_value = "NumericVector(u.begin(), u.end())"
  data_argument = if (per_row) ", parameters_to_list(data), t" else if (given_data) ", parameters_to_list(data)" else ""
  data_signature = if (per_row) ", const Data &data, int t" else if (given_data) ", const Data &data" else ""
  # (GB-19 S1) the data variables (several separated by ";"): one vector for
  # one variable, or a named list (a dict in Python) of them
  into_output = function(what)
    c(paste("  const std::vector<std::string> names = ", paste("{", paste('"', strsplit(p$output, ";", fixed = TRUE)[[1]], '"', sep = "", collapse = ", "), "}", sep = ""), ";", sep = ""),
      "  Data output;",
      "  if (Rf_isNewList(x))",
      "  {",
      "    List values(x);",
      "    for (const std::string &v : names)",
      "    {",
      "      if (!values.containsElementNamed(v.c_str()))",
      paste("        Rcpp::stop(\"the ", what, " gave no values for the data variable \" + v + \".\");", sep = ""),
      "      NumericVector one = as<NumericVector>(values[v]);",
      "      output[v] = arma::colvec(one.begin(), one.size());",
      "    }",
      "  }",
      "  else",
      "  {",
      "    if (names.size() != 1)",
      paste("      Rcpp::stop(\"a ", what, " of several data variables returns them by name (a named list, or a dict in Python).\");", sep = ""),
      "    NumericVector one = as<NumericVector>(x);",
      "    output[names[0]] = arma::colvec(one.begin(), one.size());",
      "  }")
  # (GB-22) a generator's noise drawn by a function in another language: called with seed (drawn from the run's
  # stream for each draw: the function seeds its own generator with it), data and t; its C++ wrapper has the name
  # the lowering declared (the generated simulators call it)
  if (p$role %in% c("generator_noise", "generator_noise_given_data", "forecast_noise"))
  {
    assign(r_name, eval(parse(text = paste("function(seed, data = NULL, t = NULL) ", expression, sep = "")), envir = globalenv()),
           envir = globalenv())
    name = p$cpp_name
    extra = switch(p$role, generator_noise = "", generator_noise_given_data = ", const Data &data", forecast_noise = ", const Data &data, int t")
    call_args = switch(p$role, generator_noise = "", generator_noise_given_data = ", Named(\"data\") = parameters_to_list(data)",
                       forecast_noise = ", Named(\"data\") = parameters_to_list(data), Named(\"t\") = t")
    signature = paste("arma::colvec (*funcPtr)(RandomNumberGenerator &rng", extra, ")", sep = "")
    code = c(paste("arma::colvec ", name, "(RandomNumberGenerator &rng", extra, ")", sep = ""), "{",
             paste("  ", call_r, sep = ""),
             "  // (a seed from the run's stream, a whole number below 2^31: R's set.seed and numpy take it, as an integer)",
             "  const int seed = int(rng() % 2147483647ULL);",
             paste("  NumericVector x = as<NumericVector>(f(Named(\"seed\") = seed", call_args, "));", sep = ""),
             "  return arma::colvec(x.begin(), x.size());", "}", "")
    getter = paste(name, "getXPtr", sep = "_")
    code = c(code, "// [[Rcpp::export]]", paste("SEXP ", getter, "() {", sep = ""),
             paste("  typedef ", signature, ";", sep = ""),
             paste("  return XPtr<funcPtr>(new funcPtr(&", name, "));", sep = ""), "}", "")
    return(list(code = code, getter = list(getter = getter, type = 0, cpp_name = name)))
  }
  if (p$role == "forecast_simulate")
  {
    signature = "Data (*funcPtr)(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)"
    code = c(paste("Data ", name, "(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)", sep = ""), "{",
             paste("  ", call_r, sep = ""),
             "  SEXP x = f(parameters_to_list(parameters), parameters_to_list(data), t);",
             into_output("forecast"), "  return output;", "}", "")
  }
  else if (p$role == "simulate_given_data")
  {
    signature = "Data (*funcPtr)(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)"
    code = c(paste("Data ", name, "(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)", sep = ""), "{",
             paste("  ", call_r, sep = ""),
             "  SEXP x = f(parameters_to_list(parameters), parameters_to_list(data));",
             into_output("simulator"), "  return output;", "}", "")
  }
  else if (p$role %in% c("generator_simulate", "generator_simulate_given_data", "forecast_generator_simulate"))
  {
    # (GB-19 S2) a simulation made again from its noise (ilike_given_noise), for its gradient
    draw = c("  arma::colvec u;", "  const arma::mat* ilike_replay = parameters.find_vector(\"ilike_given_noise\");",
             "  if (ilike_replay != NULL)", "    u = arma::vectorise(*ilike_replay);", "  else", "  {",
             if (as.numeric(p$noise_dimension) > 0)
               c("  const arma::mat* ilike_given = parameters.find_vector(\"ilike_standard_normals\");",
                 "  if (ilike_given != NULL)", "    u = arma::vectorise(*ilike_given);",
                 paste("  else", "\n    u = arma::colvec(rnorm(rng, ", as.integer(p$noise_dimension),
                       if (given_data) paste('*data["', p$noise_rows, '"].n_rows', sep = ""), "));", sep = ""))
             else
               paste("  u = ::", p$noise_function, "(rng", if (per_row) ", data, t" else if (given_data) ", data", ");", sep = ""),
             "  }")
    signature = paste("Data (*funcPtr)(RandomNumberGenerator &rng, const Parameters &parameters", data_signature, ")", sep = "")
    code = c(paste("Data ", name, "(RandomNumberGenerator &rng, const Parameters &parameters", data_signature, ")", sep = ""), "{", draw,
             paste("  ", call_r, sep = ""),
             paste("  SEXP x = f(std::string(\"\"), parameters_to_list(parameters), ", u_value, data_argument, ");", sep = ""),
             into_output("generator"),
             "  output[\"ilike_noise\"] = u;", "  return output;", "}", "")
  }
  else if (p$role == "summary_jacobian")
  {
    # (GB-19 S2) d s / d x at a simulation, from the simulation's data variables
    signature = "arma::mat (*funcPtr)(const Data &data)"
    code = c(paste("arma::mat ", name, "(const Data &data)", sep = ""), "{",
             paste("  ", call_r, sep = ""),
             "  NumericMatrix j = NumericMatrix(as_matrix(f(parameters_to_list(data))));",
             "  return arma::mat(j.begin(), j.nrow(), j.ncol(), true);", "}", "")
  }
  else
  {
    signature = paste("arma::mat (*funcPtr)(const std::string &variable, const Parameters &parameters, const arma::colvec &u", data_signature, ")", sep = "")
    code = c(paste("arma::mat ", name, "(const std::string &variable, const Parameters &parameters, const arma::colvec &u", data_signature, ")", sep = ""), "{",
             paste("  ", call_r, sep = ""),
             paste("  NumericMatrix j = NumericMatrix(as_matrix(f(variable, parameters_to_list(parameters), ", u_value, data_argument, ")));", sep = ""),
             "  return arma::mat(j.begin(), j.nrow(), j.ncol(), true);", "}", "")
  }
  getter = paste(name, "getXPtr", sep = "_")
  code = c(code, "// [[Rcpp::export]]", paste("SEXP ", getter, "() {", sep = ""),
           paste("  typedef ", signature, ";", sep = ""),
           paste("  return XPtr<funcPtr>(new funcPtr(&", name, "));", sep = ""), "}", "")
  list(code = code, getter = list(getter = getter, type = 0, cpp_name = name))
}

collect_foreign_placeholders <- function(x, found = list())
{
  if (is_foreign_placeholder(x))
    return(c(found, list(x)))
  if (is.list(x))
    for (item in x)
      found = collect_foreign_placeholders(item, found)
  found
}

# the old format's group (block type) of a role, as extract_block needs it
foreign_block_type <- function(role)
{
  if (role == "data") return("data")
  if (role == "mcmc_weights") return("method")
  if (grepl("transition_proposal$", role)) return("transition_proposal")
  if (grepl("transition", role)) return("transition_model")
  for (p in c("unadjusted", "imh", "mh", "m", "is"))
    if (grepl(paste("_", p, "_proposal$", sep = ""), role))
      return(paste(p, "_proposal", sep = ""))
  "factor"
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
               "or pass them to compile(model_parameter_list = list(...)).", sep = ""), call. = FALSE)
  call = do.call("substitute", list(parse(text = expression)[[1]], constants[used]))
  paste(deparse(call, width.cutoff = 500L), collapse = " ")
}

# The C++ wrapper of each function in another language: the old format's
# code for an R expression in the block of the same role (extract_block),
# which defines an R function calling it and a C++ function calling that.
generate_foreign_wrappers <- function(x, constants, declared, external_packages, julia_bin_dir, julia_required_libraries)
{
  code = character(0)
  getters = list()
  for (p in collect_foreign_placeholders(x))
  {
    key = foreign_key(p)
    if (!is.null(getters[[key]]))
      next
    expression = substitute_constants(p$expression, constants, declared)
    block_function = if (p$output != "") paste(p$output, "=", expression, sep = "") else expression
    # a number unique in the session: the generated R and C++ functions are
    # named by role and number
    .ilike_env$foreign_count = if (is.null(.ilike_env$foreign_count)) 1 else .ilike_env$foreign_count + 1
    number = 100000 + .ilike_env$foreign_count
    # (GB-18) a scoring rule's generator and its Jacobian: wrapped here, not by the old format's blocks
    if (p$role %in% c("generator_simulate", "generator_jacobian", "summary_jacobian", "simulate_given_data",
                      "generator_simulate_given_data", "generator_jacobian_given_data", "forecast_simulate",
                      "forecast_generator_simulate", "forecast_jacobian", "generator_noise", "generator_noise_given_data",
                      "forecast_noise"))
    {
      wrapper = generator_foreign_wrapper(p, expression, number)
      code = c(code, wrapper$code)
      getters[[key]] = wrapper$getter
      next
    }
    block_type = foreign_block_type(p$role)
    file_name = tempfile(fileext = ".cpp")
    connection = file(file_name, open = "w")
    blocks = tryCatch(
      extract_block(list(order_of_mcmc = c()), block_type, p$role, number, 0, "", block_function, FALSE, list(),
                    FALSE, external_packages, julia_bin_dir, julia_required_libraries, connection, FALSE, 1, FALSE, FALSE),
      error = function(e) {
        close(connection)
        message = sub("^Block [^,]*, line number [0-9]*: ", "", conditionMessage(e))
        stop(paste("The call ", expression, " (used as ", p$role, "): ", message, sep = ""), call. = FALSE)
      })
    close(connection)
    code = c(code, readLines(file_name))
    unlink(file_name)
    entry = blocks[[block_type]][[number]]
    getter = names(entry)[grepl("getXPtr", names(entry))][1]
    getters[[key]] = list(getter = getter, type = entry$type, cpp_name = paste(p$role, number, sep = ""))
  }

  # gradients by finite differences of a log density in another language
  # (gradient = autodiff, dev/plan.md 3.10): central differences, in C++
  # (ilike_finite_difference_gradient, in the generated code), of the C++
  # wrapper made above for the log density
  for (p in collect_finite_difference_placeholders(x))
  {
    key = finite_difference_key(p)
    if (!is.null(getters[[key]]))
      next
    log_name = getters[[foreign_key(p$log)]]$cpp_name
    log_signature = ilike_find_cpp_function_signature(paste(code, collapse = "\n"), log_name)
    log_arguments = c(if (grepl("Parameters", log_signature, fixed = TRUE)) "p",
                      if (grepl("Data", log_signature, fixed = TRUE)) "data")
    prior = identical(p$ilike_finite_difference, "prior")
    name = paste("ilike_finite_difference_", log_name, sep = "")
    arguments = paste("const std::string &variable, const Parameters &parameters", if (!prior) ", const Data &data", sep = "")
    code = c(code, "",
             paste("arma::mat ", name, "(", arguments, ")", sep = ""), "{",
             paste("  return ilike_finite_difference_gradient([&](const Parameters &p) { return (double)", log_name, "(",
                   paste(log_arguments, collapse = ", "), "); }, variable, parameters);", sep = ""), "}", "")
    pt = parameter_types_for_cpp(paste("arma::mat ", name, "(", arguments, ")", sep = ""))
    rt = return_types_for_cpp(p$role, 0, pt[[1]], pt[[2]], pt[[3]], pt[[4]])
    getter = paste(name, "getXPtr", sep = "_")
    code = c(code, "// [[Rcpp::export]]", paste("SEXP ", getter, "() {", sep = ""),
             paste("  typedef", rt[[1]], "(*funcPtr)(", rt[[2]], ");"),
             paste("  return XPtr<funcPtr>(new funcPtr(&", name, "));", sep = ""), "}", "")
    getters[[key]] = list(getter = getter, type = rt[[4]])
  }
  list(code = code, getters = getters)
}

is_finite_difference_placeholder <- function(x)
{
  is.list(x) && !is.null(names(x)) && ("ilike_finite_difference" %in% names(x))
}

finite_difference_key <- function(p)
{
  paste("finite_difference", p$role, foreign_key(p$log), sep = "\r")
}

collect_finite_difference_placeholders <- function(x, found = list())
{
  if (is_finite_difference_placeholder(x))
    return(c(found, list(x)))
  if (is.list(x))
    for (item in x)
      found = collect_finite_difference_placeholders(item, found)
  found
}

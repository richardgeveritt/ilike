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
  sde_jacobian = c("arma::mat", "const arma::colvec &x, const Parameters &parameters"),
  sde_flow = c("arma::colvec", "const arma::colvec &x, double h, const Parameters &parameters"),
  sde_log_jacobian = c("double", "const arma::colvec &x, double h, const Parameters &parameters"),
  mfds_simulate = c("Data", "RandomNumberGenerator &rng, const Parameters &parameters"),
  mfds_prior = c("Data", ""),
  mfds_mean = c("Data", "const Parameters &parameters"),
  mfds_transform = c("Parameters", "const Parameters &parameters"),
  plate_structure = c("Data", "const Data &data"),
  plate_term = c("double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term"),
  # a grouped plate (C391): an item's label and statistics, a group's value
  plate_item = c("void", "const Parameters &parameters, const Data &data, const arma::mat &items, size_t item, double *label, double *statistics"),
  plate_group = c("double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term, const double *statistics"),
  plate_gradients = c("void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data"),
  # (C532) the gradients of chosen terms of a plate (minibatches)
  plate_terms = c("void", "const Parameters &parameters, const Data &data, const arma::mat &terms, const uint32_t* which, size_t first, size_t n, double* values"),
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
  # (engine.md TL) a transform's limits that are not numbers, for each element, and the gradient passed back through them
  transform_limits = c("void", "const Parameters &parameters, arma::mat &lower, arma::mat &upper"),
  transform_limits_gradient = c("void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const arma::mat &d_lower, const arma::mat &d_upper"),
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
  given = names(given_values)
  if (length(given_values) > 0 && (is.null(given) || all(given == "")) &&
      length(lowered$declared_constants) > 0 && all(grepl("^p[0-9]+$", lowered$declared_constants)))
    names(given_values) = paste("p", seq_along(given_values), sep = "")
  for (name in names(given_values))
    if (name != "")
      constants[[name]] = given_values[[name]]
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
                 "give it a default in the constants section or pass it to compile(constants = list(...)).", sep = ""),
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

  # (C2520) the constants the user's C++ reads, as parameters["name"] (any
  # mention of "name" counts: a constant too many does no harm)
  # (C2580: declared or not, so that a value can be given for what the C++
  # reads, e.g. proposal_parameters["sd"], in a file that does not declare it)
  # (and (C2650) those that a variable of the importing file replaces, for their
  # own values when the parameters do not have it)
  cpp_constants = union(quoted_names(lowered$user_code), lowered$outer_constants)
  constants_setter = NULL
  ode_setter = NULL
  if (length(getters) > 0 || length(foreign$code) > 0)
  {
    sets_file = grepl("ilike_model_file()", lowered$generated_code, fixed = TRUE)
    solves_odes = grepl("ilike::ode_solve", lowered$generated_code, fixed = TRUE)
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
                 # (the differential equations' solver)
                 if (grepl("ilike::ode_solve", lowered$generated_code, fixed = TRUE)) '#include <ilike_ode.h>' else character(0),
                 'using namespace ilike;',
                 '',
                 lowered$user_code,
                 '',
                 constant_code,
                 lowered$generated_code,
                 if (sets_file) c('', '// [[Rcpp::export]]', 'void ilike_model_set_file(std::string file) { ilike_model_file() = file; }') else character(0),
                 if (solves_odes) c('', '// [[Rcpp::export]]', 'void ilike_model_set_ode_solver(int method, double tolerance, double absolute_tolerance, double max_steps, int steps)',
                                    '{', '  ilike::OdeSolver &solver = ilike_model_ode_solver();', '  solver.method = (method == 1) ? ilike::OdeSolver::rk45 : ((method == 2) ? ilike::OdeSolver::rk4 : ilike::OdeSolver::implicit);',
                                    '  solver.tolerance = tolerance;', '  solver.absolute_tolerance = absolute_tolerance;', '  solver.max_steps = max_steps;', '  solver.steps = steps;', '  ilike_model_ode_generation() += 1.0;', '}',
                                    '', '// [[Rcpp::export]]', 'std::vector<double> ilike_model_ode_count(bool reset)', '{', '  ilike::OdeCounts &c = ilike_model_ode_counts();',
                                    '  std::vector<double> counts = {(double)c.solved, (double)c.too_many_steps, (double)c.not_finite};', '  if (reset) c.solved = c.too_many_steps = c.not_finite = 0;', '  return counts;', '}') else character(0),
                 if (length(cpp_constants) > 0) c('', '// [[Rcpp::export]]', 'void ilike_model_set_constants(Rcpp::List constants) { Parameters::run_constants() = list_to_parameters(constants); }') else character(0),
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
    if (solves_odes) # (kept by a key, as the constants' below)
    {
      ode_setter = paste0("model_", length(.ilike_env$ode_setters) + 1)
      .ilike_env$ode_setters[[ode_setter]] = get("ilike_model_set_ode_solver", envir = globalenv())
      .ilike_env$ode_counters[[ode_setter]] = get("ilike_model_ode_count", envir = globalenv())
    }
    # (C2520) kept by a key, since the next model's has the same name
    if (length(cpp_constants) > 0)
    {
      constants_setter = paste0("model_", length(.ilike_env$constant_setters) + 1)
      .ilike_env$constant_setters = c(.ilike_env$constant_setters,
                                      stats::setNames(list(get("ilike_model_set_constants", envir = globalenv())), constants_setter))
    }
  }

  recipe = with_importing_variables(lowered$variables, setdiff(quoted_names(lowered$user_code), lowered$declared_constants),
                                    resolve_modules(replace_placeholders(lowered$recipe, types, foreign$getters), import_given))
  recipe$algorithms = replace_placeholders(lowered$algorithms, types, foreign$getters)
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
  # whether a run draws in R, there or in a file imported (seed_run); its C++ alone is
  # noted apart, for prepare_parallel()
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
  if (!is.list(given_values))
    given_values = as.list(given_values)
  prepare = function(can_compile_again)
    prepare_recipe_in_core(recipe, algorithm, given_values, transform_allowed, enk_likelihood_allowed, imports_complete, sets_constants, can_compile_again)
  prepared = from_core(prepare(TRUE))

  # (C2520) constants fixed when compiling, given other values: compiled again, here
  if (!is.null(prepared$compile_again))
  {
    given_values = prepared$given
    again = recompile_with_constants(recipe, given_values, vapply(prepared$compile_again, constant_text, character(1), given = given_values))
    if (!is.null(again))
      return(prepare_recipe(again, algorithm, given_values, transform_allowed = transform_allowed,
                            imports_complete = imports_complete, enk_likelihood_allowed = enk_likelihood_allowed))
    prepared = from_core(prepare(FALSE), warn = FALSE)
  }

  # what is kept in R: the entries of the section that R's code reads, for the check that
  # every line of it is read (section_entries_read_in_r), and the models' compiled setters
  if (prepared$has_section)
    .ilike_env$methods_read = character(0)
  if (sets_constants && imports_complete)
    set_run_constants(prepared$constant_setters, prepared$read_constants)
  if (sets_constants)
  {
    for (s in prepared$ode_solvers)
      do.call(.ilike_env$ode_setters[[s[[1]]]], s[-1])
    note_section_entry_read("ode_solver")
  }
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
  constants = lapply(constants, function(value) { storage.mode(value) = "double"; value })
  for (key in setdiff(.ilike_env$constants_set_by, setters))
    .ilike_env$constant_setters[[key]](list())
  for (key in setters)
    .ilike_env$constant_setters[[key]](constants)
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
watch_odes <- function(recipe, frame)
{
  models = ode_models(recipe)
  if (length(models) == 0)
    return(invisible(NULL))
  for (key in models)
    .ilike_env$ode_counters[[key]](TRUE)
  report = function()
  {
    counts = Reduce(`+`, lapply(models, function(key) .ilike_env$ode_counters[[key]](TRUE)))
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

# The names a file's C++ mentions between quotes, as in parameters["name"]
quoted_names <- function(code)
{
  if (length(code) == 0 || !nzchar(code[1]))
    return(character(0))
  unique(gsub("\"", "", regmatches(code, gregexpr("\"[A-Za-z][A-Za-z0-9_.]*\"", code))[[1]], fixed = TRUE))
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

# (IF1 (d)) initial values against the declarations of the parameters section
# (kind, sizes, range), the sizes named by constants taken from the run's
# constants. Variables not declared, or not given, are not checked.
check_initial_values <- function(initial_values, declarations, constants)
{
  if (length(declarations) > 0)
    from_core(check_initial_values_in_core(initial_values, declarations, constants))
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
               "or pass them to compile(constants = list(...)).", sep = ""), call. = FALSE)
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

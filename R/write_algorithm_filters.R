# write_algorithm() for the filters PF(), KF() and EnKF(), for IENKI(), and for
# likelihoods that are computed by a filter on another file's model
# (factor f = pf(inner), kf(inner) or enkf(inner)). The pieces shared with the
# other algorithms are in write_algorithm.R and write_algorithm_smc.R.
#
# In these texts x_t is the whole state and y_t the data at step t, whatever
# their names in the file, which are given beside them.

# --- the parts of a state-space model --------------------------------------------------

# The numbers of a Gaussian model that has a constant or an expression among its
# arguments: the file's compiled code has them, as functions of no parameters
# marked "..._numeric". Constants have their values of this run, since other
# values compile the file again. The names of its data and state are strings there.
with_numbers <- function(entry)
{
  for (flag in grep("_numeric$", names(entry), value = TRUE))
  {
    key = sub("_numeric$", "", flag)
    if (!is.numeric(entry[[key]]))
    {
      value = tryCatch(generated_function_value(entry[[key]], FALSE, !identical(as.numeric(entry$type), 1)), error = function(e) NULL)
      if (is.numeric(value))
        entry[[key]] = value
    }
  }
  for (key in grep("_(data|transition)(_state)?_variable$", names(entry), value = TRUE))
    if (!is.character(entry[[key]]))
      entry[[key]] = tryCatch(generated_function_value(entry[[key]], TRUE, FALSE), error = function(e) NULL)
  entry
}
# the settings of a transition or measurement that do not change a run's steps:
# derivatives, and notes for the engine about what an argument reads
is_note <- function(keys) grepl("(_vjp|_hvp|gradient|hessian|_numeric$|_parameters_only$|_reads$|_reads_automatic$)", keys)

# "A: 0.9" for a number or matrix of the file, "A: the value of the function f" for a function
matrix_item <- function(symbol, value, w, meaning = NULL, covariance = FALSE)
{
  if (is.numeric(value))
    return(where_item(symbol, value, w, meaning, covariance = covariance))
  name = function_name_of(value)
  paste0("$", symbol, "$", if (is.null(meaning)) "" else paste0(", ", meaning), ": ",
         if (is.null(name) || startsWith(name, "ilike_")) "an expression in the file, which reads the parameters" else paste0("the value of ", function_text(value, w)))
}

# x_t given x_{t - 1}, as list(text, where, linear, gaussian); to and from: the symbols
# (mark: added to the letters, for one of several transitions; reads: what a function of the file is given)
state_equation <- function(entry, w, to = "x_{t}", from = "x_{t - 1}", mark = "", reads = from)
{
  kernel = entry$linear_gaussian_transition_model
  if (is.list(kernel))
  {
    a = bound_arguments(kernel, "linear_gaussian_transition_model", w$constants)
    A = argument(a, "matrix")
    Q = argument(a, "covariance")
    unused_arguments(a)
    entry$linear_gaussian_transition_matrix = A
    entry$linear_gaussian_transition_covariance = Q
  }
  if (is.list(entry$sde))
    return(sde_equation(entry$sde, w, to, from))
  if (!is.null(entry$linear_gaussian_transition_matrix))
    return(list(text = paste0(to, " \\sim ", normal_tex(paste0("A", mark, " \\, ", from), paste0("Q", mark))), linear = TRUE,
                where = c(matrix_item(paste0("A", mark), entry$linear_gaussian_transition_matrix, w), matrix_item(paste0("Q", mark), entry$linear_gaussian_transition_covariance, w, covariance = TRUE))))
  if (!is.null(entry$nonlinear_gaussian_transition_function))
    return(list(text = paste0(to, " \\sim ", normal_tex(paste0("a", mark, bracketed(reads)), paste0("Q", mark))), linear = FALSE,
                where = c(matrix_item(paste0("a", mark), entry$nonlinear_gaussian_transition_function, w), matrix_item(paste0("Q", mark), entry$nonlinear_gaussian_transition_covariance, w, covariance = TRUE))))
  if (!is.null(entry$categorical_transition_matrix))
    return(list(text = paste0("\\Pr\\left(", to, " = k \\mid ", from, " = j\\right) = P", if (nzchar(mark)) paste0("^{", bracketed(gsub("[_{}]", "", mark)), "}"), "_{jk}"), linear = FALSE, where = matrix_item(paste0("P", if (nzchar(mark)) paste0("^{", bracketed(gsub("[_{}]", "", mark)), "}")), entry$categorical_transition_matrix, w)))
  built_in = if (is.list(entry$transition_model)) entry$transition_model else entry$transition_proposal
  if (is.list(built_in))
  {
    a = bound_arguments(built_in, if (is.null(entry$transition_model)) "transition_proposal" else "transition_model", w$constants)
    template = proposal_templates[[a$name]]
    if (is.null(template) || !(a$name %in% c("norm_rw", "mvnorm_rw", "unif_rw", "mvunif_rw")))
      not_described(paste("its transition is", a$name))
    p = template(a, list(x = from, y = to, target = "", adapted = NULL, type = a$name), w)
    unused_arguments(a)
    return(list(text = sub(" &\\sim ", " \\sim ", p$lines, fixed = TRUE), where = p$where, linear = FALSE))
  }
  simulate = c(entry$simulate_transition_model, entry$simulate_transition_proposal)
  if (length(simulate) > 0)
  {
    evaluate = c(entry$evaluate_log_transition_model, entry$evaluate_log_transition_proposal)
    return(list(text = NULL, linear = FALSE,
                where = paste0("a draw is made by ", function_text(simulate[[1]], w), if (length(evaluate) == 0) "" else paste0(", and its log density is the value of ", function_text(evaluate[[1]], w)))))
  }
  not_described(if (!is.null(entry$sde)) "its transition is a stochastic differential equation"
                else "its transition is not known to write_algorithm()")
}

# the transition of a model, as items and whether it is linear and Gaussian
describe_transition <- function(recipe, w)
{
  entries = recipe$transition_model
  if (length(entries) > 1)
    return(describe_transitions(recipe, w))
  known = c("linear_gaussian_transition_model", "linear_gaussian_transition_variable", "linear_gaussian_transition_matrix", "linear_gaussian_transition_covariance", "linear_gaussian_transition_matrix_numeric",
            "linear_gaussian_transition_covariance_constant", "nonlinear_gaussian_transition_variable", "nonlinear_gaussian_transition_function", "nonlinear_gaussian_transition_covariance",
            "nonlinear_gaussian_transition_covariance_constant", "transition_model", "simulate_transition_model", "evaluate_log_transition_model", "categorical_transition_matrix", "transition_variable", "type", "sde")
  index = ssm_time_index(recipe, w$constants)
  bridges = if (is.null(recipe$bridges)) 1 else as.numeric(recipe$bridges)
  s = if (bridges > 1) "s" else "t"
  parts = lapply(entries, function(entry)
  {
    entry = with_numbers(entry)
    if (is.list(entry$sde))
    {
      entry$sde$h = index$time_step / (index$predictions * bridges)
      entry$sde$scheme_node = recipe$scheme
    }
    # (what is only a derivative is for gradients of the likelihood, not for a filter's run)
    extra = Filter(function(key) !is_note(key), setdiff(names(entry), known))
    e = state_equation(entry, w, paste0("x_{", s, "}"), paste0("x_{", s, " - 1}"))
    if (length(extra) > 0)
      not_described(paste("its transition has the setting", extra[1]))
    e
  })
  part = parts[[1]]
  list(linear = part$linear, density = !is.null(part$text) || !is.null(entries[[1]]$evaluate_log_transition_model),
       scheme = part$scheme, nonlinear = part$nonlinear, observed = part$observed, latent = part$latent, state = part$variables,
       item = paste0("Transition, $f\\left(x_{", s, "} \\mid x_{", s, " - 1}\\right)$", if (bridges > 1) ", one step of the filter" else "", ": ", if (is.null(part$text)) "" else paste0("$", part$text, "$, with "), paste(part$where, collapse = "; ")))
}

# a state of several variables, each with a transition of its own (in the recipe's order, where each comes after those
# whose new values it reads): x_t^{(1)}, x_t^{(2)}, ... Written from DirectTransitions' order and make_stacked_kalman() (src/)
state_part <- function(j, time) paste0("x_{", time, "}^{\\left(", j, "\\right)}")
stacked_parts <- function(parts) if (length(parts) == 1) parts else paste0("\\begin{pmatrix} ", paste(parts, collapse = " \\\\ "), " \\end{pmatrix}")
describe_transitions <- function(recipe, w)
{
  entries = lapply(recipe$transition_model, with_numbers)
  if (!is.null(recipe$twisting))
    not_described("twisting of a state with several transitions")
  names = lapply(entries, function(entry) unique(transition_names(entry)))
  if (any(lengths(names) != 1))
    not_described("one of its transitions changes several variables")
  names = unlist(names)
  w$state_parts = names
  known = c("linear_gaussian_transition_model", "linear_gaussian_transition_variable", "linear_gaussian_transition_matrix", "linear_gaussian_transition_covariance", "linear_gaussian_transition_matrix_numeric",
            "linear_gaussian_transition_covariance_constant", "nonlinear_gaussian_transition_variable", "nonlinear_gaussian_transition_function", "nonlinear_gaussian_transition_covariance",
            "nonlinear_gaussian_transition_covariance_constant", "transition_model", "simulate_transition_model", "evaluate_log_transition_model", "categorical_transition_matrix", "transition_variable", "transition_given", "transition_state", "type")
  s = if (is.null(recipe$bridges) || (as.numeric(recipe$bridges) == 1)) "t" else "s"
  before = paste0(s, " - 1")
  parts = lapply(seq_along(entries), function(j)
  {
    entry = entries[[j]]
    extra = Filter(function(key) !is_note(key), setdiff(names(entry), known))
    if (length(extra) > 0)
      not_described(paste("one of its transitions has the setting", extra[1]))
    given = as.character(unlist(entry$transition_given))
    symbol = function(v) state_part(match(v, names), if (v %in% given) s else before)
    state = if (is.null(entry$transition_state)) names[j] else as.character(unlist(entry$transition_state))
    if (anyNA(match(c(state, given), names)))
      not_described("a transition reads a variable that has none")
    reads = paste(c(paste0("x_{", before, "}"), vapply(given, symbol, character(1))), collapse = ", ")
    e = state_equation(entry, w, state_part(j, s), stacked_parts(vapply(state, symbol, character(1))), paste0("_{", j, "}"), reads)
    e$item = paste0(w$document$code(names[j]), ", $", state_part(j, s), "$: ", if (is.null(e$text)) "" else paste0("$", e$text, "$, with "), paste(e$where, collapse = "; "),
                    if (is.null(e$text) || !is.null(entry$nonlinear_gaussian_transition_function)) paste0(". What the functions read of the state is $", reads, "$") else "")
    e$density = !is.null(e$text) || !is.null(entry$evaluate_log_transition_model)
    e
  })
  every = function(name) all(vapply(parts, function(e) isTRUE(e[[name]]), logical(1)))
  list(linear = every("linear"), density = every("density"), several = names,
       item = c(paste0("Transition, $f\\left(x_{", s, "} \\mid x_{", before, "}\\right)$", if (s == "s") ", one step of the filter" else "", ": the product of the densities below. A draw from it is made in their order, each given the draws before it"),
                vapply(parts, function(e) paste0("Transition of ", e$item), character(1))))
}
# the matrices of the whole state, for the filters that use them
stacked_matrices_text <- function(recipe, w)
{
  n = length(w$state_parts)
  if (n == 0)
    return(NULL)
  c(w$document$paragraph(paste0("$x_{t}$ is here the vector of all the variables of the state, in the order above. Write the transition of each as $x_{t}^{\\left(j\\right)} \\sim \\mathcal{N}\\left(M_{j} \\, x_{t - 1} + L_{j} \\, x_{t}, Q_{j}\\right)$, where $M_{j}$ has the columns of $A_{j}$ for the values at step $t - 1$, $L_{j}$ those for the new values, and both have columns of zeros elsewhere. With $M$ and $L$ made of these, one below the other, and $D$ the block diagonal matrix of the $Q_{j}$,")),
    w$document$display("A &= \\left(\\mathbf{I} - L\\right)^{-1} M, \\quad Q = \\left(\\mathbf{I} - L\\right)^{-1} D \\left(\\mathbf{I} - L\\right)^{-\\top}"))
}
measurement_columns_text <- function(w)
  if (length(w$state_parts) == 0) NULL else w$document$paragraph("$H$ multiplies the whole state: it is the matrix of the measurement with its columns in the places of the variables that they are for, and columns of zeros for the others.")

# the measurements: list(number, item, kind, H) for each factor that is not the state's prior
describe_measurements <- function(w, numbers = NULL, inversion = FALSE)
{
  if (is.null(numbers))
    numbers = w$target_factors[!vapply(w$factors[w$target_factors], is_prior_factor, logical(1))]
  known = c("linear_gaussian_data_model", "linear_gaussian_data_variable", "linear_gaussian_data_state_variable", "linear_gaussian_data_matrix", "linear_gaussian_data_covariance", "linear_gaussian_data_matrix_numeric",
            "linear_gaussian_data_covariance_constant", "nonlinear_gaussian_data_variable", "nonlinear_gaussian_data_function", "nonlinear_gaussian_data_covariance", "nonlinear_gaussian_data_covariance_constant",
            "evaluate_log_likelihood", "maximum_log_likelihood", "second_gradient_directional", "plate", "type", "simulate_data_model", "data_variable",
            # (IENKI() simulates the data, whatever likelihood the file makes from the simulations)
            if (inversion) c("sbi_likelihood", "summary_statistics"))
  several = length(numbers) > 1
  measurements = lapply(seq_along(numbers), function(j)
  {
    k = numbers[j]
    f = with_numbers(w$factors[[k]])
    extra = Filter(function(key) !is_note(key), setdiff(names(f), known))
    name = w$factor_names[k]
    if (length(extra) > 0)
      not_described(paste0("the measurement ", name, " has the setting ", extra[1]))
    index = if (several) paste0("^{(", j, ")}") else ""
    y = paste0("y_{t}", index)
    label = paste0(w$document$code(name), ", $", y, "$: ")
    state = f$linear_gaussian_data_state_variable
    if (is.list(f$linear_gaussian_data_model))
    {
      a = bound_arguments(f$linear_gaussian_data_model, "linear_gaussian_data_model", w$constants)
      state = argument(a, "state_variables")
      f$linear_gaussian_data_matrix = argument(a, "matrix")
      f$linear_gaussian_data_covariance = argument(a, "covariance")
      unused_arguments(a)
    }
    H = paste0("H", if (several) paste0("_{", j, "}") else "")
    R = paste0("R", if (several) paste0("_{", j, "}") else "")
    if (!is.null(f$linear_gaussian_data_matrix))
      return(list(number = k, kind = "linear", label = label, y = y, H = H, R = R,
                  text = paste0("$", y, " \\sim ", normal_tex(paste0(H, " \\, ", state_read(state, w)), R), "$, with ",
                                paste(c(matrix_item(H, f$linear_gaussian_data_matrix, w), matrix_item(R, f$linear_gaussian_data_covariance, w, covariance = TRUE)), collapse = "; "))))
    if (!is.null(f$nonlinear_gaussian_data_function))
    {
      h = paste0("h", if (several) paste0("_{", j, "}") else "")
      return(list(number = k, kind = "nonlinear", label = label, y = y, H = h, R = R,
                  text = paste0("$", y, " \\sim ", normal_tex(paste0(h, bracketed("x_{t}")), R), "$, with ",
                                paste(c(matrix_item(h, f$nonlinear_gaussian_data_function, w), matrix_item(R, f$nonlinear_gaussian_data_covariance, w, covariance = TRUE)), collapse = "; "))))
    }
    if (!is.null(f$simulate_data_model))
      return(list(number = k, kind = "simulator", y = y, H = "h", R = R, item = paste0(label, "a draw given ", if (inversion) "$X$" else "$x_{t}$", " is made by ", function_text(f$simulate_data_model, w),
                                                                                    if (is.null(f$summary_statistics)) "" else paste0("; its summaries, and those of the data, are made by ", function_text(f$summary_statistics, w), ", and $", y, "$ and $h_{j}$ are the summaries"))))
    if (!is.null(f$evaluate_log_likelihood) && identical(function_name_of(f$evaluate_log_likelihood), paste0("ilike_local_whittle_", name)))
      return(list(number = k, kind = "density", y = y, H = NULL, R = NULL, item = paste0(label, local_whittle_item(name, w))))
    if (!is.null(f$evaluate_log_likelihood))
      return(list(number = k, kind = "density", y = y, H = NULL, R = NULL, item = paste0(label, "its log density given $x_{t}$ is the value of ", function_text(f$evaluate_log_likelihood, w))))
    not_described(paste("the measurement", name, "is not known to write_algorithm()"))
  })
  lapply(measurements, function(m)
  {
    if (is.null(m$item))
      m$item = paste0(m$label, m$text)
    m
  })
}

# a local_whittle(...) factor: its formula is the model's (write_model() writes it, with the recursion of the estimate)
local_whittle_item <- function(name, w)
{
  made = Filter(function(d) identical(d$factor, name), w$recipe$data_transforms)
  paste0("the local Whittle likelihood of the file at $x_{t}$, given an estimate $\\hat{I}_{t}$ of the spectrum of the data near step $t$, which is the same for every particle. ",
         if (length(made) > 0) paste0("$\\hat{I}_{t}$ is the recursive estimate after ", if (made[[1]]$hop == 1) "$t$" else paste0("$", number_tex(made[[1]]$hop), " \\, t$"), " values of ", w$document$code(made[[1]]$signal), ", with forgetting factor $\\rho = ", number_tex(made[[1]]$forgetting), "$ and lag window $\\nu = ", number_tex(made[[1]]$lag_window), "$, at ", number_tex(made[[1]]$frequencies), " frequencies; it is updated from one step to the next with the new values only")
         else "$\\hat{I}_{t}$ is found once for all the steps, from windows of the data",
         ". ", w$document$code("write_model()"), " writes the likelihood, its spectral density and the estimate as formulas")
}

# what a measurement's matrix multiplies: x_t, or some of its variables
state_read <- function(state, w)
{
  names = w$state_parts
  if (length(names) == 0)
    return("x_{t}")
  read = match(unlist(strsplit(as.character(unlist(state)), ";", fixed = TRUE)), names)
  if ((length(read) == 0) || anyNA(read))
    not_described("what a measurement reads of the state is not known")
  stacked_parts(vapply(read, state_part, character(1), time = "t"))
}

time_index_item <- function(index, w)
{
  steps = index$last - index$first + 1
  paste0("Steps: $t = 1, \\ldots, ", number_tex(steps), "$. Step $t$ has the time index ", w$document$code(index$index), " $= t", if (index$first == 1) "" else if (index$first < 1) paste0(" - ", 1 - index$first) else paste0(" + ", index$first - 1),
         "$ (the data's row $", if (index$first == 0) "t" else paste0("t + ", index$first), "$), the time ", w$document$code(index$time), " $= ", number_tex(index$initial_time), " + ", number_tex(index$time_step), " \\left(t - 1\\right)$",
         if (index$predictions == 1) "" else paste0(", and ", index$predictions, " transitions since step $t - 1$"), ". Functions of the file may depend on them")
}

# the state's distribution at the first step
first_state_item <- function(w, observed = NULL)
{
  priors = w$target_factors[vapply(w$factors[w$target_factors], is_prior_factor, logical(1))]
  # (it is not drawn from: it weights the first particles)
  if (!all(vapply(w$factors[priors], is_drawn_prior, logical(1))))
    not_described("a prior given by its log density alone, beside the state's distribution at the first step")
  if (length(observed) > 0)
    return(paste0("First state: ", paste(vapply(observed, w$document$code, character(1)), collapse = ", "), " is its first data",
                  if (length(priors) > 0) paste0(", and the rest is drawn from $p$: ", paste(vapply(priors, function(k) describe_factor(k, w), character(1)), collapse = "; ")) else ""))
  if (length(priors) == 0)
    not_described("the state has no distribution at the first step that write_algorithm() knows")
  paste0("First state, $x_{1} \\sim p$: ", paste(vapply(priors, function(k) describe_factor(k, w), character(1)), collapse = "; "))
}

transition_names <- function(entry)
{
  entry = with_numbers(entry)
  names = c(entry$transition_variable, entry$linear_gaussian_transition_variable, entry$nonlinear_gaussian_transition_variable)
  if (length(names) == 0) names else unlist(strsplit(names, ";", fixed = TRUE))
}

# A Gaussian likelihood of a model without time (MCMC(), SMC() and IS()), as a
# filter's measurement is written, with the names of its data and state; NULL if
# the factor is not one.
gaussian_likelihood <- function(k, w)
{
  f = with_numbers(w$factors[[k]])
  linear = !is.null(f$linear_gaussian_data_matrix) || is.list(f$linear_gaussian_data_model)
  if ((!linear && is.null(f$nonlinear_gaussian_data_function)) || !is.null(f$latent_measurement))
    return(NULL)
  tryCatch({
    m = describe_measurements(w, k)[[1]]
    data = c(f$linear_gaussian_data_variable, f$nonlinear_gaussian_data_variable, f$linear_gaussian_data_model$variables)[1]
    state = if (!linear) "X" else if (is.list(f$linear_gaussian_data_model))
      variables_tex(as.character(argument(bound_arguments(f$linear_gaussian_data_model, "linear_gaussian_data_model", w$constants), "state_variables")), w)
      else variables_tex(f$linear_gaussian_data_state_variable, w)
    paste0("the likelihood ", gsub("x_{t}", state, gsub("y_{t}", variables_tex(data, w), m$text, fixed = TRUE), fixed = TRUE))
  }, ilike_not_described = function(e) NULL)
}

model_items <- function(recipe, w, transition, measurements, index)
  w$document$items(c(if (length(transition$several) > 0) paste0("State $x_{t} = \\left(", paste(vapply(seq_along(transition$several), state_part, character(1), time = "t"), collapse = ", "), "\\right)$: ", paste(vapply(transition$several, w$document$code, character(1)), collapse = ", "), " in the file, in this order") else paste0("State $x_{t}$: ", paste(vapply(if (is.null(transition$state)) unique(unlist(lapply(recipe$transition_model, transition_names))) else transition$state, w$document$code, character(1)), collapse = ", "), " in the file"),
                     first_state_item(w, transition$observed), transition$item, if (length(measurements) > 0) paste0("Measurement ", vapply(measurements, function(m) m$item, character(1))), time_index_item(index, w)))

# "k times" for several transitions between two steps
several_times <- function(index) if (index$predictions == 1) "" else paste0(", ", index$predictions, " times in turn")

# --- the particle filter -----------------------------------------------------------------

# steered: twisting and bridges are written (by particle_filter_parts())
filter_options_not_described <- function(recipe, w, steered = FALSE)
{
  reasons = c(if (!steered && !is.null(recipe$twisting)) "twisting", if (!steered && !is.null(recipe$bridges)) "bridges between the steps",
              if (!all(vapply(recipe$data_transforms, function(d) identical(d$kind, "recursive_spectrum"), logical(1)))) "a transform of the data along the run",
              if (any(vapply(recipe$method, function(x) !is.null(x$smoothing), logical(1)))) "Pareto smoothing of the weights")
  w$whole = c(w$whole, reasons)
}

# list(settings, steps): a particle filter on the model of recipe (P particles)
particle_filter_parts <- function(recipe, w, particles, draws = random_draws(), steps_of = "\\hat{Z}")
{
  document = w$document
  filter_options_not_described(recipe, w, TRUE)
  sorted = draws$kind != "independent"
  sorting = if (draws$kind == "rqmc") "random_numbers = rqmc" else "correlated = crank_nicolson(...)"
  if (sorted && (!is.null(recipe$is_proposal) || !is.null(recipe$transition_proposal) || !is.null(recipe$lookahead)))
    stop("write_algorithm: ", sorting, " needs a filter whose particles move by the transition, with no proposal or look-ahead, so the run would stop.", call. = FALSE)
  if (sorted && any(vapply(recipe$method, function(x) !is.null(x$resampling_scheme), logical(1))))
    stop("write_algorithm: ", sorting, " resamples sorted particles at every step, so resampling_scheme cannot be chosen, and the run would stop.", call. = FALSE)
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  index = ssm_time_index(recipe, w$constants)
  transition = part(describe_transition(recipe, w))
  measurements = part(describe_measurements(w))
  if (!is.null(measurements) && any(vapply(measurements, function(m) m$kind == "simulator", logical(1))))
    w$whole = c(w$whole, "a measurement given by a simulator alone")
  resampling = if (sorted) NULL else part(describe_resampling(list(recipe = recipe), w))
  if (sorted && !is.null(transition) && ((length(transition$observed) > 0) || !is.null(recipe$twisting) || !is.null(recipe$bridges)))
    w$whole = c(w$whole, paste0(sorting, " with twisting, bridges or exact observations"))
  if (!is.null(transition) && ((length(transition$observed) > 0) || !is.null(recipe$twisting)))
  {
    steered = if (is.null(measurements)) NULL else part(twisted_filter_parts(recipe, w, particles, index, transition, measurements, resampling))
    return(c(list(index = index, transition = transition, measurements = measurements), steered))
  }
  clock = filter_clock(recipe, index)
  bridged = clock$bridges > 1
  s = clock$letter
  # the first particles, and the later ones, when they are not drawn from the model
  first = NULL
  if (!is.null(recipe$is_proposal))
  {
    first = proposal_text(list(recipe = recipe, constants = w$constants), w, density = TRUE)
    if (is.null(first))
      w$whole = c(w$whole, "a proposal for the first state that is not known to write_algorithm()")
  }
  move = NULL
  if (!is.null(recipe$transition_proposal))
    move = part({
      entry = recipe$transition_proposal[[1]]
      extra = setdiff(names(entry), c("transition_proposal", "simulate_transition_proposal", "evaluate_log_transition_proposal", "linear_gaussian_transition_matrix", "linear_gaussian_transition_covariance",
                                      "linear_gaussian_transition_variable", "nonlinear_gaussian_transition_function", "nonlinear_gaussian_transition_covariance", "nonlinear_gaussian_transition_variable",
                                      "transition_variable", "type"))
      if (length(extra) > 0)
        not_described(paste("the transition proposal has the setting", extra[1]))
      if (index$predictions != 1)
        stop("write_algorithm: a proposal for the state needs one transition between two observations, so the run would stop.", call. = FALSE)
      e = state_equation(entry, w)
      paste0(if (is.null(e$text)) "" else paste0("$", e$text, "$, with "), paste(e$where, collapse = "; "))
    })
  lookahead = NULL
  if (!is.null(recipe$lookahead))
    lookahead = part({
      node = recipe$lookahead
      if (identical(node$builtin$type, "predictive_mean") || identical(node$builtin$builtin, "predictive_mean"))
        "the measurements' density at step $t + 1$ with the mean of the transition from $x_{t}$ in place of $x_{t + 1}$"
      else if (!is.null(node$evaluate_log_lookahead))
        paste0("the exponential of the value of ", function_text(node$evaluate_log_lookahead, w), " at $x_{t}$ and the data of step $t + 1$")
      else
        not_described("its look-ahead is not known to write_algorithm()")
    })
  settings = c(paste0("Number of particles: $P = ", number_tex(particles), "$"), bridges_item(clock, index, w),
               paste0("First particles: ", if (is.null(first)) "drawn from $p$ (default)" else paste0("drawn from $q_{1}$: ", first)),
               paste0("Later particles: ", if (is.null(recipe$transition_proposal)) "drawn from the transition $f$ (default: the bootstrap filter)" else paste0("drawn from a proposal $q\\left(x_{t} \\mid x_{t - 1}\\right)$: ", move)),
               if (!is.null(lookahead)) paste0("Look-ahead (an auxiliary particle filter): $\\eta_{t}\\left(x_{t}\\right)$ is ", lookahead, "; $\\eta_{t} = 1$ at the last step"),
               if (!is.null(resampling)) paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme),
               if (sorted) paste0("Resampling: at every step, of the sorted particles. Random numbers: ", if (draws$kind == "rqmc") "quasi-random points" else "standard normal numbers that are kept from one estimate to the next"))
  g = if (bridged) "g_{s}\\left(X_{i}\\right)" else paste0("g", bracketed("y_{t} \\mid X_{i}"))
  weight_first = paste0("w_{i} &= ", g, if (is.null(first)) "" else " \\, \\frac{p\\left(X_{i}\\right)}{q_{1}\\left(X_{i}\\right)}", if (is.null(lookahead)) "" else " \\, \\eta_{1}\\left(X_{i}\\right)", ", && ", s, " = 1")
  weight_later = paste0("w_{i} &= ", g, if (is.null(move)) "" else " \\, \\frac{f\\left(X_{i} \\mid X_{i}^{-}\\right)}{q\\left(X_{i} \\mid X_{i}^{-}\\right)}",
                        if (is.null(lookahead)) "" else " \\, \\frac{\\eta_{t}\\left(X_{i}\\right)}{\\eta_{t - 1}\\left(X_{i}^{-}\\right)}", ", && ", s, " > 1")
  same = is.null(first) && is.null(move) && is.null(lookahead)
  steps = if (sorted) c(sorted_filter_steps(draws, w, particles, s, g, index), sorted_filter_text(draws, w, particles, s)) else c(
    document$steps(list(
      paste0("For $i = 1, \\ldots, P$, independently: draw $X_{i} \\sim ", if (is.null(first)) "p" else "q_{1}", "$ and set $W_{i} = 1 / P$. Set $\\hat{Z} = 1$."),
      list(paste0("For $", s, " = 1, 2, \\ldots$:"),
           if (same) paste0("Weight: $w_{i} = ", g, "$, then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$.")
           else "Weight, with $w_{i}$ below: $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$.",
           paste0("Stop if $", s, "$ is the last step."),
           if (is.null(resampling)) "" else paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$."),
           paste0("Move each particle, independently: ", if (same) "" else "keep $X_{i}^{-} = X_{i}$, then ", "draw $X_{i} \\sim ", if (is.null(recipe$transition_proposal)) "f" else "q", "\\left(\\cdot \\mid X_{i}\\right)$", several_times(index), ".")))),
    if (!same) c(document$paragraph("The weights are"), document$display(c(weight_first, weight_later))),
    if (!bridged) document$paragraph(paste0("Here $", g, "$ is the density of the data at step $t$", if (length(measurements) > 1) ", the product over the measurements" else "", ".")))
  if (sorted)
    steps = c(steps, document$paragraph(paste0("Here $", g, "$ is the density of the data at step $t$", if (length(measurements) > 1) ", the product over the measurements" else "", ".")))
  list(index = index, transition = transition, measurements = measurements, settings = settings, steps = steps,
       result = if (is.null(lookahead)) "$\\hat{Z}$ estimates the likelihood of the data, and the weighted particles $\\left(X_{i}, W_{i}\\right)$ after the last weighting approximate the distribution of the last state given all the data"
                else "$\\hat{Z}$ estimates the likelihood of the data, and the weighted particles $\\left(X_{i}, W_{i}\\right)$ at the last step approximate the distribution of the last state given all the data")
}

# --- the Kalman filter -------------------------------------------------------------------

kalman_filter_parts <- function(recipe, w, steady_state)
{
  document = w$document
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  index = ssm_time_index(recipe, w$constants)
  transition = part(describe_transition(recipe, w))
  measurements = part(describe_measurements(w))
  if (!is.null(transition) && !transition$linear)
    w$whole = c(w$whole, "a transition that is not linear and Gaussian")
  if (!is.null(measurements) && !all(vapply(measurements, function(m) m$kind == "linear", logical(1))))
    w$whole = c(w$whole, "a measurement that is not linear and Gaussian")
  several = length(measurements) > 1
  update = "$v = y_{t} - H m$, $S = H P H^{\\top} + R$ and $K = P H^{\\top} S^{-1}$; then $\\log L \\leftarrow \\log L + \\log \\mathcal{N}\\left(y_{t}; H m, S\\right)$, $m \\leftarrow m + K v$ and $P \\leftarrow P - K S K^{\\top}$"
  steps = c(
    stacked_matrices_text(recipe, w), measurement_columns_text(w),
    document$steps(list(
      "Set $m = m_{1}$ and $P = P_{1}$, the mean and covariance matrix of $x_{1}$, and $\\log L = 0$.",
      Filter(Negate(is.null), list("For $t = 1, 2, \\ldots$ to the last step:",
        paste0("Predict, if $t > 1$: $m \\leftarrow A m$ and $P \\leftarrow A P A^{\\top} + Q$", several_times(index), "."),
        paste0("Update", if (several) ", for each measurement in turn (with its own $y_{t}$, $H$ and $R$, from the $m$ and $P$ that the one before left)" else "", ": ", update, "."))))),
    document$paragraph("$\\mathcal{N}\\left(y; m, S\\right)$ is the density of the normal distribution at $y$."),
    if (steady_state > 0)
      document$paragraph(paste0("Steady state: when $A$, $Q$, $H$ and $R$ are the same as at the step before, and no element of the predicted $P$ has changed by more than $", number_tex(steady_state),
                                "$ times its largest element, the covariance matrices and the gains $K$ are kept as they are at that step, and only $m$ and $\\log L$ are updated, until one of the matrices changes.")))
  list(index = index, transition = transition, measurements = measurements, settings = NULL, steps = steps,
       result = "$\\log L$ is the log likelihood of the data, exactly, and $m$ and $P$ after the update at step $t$ are the mean and covariance matrix of $x_{t}$ given the data up to step $t$")
}

# --- the ensemble Kalman update -----------------------------------------------------------

# the update of an ensemble X_1, ..., X_N towards data y with noise r R (r = 1 in a
# filter, 1/Delta in an inversion); kind: "gaussian" or "simulator" (R estimated)
ensemble_update <- function(shifter, kind, r, y, w, linear, V = NULL)
{
  noise = function(text) if (r == "") text else paste0(r, " \\, ", text)
  simulator = kind == "simulator"
  # (a simulated measurement holds the noise once already)
  V = if (!is.null(V)) V else if (simulator) paste0("\\left(", r, " - 1\\right) \\hat{R}") else noise("R")
  if ((shifter == "sqrt") && !linear)
    not_described("the shifter sqrt with a measurement that is not linear (the engine refuses it)")
  lines = c("S &= C_{hh} + V",
            "K &= C_{xh} \\, S^{-1}",
            switch(shifter,
                   stochastic = paste0("X_{j} &\\leftarrow X_{j} + K \\left(", y, " - h_{j} - \\epsilon_{j}\\right), && \\epsilon_{j} \\sim \\mathcal{N}\\left(0, V\\right)"),
                   sqrt = c("\\tilde{K} &= C_{xh} \\, S^{-1/2} \\left(S^{1/2} + V^{1/2}\\right)^{-1}",
                            paste0("X_{j} &\\leftarrow \\bar{X} + K \\left(", y, " - \\bar{h}\\right) + \\left(\\mathbf{I} - \\tilde{K} H\\right) \\left(X_{j} - \\bar{X}\\right)")),
                   adjustment = c("M &= \\mathbf{I} - E^{\\top} Y \\left(V + Y^{\\top} Y\\right)^{-1} Y^{\\top} E",
                                  "G &= U D \\, M^{1/2} D^{-1} U^{\\top}",
                                  paste0("X_{j} &\\leftarrow \\bar{X} + K \\left(", y, " - \\bar{h}\\right) + G \\left(X_{j} - \\bar{X}\\right)"))))
  list(lines = lines,
       text = c(paste0("Here $V = ", V, "$; $\\bar{X}$ and $\\bar{h}$ are the means of the $X_{j}$ and $h_{j}$ over the ensemble, before the update; and $C_{xh}$ and $C_{hh}$ are their sample covariance matrices (divisor $N - 1$), of $X$ with $h$ and of $h$."),
                if (simulator) "$\\hat{R} = C_{hh} - C_{hx} C_{xx}^{-1} C_{xh}$ estimates the covariance of the simulated data given the state, from the ensemble.",
                if (shifter == "sqrt") "The square roots are the symmetric ones.",
                if (shifter == "adjustment") "$U D E^{\\top}$ is the singular value decomposition of the matrix with columns $\\left(X_{j} - \\bar{X}\\right) / \\sqrt{N - 1}$, with only its non-zero singular values; $Y$ has rows $\\left(h_{j} - \\bar{h}\\right)^{\\top} / \\sqrt{N - 1}$; and $M^{1/2}$ is the symmetric square root."))
}

shifter_of <- function(recipe, w)
{
  for (method in recipe$method)
    if (is.list(method$enk_shifter))
    {
      a = bound_arguments(method$enk_shifter, "enk_shifter", w$constants)
      unused_arguments(a)
      return(list(name = a$name, default = ""))
    }
  list(name = "stochastic", default = " (default)")
}

# Ghurye and Olkin's estimate of a normal density at y from the sample u_1, ..., u_N.
unbiased_density_text <- function(w, y)
  c(w$document$paragraph(paste0("$\\hat{\\mathcal{N}}\\left(", y, "\\right)$ is the unbiased estimate (Ghurye and Olkin, 1969), from the ensemble, of the density at $", y, "$ of the normal distribution that $u_{j} = h_{j} + \\epsilon_{j}$ is taken to have, with $\\epsilon_{j} \\sim \\mathcal{N}\\left(0, V\\right)$ (the draws of the update, if it makes them):")),
    w$document$display(c(paste0("\\hat{\\mathcal{N}}\\left(", y, "\\right) &= \\left(2 \\pi\\right)^{-d / 2} \\, \\frac{c\\left(d, N - 2\\right)}{c\\left(d, N - 1\\right) \\left(1 - 1 / N\\right)^{d / 2}} \\, \\left|B\\right|^{-\\left(N - d - 2\\right) / 2} \\, \\psi\\left(B - \\frac{\\left(", y, " - \\bar{u}\\right) \\left(", y, " - \\bar{u}\\right)^{\\top}}{1 - 1 / N}\\right)^{\\left(N - d - 3\\right) / 2}"),
                         "B &= \\sum_{j} \\left(u_{j} - \\bar{u}\\right) \\left(u_{j} - \\bar{u}\\right)^{\\top}",
                         "c\\left(d, \\nu\\right) &= \\frac{2^{-d \\nu / 2} \\, \\pi^{-d \\left(d - 1\\right) / 4}}{\\prod_{i = 1}^{d} \\Gamma\\left(\\left(\\nu - i + 1\\right) / 2\\right)}")),
    w$document$paragraph(paste0("with $d$ the size of $", y, "$, and $\\psi\\left(B\\right) = \\left|B\\right|$ if $B$ is positive definite and 0 if not.")))

# the factors that the ensemble Kalman update uses
enk_measurements <- function(recipe, w, inversion = FALSE)
{
  chosen = get_method(recipe, "enk_likelihood_index")
  describe_measurements(w, if (is.null(chosen)) NULL else as.integer(recipe_function_numbers(chosen$func)), inversion)
}

# --- the ensemble Kalman filter -----------------------------------------------------------

ensemble_filter_parts <- function(recipe, w, members, shifter, estimator, draws, smoother, lag)
{
  document = w$document
  if ((draws$kind == "rqmc") && identical(estimator, "unbiased_gaussian"))
    stop("write_algorithm: random_numbers = rqmc is not available with estimator = unbiased_gaussian, so the run would stop.", call. = FALSE)
  if (any(vapply(recipe$factor, function(f) !is.null(f$latent_measurement), logical(1))))
    w$whole = c(w$whole, "data that read a latent Gaussian observation")
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  index = ssm_time_index(recipe, w$constants)
  transition = part(describe_transition(recipe, w))
  if (length(transition$observed) > 0)
    w$whole = c(w$whole, "exact observations of a stochastic differential equation")
  measurements = part(enk_measurements(recipe, w))
  kinds = vapply(measurements, function(m) m$kind, character(1))
  if (!all(kinds %in% c("linear", "nonlinear")))
    w$whole = c(w$whole, "a measurement that is not Gaussian given the state")
  update = if (length(w$whole) == 0) part(ensemble_update(shifter$name, "gaussian", "", "y_{t}", w, all(kinds == "linear"))) else NULL
  several = length(measurements) > 1
  unbiased = identical(estimator, "unbiased_gaussian")
  if (!unbiased && !identical(estimator, "gaussian"))
    w$whole = c(w$whole, paste("estimator =", estimator))
  density = if (unbiased) "\\hat{\\mathcal{N}}\\left(y_{t}\\right)" else "\\mathcal{N}\\left(y_{t}; \\bar{h}, S\\right)"
  h = if (length(kinds) > 0 && all(kinds == "linear")) "H X_{j}" else if (all(kinds == "nonlinear")) "h\\left(X_{j}\\right)" else "\\text{the mean of } y_{t} \\text{ given } x_{t} = X_{j}"
  steps = if (length(w$whole) > 0) NULL else c(
    if (any(kinds == "linear")) measurement_columns_text(w),
    document$steps(list(
      paste0("For $j = 1, \\ldots, N$", if (draws$kind == "rqmc") "" else ", independently", ": draw $X_{j} \\sim p$. Set $\\log \\hat{L} = 0$."),
      Filter(Negate(is.null), list("For $t = 1, 2, \\ldots$ to the last step:",
        paste0("Predict, if $t > 1$: for each member", if (draws$kind == "rqmc") "" else ", independently", ", draw $X_{j} \\sim f\\left(\\cdot \\mid X_{j}\\right)$", several_times(index), "."),
        paste0(if (several) "For each measurement in turn (with its own $y_{t}$, $H$ and $R$, from the members that the one before left): f" else "F", "ind the predicted measurements $h_{j} = ", h, "$ and $S$, below, and add $\\log ", density, "$ to $\\log \\hat{L}$. Then update the members, as below."),
        if (smoother) "Update the smoothed past, below.")))),
    document$paragraph("The update is"), document$display(update$lines), unlist(lapply(update$text, document$paragraph)),
    if (unbiased) unbiased_density_text(w, "y_{t}"),
    ensemble_draws_text(draws, identical(shifter$name, "stochastic"), w),
    if (smoother) c(document$paragraph(paste0("The smoothed past: member $j$ also keeps a value $X_{j}^{(l)}$ of the state at every step $l$ up to $t$. With $F_{j}$ and $X_{j}$ the member before and after the update at step $t$, ",
                                              if (lag > 0) paste0("for the last $", number_tex(lag), "$ steps $l$ before $t$") else "for every step $l$ before $t$")),
                      document$display("X_{j}^{(l)} &\\leftarrow X_{j}^{(l)} + C_{l} \\, C_{F}^{+} \\left(X_{j} - F_{j}\\right)"),
                      document$paragraph("with $C_{l}$ the sample covariance matrix of the $X_{j}^{(l)}$ with the $F_{j}$, $C_{F}$ that of the $F_{j}$, and $C_{F}^{+}$ its pseudo-inverse. Then $X_{j}^{(t)} = X_{j}$.")))
  list(index = index, transition = transition, measurements = measurements,
       settings = c(paste0("Number of ensemble members: $N = ", number_tex(members), "$"), paste0("Update of the members (shifter): ", document$code(shifter$name), shifter$default),
                    paste0("Density of each step's data: ", if (unbiased) "an unbiased estimate of the normal density" else "the normal density with the ensemble's mean and covariance")),
       steps = steps,
       result = paste0("$\\log \\hat{L}$ estimates the log likelihood of the data, and the members after the update at step $t$ approximate the distribution of $x_{t}$ given the data up to step $t$ (both are approximations however many members there are, unless the model is linear and Gaussian)",
                       if (smoother) ". The $X_{j}^{(l)}$ approximate draws of the whole path given all the data" else ""))
}

# --- the texts of PF(), KF() and EnKF() -----------------------------------------------------

describe_filter <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  w$own_filter = TRUE
  parts = switch(run$name,
                 PF = particle_filter_parts(recipe, w, run$number_of_particles, random_draws(run$random_numbers, recipe$pf_scramble)),
                 KF = kalman_filter_parts(recipe, w, run$steady_state),
                 EnKF = ensemble_filter_parts(recipe, w, run$number_of_particles, shifter_of(recipe, w), as.character(run$estimator), random_draws(run$random_numbers, recipe$enk_scramble), isTRUE(run$smoother), run$lag))
  out = c(document$heading("Model"),
          document$paragraph(paste0(c(PF = "A particle filter", KF = "The Kalman filter", EnKF = "An ensemble Kalman filter")[[run$name]], " is run on the state-space model")))
  out = c(out, if (is.null(parts$transition) || is.null(parts$measurements)) factor_items(w) else tryCatch(model_items(recipe, w, parts$transition, parts$measurements, parts$index),
                 ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); factor_items(w) }),
          fixed_items(run, w))
  settings = c(parts$settings, if (run$name == "KF") NULL else seed_item(run))
  if (length(settings) > 0)
    out = c(out, document$heading("Settings"), document$items(settings))
  out = c(out, document$heading("Algorithm"),
          if (length(w$whole) > 0) whole_not_described(w) else c(parts$steps, document$paragraph(paste0("The function returns $", c(PF = "\\log \\hat{Z}", KF = "\\log L", EnKF = "\\log \\hat{L}")[[run$name]], "$. Here ", parts$result, "."))))
  if (length(recipe$order_of_mcmc) > 0)
    w$unused = c(w$unused, paste0("the moves of the section, which ", run$name, "() does not make."))
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "twisting", "bridges", "scheme", "lookahead", "whole_data", "data_transforms", "transition_proposal",
                              "pf_random_numbers", "pf_scramble", "enk_estimator", "enk_random_numbers", "enk_scramble", "enk_smoother", "enk_smoother_lag"),
                    c("ssm", "last_index_size", "mcmc_termination", "mcmc_weights", if (run$name == "PF") c("adaptive_resampling", "resampling_scheme", "smoothing", "smoothing_above"),
                      if (run$name == "EnKF") c("enk_shifter", "enk_likelihood_index")), run$name)
  out
}

# --- IENKI() --------------------------------------------------------------------------------

describe_ienki <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  out = character(0)
  add = function(x) out <<- c(out, x)
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  measurements = part(enk_measurements(recipe, w, inversion = TRUE))
  # (x_t and y_t are a filter's: here the data are y and the state is X)
  items = gsub("x_{t}", "X", gsub("y_{t}", "y", vapply(measurements, function(m) m$item, character(1)), fixed = TRUE), fixed = TRUE)
  kinds = unique(vapply(measurements, function(m) m$kind, character(1)))
  simulator = "simulator" %in% kinds
  if (!all(kinds %in% c("linear", "nonlinear", "simulator")))
    w$whole = c(w$whole, "a likelihood that is neither Gaussian nor a simulator")
  if (simulator && (length(kinds) > 1))
    w$whole = c(w$whole, "both Gaussian likelihoods and simulators")
  several = length(measurements) > 1
  shifter = part(shifter_of(recipe, w))

  sequence = run$sequence$sequences
  if (length(sequence) != 1)
    w$whole = c(w$whole, "several sequences of targets")
  a = bound_arguments(sequence[[length(sequence)]], "enk_sequence", w$constants)
  if (is_given(a, "factors"))
    w$whole = c(w$whole, "a sequence with factors chosen")
  schedule = suppressMessages(smc_schedule(list(sequences = sequence[length(sequence)]), w$constants))
  choice = part(ienki_target(run, schedule, simulator, several, w))
  if (length(run$enk_termination) > 0)
    w$whole = c(w$whole, "a rule for ending early")
  estimators = c(product = "product", gaussian = "gaussian", unbiased_gaussian = "unbiased_gaussian", path = "path", corrected_path = "corrected_path")
  estimator = as.character(run$estimator)
  if (!(length(estimator) == 1 && estimator %in% estimators))
    w$whole = c(w$whole, paste("estimator =", paste(estimator, collapse = ", ")))
  update = if (length(w$whole) == 0) part(ensemble_update(shifter$name, if (simulator) "simulator" else "gaussian", "\\Delta_{t}^{-1}", "y", w, identical(kinds, "linear"))) else NULL

  add(document$heading("Targets"))
  add(document$paragraph("Ensemble Kalman inversion moves an ensemble of $N$ equally weighted members $X_{j}$, values of all the parameters, from the prior towards the posterior, through the targets"))
  add(document$display("\\pi_{t}\\left(X\\right) &\\propto p\\left(X\\right) \\, L\\left(X\\right)^{\\lambda_{t}}"))
  add(document$paragraph("where $p$ is the prior and $L$ the likelihood. Each step would be exact if the ensemble and the predicted data were jointly normal; in general it is an approximation. The factors are"))
  others = setdiff(w$target_factors, vapply(measurements, function(m) m$number, integer(1)))
  priors = others[vapply(w$factors[others], is_prior_factor, logical(1))]
  unused = setdiff(others, priors)
  add(document$items(c(if (length(priors) > 0) paste0("Prior: ", vapply(priors, function(k) describe_factor(k, w), character(1))), if (length(items) > 0) paste0("Likelihood ", items))))
  if (length(unused) > 0)
    add(document$paragraph(paste0("The factor", if (length(unused) > 1) "s " else " ", factor_list(unused, w), if (length(unused) > 1) " are" else " is", " left out of the update, by the file's choice of likelihoods.")))
  if (length(recipe$algorithm_transform) > 0)
    add(part(ienki_transform(recipe$algorithm_transform, w)))

  add(document$heading("Settings"))
  add(document$items(c(paste0("Number of ensemble members: $N = ", number_tex(run$number_of_particles), "$"), choice$setting,
                       if (!is.null(shifter)) paste0("Update of the members (shifter): ", document$code(shifter$name), shifter$default),
                       paste0("Estimator of the evidence: ", document$code(paste(estimator, collapse = ", ")), default_mark("estimator", w)), seed_item(run))))
  add(document$heading("Algorithm"))
  if (length(w$whole) > 0)
    add(whole_not_described(w))
  else
    add(ienki_steps(run, w, choice, update, estimator, kinds, several, shifter$name))
  if (length(recipe$order_of_mcmc) > 0)
    w$unused = c(w$unused, "the moves of the section, which IENKI() does not make.")
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "algorithm_transform", "algorithm_transform_none", "enk_estimator"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "enk_shifter", "enk_likelihood_index", "enk_termination"), "IENKI")
  out
}

# the scale that the ensemble moves on
ienki_transform <- function(transforms, w)
{
  symbols = vapply(transforms, function(t) symbol_of(t$variable, w), character(1))
  z = if (length(transforms) == 1) "z" else paste0("z_{", seq_along(transforms), "}")
  lines = vapply(seq_along(transforms), function(k) transform_tex(transforms[[k]], symbols[k], z[k]), character(1))
  c(w$document$paragraph("The members are moved on a transformed scale (elements are transformed one by one), and the predicted data are found from them on their own scale:"), w$document$display(lines))
}

ienki_target <- function(run, schedule, simulator, several, w)
{
  a = bound_arguments(run$target, "adaptive_target", w$constants)
  start = paste0("from $\\lambda_{0} = ", number_tex(schedule[1]), "$")
  if (a$name == "positive")
    return(list(setting = paste0("Values of $\\lambda_{t}$, in order, ", start, ": ", number_list(schedule[-1], w)), step = "Take $\\lambda_{t}$, the next value of the schedule, and $\\Delta_{t} = \\lambda_{t} - \\lambda_{t - 1}$."))
  if (a$name != "cess")
    not_described(paste("the next target is chosen by", a$name))
  if (simulator)
    not_described("the next target is chosen by weights, with a simulator")
  bound = paste0(number_tex(argument(a, "proportion")), " \\, N")
  unused_arguments(a)
  list(setting = paste0("Values of $\\lambda_{t}$: chosen as the algorithm goes, ", start, " to $", number_tex(schedule[length(schedule)]), "$", if (length(schedule) > 2) paste0(", taking in every one of ", number_list(schedule[2:(length(schedule) - 1)], w)) else ""),
       step = paste0("Choose $\\lambda_{t}$ by the conditional effective sample size of the step, which is $\\left(\\sum_{j} w_{j}\\right)^{2} / \\sum_{j} w_{j}^{2}$ as the members have equal weights, with $w_{j} = L_{j}^{\\lambda_{t} - \\lambda_{t - 1}}$ and $L_{j}$ below. If it is at least $", bound,
                     "$ at the next value of the schedule, $\\lambda_{t}$ is that value. If not, it is the value between $\\lambda_{t - 1}$ and that one at which it is equal to $", bound, "$, found by 100 halvings of the interval. Set $\\Delta_{t} = \\lambda_{t} - \\lambda_{t - 1}$."))
}

ienki_steps <- function(run, w, choice, update, estimator, kinds, several, shifter)
{
  document = w$document
  simulator = "simulator" %in% kinds
  R = if (simulator) "\\hat{R}" else "R"
  predicted = if (simulator) "simulate data $h_{j}$ given $X_{j}$, independently for each member" else if (identical(kinds, "linear")) "find $h_{j} = H X_{j}$" else if (identical(kinds, "nonlinear")) "find $h_{j} = h\\left(X_{j}\\right)$" else "find $h_{j}$, the mean of $y$ given $X_{j}$"
  path = estimator %in% c("path", "corrected_path")
  scaling = "\\left(2 \\pi\\right)^{d \\left(1 - \\Delta_{t}\\right) / 2} \\left|" %+% R %+% "\\right|^{\\left(1 - \\Delta_{t}\\right) / 2} \\Delta_{t}^{-d / 2}"
  increment = switch(estimator,
                     product = "\\frac{1}{N} \\sum_{j} L_{j}^{\\Delta_{t}}",
                     gaussian = scaling %+% " \\, \\mathcal{N}\\left(y; \\bar{h}, S\\right)",
                     unbiased_gaussian = scaling %+% " \\, \\hat{\\mathcal{N}}\\left(y\\right)", NULL)
  steps = c(
    document$steps(list(
      "For $j = 1, \\ldots, N$, independently: draw $X_{j} \\sim p$, the prior. Set $\\hat{Z} = 1$ and $\\lambda_{0}$ as above.",
      Filter(Negate(is.null), list("For $t = 1, 2, \\ldots$:",
        paste0("For each member, ", predicted, ".", if (several) " ($y$ and $h_{j}$ hold the data of all the likelihoods, one after another.)" else ""),
        choice$step,
        if (path) NULL else paste0("Set $\\hat{Z} \\leftarrow \\hat{Z} \\, ", increment, "$."),
        "Update the members, as below.",
        if (path) paste0("Find $h_{j}$ again at the new members, and update $\\log \\hat{Z}$ as below."),
        "Stop if $\\lambda_{t}$ is the last value.")))),
    document$paragraph("The update is"), document$display(update$lines), unlist(lapply(update$text, document$paragraph)))
  if (several)
    steps = c(steps, document$paragraph(paste0("The likelihoods are used together, as one: $", R, "$ is block diagonal, with a block for each likelihood", if (simulator) " (found from its own simulated data)" else "", ", and $C_{xh}$ and $C_{hh}$ are those of all the predicted data together", if (identical(kinds, "linear")) "; $H$ has the rows of each likelihood's matrix" else "", ".")))
  needs_L = path || (estimator == "product") || grepl("L_{j}", choice$step, fixed = TRUE)
  if (needs_L)
    steps = c(steps, document$paragraph(paste0("$L_{j} = \\mathcal{N}\\left(y; ", if (simulator) "g_{j}" else "h_{j}", ", ", R, "\\right)$ is the likelihood", if (several) ", a product over the likelihoods" else "",
                                               if (simulator) ", with $g_{j} = \\bar{h} + C_{hx} C_{xx}^{-1} \\left(X_{j} - \\bar{X}\\right)$ the simulated data less their noise, by regression on the members." else ".")))
  if (estimator %in% c("gaussian", "unbiased_gaussian"))
    steps = c(steps, document$paragraph("$d$ is the size of $y$, and $\\mathcal{N}\\left(y; m, S\\right)$ is the density of the normal distribution at $y$."))
  if (estimator == "unbiased_gaussian")
    steps = c(steps, unbiased_density_text(w, "y"))
  if (path)
    steps = c(steps, document$paragraph("The evidence is estimated along the path of $\\lambda$. With $\\bar{\\ell}_{t}$ and $s_{t}^{2}$ the mean and variance over the ensemble of $\\log L_{j}$ after step $t$ ($\\bar{\\ell}_{0}$ and $s_{0}^{2}$ at the first ensemble),"),
              document$display(paste0("\\log \\hat{Z} &\\leftarrow \\log \\hat{Z} + \\frac{\\Delta_{t}}{2} \\left(\\bar{\\ell}_{t - 1} + \\bar{\\ell}_{t}\\right)", if (estimator == "corrected_path") " - \\frac{\\Delta_{t}^{2}}{12} \\left(s_{t}^{2} - s_{t - 1}^{2}\\right)" else "")))
  c(steps, document$paragraph("The result is $\\log \\hat{Z}$, an estimate of the log of the normalising constant of the last target, and the members $X_{j}$ after the last update."))
}

`%+%` <- function(a, b) paste0(a, b)

# --- likelihoods computed by a filter on another file's model ----------------------------------

# factor f = pf(inner), kf(inner) or enkf(inner): a section with that filter, given the
# outer model's parameters; NULL if it cannot be written (the factor is then listed)
inner_filter_section <- function(k, w)
{
  node = w$factors[[k]]$algorithmic_likelihood
  name = w$factor_names[k]
  if (!is.list(node) || !(node$type %in% c("pf", "kf", "enkf")) || !is.list(node$model))
    return(NULL)
  inner = new.env()
  for (key in ls(w))
    assign(key, get(key, envir = w), envir = inner)
  inner$whole = NULL
  inner$run_scheme = held_run_scheme(k, node$model, w)
  inner$own_filter = FALSE
  inner$missing = list()
  inner$constants = utils::modifyList(as.list(node$constants), as.list(w$constants))
  inner$given = character(0)
  document = w$document
  text = tryCatch({
    call = node
    call$model = NULL
    call$parameters = c(list(model = "inner"), as.list(node$parameters))
    call = call[c("type", "parameters")]
    a = bound_arguments(call, "algorithmic_likelihood", w$constants)
    # (what is stored, and how the work is shared, change no draw's distribution)
    for (option in c("model", "iterations_to_store", "parallel", "grain_size", "path"))
      argument(a, option)
    prepare_description(list(recipe = node$model), inner)
    draws = if (node$type == "kf") random_draws() else filter_draws(a, node$type)
    if ((draws$kind != "independent") && enters_with_data(k, w))
      stop("write_algorithm: ", if (draws$kind == "rqmc") "random_numbers = rqmc" else "correlated = ...", " is not available for a filter whose observations enter one at a time (sequence = data(...)), so the run would stop.", call. = FALSE)
    parts = switch(node$type,
      pf = particle_filter_parts(node$model, inner, argument(a, "particles"), draws),
      kf = kalman_filter_parts(node$model, inner, argument(a, "steady_state")),
      enkf = {
        argument(a, "lag")
        ensemble_filter_parts(node$model, inner, argument(a, "ensemble_members"), list(name = argument(a, "shifter"), default = ""), argument(a, "estimator"), draws, FALSE, 0)
      })
    exchange = NULL
    if (!is.null(node$parameters$exchange_below))
    {
      if (!enters_with_data(k, w))
        stop("write_algorithm: increase = exchange(...) is for a filter whose observations enter one at a time (sequence = data(...)), so the run would stop.", call. = FALSE)
      exchange = list(below = argument(a, "exchange_below"), multiply = argument(a, "exchange_multiply"), max = argument(a, "exchange_max"))
    }
    unused_arguments(a)
    if (length(inner$whole) > 0)
      not_described(paste(inner$whole, collapse = ", "))
    if (length(inner$missing) > 0)
      not_described(inner$missing[[1]]$reason)
    items = model_items(node$model, inner, parts$transition, parts$measurements, parts$index)
    if (length(inner$missing) > 0)
      not_described(inner$missing[[1]]$reason)
    c(document$heading(paste0("The filter that computes $", factor_symbol(name), "$")),
      document$paragraph(paste0("The value of $", factor_symbol(name), "\\left(X\\right)$ is $", if (node$type == "kf") "L" else if (node$type == "pf") "\\hat{Z}" else "\\hat{L}",
                                "$ below, from ", c(pf = "a particle filter", kf = "the Kalman filter", enkf = "an ensemble Kalman filter")[[node$type]], " on the model of ", if (is.character(node$import_path)) document$code(basename(node$import_path)) else "another file",
                                " with the parameters $X$ held at their values, which its functions may read. The letters in this section are its own.")),
      items, if (length(parts$settings) > 0) document$items(parts$settings), parts$steps, document$paragraph(paste0("Here ", parts$result, ".")), filter_correlated_text(draws, node$type, factor_symbol(name), w), if (enters_with_data(k, w)) following_text(k, node$type, w, exchange))
  }, ilike_not_described = function(e) e)
  if (inherits(text, "condition"))
    return(list(reason = conditionMessage(text)))
  w$functions_used = inner$functions_used
  list(lines = text)
}

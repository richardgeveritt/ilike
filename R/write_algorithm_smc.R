# write_algorithm() for IS() and SMC(): importance sampling, and SMC samplers with
# each weighting. The pieces shared with MCMC() are in write_algorithm.R.
#
# The two kinds of SMC sampler take their steps in different orders: with MCMC
# moves (weighting = invariant), reweight, resample, move; with a kernel
# (backward and marginal), the particles are moved first and then weighted for
# having been drawn from the kernel. So they have separate lists of steps.

# --- the moves' adaptation to the particles -------------------------------------------

particle_covariance <-
  paste0("$S$ is the weighted covariance matrix of all the parameters over the particles, $S = \\left(1 - \\sum_{i} W_{i}^{2}\\right)^{-1} \\sum_{i} W_{i} \\left(X_{i} - \\bar{X}\\right) \\left(X_{i} - \\bar{X}\\right)^{\\top}$ with $\\bar{X} = \\sum_{i} W_{i} X_{i}$, shrunk towards its diagonal if it is not positive definite")

# (one adaptation, or several of them: smc_adapt = [a, b])
smc_adaptation_nodes <- function(node)
  if (is.null(node)) list() else if (is.null(node$type) && is.null(node$builtin)) unname(as.list(node)) else list(node)
smc_adaptation_types <- function(node)
  vapply(smc_adaptation_nodes(node), function(n) if (is.null(n$type)) as.character(n$builtin) else as.character(n$type), character(1))

smc_adaptation <- function(node, m, w)
{
  nodes = smc_adaptation_nodes(node)
  if (length(nodes) > 1)
    return(c(w$document$paragraph(paste0("The move has ", length(nodes), " adaptations to the particles, which are made in this order.")), unlist(lapply(nodes, smc_adaptation, m = m, w = w))))
  node = nodes[[1]]
  a = bound_arguments(node, "smc_adaptor", w$constants)
  if (isTRUE(m$independent) && !((a$name == "gaussian") && (m$type %in% c("norm", "mvnorm"))))
    not_described("its distribution is set from the particles")
  if (a$name %in% names(smc_adaptor_templates))
  {
    text = smc_adaptor_templates[[a$name]](a, m, w)
    unused_arguments(a)
    return(text)
  }
  if (a$name != "gaussian")
    not_described(paste("it is adapted to the particles by", a$name))
  c_given = is_given(a, "c")
  if (isTRUE(m$no_matrix))
  {
    if (!c_given)
      stop("write_algorithm: the metric of this move depends on the position, so it has no covariance matrix to set, and the run would stop.", call. = FALSE)
    c_value = argument(a, "c")
    unused_arguments(a)
    return(w$document$paragraph(paste0("Adaptation to the particles, by ", w$document$code("gaussian"), ". At every target the scale is $s = ", number_tex(c_value), "^{2} / d$, with $d$ the number of elements of $", m$x, "$, in place of the one given. (It sets a covariance matrix too, which the proposal with this metric does not use.)")))
  }
  text = if (!is.null(m$subspace)) paste0("Before it is used at a target, but after the subspace is found, $C$ is set to $", subspace_covariance(m$x, if (m$subspace$active) m$subspace$s$k else paste0("\\left(d - ", m$subspace$s$k, "\\right)")), "$.") else
    paste0("Before it is used at a target, $C$ is set from the weighted particles: to the covariance of $", m$x, "$ given the parameters that are not in the move, $C = S_{xx} - S_{xr} S_{rr}^{-1} S_{rx}$, where $x$ marks $",
                m$x, "$ and $r$ the others ($C = S$ if there are none). Here ", particle_covariance, if (m$x == "z") ", with the move's variables on its scale" else "", ".",
                if (m$type == "mirror") " The centre $c$ is set to the weighted mean." else if (isTRUE(m$independent)) paste0(" $m$ is set to the weighted mean of $", m$x, "$.") else "")
  scale = if (c_given)
  {
    value = paste0("$", number_tex(argument(a, "c")), "$")
    square = paste0(number_tex(a$values$c), "^{2}")
    if (m$type == "componentwise_rw") paste0("Every $s_{k}$ is set to $", square, "$.")
    else if (m$type == "pc_rw") paste0("Every $s_{l}$ is set to $", square, "$, and the $w_{l}$ and $\\rho_{l}$ are those of the new $C$.")
    else if (m$type %in% c("hmc", "nuts")) paste0("The step size is set to $\\varepsilon = ", number_tex(a$values$c), " / \\sqrt{d}$, with $d$ the number of elements of $", m$x, "$.")
    else paste0("The scale is set to $s = ", square, " / d$, with $d$ the number of elements of $", m$x, "$.")
  }
  else if (is_given(a, "step_scale"))
    paste0("The step size is set to $\\varepsilon = ", number_tex(argument(a, "step_scale")), " \\, d^{-1/4}$, with $d$ the number of elements of $", m$x, "$.")
  else if (m$type == "pc_rw") "The $w_{l}$ and $\\rho_{l}$ are those of the new $C$."
  unused_arguments(a)
  c(w$document$paragraph(paste0("Adaptation to the particles, by ", w$document$code("gaussian"), ". ", text)), if (!is.null(scale)) w$document$paragraph(scale))
}

smc_element_adaptation <- function(node, h, x, w)
{
  a = bound_arguments(node, "smc_adaptor", w$constants)
  if (a$name == "esjd")
  {
    text = esjd_text(a, list(type = "elements", x = x, h = h), w)
    unused_arguments(a)
    return(text)
  }
  if (a$name != "gaussian")
    not_described(paste("its elements are adapted to the particles by", a$name))
  constant = if (is_given(a, "c")) argument(a, "c") else 2.38
  unused_arguments(a)
  w$document$paragraph(paste0("Adaptation to the particles, by ", w$document$code("gaussian"), ": before the moves at a target, $", h, "$ is set to $", number_tex(constant), "$", if (is_given(a, "c")) "" else " (default)",
                              " times the standard deviation of $", x, "$ given all the other parameters: one over the square root of its diagonal element of $S^{-1}$. Here ", particle_covariance, "."))
}

# --- the parts of a sampler -----------------------------------------------------------

is_prior_factor <- function(f) !is.null(f$evaluate_log_prior) || !is.null(f$prior)

# (a prior given by its log density alone is not drawn from when the prior is the
# proposal, so it stays in the weights)
is_drawn_prior <- function(f) is_prior_factor(f) && (!is.null(f$prior) || !is.null(f$simulate_prior) || !is.null(f$simulate_prior_given) || !is.null(f$drawn_by_model_prior))

# the prior that the first particles are drawn from, in words
drawn_prior_text <- function(w)
{
  kept = Filter(function(k) is_prior_factor(w$factors[[k]]) && !is_drawn_prior(w$factors[[k]]), w$target_factors)
  paste0("the product of the prior densities of the model", if (length(kept) == 0) "" else
         paste0(" that can be drawn from (not ", factor_list(kept, w), ", given by ", if (length(kept) == 1) "its log density" else "their log densities", " alone, which ", if (length(kept) == 1) "stays" else "stay", " in the weights)"))
}

number_list <- function(values, w)
{
  text = function(v) vapply(v, number_tex, character(1))
  if (length(values) <= w$max_values)
    return(paste0("$", paste(text(values), collapse = ", "), "$"))
  paste0("$", paste(text(values[1:2]), collapse = ", "), ", \\ldots, ", number_tex(values[length(values)]), "$ (", length(values), " values)")
}

# the sequence of targets: list(lines, letter, schedule, items, first) or NULL (and
# reasons, in w$whole, why the run is not written out)
describe_sequence <- function(run, w)
{
  sequences = run$sequence$sequences
  if (length(sequences) != 1)
  {
    w$whole = c(w$whole, "several sequences of targets")
    return(NULL)
  }
  a = bound_arguments(sequences[[1]], "smc_sequence", w$constants)
  if (!(a$name %in% c("annealing", "tempering", "parameter", "level_set", "nested_sampling", "data")))
  {
    w$whole = c(w$whole, paste("the sequence", a$name))
    return(NULL)
  }
  # (from = [...]: factors that leave as the listed ones enter)
  leaving = as.integer(run$recipe$annealing_from)
  objective = if (is.null(run$recipe$annealing_objective)) "likelihood" else run$recipe$annealing_objective
  schedule = suppressMessages(smc_schedule(run$sequence, w$constants))
  argument(a, "schedule")
  if (!is.null(run$recipe$tsmc))
  {
    unused_arguments(a)
    return(models_sequence(run, w, schedule))
  }
  if ("steps" %in% names(a$values))
    argument(a, "steps")
  levels = a$name %in% c("level_set", "nested_sampling")
  listed = if (levels) NULL else argument(a, "factors")
  if (a$name != "data")
    unused_arguments(a)
  from_prior = is.null(run$recipe$is_proposal)
  target = w$target_factors
  priors = target[vapply(w$factors[target], is_prior_factor, logical(1))]
  rest = target # (the factors in the first target: with annealing, those not raised)
  if (a$name == "data")
  {
    out = data_sequence(a, run, w, if (is.null(listed)) setdiff(target, priors) else as.integer(listed), target)
    unused_arguments(a)
    return(out)
  }
  if (levels)
  {
    if (length(run$smc_termination) == 0 && !identical(run$target$method, "positive") && (bound_arguments(run$target, "adaptive_target", w$constants)$name != "positive"))
      stop("write_algorithm: sequence = ", a$name, "(...) with target = ... needs a termination (", if (a$name == "level_set") "stable(...)" else "remaining(...)", "), so the run would stop.", call. = FALSE)
    if (!from_prior)
      w$whole = c(w$whole, "level sets with a proposal for the first particles")
    letter = "b"
    counted = if (identical(run$recipe$level_set_objective, "posterior")) target else setdiff(target, priors)
    lines = c(paste0("\\gamma_{t}\\left(X\\right) &= ", factor_product(priors, w), " \\, 1\\left\\{\\ell\\left(X\\right) \\ge b_{t}\\right\\}"), paste0("\\ell\\left(X\\right) &= ", log_sum(counted, w)))
    text = "Here $1\\left\\{\\cdot\\right\\}$ is 1 if the condition holds and 0 if not: each target is the prior restricted to a level set of $\\ell$, and the level $b_{t}$ rises."
  }
  else if (a$name == "parameter")
  {
    letter = "s"
    changed = if (is.null(listed)) setdiff(target, priors) else as.integer(listed)
    w$parameter_changed = changed
    lines = paste0("\\gamma_{t}\\left(X\\right) &= ", factor_product(target, w), " \\quad \\text{with } s = s_{t}")
    text = paste0("Here $s$ is ", w$document$code(a$values$variable), ", which the factor", if (length(changed) == 1) " " else "s ", factor_list(changed, w), if (is.null(listed)) " may read." else if (length(changed) == 1) " reads." else " read.")
  }
  else
  {
    letter = "\\lambda"
    # (objective = posterior: the prior too is raised, by the powers above 1 only
    # when it is what the particles start from; whole_posterior: by every power)
    raised = if (!is.null(listed)) as.integer(listed) else if (from_prior && (objective != "whole_posterior")) setdiff(target, priors) else target
    # (anneal = inside: the power is inside the average over the points, or in the inner sampler's targets)
    w$inside = Filter(function(k) { node = w$factors[[k]]$algorithmic_likelihood; is.list(node) && identical(node$parameters$anneal, "inside") }, raised)
    if (any(leaving %in% raised))
      stop("write_algorithm: annealing has a factor in both factors and from, so the run would stop.", call. = FALSE)
    if ((length(leaving) > 0) && is.null(listed))
      stop("write_algorithm: annealing(..., from = [...]) needs factors = [...] too, so the run would stop.", call. = FALSE)
    # (a mixture whose component is named: the path is of the point and its component)
    from_joint = !from_prior && isTRUE(run$recipe$is_proposal[[1]]$is_mixture$label_given)
    if (from_joint && (!is.null(listed) || (objective != "likelihood")))
      w$whole = c(w$whole, "a mixture proposal whose component is named, without an annealing from it to the target")
    rest = setdiff(target, c(raised, leaving))
    above = from_prior && (objective == "posterior")
    outer = setdiff(raised, w$inside)
    power = function(numbers, exponent) paste0(if (length(numbers) == 1) paste0(factor_symbol(w$factor_names[numbers]), "\\left(X\\right)") else paste0("\\left(", factor_product(numbers, w), "\\right)"), "^{", exponent, "}")
    parts = c(if (length(rest) > 0) { if (above) power(rest, "\\max\\left\\{1, \\lambda_{t}\\right\\}") else factor_product(rest, w) },
              if (!from_prior && is.null(listed)) (if (objective == "likelihood") paste0(if (from_joint) "q\\left(X, L\\right)" else "q\\left(X\\right)", "^{1 - \\lambda_{t}}") else "q\\left(X\\right)^{\\max\\left\\{0, 1 - \\lambda_{t}\\right\\}}"),
              if (length(leaving) > 0) power(leaving, "1 - \\lambda_{t}"),
              if (length(outer) > 0) power(outer, "\\lambda_{t}"), if (from_joint) "\\nu_{L}\\left(X\\right)^{\\lambda_{t}}", vapply(w$inside, function(k) paste0(factor_symbol(w$factor_names[k]), "\\left(X; \\lambda_{t}\\right)"), character(1)))
    lines = paste0(if (from_joint) "\\gamma_{t}\\left(X, L\\right) &= " else "\\gamma_{t}\\left(X\\right) &= ", paste(parts, collapse = " \\, "))
    text = if (from_joint) "$L$ is the component of the proposal that the particle was drawn from. $q$ and $\\nu_{L}$ are given below, and $\\gamma_{t}\\left(X\\right)$ stands for $\\gamma_{t}\\left(X, L\\right)$ with the particle's own $L$." else NULL
  }
  list(name = a$name, variable = a$values$variable, letter = letter, lines = lines, text = text, schedule = schedule, several_powers = (length(leaving) > 0) || (!from_prior && is.null(listed)),
       start_differs = (length(leaving) > 0) || (!from_prior && !is.null(listed)) || (schedule[1] != 0) || (from_prior && !all(vapply(w$factors[rest], is_drawn_prior, logical(1)))), objective = objective, from_proposal = !from_prior && is.null(listed) && (a$name %in% c("annealing", "tempering")), raised = if (a$name == "parameter") integer(0) else if (levels) counted else raised)
}

# how the next target is chosen
describe_next_target <- function(run, sequence, w)
{
  l = sequence$letter
  schedule = sequence$schedule
  values = number_list(schedule[-1], w)
  if (length(criteria_nodes(run$target)) > 1)
    return(criteria_target(criteria_nodes(run$target), l, schedule, sequence, w))
  a = bound_arguments(run$target, "adaptive_target", w$constants)
  start = if (is.infinite(schedule[1])) "" else paste0(" The first value of the schedule, $", number_tex(schedule[1]), "$, is where the first particles are taken to be, not a target.")
  if (a$name == "positive")
    return(list(setting = paste0("Values of $", l, "_{t}$, in order: ", values, ".", if (is.infinite(schedule[1])) "" else start, if (is.null(get_method(run$recipe, "adaptive_target"))) " None is added between them (default)." else ""),
                step = paste0("Take the next target $\\gamma_{t}$, with $", l, "_{t}$ the next value of the schedule."), adaptive = FALSE))
  proportion = if (a$name == "cess") argument(a, "proportion") else NULL
  if (a$name == "khat")
    return(criteria_target(list(run$target), l, schedule, sequence, w))
  criterion = switch(a$name,
    cess = list(tex = "\\frac{P \\left(\\sum_{i} W_{i} w_{i}\\right)^{2}}{\\sum_{i} W_{i} w_{i}^{2}}", name = "the conditional effective sample size", bound = paste0(number_tex(proportion), " \\, P")),
    unique = list(tex = NULL, name = "the number of distinct particles that resampling by the new weights would leave, with the uniforms that it will use", bound = number_tex(argument(a, "particles"))),
    not_described(paste("the next target is chosen by", a$name)))
  unused_arguments(a)
  measure = if (is.null(criterion$tex)) criterion$name else paste0(criterion$name, " $", criterion$tex, "$")
  list(setting = paste0("Values of $", l, "_{t}$: chosen as the sampler goes, from $", number_tex(schedule[1]), "$ to $", number_tex(schedule[length(schedule)]), "$",
                        if (length(schedule) > 2) paste0(", taking in every one of ", number_list(schedule[2:(length(schedule) - 1)], w)) else "", "."),
       step = if (isTRUE(sequence$name %in% c("level_set", "nested_sampling"))) paste0("Choose $b_{t}$, and so the target $\\gamma_{t}$, by ", measure, " of the step, with $w_{i}$ as in the next step ($1$ for a particle at or above the level, and $0$ below it). $b_{t}$ is the highest level, up to $",
                                                                  number_tex(schedule[length(schedule)]), "$, at which it is at least $", criterion$bound, "$, found by 100 halvings of the interval from $b_{t - 1}$ up. It changes only at the values $\\ell\\left(X_{i}\\right)$, so $b_{t}$ is one of these, up to rounding: the particles with exactly that value are kept or dropped together, as the last halving falls just below it or just above it. (If it is exactly equal to the bound at some halving, the search stops there. Then $b_{t}$ is between two of these values, and the same particles are kept as at the higher one.) If no higher level keeps any particle, the run stops at the current one.") else
              paste0("Choose $", l, "_{t}$, and so the target $\\gamma_{t}$, by ", measure, " of the step, with $w_{i}$ as in the next step. If it is at least $", criterion$bound,
                     "$ at the next value of the schedule, $", l, "_{t}$ is that value. If not, $", l, "_{t}$ is the value between $", l, "_{t - 1}$ and it at which it is equal to $", criterion$bound,
                     "$, found by 100 halvings of the interval.",
                     if (is.infinite(schedule[1])) paste0(" (At the first step $", l, "_{t - 1} = \\infty$: the next value of the schedule is doubled until the bound is met, and the search starts there.)") else ""),
       adaptive = TRUE)
}

# P draws A_1, ..., A_P from the probabilities W, by a resampling scheme
scheme_text <- function(scheme, A, W, P = "P")
{
  smallest = function(u) paste0("$", A, "_{i}$ is the smallest $k$ with $\\sum_{m \\le k} ", W, "_{m} \\ge \\left(i - 1 + ", u, "\\right) / ", P, "$")
  switch(scheme,
         multinomial = paste0("the $", A, "_{i}$ are independent draws, $\\Pr\\left(", A, "_{i} = k\\right) = ", W, "_{k}$"),
         stratified = paste0(smallest("U_{i}"), ", with $U_{i} \\sim \\mathcal{U}\\left(0, 1\\right)$ independent"),
         systematic = paste0(smallest("U"), ", with one $U \\sim \\mathcal{U}\\left(0, 1\\right)$"),
         residual = paste0("each $k$ is taken $\\lfloor ", P, " ", W, "_{k} \\rfloor$ times, and the rest are independent draws with probabilities proportional to $", P, " ", W, "_{k} - \\lfloor ", P, " ", W, "_{k} \\rfloor$"),
         not_described(paste("the scheme of its draws is", scheme)))
}

# when and how the particles are resampled
describe_resampling <- function(run, w)
{
  node = NULL
  scheme = NULL
  for (method in run$recipe$method)
  {
    if (!is.null(method$adaptive_resampling) && is.null(node))
      node = method$adaptive_resampling
    if (!is.null(method$resampling_scheme) && is.null(scheme))
      scheme = method$resampling_scheme
  }
  used = if (is.null(scheme)) "stratified" else scheme
  mark = if (is.null(scheme)) " (default)" else ""
  # (a run that a move runs again conditionally: held_run_scheme())
  if (!is.null(w$run_scheme))
  {
    used = w$run_scheme$name
    mark = w$run_scheme$mark
  }
  if (is.null(node))
    rule = "if $1 / \\sum_{i} W_{i}^{2} < P$ (default), that is, unless all the weights are equal"
  else
  {
    rule = paste0("if ", paste(vapply(criteria_nodes(node), function(one)
    {
    a = bound_arguments(one, "adaptive_resampling", w$constants)
    text = switch(a$name,
      ess = paste0("the effective sample size $1 / \\sum_{i} W_{i}^{2}$ is less than $", number_tex(argument(a, "proportion")), " \\, P$"),
      khat = paste0("the Pareto shape of the weights, $\\hat{k}\\left(W\\right)$, described below, is above $", number_tex(argument(a, "threshold")), "$", if (is_given(a, "threshold")) "" else " (default)", ", or does not exist"),
      not_described(paste("resampling is decided by", a$name)))
    unused_arguments(a)
    text
    }, character(1)), collapse = "; or if "))
  }
  list(rule = rule, scheme = paste0(used, mark, ": ", scheme_text(used, "A", "W"), if (!is.null(w$run_scheme) && (used == "stratified")) ", after the particles are put in a uniformly random order" else ""))
}

# an early end of the run
describe_smc_termination <- function(run, sequence, w)
{
  if (length(run$smc_termination) == 0)
    return("")
  a = bound_arguments(run$smc_termination, "smc_termination", w$constants)
  if (a$name == "always")
    return(" The run also stops at the first target (termination: always).")
  if (a$name == "remaining")
  {
    if (!identical(sequence$name, "nested_sampling"))
      stop("write_algorithm: termination = remaining(...) is the stopping rule of sequence = nested_sampling(...), so the run would stop.", call. = FALSE)
    return(paste0(" The run also ends when $R / \\left(R + \\hat{E}\\right) \\le ", number_tex(argument(a, "epsilon")), "$: this is the estimated share of the evidence that is still to come."))
  }
  if (a$name != "stable")
    not_described(paste("the run ends by the rule", a$name))
  k = argument(a, "consecutive")
  paste0(" The run also ends when $\\left|", sequence$letter, "_{t} - ", sequence$letter, "_{t - 1}\\right| \\le ", number_tex(argument(a, "threshold")), "$",
         if (k == 1) "" else paste0(" at ", k, " targets in a row"), ".")
}

# "Move each particle ..." and the number of iterations
describe_iterations <- function(run, w)
{
  a = bound_arguments(run$termination, "mcmc_termination", w$constants)
  default = if (is.null(get_method(run$recipe, "mcmc_termination"))) " (default)" else ""
  if (a$name == "iterations")
    return(list(setting = paste0("Iterations of the moves at each target: $N = ", number_tex(argument(a, "n")), "$", default), step = NULL))
  if (a$name != "adaptive_iterations")
    not_described(paste("the number of iterations of the moves is set by", a$name))
  list(setting = "Iterations of the moves at each target: $N$, chosen as the sampler goes",
       step = paste0("Here $N = \\min\\left\\{", number_tex(argument(a, "max")), ", \\left\\lceil \\log ", number_tex(argument(a, "c")), " / \\log\\left(1 - p\\right) \\right\\rceil\\right\\}$, with $p$ the proportion of the particles that the first iteration moves; the other $N - 1$ follow ($N = ",
                     number_tex(a$values$max), "$ if $p = 0$, and $1$ if $p = 1$)."))
}

# what changes a sampler's steps so much that they are not written out (options:
# whether those of write_algorithm_options.R are among them)
samplers_not_described <- function(run, w, options = TRUE, sequences = FALSE)
{
  recipe = run$recipe
  if (!is.null(recipe$twisting) && !identical(run$weighting, "backward"))
    stop("write_algorithm: twisting is for SMC samplers with weighting = backward, so the run would stop.", call. = FALSE)
  reasons = c(if (!sequences && !is.null(recipe$tsmc)) "jumps between models",
              if (!is.null(recipe$saem)) "maximisation by SAEM",
              if (!is.null(recipe$pgd)) "maximisation by particle gradient descent",
              if (!sequences && isTRUE(run$unbiased)) "an unbiased estimate by a second run",
              if (options && !is.null(run$rounds) && !identical(as.numeric(run$rounds), 1)) "rounds of runs",
              if (options && isTRUE(run$waste_free_chains > 0)) "waste-free chains",
              if (options && isTRUE(run$initial_points > 0)) "copies of fewer initial points",
              if (options && any(vapply(recipe$method, function(x) !is.null(x$smoothing), logical(1)))) "Pareto smoothing of the weights")
  w$whole = c(w$whole, reasons)
}

# proposal = mixture(...): the points' components are drawn together (allocation),
# and the weights use the mixture (balance) or each point's own component (none)
mixture_proposal <- function(node, run, w)
{
  extra = setdiff(names(node), c("variables", "components", "weights", "allocation", "heuristic", "power", "label", "label_given", "groups"))
  if (length(extra) > 0)
    not_described(paste("a mixture proposal with", extra[1]))
  if (!(node$heuristic %in% c("balance", "none", "power", "maximum")))
    not_described(paste("a mixture proposal with heuristic =", node$heuristic))
  # (naming the component makes it part of the target, on a path from the mixture)
  joint = isTRUE(node$label_given) && (run$name != "IS")
  sequences = Filter(Negate(is.null), lapply(run$recipe$method, function(m) m$smc_sequence))
  if (joint && ((length(sequences) == 0) || !(sequences[[1]]$type %in% c("annealing", "tempering"))))
    not_described("a mixture proposal whose component is named, without annealing")
  grouped = length(node$groups) > 0
  by_label = (node$heuristic != "balance") || grouped
  if (by_label && !joint && (run$name != "IS"))
    not_described(paste("a mixture proposal with", if (grouped) "groups" else paste("heuristic =", node$heuristic)))
  y = variables_tex(node$variables, w)
  components = vapply(seq_along(node$components), function(k)
  {
    a = bound_arguments(node$components[[k]], "is_proposal", w$constants)
    template = independent_templates[[a$name]]
    if (is.null(template))
      not_described(paste("a mixture proposal with a component", a$name))
    p = template(a, list(y = y), w)
    unused_arguments(a)
    paste0("$q_{", k, "}$: $", sub(" &\\sim ", " \\sim ", p$lines, fixed = TRUE), "$, with ", paste(p$where, collapse = "; "))
  }, character(1))
  J = length(components)
  iid = node$allocation == "multinomial"
  own = node$heuristic == "none"
  shares = if (iid) "$c_{k} = \\omega_{k}$" else "$c_{k}$ the proportion of the points that were drawn from component $k$"
  # (what divides the target at a point from component l: MixtureProposalKernel::heuristic_log_density)
  groups = if (grouped) vapply(sort(unique(node$groups)), function(g) paste0("$\\left\\{", paste(which(node$groups == g), collapse = ", "), "\\right\\}$"), character(1))
  divisor = if (!by_label && !joint) NULL
            else if (own) "e_{l}\\left(X\\right) = q_{l}\\left(X\\right)$"
            else if (grouped) paste0("e_{l}\\left(X\\right) = \\sum_{k \\in G} c_{k} \\, q_{k}\\left(X\\right) / \\sum_{k \\in G} c_{k}$, with $G$ the group of component $l$, one of ", paste(groups, collapse = ", "))
            else switch(node$heuristic,
                        balance = paste0("e_{l}\\left(X\\right) = \\sum_{k = 1}^{", J, "} c_{k} \\, q_{k}\\left(X\\right)$, the same for every $l$"),
                        power = { r = number_tex(node$power); paste0("e_{l}\\left(X\\right) = c_{l} \\, q_{l}\\left(X\\right) \\sum_{k = 1}^{", J, "} \\left(c_{k} \\, q_{k}\\left(X\\right)\\right)^{", r, "} / \\left(c_{l} \\, q_{l}\\left(X\\right)\\right)^{", r, "}$") },
                        maximum = paste0("e_{l}\\left(X\\right) = m \\, c_{l} \\, q_{l}\\left(X\\right)$ if $c_{l} \\, q_{l}\\left(X\\right)$ is the largest of the $c_{k} \\, q_{k}\\left(X\\right)$, $m$ of them being equal to it, and $\\infty$ if not"))
  density = if (joint) paste0(". Each particle keeps the component $L$ that it was drawn from, and the targets are of $X$ and $L$ together: $q\\left(X, L\\right) = c_{L} \\, q_{L}\\left(X\\right)$, and $\\nu_{L}\\left(X\\right) = c_{L} \\, q_{L}\\left(X\\right) / e_{L}\\left(X\\right)$, where $", divisor, ", with ", shares, ". The $\\nu_{l}\\left(X\\right)$ add up to 1 over $l$, so that $X$ has the same distribution, and the last target the same normalising constant, as without $L$. The moves do not change $L$")
            else if (by_label) paste0(". A point from component $l$ is weighted with $", divisor, if (own) "" else paste0(". Here ", shares))
            else paste0(", $q\\left(X\\right) = \\sum_{k = 1}^{", J, "} c_{k} \\, q_{k}\\left(X\\right)$, with ", shares)
  list(name = "the proposal of the file", tex = "q", own = by_label && !joint, joint = joint,
       step = "Draw $X_{i} \\sim q_{L_{i}}$, a component of the proposal",
       where = paste0("a mixture", density, ". Its component densities are ", paste(components, collapse = "; "), "; the component $L_{i}$ of each point is drawn first, from the probabilities $\\left(\\omega_{1}, \\ldots, \\omega_{", J, "}\\right)$: ",
                      value_or_size(node$weights / sum(node$weights), w$max_values), ", by the ", node$allocation, " scheme (", scheme_text(node$allocation, "L", "\\omega"), ")"))
}

# the part of the text for the starting particles
# A proposal made by fit_proposal(): the t (or normal) fitted to another run, mixed
# with the prior. node: its entry in the recipe; from: what it was fitted to, when
# that is not known in numbers (MFDS()'s own last ensemble).
fitted_proposal <- function(node, recipe, w, from = NULL)
{
  document = w$document
  rho = node$prior_weight
  normal = node$df == 0
  y = variables_tex(node$variables, w)
  transforms = if (node$scale == "auto") recipe$laplace$transform else NULL
  z = if (length(transforms) > 0) "z" else "X"
  # its mean and covariance, where they are known without the variables' sizes
  numbers = NULL
  if (is.null(from) && !is.null(node$mean))
    numbers = list(m = as.vector(node$mean), C = node$covariance)
  else if (is.null(from) && (length(transforms) == 0))
  {
    W = if (is.null(node$weights)) rep(1 / nrow(node$draws), nrow(node$draws)) else as.vector(node$weights)
    m = colSums(node$draws * W)
    centred = sweep(node$draws, 2, m)
    numbers = list(m = m, C = crossprod(centred * sqrt(W)) / (1 - sum(W^2)))
  }
  density = function(at) paste0(if (normal) normal_tex(paste0(at, "; m"), "C") else paste0("t_{\\nu}", bracketed(paste0(at, "; m, C"))), if (length(transforms) > 0) " \\left|\\frac{\\partial z}{\\partial X}\\right|" else "")
  known_kinds = all(vapply(transforms, function(t) t$kind %in% c("log", "lower", "upper", "logit"), logical(1)))
  lines = c(if (length(transforms) > 0 && known_kinds) vapply(transforms, function(t) transform_tex(t, symbol_of(t$variable, w), paste0("z_{", symbol_of(t$variable, w), "}")), character(1)),
            if (rho > 0) paste0("q\\left(X\\right) &= c_{1} \\, ", density(z), " + c_{2} \\, p\\left(X\\right)") else paste0("q\\left(X\\right) &= ", density(z)))
  signed = function(x) signif(x, 6)
  items = c(if (is.null(from)) (if (is.null(numbers)) paste0("$m$ and $C$: the mean and covariance matrix of $", z, "$ over the ", nrow(node$draws), " points that the proposal was fitted to", if (is.null(node$weights)) "" else ", with their weights")
                                else c(where_item("m", signed(numbers$m), w, "from the run it was fitted to"), where_item("C", signed(numbers$C), w)))
            else paste0("$m$ and $C$: ", from),
            if (!normal) paste0("$\\nu = ", number_tex(node$df), "$ degrees of freedom; $t_{\\nu}\\left(\\cdot; m, C\\right)$ is the density of the multivariate $t$ distribution with centre $m$ and scale matrix $C$"),
            if (rho > 0) paste0("$p$ is the prior, with weight $\\rho = ", number_tex(rho), "$; $c_{1}$ and $c_{2}$ are the proportions of the points that were drawn from the first and the second part"))
  text = c(paste0("Here $X = ", y, "$."),
           if (length(transforms) > 0) paste0("$z$ is $X$ on scales without bounds", if (known_kinds) " (elements are transformed one by one, and those not listed are unchanged)." else ", those of transform = auto."),
           if (rho > 0) paste0("The part $L_{i}$ of each point is drawn first, from the probabilities $\\left(\\omega_{1}, \\omega_{2}\\right) = \\left(1 - \\rho, \\rho\\right)$, by the stratified scheme (", scheme_text("stratified", "L", "\\omega"), ")."))
  list(name = "a proposal fitted to another run", tex = "q", own = FALSE,
       step = if (rho > 0) "Draw $X_{i}$ from part $L_{i}$ of the proposal" else "Draw $X_{i} \\sim q$, the proposal", where = "fitted to another run, as below",
       details = c(document$display(lines), document$items(items), unlist(lapply(text, document$paragraph))))
}

first_particles <- function(run, w)
{
  if (is.null(run$recipe$is_proposal))
    return(list(name = "the prior", tex = "p", step = "Draw $X_{i} \\sim p$, the prior", where = drawn_prior_text(w)))
  # (how a proposal's density enters the weights can depend on its kind, so a
  # proposal that is not known gives up the list of steps)
  if (!is.null(run$recipe$is_proposal[[1]]$is_fitted) && (length(run$recipe$is_proposal) == 1))
    return(fitted_proposal(run$recipe$is_proposal[[1]]$is_fitted, run$recipe, w))
  mixture = run$recipe$is_proposal[[1]]$is_mixture
  if (!is.null(mixture) && (length(run$recipe$is_proposal) == 1))
  {
    out = tryCatch(mixture_proposal(mixture, run, w), ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
    if (!is.null(out))
      return(out)
  }
  text = proposal_text(run, w, density = TRUE)
  if (is.null(text))
  {
    if (is.null(mixture))
      w$whole = c(w$whole, "a proposal that is not known to write_algorithm()")
    text = "the distribution given in the file (see \"Not described\")"
  }
  list(name = "the proposal of the file", tex = "q", step = "Draw $X_{i} \\sim q$, the proposal", where = paste0("the density of the proposal: ", text))
}

# --- IS() -------------------------------------------------------------------------------

describe_is <- function(run, w)
{
  document = w$document
  out = character(0)
  add = function(x) out <<- c(out, x)
  first = first_particles(run, w)
  from_prior = first$tex == "p"
  weighted = if (from_prior) w$target_factors[!vapply(w$factors[w$target_factors], is_drawn_prior, logical(1))] else w$target_factors
  smoothing = smoothing_plan(run$recipe)
  if (!is.null(smoothing) && !(smoothing$kind %in% c("pareto", "pareto_for_adaptation")))
    stop("write_algorithm: importance sampling never resamples, so the run would stop for smoothing = pareto(when = ...).", call. = FALSE)

  add(document$heading("Target"))
  add(document$paragraph("Importance sampling is used for the distribution of the parameters $X$ whose density is proportional to"))
  add(document$display(paste0("\\gamma\\left(X\\right) &= ", factor_product(w$target_factors, w))))
  add(factor_items(w))
  add(fixed_items(run, w))
  add(document$heading("Settings"))
  add(document$items(c(paste0("Number of points: $P = ", number_tex(run$number_of_particles), "$"),
                       paste0("Proposal, $", first$tex, "\\left(X\\right)$: ", first$where, if (from_prior) " (default)" else ""), seed_item(run))))
  if (!is.null(first$details))
    add(c(document$paragraph("The proposal is"), first$details))
  add(document$heading("Algorithm"))
  drawn = drawn_paths(run, w)
  adaptive = run$iterations > 1
  if (adaptive && !is.null(drawn))
    w$whole = c(w$whole, "a path that is drawn, with a proposal that adapts")
  if (length(w$whole) > 0)
    add(whole_not_described(w))
  else if (adaptive)
    add(adaptive_importance_steps(run, first, weighted, w, smoothing))
  else
  {
    first$step = paste0(first$step, drawn$step)
    add(c(importance_steps(first, weighted, from_prior, w, drawn$weighted, !is.null(smoothing) && !smoothing$adaptation), if (!is.null(drawn$note)) document$paragraph(drawn$note)))
  }
  # (with no adaptation a copy is not used)
  if ((length(w$whole) == 0) && !is.null(smoothing) && (adaptive || !smoothing$adaptation))
    add(smoothing_section(w, smoothing$above))
  # (IS() makes no moves and has no sequence, whatever the section has)
  if (length(run$recipe$order_of_mcmc) > 0)
    w$unused = c(w$unused, "the moves of the section, which IS() does not make.")
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "is_iterations", "is_adapt", "kernel_only_moves"), c("mcmc_termination", "mcmc_weights", "smoothing", "smoothing_above"), "IS")
  out
}

# drawing the points and weighting them
importance_steps <- function(first, weighted, from_prior, w, drawn = integer(0), smoothed = FALSE)
{
  document = w$document
  # (a factor whose path the run draws: the estimate of the run that drew it is in its place)
  product = function()
  {
    text = gsub("\\left(X\\right)", "\\left(X_{i}\\right)", factor_product(weighted, w), fixed = TRUE)
    for (k in drawn)
      text = sub(paste0(factor_symbol(w$factor_names[k]), "\\left(X_{i}\\right)"), path_estimate(k, w), text, fixed = TRUE)
    text
  }
  c(document$steps(Filter(Negate(is.null), list(
      paste0("For $i = 1, \\ldots, P$, independently: ", sub("^Draw", "draw", first$step), ", and compute its weight $w_{i}$."),
      if (smoothed) "Smooth $w_{1}, \\ldots, w_{P}$ by the Pareto smoothing below." else NULL,
      "Normalise the weights: $W_{i} = w_{i} / \\sum_{k} w_{k}$.",
      "Estimate the normalising constant of $\\gamma$: $\\hat{Z} = \\frac{1}{P} \\sum_{i} w_{i}$."))),
    document$paragraph(if (smoothed) "The weights, before smoothing, are" else "The weights are"),
    document$display(if (from_prior) c(paste0("w_{i} &= ", if (length(drawn) > 0) "" else "\\frac{\\gamma\\left(X_{i}\\right)}{p\\left(X_{i}\\right)} = ", if (length(weighted) == 0) "1" else product()))
                         else if (isTRUE(first$own)) "w_{i} &= \\frac{\\gamma\\left(X_{i}\\right)}{e_{L_{i}}\\left(X_{i}\\right)}"
                         else "w_{i} &= \\frac{\\gamma\\left(X_{i}\\right)}{q\\left(X_{i}\\right)}"),
    document$paragraph("The result is $\\log \\hat{Z}$, and the points $X_{i}$ with their weights $W_{i}$."))
}

whole_not_described <- function(w)
{
  reasons = paste(w$whole, collapse = ", ")
  w$add_missing("the steps of the algorithm", paste("they are not written out with", reasons))
  w$document$paragraph(paste0("The steps are not written out here, because the run has ", if (w$latex) escape_latex(reasons) else reasons, "."))
}

# --- SMC() ------------------------------------------------------------------------------

describe_smc <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  if (!is.null(recipe$dc_tree))
    return(describe_dc(run, w))
  out = character(0)
  add = function(x) out <<- c(out, x)
  kernel_sampler = run$weighting != "invariant"
  first = first_particles(run, w)
  samplers_not_described(run, w, options = FALSE, sequences = TRUE)
  # (what cannot be written exactly gives up the list of steps, not the rest)
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  sequence = part(describe_sequence(run, w))
  resampling = part(describe_resampling(run, w))
  iterations = part(describe_iterations(run, w))
  choice = if (is.null(sequence)) NULL else part(describe_next_target(run, sequence, w))
  ending = if (is.null(sequence)) NULL else part(describe_smc_termination(run, sequence, w))
  w$recipe_sequence = if (is.null(sequence)) "none" else sequence$name
  if (isTRUE(run$unbiased) && !is.null(sequence) && ((sequence$name != "nested_sampling") || !identical(as.numeric(run$rounds), 1)))
    stop("write_algorithm: unbiased = TRUE needs sequence = nested_sampling(...), and no rounds, so the run would stop.", call. = FALSE)
  nested = if (is.null(sequence)) NULL else part(nested_sampling_plan(run, sequence, choice, w))
  subspaces = if (is.null(sequence)) NULL else part(subspace_plan(run, w, sequence, kernel_sampler))
  drawn = part(drawn_paths(run, w, sequence$raised))
  first$step = paste0(first$step, drawn$step)
  w$sequence = sequence
  jumps = sequence$jumps
  if (!is.null(jumps))
    first[c("step", "tex", "where")] = jumps$first
  first = copied_start(first, run)
  smoothing = smoothing_plan(recipe)
  chains = part(waste_free_plan(run, iterations, w))

  order = recipe$order_of_mcmc
  if (kernel_sampler && ((length(order) == 0) || !isTRUE(recipe$smc_kernel)))
    stop("write_algorithm: weighting = ", run$weighting, " needs a kernel (kernel = ...) in the algorithm section.", call. = FALSE)
  if (!kernel_sampler && isTRUE(recipe$smc_kernel))
    stop("write_algorithm: the section has a kernel (kernel = ...), which is for weighting = marginal or backward.", call. = FALSE)
  if ((length(order) == 0) && (length(w$whole) == 0))
    stop("write_algorithm: the algorithm has no moves, so SMC() cannot run it.", call. = FALSE)

  add(document$heading("Targets"))
  add(document$paragraph(paste0("A sequential Monte Carlo sampler moves $P$ weighted particles, values $X_{i}$ of all the parameters with weights $W_{i}$, from ", first$name, " through a sequence of targets whose densities are proportional to")))
  if (is.null(sequence))
    add(document$paragraph("$\\gamma_{1}, \\gamma_{2}, \\ldots$ (see \"Not described\"). The last is the product of"))
  else
  {
    add(document$display(sequence$lines))
    add(unlist(lapply(sequence$text, document$paragraph)))
    add(document$paragraph("The factors are"))
  }
  add(factor_items(w))
  if (kernel_sampler && (length(w$following) > 0))
    w$whole = c(w$whole, "an inner sampler that follows its targets, with a kernel")
  add(fixed_items(run, w))
  add(constant_of_particles_note(w))
  add(document$paragraph(paste0("The first particles are drawn from $\\gamma_{0} = ", first$tex, "$, ", first$where, ".")))
  add(first$details)
  add(notation_sentence(w))

  plan = NULL
  if (!is.null(recipe$twisting) && identical(run$weighting, "backward"))
  {
    if (!identical(choice$adaptive, FALSE) && !is.null(choice))
      stop("write_algorithm: twisting needs a fixed schedule (no target = ...), so the run would stop.", call. = FALSE)
    if (length(order) > 1)
      stop("write_algorithm: twisting does not go with moves beside the kernel, so the run would stop.", call. = FALSE)
    plan = part(twisting_plan(recipe$twisting, w, "smc"))
    if (!is.null(smoothing))
      w$whole = c(w$whole, "Pareto smoothing of the weights, with twisting")
  }
  path = if (is.null(sequence)) NULL else part(path_estimate_section(run, sequence, w))
  rounds = if (is.null(sequence)) NULL else part(rounds_section(run, sequence, choice, w))
  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Number of particles: $P = ", number_tex(run$number_of_particles), "$"), first$setting, plan$settings,
    paste0("Weighting: ", switch(run$weighting, invariant = "SMC with MCMC moves (invariant)", backward = "a kernel, with its reverse as the backward kernel (backward)",
                                 marginal = "a kernel, with the mixture over the previous particles (marginal)")),
    choice$setting,
    if (!is.null(chains)) chains$settings else if (!is.null(resampling)) paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme),
    if (is.null(chains) && (!kernel_sampler || (length(order) > 1))) iterations$setting,
    smoothing_setting(smoothing),
    if (!is.null(rounds)) paste0("Rounds (described below): ", number_tex(run$rounds), ", each with $", number_tex(run$round_growth), "$ times as many targets as the one before, rounded up"),
    if (!is.null(path)) paste0("Estimate of the evidence: by path sampling", if (identical(as.character(run$estimator), "corrected_path")) ", corrected" else "", ", described below"),
    nested$setting,
    seed_item(run))))

  # the moves, and the kernel (which is the last mh_proposal)
  kernel = NULL
  if (kernel_sampler)
  {
    entries = recipe$mh_proposal
    kernel = try_move(entries[[length(entries)]], "mh_proposal", "kernel", w, kernel = TRUE)
    order = order[-length(order)]
  }
  moves = describe_moves(recipe, order, w)
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  sweep = if (length(moves) == 0) NULL else sweep_steps(length(moves), setdiff(seq_along(moves), skipped), run$weights)

  add(document$heading("Algorithm"))
  if (length(w$whole) > 0)
    add(whole_not_described(w))
  else
    add(if (kernel_sampler) kernel_sampler_steps(run, w, first, sequence, choice, resampling, iterations, ending, sweep, kernel, plan, smoothing)
        else moves_sampler_steps(run, w, first, choice, resampling, iterations, ending, sweep, recipe, subspaces, smoothing, chains, nested, jumps))
  if (length(w$whole) == 0)
    add(c(jumps$section, nested$section, path, rounds, if (!is.null(smoothing)) smoothing_section(w, smoothing$above)))
  if ((length(w$whole) == 0) && !is.null(drawn$note))
    add(document$paragraph(drawn$note))
  unmoved = setdiff(recipe$unmoved_variables, names(run$fixed))
  if (length(unmoved) > 0)
    add(document$paragraph(paste0("No move changes $", paste(vapply(unmoved, symbol_of, character(1), w = w), collapse = "$, $"), "$.")))

  if (!is.null(kernel))
  {
    add(document$heading(paste0("The kernel $K$: ", kernel$title, move_name(kernel, w))))
    add(document$paragraph(paste0("$K\\left(\\cdot \\mid X\\right)$ changes the parameters below and keeps the others.")))
    add(kernel$body)
  }
  add(subspaces$sections)
  if (!is.null(recipe$adaptation_source))
  {
    map = as.integer(recipe$adaptation_map)
    add(document$paragraph(paste0("The moves are adapted to the particles of an earlier run, not to those of this one. Where the description of a move below adapts it at target $t$ to the weighted particles, these are the ones that the earlier run adapted its moves to on the $a_{t}$th time, with $a_{1}, a_{2}, \\ldots$ equal to $", paste(map, collapse = ", "), "$. If this run has more targets than that to adapt at, it stops.")))
  }
  add(move_sections(moves, w, skipped))

  if (!identical(as.character(run$estimator), "product") && (length(w$whole) > 0))
    w$add_missing(paste("estimator", paste(unlist(run$estimator), collapse = ", ")), "the estimate of the evidence returned is not the product written above")
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "smc_kernel", "dc_tree", "tsmc", "subspaces", "subspace_points", "transformations", "saem", "pgd", "twisting", "annealing_objective", "annealing_from", "level_set_objective",
                              "waste_free_chains", "waste_free_chunk_size", "initial_points", "move_only_after_resampling", "smc_estimator", "record_schedule", "ilike_pass_allowed", "adaptation_source", "adaptation_map",
                              "marginal_parallel", "marginal_grain_size"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "adaptive_resampling", "resampling_scheme", "smc_termination", "smoothing", "smoothing_above", "dc_tree"), "SMC")
  out
}

start_step <- function(first)
  if (!is.null(first$start)) first$start else paste0("For $i = 1, \\ldots, P$, independently: ", sub("^Draw", "draw", first$step), ", and set $W_{i} = 1 / P$. Set $\\hat{Z} = 1$ and $\\gamma_{0} = ", first$tex, "$.")
reweight_lines <- "w_{i} = \\frac{\\gamma_{t}\\left(X_{i}\\right)}{\\gamma_{t - 1}\\left(X_{i}\\right)}"

moves_sampler_steps <- function(run, w, first, choice, resampling, iterations, ending, sweep, recipe, subspaces = NULL, smoothing = NULL, chains = NULL, nested = NULL, jumps = NULL)
{
  document = w$document
  moving = if (is.null(sweep)) NULL else c(list(paste0("Move each particle, independently, by $N$ iterations of the following MCMC, which has target $\\gamma_{t}$.", if (is.null(iterations$step)) "" else paste0(" ", iterations$step))), sweep)
  filters = data_steps(w)
  steps = c(list(jumps$start, choice$step), as.list(subspaces$before), list(
             nested$keep,
             reweight_step(smoothing),
             jumps$end,
             paste0("Stop if $\\gamma_{t}$ is the last target.", ending)), as.list(subspaces$after), if (!is.null(chains)) c(list(
             if (uses_particles(recipe)) "Adapt the moves to the weighted particles, as described with each move." else NULL),
             waste_free_steps(sweep, c(filters$before, following_step(w)), filters$after, screen_step(recipe, "fit"))) else list(
             if (uses_particles(recipe)) "Adapt the moves to the weighted particles, as described with each move." else NULL,
             filters$before, following_step(w), if (is.null(moving)) NULL else screen_step(recipe, "fit"),
             paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$.", if (isTRUE(recipe$move_only_after_resampling)) " If not, go to the next target without moving." else ""),
             if (is.null(moving)) NULL else screen_step(recipe, "pass"),
             moving, if (!is.null(moving)) filters$after))
  c(document$steps(c(list(start_step(first)), as.list(subspaces$start), as.list(nested$start), list(c(list("For $t = 1, 2, \\ldots$:"), Filter(Negate(is.null), steps))), as.list(nested$end))),
    document$paragraph(if (!is.null(w$result)) w$result else "The result is $\\log \\hat{Z}$, where $\\hat{Z}$ estimates the normalising constant of the last target, and the weighted particles $\\left(X_{i}, W_{i}\\right)$ at the last target (they are not moved after their last weighting)."))
}

# whether a move of the recipe is adapted to the particles
uses_particles <- function(recipe)
  any(vapply(move_kinds, function(kind) any(vapply(recipe[[kind]], function(e) !is.null(e$smc_adaptor) || !is.null(e$m_elements$smc_adapt), logical(1))), logical(1)))

kernel_sampler_steps <- function(run, w, first, sequence, choice, resampling, iterations, ending, sweep, kernel, plan = NULL, smoothing = NULL)
{
  document = w$document
  if (!is.null(plan))
    return(twisted_sampler_steps(w, first, sequence, choice, resampling, ending, kernel, plan, uses_particles(run$recipe)))
  marginal = run$weighting == "marginal"
  constant = (length(unique(sequence$schedule)) == 1) && (length(sequence$schedule) >= 2) && !choice$adaptive
  parents = if (is.null(sweep)) "X_{A_{i}}" else "Y_{i}"
  correction = if (marginal) "c_{i} &= V_{i} \\, \\frac{\\gamma_{t}\\left(X'_{i}\\right)}{\\sum_{k} W_{k} \\, K\\left(X'_{i} \\mid X_{k}\\right)}"
               else if (isTRUE(kernel$symmetric)) paste0("c_{i} &= V_{i} \\, \\frac{\\gamma_{t}\\left(X'_{i}\\right)}{\\gamma_{t}\\left(", parents, "\\right)}")
               else paste0("c_{i} &= V_{i} \\, \\frac{\\gamma_{t}\\left(X'_{i}\\right) \\, K\\left(", parents, " \\mid X'_{i}\\right)}{\\gamma_{t}\\left(", parents, "\\right) \\, K\\left(X'_{i} \\mid ", parents, "\\right)}")
  rejuvenation = if (is.null(sweep)) NULL else
    c(list(paste0("Set $Y_{i} = X_{A_{i}}$, and move each $Y_{i}$, independently, by $N$ iterations of the following MCMC, which has target $\\gamma_{t}$.", if (is.null(iterations$step)) "" else paste0(" ", iterations$step))), sweep)
  steps = list(
    choice$step,
    reweight_step(smoothing, "\\tilde{Z}_{t - 1}", "\\hat{Z}_{t}"),
    paste0("Stop if $\\gamma_{t}$ is the last target.", ending),
    if (uses_particles(run$recipe)) "Adapt the kernel (and any moves) to the weighted particles, as described below." else NULL,
    paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$ and set $V_{i} = 1 / P$. If not, $A_{i} = i$ and $V_{i} = W_{i}$."),
    rejuvenation,
    paste0("Draw new particles, $X'_{i} \\sim K\\left(\\cdot \\mid ", parents, "\\right)$."),
    paste0("Weight them for $\\gamma_{t}$ by $c_{i}$, below: $\\tilde{Z}_{t} = ", if (marginal) "" else "\\hat{Z}_{t} ", "\\sum_{i} c_{i}$. Then set $X_{i} = X'_{i}$ and $W_{i} = c_{i} / \\sum_{k} c_{k}$."))
  steps = Filter(Negate(is.null), steps)
  c(document$steps(list(sub("$\\hat{Z} = 1$", "$\\tilde{Z}_{0} = 1$", start_step(first), fixed = TRUE), c(list("For $t = 1, 2, \\ldots$:"), steps))),
    document$paragraph("The weights of the new particles are"),
    document$display(correction),
    if (marginal) document$paragraph("The $W_{k}$ and $X_{k}$ in the sum are the weighted particles before resampling.")
    else if (isTRUE(kernel$symmetric)) document$paragraph("The kernel is symmetric, so its densities cancel.")
    else NULL,
    if (!marginal) document$paragraph(paste0("If $K$ can give points where $\\gamma_{t}$ is zero (known from the model, or from the step at which it first happens), $c_{i}$ is also multiplied by the number of draws from $K\\left(\\cdot \\mid X'_{i}\\right)$ needed to get one point where the prior, and the likelihood if it can be zero too, is not zero.")),
    document$paragraph(if (!is.null(w$result)) w$result else paste0("The result is ", if (constant) "$\\log$ of the average of $\\hat{Z}_{1}, \\hat{Z}_{2}, \\ldots$ (the target is the same at every step), an estimate of the normalising constant of the target"
                              else "$\\log \\hat{Z}_{t}$ at the last target, an estimate of its normalising constant", ", and the weighted particles $\\left(X_{i}, W_{i}\\right)$ at the last target.")))
}

# write_algorithm() for SMC() with sequence = data(...): the data points of factors
# written as statements, the observations of a filter (SMC^2) and those of a
# scoring rule, which enter the target one after another. Written from
# PlateLikelihoodEstimator::tempering_point, caller_tempering_point() with
# ParticleFilter::trial_value and commit_observation, KalmanFilter and
# EnsembleKalmanFilter (follow_trial_value), FiniteStateFilterFactor,
# ScoringRuleDensityEstimator::observation_weights, and
# SMCMCMCMove::simulate_generation and exchange_inner_filters (src/).

# what enters for factor k: "statements", "filter" or "rule"
data_factor_kind <- function(k, w)
{
  f = w$factors[[k]]
  type = f$algorithmic_likelihood$type
  if (!is.null(type) && (type %in% c("pf", "kf", "enkf", "forward")))
    return("filter")
  if (is.list(f$sbi_likelihood) && (f$sbi_likelihood$type %in% scoring_rules))
    return("rule")
  if (!is.null(f$unnormalised_normaliser))
    return("constant")
  if (is.null(f$evaluate_log_likelihood) || is.null(f$plate) || !is.null(type))
    stop("write_algorithm: the data points of the factor ", w$factor_names[k], " cannot be taken in one at a time by sequence = data(...), because it is not written as statements, a filter or a scoring rule; so the run would stop.", call. = FALSE)
  "statements"
}

# the sequence, as describe_sequence() returns it
data_sequence <- function(a, run, w, changed, target)
{
  recipe = run$recipe
  if (!identical(run$name, "SMC_with_MCMC") || !is.null(recipe$dc_tree) || (length(recipe$saem) > 0) || (length(recipe$pgd) > 0))
    not_described("a sequence over the data with this sampler")
  if (!is.null(recipe$is_proposal))
    not_described("a sequence over the data with a proposal for the first particles")
  anneal = isTRUE(argument(a, "anneal"))
  order = argument(a, "order")
  schedule = suppressMessages(smc_schedule(run$sequence, w$constants))
  if (schedule[1] != 0)
    not_described("a sequence over the data that does not start at 0")
  adaptive = !identical(bound_arguments(run$target, "adaptive_target", w$constants)$name, "positive")
  if (adaptive && !anneal)
    stop("write_algorithm: data(..., anneal = false) adds whole data points, between which an adaptive target cannot choose, so the run would stop.", call. = FALSE)
  kinds = vapply(changed, data_factor_kind, character(1), w = w)
  if (any(kinds == "constant") && (anneal || (order != "given")))
    stop("write_algorithm: with an estimated normalising constant the replicates are added whole and in the given order (order = given, anneal = false), so the run would stop.", call. = FALSE)
  steps = NULL
  for (k in changed[kinds == "constant"])
  {
    replicates = w$factors[[k]]$unnormalised_normaliser$replicates
    if (is.null(replicates) || any(abs(schedule * replicates - round(schedule * replicates)) > 1e-8))
      stop("write_algorithm: with an estimated normalising constant the schedule of the data adds whole replicates, so the run would stop.", call. = FALSE)
  }
  for (k in changed[kinds == "filter"])
  {
    node = w$factors[[k]]$algorithmic_likelihood
    index = ssm_time_index(node$model, utils::modifyList(as.list(node$constants), as.list(w$constants)))
    T = index$last - index$first + 1
    steps[[as.character(k)]] = T
    whole = seq_len(T - 1) / T
    absent = whole[!vapply(whole, function(p) any(abs(schedule - p) <= 1e-9), logical(1))]
    if (adaptive)
      schedule = sort(c(schedule, absent))
    else if ((anneal && (length(absent) > 0)) || any(diff(ceiling(T * schedule - 1e-9 * T)) > 1))
      stop("write_algorithm: a filter takes in at most one observation at each step, so a fixed schedule must have every j / ", T, " and the run would stop.", call. = FALSE)
  }
  if (any(vapply(unlist(recipe[move_kinds], recursive = FALSE), function(e) any(vapply(e, function(p) is.list(p) && !is.null(p$parameters$subsample), logical(1))), logical(1))))
    not_described("minibatches of the data points that have entered")
  w$data_sequence = list(anneal = anneal, order = order, factors = changed, kinds = kinds, steps = steps)
  rest = setdiff(target, changed)
  entering = paste(vapply(changed, function(k) paste0(factor_symbol(w$factor_names[k]), "\\left(X; \\varphi_{t}\\right)"), character(1)), collapse = " \\, ")
  statements = any(kinds == "statements")
  lines = c(paste0("\\gamma_{t}\\left(X\\right) &= ", if (length(rest) > 0) paste0(factor_product(rest, w), " \\, "), entering),
            if (statements) paste0("f\\left(X; \\varphi\\right) &= \\prod_{j = 1}^{\\kappa} f_{\\pi\\left(j\\right)}\\left(X\\right)", if (anneal) " \\, f_{\\pi\\left(\\kappa + 1\\right)}\\left(X\\right)^{\\rho}"))
  named = factor_list(changed[kinds == "statements"], w)
  text = c(paste0("Here $\\varphi_{t}$, ", w$document$code(a$values$variable), " in the file, is the fraction of the data that has entered."),
           if (statements) paste0("The second line is for ", named, ". Such a factor is a product $f = \\prod_{j = 1}^{n} f_{j}$ of its $n$ data points, one for each value of the indices of its statements, and ", data_point_text("n", anneal),
             ". ", if (order == "given") "They enter in the order of the statements' loops, $\\pi\\left(j\\right) = j$." else "They enter in a random order $\\pi$, a permutation drawn uniformly from the seed before the run starts, and kept."),
           if (any(kinds == "filter")) paste0("The observations of ", factor_list(changed[kinds == "filter"], w), " enter in the order of time, as described with the filter below."),
           if (any(kinds == "constant")) paste0(factor_list(changed[kinds == "constant"], w), " has an estimate for each replicate. At every target whole replicates have entered, with all their data points, and the estimates in the target are those of these replicates."),
           if (any(kinds == "rule")) paste0("The observations of ", factor_list(changed[kinds == "rule"], w), " enter as described with the simulations below."))
  list(name = "data", letter = "\\varphi", lines = lines, text = paste(text, collapse = " "), schedule = schedule, raised = integer(0))
}
# n phi = kappa + rho
data_point_text <- function(n, anneal)
{
  if (anneal) paste0("$", n, " \\varphi = \\kappa + \\rho$, with $\\kappa$ a whole number and $0 \\le \\rho < 1$: the first $\\kappa$ of them are in the target whole, and the next one is raised to the power $\\rho$")
  else paste0("$\\kappa = \\left\\lceil ", n, " \\varphi \\right\\rceil$ of them are in the target, each whole")
}
enters_with_data <- function(k, w) k %in% w$data_sequence$factors

# --- a filter that follows the sequence ----------------------------------------------------------

# added to the filter's own section; exchange: list(below, multiply, max) or NULL
following_text <- function(k, type, w, exchange = NULL)
{
  document = w$document
  d = w$data_sequence
  T = number_tex(d$steps[[as.character(k)]])
  f = paste0(factor_symbol(w$factor_names[k]), "\\left(X; \\varphi\\right)")
  L = c(pf = "\\hat{Z}", kf = "L", enkf = "\\hat{L}", forward = "c")[[type]]
  value = if (type == "forward") paste0("\\prod_{t = 1}^{\\kappa} c_{t}", if (d$anneal) " \\, \\sum_{k} g\\left(y_{\\kappa + 1} \\mid k\\right)^{\\rho} \\sum_{j} \\phi_{\\kappa}\\left(j\\right) P_{\\kappa + 1}\\left(j, k\\right)")
          else paste0(L, "_{\\kappa}", if (d$anneal) paste0(" \\left(\\frac{", L, "_{\\kappa + 1}}{", L, "_{\\kappa}}\\right)^{\\rho}"))
  c(document$paragraph(paste0("The sequence of targets takes in the $", T, "$ observations of this filter one at a time. At the fraction $\\varphi$, ", sub("the next one is raised to the power $\\rho$", "a share $\\rho$ of the next one", data_point_text(T, d$anneal), fixed = TRUE), ". The value of the factor is then")),
    document$display(paste0(f, " &= ", value)),
    document$paragraph(if (type == "forward") paste0("with no last sum when ", if (d$anneal) "$\\rho = 0$" else "the target changes", " (and $p\\left(k\\right)$ in place of the sum over $j$ if $\\kappa = 0$).")
                       else paste0("where $", L, "_{t}$ is the $", L, "$ of the steps above after the data of step $t$ ($", L, "_{0} = 1$)", if (d$anneal) ", and there is no second factor when $\\rho = 0$" else "", ".")),
    if (type %in% c("pf", "enkf"))
      document$paragraph(paste0("Each particle $X_{i}$ of the sampler keeps its own filter, stopped at the last observation that has entered, from one target to the next. ", if (type == "pf") "Its particles" else "Its members", " are weighed by the next observation once, for the ratio above, ",
                                if (d$anneal) "which is kept while $\\rho$ grows, " else "", "and are ", if (type == "pf") "resampled" else "updated", " and moved to the step after it when the sampler says so. When $X_{i}$ is copied in the resampling, so is its filter. A value of $X$ proposed by a move gets a new filter, run through the observations so far.")),
    if (!is.null(exchange))
      document$paragraph(paste0("Its number of ", if (type == "pf") "particles" else "members", " grows (the exchange step of the sampler, with this filter's $M$ for the number): when fewer than $", number_tex(exchange$below), " \\, P$ of the particles $X_{i}$ have moved, $M$ becomes $\\left\\lceil ", number_tex(exchange$multiply), " \\, M \\right\\rceil$",
                                if (exchange$max > 0) paste0(", but at most $", number_tex(exchange$max), "$") else "", ".")))
}

# the steps that the sampler has for such filters, before the resampling and after the moves
data_steps <- function(w)
{
  d = w$data_sequence
  followed = d$factors[d$kinds == "filter"]
  types = vapply(followed, function(k) w$factors[[k]]$algorithmic_likelihood$type, character(1))
  random = followed[types %in% c("pf", "enkf")]
  exchanged = Filter(function(k) !is.null(w$factors[[k]]$algorithmic_likelihood$parameters$exchange_below), followed)
  list(before = if (length(random) > 0) paste0("Advance the filter of each particle, for ", factor_list(random, w), ", independently", if (d$anneal) ", if $\\rho = 0$ for it at $\\gamma_{t}$ (its last observation has entered whole)" else ", if an observation has entered since it was last done", ": resample or update it by that observation, and move it to the next step, as in its section."),
       after = if (length(exchanged) > 0) paste0("Exchange, for ", factor_list(exchanged, w), ", if ", if (d$anneal) "$\\rho = 0$ for it and " else "", "the particles that the moves have just changed are too few (see its section): change $M$, run a new filter with that size through the observations so far at each $X_{i}$, and let $u_{i}$ be its value of the factor divided by the old one. Then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} u_{i}$ and $W_{i} \\leftarrow W_{i} u_{i} / \\sum_{k} W_{k} u_{k}$, and the new filters replace the old ones."))
}

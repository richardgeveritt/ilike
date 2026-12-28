# write_algorithm(): options of SMC() and IS() that change the steps of the whole
# sampler: waste-free chains, copies of fewer first points, Pareto smoothing of the
# weights, rounds of runs, the path estimates of the evidence, and importance
# sampling whose proposal adapts between runs.

# --- Pareto smoothing --------------------------------------------------------------

# how the weights of a run are smoothed (NULL if they are not): the kind, as the
# language encodes it, and the k-hat from which it is done
smoothing_plan <- function(recipe)
{
  entry = function(name) unlist(lapply(recipe$method, function(m) m[[name]]))
  kind = entry("smoothing")
  if (is.null(kind))
    return(NULL)
  above = entry("smoothing_above")
  list(kind = kind[1], above = if (is.null(above)) -Inf else as.numeric(above[1]), adaptation = kind[1] == "pareto_for_adaptation")
}

smoothing_setting <- function(plan)
  if (!is.null(plan))
    paste0("Pareto smoothing (described below): ", switch(plan$kind, pareto = "of the weights at every target",
      pareto_when_resampling = "of the weights at the targets where the particles are resampled",
      pareto_when_not_resampling = "of the weights at the targets where the particles are not resampled",
      pareto_for_adaptation = "of a copy of the weights, for adaptation only"),
      if (is.finite(plan$above)) paste0(", and only if $\\hat{k} \\ge ", number_tex(plan$above), "$") else "")

# The reweighting step of a sampler. before and after: the estimate that it
# multiplies and the one that it gives.
reweight_step <- function(plan, before = "\\hat{Z}", after = "\\hat{Z}")
{
  set = if (before == after) paste0(before, " \\leftarrow ", before) else paste0(after, " = ", before)
  if (is.null(plan) || plan$adaptation)
    return(paste0("Reweight: $", reweight_lines, "$, then $", set, " \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$.",
                  if (is.null(plan)) "" else " A copy of the values $W_{i} w_{i}$ is smoothed by the Pareto smoothing below, for the adaptation of the moves."))
  condition = switch(plan$kind, pareto = "", pareto_when_resampling = ", if the particles are to be resampled at this target", pareto_when_not_resampling = ", unless the particles are to be resampled at this target")
  paste0("Reweight: $", reweight_lines, "$ and $v_{i} = W_{i} w_{i}$. Smooth $v_{1}, \\ldots, v_{P}$ by the Pareto smoothing below", condition, ". ",
         if (nzchar(condition)) "(Whether they are is decided here, by the rule below with the weights $v_{i} / \\sum_{k} v_{k}$ before smoothing.) " else "",
         "Then $", set, " \\sum_{i} v_{i}$ and $W_{i} = v_{i} / \\sum_{k} v_{k}$.")
}

# the smoothing of values v_1, ..., v_n (Vehtari et al.; the fit of Zhang and
# Stephens). It is written once, however many parts of the run use it.
smoothing_section <- function(w, above = -Inf)
{
  if (isTRUE(w$smoothing_written) && !is.finite(above))
    return(NULL)
  w$smoothing_written = TRUE
  document = w$document
  c(document$heading("Pareto smoothing"),
    document$paragraph("It replaces the largest of some values $v_{1}, \\ldots, v_{n}$, which are not negative, by quantiles of a generalised Pareto distribution fitted to them. The letters of this section are its own."),
    document$steps(list(
      "Let $S$ be the number of the values that are not zero, and $M = \\left\\lceil \\min\\left\\{0.2 S, 3 \\sqrt{S}\\right\\} \\right\\rceil$. If $M < 5$ or $M + 1 > S$, leave the values as they are.",
      "Let $v_{\\max}$ be the largest value, $c$ the $\\left(M + 1\\right)$-th largest divided by $v_{\\max}$, and $x_{1} \\le \\cdots \\le x_{M}$ the $M$ largest divided by $v_{\\max}$, less $c$. If $x_{M} = 0$, leave the values as they are.",
      "Fit the distribution to $x_{1}, \\ldots, x_{M}$: with $m = 30 + \\lfloor \\sqrt{M} \\rfloor$ and $x_{\\star} = x_{\\lfloor M / 4 + 1 / 2 \\rfloor}$, compute for $j = 1, \\ldots, m$ the values $\\theta_{j}$, $\\kappa_{j}$ and $L_{j}$ below, and from them $\\hat{\\theta}$, $\\sigma$ and $\\hat{k}$.",
      paste0(if (is.finite(above)) paste0("If $\\hat{k} < ", number_tex(above), "$, leave the values as they are. Otherwise, for $z") else "For $z",
             " = 1, \\ldots, M$, replace the $z$-th smallest of the $M$ largest values by $v_{\\max} \\min\\left\\{1, c + Q\\left(\\left(z - \\frac{1}{2}\\right) / M\\right)\\right\\}$. (If $\\sigma$ is not positive, or the fit is not finite, leave them as they are.)"))),
    document$display(c("\\theta_{j} &= \\frac{1}{x_{M}} + \\frac{1 - \\sqrt{m / \\left(j - 1 / 2\\right)}}{3 x_{\\star}}",
                       "\\kappa_{j} &= \\frac{1}{M} \\sum_{i = 1}^{M} \\log\\left(1 - \\theta_{j} x_{i}\\right)",
                       "L_{j} &= M \\left(\\log\\left(-\\theta_{j} / \\kappa_{j}\\right) - \\kappa_{j} - 1\\right)",
                       "\\hat{\\theta} &= \\frac{\\sum_{j} \\theta_{j} e^{L_{j}}}{\\sum_{j} e^{L_{j}}}",
                       "\\hat{\\kappa} &= \\frac{1}{M} \\sum_{i = 1}^{M} \\log\\left(1 - \\hat{\\theta} x_{i}\\right)",
                       "\\sigma &= -\\hat{\\kappa} / \\hat{\\theta}",
                       "\\hat{k} &= \\frac{M \\hat{\\kappa} + 5}{M + 10}",
                       "Q\\left(p\\right) &= \\sigma \\frac{\\left(1 - p\\right)^{-\\hat{k}} - 1}{\\hat{k}}")),
    document$paragraph("$Q$ is the quantile function of the generalised Pareto distribution with scale $\\sigma$ and shape $\\hat{k}$ ($-\\sigma \\log\\left(1 - p\\right)$ if $\\hat{k} = 0$). Smoothing makes an estimate from the weights biased, and less variable."))
}

# --- khat: the shape of the largest weights ---------------------------------------------

# the criteria of all_of(...) (CombinedSMCCriterion: the smallest of their scores), or the one there is
# (type and parameters in the recipe; method and values where get_method() has passed it on)
criteria_nodes <- function(node)
{
  if (identical(node[["type"]], "all_of"))
    unname(as.list(node[["parameters"]]))
  else if (identical(node[["method"]], "all_of"))
    unname(as.list(node[["values"]]))
  else
    list(node)
}

# target = khat(c), or all_of(...): what has to hold at the next target
criteria_target <- function(nodes, l, schedule, sequence, w)
{
  if (isTRUE(sequence$name %in% c("level_set", "nested_sampling")))
    not_described("its levels are chosen by khat or by several rules")
  k = "\\hat{k}\\left(w; W\\right)"
  conditions = vapply(nodes, function(node)
  {
    a = bound_arguments(node, "adaptive_target", w$constants)
    text = switch(a$name,
      khat = paste0("the Pareto shape of the step, $", k, "$, described below, exists and is at most $", number_tex(argument(a, "threshold")), "$", if (is_given(a, "threshold")) "" else " (default)"),
      cess = paste0("the conditional effective sample size, $\\frac{P \\left(\\sum_{i} W_{i} w_{i}\\right)^{2}}{\\sum_{i} W_{i} w_{i}^{2}}$, is at least $", number_tex(argument(a, "proportion")), " \\, P$"),
      unique = paste0("resampling by the new weights, with the uniforms that it will use, would leave at least $", number_tex(argument(a, "particles")), "$ distinct particles"),
      not_described(paste("the next target is chosen by", a$name)))
    unused_arguments(a)
    text
  }, character(1))
  one = length(nodes) == 1
  list(setting = paste0("Values of $", l, "_{t}$: chosen as the sampler goes, from $", number_tex(schedule[1]), "$ to $", number_tex(schedule[length(schedule)]), "$",
                        if (length(schedule) > 2) paste0(", taking in every one of ", number_list(schedule[2:(length(schedule) - 1)], w)) else "", "."),
       step = paste0("Choose $", l, "_{t}$, and so the target $\\gamma_{t}$. A value is accepted if, with $w_{i}$ as in the next step, ", paste(conditions, collapse = ", and "), ". If the next value of the schedule is accepted, $", l, "_{t}$ is that value. If not, $", l,
                     "_{t}$ is found by 100 halvings of the interval between $", l, "_{t - 1}$ and it: the middle takes the place of the end nearer to $", l, "_{t - 1}$ if it is accepted, and of the other end if not.",
                     if (is.infinite(schedule[1])) paste0(" (At the first step $", l, "_{t - 1} = \\infty$: the next value of the schedule is doubled until a value is accepted, and the search starts there.)") else ""),
       adaptive = TRUE)
}

# the definition, wherever a part of the text above uses it (weighted_pareto_k_hat(); with equal
# probabilities it is pareto_k_hat())
khat_section <- function(text, w)
{
  if (!any(grepl("\\hat{k}\\left(", text, fixed = TRUE)))
    return(character(0))
  document = w$document
  c(document$heading("The Pareto shape"),
    document$paragraph("$\\hat{k}\\left(v; p\\right)$ says how heavy the tail of the values $v_{1}, v_{2}, \\ldots$ is, when they have the probabilities $p_{1}, p_{2}, \\ldots$ (Vehtari et al., 2024). $\\hat{k}\\left(v\\right)$ is the same with all the $p_{i}$ equal. The letters of this section are its own."),
    document$steps(list(
      "Leave out the values that are 0 or have $p_{i} = 0$, and divide the other $p_{i}$ by their sum. Let $S = 1 / \\sum_{i} p_{i}^{2}$ and $M = \\left\\lceil \\min\\left\\{0.2 S, 3 \\sqrt{S}\\right\\} \\right\\rceil$. If $M < 5$, $\\hat{k}$ does not exist.",
      "Take the largest values, one after another, until their $p_{i}$ sum to at least $M / S$ (these are the $M$ largest if the $p_{i}$ are equal). If none are left, $\\hat{k}$ does not exist. Let $c$ be the largest value left, divided by the largest of all, and $x_{1} \\le \\cdots \\le x_{N}$ the values taken, divided by the largest of all, less $c$. Let $q_{1}, \\ldots, q_{N}$ be their $p_{i}$ divided by the sum of these, and $n = 1 / \\sum_{i} q_{i}^{2}$.",
      "If $x_{N} = 0$, $\\hat{k} = -\\infty$.",
      "Let $m = 30 + \\lfloor \\sqrt{n} \\rfloor$, and $x_{\\star}$ the first $x_{i}$ with $\\sum_{j \\le i} q_{j} \\ge \\lfloor n / 4 + 1 / 2 \\rfloor / n$. For $j = 1, \\ldots, m$ find $\\theta_{j}$, $\\kappa_{j}$ and $L_{j}$, and from them $\\hat{k}$, which does not exist if it is not finite:")),
    document$display(c("\\theta_{j} &= \\frac{1}{x_{N}} + \\frac{1 - \\sqrt{m / \\left(j - 1 / 2\\right)}}{3 x_{\\star}}",
                       "\\kappa_{j} &= \\sum_{i = 1}^{N} q_{i} \\log\\left(1 - \\theta_{j} x_{i}\\right)",
                       "L_{j} &= n \\left(\\log\\left(-\\theta_{j} / \\kappa_{j}\\right) - \\kappa_{j} - 1\\right)",
                       "\\hat{\\theta} &= \\frac{\\sum_{j} \\theta_{j} e^{L_{j}}}{\\sum_{j} e^{L_{j}}}",
                       "\\hat{k} &= \\frac{n \\sum_{i} q_{i} \\log\\left(1 - \\hat{\\theta} x_{i}\\right) + 5}{n + 10}")))
}

# --- the first particles from fewer points --------------------------------------------

# initial_points = A: A draws, each copied P / A times
copied_start <- function(first, run)
{
  A = run$initial_points
  if (!isTRUE(A > 0) || (A >= run$number_of_particles))
    return(first)
  copies = run$number_of_particles / A
  first$start = paste0("For $i = 1, \\ldots, ", number_tex(A), "$, independently: ", sub("^Draw", "draw", first$step), ". Then make $", number_tex(copies), "$ copies of each: set $X_{i + ", number_tex(A), " k} = X_{i}$ for $k = 1, \\ldots, ",
                       number_tex(copies - 1), "$ (a likelihood that is estimated has the same estimate in every copy). Set $W_{i} = 1 / P$ for $i = 1, \\ldots, P$. Set $\\hat{Z} = 1$ and $\\gamma_{0} = ", first$tex, "$.")
  first$setting = paste0("Different first particles: $", number_tex(A), "$, each copied $", number_tex(copies), "$ times")
  first
}

# --- waste-free chains ------------------------------------------------------------------

waste_free_plan <- function(run, iterations, w)
{
  M = run$waste_free_chains
  if (!isTRUE(M > 0))
    return(NULL)
  P = run$number_of_particles
  refuse = function(why) stop("write_algorithm: ", why, ", so the run would stop.", call. = FALSE)
  if ((P %% M) != 0)
    refuse("waste_free_chains must divide the number of particles")
  if (!is.null(iterations$step))
    refuse("waste-free chains need a fixed number of iterations, not adaptive_iterations")
  own = unlist(lapply(run$recipe[move_kinds], function(entries) lapply(entries, function(e) { a = e$smc_adaptor; if (is.list(a)) unlist(a, use.names = FALSE) else a })))
  if (!is.null(screen_step(run$recipe, "pass")))
    not_described("the tolerance of a screen chosen by pass(...), with waste-free chains")
  if ("esjd" %in% own)
    refuse("smc_adapt = esjd(...) is not available with waste-free chains")
  scheme = unlist(lapply(run$recipe$method, function(m) m$resampling_scheme))
  used = if (is.null(scheme)) "stratified" else scheme[1]
  ruled = !is.null(get_method(run$recipe, "adaptive_resampling"))
  if (isTRUE(run$recipe$move_only_after_resampling))
    refuse("waste-free chains do not go with move_only_after_resampling")
  L = P / M
  list(settings = c(paste0("Waste-free chains: $M = ", number_tex(M), "$, each of $L = P / M = ", number_tex(L), "$ states, which are all kept as particles. (The iterations of the moves in termination are not used.)"),
                    paste0("Resampling: ", "at every target", if (ruled) " (the rule in resampling is not used)" else "", ". Scheme: ", used, if (is.null(scheme)) " (default)" else "", ": ", scheme_text(used, "A", "W", "M"))))
}

# the resampling and the moves of one target
waste_free_steps <- function(sweep, before = NULL, after = NULL, screens = NULL)
  Filter(Negate(is.null), c(as.list(before), list(
    screens, "Resample: draw $A_{1}, \\ldots, A_{M}$.",
    paste0("For $m = 1, \\ldots, M$, independently: set $Y_{m, 1} = X_{A_{m}}$."),
    c(list(paste0("For $l = 2, \\ldots, L$: draw $Y_{m, l}$ from $Y_{m, l - 1}$, by one iteration of the following MCMC, which has target $\\gamma_{t}$.")), sweep),
    "Set $X_{\\left(m - 1\\right) L + l} = Y_{m, l}$ for every $m$ and $l$ at once, and $W_{i} = 1 / P$.", after)))

# --- the evidence by path sampling ---------------------------------------------------------

path_estimate_section <- function(run, sequence, w)
{
  estimator = as.character(run$estimator)
  if (identical(estimator, "product"))
    return(NULL)
  if (!(sequence$name %in% c("annealing", "tempering")))
    stop("write_algorithm: estimator = ", estimator, " needs sequence = annealing(...), so the run would stop.", call. = FALSE)
  if (length(w$inside) > 0)
    not_described("its powers are inside an average over points")
  if (sequence$objective != "likelihood")
    not_described("a path estimate with annealing for optimisation")
  corrected = estimator == "corrected_path"
  if (corrected && sequence$several_powers)
    stop("write_algorithm: estimator = corrected_path needs the annealed factors to have the same power, so the run would stop.", call. = FALSE)
  document = w$document
  # (the first particles need not be draws from the target at lambda_0)
  start = isTRUE(sequence$start_differs)
  first = if (is.null(run$recipe$is_proposal)) "p" else "q"
  sums = function(weight) paste0("\\sum_{i} ", weight, "_{i} \\, \\ell_{k}\\left(X_{i}\\right)")
  c(document$heading("The estimate of the evidence"),
    document$paragraph(paste0("The estimate returned is not $\\log \\hat{Z}$ but one by path sampling. Write the target as $\\log \\gamma_{t}\\left(X\\right) = \\sum_{k} \\phi_{k}\\left(\\lambda_{t}\\right) \\ell_{k}\\left(X\\right)$, with $\\ell_{k}$ the logarithm of a factor in it and $\\phi_{k}$ its power, and let $\\lambda_{0} = ", number_tex(sequence$schedule[1]),
                              "$. At target $t$, let $X_{i}$ be the particles that are reweighted, with the weights $W_{i}$ before the reweighting and $W^{+}_{i} = W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$ after it. The estimate is")),
    document$display(c(paste0("\\hat{\\ell} &= ", if (start) "\\log\\left(\\frac{1}{P} \\sum_{i} \\Gamma_{i}\\right) + " else "", "\\sum_{t} \\sum_{k} \\frac{\\phi_{k}\\left(\\lambda_{t}\\right) - \\phi_{k}\\left(\\lambda_{t - 1}\\right)}{2} \\left(", sums("W"), " + ", sums("W^{+}"), "\\right)"),
                       if (corrected) "&\\quad - \\sum_{t} \\frac{\\left(\\lambda_{t} - \\lambda_{t - 1}\\right)^{2}}{12} \\left(V\\left(W^{+}\\right) - V\\left(W\\right)\\right)")),
    document$paragraph(paste0(if (corrected) "with $V\\left(W\\right)$ the variance over the particles, with weights $W$, of the sum of $\\ell_{k}\\left(X_{i}\\right)$ over the factors whose power changes. " else "",
                              "This is the trapezoidal rule for the integral of $\\mathbb{E}\\left[\\sum_{k} \\phi_{k}'\\left(\\lambda\\right) \\ell_{k}\\left(X\\right)\\right]$, so it has an error that depends on the size of the steps", if (corrected) ", most of which the second line removes" else "",
                              ". Particles whose weight is 0 are left out of the sums.",
                              " $\\log \\hat{Z}$ is given beside it.")),
    if (start) document$paragraph(paste0("The first particles are draws from $", first, "$, and not from the target at $\\lambda_{0}$. So the estimate has its first term, which is for the normalising constant of that target, with $\\Gamma_{i} = \\gamma_{\\star}\\left(X_{i}\\right) / ", first, "\\left(X_{i}\\right)$ for the first particles, where $\\gamma_{\\star}$ is the target above with $\\lambda_{0}$ in place of $\\lambda_{t}$. And at $t = 1$, $W_{i}$ in the display is $\\Gamma_{i} / \\sum_{k} \\Gamma_{k}$ ($W^{+}_{i}$ is as defined above).")))
}

# --- rounds ----------------------------------------------------------------------------------

rounds_section <- function(run, sequence, choice, w)
{
  R = as.numeric(run$rounds)
  if ((length(R) == 0) || identical(R, 1))
    return(NULL)
  if (!(sequence$name %in% c("annealing", "parameter")))
    stop("write_algorithm: rounds needs one sequence, annealing(...) or parameter(...), with its values given, so the run would stop.", call. = FALSE)
  document = w$document
  l = sequence$letter
  growth = run$round_growth
  open = is.infinite(sequence$schedule[1])
  moved = uses_particles(run$recipe)
  steps = list(
    paste0("Run the algorithm above. This is round 1. Let $T$ be its number of targets, $", l, "_{1}, \\ldots, ", l, "_{T}$ its values, with $", l, "_{0}$ the first value of the schedule, and at each target compute $C_{t}$, the conditional effective sample size below, from the weights before the reweighting."),
    c(list(paste0("For $r = 2, \\ldots, ", number_tex(R), "$:"),
           "Compute $\\Lambda_{0}, \\ldots, \\Lambda_{T}$, below, from the run of round $r - 1$.",
           if (open) paste0("Set $T' = \\lceil ", number_tex(growth), " T \\rceil$. The new first value is $\\infty$ too. The new values are $", l, "'_{j} = f\\left(\\Lambda_{1} + \\left(\\Lambda_{T} - \\Lambda_{1}\\right) \\left(j - 1\\right) / \\left(T' - 1\\right)\\right)$ for $j = 1, \\ldots, T'$, with $f$ the monotone cubic spline (Fritsch and Carlson) through the points $\\left(\\Lambda_{t}, ", l, "_{t}\\right)$, $t = 1, \\ldots, T$; the first and the last are kept exactly. (If $T = 1$ they are all $", l, "_{1}$.)")
           else paste0("Set $T' = \\lceil ", number_tex(growth), " T \\rceil$. The new values are $", l, "'_{j} = f\\left(j \\Lambda_{T} / T'\\right)$ for $j = 0, \\ldots, T'$, with $f$ the monotone cubic spline (Fritsch and Carlson) through the points $\\left(\\Lambda_{t}, ", l, "_{t}\\right)$, $t = 0, \\ldots, T$; the first and the last are kept exactly."),
           paste0("Run the algorithm above again, from new first particles, with these values as a fixed schedule", if (isTRUE(choice$adaptive)) " (so no target is chosen from the particles)" else "", if (length(run$smc_termination) > 0) " and no early end" else "", "."),
           if (moved) paste0("In it, adapt the moves to the particles of round $r - 1$, not to its own: at $", l, "'_{j}$, to the weighted particles that round $r - 1$ adapted to at the $", l, "_{t}$, $t < T$, whose $\\Lambda_{t}$ is nearest to the value of $\\Lambda$ at $", l, "'_{j}$ (by linear interpolation of $\\Lambda_{t}$ in $", l, "_{t}$).") else NULL,
           "Set $T = T'$, and take the new values as the old ones.")))
  steps[[2]] = Filter(Negate(is.null), steps[[2]])
  c(document$heading("Rounds"),
    document$paragraph(paste0("The algorithm is run ", number_tex(R), " times, each time with more targets, placed by what the run before it showed:")),
    document$steps(steps),
    document$display(c("C_{t} &= \\frac{P \\left(\\sum_{i} W_{i} w_{i}\\right)^{2}}{\\sum_{i} W_{i} w_{i}^{2}}", "\\Lambda_{t} &= \\sum_{s = 1}^{t} \\sqrt{\\max\\left\\{\\log P - \\log C_{s}, 0\\right\\}}")),
    document$paragraph("The result, and the particles, are those of the last round."))
}

# --- importance sampling with an adapted proposal ---------------------------------------------

adaptive_importance_steps <- function(run, first, weighted, w, smoothing)
{
  document = w$document
  refuse = function(why) stop("write_algorithm: IS() with adapt = ", run$adapt, " needs ", why, ", so the run would stop.", call. = FALSE)
  mixture = run$recipe$is_proposal[[1]]$is_mixture
  if (first$tex == "p")
    refuse("a proposal")
  if (isTRUE(first$own))
    refuse("heuristic = balance in its mixture")
  T = number_tex(run$iterations)
  smoothed = !is.null(smoothing) && !smoothing$adaptation
  for_fit = !is.null(smoothing) && smoothing$adaptation
  # (adapt = amis smooths the weights of all the points, not those of each run)
  smooth = if (smoothed && (run$adapt != "amis")) " Smooth $w_{1}, \\ldots, w_{P}$ by the Pareto smoothing below." else ""
  if (run$adapt == "amis")
    first$step = paste0("Draw $X_{i} \\sim q$", if (is.null(mixture)) "" else " (at $t = 1$ by its components, as above)")
  draw = paste0("For $i = 1, \\ldots, P$, independently: ", sub("^Draw", "draw", gsub("q_{L_{i}}", "q_{L_{i}}^{\\left(t\\right)}", gsub("\\sim q$", "\\sim q^{\\left(t\\right)}$", first$step, fixed = TRUE), fixed = TRUE)), ", and compute its weight $w_{i} = \\gamma\\left(X_{i}\\right) / q^{\\left(t\\right)}\\left(X_{i}\\right)$.", smooth)
  estimate = "Set $W_{i} = w_{i} / \\sum_{k} w_{k}$ and $\\hat{Z}_{t} = \\frac{1}{P} \\sum_{i} w_{i}$."
  if (run$adapt == "means")
  {
    if (is.null(mixture))
      refuse("a proposal that is a mixture")
    return(c(document$paragraph(paste0("The proposal changes over ", T, " runs of importance sampling. Let $q^{\\left(1\\right)} = q$, with components $q_{k}^{\\left(1\\right)} = q_{k}$.")),
      document$steps(list(c(list(paste0("For $t = 1, \\ldots, ", T, "$:"), draw, estimate,
        paste0("If $t < ", T, "$: let $q^{\\left(t + 1\\right)}$ be $q^{\\left(t\\right)}$ with the mean of each component $k$ replaced by the mean of the points that it drew, $\\sum_{i : L_{i} = k} W_{i} X_{i} / \\sum_{i : L_{i} = k} W_{i}$. A component whose points have no weight keeps its mean. The covariance matrices do not change.",
               if (for_fit) " Here (only) the weights are first smoothed, by the Pareto smoothing below." else ""))),
        paste0("Estimate the normalising constant of $\\gamma$ by the average $\\hat{Z} = \\frac{1}{", T, "} \\sum_{t} \\hat{Z}_{t}$."))),
      document$paragraph(paste0("The result is $\\log \\hat{Z}$, and the points $X_{i}$ with their weights $W_{i}$ of the last run."))))
  }
  c(document$paragraph(paste0("The proposal changes over ", T, " runs of importance sampling, and every point is weighted by all the proposals. Let $q^{\\left(1\\right)} = q$. The points of all the runs so far are $Y_{1}, Y_{2}, \\ldots$, in order.")),
    document$steps(list(c(list(paste0("For $t = 1, \\ldots, ", T, "$:"), draw, estimate,
      paste0("Add the points to the others: $Y_{\\left(t - 1\\right) P + i} = X_{i}$."),
      paste0("Weight all the points so far, $j = 1, \\ldots, t P$, again: $u_{j} = \\gamma\\left(Y_{j}\\right) / \\left(\\frac{1}{t} \\sum_{s = 1}^{t} q^{\\left(s\\right)}\\left(Y_{j}\\right)\\right)$.",
             if (smoothed) " Smooth $u_{1}, \\ldots, u_{t P}$ by the Pareto smoothing below. (The next time, start again from the formula, not from the smoothed values.)" else ""),
      paste0("If $t < ", T, "$: let $q^{\\left(t + 1\\right)}$ be the normal density with the mean $m = \\sum_{j} U_{j} Y_{j}$ and the covariance matrix $\\sum_{j} U_{j} \\left(Y_{j} - m\\right)\\left(Y_{j} - m\\right)^{\\top}$, where $U_{j} = u_{j} / \\sum_{k} u_{k}$.",
             if (for_fit) " Here (only) the values $u_{j}$ are first smoothed, by the Pareto smoothing below." else ""))),
      paste0("Estimate the normalising constant of $\\gamma$ from the last $u_{j}$: $\\hat{Z} = \\frac{1}{", T, " P} \\sum_{j} u_{j}$."))),
    document$paragraph("The result is $\\log \\hat{Z}$, and all the points $Y_{j}$ with the weights $U_{j}$. (The results that are written to file are the points and weights $W_{i}$ of the last run.)"))
}

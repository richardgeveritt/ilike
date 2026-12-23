# write_algorithm() for maximise() with saem(...) or pgd(...): parameters t that
# are held by a population of particles on the other variables and updated from it.
# Written from src/held_parameter_update.cpp and SMCMCMCMove::run_steps.

latent_families <- list(
  normal = list(form = "a \\, t^{2} + b \\, t", mode = "-\\frac{b}{2 a}", name = "normal"),
  gamma = list(form = "a \\log t + b \\, t", mode = "-\\frac{a}{b}", name = "gamma"),
  invgamma = list(form = "a \\log t + \\frac{b}{t}", mode = "\\frac{b}{a}", name = "inverse gamma"),
  beta = list(form = "a \\log t + b \\log\\left(1 - t\\right)", mode = "\\frac{a}{a + b}", name = "beta"))

describe_latent_maximisation <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  kind = if (is.null(recipe[["saem"]])) "pgd" else "saem"
  update = recipe[[kind]]
  number = function(v) paste0("$", number_tex(v), "$")
  out = character(0)
  add = function(x) out <<- c(out, x)
  known = c("variables", "families", "factors", "iterations", "burnin", "decay", "weights", "cess", "information", "information_averaged", "stop_score", "stop_window", "rate", "offset",
            "precondition", "noise", "objective", "subsample", "transform", "mirror", "removed_prior", "start", "start_simulate", "start_log_prior", "own_sequence")
  for (key in setdiff(names(update), known))
    w$add_missing(paste0(kind, ": ", key), "this setting is not known to write_algorithm()")
  value = function(key) update[[key]]
  variables = as.character(value("variables"))
  symbols = vapply(variables, symbol_of, character(1), w = w)
  t = if (length(variables) == 1) symbols[[1]] else "\\vartheta"
  ratio = identical(as.character(value("weights")), "ratio")
  annealed = ratio && isTRUE(value("own_sequence"))
  K = value("iterations")
  B = value("burnin")
  L = if (isTRUE(value("information_averaged"))) 0 else if (is.null(value("information"))) 0 else value("information")
  stops = !is.null(value("stop_score"))
  likelihood = !is.null(value("removed_prior"))
  mean_of = function(what) if (ratio) paste0("\\sum_{i} \\bar{W}_{i} \\, ", what) else paste0("\\frac{1}{P} \\sum_{i} ", what)

  # what is maximised
  add(document$heading("Objective"))
  add(document$paragraph(paste0("The value of $", t, if (length(variables) == 1) "" else paste0(" = ", bracketed(paste(symbols, collapse = ", "))), "$ is sought that maximises")))
  joint = paste0("f\\left(", t, ", x\\right)")
  add(document$display(c(paste0("\\ell\\left(", t, "\\right) &= \\log \\int ", joint, " \\, dx", if (likelihood) paste0(" - \\log p\\left(", t, "\\right)") else ""),
                         paste0(joint, " &= ", gsub("\\left(X\\right)", paste0("\\left(", t, ", x\\right)"), factor_product(w$target_factors, w), fixed = TRUE)))))
  add(document$paragraph(paste0("where $x$ is all the other variables of the model", if (likelihood) paste0(", and $p\\left(", t, "\\right)$ is the prior density of $", t, "$, which is left out (objective = likelihood)") else "",
                                ". (For discrete variables the integral is a sum.) It is a local maximum, which depends on the start. The factors are")))
  add(factor_items(w))

  # the population
  w$pi = if (ratio) "\\gamma_{k}" else "\\pi"
  w$pi_tilde = if (ratio) "\\tilde{\\gamma}_{k}" else "\\tilde{\\pi}"
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  iterations = part(describe_iterations(run, w))
  resampling = if (ratio) part(describe_resampling(run, w)) else NULL
  choice = NULL
  if (annealed)
  {
    sequence = run$sequence$sequences[[1]]
    a = bound_arguments(sequence, "smc_sequence", w$constants)
    if (!(a$name %in% c("annealing", "tempering")) || (length(run$sequence$sequences) != 1) || !is.null(a$values$factors) || !is.null(recipe[["annealing_objective"]]))
      w$whole = c(w$whole, "a sequence of its own other than annealing of the likelihood")
    schedule = suppressMessages(smc_schedule(run$sequence, w$constants))
    choice = part(describe_next_target(run, list(letter = "\\lambda", schedule = schedule), w))
  }
  if (ratio && is.null(value("start_simulate")))
    w$whole = c(w$whole, "first particles that are not drawn from the model's statements")
  if (!ratio && !is.null(recipe[["is_proposal"]]))
    w$whole = c(w$whole, "a proposal for the first particles")
  if (isTRUE(run$waste_free_chains > 0))
    w$whole = c(w$whole, "waste-free chains")
  step = part(if (kind == "saem") saem_step(update, t, variables, mean_of, w) else pgd_step(update, t, variables, mean_of, likelihood, w))

  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Number of particles: $P = ", number_tex(run$number_of_particles), "$. They share the value of $", t, "$."),
    paste0("Steps: $K = ", number_tex(K), "$"), step$settings,
    if (ratio) c(paste0("Particles reweighted when $", t, "$ changes (weights = ratio), each step keeping the conditional effective sample size at $c = ", number_tex(value("cess")), "$ of $P$ or more"),
                 gsub("_{t}", "_{k}", choice$setting, fixed = TRUE), if (!is.null(resampling)) paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme)),
    iterations$setting,
    if (stops) paste0("Rule for stopping early: the score within $z = ", number_tex(value("stop_score")), "$ standard errors of 0, over the last $M = ", number_tex(value("stop_window")), "$ steps"),
    if (L > 0) paste0("Rounds for the standard errors: $G = ", number_tex(L), "$") else if (isTRUE(value("information_averaged"))) "Standard errors: from averages through the steps",
    paste0("Seed of the random numbers: ", number(run$seed), default_mark("seed", w)))))

  order = recipe$order_of_mcmc
  moves = describe_moves(recipe, order, w)
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  sweep = sweep_steps(length(moves), setdiff(seq_along(moves), skipped), run$weights)
  target = if (ratio) "\\gamma_{k}" else "\\pi"
  at = function(k) paste0(t, "_{", k, "}")

  add(document$heading("Algorithm"))
  if (length(w$whole) > 0)
    add(whole_not_described(w))
  else
  {
    move_step = c(list(paste0("Move each particle, independently, by $N$ iterations of the following MCMC, which keeps $", t, "$ fixed and has target $", target, "$.", if (is.null(iterations$step)) "" else paste0(" ", iterations$step))), sweep)
    adapt = if (uses_particles(recipe)) "Adapt the moves to the particles, as described with each move." else NULL
    stop_step = if (stops) paste0("If the rule for stopping below holds (it is tried", if (B > 0) paste0(" from step ", B + 1, " on") else "", "), stop, without changing $", t, "$ again.") else NULL
    start = paste0("Set $", at("0"), "$ to the starting value given (", paste(vapply(variables, function(v) paste0("$", symbol_of(v, w), "$: ", value_or_size(update$start[[v]], w$max_values)), character(1)), collapse = "; "), ").")
    if (!ratio)
    {
      add(document$paragraph(paste0("The moves have the target $\\pi\\left(x\\right) \\propto f\\left(", at("k - 1"), ", x\\right)$ at step $k$: the distribution of $x$ given the data and the current value of $", t, "$.")))
      steps = list(start,
                   paste0("For $i = 1, \\ldots, P$, independently: draw values of all the variables from the prior, and keep $X_{i}$, the value of $x$. (They do not depend on $", at("0"), "$.)"),
                   Filter(Negate(is.null), list("For $k = 1, \\ldots, K$:", adapt, move_step, stop_step, paste0("Find $", at("k"), "$ from $", at("k - 1"), "$ and the particles, as below."))))
    }
    else
    {
      lines = if (annealed) paste0("\\gamma_{k}\\left(x\\right) &= ", tempered_joint(at("k - 1"), "\\lambda_{k}", w)) else paste0("\\gamma_{k}\\left(x\\right) &= f\\left(", at("k - 1"), ", x\\right)")
      add(document$paragraph("The particles have weights $W_{i}$, and their target after the $k$th weighting is"))
      add(document$display(lines))
      power = if (annealed) c(paste0(gsub("_{t}", "_{k}", gsub("_{t - 1}", "_{k - 1}", choice$step, fixed = TRUE), fixed = TRUE), " Here $w_{i} = L\\left(X_{i}\\right)^{\\lambda_{k} - \\lambda_{k - 1}}$, with $L$ the product of the factors that are raised to the power, at $", at("k - 2"), "$ (at $", at("0"), "$ when $k = 1$). Once $\\lambda_{k}$ is the last value of the schedule it stays there.")) else NULL
      temper = if (annealed) " and to the new power" else ""
      steps = list(start,
                   paste0("For $i = 1, \\ldots, P$, independently: draw $X_{i}$ from the model's distribution of $x$ given $", t, " = ", at("0"), "$, without the data. Set $W_{i} = 1 / P$ and $\\hat{Z} = 1$."),
                   Filter(Negate(is.null), list("For $k = 1, 2, \\ldots$:", power,
                     paste0("If $k > 1$, find $", at("k - 1"), "$ from $", at("k - 2"), "$ and the particles, as below, with weights $\\bar{W}_{i} \\propto ", if (annealed) "W_{i} w_{i}" else "W_{i}", "$ that sum to 1. This is step $k - 1$.", if (stops) paste0(" (Unless the rule for stopping below holds first; it is tried", if (B > 0) paste0(" from step ", B + 1, " on") else "", ".)") else "", if (L > 0) paste0(" After the last step the new value is replaced at once by the average described below, and stays there for the $G + 1$ rounds that end the run.") else ""),
                     paste0("Reweight the particles to the new $", t, "$", temper, ": $w_{i} = \\gamma_{k}\\left(X_{i}\\right) / \\gamma_{k - 1}\\left(X_{i}\\right)$", if (likelihood) paste0(", divided by the change in $p\\left(", t, "\\right)$") else "", ", then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{l} W_{l} w_{l}$. (For $k = 1$, $\\gamma_{0}\\left(x\\right)$ is the density the particles were drawn from, times $p\\left(", at("0"), "\\right)$.)"),
                     if (L > 0) NULL else "Stop after step $K$.", adapt,
                     paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$."), move_step)))
    }
    add(document$steps(steps))

    add(document$heading(paste0("The step in $", t, "$")))
    add(step$body)
    if (ratio)
    {
      along = if (!is.null(value("transform"))) ", on the transformed scale," else if (!is.null(value("mirror"))) ", in $u$," else ""
      add(document$paragraph(paste0("The step is then shortened. Let $", t, "\\left(r\\right)$ be the point a fraction $r$ of the way", along, " from the current value to the one found above, and let $\\omega_{i}\\left(r\\right)$ be the weight $w_{i}$ that the reweighting would give with $", t, "\\left(r\\right)$. The step goes to $", t, "\\left(1\\right)$ if")))
      add(document$display("\\frac{\\left(\\sum_{i} W_{i} \\, \\omega_{i}\\left(r\\right)\\right)^{2}}{\\sum_{i} W_{i} \\, \\omega_{i}\\left(r\\right)^{2}} &\\ge c"))
      add(document$paragraph(paste0("at $r = 1$. If not, $r$ is halved until this holds, and then found between that value and twice it by 12 halvings of the interval; the step goes to $", t, "\\left(r\\right)$. ($r = 0$ if it holds for none of 50 halvings.)")))
    }
    if (stops)
    {
      add(document$paragraph(paste0("The rule for stopping: with $\\psi_{i} = \\nabla_{", t, "} \\log f\\left(", t, ", X_{i}\\right)$", if (likelihood) paste0(" less $\\nabla \\log p\\left(", t, "\\right)$") else "", " at the current value, each step $k$ gives, for each element of $", t, "$, the mean $\\bar{\\psi}_{k}$ of the $\\psi_{i}$ over the particles and its squared standard error $v_{k}$ (the variance of the $\\psi_{i}$, with divisor $P$, times ", if (ratio) "$\\sum_{i} \\bar{W}_{i}^{2}$; both with the weights $\\bar{W}_{i}$" else "$1 / P$", "). The steps stop when for every element, over the last $M$ steps,")))
      add(document$display("\\left|\\frac{1}{M} \\sum_{k} \\bar{\\psi}_{k}\\right| &< \\frac{z}{M} \\sqrt{\\sum_{k} v_{k}}"))
    }
    add(document$heading("The result"))
    from = if (B > 0) paste0(number_tex(B), " + \\frac{K' - ", number_tex(B), "}{2}") else "\\frac{K'}{2}"
    add(document$paragraph(paste0("With $K'$ the number of steps made", if (stops) "" else " ($K' = K$)", ", the last value $", at("K'"), "$ is reported, and the average $\\bar{", if (length(variables) == 1) t else "\\vartheta", "}$ of $", at("k"), "$ over the steps $k > ", from, "$",
                                  if (is.null(value("transform"))) "" else " (taken on the transformed scale, and carried back)", ". The average is the estimate to use when the steps go on moving about the maximum.")))
    if (ratio)
      add(document$paragraph(paste0(if (likelihood) "$\\log \\hat{Z}$" else if (is.null(value("start_log_prior"))) "$\\log \\hat{Z}$, up to a constant," else paste0("$\\log \\hat{Z} + \\log p\\left(", at("0"), "\\right)$"), " estimates $\\ell$ at the current value of $", t, "$", if (annealed) " (once the power is 1; before that, the same for the likelihood raised to the power)" else "", ". ", if (L > 0) "Its value after the last step, when the average has replaced the last value, is the objective reported." else "Its value after the last step is the objective reported.")))
    add(latent_information(update, t, L, ratio, likelihood, kind, mean_of, w))
  }
  add(document$heading("The moves"))
  add(document$paragraph(paste0("In the moves, $", w$pi, "$ of only some of the variables is a function of them, the others being at their current values, and $", t, "$ does not change. $x'$ is a proposed value of $x$; and $\\mathbf{I}$ is an identity matrix (1 for a single number).")))
  add(move_sections(moves, w, skipped))
  unmoved = setdiff(recipe$unmoved_variables, variables)
  if (length(unmoved) > 0)
    add(document$paragraph(paste0("No move changes $", paste(vapply(unmoved, symbol_of, character(1), w = w), collapse = "$, $"), "$.")))
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "saem", "pgd", "move_only_after_resampling", "record_schedule", "ilike_pass_allowed", "waste_free_chains", "waste_free_chunk_size",
                              if (!isTRUE(run$initial_points > 0)) "initial_points", "smc_estimator", "annealing_objective"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "adaptive_resampling", "resampling_scheme"), "maximise")
  out
}

# the joint density with the likelihood raised to a power
tempered_joint <- function(t, power, w)
{
  target = w$target_factors
  priors = target[vapply(w$factors[target], is_prior_factor, logical(1))]
  at = function(numbers) gsub("\\left(X\\right)", paste0("\\left(", t, ", x\\right)"), factor_product(numbers, w), fixed = TRUE)
  raised = setdiff(target, priors)
  paste0(at(priors), " \\, ", if (length(raised) == 1) at(raised) else paste0("\\left(", at(raised), "\\right)"), "^{", power, "}")
}

# SAEM's step
saem_step <- function(update, t, variables, mean_of, w)
{
  document = w$document
  B = update[["burnin"]]
  families = as.character(update[["families"]])
  body = c(
    document$paragraph(paste0("The log density of $", t, "$ and the particles, averaged over the particles, is a function of $", t, "$ with a known form, whose coefficients are averaged over the steps with the gain")),
    document$display(paste0("\\rho_{k} &= \\begin{cases} 1 & k \\le B \\\\ \\left(k - B\\right)^{-\\kappa} & k > B \\end{cases}")),
    document$paragraph(paste0("Write $Q_{k}\\left(", t, "\\right) = ", mean_of(paste0("\\log f\\left(", t, ", X_{i}\\right)")), "$", if (is.null(update[["removed_prior"]])) "" else paste0("$ - \\log p\\left(", t, "\\right)$"), " for the particles of step $k$. Each element below is fitted as a function of that element alone, with the others at their values from step $k - 1$, and all are changed at once.")))
  body = gsub("$$ - ", " - ", body, fixed = TRUE)
  j = 1
  scalar = character(0)
  while (j <= length(variables))
  {
    s = symbol_of(variables[j], w)
    size = length(update$start[[variables[j]]])
    if (families[j] == "dirichlet")
      body = c(body, document$paragraph(paste0("$", s, "$, a vector of probabilities, all its elements together: as a function of it $Q_{k} = \\sum_{j} c_{j} \\log ", s, "_{j}$ + constant (a Dirichlet distribution). Then")),
               document$display(c("\\bar{c} &\\leftarrow \\bar{c} + \\rho_{k} \\left(c - \\bar{c}\\right)", paste0(s, "_{j} &= \\frac{\\bar{c}_{j}}{\\sum_{l} \\bar{c}_{l}}"))))
    else if (families[j] == "nig_mean")
    {
      v = symbol_of(variables[j + 1], w)
      body = c(body, document$paragraph(paste0("$", s, "$ and $", v, "$, a mean and a variance, together: as a function of them $Q_{k} = a \\log ", v, " + \\left(b + g \\, ", s, " + h \\, ", s, "^{2}\\right) / ", v, "$ + constant (a normal-inverse-gamma distribution). Then")),
               document$display(c("\\left(\\bar{a}, \\bar{b}, \\bar{g}, \\bar{h}\\right) &\\leftarrow \\left(\\bar{a}, \\bar{b}, \\bar{g}, \\bar{h}\\right) + \\rho_{k} \\left(\\left(a, b, g, h\\right) - \\left(\\bar{a}, \\bar{b}, \\bar{g}, \\bar{h}\\right)\\right)",
                                  paste0(s, " &= -\\frac{\\bar{g}}{2 \\bar{h}}"), paste0(v, " &= \\frac{1}{\\bar{a}} \\left(\\bar{b} - \\frac{\\bar{g}^{2}}{4 \\bar{h}}\\right)"))))
      j = j + 1
    }
    else
    {
      family = latent_families[[families[j]]]
      if (is.null(family))
        not_described(paste("a parameter whose full conditional is", families[j]))
      e = if (size == 1) s else paste0(s, "_{j}")
      put = function(x) gsub("(?<![a-z\\\\])t(?![a-z])", gsub("\\", "\\\\", e, fixed = TRUE), x, perl = TRUE)
      bars = function(x) gsub("(?<![a-z\\\\])b(?![a-z])", "\\\\bar{b}", gsub("(?<![a-z\\\\])a(?![a-z])", "\\\\bar{a}", x, perl = TRUE), perl = TRUE)
      body = c(body, document$paragraph(paste0(if (size == 1) paste0("$", s, "$") else paste0("Each element $", e, "$ of $", s, "$"), ": as a function of it $Q_{k} = ", put(family$form), "$ + constant (as for ", if (family$name == "inverse gamma") "an " else "a ", family$name, " distribution). Then")),
               document$display(c("\\left(\\bar{a}, \\bar{b}\\right) &\\leftarrow \\left(\\bar{a}, \\bar{b}\\right) + \\rho_{k} \\left(\\left(a, b\\right) - \\left(\\bar{a}, \\bar{b}\\right)\\right)", paste0(e, " &= ", bars(family$mode)))))
    }
    j = j + 1
  }
  body = c(body, document$paragraph("At the first step the averages are the coefficients of that step. The coefficients are found from the values of $Q_{k}$ at a few points, which is exact for these forms. The run stops if a maximum is not inside the parameter's range."))
  list(settings = c(paste0("Burn-in, with gain 1: $B = ", number_tex(B), "$"), paste0("Decay of the gain after it: $\\kappa = ", number_tex(update[["decay"]]), "$")), body = body)
}

# the step along the score
pgd_step <- function(update, t, variables, mean_of, likelihood, w)
{
  document = w$document
  fisher = update[["precondition"]] == "fisher"
  noise = isTRUE(update[["noise"]])
  rate = update[["rate"]]; offset = update[["offset"]]; decay = update[["decay"]]
  settings = c(paste0("Rate: $a = ", number_tex(rate), "$"), if (decay != 0) c(if (offset != 0) paste0("Offset: $A = ", number_tex(offset), "$"), paste0("Decay: $\\kappa = ", number_tex(decay), "$")))
  gain = if (decay == 0) "a" else "a_{k}"
  gain_line = if (decay == 0) NULL else paste0("a_{k} &= a \\, ", if (offset == 0) "k" else "\\left(k + A\\right)", "^{-\\kappa}")
  minus = function(what) if (likelihood) paste0(" - ", what, " \\log p\\left(", t, "\\right)") else ""
  batch = update[["subsample"]]
  lines = c(gain_line, paste0("\\bar{\\psi} &= ", mean_of(paste0(if (is.null(batch)) "\\nabla" else "\\hat{\\nabla}", " \\log f\\left(", t, ", X_{i}\\right)")), minus("\\nabla")))
  text = paste0("$\\nabla$ and $\\nabla^{2}$ are the gradient and the matrix of second derivatives in $", t, "$, at its current value.")
  if (!fisher)
    text = paste0("$\\nabla$ is the gradient in $", t, "$, at its current value.")
  if (!is.null(batch))
    text = c(text, minibatch_text(batch, paste0("$\\hat{\\nabla} \\log f\\left(", t, ", X_{i}\\right)$"), "for each particle at each step"))
  if (fisher)
    lines = c(lines, paste0("J &= ", if (likelihood) "\\nabla^{2} \\log p\\left(" %+% t %+% "\\right) " else "", "- ", mean_of(paste0("\\nabla^{2} \\log f\\left(", t, ", X_{i}\\right)"))))
  transforms = update[["transform"]]
  mirror = update[["mirror"]]
  z = t
  extra = character(0)
  psi = "\\bar{\\psi}"
  J = "J"
  after = NULL
  if (length(transforms) > 0)
  {
    kinds = vapply(transforms, function(x) x$kind, character(1))
    if (!all(kinds %in% c("log", "lower", "upper", "logit")))
      not_described(paste("the transform", paste(setdiff(kinds, c("log", "lower", "upper", "logit")), collapse = ", "), "of its step"))
    moved = vapply(transforms, function(x) x$variable, character(1))
    names_z = if (length(transforms) == 1) "z" else paste0("z_{", seq_along(transforms), "}")
    z = if (length(variables) == 1) "z" else "\\zeta"
    lines = c(vapply(seq_along(transforms), function(k) transform_tex(transforms[[k]], symbol_of(moved[k], w), names_z[k]), character(1)),
              if (length(variables) > 1) paste0("\\zeta &= ", bracketed(paste(vapply(variables, function(v) if (v %in% moved) names_z[match(v, moved)] else symbol_of(v, w), character(1)), collapse = ", "))),
              lines, paste0("\\bar{\\psi}^{z} &= D \\, \\bar{\\psi}"), if (fisher) "J^{z} &= D J D - \\operatorname{diag}\\left(\\bar{\\psi}\\right) D_{2}")
    extra = paste0("The step is made on the transformed scale (elements are transformed one by one). $D", if (fisher) "$ and $D_{2}$ are the diagonal matrices of the first and second derivatives" else "$ is the diagonal matrix of the derivatives", " of $", t, "$ in $", z, "$. No Jacobian is added, so the maximum sought is the same.")
    psi = "\\bar{\\psi}^{z}"
    J = "J^{z}"
    after = paste0("The new $", t, "$ is the one with this value of $", z, "$.")
  }
  direction = psi
  if (fisher)
  {
    lines = c(lines, paste0("M &= V \\left|\\Lambda\\right|^{-1} V^{\\top}, && ", if (length(mirror) == 0) J else "J_{s}", " = V \\Lambda V^{\\top}"))
    extra = c(extra, "$V \\Lambda V^{\\top}$ is an eigendecomposition, and $\\left|\\Lambda\\right| = \\Lambda$ when all the eigenvalues are above $\\epsilon$, which is $10^{-8}$ times the largest element of the matrix. If one is not, each eigenvalue is replaced by its absolute value plus $\\epsilon$.")
    direction = paste0("M \\, ", psi)
  }
  if (length(mirror) > 0)
  {
    if (length(mirror) > 1 || (length(variables) > 1))
      not_described("mirror maps for some of several parameters")
    m = mirror[[1]]
    entropic = m$kind == "entropic"
    e = if (length(update$start[[variables[1]]]) == 1) t else paste0(t, "_{j}")
    if (entropic)
    {
      if (fisher)
      {
        lines = sub("J_{s}", "S^{\\top} J S", lines, fixed = TRUE)
        lines = c(lines, paste0("\\delta_{j} &= \\frac{", gain, "}{", e, "} \\left(S M S^{\\top} \\bar{\\psi}\\right)_{j}"))
        extra = c(extra, "$S$ has one column for each element but the last, with $1$ at that element, $-1$ at the last and 0 elsewhere: the directions that keep the sum at 1.")
      }
      else
        lines = c(lines, paste0("\\delta &= ", gain, " \\, \\bar{\\psi}"))
      lines = c(lines, paste0(e, "' &= \\frac{", e, " \\, e^{\\delta_{j}}}{\\sum_{l} ", t, "_{l} \\, e^{\\delta_{l}}}"))
      extra = c(extra, "The step is by the entropic mirror map, which keeps a vector of probabilities one.")
    }
    else
    {
      low = is.finite(m$lower); high = is.finite(m$upper)
      u = paste0(if (high) paste0("\\frac{1}{", number_tex(m$upper), " - ", e, "}") else "", if (low) paste0(" - \\frac{1}{", e, if (m$lower == 0) "" else paste0(" - ", bracket_negative(number_tex(m$lower))), "}") else "")
      lines = sub("J_{s}", "J", lines, fixed = TRUE)
      slope = paste0(if (high) paste0("\\frac{1}{\\left(", number_tex(m$upper), " - ", e, "\\right)^{2}}") else "", if (high && low) " + " else "", if (low) paste0("\\frac{1}{", if (m$lower == 0) e else paste0("\\left(", e, " - ", bracket_negative(number_tex(m$lower)), "\\right)"), "^{2}}") else "")
      lines = c(lines, paste0("u\\left(", e, "\\right) &= ", trimws(u)),
                paste0("u\\left(", e, "'\\right) &= u\\left(", e, "\\right) + ", if (fisher) paste0("\\left(", slope, "\\right) ", gain, " \\left(M \\bar{\\psi}\\right)_{j}") else paste0(gain, " \\, \\bar{\\psi}_{j}")))
      if (e == t)
        lines = sub("\\left(M \\bar{\\psi}\\right)_{j}", "M \\bar{\\psi}", sub("\\bar{\\psi}_{j}", "\\bar{\\psi}", lines, fixed = TRUE), fixed = TRUE)
      extra = c(extra, paste0("The step is by the mirror map of the log barrier, which keeps $", e, "$ inside its bounds: $", e, "'$ is the value inside them with this $u$."))
    }
    return(list(settings = settings, body = c(document$paragraph(paste0("The new value is $", t, "'$:")), document$display(lines), unlist(lapply(c(text, extra), document$paragraph)))))
  }
  lines = c(lines, if (noise) "\\xi &\\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)",
            paste0(z, "' &= ", z, " + ", gain, " \\, ", direction, if (noise) paste0(" + \\sqrt{\\frac{2 ", gain, "}{P}} \\, ", if (fisher) "M^{1/2} " else "", "\\xi") else ""))
  if (noise && fisher)
    extra = c(extra, "$M^{1/2} = V \\left|\\Lambda\\right|^{-1/2}$.")
  list(settings = settings, body = c(document$paragraph(paste0("A step along the gradient of $\\ell$, which is estimated by the particles' mean gradient $\\bar{\\psi}$. The new value is $", z, "'$:")), document$display(lines), unlist(lapply(text, document$paragraph)),
                                     unlist(lapply(c(extra, after), document$paragraph))))
}

# the standard errors, by Louis' identity
latent_information <- function(update, t, L, ratio, likelihood, kind, mean_of, w)
{
  document = w$document
  averaged = isTRUE(update[["information_averaged"]])
  if ((L == 0) && !averaged)
    return(document$paragraph("No standard errors are found (information = 0)."))
  name = if (length(update[["variables"]]) == 1) paste0("\\bar{", t, "}") else "\\bar{\\vartheta}"
  define = paste0("$\\psi_{i}$ and $H_{i}$ are the gradient and the matrix of second derivatives of $\\log f\\left(", t, ", X_{i}\\right)$ in $", t, "$", if (likelihood) paste0(", less those of $\\log p\\left(", t, "\\right)$") else "")
  families = as.character(update[["families"]])
  simplex = "dirichlet" %in% families || any(vapply(update[["mirror"]], function(m) identical(m$kind, "entropic"), logical(1)))
  outer = "\\psi_{i} \\psi_{i}^{\\top}"
  body = if (averaged)
    c(document$paragraph("The standard errors come from averages through the steps. Each step $k$ gives, from its particles before its change,"),
      document$display(c(paste0("G_{k} &= ", mean_of(paste0("\\left(H_{i} + ", outer, "\\right)"))), paste0("\\Delta_{k} &= ", mean_of("\\psi_{i}")), "I &= -\\bar{G} + \\bar{\\Delta} \\bar{\\Delta}^{\\top}")),
      document$paragraph(paste0(define, ". ", if (kind == "saem") "$\\bar{G}$ and $\\bar{\\Delta}$ are averaged as SAEM's coefficients are: each step moves them the fraction $\\rho_{k}$ of the way to $G_{k}$ and $\\Delta_{k}$."
                                else "$\\bar{G}$ and $\\bar{\\Delta}$ are the means of $G_{k}$ and $\\Delta_{k}$ over the steps whose starting value is in the average above.")))
  else
    c(document$paragraph(paste0("For the standard errors, $", t, "$ is then held at the average $", name, "$ for $G + 1$ more rounds of the moves", if (ratio) ", the particles first reweighted to it" else "", ". Each round but the first gives an estimate of the observed information, by Louis' identity:")),
      document$display(paste0("I_{g} &= -", mean_of("H_{i}"), " - \\left(", mean_of(outer), " - \\bar{\\psi} \\bar{\\psi}^{\\top}\\right), && \\bar{\\psi} = ", mean_of("\\psi_{i}"))),
      document$paragraph(paste0(define, ". $I$ is the mean of the $I_{g}$.")))
  c(body, document$paragraph(paste0(if (simplex) "The covariance matrix of the estimate is $S \\left(S^{\\top} I S\\right)^{-1} S^{\\top}$, where the columns of $S$ are the directions in which the parameters can move (a vector of probabilities keeps its sum). The" else "The",
                                    " standard errors are the square roots of the diagonal of ", if (simplex) "that matrix" else "$I^{-1}$", ", and $-I$ is reported as the matrix of second derivatives of $\\ell$. Their own Monte Carlo errors are reported with them, from how much the estimates of $I$ vary between ", if (averaged) "steps" else "rounds", ".")))
}

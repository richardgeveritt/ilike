# write_algorithm(): the moves on latent variables that use particles:
# conditional_smc, conditional_is, sample_path (and ffbs) and pimh, the factor
# ssm(inner, path = x), and how a pair of chains is coupled in these moves.
# Written from ConditionalSMCMCMC, ConditionalImportanceMCMC, SamplePathMCMC,
# ParticleIndependentMCMC, SMC::conditional_resample with
# conditional_resample_ancestors, SMCMCMCMove::reference_backwards and
# CoupledCategoricalDraws (src/).

particle_moves <- c("conditional_smc", "conditional_is", "sample_path")

# the factor with number k in the recipe that holds a path or a kept run
particle_factor <- function(k, w)
{
  node = w$factors[[k]]$algorithmic_likelihood
  list(number = k, symbol = paste0("$", factor_symbol(w$factor_names[k]), "$"), type = node$type, node = node,
       statements = identical(node$type, "ssm") && is.null(node$import_path))
}

# the particle filter of a factor ssm(inner, path = x) or pf(inner, path = x), in
# an environment of its own (as inner_filter_section makes it): list(parts, inner)
particle_factor_filter <- function(f, w, particles)
{
  inner = new.env()
  for (key in ls(w))
    assign(key, get(key, envir = w), envir = inner)
  inner$whole = NULL
  inner$missing = list()
  inner$constants = utils::modifyList(as.list(f$node$constants), as.list(w$constants))
  inner$given = character(0)
  prepare_description(list(recipe = f$node$model, constants = inner$constants), inner)
  inner$constants = utils::modifyList(as.list(f$node$constants), as.list(w$constants))
  if (!is.null(f$node$parameters) && (isTRUE(as.logical(f$node$parameters$correlated)) || identical(as.character(f$node$parameters$random_numbers), "rqmc")))
    not_described("the filter for its path has random numbers that are kept from one run to the next, or quasi-random points")
  parts = if (f$statements) list(transition = list(density = TRUE), settings = character(0), index = ssm_time_index(f$node$model, inner$constants)) else
    particle_filter_parts(f$node$model, inner, particles)
  if (length(inner$whole) > 0)
    not_described(paste("the filter for its path has", paste(inner$whole, collapse = ", ")))
  if (length(inner$missing) > 0)
    not_described(inner$missing[[1]]$reason)
  if (length(parts$transition$several) > 0)
    not_described("the filter for its path has a state with several transitions")
  if (!is.null(f$node$model$twisting) || !is.null(f$node$model$bridges) || (length(parts$transition$observed) > 0))
    not_described("the filter for its path has twisting, bridges or exact observations")
  if (parts$index$predictions != 1)
    stop("write_algorithm: a path needs a model with one transition between two steps, so the run would stop.", call. = FALSE)
  w$functions_used = inner$functions_used
  list(parts = parts, inner = inner)
}

# the state-space model behind ssm(inner, path = x), and its density; NULL for other factors
complete_data_section <- function(k, w)
{
  f = particle_factor(k, w)
  if (!identical(f$type, "ssm") || !is.list(f$node$model))
    return(NULL)
  document = w$document
  text = tryCatch({
    filter = particle_factor_filter(f, w, 1)
    path = variables_tex(f$node$parameters$path, w)
    items = if (f$statements)
      c(paste0("State $x_{t}$: element (or row) $t$ of $", path, "$"), "First state, $x_{1} \\sim p$: given by the statement for its first element",
        "Transition, $f\\left(x_{t} \\mid x_{t - 1}\\right)$: given by the statement for its element $t$",
        "Measurements, $g\\left(y_{t} \\mid x_{t}\\right)$: the product of the densities of the data whose statements read element $t$ (1 if there are none)",
        paste0("Steps: $t = 1, \\ldots, ", number_tex(filter$parts$index$last - filter$parts$index$first + 1), "$"))
      else NULL
    c(document$heading(paste0("The state-space model of $", factor_symbol(w$factor_names[k]), "$")),
      document$paragraph(paste0(if (f$statements) "The statements that read" else paste0("The model of ", if (is.character(f$node$import_path)) document$code(basename(f$node$import_path)) else "another file", ", with its path"), " $", path, "$ ", if (f$statements) "are taken together, as this" else "as a parameter here (row $t$ is the state at step $t$), is this", " state-space model. The letters in this section are its own.")),
      if (f$statements) document$items(items) else model_items(f$node$model, filter$inner, filter$parts$transition, filter$parts$measurements, filter$parts$index),
      document$paragraph(paste0("The value of ", f$symbol, " is the density of the path and the data together:")),
      document$display(paste0(factor_symbol(w$factor_names[k]), "\\left(X\\right) &= p\\left(x_{1}\\right) \\, \\prod_{t \\ge 2} f\\left(x_{t} \\mid x_{t - 1}\\right) \\, \\prod_{t} g\\left(y_{t} \\mid x_{t}\\right)")))
  }, ilike_not_described = function(e) e)
  if (inherits(text, "condition")) list(reason = conditionMessage(text)) else list(lines = text)
}

# the filter that conditional_smc() runs for ssm(inner, path = x), in a section of its own (once)
path_filter_section <- function(f, w, filter)
{
  if (f$number %in% w$path_filters)
    return(invisible(NULL))
  w$path_filters = c(w$path_filters, f$number)
  document = w$document
  path = variables_tex(f$node$parameters$path, w)
  heading = document$heading(paste0("The particle filter for $", path, "$"))
  w$inner_sections = c(w$inner_sections, heading,
    document$paragraph(paste0("This filter is for the state-space model of ", f$symbol, ", with that section's letters. Each move that uses it gives its number of particles $P$.")),
    if (f$statements) c(
      document$items(c("First particles: drawn from $p$", "Later particles: drawn from the transition $f$", paste0("Resampling: if $1 / \\sum_{i} W_{i}^{2} < P$, that is, unless all the weights are equal. Scheme: ", "stratified: ", scheme_text("stratified", "A", "W")))),
      document$steps(list("For $i = 1, \\ldots, P$, independently: draw $X_{i} \\sim p$ and set $W_{i} = 1 / P$. Set $\\hat{Z} = 1$.",
        list("For $t = 1, 2, \\ldots$:", "Weight: $w_{i} = g\\left(y_{t} \\mid X_{i}\\right)$, then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$.", "Stop if $t$ is the last step.",
             "Resample if the rule above says so: draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$.", "Move each particle, independently: draw $X_{i} \\sim f\\left(\\cdot \\mid X_{i}\\right)$."))))
    else c(document$items(filter$parts$settings[-1]), filter$parts$steps))
  invisible(NULL)
}

# the resampling scheme that a filter's own file sets (or the default)
scheme_of <- function(recipe)
{
  for (method in recipe$method)
    if (!is.null(method$resampling_scheme))
      return(as.character(method$resampling_scheme))
  "stratified"
}

# A_2, ..., A_P given that A_1 = 1
conditional_scheme_text <- function(scheme)
{
  tilted = "Here, with $c = P W_{1}$, $b = \\lfloor c \\rfloor$ and $r = c - b$: if $c \\le 1$, $V$ is uniform on $\\left[0, c\\right]$; if not, $V$ is uniform on $\\left[0, r\\right]$ with probability $r \\left(b + 1\\right) / c$, and otherwise on $\\left[r, 1\\right]$."
  sorted = function(points) paste0("conditional ", scheme, " resampling. ", points, " $A_{i}$ is the smallest $k$ with $\\sum_{j \\le k} W_{j} \\ge v_{i}$. The list is then rotated, so that one of its copies of particle 1, chosen with equal probabilities, is $A_{1}$. ", tilted)
  switch(scheme,
         multinomial = "conditional multinomial resampling. $A_{2}, \\ldots, A_{P}$ are independent draws, $\\Pr\\left(A_{i} = k\\right) = W_{k}$.",
         stratified = sorted("Take the points $v_{i} = \\left(i - 1 + U_{i}\\right) / P$, with the $U_{i}$ independent and uniform on $\\left[0, 1\\right]$, except that $U_{b + 1}$ (or $U_{1}$, if $c \\le 1$) is the $V$ below."),
         systematic = sorted("Take the points $v_{i} = \\left(i - 1 + V\\right) / P$, with one $V$, given below."),
         residual = "conditional residual resampling. Each $k$ is taken $\\lfloor P W_{k} \\rfloor$ times, and the rest are drawn independently with probabilities proportional to $P W_{k} - \\lfloor P W_{k} \\rfloor$. $A_{1}$ is one of the fixed copies of particle 1 with probability $\\lfloor P W_{1} \\rfloor / \\left(P W_{1}\\right)$, and otherwise takes the place of one of those drawn; $A_{2}, \\ldots, A_{P}$ are the others.",
         not_described(paste("its resampling scheme is", scheme)))
}

# a path through the particles of a run: final weights, then ancestors or backward sampling
path_draw <- function(x, backward)
  c(paste0("Draw $k_{T}$, with $\\Pr\\left(k_{T} = k\\right) = W_{T, k}$."),
    if (backward) "For $t = T - 1, \\ldots, 1$ (backward sampling), draw $k_{t}$ with $\\Pr\\left(k_{t} = k\\right) \\propto W_{t, k} \\, f\\left(X_{t + 1, k_{t + 1}} \\mid X_{t, k}\\right)$."
    else "For $t = T - 1, \\ldots, 1$, set $k_{t} = A_{t, k_{t + 1}}$, the ancestor.",
    paste0("Set $", x, " \\leftarrow \\left(X_{1, k_{1}}, \\ldots, X_{T, k_{T}}\\right)$."))
kept_particles <- "$X_{t, i}$ is particle $i$ at step $t$ and $W_{t, i}$ its weight there, both after the weighting and before the resampling. $A_{t, i}$ is the ancestor that the resampling after step $t$ gives particle $i$ ($i$ itself if there is none), and $T$ is the last step."
needs_density <- function(filter, what)
  if (!filter$parts$transition$density)
    stop("write_algorithm: ", what, " needs the density of the transition, which the model does not give, so the run would stop.", call. = FALSE)

describe_particle_move <- function(entry, kind, w)
{
  document = w$document
  which = intersect(particle_moves, names(entry))[1]
  extra = setdiff(names(entry), c(which, "mh_factor_index", "conditional_path"))
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  s = entry[[which]]
  known = switch(which, conditional_is = c("variable", "points", "by_element", "latent_factors", "own_log", "simulate"), sample_path = c("variable", "factor", "backward", "independent", "states"),
                 c("variable", "factor", "particles", "backward", "ancestor_sampling", "resampling_scheme", "model_variable", "latent_factors", "log_own", "simulate", "power_schedule", if (which == "conditional_smc") c("subspace", "annealed_factors")))
  extra = setdiff(names(s), known)
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  x = variables_tex(s$variable, w)
  out = switch(which, conditional_is = conditional_is_text(s, x, entry, w), sample_path = sample_path_text(s, x, w),
               conditional_smc = if (isTRUE(s$model_variable)) conditional_sampler_text(s, x, entry, w) else conditional_smc_text(s, x, w))
  symbols = vapply(variable_names(s$variable), symbol_of, character(1), w = w)
  list(title = paste0("$", paste(symbols, collapse = "$, $"), "$"), name = if (isTRUE(s$independent)) "pimh" else which, body = out)
}

# (the target as written has the estimated likelihood, in which x does not appear)
held_run_note <- function(x, f)
  paste0("There is no acceptance step. The chain holds, with its parameters, the whole run that gave the value of ", f$symbol, ". The move leaves their joint distribution invariant, in which the parameters and $", x, "$ have their posterior distribution, for any number of particles.")
no_acceptance <- function(w) paste0("There is no acceptance step: the move leaves $", w$pi, "$ invariant for any number of particles.")

conditional_is_text <- function(s, x, entry, w)
{
  document = w$document
  N = number_tex(s$points)
  others = "\\text{the other parameters}"
  p = function(at) paste0("p\\left(", at, " \\mid ", others, "\\right)")
  estimated = intersect(as.integer(s$latent_factors), w$estimated_factors)
  if (isTRUE(s$by_element))
  {
    if (length(estimated) > 0)
      stop("write_algorithm: conditional_is(by = element) is not for a variable that an estimated factor reads, so the run would stop.", call. = FALSE)
    steps = list(paste0("Let $v_{1}$ be the current $", x, "$. Draw $v_{2}, \\ldots, v_{", N, "}$ independently from $", p("\\cdot"), "$, the distribution of $", x, "$ in the model."),
                 list(paste0("For each element $e$ of $", x, "$, independently:"),
                      paste0("Give each $j$ the weight $w_{j} = ", w$pi, "\\left(", x, "^{\\left(e, j\\right)}\\right) / ", p(paste0(x, "^{\\left(e, j\\right)}")), "$, where $", x, "^{\\left(e, j\\right)}$ is the current $", x, "$ with its element $e$ replaced by that of $v_{j}$."),
                      "Take element $e$ from $v_{j}$ with probability $w_{j} / \\sum_{k} w_{k}$."))
    note = paste0("No term of the target reads two elements of $", x, "$, so the elements are independent given the other parameters.")
  }
  else
  {
    steps = list(paste0("Let $v_{1}$ be the current $", x, "$. Draw $v_{2}, \\ldots, v_{", N, "}$ independently from $", p("\\cdot"), "$, the distribution of $", x, "$ in the model."),
                 paste0("Give each the weight $w_{j} = ", w$pi, "\\left(v_{j}\\right) / ", p("v_{j}"), "$."),
                 paste0("Set $", x, " \\leftarrow v_{j}$ with probability $w_{j} / \\sum_{k} w_{k}$."))
    note = if (length(estimated) > 0) paste0("Each of $v_{2}, \\ldots, v_{", N, "}$ has estimates of its own of ", factor_list(estimated, w), ", and the current value has the estimates that the chain holds. Those of the value that is taken are kept.")
  }
  c(document$paragraph(paste0("Conditional importance sampling with ", N, " points:")), document$steps(steps),
    unlist(lapply(c(note, no_acceptance(w), setdiff(factors_sentence(entry, "mh", w, "the weights"), estimate_sentence(estimated, w))), document$paragraph)))
}
estimate_sentence <- function(estimated, w)
  if (length(estimated) == 0) character(0) else paste0("The values of ", factor_list(estimated, w), " are estimates. The estimate at the current point is kept, not made again, until a proposal is accepted.")

conditional_smc_text <- function(s, x, w)
{
  document = w$document
  f = particle_factor(s$factor, w)
  if (!(f$type %in% c("ssm", "pf")))
    not_described(paste("it runs again the sampler of a variable that is integrated out by", f$type))
  own = f$type == "pf"
  P = if (own) f$node$parameters$particles else s$particles
  filter = particle_factor_filter(f, w, P)
  if (any(grepl("^Look-ahead", filter$parts$settings)))
    stop("write_algorithm: conditional_smc() is not for a filter with a look-ahead, so the run would stop.", call. = FALSE)
  if (own && (s$particles != 0) && (s$particles != P))
    stop("write_algorithm: conditional_smc() on a factor pf(inner, path = x) runs with the factor's number of particles, so the run would stop.", call. = FALSE)
  if (s$backward || s$ancestor_sampling)
    needs_density(filter, "this way to draw the path")
  if (!own)
    path_filter_section(f, w, filter)
  given = scheme_of(f$node$model)
  scheme = if (!is.null(s$resampling_scheme)) s$resampling_scheme else if (s$ancestor_sampling) "multinomial" else given
  if (s$ancestor_sampling && (scheme != "multinomial"))
    stop("write_algorithm: path = ancestor_sampling needs multinomial resampling, so the run would stop.", call. = FALSE)
  section = if (own) paste0("the filter that computes ", f$symbol) else paste0("the particle filter for $", x, "$")
  changes = paste0("Run ", section, " (described below), at the current values of the other parameters and with $P = ", number_tex(P), "$ particles. Particle 1 is held to $\\bar{x}$: once the particles of step $t$ are drawn, $X_{1}$ is set to $\\bar{x}_{t}$.")
  ancestor = if (s$ancestor_sampling) " Then $A_{1}$ is drawn again (ancestor sampling), $\\Pr\\left(A_{1} = k\\right) \\propto W_{t, k} \\, f\\left(\\bar{x}_{t + 1} \\mid X_{t, k}\\right)$, and particle 1 is still held to $\\bar{x}$." else ""
  steps = c(list(if (own) list(paste0("Draw a path $\\bar{x}$ from the filter run that gave the current value of ", f$symbol, ":"), path_draw("\\bar{x}", FALSE)[1], path_draw("\\bar{x}", FALSE)[2], path_draw("\\bar{x}", FALSE)[3])
                 else paste0("Let $\\bar{x}$ be the current $", x, "$, a path with a state $\\bar{x}_{t}$ for each step $t$."),
                 changes, paste0("Where the filter resamples, use this in place of its scheme. $A_{1} = 1$, and the others are drawn given that: ", conditional_scheme_text(scheme), ancestor)),
            if (own) paste0("This run replaces the one that ", f$symbol, " holds, and its $\\hat{Z}$ is the new value of ", f$symbol, "."),
            list(c(list(paste0("Draw the new $", x, "$ from this run:")), as.list(path_draw(x, s$backward)))))
  c(document$paragraph(paste0("Conditional sequential Monte Carlo", if (own) ", on the run of the filter that the chain holds" else "", if (s$ancestor_sampling) ", with ancestor sampling" else if (s$backward) ", with backward sampling" else "", ":")),
    document$steps(lapply(Filter(Negate(is.null), steps), function(step) if (length(step) > 1) as.list(step) else step)),
    document$paragraph(kept_particles),
    document$paragraph(if (own) held_run_note(x, f) else no_acceptance(w)))
}

# conditional_smc(u, bridges = K, kernel = g) on a variable of the model
conditional_sampler_text <- function(s, x, entry, w)
{
  document = w$document
  # (inside SMC lambda_t is the power of the sequence)
  l = if (w$smc) "\\kappa" else "\\lambda"
  if (length(intersect(as.integer(s$latent_factors), w$estimated_factors)) > 0)
    not_described("a factor that its variable enters is estimated")
  bridges_in_sequence(w)
  path = entry$conditional_path
  K = path$bridges
  powers = if (is.null(s$power_schedule)) NULL else s$power_schedule
  levels = if (is.null(powers)) K + 1 else length(powers) - 1
  P = number_tex(s$particles)
  # (on the active coordinates of a subspace, the others are held)
  on = if (!is.null(s$subspace)) subspace_symbols(s$subspace, w)
  raised = as.integer(s$latent_factors)
  if (!is.null(s$annealed_factors) && !setequal(s$annealed_factors, raised[!vapply(w$factors[raised], is_prior_factor, logical(1))]))
    not_described("the factors that its powers raise are not those of the likelihood")
  own = function(at) paste0("p\\left(", at, " \\mid ", if (is.null(on)) "\\text{the other parameters}" else on$inactive, "\\right)")
  moves = path$kernel + 1
  sweep = kernel_sweep(moves, w)
  scheme = if (is.null(s$resampling_scheme)) "stratified" else s$resampling_scheme
  last = levels - 1
  steps = list(paste0("Set $\\bar{u}_{", last, "}$ to the current $", x, "$.", if (last > 0) paste0(" For $k = ", if (last <= 2) paste(last:1, collapse = ", ") else paste0(last, ", \\ldots, 1"), "$, make $\\bar{u}_{k - 1}$ from $\\bar{u}_{k}$ by the kernel $M_{k}$.") else ""),
               paste0("Set $X_{1} = \\bar{u}_{0}$, draw $X_{2}, \\ldots, X_{", P, "}$ independently from $", own("\\cdot"), "$, and set $W_{i} = 1 / ", P, "$."),
               if (last > 0) list(paste0("For $k = ", if (last <= 2) paste(1:last, collapse = ", ") else paste0("1, \\ldots, ", last), "$:"),
                    "Weight: $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{j} W_{j} w_{j}$, with $w_{i} = \\rho_{k}\\left(X_{i}\\right) / \\rho_{k - 1}\\left(X_{i}\\right)$.",
                    paste0("Resample unless all the weights are equal, with $A_{1} = 1$ and the others drawn given that: ", gsub("\\bP\\b", P, conditional_scheme_text(scheme), perl = TRUE), " Then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / ", P, "$."),
                    "Move each of the particles from 2 on, independently, by $M_{k}$, and set $X_{1} = \\bar{u}_{k}$."),
               paste0("Weight once more in the same way, with $w_{i} = \\rho_{", levels, "}\\left(X_{i}\\right) / \\rho_{", last, "}\\left(X_{i}\\right)$."),
               paste0("Set $", x, " \\leftarrow X_{i}$ with probability $W_{i}$."))
  c(if (!is.null(on)) document$paragraph(paste0("The move changes the active coordinates $", on$active, "$ of $", x, "$ in its active subspace, described above. Every value of $", x, "$ in it has the current inactive coordinates $", on$inactive, "$: it is $", on$c, " + ", on$Q, " a + ", on$B, " \\, ", on$inactive, "$ for some $a$, and a draw from $", own("\\cdot"), "$ has $a \\sim \\mathcal{N}\\left(-H^{-1} ", on$Q, "^{\\top} ", on$Sigma, "^{-1} ", on$B, " \\, ", on$inactive, ", H^{-1}\\right)$, with $H = ", on$Q, "^{\\top} ", on$Sigma, "^{-1} ", on$Q, "$ (the prior given $", on$inactive, "$).")),
    document$paragraph(paste0("A conditional sequential Monte Carlo sampler with ", P, " particles goes from the distribution of $", x, "$ in the model to its distribution given everything else, through the targets")),
    document$display(paste0("\\rho_{k}\\left(", x, "\\right) &= ", own(x), "^{1 - ", l, "_{k}} \\, ", w$pi, "\\left(", x, "\\right)^{", l, "_{k}}, && ", if (is.null(powers)) paste0("", l, "_{k} = k / ", levels, ", \\quad k = 0, \\ldots, ", levels) else paste0("\\left(", l, "_{0}, \\ldots, ", l, "_{", levels, "}\\right) = \\left(", paste(vapply(powers, number_tex, character(1)), collapse = ", "), "\\right)"))),
    if (last > 0) document$paragraph(paste0("The kernel $M_{k}$ is ", if (path$sweeps == 1) "one use" else paste(path$sweeps, "uses"), " of ", sweep, ", with $\\rho_{k}$ as the target.")),
    document$steps(Filter(Negate(is.null), steps)),
    unlist(lapply(c(no_acceptance(w), factors_sentence(entry, "mh", w, "the weights")), document$paragraph)))
}

sample_path_text <- function(s, x, w)
{
  document = w$document
  f = particle_factor(s$factor, w)
  held = paste0("the run that gave the current value of ", f$symbol)
  independent = isTRUE(s$independent)
  if (f$type %in% c("ssm", "forward"))
    return(c(document$paragraph(paste0("$", x, "$ is drawn from its exact distribution given the other parameters and the data, by forward filtering and backward sampling. Its state at step $t$ is one of $1, \\ldots, K$. With $p$, $f$ and $g$ the probabilities of the first state and of a transition, and the density of the data at a step given the state, find for $t = 1, \\ldots, T$")),
             document$display(c("\\phi_{1}\\left(k\\right) &\\propto p\\left(k\\right) \\, g\\left(y_{1} \\mid k\\right)", "\\phi_{t}\\left(k\\right) &\\propto g\\left(y_{t} \\mid k\\right) \\sum_{j} \\phi_{t - 1}\\left(j\\right) f\\left(k \\mid j\\right), && t > 1")),
             document$paragraph("Then draw the state at step $T$ from $\\phi_{T}$, and for $t = T - 1, \\ldots, 1$ the state $j$ at step $t$ with probability proportional to $\\phi_{t}\\left(j\\right) f\\left(k \\mid j\\right)$, where $k$ is the state drawn for step $t + 1$. There is no acceptance step.")))
  if (f$type == "laplace")
    return(c(document$paragraph(paste0("$", x, "$ is drawn from the normal distribution by which ", f$symbol, " approximates its distribution given the other parameters: its mean is the mode, and its covariance matrix the inverse of minus the second derivatives there, both found at the current values. There is no acceptance step."))))
  if (f$type == "enkf")
    return(document$paragraph(paste0("$", x, "$ is set to the smoothed path of one member of the ensemble in ", held, ", each member with the same probability. There is no acceptance step, and the draw is approximate, as that filter is.")))
  note = NULL
  if (f$type == "pf")
  {
    if (s$backward)
      needs_density(particle_factor_filter(f, w, f$node$parameters$particles), "path = backward")
    draw = path_draw(x, s$backward)
    note = kept_particles
  }
  else if (f$type %in% c("is", "smc"))
    draw = paste0("Set $", x, "$ to one of the ", if (f$type == "is") "points" else "final particles", " of that run, each with probability equal to its weight there.")
  else
    not_described(paste("its variable is drawn from", f$type))
  if (!independent)
    return(c(document$paragraph(paste0("$", x, "$ is drawn from ", held, ", which is not run again:")), document$steps(as.list(draw)), if (!is.null(note)) document$paragraph(note),
             document$paragraph(held_run_note(x, f))))
  what = if (f$type == "pf") "filter" else "sampler"
  c(document$paragraph(paste0("Particle independent Metropolis-Hastings: a whole new run of the ", what, " is proposed.")),
    document$steps(list(paste0("Run the ", what, " that computes ", f$symbol, " again, at the current values of the other parameters, with new random numbers. Let $\\hat{Z}'$ be its estimate, and $\\hat{Z}$ the current value of ", f$symbol, "."),
      paste0("With probability $\\min\\left\\{1, \\hat{Z}' / \\hat{Z}\\right\\}$ the new run replaces the old one. Otherwise nothing changes, and the move ends."), c(list(paste0("Draw $", x, "$ from the new run:")), as.list(draw)))),
    if (!is.null(note)) document$paragraph(note), document$paragraph(sub("There is no acceptance step. ", "", held_run_note(x, f), fixed = TRUE)))
}

# how two chains share these moves' random numbers
particle_coupling <- function(entry, w)
{
  document = w$document
  which = intersect(particle_moves, names(entry))[1]
  s = entry[[which]]
  x = variables_tex(s$variable, w)
  maximal = "An index is coupled maximally like this: if the first chain drew $k$, with probability $p_{k}$, and the second chain's own probability of $k$ is $q_{k}$, the second chain takes $k$ too with probability $\\min\\left\\{1, q_{k} / p_{k}\\right\\}$; if not, it takes $j$ with probability proportional to $\\max\\left\\{0, q_{j} - p_{j}\\right\\}$."
  if (which == "conditional_is")
    return(c(document$paragraph(paste0("Coupling of the two chains: both draw their new points with the same random numbers, and the choice", if (isTRUE(s$by_element)) " for each element" else "", " is coupled maximally. The new points are the same when the other parameters are, so that the chains can meet in $", x, "$.")), document$paragraph(maximal)))
  if (which == "sample_path")
    return(document$paragraph(if (isTRUE(s$independent)) paste0("Coupling of the two chains: the new runs use the same random numbers, and so do the two decisions and the two draws of $", x, "$ from them. If the other parameters are the same in both chains and both accept, they hold the same run and the same $", x, "$: they have met.")
                              else paste0("Coupling of the two chains: both draw $", x, "$ with the same random numbers, so that equal runs give equal draws.")))
  if (isTRUE(s$model_variable))
    return(c(document$paragraph(paste0("Coupling of the two chains: both use the same random numbers in every step, and the last choice of $", x, "$ is coupled maximally. ", coupled_resampling(if (is.null(s$resampling_scheme)) "stratified" else s$resampling_scheme))), document$paragraph(maximal)))
  f = particle_factor(s$factor, w)
  scheme = if (!is.null(s$resampling_scheme)) s$resampling_scheme else if (s$ancestor_sampling) "multinomial" else scheme_of(f$node$model)
  c(document$paragraph(paste0("Coupling of the two chains: their filters draw and move the particles with the same random numbers. The index $k_{T}$", if (s$backward) ", and each $k_{t}$ of the backward sampling," else "", if (s$ancestor_sampling) ", and each $A_{1}$ of the ancestor sampling," else "", " is coupled maximally",
                              if (f$type == "pf") ", when the path $\\bar{x}$ is drawn and when the new one is" else "", ". ", coupled_resampling(scheme))),
    document$paragraph(maximal))
}
coupled_resampling <- function(scheme)
  if (scheme == "multinomial") "In the resampling, each of $A_{2}, \\ldots, A_{P}$ is coupled maximally." else
    "The resampling uses the same uniform numbers in both chains. Then each chain sorts its $A_{2}, \\ldots, A_{P}$; the second chain's are paired with the first chain's, equal ones together and the rest in increasing order; and both lists are put in one random order, the same for both, so that equal ancestors go to the same particle."

# where the chain starts, for paths that the initial values do not give
missing_paths <- function(run, w)
{
  given = if (length(run$initial_values) > 0) names(run$initial_values[[1]]) else character(0)
  out = character(0)
  for (k in seq_along(w$factors))
  {
    node = w$factors[[k]]$algorithmic_likelihood
    path = if (is.list(node)) node$parameters$path else NULL
    if (is.null(path) || !(node$type %in% c("ssm", "pf")) || any(variable_names(path) %in% given))
      next
    n = node$parameters$particles
    if (is.null(n) && (node$type == "ssm"))
      stop("write_algorithm: ", gsub(";", ", ", path, fixed = TRUE), " has no value: give it in initial_values, or give the number of particles of the filter that draws a first path.", call. = FALSE)
    out = c(out, paste0(" Then draw $", variables_tex(path, w), "$ from a run of its particle filter", if (is.null(n)) "" else paste0(", with ", number_tex(n), " particles,"), " at these values: a particle of the last step by its weight, with its ancestors."))
  }
  paste(out, collapse = "")
}

# the paths that IS() and SMC() draw for their first points, as list(step, note,
# weighted); NULL if there are none. raised: the factors that a sequence raises
# to powers (SMC::complete_first_generation, CompleteDataSSMFactor::draw_missing)
path_factors <- function(w)
  which(vapply(w$factors, function(f) is.list(f$algorithmic_likelihood) && (f$algorithmic_likelihood$type %in% c("ssm", "pf")) && !is.null(f$algorithmic_likelihood$parameters$path), logical(1)))
path_drawn <- function(w)
  if (length(path_factors(w)) > 0) "a latent path that each particle is given by a filter"
path_estimate <- function(k, w) paste0("\\hat{z}_{i}", if (length(path_factors(w)) > 1) paste0("^{", factor_label_tex(k, w), "}") else "")
factor_label_tex <- function(k, w) paste0("\\left(", match(k, path_factors(w)), "\\right)")
drawn_paths <- function(run, w, raised = integer(0))
{
  factors = path_factors(w)
  if (length(factors) == 0)
    return(NULL)
  if (!is.null(run$recipe$is_proposal))
    not_described_run(w, path_drawn(w))
  weighted = integer(0)
  step = note = character(0)
  for (k in factors)
  {
    f = particle_factor(k, w)
    path = variables_tex(f$node$parameters$path, w)
    n = f$node$parameters$particles
    if (f$type == "ssm")
    {
      if (is.null(n))
        stop("write_algorithm: ", gsub(";", ", ", f$node$parameters$path, fixed = TRUE), " is drawn for each point, which needs the number of particles of its filter (ssm(inner, path = x, particles = N)), so the run would stop.", call. = FALSE)
      if (k %in% raised)
        stop("write_algorithm: a path of ssm(inner, path = ...) cannot be drawn for a factor that the sequence raises to powers, so the run would stop: leave the factor out of the annealing (factors = [...]), or use pf(inner, particles = N).", call. = FALSE)
      path_filter_section(f, w, particle_factor_filter(f, w, n))
      weighted = c(weighted, k)
      step = c(step, paste0("draw its $", path, "$ from a run of the particle filter for $", path, "$ (described below) at the other values in $X_{i}$, with $", number_tex(n), "$ particles: a particle of the last step by its weight, with its ancestors"))
      note = c(note, paste0("$", path_estimate(k, w), "$ is the estimate $\\hat{Z}$ that the run which drew the $", path, "$ of $X_{i}$ gives. ", if (is.null(run$sequence)) "It is in the weight in place of " else "In the first reweighting, $w_{i}$ has it in place of ", "$", factor_symbol(w$factor_names[k]), "\\left(X_{i}\\right)$, because the path was not drawn from a distribution of its own but chosen from that run."))
    }
    else
    {
      if (k %in% raised)
        not_described_run(w, "a latent path of a filter whose estimate is raised to powers")
      step = c(step, paste0("draw its $", path, "$ from the particles of the filter for ", f$symbol, ": a particle of the last step by its weight, with its ancestors"))
    }
  }
  list(step = paste0(", then ", paste(step, collapse = ", then ")), note = if (length(note) > 0) paste(note, collapse = " "), weighted = weighted)
}
not_described_run <- function(w, reason) w$whole = c(w$whole, reason)

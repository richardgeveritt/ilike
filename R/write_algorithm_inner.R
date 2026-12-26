# write_algorithm(): integrate u with smc(...), a likelihood estimated by an SMC
# sampler over u at each value of the other parameters. Written from
# SMCMCMCMove::run_steps and SMCGeneric::run_steps for a run of its own, and from
# follow_from_start, step_to_target and advance_at_caller_target_smc (src/) for one
# that follows the targets of the SMC sampler outside it. The sampler is one of those
# of write_algorithm_smc.R, whose steps are used here with u in place of X.

# lines about a sampler over all the parameters X, for one over x given X. (OUTER
# stands for the X that is held.)
inner_letters <- function(lines, x)
  gsub("OUTER", "X", gsub("(?<![A-Za-z\\\\])X(?![A-Za-z])", gsub("\\", "\\\\", x, fixed = TRUE), lines, perl = TRUE), fixed = TRUE)

smc_factor_section <- function(k, node, w)
{
  document = w$document
  recipe = node$model
  methods = node$methods
  f = factor_symbol(w$factor_names[k])
  if (is.null(methods))
    not_described("its sampler was not prepared")
  known_settings(node, c("type", "model_file", "model", "parameters", "kernels_only", "constants", "methods", "simulate"), "the factor")
  a = bound_arguments(list(type = "smc", parameters = c(list(model = node$model_file), as.list(node$parameters))), "algorithmic_likelihood", w$constants)
  # (how the work is shared, and whether the run is kept for sample_path, change no draw)
  for (option in c("model", "parallel", "grain_size", "keep"))
    argument(a, option)
  particles = argument(a, "particles")
  inside = argument(a, "anneal") != "outside"
  unused_arguments(a)
  tree = !is.null(recipe$dc_tree)
  if (tree && (inside || !identical(methods$weighting, "invariant") || isTRUE(as.logical(node$parameters$keep))))
    stop("write_algorithm: integrate ", node$model_file, " with smc(..., tree = ...) takes no anneal = inside, weighting or keep = true, so the run would stop.", call. = FALSE)
  own = length(methods$smc_sequence$sequences) > 0
  # (a sequence of a parameter, outside, that changes this factor)
  outer = w$smc && (k %in% w$parameter_changed)
  if (inside && !(k %in% w$inside))
    not_described("anneal = inside without an annealing sequence that has this factor")
  if (own && inside)
    stop("write_algorithm: integrate ", node$model_file, " with smc(..., anneal = inside) follows the annealing outside it, so it takes no sequence of its own, and the run would stop.", call. = FALSE)
  if (!own && !inside && !outer)
    stop("write_algorithm: integrate ", node$model_file, " with smc(...) needs a sequence, unless the sequence of an SMC sampler outside it changes this factor, so the run would stop.", call. = FALSE)
  if (own && outer)
    stop("write_algorithm: integrate ", node$model_file, " with smc(...) follows the sequence outside it, which changes this factor, so it takes no sequence of its own, and the run would stop.", call. = FALSE)

  terms = integrand(k, list(model = list(factor = recipe$factor), model_file = node$model_file, rank_one_factor = node$rank_one_factor, extra_soft_factors = node$extra_soft_factors), w)
  x = terms$x
  # (a letter that can take the particles' indices)
  z = if (grepl("[_^]", x)) "z" else x

  inner = new.env()
  inner$outer = w
  for (key in ls(w))
    assign(key, get(key, envir = w), envir = inner)
  for (key in c("data_sequence", "following", "inside", "inner_sections"))
    inner[[key]] = NULL
  inner$whole = NULL
  inner$run_scheme = held_run_scheme(k, methods, w)
  inner$missing = list()
  inner$smc = TRUE
  inner$given = character(0)
  inner$pi = "\\gamma_{t}"
  inner$pi_tilde = "\\tilde{\\gamma}_{t}"
  names = vapply(recipe$factor, function(g) if (is.null(g$plate$name)) "g" else g$plate$name, character(1))
  recipe$factor_names = make.unique(c("prior", names[-1]), sep = "_")
  run = list(name = "SMC", recipe = recipe, constants = w$constants, number_of_particles = particles, weighting = methods$weighting,
             termination = methods$mcmc_termination, weights = methods$mcmc_weights, sequence = methods$smc_sequence, target = methods$adaptive_target,
             smc_termination = methods$smc_termination, estimator = "product")
  prepare_description(run, inner)
  if (tree && !own)
    stop("write_algorithm: integrate ", node$model_file, " with smc(..., tree = ...) does not follow the sequence outside it, so the run would stop.", call. = FALSE)
  if (tree)
  {
    run$given_values = outer_values(w)
    run$outer_data = w$recipe["data"]
    run$symbol = f
    run$seed_elsewhere = TRUE
    lines = c(inner_opening(k, w, x, z, f, terms), inner_letters(describe_dc(run, inner), z))
  }
  else if (inside || !own)
    lines = following_sampler_lines(k, run, inner, w, x, z, f, terms, inside)
  else
    lines = own_sampler_lines(k, run, inner, x, z, f, terms)
  if (length(inner$whole) > 0)
    not_described(paste(inner$whole, collapse = ", "))
  if (length(inner$missing) > 0)
    not_described(inner$missing[[1]]$reason)
  w$functions_used = inner$functions_used
  w$smoothing_written = inner$smoothing_written
  list(lines = lines, what = "a likelihood with a variable integrated out, estimated by a sequential Monte Carlo sampler as described below")
}

# the start of the section: what is integrated, and the letters
inner_opening <- function(k, w, x, z, f, terms, changed = c("", "", ""))
{
  document = w$document
  c(document$heading(paste0("The sequential Monte Carlo sampler that estimates $", f, "$")),
    document$paragraph(paste0(terms$text, "is an estimate of the integral")),
    document$display(integral_tex(k, x, w, changed)),
    document$paragraph(paste0("by a sequential Monte Carlo sampler over $", x, "$, with $X$ held at its value. The letters in this section are its own",
                              if (z == x) "" else paste0(", with $", z, "$ for a value of $", x, "$"), ", and \"the parameters\" are the elements of $", x, "$.")))
}
inner_first <- function() list(name = "its distribution given $OUTER$", tex = "p\\left(\\cdot \\mid OUTER\\right)", step = "Draw $X_{i} \\sim p\\left(\\cdot \\mid OUTER\\right)$")

# the moves of the sampler (and its kernel): their sections, and the sweep
inner_moves <- function(run, inner, f)
{
  recipe = run$recipe
  document = inner$document
  order = recipe$order_of_mcmc
  kernel = NULL
  if (isTRUE(recipe$smc_kernel))
  {
    entries = recipe$mh_proposal
    kernel = try_move(entries[[length(entries)]], "mh_proposal", "kernel", inner, kernel = TRUE)
    order = order[-length(order)]
  }
  moves = describe_moves(recipe, order, inner)
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  sections = c(if (!is.null(kernel)) c(document$heading(paste0("The kernel $K$ of the sampler for $", f, "$: ", kernel$title, move_name(kernel, inner))),
                                       document$paragraph("$K\\left(\\cdot \\mid X\\right)$ changes the parameters below and keeps the others."), kernel$body),
               move_sections(moves, inner, skipped, paste0(" of the sampler for $", f, "$")))
  list(kernel = kernel, number = length(moves), sections = sections,
       sweep = if (length(moves) == 0) NULL else sweep_steps(length(moves), setdiff(seq_along(moves), skipped), run$weights))
}
# what a run leaves for the next one
inner_tuning <- function(run, inner)
{
  types = unlist(lapply(move_kinds, function(kind) lapply(run$recipe[[kind]], function(e) c(smc_adaptation_types(e$smc_adaptor), smc_adaptation_types(e$m_elements$smc_adapt)))))
  if ("esjd" %in% types)
    inner$document$paragraph(paste0("The values that ", inner$document$code("esjd"), " tunes are kept from one run of this sampler to the next, with their scores: only the first run draws them afresh."))
}
inner_settings_left <- function(run, inner)
  list_what_is_left(run, inner, c("order_of_mcmc", move_kinds, "kernel_only_moves", "smc_kernel", "dc_tree", "twisting", "annealing_objective", "annealing_from"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "adaptive_resampling", "resampling_scheme", "smc_termination", "smoothing", "smoothing_above"), "the sampler")
unbiased_text <- function(run, sequence, smoothing, f)
{
  why = c(if (isTRUE(sequence$adaptive)) "the targets are chosen", if (uses_particles(run$recipe)) "the moves are adapted", if (length(run$smc_termination) > 0) "the end is decided",
          if (identical(bound_arguments(run$termination, "mcmc_termination", run$constants)$name, "adaptive_iterations")) "the number of iterations is chosen")
  if (length(why) == 0 && (is.null(smoothing) || smoothing$adaptation)) paste0("It is an unbiased estimate of $", f, "\\left(OUTER\\right)$") else
    paste0("It is not exactly an unbiased estimate of $", f, "\\left(OUTER\\right)$, because ", paste(c(why[length(why) > 0], if (!is.null(smoothing) && !smoothing$adaptation) "the weights are smoothed"), collapse = " and "),
           if (length(why) > 0) " from the same particles" else "")
}

# --- a run of its own, at each value of X ---------------------------------------------------

own_sampler_lines <- function(k, run, inner, x, z, f, terms)
{
  document = inner$document
  recipe = run$recipe
  samplers_not_described(run, inner, options = FALSE)
  kernel_sampler = run$weighting != "invariant"
  if (kernel_sampler && !isTRUE(recipe$smc_kernel))
    stop("write_algorithm: integrate ... with smc(..., weighting = ", run$weighting, ") needs a kernel (kernel = ...), so the run would stop.", call. = FALSE)
  sequence = describe_sequence(run, inner)
  inner$sequence = sequence
  if (is.null(sequence))
    not_described(paste(inner$whole, collapse = ", "))
  if (!(sequence$name %in% c("annealing", "tempering", "parameter")))
    not_described(paste("its sequence is", sequence$name))
  if ((length(recipe$annealing_from) > 0) || (sequence$objective != "likelihood"))
    not_described("its annealing has the option from or objective")
  # the targets, in the letters p and g of the integral
  g = paste0("g\\left(X, OUTER\\right)")
  prior = "p\\left(X \\mid OUTER\\right)"
  if (sequence$name == "parameter")
  {
    targets = paste0("\\gamma_{t}\\left(X\\right) &= ", prior, " \\, g\\left(X, OUTER; s_{t}\\right)")
    text = paste0("with $s_{t}$ the value of ", document$code(sequence$variable), " in $g$.")
  }
  else
  {
    if (!setequal(sequence$raised, seq_along(inner$factors)[-1]))
      not_described("its annealing raises only some of the densities")
    targets = paste0("\\gamma_{t}\\left(X\\right) &= ", prior, " \\, ", g, "^{\\lambda_{t}}")
    text = NULL
  }
  resampling = describe_resampling(run, inner)
  iterations = describe_iterations(run, inner)
  choice = describe_next_target(run, sequence, inner)
  ending = describe_smc_termination(run, sequence, inner)
  smoothing = smoothing_plan(recipe)
  first = inner_first()
  plan = NULL
  if (!is.null(recipe$twisting))
  {
    if (!identical(choice$adaptive, FALSE))
      stop("write_algorithm: twisting needs a fixed schedule (no target = ...), so the run would stop.", call. = FALSE)
    plan = twisting_plan(recipe$twisting, inner, "smc")
    if (!is.null(smoothing))
      not_described("Pareto smoothing of the weights, with twisting")
  }
  moves = inner_moves(run, inner, f)
  if (!kernel_sampler && (moves$number == 0))
    stop("write_algorithm: integrate ... with smc(...) has no moves, so the run would stop.", call. = FALSE)
  sequence$adaptive = choice$adaptive
  last = if (kernel_sampler) paste0("$\\hat{Z}_{t}$ at the last target", if (is.null(plan)) "" else " of the last run") else "$\\hat{Z}$"
  inner$result = paste0("The value of $", f, "\\left(OUTER\\right)$ is ", last, ". ", unbiased_text(run, sequence, smoothing, f), ", and it is used wherever $", f, "\\left(OUTER\\right)$ is written. Each new value of $OUTER$ has a new run. The weighted particles of that run are values of $X$.")
  steps = if (kernel_sampler) kernel_sampler_steps(run, inner, first, sequence, choice, resampling, iterations, ending, moves$sweep, moves$kernel, plan, smoothing)
          else moves_sampler_steps(run, inner, first, choice, resampling, iterations, ending, moves$sweep, recipe, NULL, smoothing)
  inner_settings_left(run, inner)
  body = c(document$paragraph("Its targets have densities proportional to"), document$display(targets), if (!is.null(text)) document$paragraph(text),
    document$items(c(paste0("Number of particles: $P = ", number_tex(run$number_of_particles), "$"), plan$settings,
      if (kernel_sampler) paste0("Weighting: ", if (run$weighting == "backward") "a kernel, with its reverse as the backward kernel (backward)" else "a kernel, with the mixture over the previous particles (marginal)"),
      choice$setting, paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme), if (!is.null(moves$sweep)) iterations$setting, smoothing_setting(smoothing))),
    steps,
    if (isTRUE(run$weighting == "invariant") && stops_early(k, inner, sequence)) document$paragraph("In a Metropolis-Hastings move on $OUTER$ the run is stopped as soon as the estimate so far, times the most that the remaining targets could multiply it by (the ratio of the largest values of $g$ at the last target and at the current one), is too small for the proposed value to be accepted. This changes no result."),
    inner_tuning(run, inner), if (!is.null(smoothing)) smoothing_section(inner, smoothing$above), moves$sections)
  c(inner_opening(k, inner$outer, x, z, f, terms), inner_letters(body, z))
}
# (kernels of ABC whose tolerance does not increase, in MCMC)
stops_early <- function(k, inner, sequence)
{
  w = inner$outer
  isTRUE(w$factors[[k]]$algorithmic_likelihood$kernels_only) && !w$smc && (sequence$name == "parameter") && all(diff(sequence$schedule[is.finite(sequence$schedule)]) <= 0)
}

# --- a sampler that follows the targets of the SMC sampler outside it ---------------------------

following_sampler_lines <- function(k, run, inner, w, x, z, f, terms, inside)
{
  document = w$document
  recipe = run$recipe
  if (!is.null(w$recipe$dc_tree))
    not_described("it follows the targets of divide-and-conquer SMC")
  if (run$weighting != "invariant")
    stop("write_algorithm: integrate ... with smc(..., weighting = ", run$weighting, ") does not follow the sequence outside it, so the run would stop.", call. = FALSE)
  if (!is.null(get_method(recipe, "adaptive_target")) || (length(run$smc_termination) > 0))
    not_described("it has a rule for its targets, but no sequence")
  samplers_not_described(run, inner, options = FALSE)
  smoothing = smoothing_plan(recipe)
  if (!is.null(smoothing) && !(smoothing$kind == "pareto"))
    not_described("Pareto smoothing at some targets only, in a sampler that follows another")
  resampling = describe_resampling(run, inner)
  iterations = describe_iterations(run, inner)
  types = unlist(lapply(move_kinds, function(kind) lapply(recipe[[kind]], function(e) c(smc_adaptation_types(e$smc_adaptor), smc_adaptation_types(e$m_elements$smc_adapt)))))
  if ("esjd" %in% types)
    not_described("esjd in a sampler that follows another, whose values are shared by all its runs")
  moves = inner_moves(run, inner, f)
  if (moves$number == 0)
    stop("write_algorithm: integrate ... with smc(...) has no moves, so the run would stop.", call. = FALSE)
  inner_settings_left(run, inner)
  power = if (inside) "\\lambda_{t}" else "s_{t}"
  value = paste0(f, "\\left(OUTER; ", power, "\\right)")
  weights = "w_{i} = \\frac{\\gamma_{t}\\left(X_{i}\\right)}{\\gamma_{r}\\left(X_{i}\\right)}"
  smooth = if (is.null(smoothing)) "" else ", with the values $W_{i} w_{i}$ smoothed by the Pareto smoothing below"
  w$following = c(w$following, k)
  body = c(document$paragraph(paste0("It has no targets of its own: it has one for each target of the sampler for $OUTER$, with the same $", power, "$. Their densities are proportional to")),
    document$display(paste0("\\gamma_{t}\\left(X\\right) &= p\\left(X \\mid OUTER\\right) \\, ", if (inside) "g\\left(X, OUTER\\right)^{\\lambda_{t}}" else "g\\left(X, OUTER; s_{t}\\right)", ", && \\gamma_{0}\\left(X\\right) = p\\left(X \\mid OUTER\\right)")),
    document$paragraph(paste0("Each value of $OUTER$ has its own particles $X_{1}, \\ldots, X_{P}$, with weights $W_{i}$ and an estimate $\\hat{Z}$, which are kept from one target to the next. Let $r$ be the last target that they were advanced to (0 at first).")),
    document$items(c(paste0("Number of particles: $P = ", number_tex(run$number_of_particles), "$"), paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme), iterations$setting, smoothing_setting(smoothing))),
    document$steps(list(
      paste0("A new value of $OUTER$: for $i = 1, \\ldots, P$, independently, draw $X_{i} \\sim p\\left(\\cdot \\mid OUTER\\right)$, and set $W_{i} = 1 / P$ and $\\hat{Z} = 1$. Then advance these particles, as below, to each of the targets, in order, that the particles of the sampler for $OUTER$ have been advanced to so far."),
      paste0("The value of the factor at target $t$, $", value, "$, is $\\hat{Z}$ if the particles have been advanced to it ($r = t$). If not, it is $\\hat{Z} \\sum_{i} W_{i} w_{i}$, with $", weights, "$", smooth, ". This draws no random numbers and changes nothing, so it can be found for any $", if (inside) "\\lambda" else "s", "$ while the next target is chosen."),
      Filter(Negate(is.null), c(list("To advance the particles to target $t$:"),
        paste0("Reweight: $", weights, "$, then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$", smooth, ". If $\\hat{Z} = 0$, it stays 0 and the particles are not advanced any more."),
        if (uses_particles(recipe)) "Adapt the moves to these weighted particles, as described with each move." else NULL,
        paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$."),
        list(c(list(paste0("Move each particle, independently, by $N$ iterations of the following MCMC, which has target $\\gamma_{t}$.", if (is.null(iterations$step)) "" else paste0(" ", iterations$step))), moves$sweep)))))),
    document$paragraph(paste0("When a particle $OUTER_{j}$ of the sampler outside is copied, in its resampling, so are these particles. ", sub("^It is", "At each target the value is", unbiased_text(run, list(adaptive = FALSE), smoothing, f)), ".")),
    if (!is.null(smoothing)) smoothing_section(inner, smoothing$above), moves$sections)
  c(inner_opening(k, w, x, z, f, terms, if (inside) c("; \\lambda", "", "^{\\lambda}") else c("; s", "; s", "")), inner_letters(body, z))
}

# the step that the sampler outside has for them, before its resampling
following_step <- function(w)
  if (length(w$following) > 0)
    paste0("Advance the inner particles of each $X_{i}$, for ", factor_list(w$following, w), ", to target $t$, as in ", if (length(w$following) == 1) "its section" else "their sections", ".")

# values of the parameters outside a factor, for the tree of a sampler inside it: those given for the run, or else a
# draw from the prior (which node holds what does not depend on them)
outer_values <- function(w)
{
  if (is.null(w$outer_values))
  {
    given = w$initial_values
    w$outer_values = if (length(given) > 0) given[[1]] else
      tryCatch(rate_prior_draws(path_sampling_prior_recipe(w$recipe), 1, 1, w$constants)[[1]], error = function(e) not_described("its tree is not known, as no values for the other parameters could be drawn from the prior"))
  }
  w$outer_values
}

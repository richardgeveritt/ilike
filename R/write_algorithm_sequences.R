# write_algorithm(): two sequences of targets of SMC() that do more than reweight:
# nested sampling, whose dropped particles are kept as a weighted sample, and a list
# of models, between which the particles jump. Written from NestedSamplingRecord and
# PathSamplingRecord's place in SMCMCMCMove::run_steps(), ModelJumpTransformation, and
# the powers and factors of jump_factors.cpp (src/).

# --- nested sampling ------------------------------------------------------------------

nested_sampling_plan <- function(run, sequence, choice, w)
{
  if (!identical(sequence$name, "nested_sampling"))
    return(NULL)
  refuse = function(why) stop("write_algorithm: ", why, ", so the run would stop.", call. = FALSE)
  if (run$weighting != "invariant")
    refuse(paste0("sequence = nested_sampling(...) is not available with weighting = ", run$weighting))
  if (!identical(as.character(run$estimator), "product"))
    refuse("nested sampling has its own estimate of the evidence, and takes no estimator = ...")
  if (!is.null(smoothing_plan(run$recipe)))
    not_described("Pareto smoothing of the weights, in nested sampling")
  kept = "\\hat{Z} \\, W_{i} \\, e^{\\ell\\left(X_{i}\\right)}"
  document = w$document
  w$result = paste0("The result is $\\log \\hat{E}$, an estimate of the log of the evidence $\\int p\\left(X\\right) e^{\\ell\\left(X\\right)} \\, dX$. The particles in $\\mathcal{S}$ with their weights $V$, divided by $\\hat{E}$, are a weighted sample from the posterior. With $V e^{\\left(\\beta - 1\\right) \\ell}$ in place of $V$, the same particles are one for the likelihood to the power $\\beta$, and the sum of these weights estimates its evidence (nested_sampling_weights). $\\hat{Z}$ is given too: it estimates the prior probability of the last level set.")
  if (w$latex)
    w$result = gsub("nested_sampling_weights", "nested\\_sampling\\_weights", w$result, fixed = TRUE)
  adapted = uses_particles(run$recipe)
  list(start = "Let $\\mathcal{S}$ be an empty set of weighted particles, and $\\hat{E} = 0$, the sum of the weights in it.",
       keep = paste0("Keep the particles that this target drops: put every $X_{i}$ with $W_{i} > 0$ and $\\ell\\left(X_{i}\\right) < b_{t}$ in $\\mathcal{S}$, with the weight $V = ", kept, "$, and add these weights to $\\hat{E}$. Let $R = \\sum_{i : \\ell\\left(X_{i}\\right) \\ge b_{t}} ", kept, "$. ($W_{i}$ and $\\hat{Z}$ are those before the next step.)"),
       end = paste0("At the end, put every $X_{i}$ with $W_{i} > 0$ in $\\mathcal{S}$, with the weight $V = ", kept, "$, and add these weights to $\\hat{E}$."),
       setting = if (isTRUE(run$unbiased)) "Two runs, for an estimate of the evidence from fixed levels (unbiased = TRUE), described below" else NULL,
       section = if (isTRUE(run$unbiased)) c(document$heading("The second run"),
         document$paragraph(paste0("The algorithm above is run twice. Let $b_{1}, \\ldots, b_{T}$ be the levels of the first run. The second run starts from new first particles, with other random numbers, and takes these levels as its targets, in order: no level is chosen from its own particles, and it ends at $b_{T}$ only. The rest is as above. The result is that of the second run; $\\log \\hat{E}$ of the first is given beside it.",
                                   if (adapted) " With the levels fixed the estimate $\\hat{E}$ would be unbiased if the moves were fixed too; here they are adapted to the particles that they move, so it is not exactly so."
                                   else " With the levels and the moves fixed, $\\hat{E}$ is an unbiased estimate of the evidence."))) else NULL)
}

# --- a sequence of models ---------------------------------------------------------------

# the parts of the text on one jump that the moves birth_death and rj share with the
# jumps between models: how it is made, and the two sides of its bridges, functions of
# a point z of the larger model
jump_parts <- function(type, s, w, k, new, x, xn, listed, pi, low = "n - 1", marginal = FALSE)
{
  document = w$document
  if (type == "birth_death")
  {
    own = if (length(s$variables) == 1) paste0("a new entry of $", x, "$") else paste0("a new entry of each of ", listed)
    ends = isTRUE(s$at_end)
    given = if (ends) "the other parameters and the earlier entries" else "the other parameters"
    term = paste0(pi(low, "z_{-j}"), " \\, p\\left(z_{j}\\right)")
    return(list(birth = paste0("draw $b$, ", own, ", from its distribution in the model given ", given, ". ",
                               if (ends) paste0("$", xn, "$ is $", x, "$ with $b$ after its first $", k, "$ entries.")
                               else paste0("Draw $j$ uniformly from $1, \\ldots, ", k, " + 1$. $", xn, "$ is $", x, "$ with $b$ put in as entry $j$, and the entries from the $j$th to the $", k, "$th moved up by one place.")),
                death = if (ends) paste0("$b$ is the last entry in the model, the $", k, "$th, and $", xn, "$ is $", x, "$ without it.")
                        else paste0("draw $j$ uniformly from $1, \\ldots, ", k, "$. $", xn, "$ is $", x, "$ without entry $j$, which is $b$, and with the later entries moved down by one place."),
                term = term,
                larger = pi("n", "z"), smaller = if (marginal) paste0("\\frac{1}{n} \\sum_{j = 1}^{n} ", term) else term,
                meaning = paste0("$z$ has $n$ entries, $z_{j}$ is entry $j$", if (ends) ", here the last," else "", " and $z_{-j}$ the others")))
  }
  q = function(u, x, from, to) paste0("q_{", from, ", ", to, "}\\left(", u, " \\mid ", x, "\\right)")
  jacobian = !is.null(s$log_jacobian)
  R = function(index) if (marginal) paste0(index, "_{r}") else index
  term = paste0(pi(low, R("y")), " \\, ", q(R("w"), R("y"), low, "n"), if (jacobian) paste0(" \\, \\left|J_{", low, ", n}\\left(", R("y"), ", ", R("w"), "\\right)\\right|^{-1}") else "")
  list(q = q, jacobian = jacobian,
       functions = c(paste0("Auxiliary variables $u \\sim ", q("\\cdot", x, k, new), "$ are drawn by ", function_text(s$auxiliary, w), "; $\\log ", q("u", x, k, new), "$ is the value of ", function_text(s$log_auxiliary, w), "."),
                     paste0("$\\left(", xn, ", u'\\right) = \\phi_{", k, ", ", new, "}\\left(", x, ", u\\right)$, by ", function_text(s$map, w), ". $u'$ are the auxiliary variables of the jump back."),
                     if (jacobian) paste0("$\\log \\left|J_{", k, ", ", new, "}\\left(", x, ", u\\right)\\right|$, the log of the absolute value of the determinant of the derivative of $\\phi_{", k, ", ", new, "}$, is the value of ", function_text(s$log_jacobian, w), ".")),
       notes = c(if (!jacobian) "The file gives no determinant for $\\phi$, so it is taken to be 1.",
                 if (s$check > 0) paste0("In the first ", if (s$check == 1) "jump" else paste(s$check, "jumps"), " the map of the jump back is applied to the result, and the run stops if that does not give back the start.")),
       term = term,
       larger = paste0(pi("n", "z"), " \\, ", q("v", "z", "n", low)),
       smaller = if (marginal) paste0("\\frac{1}{R} \\sum_{r = 0}^{R - 1} ", term) else term,
       meaning = if (marginal) paste0("$\\left(y_{r}, w_{r}\\right) = \\phi_{n, ", low, "}\\left(z, v_{r}\\right)$, with $v_{r}$ the $v$ whose variable ", document$code(s$route), " is $r$; $R$ is the value of ", function_text(s$routes, w), " at $z$")
                 else paste0("$\\left(y, w\\right) = \\phi_{n, ", low, "}\\left(z, v\\right)$, and $v$ is fixed"))
}

# sequence = models(k, [m1, ...], transform = ...): the sequence as describe_sequence()
# gives one, with the plan of its jumps
models_sequence <- function(run, w, schedule)
{
  document = w$document
  spec = run$recipe$tsmc
  s = spec$settings
  if (run$weighting != "invariant")
    stop("write_algorithm: sequence = models(...) is not available with weighting = ", run$weighting, ", so the run would stop.", call. = FALSE)
  if (!is.null(run$recipe$is_proposal))
    stop("write_algorithm: sequence = models(...) draws the first particles from the first model's prior, and takes no proposal, so the run would stop.", call. = FALSE)
  if (!identical(as.character(run$estimator), "product"))
    not_described("an estimate of the evidence by path sampling, over a sequence of models")
  if (length(run$recipe$subspaces) > 0)
    not_described("jumps between models, with an active subspace")
  target = w$target_factors
  # (those that the jump changes, which both models of a transition have, and the others)
  estimated = intersect(target, w$estimated_factors)
  both = intersect(estimated, as.integer(unlist(spec$factors)))
  carried = setdiff(estimated, both)
  extra = c(setdiff(names(spec), c("kind", "settings", "factors", "models", "log_prior", "variable", "simulate_prior", "routes")),
            setdiff(names(s), c("indicator", "maximum", "variables", "points", "simulate", "log", "gradient", "at_end", "auxiliary", "log_auxiliary", "map", "log_jacobian", "check",
                                "vjp", "gradient_log_auxiliary", "gradient_log_jacobian", "route", "routes")))
  if (length(extra) > 0)
    not_described(paste("the sequence of models has the setting", extra[1]))
  type = spec$kind
  models = as.numeric(spec$models)
  marginal = identical(spec$routes, "marginal")
  has_prior = !is.null(spec$log_prior)
  K = number_tex(length(models))
  k = symbol_of(s$indicator, w)
  symbols = vapply(s$variables, symbol_of, character(1), w = w)
  x = if (length(symbols) == 1) symbols[[1]] else "x"
  xn = paste0(x, "'")
  listed = paste0("$", symbols, "$", collapse = ", ")
  pi = function(k, x) paste0("\\pi\\left(", k, ", ", x, "\\right)")
  parts = jump_parts(type, s, w, k, "k'", x, xn, listed, pi, low = if (type == "birth_death") "n - 1" else "n_{0}", marginal = marginal)
  up = any(diff(models) > 0)
  down = any(diff(models) < 0)
  priors = target[vapply(w$factors[target], is_prior_factor, logical(1))]
  likelihoods = setdiff(target, priors)
  places = switch(min(length(models) - 1, 4), "$i = 1$", "$i = 1, 2$", "$i = 1, 2, 3$", paste0("$i = 1, \\ldots, ", number_tex(length(models) - 1), "$"))
  first = paste0("\\Pr\\left(", k, " = m_{1}\\right)")
  power = if (length(likelihoods) == 0) NULL else if (length(likelihoods) == 1) paste0(factor_product(likelihoods, w), "^{s_{t}}") else paste0("\\left(", factor_product(likelihoods, w), "\\right)^{s_{t}}")
  lines = c(paste0("\\gamma_{t}\\left(X\\right) &= ", if (has_prior) paste0("\\frac{", factor_product(priors, w), "}{", first, "}") else factor_product(priors, w), if (!is.null(power)) " \\, ", power, " && \\text{if } s_{t} \\le 1"),
            if (up) paste0("\\gamma_{t}\\left(X\\right) &= \\rho_{s_{t} - i}\\left(", x, "\\right) && \\text{if } i < s_{t} \\le i + 1", if (down) " \\text{ and } m_{i + 1} > m_{i}"),
            if (down) paste0("\\gamma_{t}\\left(X\\right) &= \\rho_{i + 1 - s_{t}}\\left(", x, "\\right) && \\text{if } i < s_{t} \\le i + 1", if (up) " \\text{ and } m_{i + 1} < m_{i}"),
            paste0("\\rho_{\\sigma}\\left(z\\right) &= \\left[", parts$larger, "\\right]^{\\sigma} \\left[", parts$smaller, "\\right]^{1 - \\sigma}"),
            paste0(pi(k, x), " &= ", factor_product(target, w)))
  extended = if (type == "rj") "$v$" else if (isTRUE(s$at_end)) NULL else "$j$"
  text = c(paste0("The number $s_{t}$ goes from $0$ to $", K, "$, through a list of models, given by the value of $", k, "$: $m_{1}, ", if (length(models) > 2) "\\ldots, ", "m_{", K, "}$ are $", paste(vapply(models, number_tex, character(1)), collapse = ", "), "$. ",
                  if (length(symbols) > 1) paste0("$x$ stands for ", listed, " together. ") else "",
                  "Up to $s_{t} = 1$ the model is $", k, " = m_{1}$, whose likelihood is annealed. Each interval from $i$ to $i + 1$, for ", places, ", is a transition from $m_{i}$ to $m_{i + 1}$, by a jump (below) and bridges between the two models."),
           paste0("In $\\rho_{\\sigma}$, $z$ is the value of $", x, "$ in the larger of the two models, with $n$ components, ", if (type == "rj") "and the smaller one has $n_{0}$; " else "", parts$meaning, ". ",
                  if (up) paste0("In a transition ", if (down) "to a larger model" else "", if (down) " " else "", "the particles are in the larger model from its start, so $n = ", k, " = m_{i + 1}$. ") else "",
                  if (down) paste0("In a transition ", if (up) "to a smaller model " else "", "the particles stay in the larger model until its end, so $n = ", k, " = m_{i}$. ") else "",
                  if (is.null(extended) || (marginal && (type == "birth_death"))) "" else paste0(extended, " is part of the particle: it is set by the jump, is not moved, and goes with the particle when it is resampled. ")),
           if (marginal) "The second bracket is an average over the ways of making the jump (routes = marginal)." else NULL,
           "The other parameters, which are not written, are the same on both sides.",
           if (length(estimated) > 0) paste0(" The ", if (length(estimated) == 1) "value" else "values", " of ", factor_list(estimated, w), " ", if (length(estimated) == 1) "is an estimate" else "are estimates", ", made from random numbers $\\omega$ that are part of the particle: a proposal of a move has an $\\omega$ of its own, which replaces the last if it is accepted."),
           if (length(both) > 0) paste0(" In $\\rho_{\\sigma}$ the larger model's estimate of ", factor_list(both, w), ", in $", pi("n", "z"), "$, is made from $\\omega$. The smaller model's, in ", if (marginal) "every term of the average" else paste0("$", pi(if (type == "birth_death") "n - 1" else "n_{0}", "y"), "$"),
             ", is made from a second set, $\\omega'$, that the particle has during a transition. Wherever $z$ moves, it is made again at the new $y$ from the same $\\omega'$: no move changes $\\omega'$, and it goes with the particle when that is resampled."))
  text = gsub(" +", " ", text)

  # the jump, and its place in the steps
  jump = c(document$heading("The jumps between models"),
           if (type == "birth_death")
             c(document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $k'$ gives the new entries $", xn, "$:")),
               document$items(c(if (up) paste0("A birth, $k' = ", k, " + 1$: ", parts$birth), if (down) paste0("A death, $k' = ", k, " - 1$: ", if (marginal) paste0("$", xn, "$ is $", x, "$ without one entry, the $j$th, and with the later entries moved down by one place. $j$ is drawn at the end of the transition, as the steps say.") else parts$death))),
               document$paragraph("$p\\left(b\\right)$ is the density of the distribution from which a birth draws $b$."))
           else
             c(document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $k'$ gives the new values $", xn, "$. It uses functions of the file, which read all the parameters, and $k'$ under the name ", document$code(paste0(s$indicator, "_proposed")), ":")),
               document$items(parts$functions), if (length(parts$notes) > 0) document$paragraph(parts$notes)))
  only = function(which, sentence) if ((which == "up") && down) paste0("If $m_{i + 1} > m_{i}$, ", sentence) else if ((which == "down") && up) paste0("If $m_{i + 1} < m_{i}$, ", sentence) else paste0(toupper(substr(sentence, 1, 1)), substring(sentence, 2))
  two = length(both) > 0
  up_numbers = if (two) paste0("$\\omega'$ is set to the $\\omega$ that the particle had, so that the smaller model keeps its estimate, and a new $\\omega$ is drawn for the larger model. ") else ""
  down_numbers = if (two) "$\\omega'$ is drawn, for the smaller model, and the particle keeps its $\\omega$. " else ""
  carry = if (length(carried) > 0) paste0("The estimate of ", factor_list(carried, w), ", which the jump does not change, is kept. ") else ""
  kept = if (type == "rj") ", and keep $v = u'$" else if (is.null(extended) || marginal) "" else ", and keep $j$"
  start = c("If $s_{t - 1} = i$, with ", sub("$i = ", if (length(models) == 2) "$i = " else "$i$ one of $", places, fixed = TRUE), ", a transition starts. Set $\\hat{Z}^{\\left(i\\right)} = \\hat{Z}$. ",
            if (up) paste0(only("up", paste0("make a jump from each particle, independently, to $k' = m_{i + 1}$, and set $\\left(", k, ", ", x, "\\right) \\leftarrow \\left(k', ", xn, "\\right)$", kept, ". ", up_numbers))),
            if (down) only("down", if (type == "rj") "draw $u$ for each particle, independently, for a jump to $k' = m_{i + 1}$, and keep $v = u$. The jump is not made yet. "
                                   else if (marginal) "nothing changes yet. "
                                   else if (isTRUE(s$at_end)) paste0("the entry that will be removed is the last, $j = ", k, "$. It is not removed yet. ")
                                   else paste0("draw $j$ for each particle, independently and uniformly from $1, \\ldots, ", k, "$: the entry that will be removed. It is not removed yet. ")),
            if (down && two) (if (up) paste0("In that case ", down_numbers) else down_numbers), carry,
            "No weight changes. In this step's weights $\\gamma_{t - 1}$ is the start of the transition, ", if (up) "$\\rho_{0}$", if (up && down) " or " else "", if (down) "$\\rho_{1}$", if (up && down) ", not the end of the one before" else "", ".")
  end = if (!down) NULL else
    paste0("If $s_{t} = i + 1$ is the end of a transition", if (up) " with $m_{i + 1} < m_{i}$" else "", ", make the jump for each particle: ",
           if (marginal) paste0("draw ", if (type == "rj") "$r$" else "$j$", " with probability proportional to its term in the average in $\\rho_{\\sigma}$, $", parts$term, "$ at $z = ", x, "$, then ") else "",
           if (type == "rj") paste0("set $\\left(", xn, ", u'\\right) = \\phi_{", k, ", k'}\\left(", x, ", ", if (marginal) "v_{r}" else "v", "\\right)$ with $k' = m_{i + 1}$") else paste0("remove entry $j$ of $", x, "$, which gives $", xn, "$"),
           ", and set $\\left(", k, ", ", x, "\\right) \\leftarrow \\left(m_{i + 1}, ", xn, "\\right)$. ", if (two) "The particle's $\\omega$ is now its $\\omega'$, so that its estimate is the one that the smaller model had in $\\rho_{\\sigma}$. " else "", "No weight changes.")
  w$result = paste0("The result is $\\log \\hat{Z}$, and the weighted particles $\\left(X_{i}, W_{i}\\right)$ at the last target, which are for the model $", k, " = m_{", K, "}$ (they are not moved after their last weighting). With $\\hat{Z}^{\\left(", K, "\\right)} = \\hat{Z}$, the estimates for the models are $\\log ",
                    if (has_prior) paste0("p\\left(\\text{data} \\mid ", k, " = m_{i}\\right) \\approx \\log \\hat{Z}^{\\left(i\\right)} + \\log ", first, " - \\log \\Pr\\left(", k, " = m_{i}\\right)$, and the posterior probabilities of the models in the list are proportional to $\\hat{Z}^{\\left(i\\right)}$. Here $\\Pr\\left(", k, "\\right)$ is the prior of $", k, "$, so $\\hat{Z}$ itself estimates $p\\left(\\text{data}, ", k, " = m_{", K, "}\\right) / ", first, "$.")
                    else paste0("p\\left(\\text{data} \\mid ", k, " = m_{i}\\right) \\approx \\log \\hat{Z}^{\\left(i\\right)}$."))
  list(name = "models", variable = spec$variable, letter = "s", lines = lines, text = text, schedule = schedule, several_powers = TRUE, start_differs = FALSE, objective = "likelihood", raised = likelihoods,
       jumps = list(section = jump, start = paste(start, collapse = ""), end = end,
                    first = list(step = paste0("Draw the parameters of $X_{i}$ from the prior given $", k, " = m_{1}$, and set $", k, "$ to $m_{1}$"), tex = paste0("p\\left(\\cdot \\mid ", k, " = m_{1}\\right)"), where = paste0("the prior density of the other parameters given $", k, " = m_{1}$; $", k, "$ is set to $m_{1}$"))))
}

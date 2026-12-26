# write_algorithm(): moves written as involutions, and the moves on parameters that take
# a latent variable along with them, annealed(proposal, bridges = K, kernel = g) and
# averaged(proposal, latent = z, points = M). Written from InvolutionStep, AnnealedLatentStep
# with make_jump_path()'s engine and BridgeLikelihoodEstimator, AveragedLatentStep with
# LatentCandidates, and AveragedPathStep (src/).

describe_involution <- function(entry, w, coins = integer(0))
{
  document = w$document
  s = entry$involution
  extra = setdiff(names(entry), c("involution", "mh_proposal", "mh_factor_index", "mh_cut_factor_index", "acceptance"))
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  known_settings(s, c("variables", "auxiliary", "log_auxiliary", "map", "log_jacobian", "check"), "involution")
  used = factor_numbers(entry, "mh_factor_index")
  if (is.null(used))
    used = setdiff(w$target_factors, factor_numbers(entry, "mh_cut_factor_index"))
  rule = acceptance_rule(entry)
  symbols = vapply(s$variables, symbol_of, character(1), w = w)
  x = if (length(symbols) == 1) symbols[[1]] else "u"
  y = paste0(x, "'")
  # (a letter for the auxiliary variables that is not the variable's own)
  v = if (x == "v") "a" else "v"
  jacobian = !is.null(s$log_jacobian)
  sentences = factors_sentence(entry, "mh", w, "$R$")
  if (length(intersect(used, w$estimated_factors)) > 0)
    sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.", "A proposed point has a new one, and the estimate at the current point is kept until a proposal is accepted.", sentences, fixed = TRUE)
  body = c(document$paragraph(paste0("A move written as an involution (Andrieu, Lee and Livingstone, 2020)", if (length(symbols) > 1) paste0(". $u$ stands for $", paste(symbols, collapse = "$, $"), "$ together") else "", ". It uses functions of the file, which read all the parameters:")),
           document$steps(list(paste0("Draw auxiliary variables $", v, " \\sim q\\left(\\cdot \\mid ", x, "\\right)$, by ", function_text(s$auxiliary, w), ". $\\log q\\left(", v, " \\mid ", x, "\\right)$ is the value of ", function_text(s$log_auxiliary, w), "."),
                               paste0("Set $\\left(", y, ", ", v, "'\\right) = \\phi\\left(", x, ", ", v, "\\right)$, by ", function_text(s$map, w), "."),
                               if (length(coins) > 0) paste0("Accept or reject $", y, "$ as described below. $", v, "'$ is not kept.") else paste0("With probability $\\alpha$, $", x, " \\leftarrow ", y, "$; otherwise $", x, "$ keeps its value. $", v, "'$ is not kept."))),
           document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")),
           document$display(c(paste0("R &= \\frac{", w$pi, bracketed(y), " \\, q\\left(", v, "' \\mid ", y, "\\right)}{", w$pi, bracketed(x), " \\, q\\left(", v, " \\mid ", x, "\\right)}", if (jacobian) paste0(" \\, \\left|J\\left(", x, ", ", v, "\\right)\\right|") else ""), if (length(coins) == 0) paste0("\\alpha &= ", rule$tex))),
           if (length(coins) > 0) coin_decision(coins, x, y, entry, w),
           document$paragraph(c(if (jacobian) paste0("$\\log \\left|J\\left(", x, ", ", v, "\\right)\\right|$, the log of the absolute value of the determinant of the derivative of $\\phi$, is the value of ", function_text(s$log_jacobian, w), ".") else "The file gives no determinant for the derivative of $\\phi$, so it is taken to be 1.",
                                paste0("$\\phi$ has to be its own inverse.", if (s$check > 0) paste0(" It is applied twice at the first ", if (s$check == 1) "use" else paste(s$check, "uses"), " of the move, and the run stops if that does not give back $\\left(", x, ", ", v, "\\right)$.") else ""))))
  list(title = paste0("$", paste(symbols, collapse = "$, $"), "$"), name = "involution", body = c(body, unlist(lapply(sentences, document$paragraph))))
}

# --- what annealed() and averaged() share: the ratio of a proposal of theta whose result is (theta', x') ------

latent_ratio_lines <- function(m, ratio, x, xn, rule, coins = integer(0))
{
  jacobian = if (m$x == m$own) "" else paste0(" \\, \\frac{\\left|\\det \\partial ", m$own, "' / \\partial ", m$y, "\\right|}{\\left|\\det \\partial ", m$own, " / \\partial ", m$x, "\\right|}")
  q = if (ratio == "symmetric") "" else paste0(" \\, \\frac{q\\left(", m$x, " \\mid ", m$y, ", ", xn, "\\right)}{q\\left(", m$y, " \\mid ", m$x, ", ", x, "\\right)}")
  c(paste0("R &= r", jacobian, q), if (length(coins) == 0) paste0("\\alpha &= ", rule$tex))
}
latent_ratio_notes <- function(m, ratio, x, xn, w)
  c(if (m$x != m$own) paste0("$", m$own, "$ and $", m$own, "'$ are the values on the model's scale that $", m$x, "$ and $", m$y, "$ stand for."),
    if (ratio != "symmetric") paste0("$q$ is the density of the proposal, which also depends on $", x, "$: the one for the way back is found with $", xn, "$."))
# the factors in the ratios, in place of factors_sentence(): theta and the latent variable both move
latent_factor_notes <- function(entry, prefix, m, w)
{
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  if (is.null(used))
    used = w$target_factors
  others = length(setdiff(w$target_factors, used)) > 0
  if (is.null(entry$averaged) || !is.null(entry$averaged$path_factor))
    return(if (others) paste0("In $r$ only ", factor_list(used, w), " ", if (length(used) == 1) "is" else "are", " evaluated for the change of $", m$own, "$: the others are taken not to depend on it, so that they cancel."))
  latent = as.integer(entry$averaged$latent_factors)
  c(if (others) paste0("In $", w$pi, bracketed(paste0(m$own, "', ", variables_tex(entry$averaged$variable, w))), " / ", w$pi, bracketed(paste0(m$own, ", ", variables_tex(entry$averaged$variable, w))), "$ only ", factor_list(used, w), " ", if (length(used) == 1) "is" else "are", " evaluated: the others are taken not to depend on $", m$own, "$."),
    if (length(setdiff(w$target_factors, latent)) > 0) paste0("In $\\omega_{j}$ only ", factor_list(latent, w), " ", if (length(latent) == 1) "is" else "are", " evaluated: the others do not depend on $", variables_tex(entry$averaged$variable, w), "$."))
}
check_latent_move <- function(entry, m, ratio, w)
{
  if (!(ratio %in% c("symmetric", "density")) || !is.null(m$batch))
    not_described(paste("this acceptance step with", m$type))
  if (any(grepl("cut_factor_index", names(entry), fixed = TRUE)))
    not_described("factors are cut from it")
}

annealed_text <- function(entry, m, w, ratio, rule)
{
  document = w$document
  s = entry$annealed
  known_settings(s, c("bridges", "sweeps", "schedule", "geometric", "inner", "kernel"), "annealed")
  check_latent_move(entry, m, ratio, w)
  estimated = w$estimated_factors
  hats = factor_list(estimated, w)
  one = length(estimated) == 1
  estimates = if (length(estimated) > 0) document$paragraph(paste0("The ", if (one) "value" else "values", " of ", hats, " ", if (one) "is an estimate" else "are estimates", ", made from random numbers $\\omega$ that belong to the current point. ",
    if (s$bridges == 0) paste0("The estimate at $", m$own, "'$ is made from the same $\\omega$, which stays whatever is decided.")
    else paste0("Along the way they stay with $", "XI", "'$: where only $", m$own, "$ is changed, as from $\\rho_{k - 1}$ to $\\rho_{k}$, the estimate is made again from the same $\\omega$. A proposal for $", "XI", "'$ in the moves between has an $\\omega$ of its own, if a factor that it changes is estimated, and it replaces the last one if the proposal is accepted. The $\\omega$ at the end belongs to $\\left(", m$own, "', ", "XI", "'\\right)$, and the current point keeps its own if the move is rejected."), " The move does not make a new $\\omega$ in any other way: other moves have to, or the chain stays with the estimate that one $\\omega$ gives."))
  K = s$bridges
  order = w$recipe$order_of_mcmc
  moved = character(0)
  for (j in s$kernel + 1)
  {
    e = w$recipe[[move_kinds[order[j]]]][[sum(order[seq_len(j)] == order[j])]]
    node = e[[move_kinds[order[j]]]]
    particle = intersect(particle_moves, names(e))
    if (length(particle) > 0)
    {
      moved = union(moved, variable_names(gsub(",", ";", e[[particle[1]]]$variable, fixed = TRUE)))
      next
    }
    if (is.null(e$m_elements) && !is.list(node))
      not_described("its kernel is a function, so what it moves is not known")
    moved = union(moved, if (!is.null(e$m_elements)) e$m_elements$variable else variable_names(node$variables))
  }
  symbols = vapply(moved, symbol_of, character(1), w = w)
  latent = if (length(symbols) == 1) symbols[[1]] else "\\xi"
  if (length(symbols) == 0)
    latent = "\\xi"
  new = paste0(latent, "'")
  own = m$own
  ownn = paste0(own, "'")
  pi = function(b, x) paste0(w$pi, bracketed(paste0(b, ", ", x)))
  accept = c(document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")), document$display(latent_ratio_lines(m, ratio, latent, new, rule)),
             document$paragraph(c(paste0("With probability $\\alpha$, $\\left(", m$x, ", ", latent, "\\right) \\leftarrow \\left(", m$y, ", ", new, "\\right)$; otherwise nothing changes."), latent_ratio_notes(m, ratio, latent, new, w))))
  if (K == 0)
    return(c(document$paragraph(paste0("An annealed move without bridges: $r = ", w$pi, bracketed(ownn), " / ", w$pi, bracketed(own), "$, and the other parameters, $", latent, "$, do not change ($", new, " = ", latent, "$).")), estimates, accept))
  if (!is.null(estimates))
    estimates = gsub("XI", latent, estimates, fixed = TRUE)
  t = if (is.null(s$schedule)) paste0("t_{k} = k / ", K + 1) else paste0("t_{0}, \\ldots, t_{", K + 1, "} = ", paste(vapply(s$schedule, number_tex, character(1)), collapse = ", "))
  bridges_in_sequence(w)
  geometric = isTRUE(s$geometric)
  rho = if (geometric) paste0(pi(own, latent), "^{1 - t_{k}} \\, ", pi(ownn, latent), "^{t_{k}}") else pi(paste0(own, " + t_{k} \\left(", ownn, " - ", own, "\\right)"), latent)
  c(document$paragraph(paste0("The proposal is annealed (Karagiannis and Andrieu, 2013): $", latent, "$ ", if (length(symbols) > 1) paste0("(which stands for $", paste(symbols, collapse = "$, $"), "$ together) ") else "", "moves with it, through $", K, "$ ", if (K == 1) "bridge" else "bridges", " between the targets at $", own, "$ and at $", ownn, "$:")),
    document$display(paste0("\\rho_{k}\\left(", latent, "\\right) &= ", rho, ", && ", t)),
    document$steps(list(paste0("Set $r = 1$ and $", new, " = ", latent, "$."),
                        list(paste0("For $k = ", if (K + 1 <= 2) paste(seq_len(K + 1), collapse = ", ") else paste0("1, \\ldots, ", K + 1), "$:"), paste0("$r \\leftarrow r \\, \\rho_{k}\\left(", new, "\\right) / \\rho_{k - 1}\\left(", new, "\\right)$."),
                             paste0("If $k < ", K + 1, "$, move $", new, "$ by ", if (s$sweeps == 1) "one use" else paste(s$sweeps, "uses"), " of ", kernel_sweep(s$kernel + 1, w), ", with $\\rho_{k}$ as the target.")))), estimates, accept)
}

averaged_text <- function(entry, m, w, ratio, rule, coins = integer(0))
{
  document = w$document
  s = entry$averaged
  known_settings(s, c("variable", "points", "refresh", "midpoint", "latent_factors", "own_log", "simulate", "path_factor", "paths"), "averaged")
  check_latent_move(entry, m, ratio, w)
  estimated = w$estimated_factors
  # (an estimated factor cannot read the latent variable: LatentCandidates refuses it)
  used = factor_numbers(entry, sub("_proposal", "_factor_index", m$kind))
  own_estimates = intersect(estimated, if (is.null(used)) w$target_factors else used)
  estimates = if (length(own_estimates) > 0) document$paragraph(paste0("The ", if (length(own_estimates) == 1) "value" else "values", " of ", factor_list(own_estimates, w), " ", if (length(own_estimates) == 1) "is an estimate" else "are estimates", ". A new one is made at $", m$own, "'$, with random numbers of its own, and is kept if the move is accepted; the one at the current $", m$own, "$ is kept until then. They cancel everywhere else, because they do not depend on $", variables_tex(s$variable, w), "$."))
  z = variables_tex(s$variable, w)
  zn = paste0(z, "'")
  own = m$own
  ownn = paste0(own, "'")
  middle = isTRUE(s$midpoint)
  accept = function(kept) c(document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")), document$display(latent_ratio_lines(m, ratio, z, zn, rule, coins)), if (length(coins) > 0) coin_decision(coins, paste0("\\left(", m$x, ", ", z, "\\right)"), paste0("\\left(", m$y, ", ", zn, "\\right)"), entry, w, FALSE),
                            document$paragraph(c(paste0(if (length(coins) > 0) "If the proposal is accepted, $\\left(" else "With probability $\\alpha$, $\\left(", m$x, ", ", z, "\\right) \\leftarrow \\left(", m$y, ", ", zn, "\\right)$. Otherwise $", m$x, "$ keeps its value", kept), latent_ratio_notes(m, ratio, z, zn, w),
                                                 paste0("If $", w$pi, bracketed(paste0(ownn, ", ", z)), " = 0$, the proposal is rejected at once and nothing changes."))))
  if (is.null(s$path_factor))
  {
    M = s$points
    given = !is.null(function_name_of(s$simulate)) && grepl("_q_", function_name_of(s$simulate), fixed = TRUE)
    f = function(b, v) paste0("\\omega_{j}\\left(", v, " \\mid ", b, "\\right)")
    total = function(b) paste0("\\sum_{i} ", f(b, "v_{j, i}"))
    mid = paste0("\\bar{", own, "}")
    body = c(document$paragraph(paste0("The proposal is averaged over candidates for each element of $", z, "$ (Andrieu, Yildirim, Doucet and Chopin, 2021), and $", z, "$ moves with it.")),
             document$steps(list(paste0("With probability $\\frac{1}{2}$ let $c = 1$ and $\\psi = ", ownn, "$; otherwise let $c = 2$ and $\\psi = ", own, "$."),
                                 paste0("For each element $j$ of $", z, "$, independently: let $v_{j, 1} = ", z, "_{j}$, and draw $v_{j, 2}", if (M > 3) ", \\ldots" else "", if (M > 2) paste0(", v_{j, ", M, "}") else "", "$ independently from $h_{j}\\left(\\cdot \\mid \\psi\\right)$, ",
                                        if (given) paste0("the distribution that the file gives for this move, with $", own, " = \\psi$.") else paste0("the distribution of $", z, "_{j}$ in the model given the other parameters, with $", own, " = \\psi$.")))),
             document$paragraph("Each candidate is weighed by"),
             document$display(paste0(f("\\vartheta", "v"), " &= \\frac{", w$pi, bracketed(paste0("\\vartheta, ", z, "^{j \\to v}")), "}{", w$pi, bracketed(paste0("\\vartheta, ", z)), "} \\, \\frac{h_{j}\\left(", z, "_{j} \\mid \\psi\\right)}{h_{j}\\left(v \\mid \\psi\\right)}")),
             document$paragraph(paste0("where $", z, "^{j \\to v}$ is $", z, "$ with its element $j$ set to $v$. Then the new values are chosen, for each $j$ independently, and the ratio is found:")))
    if (!middle)
      body = c(body, document$display(c(paste0("\\Pr\\left(", zn, "_{j} = v_{j, i}\\right) &\\propto ", f(ownn, "v_{j, i}")), paste0("r &= \\frac{", w$pi, bracketed(paste0(ownn, ", ", z)), "}{", w$pi, bracketed(paste0(own, ", ", z)), "} \\prod_{j} \\frac{", total(ownn), "}{", total(own), "}"))))
    else
      body = c(body, document$display(c(paste0("\\Pr\\left(", zn, "_{j} = v_{j, i}\\right) &\\propto ", f(ownn, "v_{j, i}"), " && \\text{if } c = 1"), paste0("\\Pr\\left(", zn, "_{j} = v_{j, i}\\right) &\\propto ", f(mid, "v_{j, i}"), " && \\text{if } c = 2"),
                                        paste0("r &= \\frac{", w$pi, bracketed(paste0(ownn, ", ", z)), "}{", w$pi, bracketed(paste0(own, ", ", z)), "} \\prod_{j} \\frac{", total(ownn), "}{", total(mid), "} && \\text{if } c = 1"),
                                        paste0("r &= \\frac{", w$pi, bracketed(paste0(ownn, ", ", z)), "}{", w$pi, bracketed(paste0(own, ", ", z)), "} \\prod_{j} \\frac{", total(mid), "}{", total(own), "} \\, \\frac{", f(ownn, paste0(zn, "_{j}")), "}{", f(mid, paste0(zn, "_{j}")), "} && \\text{if } c = 2"))),
               document$paragraph(paste0("Here $", mid, " = \\left(", own, " + ", ownn, "\\right) / 2$. If $", w$pi, bracketed(paste0(mid, ", ", z)), " = 0$ the proposal is rejected and nothing changes.")))
    return(c(body, estimates, accept(if (isTRUE(s$refresh)) paste0(", and each $", z, "_{j}$ is set to one of its candidates, $v_{j, i}$ with probability proportional to $", f(own, "v_{j, i}"), "$.") else paste0(", and so does $", z, "$."))))
  }

  # the latent variable is the path of a state-space model
  if (w$smc)
    not_described("it is averaged over the paths of a filter, inside SMC")
  f = particle_factor(s$path_factor, w)
  filter = particle_factor_filter(f, w, s$points)
  if (any(grepl("^Look-ahead", filter$parts$settings)))
    not_described("its filter has a look-ahead")
  needs_density(filter, "averaging over the paths")
  path_filter_section(f, w, filter)
  g = function(b, x) paste0(factor_symbol(w$factor_names[s$path_factor]), bracketed(paste0(b, ", ", x)))
  at = if (middle) paste0("\\bar{", own, "}") else "\\psi"
  N = if (is.null(s$paths)) 0 else s$paths
  frac = function(top, bottom) paste0("\\frac{", top, "}{", bottom, "}")
  refresh = isTRUE(s$refresh)
  start = if (middle) paste0("With probability $\\frac{1}{2}$ let $c = 1$; otherwise let $c = 2$. Let $", at, " = \\left(", own, " + ", ownn, "\\right) / 2$.")
          else paste0("With probability $\\frac{1}{2}$ let $c = 1$ and $\\psi = ", own, "$; otherwise let $c = 2$ and $\\psi = ", ownn, "$.")
  run = paste0("Run the particle filter for $", z, "$ (described below) with $P = ", number_tex(s$points), "$ particles, and with $", at, "$ as the value of $", own, "$. Particle 1 is held to the current $", z, "$: once the particles of step $t$ are drawn, $X_{1}$ is set to $", z, "_{t}$.")
  resample = paste0("Where the filter resamples, use this in place of its scheme. $A_{1} = 1$, and the others are drawn given that: ", conditional_scheme_text(scheme_of(f$node$model)))
  back = path_draw("\\tilde{x}", TRUE)
  law = list(paste0("Let $b$ be the distribution of a path $\\tilde{x}$ drawn from this run by backward sampling, with $", at, "$ in the transition density:"), back[1], back[2], sub("Set $\\tilde{x} \\leftarrow", "Set $\\tilde{x} =", back[3], fixed = TRUE))
  first = paste0(frac(paste0(w$pi, bracketed(paste0(ownn, ", ", z))), paste0(w$pi, bracketed(paste0(own, ", ", z)))), " \\, ")
  up = function(x) frac(g(ownn, x), g(at, x))
  down = function(x) frac(g(own, x), g(at, x))
  if (N == 0)
  {
    lines = c(paste0("r &= ", first, frac(g(at, z), g(ownn, z)), " \\, \\sum_{\\tilde{x}} b\\left(\\tilde{x}\\right) ", up("\\tilde{x}"), " && \\text{if } c = 1"),
              paste0("r &= ", first, frac(g(own, z), g(ownn, z)), if (middle) paste0(" \\, ", up(zn)) else "", " \\, \\left[\\sum_{\\tilde{x}} b\\left(\\tilde{x}\\right) ", down("\\tilde{x}"), "\\right]^{-1} && \\text{if } c = 2"))
    choose = list(paste0("If $c = 1$, set $", zn, "$ to a path $\\tilde{x}$ with probability proportional to $b\\left(\\tilde{x}\\right) ", g(ownn, "\\tilde{x}"), " / ", g(at, "\\tilde{x}"), "$. If $c = 2$, draw $", zn, "$ from $b$."))
    note = "The sums are over all the paths that take one particle of the run at each step, and are found exactly."
  }
  else
  {
    mean = function(term) paste0("\\frac{1}{", N, "} \\sum_{i = 1}^{", N, "} ", term)
    lines = c(paste0("r &= ", first, frac(g(at, z), g(ownn, z)), " \\, ", mean(up("x_{i}")), " && \\text{if } c = 1"),
              paste0("r &= ", first, frac(g(own, z), g(ownn, z)), if (middle) paste0(" \\, ", up(zn)) else "", " \\, \\left[", mean(down("x_{i}")), "\\right]^{-1} && \\text{if } c = 2"))
    choose = list(paste0("Draw $", listed_tex("x", N), "$ independently from $b$."),
                  paste0("If $c = 1$: ", if (refresh) paste0("choose $j$ uniformly from $", if (N == 2) "1, 2" else paste0("1, \\ldots, ", N), "$, let $\\hat{x} = x_{j}$, and then put the current $", z, "$ in the place of $x_{j}$. Then set") else "set", " $", zn, "$ to one of the $x_{i}$, with probability proportional to $", g(ownn, "x_{i}"), " / ", g(at, "x_{i}"), "$."),
                  paste0("If $c = 2$: choose $j$ uniformly from $", if (N == 2) "1, 2" else paste0("1, \\ldots, ", N), "$, set $", zn, " = x_{j}$, and then put the current $", z, "$ in the place of $x_{j}$."))
    note = NULL
  }
  c(document$paragraph(paste0("The proposal is averaged over paths of a particle filter (Andrieu, Yildirim, Doucet and Chopin, 2021), and $", z, "$ moves with it.")),
    document$steps(c(list(start, run, resample, law), choose)), document$paragraph(kept_particles),
    document$paragraph("The ratio is"), document$display(lines), document$paragraph(c(paste0("where $", g("\\vartheta", "x"), "$ is the factor ", f$symbol, " at $", own, " = \\vartheta$ and $", z, " = x$."), note)), estimates,
    accept(if (!refresh) paste0(", and so does $", z, "$.") else if (N == 0) paste0(". Then, if $c = 1$, $", z, "$ is drawn from $b$ (from the same run); if $c = 2$ it keeps its value.") else paste0(". Then, if $c = 1$, $", z, " \\leftarrow \\hat{x}$; if $c = 2$ it keeps its value.")))
}

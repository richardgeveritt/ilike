# write_algorithm(): the moves that change the number of components, birth_death and
# rj, with the averages of points = N and the paths of bridges = K; and what a model
# indicator means for the variables whose loops run to it. Written from
# DimensionJumpProposalKernel, InvolutionStep::draw_state(), BirthDeathFunctions,
# EstimatedRatio::averaged_state_log_term(), make_jump_path() with the factors of
# jump_factors.cpp, and ProposalKernel::keep_inactive() (src/).

jump_moves <- c("birth_death", "rj")

# the variables that are stored with more entries than the model has, in the target's section
padded_note <- function(w)
{
  variables = w$recipe$padded_variables
  indicators = w$recipe$padded_indicators
  if (length(variables) == 0)
    return(character(0))
  w$document$paragraph(vapply(unique(indicators), function(k)
  {
    own = vapply(variables[indicators == k], symbol_of, character(1), w = w)
    symbol = symbol_of(k, w)
    paste0("The number of entries of ", paste0("$", own, "$", collapse = ", "), " in the model is set by $", symbol, "$. ", if (length(own) == 1) "It is" else "They are",
           " stored with as many as the largest value of $", symbol, "$ needs. The entries after the first $", symbol, "$ are not in $", w$pi, "$: they are kept, and play no part.")
  }, character(1)))
}

# the entries of a variable that a move changes, when an indicator sets their number
# (set_active_indicator() of the kernels and moves; the others move every entry)
moves_active_entries <- c("norm_rw", "mvnorm_rw", "langevin", "pcn", "hmc", "nuts", "hug", "hop", "pcn_mala", "adaptive_langevin", "sghmc", "sgd", "adam", "newton", "lbfgs", "bouncy", "zig_zag", "bps", "boomerang", "local_bps")
active_note <- function(node, m, w, adapted = FALSE)
{
  if (is.null(node$active_indicator))
    return(NULL)
  k = symbol_of(node$active_indicator, w)
  entries = paste0("those in its first $", k, "$ ", if (node$active_dimension == 0) "rows (elements, for a vector)" else "columns")
  if (!(node$type %in% moves_active_entries))
    return(paste0("The entries of $", m$x, "$ that are in the model are ", entries, ". The move changes the others too: they play no part, as $", m$target, "$ does not depend on them."))
  paste0("Only the entries of $", m$x, "$ that are in the model move, ", entries, ". In this section $", m$x, "$ and $", m$y,
         "$ stand for these entries, and a vector or matrix given below for its part that belongs to them. The other entries keep their values.",
         if (adapted) paste0(" The adaptation described below is for the whole of $", m$x, "$: there every vector and matrix has all the entries, and those that are not in the model count with the values that they keep.") else "")
}

# the moves of a kernel used inside another move, as one use of a scan that is reversible
kernel_sweep <- function(moves, w)
{
  # (SymmetricScanMCMC: one move that is reversible as a whole is made once)
  scan = function(k)
  {
    order = w$recipe$order_of_mcmc
    e = w$recipe[[move_kinds[order[k]]]][[sum(order[seq_len(k)] == order[k])]]
    !is.null(e$m_elements) && (length(e$m_elements$rows) > 1)
  }
  if (any(vapply(moves, function(k) w$recipe$order_of_mcmc[k] == 4, logical(1))))
    not_described("its kernel has an unadjusted move")
  if (length(moves) == 0) NULL else
    if ((length(moves) == 1) && !scan(moves)) paste0("move ", moves) else if (length(moves) == 1) paste0("move ", moves, " on its elements in order, and then in the reverse order") else paste0("moves ", paste(moves, collapse = ", "), " in this order, and then in the reverse order")
}

# the bridges of annealed(), birth_death(), rj() and conditional_smc() are a run of a sampler of their own. Inside SMC
# its targets are made from gamma_t, for the sequences that it can follow; the others are refused (refuse_held_sequence())
bridges_in_sequence <- function(w)
{
  if (!w$smc || is.null(w$sequence))
    return(invisible(NULL))
  why = if (!(w$sequence$name %in% c("annealing", "tempering", "parameter"))) paste0("sequence = ", w$sequence$name, "(...)")
        else if (isTRUE(w$sequence$from_proposal)) "an annealing that starts from an importance proposal"
        else if (w$sequence$objective != "likelihood") paste0("annealing(..., objective = ", w$sequence$objective, ")")
  if (!is.null(why))
    stop("write_algorithm: a move with bridges is not available with ", why, ", so the run would stop.", call. = FALSE)
}

describe_jump <- function(entry, kind, w)
{
  document = w$document
  type = intersect(jump_moves, names(entry))
  s = entry[[type]]
  extra = setdiff(names(entry), c(kind, paste0("mh_", c("factor_index", "cut_factor_index")), type, "path", "acceptance"))
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  extra = setdiff(names(s), c("indicator", "maximum", "variables", "points", "simulate", "log", "gradient", "shared_streams", "at_end", "auxiliary", "log_auxiliary", "map", "log_jacobian", "check",
                              "vjp", "gradient_log_auxiliary", "gradient_log_jacobian"))
  if (length(extra) > 0)
    not_described(paste(type, "has the setting", extra[1]))
  used = factor_numbers(entry, "mh_factor_index")
  if (is.null(used))
    used = w$target_factors
  if (length(intersect(used, factor_numbers(entry, "mh_cut_factor_index"))) > 0)
    not_described("factors are cut from it")
  estimated = intersect(used, w$estimated_factors)
  a = bound_arguments(entry[[kind]], kind, w$constants)
  lowest = argument(a, "minimum")
  highest = argument(a, "maximum")
  unused_arguments(a)
  rule = acceptance_rule(entry)

  k = symbol_of(s$indicator, w)
  symbols = vapply(s$variables, symbol_of, character(1), w = w)
  x = if (length(symbols) == 1) symbols[[1]] else "x"
  listed = paste0("$", symbols, "$", collapse = ", ")
  pi = function(k, x) paste0(w$pi, bracketed(paste0(k, ", ", x)))
  new = paste0(k, "'")
  xn = paste0(x, "'")
  N = s$points
  path = entry$path
  K = if (is.null(path)) 0 else path$bridges
  if (K > 0)
  {
    bridges_in_sequence(w)
    if (length(estimated) > 0)
    {
      if (!is.null(s$shared_streams))
        stop("write_algorithm: streams = shared is for jumps without bridges, so the run would stop.", call. = FALSE)
      if (length(setdiff(intersect(w$target_factors, w$estimated_factors), estimated)) > 0)
        not_described("it has bridges, and a factor that it does not change is an estimate")
    }
    order = w$recipe$order_of_mcmc
    also = character(0)
    for (j in path$kernel + 1)
    {
      e = w$recipe[[move_kinds[order[j]]]][[sum(order[seq_len(j)] == order[j])]]
      moved = if (!is.null(e$m_elements)) e$m_elements$variable else if (is.list(e[[move_kinds[order[j]]]])) variable_names(e[[move_kinds[order[j]]]]$variables) else NA
      if (anyNA(moved))
        not_described("the kernel of its bridges is a function, so what it moves is not known")
      also = union(also, setdiff(moved, s$variables))
    }
  }

  # the number of components
  body = c(document$paragraph(paste0("A reversible jump (Green, 1995) that changes $", k, "$, the number of components, by one", if (length(symbols) > 1) paste0(". $x$ stands for ", listed, " together") else "", ".")),
           document$paragraph("The new number is proposed first:"),
           document$display(c(paste0(new, " &= \\begin{cases} ", k, " + 1 & \\text{if } ", k, " = ", number_tex(lowest), " \\\\ ", k, " - 1 & \\text{if } ", k, " = ", number_tex(highest),
                                     " \\\\ ", k, " \\pm 1, \\text{ each with probability } \\tfrac{1}{2} & \\text{otherwise} \\end{cases}"))))
  h = paste0("h\\left(", new, " \\mid ", k, "\\right)")
  back = paste0("h\\left(", k, " \\mid ", new, "\\right)")

  # one jump: how the new values are made, and the number r
  parts = jump_parts(type, s, w, k, new, x, xn, listed, pi)
  if (type == "birth_death")
  {
    p = "p\\left(b\\right)"
    ends = isTRUE(s$at_end)
    body = c(body, document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $", new, "$ gives the new entries $", xn, "$ and a number $r$:")),
             document$items(c(paste0("A birth, $", new, " = ", k, " + 1$: ", parts$birth), paste0("A death, $", new, " = ", k, " - 1$: ", parts$death))))
    if (K == 0)
      body = c(body, document$display(c(paste0("r &= \\frac{", pi(new, xn), "}{", pi(k, x), " \\, ", p, "} && \\text{for a birth}"), paste0("r &= \\frac{", pi(new, xn), " \\, ", p, "}{", pi(k, x), "} && \\text{for a death}"))))
    body = c(body, document$paragraph(paste0("$", p, "$ is the density of the distribution from which a birth draws $b$.", if (ends) "" else " (The probabilities of the places $j$ are the same for a birth and for the death that undoes it, and cancel.)")))
    begins = paste0("For a birth, $n = ", new, "$, $z$ starts from the $", xn, "$ above, and $s_{m} = m / ", K + 1, "$. For a death, $n = ", k, "$, $z$ starts from $", x, "$, and $s_{m} = 1 - m / ", K + 1, "$.")
    ends_text = paste0("For a birth $", xn, "$ is the last $z$, and for a death it is $z_{-j}$ of the last $z$.")
  }
  else
  {
    q = parts$q
    jacobian = parts$jacobian
    body = c(body, document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $", new, "$ gives the new values $", xn, "$ and a number $r$. It uses functions of the file, which read all the parameters, and $", new, "$ under the name ", document$code(paste0(s$indicator, "_proposed")), ":")),
             document$items(parts$functions))
    if (K == 0)
      body = c(body, document$display(paste0("r &= \\frac{", pi(new, xn), " \\, ", q("u'", xn, new, k), "}{", pi(k, x), " \\, ", q("u", x, k, new), "}", if (jacobian) paste0(" \\, \\left|J_{", k, ", ", new, "}\\left(", x, ", u\\right)\\right|"))))
    body = c(body, if (length(parts$notes) > 0) document$paragraph(parts$notes))
    begins = paste0("For a jump up, $n = ", new, "$, $z$ and $v$ start from the $", xn, "$ and $u'$ above, and $s_{m} = m / ", K + 1, "$. For a jump down, $n = ", k, "$, $z$ and $v$ start from $", x, "$ and $u$, and $s_{m} = 1 - m / ", K + 1, "$.")
    ends_text = paste0("For a jump up $", xn, "$ is the last $z$, and for a jump down it is the $y$ of the last $z$.")
  }
  if (K > 0)
  {
    levels = K + 1
    sweep = kernel_sweep(path$kernel + 1, w)
    body = c(body, document$paragraph(paste0("The jump is annealed (Karagiannis and Andrieu, 2013), with $", number_tex(K), "$ ", if (K == 1) "bridge" else "bridges", ". A point $z$ of the larger of the two models, which has $n$ components, is moved between the targets")),
             document$display(paste0("\\rho_{s}\\left(z\\right) &= \\left[", parts$larger, "\\right]^{s} \\left[", parts$smaller, "\\right]^{1 - s}")),
             document$paragraph(paste0("where ", parts$meaning, ". ", begins, " Then:")),
             document$steps(list(list(paste0("Set $r = 1$. For $m = 1, \\ldots, ", levels, "$:"), "$r \\leftarrow r \\, \\rho_{s_{m}}\\left(z\\right) / \\rho_{s_{m - 1}}\\left(z\\right)$.",
                                           paste0("If $m < ", levels, "$, move $z$ by ", if (path$sweeps == 1) "one use" else paste(path$sweeps, "uses"), " of ", sweep, ", with $\\rho_{s_{m}}$ as the target.")), ends_text)),
             if (length(estimated) > 0) c(
               document$paragraph(paste0("The values of ", factor_list(estimated, w), " are estimates, and the random numbers behind them are part of the state. In $\\rho_{s}$:")),
               document$items(c(
                 paste0("The part for the larger model has an estimate made at $z$. ", if (type == "birth_death") "For a birth" else "For a jump up", " the first one is new, made at the $", xn, "$ above with new random numbers; ", if (type == "birth_death") "for a death" else "for a jump down", " it is the one kept with the current point. A move of $z$ makes a new one at the point that it proposes, with new random numbers, and the two are accepted or rejected together."),
                 paste0("The part for the smaller model has an estimate made again at every $z$, always with the same random numbers: ", if (type == "birth_death") "for a birth" else "for a jump up", " those behind the estimate at the current point, and ", if (type == "birth_death") "for a death" else "for a jump down", " new ones, drawn once for the jump."))),
               document$paragraph(paste0("The estimate that goes with the result $", xn, "$ is the last one of the model that the jump goes to."))),
             if (length(also) > 0) document$paragraph(paste0("These moves also change ", paste0("$", vapply(also, symbol_of, character(1), w = w), "$", collapse = ", "), ": every density above is taken at the latest value, and is part of the jump's result, with its last value.", if (N > 1) " So a jump back, below, starts from the value that the first jump ended with.")))
  }

  # the decision
  accept = c(document$display(c(paste0("R &= ", if (N == 1) "r" else "\\bar{r}", " \\, \\frac{", back, "}{", h, "}"), paste0("\\alpha &= ", rule$tex))),
             document$paragraph(paste0("Here $", h, "$ is the probability with which $", new, "$ is proposed from $", k, "$: $1$ at the ends and $\\frac{1}{2}$ elsewhere.")))
  take = function(state) paste0("With probability $\\alpha$, $\\left(", k, ", ", x, "\\right) \\leftarrow \\left(", new, ", ", state, "\\right)$; otherwise nothing changes.")
  if (N == 1)
    body = c(body, document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")), accept, document$paragraph(take(xn)))
  else
  {
    forward = list(paste0("Make $", N, "$ independent jumps from $\\left(", k, ", ", x, "\\right)$ to $", new, "$, with results $x_{i}$ and $r_{i}$."), paste0("Set $", xn, "$ to one of them, $x_{i}$ with probability proportional to $r_{i}$, and $\\bar{r} = \\frac{1}{", N, "} \\sum_{i} r_{i}$."))
    backward = list(paste0("Make one jump from $\\left(", k, ", ", x, "\\right)$ to $", new, "$, with result $", xn, "$ and $r_{1}$."),
                    paste0("Make $", N - 1, if (N == 2) "$ more jump" else "$ independent jumps", " from $\\left(", new, ", ", xn, "\\right)$ back to $", k, if (N == 2) "$, with number $r_{2}$. Its result is not used." else paste0("$, with numbers $r_{2}, ", if (N > 3) "\\ldots, ", "r_{", N, "}$. Their results are not used.")),
                    paste0("Set $\\bar{r} = \\left[\\frac{1}{", N, "} \\left(\\frac{1}{r_{1}} + ", if (N == 2) "r_{2}" else paste0("\\sum_{i = 2}^{", N, "} r_{i}"), "\\right)\\right]^{-1}$."))
    cases = if (type == "birth_death") c("For a birth:", "For a death:") else c("With probability $\\frac{1}{2}$:", "Otherwise:")
    body = c(body, document$paragraph(paste0("The acceptance ratio is an average over $", N, "$ jumps (Andrieu, Yildirim, Doucet and Chopin, 2021):")),
             document$steps(list(c(list(cases[1]), forward), c(list(cases[2]), backward), take(xn))), document$paragraph(paste0("The probability $\\alpha$ is", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")), accept,
             document$paragraph("If every $r_{i}$ of the first case is 0, or $r_{1}$ of the second, nothing changes."))
  }
  sentences = factors_sentence(entry, "mh", w, "$r$")
  if ((length(estimated) > 0) && (K > 0))
    sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.", "Those at the current point are kept until a jump is accepted.", sentences, fixed = TRUE)
  else if (length(estimated) > 0)
    sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.",
                    if (is.null(s$shared_streams)) "A jump makes new ones for the point it goes to, with new random numbers. Those at the current point are kept until a jump is accepted."
                    else "A jump makes new ones for the point it goes to, with the random numbers that those at the current point were made with (streams = shared). So the random numbers are part of the state of the chain, and this move does not change them: another move that uses these factors has to, or the run stops.",
                    sentences, fixed = TRUE)
  list(title = paste0("$", paste(c(k, symbols), collapse = "$, $"), "$"), name = type, body = c(body, unlist(lapply(sentences, document$paragraph))))
}

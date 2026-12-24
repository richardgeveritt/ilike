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
active_note <- function(node, m, w)
{
  if (is.null(node$active_indicator))
    return(NULL)
  k = symbol_of(node$active_indicator, w)
  if (!(node$type %in% c("norm_rw", "mvnorm_rw", "langevin", "pcn")) || !is.null(m$adapted))
    not_described(paste0("the number of elements of ", node$variables, " that it moves is set by ", node$active_indicator, if (is.null(m$adapted)) "" else ", and it is adapted"))
  paste0("Only the entries of $", m$x, "$ that are in the model move, those in its first $", k, "$ ", if (node$active_dimension == 0) "rows (elements, for a vector)" else "columns", ". In this section $", m$x, "$ and $", m$y,
         "$ stand for these entries, and a vector or matrix given below for its part that belongs to them. The other entries keep their values.")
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
  if (!is.null(s$shared_streams))
    not_described("its estimates share their random numbers across the jump (streams = shared)")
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
    if (w$smc)
      not_described("it has bridges, inside SMC")
    if (length(estimated) > 0)
      not_described("it has bridges, and a factor that it changes is an estimate")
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
  if (type == "birth_death")
  {
    own = if (length(symbols) == 1) paste0("a new entry of $", x, "$") else paste0("a new entry of each of ", listed)
    given = if (isTRUE(s$at_end)) "the other parameters and the earlier entries" else "the other parameters"
    p = "p\\left(b\\right)"
    ends = isTRUE(s$at_end)
    body = c(body, document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $", new, "$ gives the new entries $", xn, "$ and a number $r$:")),
             document$items(c(paste0("A birth, $", new, " = ", k, " + 1$: draw $b$, ", own, ", from its distribution in the model given ", given, ". ",
                                     if (ends) paste0("$", xn, "$ is $", x, "$ with $b$ after its first $", k, "$ entries.")
                                     else paste0("Draw $j$ uniformly from $1, \\ldots, ", k, " + 1$. $", xn, "$ is $", x, "$ with $b$ put in as entry $j$, and the entries from the $j$th to the $", k, "$th moved up by one place.")),
                              paste0("A death, $", new, " = ", k, " - 1$: ", if (ends) paste0("$b$ is the last entry in the model, the $", k, "$th, and $", xn, "$ is $", x, "$ without it.")
                                     else paste0("draw $j$ uniformly from $1, \\ldots, ", k, "$. $", xn, "$ is $", x, "$ without entry $j$, which is $b$, and with the later entries moved down by one place.")))))
    if (K == 0)
      body = c(body, document$display(c(paste0("r &= \\frac{", pi(new, xn), "}{", pi(k, x), " \\, ", p, "} && \\text{for a birth}"), paste0("r &= \\frac{", pi(new, xn), " \\, ", p, "}{", pi(k, x), "} && \\text{for a death}"))))
    body = c(body, document$paragraph(paste0("$", p, "$ is the density of the distribution from which a birth draws $b$.", if (ends) "" else " (The probabilities of the places $j$ are the same for a birth and for the death that undoes it, and cancel.)")))
    larger = pi("n", "z")
    smaller = paste0(pi("n - 1", "z_{-j}"), " \\, p\\left(z_{j}\\right)")
    meaning = paste0("$z$ has $n$ entries, $z_{j}$ is entry $j$", if (ends) ", here the last," else "", " and $z_{-j}$ the others")
    begins = paste0("For a birth, $n = ", new, "$, $z$ starts from the $", xn, "$ above, and $s_{m} = m / ", K + 1, "$. For a death, $n = ", k, "$, $z$ starts from $", x, "$, and $s_{m} = 1 - m / ", K + 1, "$.")
    ends_text = paste0("For a birth $", xn, "$ is the last $z$, and for a death it is $z_{-j}$ of the last $z$.")
  }
  else
  {
    q = function(u, x, from, to) paste0("q_{", from, ", ", to, "}\\left(", u, " \\mid ", x, "\\right)")
    jacobian = !is.null(s$log_jacobian)
    body = c(body, document$paragraph(paste0("A jump from $\\left(", k, ", ", x, "\\right)$ to $", new, "$ gives the new values $", xn, "$ and a number $r$. It uses functions of the file, which read all the parameters, and $", new, "$ under the name ", document$code(paste0(s$indicator, "_proposed")), ":")),
             document$items(c(paste0("Auxiliary variables $u \\sim ", q("\\cdot", x, k, new), "$ are drawn by ", function_text(s$auxiliary, w), "; $\\log ", q("u", x, k, new), "$ is the value of ", function_text(s$log_auxiliary, w), "."),
                              paste0("$\\left(", xn, ", u'\\right) = \\phi_{", k, ", ", new, "}\\left(", x, ", u\\right)$, by ", function_text(s$map, w), ". $u'$ are the auxiliary variables of the jump back."),
                              if (jacobian) paste0("$\\log \\left|J_{", k, ", ", new, "}\\left(", x, ", u\\right)\\right|$, the log of the absolute value of the determinant of the derivative of $\\phi_{", k, ", ", new, "}$, is the value of ", function_text(s$log_jacobian, w), "."))))
    if (K == 0)
      body = c(body, document$display(paste0("r &= \\frac{", pi(new, xn), " \\, ", q("u'", xn, new, k), "}{", pi(k, x), " \\, ", q("u", x, k, new), "}", if (jacobian) paste0(" \\, \\left|J_{", k, ", ", new, "}\\left(", x, ", u\\right)\\right|"))))
    notes = c(if (!jacobian) "The file gives no determinant for $\\phi$, so it is taken to be 1.",
              if (s$check > 0) paste0("In the first ", if (s$check == 1) "jump" else paste(s$check, "jumps"), " the map of the jump back is applied to the result, and the run stops if that does not give back the start."))
    body = c(body, if (length(notes) > 0) document$paragraph(notes))
    larger = paste0(pi("n", "z"), " \\, ", q("v", "z", "n", "n - 1"))
    smaller = paste0(pi("n - 1", "y"), " \\, ", q("w", "y", "n - 1", "n"), if (jacobian) " \\, \\left|J_{n - 1, n}\\left(y, w\\right)\\right|^{-1}" else "")
    meaning = paste0("$\\left(y, w\\right) = \\phi_{n, n - 1}\\left(z, v\\right)$, and $v$ is fixed")
    begins = paste0("For a jump up, $n = ", new, "$, $z$ and $v$ start from the $", xn, "$ and $u'$ above, and $s_{m} = m / ", K + 1, "$. For a jump down, $n = ", k, "$, $z$ and $v$ start from $", x, "$ and $u$, and $s_{m} = 1 - m / ", K + 1, "$.")
    ends_text = paste0("For a jump up $", xn, "$ is the last $z$, and for a jump down it is the $y$ of the last $z$.")
  }
  if (K > 0)
  {
    levels = K + 1
    sweep = kernel_sweep(path$kernel + 1, w)
    body = c(body, document$paragraph(paste0("The jump is annealed (Karagiannis and Andrieu, 2013), with $", number_tex(K), "$ ", if (K == 1) "bridge" else "bridges", ". A point $z$ of the larger of the two models, which has $n$ components, is moved between the targets")),
             document$display(paste0("\\rho_{s}\\left(z\\right) &= \\left[", larger, "\\right]^{s} \\left[", smaller, "\\right]^{1 - s}")),
             document$paragraph(paste0("where ", meaning, ". ", begins, " Then:")),
             document$steps(list(list(paste0("Set $r = 1$. For $m = 1, \\ldots, ", levels, "$:"), "$r \\leftarrow r \\, \\rho_{s_{m}}\\left(z\\right) / \\rho_{s_{m - 1}}\\left(z\\right)$.",
                                           paste0("If $m < ", levels, "$, move $z$ by ", if (path$sweeps == 1) "one use" else paste(path$sweeps, "uses"), " of ", sweep, ", with $\\rho_{s_{m}}$ as the target.")), ends_text)),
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
  if (length(estimated) > 0)
    sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.", "A jump makes new ones for the point it goes to, with new random numbers. Those at the current point are kept until a jump is accepted.", sentences, fixed = TRUE)
  list(title = paste0("$", paste(c(k, symbols), collapse = "$, $"), "$"), name = type, body = c(body, unlist(lapply(sentences, document$paragraph))))
}

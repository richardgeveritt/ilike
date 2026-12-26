# write_algorithm(): likelihoods known only through a coin (bernoulli_factory), and the log score of a mixture over
# copies of the parameters (pro). Written from accept_step.h (factory_decides), estimator_coin.h, coin_estimate.cpp and
# pro_factors.cpp (src/).

# --- bernoulli_factory(...) ---------------------------------------------------------------------------

coin_section <- function(k, w)
  tryCatch(coin_factor_section(k, w), ilike_not_described = function(e) list(reason = conditionMessage(e)))

coin_factor_section <- function(k, w)
{
  f = w$factors[[k]]
  coin = f$bernoulli_factory
  if (is.list(f$sbi_likelihood))
    return(simulated_factor_section(k, f, w))
  known_settings(coin, c("flip", "bound", "points"), "the coin")
  document = w$document
  name = factor_symbol(w$factor_names[k])
  lower = identical(as.character(coin$bound), "lower")
  functions = document$paragraph(paste0("$\\log c$ is the value of ", function_text(f$evaluate_log_likelihood, w), ", and the coin is flipped by ", function_text(coin$flip, w), "."))
  if (is.null(coin$points))
    return(list(what = "$c\\left(X\\right)$, a bound on a likelihood that is known only through a coin, described below", lines = coin_lines(name, coin$bound, w, functions)))
  m = coin$points
  M = number_tex(m)
  value = paste0("\\hat{", name, "}\\left(X\\right)")
  mean = if (m == 1) "h_{1}" else paste0("\\frac{1}{", M, "} \\sum_{i = 1}^{", M, "} h_{i}")
  each = if (m == 1) "" else paste0("for $i = 1, \\ldots, ", M, "$, ")
  list(what = "a likelihood that is known only through a coin, estimated as described below",
       lines = c(document$heading(paste0("The likelihood known through a coin, $", name, "$")),
         document$paragraph(paste0("The likelihood $L\\left(X\\right)$ cannot be evaluated. It is known through a bound, $c\\left(X\\right)$, and a coin that can be flipped at any $X$, which is heads with probability $p\\left(X\\right) = ",
           if (lower) "c\\left(X\\right) / L\\left(X\\right)" else "L\\left(X\\right) / c\\left(X\\right)", "$. The value used for $", name, "\\left(X\\right)$ is an estimate:")), functions,
         document$display(paste0(value, " &= c\\left(X\\right) ", mean)),
         document$paragraph(paste0("where, ", each, "independently, ", if (lower) paste0("the coin is flipped at $X$ until it is heads, and $h_{", if (m == 1) "1" else "i", "}$ is the number of flips, the last one included.") else paste0("the coin is flipped once at $X$, and $h_{", if (m == 1) "1" else "i", "}$ is 1 if it is heads and 0 if not."),
           " The expected value of the estimate is $L\\left(X\\right)$. Each new $X$ has a new estimate."))))
}

coin_lines <- function(name, bound, w, body)
{
  document = w$document
  lower = identical(as.character(bound), "lower")
  c(document$heading(paste0("The likelihood known through a coin, $", name, "$")),
    document$paragraph(paste0("The likelihood $L\\left(X\\right)$ cannot be evaluated. It is known through a bound, $c\\left(X\\right) ", if (lower) "\\le" else "\\ge", " L\\left(X\\right)$, and a coin that can be flipped at any $X$, which is heads with probability $",
      if (lower) "c\\left(X\\right) / L\\left(X\\right)" else "L\\left(X\\right) / c\\left(X\\right)", "$. In $\\pi$, $", name, "\\left(X\\right) = c\\left(X\\right)$. The moves that use it flip the coin, as described with them, and so are for the distribution with $L$ in the place of $c$.")),
    body)
}

# the factors of a move that it knows only through a coin
move_coins <- function(entry, kind, w)
{
  coins = which(vapply(w$factors, function(f) !is.null(f$bernoulli_factory) && is.null(f$bernoulli_factory$points), logical(1)))
  if (length(coins) == 0)
    return(integer(0))
  prefix = sub("_proposal", "", kind)
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  if (is.null(used))
    used = setdiff(w$target_factors, factor_numbers(entry, paste0(prefix, "_cut_factor_index")))
  coins = intersect(used, coins)
  if (length(coins) == 0)
    return(integer(0))
  if (any(c("multiple_try", "annealed") %in% names(entry)))
    stop("write_algorithm: the acceptance ratio of this move cannot be found from the flips of a coin (bernoulli_factory), so the run would stop.", call. = FALSE)
  other = c("delayed_rejection", "screen", "split_merge", "coupling", "subspace", "m_elements", jump_moves, particle_moves)
  if ((w$run_name != "MCMC") || !(kind %in% c("m_proposal", "mh_proposal", "imh_proposal")) || any(other %in% names(entry)))
    not_described("a factor that it uses is known only through a coin (bernoulli_factory)")
  coins
}

# the decision, after R: from and to are what is replaced
# (keep = FALSE: the caller says what is kept)
coin_decision <- function(coins, from, to, entry, w, keep = TRUE)
{
  document = w$document
  rule = if (is.null(entry$acceptance)) "metropolis" else entry$acceptance$rule
  if (!(rule %in% c("barker", "portkey")))
    stop("write_algorithm: a bernoulli_factory factor needs accept = barker or accept = portkey(...), so the run would stop.", call. = FALSE)
  portkey = rule == "portkey"
  lower = identical(as.character(w$factors[[coins[1]]]$bernoulli_factory$bound), "lower")
  several = length(coins) > 1
  coin = if (several) paste0("the coins of ", factor_list(coins, w), ", one after another until one is tails,") else paste0("the coin of ", factor_list(coins, w))
  first = if (lower) "current" else "proposed"
  second = if (lower) "proposed" else "current"
  heads = if (several) "all are heads" else "it is heads"
  authors = if (w$latex) c("Gon\\c{c}alves", "{\\L}atuszy\\'nski") else c("Gon\u00e7alves", "\u0141atuszy\u0144ski")
  c(document$paragraph(paste0("The likelihood $L$ behind ", if (several) "each of these factors" else "this factor", " is not in $R$, which has the bound $c$. The decision is made with the coin", if (several) "s" else "", ", by the ",
      if (portkey) paste0("portkey two-coin algorithm (Vats, ", authors[1], ", ", authors[2], " and Roberts, 2022)") else paste0("two-coin algorithm (", authors[1], ", ", authors[2], " and Roberts, 2017)"), ". Repeat, until the proposal is accepted or rejected:")),
    document$steps(c(if (portkey) list(paste0("With probability $1 - ", number_tex(entry$acceptance$beta), "$, reject the proposal, and stop.")),
      list(paste0("With probability $\\frac{R}{1 + R}$, flip ", coin, " at the ", first, " point. If ", heads, ", accept the proposal, and stop."),
           paste0("Otherwise flip ", coin, " at the ", second, " point. If ", heads, ", reject the proposal, and stop.")))),
    document$paragraph(paste0(if (keep) paste0("If the proposal is accepted, $", from, " \\leftarrow ", to, "$; otherwise $", from, "$ keeps its value. ") else "",
      if (portkey) "The probability that it is accepted is a little smaller than that of Barker's rule for $R_{L}$, which is $R$ with $L$ in the place of $c$."
      else "The probability that it is accepted is $R_{L} / \\left(1 + R_{L}\\right)$, Barker's rule for $R_{L}$, which is $R$ with $L$ in the place of $c$.", " So the move leaves invariant the distribution with $L$ in the place of $c$. The flips are new each time.")))
}

# --- pro(...) ---------------------------------------------------------------------------------------------

# what a copy of the parameters is
copies_text <- function(f, w)
{
  m = number_tex(f$pro_copies)
  names = as.character(unlist(f$pro_variables))
  # (the copies of a matrix are parameters of their own, name_1, ..., name_m)
  paste0("$X$ has $", m, "$ copies of $", paste(vapply(names, symbol_of, character(1), w = w), collapse = "$, $"), "$: copy $j$ is row $j$ of ", if (length(names) == 1) "it" else "each", ", or, for a matrix, the parameter with ", w$document$code(paste0("_", "j")), " added to the name")
}
copies_item <- function(f, w)
  paste0("Copies of the parameters: ", copies_text(f, w))

pro_section <- function(k, w)
{
  document = w$document
  f = w$factors[[k]]
  name = factor_symbol(w$factor_names[k])
  m = number_tex(f$pro_copies)
  y = symbol_of(if (is.null(f$plate$name)) "y" else f$plate$name, w)
  c_rate = f$pro_rate
  list(what = "in place of a likelihood, the score of a mixture over copies of the parameters, described below",
       lines = c(document$heading(paste0("The mixture over copies of the parameters, $", name, "$")),
         document$paragraph(paste0(copies_text(f, w), ". The statements of the model for these parameters hold for each copy, independently of the others. The factor scores the data $", y, "$ by an equal mixture of the model over the copies (McLatchie and others, 2025):")),
         document$display(paste0("\\log ", name, "\\left(X\\right) &= \\omega \\sum_{i} \\log \\left(\\frac{1}{", m, "} \\sum_{j = 1}^{", m, "} p\\left(", y, "_{i} \\mid j\\right)\\right)")),
         document$items(c(paste0("$p\\left(", y, "_{i} \\mid j\\right)$: the density of data point $i$ that the statements of the model give, with copy $j$ as the parameters; $i$ runs over all the values of the indices of those statements"),
                          where_item("\\omega", c_rate, w, "the learning rate"))),
         document$paragraph(paste0("The posterior that this is for is that of one copy chosen at random: its sample is all the copies of the stored points together."))))
}

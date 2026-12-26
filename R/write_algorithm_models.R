# write_algorithm(): what a run takes from particular statements of the model:
# reparameterise, a proposal from a variable's own distribution (prior(u)),
# moves on discrete variables whose labels are interchangeable or that choose
# among neighbours, and multifidelity likelihoods.

# reparameterise theta = A a + B i: the factors read theta, the moves change a and i
reparameterised_note <- function(w)
{
  r = w$recipe$reparameterisation
  if (is.null(r))
    return(character(0))
  document = w$document
  theta = symbol_of(r$variable, w)
  a = symbol_of(r$active, w)
  i = symbol_of(r$inactive, w)
  found = !is.null(w$recipe$active_subspace)
  matrix_text = function(name, value) where_item(name, as.matrix(value), w)
  c(document$paragraph(paste0("Two of the variables, $", a, "$ and $", i, "$, take the place of a parameter $", theta, "$, by $", theta, " = A \\, ", a, " + B \\, ", i, "$. The factors that read $", theta, "$ are given this value, and the density of $\\left(", a, ", ", i, "\\right)$ is that of $", theta,
                              "$, since the columns of $\\left[A, B\\right]$ are orthonormal. The results have $", theta, "$ too, computed from $", a, "$ and $", i, "$ at each stored point.",
                              if (found) paste0(" $A$ and $B$ were found when the file was compiled: they are the eigenvectors of the average of $g g^{\\top}$, with $g$ the gradient of the log likelihood factors in $", theta, "$, over draws of $", theta, "$ from its prior. $A$ has ", if (ncol(as.matrix(r$A)) == 1) "the one with the largest eigenvalue" else paste("the", ncol(as.matrix(r$A)), "with the largest eigenvalues"), ", and $B$ the others.") else "")),
    document$items(c(matrix_text("A", r$A), matrix_text("B", r$B))))
}

# metropolis_hastings(prior(u)): the variable drawn from the model's statements for it
prior_proposal_variable <- function(entry, kind)
{
  name = function_name_of(entry[[paste0("simulate_", kind)]])
  if ((kind != "mh_proposal") || is.null(name) || !startsWith(name, "ilike_prior_proposal_simulate_"))
    return(NULL)
  sub("^ilike_prior_proposal_simulate_", "", name)
}

prior_proposal_template <- function(m, w)
  list(lines = paste0(m$y, " &\\sim q\\left(\\cdot\\right)"), where = character(0), ratio = "independent",
       text = paste0("$q$ is the distribution that the statements of the model give $", m$x, "$, given the current values of the other parameters. It does not depend on the current $", m$x, "$.",
                     # (at a target of a sequence the prior may have a power)
                     if (w$smc) "" else paste0(" Its density is one of those multiplied in $", m$target, "$, and cancels in $R$ below: what is left is the ratio of the other factors that $", m$x, "$ is in.")))

# locally_balanced(z, balance = barker | sqrt): one element changed, chosen among all
locally_balanced_text <- function(e, x, which, rule, set, w)
{
  document = w$document
  symbol = symbol_of(e$variable, w)
  root = identical(e$balance, "sqrt")
  c(document$paragraph(paste0("The move changes one element of $", symbol, "$, chosen among all of them together with its new value. The neighbours of $", symbol, "$, $N\\left(", symbol, "\\right)$, are the points that differ from it in the value of one element", if (is.null(which)) "" else paste0(" $", x, "$, $", which, "$"),
                              ", the values being $\\left\\{", set, "\\right\\}$. Proposal:")),
    document$display(c(paste0("\\Pr\\left(", symbol, "' = y\\right) &= \\frac{g\\left(", w$pi, "\\left(y\\right) / ", w$pi, "\\left(", symbol, "\\right)\\right)}{Z\\left(", symbol, "\\right)}, && y \\in N\\left(", symbol, "\\right)"),
                       paste0("Z\\left(", symbol, "\\right) &= \\sum_{y \\in N\\left(", symbol, "\\right)} g\\left(\\frac{", w$pi, "\\left(y\\right)}{", w$pi, "\\left(", symbol, "\\right)}\\right)"),
                       paste0("g\\left(r\\right) &= ", if (root) "\\sqrt{r}" else "\\frac{r}{1 + r}"))),
    document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")),
    document$display(c(paste0("R &= \\frac{Z\\left(", symbol, "\\right)}{Z\\left(", symbol, "'\\right)}"), paste0("\\alpha &= ", rule$tex))),
    document$paragraph(paste0("With probability $\\alpha$, $", symbol, " \\leftarrow ", symbol, "'$; otherwise $", symbol, "$ keeps its value. This is the Metropolis-Hastings ratio of the proposal, in which the rest cancels because $g\\left(r\\right) = r \\, g\\left(1 / r\\right)$.")))
}

# multifidelity(low = ..., high = ..., continuation = ...): MultifidelityLikelihoodEstimatorOutput::evaluate_smcfixed_part()
multifidelity_section <- function(k, w)
{
  f = w$factors[[k]]
  if (is.null(f$multifidelity))
    return(NULL)
  tryCatch(multifidelity_factor_section(k, f, w), ilike_not_described = function(e) list(reason = conditionMessage(e)))
}

multifidelity_factor_section <- function(k, f, w)
{
  known_settings(f, c("multifidelity", "surrogate", "surrogate_for"), "the factor")
  s = f$multifidelity
  known_settings(s, c("low", "high", "eta1", "eta2", "scale", "common_seeds", "optimal"), "multifidelity")
  document = w$document
  name = w$factor_names[k]
  symbol = factor_symbol(name)
  if (any(vapply(w$recipe$method, function(m) is.list(m$smc_sequence) && !(m$smc_sequence$type %in% c("annealing", "tempering")), logical(1))))
    not_described("the sequence may change what its levels read")
  # the two levels, described as factors of their own
  before = list(w$factors, w$factor_names, w$inner_sections, w$missing)
  on.exit({ w$factors <- before[[1]]; w$factor_names <- before[[2]] })
  at = length(w$factors) + 1:2
  w$factors[at] = list(s$low, s$high)
  w$factor_names[at] = paste0(name, c("_low", "_high"))
  w$inner_sections = character(0)
  levels = vapply(at, describe_factor, character(1), w = w)
  sections = w$inner_sections
  low = factor_symbol(w$factor_names[at[1]])
  high = factor_symbol(w$factor_names[at[2]])
  w$inner_sections = before[[3]]
  if (length(w$missing) > length(before[[4]]))
  {
    w$missing = before[[4]]
    not_described("one of its levels is not described")
  }
  scale = if (is.null(s$scale)) 1 else s$scale
  optimal = s$optimal
  eta = c(s$eta1, s$eta2)
  signed = !is.null(optimal) || (eta[1] < 1)
  scaled = if (scale == 1) "" else paste0(number_tex(scale), " \\, ")
  lines = c(document$heading(paste0("The likelihood $", symbol, "$")),
    document$paragraph("It is estimated from a cheap likelihood, corrected at some points by an expensive one. In this section $a$ and $b$ are the values of the two:"),
    document$items(c(paste0("$a$, the value of $", low, "$: ", levels[1]), paste0("$b$, the value of $", high, "$: ", levels[2]))),
    document$paragraph("Each time an estimate is needed at a new $X$:"),
    document$steps(list(paste0("Draw $U \\sim \\mathcal{U}\\left(0, 1\\right)$, and find $a$", if (scale == 1) "" else paste0(", and multiply it by ", number_tex(scale)), "."),
                        "Take $\\eta = \\eta_{1}$ if $a > 0$, and $\\eta = \\eta_{2}$ if $a = 0$.",
                        paste0("If $U < \\eta$, find $b$, ", if (isTRUE(s$common_seeds)) "its simulations starting from the same random numbers as those of $a$, one by one," else "with random numbers of its own,", " and take"))),
    document$display(paste0("\\hat{", symbol, "}\\left(X\\right) &= a + \\frac{b - a}{\\eta}")),
    document$paragraph(paste0("Otherwise take $\\hat{", symbol, "}\\left(X\\right) = a$, and $b$ is not found. The expected value of the estimate is that of $b$, whatever $a$ and $\\eta$ are.")))
  if (is.null(optimal))
    lines = c(lines, document$items(c(where_item("\\eta_{1}", eta[1], w), where_item("\\eta_{2}", eta[2], w))))
  else
  {
    when = if (isTRUE(optimal$adapt_steps)) paste0("They are found after the first $", number_tex(optimal$pilot), "$ estimates, and again before the moves of each target, from all the estimates so far")
           else if (isTRUE(optimal$adapt)) paste0("They are found after the first $", number_tex(optimal$pilot), "$ estimates, and again after each later one, so the estimates are not guaranteed to be consistent")
           else paste0("They are found once, after the first $", number_tex(optimal$pilot), "$ estimates, and then stay")
    lines = c(lines,
      document$paragraph(paste0("$\\eta_{1}$ and $\\eta_{2}$ are 1 at first, so that both likelihoods are found at every point. ", when, ". They are the pair with the smallest value of")),
      document$display("\\varphi\\left(\\eta_{1}, \\eta_{2}\\right) &= \\left(p_{1} - p_{2} + \\frac{p_{2}}{\\eta_{1}} + \\frac{p_{3}}{\\eta_{2}}\\right) \\left(c_{a} + c_{b} \\, \\eta_{1} + c_{b} \\, \\eta_{2}\\right)"),
      document$paragraph("among these (the first of them, if several have it):"),
      document$items(c("$\\left(1, 1\\right)$",
                       "$\\left(\\sqrt{\\frac{p_{2} \\, c_{a}}{\\left(p_{1} - p_{2}\\right) c_{b}}}, \\sqrt{\\frac{p_{3} \\, c_{a}}{\\left(p_{1} - p_{2}\\right) c_{b}}}\\right)$, if $p_{1} > p_{2}$",
                       "$\\left(1, \\sqrt{\\frac{p_{3} \\, \\left(c_{a} + c_{b}\\right)}{p_{1} \\, c_{b}}}\\right)$, if $p_{1} > 0$",
                       "$\\left(\\sqrt{\\frac{p_{2} \\, \\left(c_{a} + c_{b}\\right)}{\\left(p_{1} - p_{2} + p_{3}\\right) c_{b}}}, 1\\right)$, if $p_{1} - p_{2} + p_{3} > 0$",
                       "$\\left(f_{1}, f_{2}\\right)$, $\\left(1, f_{2}\\right)$ and $\\left(f_{1}, 1\\right)$")),
      document$paragraph("where a square root below $f_{1}$ (in the first place) or $f_{2}$ (in the second) is replaced by it, and one above 1 by 1. $p_{1}$, $p_{2}$ and $p_{3}$ are sums of $1 / \\eta$ over the estimates so far for which $b$ was found, divided by the number of all the estimates so far: $p_{1}$ over those with $a > 0$ and $b \\ne 0$, $p_{2}$ over those with $a > 0$ and $b = 0$, and $p_{3}$ over those with $a = 0$ and $b \\ne 0$."),
      document$items(c(where_item("c_{a}", optimal$cost_low, w, "the cost of $a$"), where_item("c_{b}", optimal$cost_high, w, "the cost of $b$"), where_item("f_{1}", optimal$floor1, w), where_item("f_{2}", optimal$floor2, w))))
  }
  if (signed)
    lines = c(lines, document$paragraph(paste0("The estimate can be negative (when $a > 0$ and $b < a$). $\\left|\\hat{", symbol, "}\\left(X\\right)\\right|$ is what is used as the value of $", symbol, "$.")), signed_text(paste0("\\hat{", symbol, "}"), w))
  list(lines = c(lines, sections), what = "a likelihood, estimated from a cheap one and an expensive one as described below")
}

# store = ...: which variables the results have
stored_note <- function(w)
{
  kept = w$recipe$store_variables
  if (length(kept) == 0)
    return(character(0))
  w$document$paragraph(paste0("The results have only ", paste(vapply(kept, function(v) paste0("$", symbol_of(v, w), "$"), character(1)), collapse = ", "), ", as asked by ", w$document$code("store"), "."))
}

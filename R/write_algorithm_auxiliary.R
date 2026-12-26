# write_algorithm(): distributions whose normalising constant is not known (ising,
# potts, unnormalised), the exchange moves for their parameters, and the split-merge
# sampler, conditional_smc(z, sequence = split_merge()). Written from ExchangeRatioStep,
# EstimatedRatio::log_term(), FieldPath, UnnormalisedGradientEstimator, SplitMergeMCMC,
# RestrictedGibbsProposalKernel and SMCGeneric::run_given() (src/).

# --- a normalising constant that is not known -------------------------------------------------

recipe_data_names <- function(recipe)
{
  names = tryCatch(names(do_get_data(recipe)), error = function(e) NULL)
  if (is.null(names)) mfds_data_names(recipe) else names
}
# a_1, ..., a_n
listed_tex <- function(a, n, first = 1)
  if (n - first < 2) paste0(a, "_{", first:n, "}", collapse = ", ") else paste0(a, "_{", first, "}, \\ldots, ", a, "_{", n, "}")

constant_symbol <- function(x) paste0("Z_{", x, "}")
potential_symbol <- function(name, w) factor_symbol(paste0(name, "_potential"))
# (written as a block, x ~ unnormalised(...) { ... }: its inner model, with the moves of a sweep)
block_of <- function(name, w) w$recipe[["unnormalised_engines"]][[name]]
block_symbol <- function(name, w) paste0("g_{", symbol_of(name, w), "}")
# every distribution known up to a constant, those written as a block too
unknown_constants <- function(w)
{
  engines = w$recipe[["unnormalised_engines"]]
  c(w$recipe[["unnormalised"]], lapply(names(engines), function(x) list(variable = x, normaliser = engines[[x]]$normaliser)))
}
# the factor of x's distribution that depends on the parameters, at x = u, and what it is
density_symbol <- function(name, w) if (is.null(block_of(name, w))) potential_symbol(name, w) else block_symbol(name, w)
density_meaning <- function(name, u, given, R, w)
{
  x = symbol_of(name, w)
  f = density_symbol(name, w)
  value = paste0("$", f, bracketed(paste0(u, " \\mid ", given)), "$")
  if (is.null(block_of(name, w)))
    return(paste0(value, " is the factor $", f, "$ at $", x, " = ", u, "$", if (R > 1) ", for one replicate" else ""))
  # (replicates: the general engine takes the R x n values as one field)
  copies = if (any(unlist(lapply(block_of(name, w)$model$m_proposal, function(m) m$m_elements$columns)) > 0)) 1 + max(unlist(lapply(block_of(name, w)$model$m_proposal, function(m) m$m_elements$rows))) else 1
  paste0(value, " is the product of the densities that the statements of ", w$document$code(name), "'s block give to $", u, "$ in the place of $", x, "$, times the exponential of the terms that the block adds to the log density", if (copies > 1) paste0(". The block is written for one replicate: the product is over all $", number_tex(copies), "$ of them, the rows of $", u, "$") else "")
}
# the moves of a sweep of a block: those written by the engine, each element in turn from its full conditional (NULL), or
# the block's own, described once in a section of their own: list(number, whole, random)
block_moves <- function(name, w)
{
  model = block_of(name, w)$model
  moves = model$m_proposal
  element = lapply(moves, function(m) m$m_elements)
  if (all(model$order_of_mcmc == 3) && all(vapply(element, function(e) identical(e$type, "gibbs") && identical(e$variable, name), logical(1))) && !is.unsorted(unlist(lapply(element, function(e) e$rows * 1e6 + e$columns)), strictly = TRUE))
    return(NULL)
  number = length(model$order_of_mcmc)
  entries = unlist(model[move_kinds], recursive = FALSE)
  # (on a path the moves adapt as those of any SMC sampler; a draw by sweeps alone uses them as they are given: SMCPath::draw())
  chain = function(e) any(grepl("_adaptor", setdiff(names(e), "smc_adaptor"))) || !is.null(e$m_elements$adapt)
  particles = function(e) c(smc_adaptation_types(e$smc_adaptor), smc_adaptation_types(e$m_elements$smc_adapt))
  along = any(vapply(entries, chain, logical(1)))
  fitted = unlist(lapply(entries, particles))
  if (!all(fitted == "gaussian"))
    not_described(paste0("the moves of the block of ", name, " adapt to the particles by ", setdiff(fitted, "gaussian")[1]))
  weights = block_of(name, w)$mcmc_weights
  plan = list(number = number, random = (number > 1) && !is.null(weights$func), whole = (number == 1) && !(length(entries[[1]]$m_elements$rows) > 1))
  if (!(name %in% w$blocks_written))
  {
    inner = new.env()
    for (key in ls(w))
      assign(key, get(key, envir = w), envir = inner)
    inner$missing = list()
    inner$smc = along || (length(fitted) > 0)
    inner$weighting = "invariant"
    inner$sequence = NULL
    inner$inner_sections = NULL
    inner$pi = "\\varrho"
    recipe = model
    recipe$factor_names = make.unique(c(paste0(name, "_base"), rep(paste0(name, "_terms"), length(recipe$factor)))[seq_along(recipe$factor)], sep = "_")
    prepare_description(list(name = "MCMC", recipe = recipe, constants = w$constants), inner)
    described = describe_moves(recipe, recipe$order_of_mcmc, inner)
    if (length(inner$missing) > 0)
      not_described(paste0("a move of the block of ", name, ": ", inner$missing[[1]]$reason))
    document = w$document
    x = symbol_of(name, w)
    w$inner_sections = c(w$inner_sections, document$heading(paste0("A sweep of $", x, "$, by the moves of its block")),
      document$paragraph(paste0("$\\varrho$ is the distribution for which the sweep is made. In this section $", x, "$ is the value that is moved.", if (number > 1) " A sweep is:" else "")),
      if (number > 1) document$steps(sweep_steps(number, seq_len(number), weights)),
      if (along || (length(fitted) > 0)) document$paragraph(paste0("The moves adapt only in the sweeps that are made on the way of a population or of a single $u$ to other values, and not in the sweeps that make a draw $u$, which use the moves as they are given.",
        if (length(fitted) > 0) " The particles that a move is adapted to are the $u_{i}$ of the population, with their weights $W_{i}$ before the resampling. A single $u$ is no population, and the move then stays as it is given." else "")),
      block_letters(move_sections(described, inner, of = paste0(" of the sweep of $", x, "$"))), inner$inner_sections)
    w$functions_used = inner$functions_used
    w$blocks_written = c(w$blocks_written, name)
  }
  plan
}
# the text of a move of a sampler over X_1, ..., X_P, for one over values u of a block
block_letters <- function(lines)
{
  for (change in list(c("X_{i}", "u_{i}"), c("\\gamma_{t}", "\\varrho"), c("\\bar{X}", "\\bar{u}"), c("from its own $N$ iterations at a target", "from its own sweeps for one $\\varrho$"), c("at the next target it", "at the next $\\varrho$ it"), c("Each particle adapts", "Each value $u$ adapts"),
                      c("Before it is used at a target", "Before it is used for a $\\varrho$"), c("all the parameters over the particles", "all the elements over the $u_{i}$"), c("the parameters that are not in the move", "the elements that are not in the move")))
    lines = gsub(change[1], change[2], lines, fixed = TRUE)
  lines
}
# a sweep and its reverse, as one reversible update (symmetric_scan)
sweep_and_back <- function(field, w)
{
  plan = if (is.null(field$engine)) NULL else block_moves(field$variable, w)
  if (is.null(plan)) "a sweep and then a sweep in the reverse order" else if (plan$whole || plan$random) "a sweep" else "a sweep and then the same moves in the reverse order"
}
parameters_tex <- function(names, w) paste(vapply(names, symbol_of, character(1), w = w), collapse = ", ")

# how one draw of x given its parameters is made, as list(text, exact)
field_draw <- function(field, w, reverse = FALSE)
{
  x = symbol_of(field$variable, w)
  own = function(f) { name = function_name_of(f); is.null(name) || startsWith(name, "ilike_") }
  if (!is.null(field$exact))
    return(list(exact = TRUE, text = if (own(field$exact)) "an exact draw (by coupling from the past)" else paste0("a draw made by ", function_text(field$exact, w))))
  block = is.null(field[["sweep"]])
  latent = !(field$variable %in% recipe_data_names(w$recipe))
  m = field$sweeps
  start = if (latent) paste0("from the current $", x, "$") else if (block) "from a draw made by the statements of its block alone, without the terms added to the log density" else if (own(field[["sweep"]])) "from elements drawn independently, with equal probabilities for their values" else "from an empty value, which the function fills"
  list(exact = FALSE, text = paste0("the result of $", number_tex(m), "$ ", if (m == 1) "sweep" else "sweeps", " ", start, ". ", sweep_text(field, w)))
}
sweep_text <- function(field, w)
{
  x = symbol_of(field$variable, w)
  name = function_name_of(field[["sweep"]])
  own = if (is.null(name) && !is.null(block_of(field$variable, w))) block_moves(field$variable, w)
  if (!is.null(own)) paste0("A sweep is made by the ", if (own$number == 1) "move" else "moves", " of the block of $", x, "$, described below")
  else if (is.null(name) || startsWith(name, "ilike_")) paste0("A sweep draws each element of $", x, "$ in turn, in their order, from its distribution given the others")
  else paste0("A sweep is made by ", function_text(field$sweep, w))
}

# the distributions known up to a constant, for the target's section of MCMC()
unnormalised_note <- function(run, w)
{
  document = w$document
  fields = unknown_constants(w)
  # (an estimated constant is a factor, with a section of its own)
  estimated = unlist(lapply(w$factors, function(f) f$unnormalised_normaliser$variable))
  fields = Filter(function(f) !(f$variable %in% estimated), fields)
  if (length(fields) == 0)
    return(character(0))
  w$constants_written = c(w$constants_written, vapply(fields, function(f) f$variable, character(1)))
  given = if (length(run$initial_values) > 0) names(run$initial_values[[1]]) else character(0)
  data = recipe_data_names(w$recipe)
  constants = vapply(fields, function(f) paste0(constant_symbol(symbol_of(f$variable, w)), bracketed(parameters_tex(f$normaliser, w))), character(1))
  text = vapply(seq_along(fields), function(k)
  {
    f = fields[[k]]
    x = symbol_of(f$variable, w)
    paste0("The distribution of $", x, "$ given $", parameters_tex(f$normaliser, w), "$ is known only up to a constant. The factors above, as a function of $", x, "$, have to be divided by $", constants[k], "$, their sum (or integral) over all values of $", x, "$, which is not known.",
           if (!(f$variable %in% data) && !(f$variable %in% given) && is.null(block_of(f$variable, w))) paste0(" The starting value of $", x, "$ is not from the prior: given the other starting values it is ", field_draw(f, w)$text, "."))
  }, character(1))
  c(unlist(lapply(text, document$paragraph)),
    document$paragraph(paste0("So the distribution that the chain is run for is $\\pi\\left(X\\right) / ", if (length(constants) == 1) constants else bracketed(paste(constants, collapse = " \\, ")), "$, and $\\pi$ below is without the ", if (length(constants) == 1) "constant" else "constants",
                              ". Where a move changes only other parameters, the ", if (length(constants) == 1) "constant cancels." else "constants cancel.")))
}

# a sampler over particles: the parameters of the distribution are fixed (refused otherwise), so its constant is one number
constant_of_particles_note <- function(w)
{
  fields = Filter(function(f) !(f$variable %in% w$constants_written), unknown_constants(w))
  if ((length(fields) == 0) || (length(intersect(unlist(lapply(fields, function(f) f$normaliser)), as.character(unlist(w$recipe[["unnormalised_parameters"]])))) > 0))
    return(character(0))
  w$constants_written = c(w$constants_written, vapply(fields, function(f) f$variable, character(1)))
  w$document$paragraph(vapply(fields, function(f)
  {
    x = symbol_of(f$variable, w)
    Z = constant_symbol(x)
    paste0("The distribution of $", x, "$ is known only up to a constant: the factors above, as a function of $", x, "$, have to be divided by $", Z, "$, their sum (or integral) over all values of $", x, "$, which is not known. The parameters of this distribution do not change in the run, so $", Z,
           "$ is one number. It changes neither the weights nor the moves, and the factors are used without it: so the estimate of the evidence has the factor $", Z, "$ too much.")
  }, character(1)))
}

# the estimate of the gradient of -log Z that a gradient-based move uses
constant_gradient_note <- function(entry, prefix, m, w)
{
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  if (is.null(used))
    used = w$target_factors
  out = character(0)
  for (k in used)
  {
    g = w$factors[[k]]$unnormalised_gradient
    if (is.null(g))
      next
    x = symbol_of(g$variable, w)
    b = symbol_of(g$parameter, w)
    R = if (is.null(g$replicates)) 1 else g$replicates
    draw = field_draw(g, w)
    f = density_symbol(g$variable, w)
    out = c(out, paste0("The gradient includes that of $-\\log ", constant_symbol(x), bracketed(b), "$, which is not known. In its place is the estimate $-", if (R == 1) "" else number_tex(R), "\\frac{1}{", number_tex(g$points), "} \\sum_{n = 1}^{", number_tex(g$points), "} \\frac{\\partial}{\\partial ", b, "} \\log ",
                        f, bracketed(paste0("u_{n} \\mid ", b)), "$, where $", f, bracketed(paste0("u \\mid ", b)), "$ is ", if (is.null(block_of(g$variable, w))) paste0("that factor at $", x, " = u$", if (R == 1) "" else ", for one replicate") else sub("^.*?\\$ is ", "", density_meaning(g$variable, "u", b, R, w), perl = TRUE), ". Each $u_{n}$ is a draw from the distribution of $", x, "$ given $", b, "$: ", draw$text,
                        ". They are drawn once for each point, and kept with it: the density of the proposal from a point always uses the draws of that point.", if (nzchar(m$x) && (m$x == "z")) paste0(" On the transformed scale the estimate is multiplied by $\\partial ", b, " / \\partial z$.")))
  }
  out
}

# --- exchange(proposal, ...), after the proposal has been written ---------------------------------

exchange_text <- function(entry, m, w, ratio, rule, coins = integer(0), prefix = "mh")
{
  document = w$document
  fields = entry$exchange
  # (the factors that estimate these constants: the move has them left out of its own factors)
  estimates = which(vapply(w$factors, function(f) !is.null(f$unnormalised_normaliser) && (f$unnormalised_normaliser$variable %in% vapply(fields, function(g) g$variable, character(1))), logical(1)))
  if ((w$smc && isTRUE(w$sequence$name %in% c("annealing", "tempering")) && (length(intersect(estimates, w$sequence$raised)) > 0)) || (!is.null(w$held) && (length(intersect(estimates, w$held$raised)) > 0)))
    stop("write_algorithm: the annealing raises the estimated constant to a power, and the exchange step is not for such a target, so the run would stop.", call. = FALSE)
  N = if (is.null(entry$exchange_points)) 1 else entry$exchange_points
  noisy = isTRUE(entry$exchange_noisy)
  many = length(fields) > 1
  y_of = function(names) paste(paste0(vapply(names, symbol_of, character(1), w = w), "'"), collapse = ", ")
  one = lapply(seq_along(fields), function(k)
  {
    field = fields[[k]]
    known_settings(field, c("variable", "potential", "sweep", "exact", "sweeps", "replicates", "bridges", "bridge_sweeps", "reverse_sweep", "normaliser", "engine"), "exchange")
    x = symbol_of(field$variable, w)
    f = density_symbol(field$variable, w)
    R = field$replicates
    K = if (is.null(field$bridges)) 0 else field$bridges
    draw = field_draw(field, w)
    at = function(u, b) paste0(f, bracketed(paste0(u, " \\mid ", b)))
    from = parameters_tex(field$normaliser, w)
    to = y_of(field$normaliser)
    vector = length(field$normaliser) > 1
    text = paste0("Draw $u$ from the distribution of ", if (R == 1) "" else "one replicate of ", "$", x, "$ given $", to, "$: ", draw$text, ".", if (!draw$exact) " This draw is approximate.")
    term = if (K == 0) list(paste0("$e", if (many) paste0("_{", x, "}") else "", " = \\frac{", at("u", from), "}{", at("u", to), "}$."))
    else
    {
      s = field$bridge_sweeps
      list(paste0("With $b_{k} = ", if (vector) bracketed(to) else to, " + \\frac{k}{", K + 1, "} \\left(", if (vector) bracketed(from) else from, " - ", if (vector) bracketed(to) else to, "\\right)$ and $u_{0} = u$: for $k = ", if (K <= 2) paste(1:K, collapse = ", ") else paste0("1, \\ldots, ", K), "$, make $u_{k}$ from $u_{k - 1}$ by ",
                  if (s == 1) sweep_and_back(field, w) else paste0(s, " times ", sweep_and_back(field, w)), ", given ", "$b_{k}$", ". ", sweep_text(field, w), "."),
           paste0("$e", if (many) paste0("_{", x, "}") else "", " = \\prod_{k = 0}^{", K, "} \\frac{", at("u_{k}", "b_{k + 1}"), "}{", at("u_{k}", "b_{k}"), "}$."))
    }
    name = function_name_of(field$reverse_sweep)
    list(steps = c(list(text), term, if (R > 1) list(paste0("Do this $", number_tex(R), "$ times, once for each replicate, and let $e", if (many) paste0("_{", x, "}") else "", "$ be the product of the $", number_tex(R), "$ values."))),
         note = paste0(density_meaning(field$variable, "u", parameters_tex(field$normaliser, w), R, w), "."),
         reverse = if ((K > 0) && !is.null(name) && !startsWith(name, "ilike_")) paste0("The sweep in the reverse order is made by ", function_text(field$reverse_sweep, w), "."), exact = draw$exact, term = paste0("e_{", x, "}"), constant = constant_symbol(x), from = from, to = to)
  })
  Zs = function(which) paste(vapply(one, function(o) paste0(o$constant, bracketed(o[[which]])), character(1)), collapse = " \\, ")
  pi_ratio = paste0("\\frac{", m$target, bracketed(m$y), "}{", m$target, bracketed(m$x), "}")
  q = function(to, from) paste0("q", bracketed(if (ratio == "independent") to else paste0(to, " \\mid ", from)))
  R = paste0(pi_ratio, if (ratio == "symmetric") "" else paste0(" \\, \\frac{", q(m$x, m$y), "}{", q(m$y, m$x), "}"), " \\, ", if (N == 1) "e" else "\\bar{e}")
  steps = unlist(lapply(one, function(o) o$steps), recursive = FALSE)
  if (many)
    steps = c(steps, list(paste0("$e = ", paste(vapply(one, function(o) o$term, character(1)), collapse = " \\, "), "$.")))
  body = c(document$paragraph(paste0("The exchange algorithm (Murray, Ghahramani and MacKay, 2006). The acceptance ratio needs $", Zs("from"), " / ", if (many) bracketed(Zs("to")) else Zs("to"), "$, which is not known. In its place is an estimate $e$ of it, made like this from $", m$x, "$ to $", m$y, "$:")),
           document$steps(steps), document$paragraph(c(vapply(one, function(o) o$note, character(1)), unlist(lapply(one, function(o) o$reverse)))))
  if (N > 1)
  {
    forward = paste0("$\\bar{e} = \\frac{1}{", N, "} \\sum_{i = 1}^{", N, "} e_{i}$, with $", listed_tex("e", N), "$ independent estimates made in this way.")
    if (noisy)
      body = c(body, document$paragraph(paste0("This is the noisy exchange algorithm (Alquier, Friel, Everitt and Boland, 2016): ", forward, " The average makes the move approximate.")))
    else
      body = c(body, document$paragraph(paste0("The estimate is averaged (Andrieu, Yildirim, Doucet and Chopin, 2021):")),
               document$steps(list(list("With probability $\\frac{1}{2}$:", forward),
                                   list("Otherwise:", paste0("Make $e_{1}$ in this way, and ", "$", listed_tex("e", N, 2), "$", if (N > 2) " independently", " in the same way but from $", m$y, "$ to $", m$x, "$ (the two exchanged everywhere above)."),
                                        paste0("$\\bar{e} = \\left[\\frac{1}{", N, "} \\left(\\frac{1}{e_{1}} + ", if (N == 2) "e_{2}" else paste0("\\sum_{i = 2}^{", N, "} e_{i}"), "\\right)\\right]^{-1}$.")))))
  }
  built_in = any(vapply(fields, function(f) !is.null(f$exact) && startsWith(paste0(function_name_of(f$exact), ""), "ilike_"), logical(1)))
  screened = !is.null(entry$screen)
  c(body, if (screened) screen_text(entry, prefix, m, w, ratio, rule, if (N == 1) "e" else "\\bar{e}") else
      c(document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")),
        document$display(c(paste0("R &= ", R), if (length(coins) == 0) paste0("\\alpha &= ", rule$tex))),
        if (length(coins) > 0) coin_decision(coins, m$x, m$y, entry, w)),
    document$paragraph(paste0(if (screened || (length(coins) > 0)) "" else paste0("With probability $\\alpha$, $", m$x, " \\leftarrow ", m$y, "$; otherwise $", m$x, "$ keeps its value."), if (ratio == "symmetric") "" else if (screened) "" else " $q$ is the density of the proposal.",
                              if (built_in) " The exact draws can be made only where the first parameter of the distribution is not negative; elsewhere the proposal is rejected." else "")),
    if (length(estimates) > 0) document$paragraph(paste0("$", m$target, "$ is here without ", factor_list(estimates, w), ": in this move $e$ is in ", if (length(estimates) == 1) "its" else "their", " place. So the distribution that the move leaves invariant is the one with the exact value of $1 / ", if (many) bracketed(Zs("from")) else Zs("from"), "$, whatever the estimate is. The estimate that is kept with the point is not used by this move, nor made again.")),
    if (!all(vapply(one, function(o) o$exact, logical(1)))) document$paragraph("Because the draws are approximate, so is the distribution that this move leaves invariant. It would be exact with exact draws, or nearly so with many sweeps."))
}

# --- conditional_smc(z, particles = P, sequence = split_merge(...)) ------------------------------------

describe_split_merge <- function(entry, w)
{
  document = w$document
  s = entry$split_merge
  extra = setdiff(names(entry), c("split_merge", "mh_factor_index"))
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  if (w$smc)
    bridges_in_sequence(w)
  known_settings(s, c("variable", "particles", "labels", "factors", "prior_factor", "anchors", "anneal", "resampling_scheme"), "split_merge")
  numbers = as.integer(s$factors)
  if (length(intersect(numbers, w$estimated_factors)) > 0)
    not_described("a factor that its variable enters is estimated")
  z = symbol_of(s$variable, w)
  P = number_tex(s$particles)
  A = number_tex(s$anchors)
  K = number_tex(s$labels)
  anneal = isTRUE(s$anneal)
  target = if (anneal) "\\rho" else "\\gamma"
  body = c(document$paragraph(paste0("The particle Gibbs split-merge sampler (Bouchard-", if (w$latex) "C\\^{o}t\\'e" else "C\u00f4t\u00e9", ", Doucet and Roth, 2017). $", z, "$ gives each of $n$ points one of the labels $1, \\ldots, ", K, "$. The points with the same label are a block, and the sampler draws again how the points of some blocks are divided. The weights and the parameters of the mixture are integrated out of ", factor_list(numbers, w), ", the factors that $", z, "$ enters.")),
           document$steps(list(
             paste0("Choose $", A, "$ different points $", listed_tex("a", s$anchors), "$, the anchors, uniformly and in a random order. Let $S$ be the set of all points that have the same label as one of the anchors, and $F$ the set of labels that no point outside $S$ has. At most $B = \\min\\left\\{", A, ", \\left|F\\right|\\right\\}$ blocks will be made. If $B = 1$, nothing changes and the move ends."),
             paste0("Put the $m$ points of $S$ in an order $s_{1}, \\ldots, s_{m}$: the anchors $", listed_tex("a", s$anchors), "$, and then the others in a uniformly random order."),
             paste0("Make $", P, "$ particles. Each will divide $s_{1}, \\ldots, s_{t}$ into blocks, for $t = 1, 2, \\ldots$ At $t = 1$ each has the single block $\\left\\{s_{1}\\right\\}$, and weight $W_{i} = 1 / ", P, "$. Particle 1 always divides these points as the current $", z, "$ does."),
             list("For $t = 2, \\ldots, m$:",
                  paste0("If $\\left(\\sum_{i} W_{i}^{2}\\right)^{-1} < ", number_tex(s$particles / 2), "$, resample as given below: set particle $i$ to a copy of particle $A_{i}$ for every $i$ at once, and $W_{i} = 1 / ", P, "$."),
                  paste0("For each particle $i$, the choices $c$ for $s_{t}$ are the blocks that the particle has and, if $t \\le ", A, "$ and it has fewer than $B$, a new block. Let $", target, "_{t}\\left(c\\right)$ be the value of $", target, "_{t}$ below when $s_{t}$ is put there, and $", target, "_{t - 1}$ its value at $t - 1$, before this."),
                  paste0("Weight: $W_{i} \\leftarrow W_{i} \\, \\sum_{c} ", target, "_{t}\\left(c\\right) / ", target, "_{t - 1}$. When all have been weighted, divide the weights by their sum."),
                  paste0("In each particle, put $s_{t}$ in $c$ with probability $", target, "_{t}\\left(c\\right) / \\sum_{c'} ", target, "_{t}\\left(c'\\right)$; for particle 1, put it where the current $", z, "$ has it.")),
             "Choose one particle, $i$ with probability $W_{i}$.",
             paste0("Give its blocks different labels, drawn uniformly from $F$. These are the new values of $", z, "$ for the points of $S$. The other points keep theirs."))),
           document$paragraph(paste0("The resampling keeps particle 1. It is ", gsub("\\bP\\b", P, conditional_scheme_text(if (is.null(s$resampling_scheme)) "systematic" else s$resampling_scheme), perl = TRUE), " $A_{1} = 1$.")),
           document$paragraph("For a division of $s_{1}, \\ldots, s_{t}$, the target is"),
           document$display(paste0("\\gamma_{t} &= \\frac{", K, "!}{\\left(", K, " - J\\right)!} \\, ", paste(vapply(numbers, function(k) paste0(factor_symbol(w$factor_names[k]), "^{\\left(t\\right)}"), character(1)), collapse = " \\, "))),
           document$paragraph(paste0("where the factors marked $\\left(t\\right)$ are those of a model that has only the points outside $S$, with their labels, and $s_{1}, \\ldots, s_{t}$, with a different label of $F$ for each block, and the data of these points alone. (Which labels are used makes no difference.) $J$ is the number of labels that these points have.")))
  if (anneal)
    body = c(body, document$paragraph("The sampler uses a sequence that brings in the target of the anchors gradually:"),
             document$display(paste0("\\rho_{t} &= \\begin{cases} 1 & \\text{if } t \\le ", A, " \\text{ and } m > ", A, " \\\\ \\gamma_{t} \\, \\gamma_{", A, "}^{\\zeta_{t} - 1} & \\text{otherwise} \\end{cases}, \\quad \\zeta_{t} = \\frac{t - ", A, "}{m - ", A, "} \\quad \\left(\\zeta_{t} = 1 \\text{ if } m = ", A, "\\right)")),
             document$paragraph(paste0("$\\gamma_{", A, "}$ is found for the particle's own division of the anchors.")))
  if (w$smc)
  {
    # (t numbers the targets of SMC here, and gamma_t is one of them)
    body = gsub("\\gamma", "\\eta", gsub("\\left(t\\right)", "\\left(h\\right)", gsub("_{t - 1}", "_{h - 1}", gsub("_{t}", "_{h}", body, fixed = TRUE), fixed = TRUE), fixed = TRUE), fixed = TRUE)
    for (change in list(c("$t = ", "$h = "), c("for $t = 1, 2", "for $h = 1, 2"), c("$t \\le ", "$h \\le "), c("$t - 1$", "$h - 1$"), c("{t - ", "{h - "), c("if } t ", "if } h ")))
      body = gsub(change[1], change[2], body, fixed = TRUE)
    raised = if (isTRUE(w$sequence$name %in% c("annealing", "tempering"))) intersect(numbers, w$sequence$raised) else integer(0)
    body = c(body, document$paragraph(if (length(raised) > 0) paste0("In $\\eta_{h}$ the value of ", factor_list(raised, w), " is raised to the power that it has in $\\gamma_{t}$, the current target of the SMC sampler.")
                                      else if (isTRUE(w$sequence$name %in% c("annealing", "tempering"))) "None of these factors is raised to a power by the annealing." else "The factors are those of $\\gamma_{t}$, the current target of the SMC sampler."))
  }
  body = c(body, document$paragraph(no_acceptance(w)))
  list(title = paste0("$", z, "$"), name = "split_merge", body = body)
}

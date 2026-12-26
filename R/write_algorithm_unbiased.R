# write_algorithm() for unbiased_MCMC(): pairs of coupled chains, how each move
# is coupled, and the estimate made from a pair. Written from
# MCMC::run_coupled_pair and coupled_step (src/mcmc.cpp) and
# ProposalKernel::coupled_proposals (src/proposal_kernel.cpp).

# the coupling of each proposal when none is asked for (the kernels' natural_coupling())
natural_couplings <- c(norm_rw = "reflection", mvnorm_rw = "reflection", langevin = "reflection", barker = "maximal", mirror = "maximal", hop = "maximal", pcn = "reflection", pcn_mala = "reflection", unif_rw = "maximal", mvunif_rw = "maximal",
                       hmc = "common", nuts = "common", normal_block = "common", dirichlet_block = "common", normal_invgamma_block = "common")

# how a move is coupled, as lines of the document
coupling_section <- function(entry, kind, w)
{
  text = move_coupling(entry, kind, w)
  # (the coupling of a proposal for a vector that is longer than the model uses: coupled_proposals())
  node = entry[[kind]]
  if (!is.list(node) || is.null(node$active_indicator))
    return(text)
  asked = if (is.null(entry$coupling)) "automatic" else entry$coupling$kind
  used = if ((asked == "automatic") && (node$type %in% names(natural_couplings))) natural_couplings[[node$type]] else asked
  k = symbol_of(node$active_indicator, w)
  c(text, if (used %in% c("common", "w2")) NULL
    else if (node$type == "hop") w$document$paragraph(paste0("The coupling is of the entries that are in the model. If $", k, "$ is not the same in the two chains, so that these are different entries, the two proposals are drawn independently of each other instead."))
    else w$document$paragraph(paste0("The coupling is of proposals for all the entries, as if they were all in the model. Each chain then uses only the values for the entries that its own $", k, "$ puts in the model, and keeps the others."))) 
}
move_coupling <- function(entry, kind, w)
{
  document = w$document
  if (any(particle_moves %in% names(entry)))
    return(particle_coupling(entry, w))
  refused = intersect(c("multiple_try", "delayed_rejection", "split_merge", "annealed", "averaged", "involution"), names(entry))
  if (length(refused) > 0)
    stop("write_algorithm: unbiased_MCMC() stops for this algorithm: a move with ", refused[1], " cannot be coupled.", call. = FALSE)
  given = entry$coupling
  exchange = !is.null(entry$exchange)
  screens = length(entry$screen)
  if (exchange && (identical(given$accept, "maximal") || isTRUE(given$kind %in% c("gcrn", "gcrefl"))))
    stop("write_algorithm: unbiased_MCMC() stops for this algorithm: this coupling is not for an exchange move.", call. = FALSE)
  if ((screens > 0) && (length(setdiff(unlist(entry$screen), w$target_factors)) > 0))
    stop("write_algorithm: unbiased_MCMC() stops for this algorithm: a screen with a surrogate, a factor that is not in the target, is not available for pairs of chains.", call. = FALSE)
  if ((screens > 0) && identical(given$accept, "maximal"))
    stop("write_algorithm: unbiased_MCMC() stops for this algorithm: a coupling with accept = maximal is not for a move with a screen.", call. = FALSE)
  asked = if (is.null(given)) "automatic" else given$kind
  mark = if (asked == "automatic") " (default)" else ""
  head = function(name) document$paragraph(paste0("Coupling of the two chains, ", name, mark, ":"))
  # (decide_by_stages(): the uniforms are taken in order from a list that the two chains share)
  metropolis = is.null(entry$acceptance) || identical(entry$acceptance$rule, "metropolis")
  accept = document$paragraph(c(
    if (exchange) "The draws for the estimate of the ratio are made with the same random numbers in both chains, each with its own current and proposed values: so they are equal where the chains and their proposals are.",
    if (screens == 0) "Both chains use the same uniform number to accept or reject, each with its own $\\alpha$."
    else if ((screens == 1) || !metropolis) "At each stage both chains use the same uniform number, each with its own $\\alpha_{k}$. One can be rejected at an earlier stage than the other."
    else "The uniform numbers of the stages come from one list, which is the same for both chains. Each chain takes the next number of the list at its first stage, and at each later stage where its $R_{k}$ is below 1 (elsewhere the stage is passed without one). One can be rejected at an earlier stage than the other."))
  if (identical(given$accept, "maximal"))
    accept = c(document$paragraph("The decisions are coupled too, so that the coupling of the whole step is maximal. One uniform number $a \\sim \\mathcal{U}\\left(0, 1\\right)$ is drawn for both chains. The chain at $x$ accepts $x'$ if $a_{x} \\le \\alpha$, its own acceptance probability, with"),
               document$display(c("a_{x} &= \\begin{cases} a \\, r_{x} & \\text{if } x' = y' \\\\ a + \\left(1 - a\\right) r_{x} & \\text{if not} \\end{cases}", "r_{x} &= \\min\\left\\{1, \\frac{q\\left(x' \\mid y\\right)}{q\\left(x' \\mid x\\right)}\\right\\}")),
               document$paragraph("where $q\\left(\\cdot \\mid x\\right)$ is the density of the proposal from $x$, and the chain at $y$ does the same with $x$ and $y$ exchanged."))
  else if (!is.null(given$accept) && !identical(given$accept, "common"))
    not_described(paste("the coupling of its decisions, accept =", given$accept))
  if (!is.null(entry$m_elements))
  {
    mode = if (asked == "automatic") "maximal" else asked
    text = switch(mode,
                  maximal = "Element by element, the two chains' draws come from a maximal coupling of their two distributions, so that they are equal with the largest possible probability.",
                  common = "Element by element, the two chains' draws are the same quantile of each chain's distribution (common random numbers).",
                  maximal_then_common = "Element by element, the two chains' draws come from a maximal coupling of their two distributions, until the first element whose two values then differ; after it, they are the same quantile of each chain's distribution.",
                  not_described(paste("the coupling", mode, "of a move on elements")))
    walk = entry$m_elements$type %in% c("norm_rw", "unif_rw", "flip")
    return(c(head(paste0("by ", document$code(mode))), document$paragraph(paste0(text, if (walk) " Both chains use the same uniform number to accept or reject the new value of an element, each with its own $\\alpha$." else ""))))
  }
  node = entry[[kind]]
  type = if (is.list(node)) node$type else "function"
  if (kind == "imh_proposal")
  {
    if (!(asked %in% c("automatic", "maximal", "common")))
      not_described(paste("the coupling", asked))
    return(c(head("one draw for both"), document$paragraph("The proposal does not depend on the current value, so one draw of it is proposed to both chains."), accept))
  }
  if (type %in% pdmp_moves)
    return(pdmp_coupling(entry, kind, w))
  natural = if (type == "function") "maximal" else if (type %in% names(natural_couplings)) natural_couplings[[type]] else not_described(paste("the coupling of", type))
  used = if (asked == "automatic") natural else asked
  x = if (length(entry$transform) > 0) "z" else "x"
  if (used == "w2")
    return(c(head(paste0("by ", document$code("w2"))),
             document$paragraph("Both chains make their trajectory with the same random numbers. The point that each takes from its trajectory is then coupled by optimal transport (Xu, Fjelde, Sutton and Ge, 2021). Let $p_{i}$ and $q_{j}$ be the probabilities with which the chains take the points $x_{i}$ and $y_{j}$ of their trajectories, and find the matrix $P$ with"),
             document$display("P &= \\arg \\min \\sum_{i, j} P_{ij} \\left\\|x_{i} - y_{j}\\right\\|^{2}, && P_{ij} \\ge 0, \\quad \\sum_{j} P_{ij} = p_{i}, \\quad \\sum_{i} P_{ij} = q_{j}"),
             document$paragraph("If the first chain takes $x_{i}$, the second takes $y_{j}$ with probability $P_{ij} / p_{i}$.")))
  if (used == "common")
    return(c(head(paste0("by ", document$code("common"))),
             document$paragraph(paste0("Both chains make the move with the same random numbers", if (type == "nuts") ", all of them." else ", in the proposal and in the accept step.", " This brings the chains close, but does not make them meet."))))
  if (used == "maximal")
  {
    eta = if (is.null(given$eta)) 1 else given$eta
    return(c(head(paste0("by ", document$code("maximal"))),
             document$paragraph(paste0("With $q\\left(\\cdot \\mid x\\right)$ and $q\\left(\\cdot \\mid y\\right)$ the densities of the proposals from the two chains' current values, $x$ and $y$", if (x == "z") " (on the transformed scale)" else "", if (eta == 1) "" else paste0(", and $\\eta = ", number_tex(eta), "$"), ":")),
             maximal_coupling_steps(eta, document),
             accept))
  }
  if (!(used %in% c("reflection", "gcrn", "gcrefl")))
    not_described(paste("the coupling", used))
  # (a covariance that depends on the point: hop's)
  if (type == "hop")
    return(gradient_coupling_of_hop(given, used, x, head, accept, w))
  covariance = switch(type, norm_rw = "h^{2} \\, \\mathbf{I}", pcn = "\\left(1 - \\rho^{2}\\right) C", pcn_mala = "\\frac{8 \\delta}{\\left(2 + \\delta\\right)^{2}} \\, S_{0}", "s \\, C")
  reflection = list(
    paste0("Draw $\\xi \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$ and $u \\sim \\mathcal{U}\\left(0, 1\\right)$. Propose $x' = \\nu_{x} + L \\, \\xi$."),
    "If $\\Delta = 0$ or $u \\le \\exp\\left(\\frac{1}{2} \\left\\|\\xi\\right\\|^{2} - \\frac{1}{2} \\left\\|\\xi + \\Delta\\right\\|^{2}\\right)$, propose $y' = x'$.",
    "Otherwise propose $y' = \\nu_{y} + L \\left(\\xi - 2 \\, e \\, e^{\\top} \\xi\\right)$, with $e = \\Delta / \\left\\|\\Delta\\right\\|$.")
  setting = document$paragraph(paste0("The proposals from the two chains' current values are $\\mathcal{N}\\left(\\nu_{x}, S\\right)$ and $\\mathcal{N}\\left(\\nu_{y}, S\\right)$", if (x == "z") ", on the transformed scale" else "",
                                      ", with $S = ", covariance, "$ and ", if (type %in% c("langevin", "pcn", "pcn_mala")) "$\\nu$ the mean of the proposal above" else "$\\nu$ the current value", if (type == "pcn_mala") " ($S_{0}$ is the matrix that is called $S$ there)" else "", ". Let $S = L L^{\\top}$ (Cholesky) and $\\Delta = L^{-1} \\left(\\nu_{x} - \\nu_{y}\\right)$."))
  if (used == "reflection")
    return(c(head(paste0("by ", document$code("reflection"))), setting, document$steps(reflection), accept))
  distance = if (is.null(given$switch)) 1 else given$switch
  lines = if (used == "gcrn") c("\\xi_{x} &= \\xi - n_{x} n_{x}^{\\top} \\xi + \\zeta \\, n_{x}", "\\xi_{y} &= \\xi - n_{y} n_{y}^{\\top} \\xi + \\zeta \\, n_{y}")
          else c("\\xi_{x} &= \\xi - e_{x} e_{x}^{\\top} \\xi + \\zeta \\, e_{x}", "\\tilde{\\xi} &= \\xi - 2 \\, e \\, e^{\\top} \\xi", "\\xi_{y} &= \\tilde{\\xi} - e_{y} e_{y}^{\\top} \\tilde{\\xi} + \\zeta \\, e_{y}")
  c(head(paste0("by ", document$code(used))), setting,
    document$paragraph(paste0("If $\\left\\|\\Delta\\right\\| > ", number_tex(distance), "$, draw $\\xi \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$ and $\\zeta \\sim \\mathcal{N}\\left(0, 1\\right)$, and propose $x' = \\nu_{x} + L \\, \\xi_{x}$ and $y' = \\nu_{y} + L \\, \\xi_{y}$, with")),
    document$display(lines),
    document$paragraph(paste0("Here $n_{x}$ is $L^{\\top} \\nabla \\log \\pi$ at $x$, divided by its length, and $n_{y}$ the same at $y$", if (used == "gcrefl") ". $e = \\Delta / \\left\\|\\Delta\\right\\|$, and $e_{x}$ is the part of $n_{x}$ orthogonal to $e$, divided by its length ($e_{y}$ from $n_{y}$)" else "", ". (A vector of length 0 is left as 0.)")),
    document$paragraph("If the chains are closer than that, use the reflection coupling, which can make them meet:"), document$steps(reflection), accept)
}

# gradient_draw() with covariances that differ between the chains
gradient_coupling_of_hop <- function(given, used, x, head, accept, w)
{
  document = w$document
  if (used != "gcrn")
    stop("write_algorithm: coupling = ", used, " is not for hop, so the run would stop.", call. = FALSE)
  distance = if (is.null(given$switch)) 1 else given$switch
  c(head(paste0("by ", document$code("gcrn"))),
    document$paragraph(paste0("The proposals from the two chains' current values are $\\mathcal{N}\\left(x, S_{x}\\right)$ and $\\mathcal{N}\\left(y, S_{y}\\right)$", if (x == "z") ", on the transformed scale" else "", ", each with the covariance of the proposal above at its own point. Let $S_{x} = L_{x} L_{x}^{\\top}$ and $S_{y} = L_{y} L_{y}^{\\top}$ (Cholesky). If $\\min\\left\\{\\left\\|L_{x}^{-1} \\left(x - y\\right)\\right\\|, \\left\\|L_{y}^{-1} \\left(x - y\\right)\\right\\|\\right\\} > ", number_tex(distance), "$, draw $\\xi \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$ and $\\zeta \\sim \\mathcal{N}\\left(0, 1\\right)$, and propose")),
    document$display(c("x' &= x + L_{x} \\left(\\xi - n_{x} n_{x}^{\\top} \\xi + \\zeta \\, n_{x}\\right)", "y' &= y + L_{y} \\left(\\xi - n_{y} n_{y}^{\\top} \\xi + \\zeta \\, n_{y}\\right)")),
    document$paragraph("Here $n_{x}$ is $L_{x}^{\\top} \\nabla \\log \\pi$ at $x$, divided by its length, and $n_{y}$ is $L_{y}^{\\top} \\nabla \\log \\pi$ at $y$, divided by its length. (A vector of length 0 is left as 0.)"),
    document$paragraph("If the chains are closer than that, use the maximal coupling, which can make them meet. With $q\\left(\\cdot \\mid x\\right)$ the density of the proposal from $x$:"),
    maximal_coupling_steps(1, document), accept)
}
maximal_coupling_steps <- function(eta, document)
{
  e = if (eta == 1) "" else "\\eta \\, "
  document$steps(list(
    "Draw $x' \\sim q\\left(\\cdot \\mid x\\right)$ and $u \\sim \\mathcal{U}\\left(0, 1\\right)$.",
    if (eta == 1) "If $u \\le q\\left(x' \\mid y\\right) / q\\left(x' \\mid x\\right)$, propose $y' = x'$."
    else "If $u \\le \\min\\left\\{\\eta, q\\left(x' \\mid y\\right) / q\\left(x' \\mid x\\right)\\right\\}$, propose $y' = x'$.",
    paste0("Otherwise draw $y' \\sim q\\left(\\cdot \\mid y\\right)$ and $v \\sim \\mathcal{U}\\left(0, 1\\right)$ until $v > ", e, "q\\left(y' \\mid x\\right) / q\\left(y' \\mid y\\right)$, and propose the last $y'$.")))
}

describe_unbiased_mcmc <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  mark = function(argument) default_mark(argument, w)
  estimator = run$settings$estimator
  mark_estimator = function(key) if (!is.null(estimator[[key]]) || (key %in% w$given)) "" else " (default)"
  k = run$burn_in; m = run$length; L = run$lag
  # (some factors at a power that each pair holds: path_sampling() says which, or it is in the initial values)
  alone = is.null(w$held) && !is.null(recipe$ilike_held_annealing)
  if (alone)
  {
    w$held = held_powers(recipe$ilike_held_annealing, recipe, w)
    w$pi = "\\pi_{\\lambda}"
    w$pi_tilde = "\\tilde{\\pi}_{\\lambda}"
  }

  add(document$heading("Target"))
  add(document$paragraph("Pairs of coupled Markov chains are run on the distribution of the parameters $X$ whose density is proportional to"))
  add(document$display(paste0(w$pi, "\\left(X\\right) &\\propto ", target_product(w))))
  add(factor_items(w))
  if (alone)
    add(document$paragraph("$\\lambda$ is the power given in the initial values of the pair, and stays the same."))
  add(notation_sentence(w))

  add(document$heading("Settings"))
  budgeted = !is.null(run$budget)
  add(document$items(c(
    if (budgeted) c(paste0("Workers: $M = ", number_tex(run$workers), "$. They are independent."), paste0("Budget of each worker: $B = ", number_tex(run$budget), "$ steps of one chain (a coupled step counts as two)"))
    else paste0("Number of pairs: $P = ", number_tex(run$pairs), "$", mark("pairs"), if (run$pairs > 1) ". They are independent." else ""),
    paste0("Lag: $L = ", number_tex(L), "$", mark_estimator("lag")),
    paste0("Burn-in: $k = ", number_tex(k), "$", mark_estimator("burn_in")),
    paste0("Length: $m = ", number_tex(m), "$", if (is.null(estimator$length) && !("length" %in% w$given)) " (default: the burn-in)" else ""),
    if (!is.null(run$cap)) paste0("Cap on the meeting time: $T = ", number_tex(run$cap), "$"),
    seed_item(run))))

  order = recipe$order_of_mcmc
  if (length(order) == 0)
    stop("write_algorithm: the algorithm has no moves, so unbiased_MCMC() cannot run it.", call. = FALSE)
  # each move, with its coupling after it (a move that is not written has none)
  position = c(0, 0, 0, 0)
  moves = describe_moves(recipe, order, w)
  for (j in seq_along(order))
  {
    kind = move_kinds[order[j]]
    position[order[j]] = position[order[j]] + 1
    if (is.null(moves[[j]]$name))
      next
    coupled = tryCatch(coupling_section(recipe[[kind]][[position[order[j]]]], kind, w), ilike_not_described = function(e)
    {
      w$add_missing(paste("the coupling of move", j), conditionMessage(e))
      document$paragraph("The coupling of the two chains is not written out (see \"Not described\").")
    })
    moves[[j]]$body = c(moves[[j]]$body, coupled)
  }
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  sweep = sweep_steps(length(moves), setdiff(seq_along(moves), skipped), run$weights)
  random = (length(moves) > 1) && !is.null(run$weights$func)

  start = if (!is.null(w$start_text)) w$start_text else if (run$tau_one)
    "Draw $X_{0}$ and $Y_{0}$ independently from the proposal of move 1, which does not depend on the current value (parameters that it does not draw are as at the start of a chain)."
  else if ((length(run$initial_values) > 0) && (length(unique(run$initial_values)) > 1))
    "Start $X$ and $Y$ at the initial values given for the two chains of the pair: $X_{0}$ and $Y_{0}$."
  else if (length(run$initial_values) > 0)
    paste0(sub("^Start", "Start both chains", sub(" for the chain", "", initial_step(within_run(run, initial_values = run$initial_values[1]), w, w$add_missing))), " These are $X_{0}$ and $Y_{0}$.")
  else
    paste0(sub("^Draw \\$X\\$", "Draw $X_{0}$ and $Y_{0}$ independently", initial_step(run, w, w$add_missing)))
  first = if (run$tau_one)
    "Make $X_{1}$ from $X_{0}$ by move 1 with $Y_{0}$ as the proposed value, so that the chains can meet at once."
  else paste0("For $t = 1, \\ldots, L$: make $X_{t}$ from $X_{t - 1}$ by the moves below, one chain alone.")

  add(document$heading("Algorithm"))
  add(document$paragraph(if (budgeted) "A pair of chains $X$ and $Y$ is run like this:" else if (run$pairs > 1) "For each pair of chains $X$ and $Y$:" else "The pair of chains $X$ and $Y$:"))
  steps = list(start, first,
    list("For $t = L, L + 1, \\ldots$:",
         paste0("Stop this loop if $X_{t} = Y_{t - L}$: the chains have met, at the meeting time $\\tau = t$."),
         if (is.null(run$cap)) NULL else "Stop the pair, unmet, if $t = T$.",
         "Make $\\left(X_{t + 1}, Y_{t - L + 1}\\right)$ from $\\left(X_{t}, Y_{t - L}\\right)$ by the moves below, coupled."),
    "For $t = \\tau + 1, \\ldots, m$ (if $\\tau < m$): make $X_{t}$ from $X_{t - 1}$, one chain alone.")
  add(document$steps(lapply(steps, function(s) if (is.list(s)) Filter(Negate(is.null), s) else s)))
  add(document$paragraph(if (length(moves) == 1) "One step of a chain is move 1."
                         else if (random) "One step of a chain is one of the moves, drawn at random (the same one for both chains when they are coupled):" else "One step of a chain is these moves in turn:"))
  if (length(moves) > 1)
    add(document$steps(sweep))
  unmoved = recipe$unmoved_variables
  if (length(unmoved) > 0)
    add(document$paragraph(paste0("No move changes $", paste(vapply(unmoved, symbol_of, character(1), w = w), collapse = "$, $"), "$: the two chains must start at the same value of it.")))
  add(unnormalised_note(run, w))
  if (length(intersect(w$target_factors, w$estimated_factors)) > 0)
    add(document$paragraph(paste0("The likelihood ", factor_list(intersect(w$target_factors, w$estimated_factors), w), " is estimated. In a coupled step the two chains' estimates use the same random numbers, and the chains have met only when their estimates are equal too.")))

  add(document$heading("The estimate"))
  add(document$paragraph("For a function $h$ of the parameters, one pair gives"))
  add(document$display(c("H &= \\frac{1}{m - k + 1} \\left(\\sum_{t = k}^{m} h\\left(X_{t}\\right) + \\sum_{t = k + L}^{\\tau - 1} v_{t} \\left(h\\left(X_{t}\\right) - h\\left(Y_{t - L}\\right)\\right)\\right)",
                         "v_{t} &= \\left\\lfloor \\frac{t - k}{L} \\right\\rfloor - \\left\\lceil \\frac{\\max\\left\\{L, t - m\\right\\}}{L} \\right\\rceil + 1")))
  add(document$paragraph(paste0("The second sum is 0 if $\\tau \\le k + L$. The expected value of $H$ is that of $h\\left(X\\right)$ under $", w$pi, "$, whatever the starting points, provided that $X_{0}$ and $Y_{0}$ have the same distribution",
                                if (budgeted) "." else ". The estimate is the average of $H$ over the pairs, and its standard error comes from their spread.")))
  if (budgeted)
    add(document$paragraph("Each worker runs pairs one after another. The cost of a pair is $L + 2 \\left(\\tau - L\\right) + \\max\\left\\{0, m - \\tau\\right\\}$. The worker's first pair is always kept; a later one is kept if the total cost up to and including it is at most $B$, and the first that is not ends the worker's run, as does having too little left for the cheapest pair ($\\tau = L$). The estimate is the average over the workers of the average of $H$ over each one's kept pairs (not the average over all the pairs together, which would be biased)."))
  if (!is.null(run$cap))
    add(document$paragraph("If any pair stops unmet there is no unbiased estimate. (Treating such a pair as met at $T$ gives a biased one.)"))

  add(move_sections(moves, w, skipped))
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "mcmc_thin", "mcmc_burn_in", "kernel_only_moves", "ilike_tau_one", "ilike_held_annealing", "ilike_starts_are_draws", "annealing_from"),
                    c("mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target"), "unbiased_MCMC")
  out
}

within_run <- function(run, ...)
{
  changes = list(...)
  run[names(changes)] = changes
  run
}

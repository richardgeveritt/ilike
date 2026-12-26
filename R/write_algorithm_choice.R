# write_algorithm(): the proposals of a move that are made of others or of a proximal
# map: choose([...]) (ChoiceProposalKernel and ChoiceAdaptor) and
# langevin(..., prox = ...) (ProximalLangevinProposalKernel).

# langevin(x, C, s, prox = prior | user(f, factors = [...]))
proximal_langevin <- function(a, m, w)
{
  node = m$entry$langevin_prox
  known_settings(node, c("function", "gradient", "factors"), "its proximal map")
  if (is_given(a, "spsa_c") || !is.null(argument(a, "subsample")))
    not_described("a proximal map with an estimate of the gradient")
  argument(a, "zero_variance")
  argument(a, "proximal")
  argument(a, "expanded_mean")
  C = argument(a, "cov")
  if (is.matrix(C) && any(C[row(C) != col(C)] != 0))
    stop("write_algorithm: langevin(..., prox = ...) needs a diagonal covariance matrix, so the run would stop.", call. = FALSE)
  if (length(intersect(m$adapted, c("the particles", "am", "rb_am", "scaled_am"))) > 0)
    not_described("a proximal map, with an adaptation of the covariance matrix")
  g = gaussian_scale(a, m, w)
  x = m$x
  prior = !is.null(node$gradient)
  factors = as.integer(unlist(node$factors))
  smooth = paste0("\\log ", m$target, bracketed(x), if (prior || (length(factors) > 0)) paste0(" + h", bracketed(x)) else "")
  h = if (prior) paste0("$h", bracketed(x), "$ is minus the log density of the statements of the model that give $", x, "$ a Laplace, exponential or uniform distribution (outside the range of an exponential or uniform one $h = \\infty$; its gradient is 0 for the uniform)")
      else if (length(factors) > 0) paste0("$h", bracketed(x), "$ is minus the logarithm of ", factor_list(factors, w), if (length(factors) > 1) ", multiplied together", if (w$smc) ", as in the target" else "")
  map = if (prior) paste0("\\operatorname{prox}_{\\lambda}\\left(v\\right) &= \\operatorname{argmin}_{u} \\left(h\\left(u\\right) + \\sum_{i} \\frac{\\left(u_{i} - v_{i}\\right)^{2}}{2 \\lambda_{i}}\\right)")
  list(lines = c(paste0("v &= ", x, " + \\frac{s}{2} \\, C \\, \\nabla ", if (prior || (length(factors) > 0)) paste0("\\left(", smooth, "\\right)") else smooth),
                 "\\lambda_{i} &= \\frac{s}{2} \\, C_{i i}", map, paste0(m$y, " &\\sim ", normal_tex("\\operatorname{prox}_{\\lambda}\\left(v\\right)", "s \\, C"))),
       where = g$where,
       text = c(paste0("This is the proximal form of the Langevin proposal (Pereyra, 2016): a part of the target is taken by its proximal map and not by its gradient. ", if (!is.null(h)) paste0(h, ". "), gradient_note(m)),
                if (!prior) paste0("$\\operatorname{prox}_{\\lambda}\\left(v\\right)$ is the value of ", function_text(node[["function"]], w), " at $v$ and $\\lambda$", if (length(factors) == 0) ". The file names no factors that it covers, so the gradient is that of the whole target." else "."),
                if (prior && w$smc) "$h$ is as in the model at every target."),
       ratio = "density")
}

# choose([q_1, ..., q_K], cost = ..., change = ..., smc_adapt = [...]): the rest of the move
describe_choice <- function(node, entry, kind, prefix, m, w, rule, coins, kernel)
{
  document = w$document
  if (!w$smc)
    stop("write_algorithm: choose([...]) is tuned from the particles of SMC(), so the run would stop.", call. = FALSE)
  if (kernel || (length(coins) > 0) || (length(intersect(names(entry), c("multiple_try", "delayed_rejection", "screen", "exchange", "annealed", "averaged", "subspace"))) > 0))
    not_described("choose with another acceptance step than that of Metropolis and Hastings")
  K = length(node$components)
  costs = rep(1, K)
  parts = lapply(seq_len(K), function(k)
  {
    one = list2env(as.list(m))
    component = node$components[[k]]
    a = bound_arguments(component, kind, w$constants)
    one$type = a$name
    adaptor = if (is.null(node$component_smc_adaptors)) NULL else node$component_smc_adaptors[[k]]
    if (length(adaptor) == 0)
      adaptor = NULL
    one$entry = entry
    one$entry[[kind]] = component
    one$entry$smc_adaptor = adaptor
    types = smc_adaptation_types(adaptor)
    one$adapted = if (any(types %in% c("gaussian", "low_rank"))) "the particles"
    check_written_adaptors(a$name, list(), adaptor)
    template = proposal_templates[[a$name]]
    if (is.null(template))
      not_described(paste("one of its proposals is", a$name))
    p = template(a, one, w)
    # (as make_choice_proposal())
    if (a$name %in% c("hmc", "hug"))
      costs[k] <<- 1 + if (!is.null(a$values$steps) && is_given(a, "steps")) a$values$steps else max(1, min(floor(a$values$length / a$values$step + 0.5), if (is.null(a$values$max_steps) || !is_given(a, "max_steps")) Inf else a$values$max_steps))
    else if (a$name %in% c("langevin", "barker", "hop", "pcn_mala"))
      costs[k] <<- 2
    unused_arguments(a)
    if ((p$ratio == "none") || (length(p$steps) > 0) || !is.null(p$moved) || !is.null(p$after))
      not_described(paste("one of its proposals is this form of", a$name))
    ratio = if (p$ratio %in% c("symmetric", "density")) paste0("\\frac{", m$target, bracketed(m$y), if (p$ratio == "density") paste0(" \\, q", bracketed(paste0(m$x, " \\mid ", m$y))), "}{", m$target, bracketed(m$x), if (p$ratio == "density") paste0(" \\, q", bracketed(paste0(m$y, " \\mid ", m$x))), "}") else p$ratio
    c(document$paragraph(paste0("Proposal ", k, ", ", document$code(a$name), if (is.null(p$head)) ":" else paste0(". ", p$head))), document$display(p$lines),
      if (length(p$where) > 0) document$items(p$where), unlist(lapply(p$text, document$paragraph)),
      document$paragraph("Its acceptance ratio is"), document$display(paste0("R &= ", ratio)),
      if (p$ratio == "density") document$paragraph("with $q$ the density of this proposal."),
      if (!is.null(adaptor)) c(smc_adaptation(adaptor, one, w),
        if ("esjd" %in% types) document$paragraph("In this adaptation, only the particles that used this proposal when the move was made have a $\\Lambda_{j}$; for the others $\\omega_{j} = 0$. If no particle used it, the values stay as they are.")))
  })
  if (!is.null(node$cost))
    costs = node$cost
  change = if (is.null(node$change)) 0.1 else node$change
  score = paste0("\\alpha \\left\\|", m$y, " - ", m$x, "\\right\\|_{V}^{2}")
  c(document$paragraph(paste0("The move has ", K, " proposals. Each particle $i$ uses one of them, number $\\iota_{i}$, every time that it makes the move at a target.")),
    unlist(parts),
    document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ", with the $R$ of the proposal used:")),
    document$display(paste0("\\alpha &= ", rule$tex)),
    document$paragraph(paste0("With probability $\\alpha$, $", m$x, " \\leftarrow ", m$y, "$; otherwise $", m$x, "$ keeps its value.")),
    unlist(lapply(c(factors_sentence(entry, prefix, w, "$R$"), several_proposals_note(entry, kind, w)), document$paragraph)),
    document$paragraph("The numbers $\\iota_{i}$ are found just before the moves at each target, after the resampling:"),
    document$steps(list(paste0("The first time, draw each $\\iota_{i}$ uniformly from $1, \\ldots, ", K, "$, independently."),
      list("Later:", values_drawn_again("P", "\\omega_{j}"), "At once for all $i$, set $\\iota_{i} \\leftarrow \\iota_{b_{i}}$.",
           paste0("For each $i$, independently: with probability $", number_tex(change), "$", if (is.null(node$change)) " (default)" else "", ", change $\\iota_{i}$ to one of the other numbers", if (K > 2) ", each as likely as the others" else "", ".")))),
    document$paragraph(paste0("Here $\\omega_{j} = \\Lambda_{j} / \\sum_{k} \\Lambda_{k}$ (or $1 / P$ if the sum is 0). $\\Lambda_{j}$ says how far particle $j$ went for the work done, when it was moved the last time: it is the average of $", score, "$ over the $N$ times that it made this move, divided by the cost $d_{k}$ of its proposal $k = \\iota_{j}$. Here $", m$x, "$ is the value before and $", m$y, "$ the proposed one.")),
    document$items(paste0("Costs", if (is.null(node$cost)) " (default: 1 for a random walk, 2 for a proposal that uses the gradient once, and one more than the number of steps for hmc and hug)" else "", ": $d = \\left(", paste(vapply(costs, number_tex, character(1)), collapse = ", "), "\\right)$")),
    document$paragraph("$\\left\\|\\eta\\right\\|_{V}^{2} = \\sum_{k} \\eta_{k}^{2} / V_{k}$, with $V_{k}$ the variance of element $k$ of $" %+% m$x %+% "$ over the weighted particles, before they are resampled, at the target where that move was made (the sum over $i$ of $W_{i}$ times the squares of their distances from the weighted mean). A variance of 0 counts as 1."))
}

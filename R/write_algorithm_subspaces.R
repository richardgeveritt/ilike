# write_algorithm(): active subspaces, subspace s = active_subspace(theta, ...), the
# moves on their two blocks, smc_adapt = low_rank(s), and the points T of
# integrate theta with is(..., as = T) with their reprojection. Written from
# SubspaceBasis, SubspaceTransformComponent, PCNProposalKernel,
# PCNLangevinProposalKernel, ProposalKernel::with_fresh_inactive, LowRankSMCAdaptor,
# ReprojectTransformation and SMCMCMCMove::share_initial_active_parts (src/).

# the symbols of the subspace called name
subspace_symbols <- function(name, w)
{
  nodes = w$recipe$subspaces
  found = Filter(function(s) identical(s$name, name), nodes)
  if (length(found) == 0)
    stop("write_algorithm: the algorithm has no subspace ", name, ", so the run would stop.", call. = FALSE)
  node = found[[1]]
  if (length(node$prior_covariance) > 0)
    node$prior_covariance = matrix(node$prior_covariance, length(node$prior_mean))
  one = length(nodes) == 1
  tag = paste0("\\mathrm{", gsub("_", "\\\\_", name), "}")
  theta = symbol_of(node$variable, w)
  part = function(sub) paste0(if (grepl("_", theta, fixed = TRUE)) paste0("\\left[", theta, "\\right]") else theta, "_{", sub, "}")
  points = if (length(node$points) > 0) node$points else 0
  list(node = node, name = name, theta = theta, points = points, gaussian = length(node$prior_covariance) > 0,
       Q = if (one) "Q" else paste0("Q_{", tag, "}"), B = if (one) "Q_{\\perp}" else paste0("Q_{", tag, "\\perp}"),
       c = if (one) "c" else paste0("c_{", tag, "}"), Sigma = if (one) "\\Sigma" else paste0("\\Sigma_{", tag, "}"), G = if (one) "G" else paste0("G_{", tag, "}"),
       k = if (one) "k" else paste0("k_{", tag, "}"),
       active = part(if (one) "Q" else tag), inactive = part(if (one) "\\perp" else paste0(tag, "\\perp")))
}
subspace_adaptive <- function(s) s$node$estimate == "adaptive"
subspace_reprojected <- function(s, w)
  Filter(function(t) identical(t$type, "reproject") && identical(t$subspace, s$name), w$recipe$transformations)
subspace_gain <- function(s) paste0(s$G, " = ", s$Sigma, " ", s$Q, " \\left(", s$Q, "^{\\top} ", s$Sigma, " ", s$Q, "\\right)^{-1}")

# x' given that its active coordinates are those of x: the prior given them
subspace_draw <- function(s, at, rho = NULL, xi = "\\xi")
{
  m = paste0(s$c, " + ", s$G, " ", s$Q, "^{\\top} \\left(", at, " - ", s$c, "\\right)")
  noise = paste0(xi, " - ", s$G, " ", s$Q, "^{\\top} ", xi)
  if (is.null(rho)) paste0(m, " + ", noise) else list(mean = m, noise = noise)
}

# --- what a sampler does with its subspaces -----------------------------------------------

# the steps that go into the list of the algorithm: at the start, before the
# weights and after them; the reasons that there is none
subspace_plan <- function(run, w, sequence = NULL, kernel_sampler = FALSE)
{
  recipe = run$recipe
  if (length(recipe$subspaces) == 0)
    return(NULL)
  if (kernel_sampler)
    not_described("an active subspace beside a kernel")
  if (length(setdiff(vapply(recipe$transformations, function(t) t$type, character(1)), "reproject")) > 0)
    not_described("a transformation other than reproject")
  if (w$smc && !is.null(sequence) && !(sequence$name %in% c("annealing", "parameter")))
    not_described(paste("an active subspace with the sequence", sequence$name))
  start = before = after = character(0)
  sections = character(0)
  # (the vectors' subspaces are estimated before any reprojection)
  for (node in recipe$subspaces)
  {
    s = subspace_symbols(node$name, w)
    known_settings(node, c("name", "variable", "k", "k_ess", "estimate", "draws", "points", "prior_mean", "prior_covariance"), paste("the subspace", node$name))
    the = paste0("the subspace of $", s$theta, "$", if (length(recipe$subspaces) == 1) "" else paste0(" called ", w$document$code(s$name)))
    if (s$points > 0)
    {
      inside = node_of_points(s, w)$parameters$anneal
      if (w$smc && (!identical(sequence$name, "annealing") || !identical(inside, "inside")))
        not_described("a subspace of points whose likelihoods are not annealed inside the average")
      moved = subspace_reprojected(s, w)
      if (length(moved) > 0)
      {
        early = is.null(moved[[1]]$order) || (moved[[1]]$order == "before_weighting")
        # (before the weights: that of the first target is on the particles as they were drawn)
        if (!early)
          start = c(start, "Reproject the particles, as described below, with equal weights for the particles and for the rows.")
        text = "Reproject the particles, as described below"
        if (early) before = c(before, paste0(text, ". They are still the weighted particles of $\\gamma_{t - 1}$ (at $t = 1$, those just drawn, with $\\lambda = 0$)."))
        else after = c(after, paste0(text, ". They are now the weighted particles of $\\gamma_{t}$."))
      }
      else
      {
        if (subspace_adaptive(s))
          stop("write_algorithm: an adaptive subspace of points needs transformation = reproject(", node$variable, ", ", s$name, "), so the run would stop.", call. = FALSE)
        start = c(start, paste0("Estimate ", the, ", as described below. Then ", if (w$smc) "in each particle " else "", "keep the first row of $", s$theta, "$, and draw each of the others again from the prior given the active coordinates of the first."))
      }
    }
    else if (!w$smc)
      start = c(start, paste0("Estimate ", the, ", as described below. It is then fixed", if (isTRUE(run$number_of_chains > 1)) ", and the same for every chain" else "", "."))
    else
      after = c(after, if (subspace_adaptive(s) || (length(node$k_ess) > 0) || (length(node$k) > 1)) paste0("Estimate ", if (subspace_adaptive(s)) the else paste0(the, " (at the first target) and choose its $", s$k, "$"), ", as described below.")
                       else paste0("At the first target only, estimate ", the, ", as described below."))
    sections = c(sections, subspace_section(s, w))
  }
  list(start = start, before = before, after = after, sections = sections)
}

# the integrated factor whose points are the variable of s
points_factor <- function(s, w)
{
  found = Filter(function(k) { node = w$factors[[k]]$algorithmic_likelihood; is.list(node) && identical(node$type, "is") && identical(node$parameters$as, s$node$variable) }, w$target_factors)
  if (length(found) == 0)
    not_described("a subspace of points that no factor reads")
  found[[1]]
}
node_of_points <- function(s, w) w$factors[[points_factor(s, w)]]$algorithmic_likelihood

# how many directions
subspace_dimension_text <- function(s, w)
{
  node = s$node
  k = s$k
  cap = if (length(node$prior_mean) > 0) paste0("$d - 1 = ", length(node$prior_mean) - 1, "$") else "$d - 1$"
  if (length(node$k_ess) > 0)
    return(NULL)
  values = as.numeric(node$k)
  if (length(values) > 1)
  {
    if (any(values < 1))
      not_described("a schedule of k with shares of the eigenvalues")
    return(paste0("$", k, "$ is entry $t$ of $\\left(", paste(vapply(values, number_tex, character(1)), collapse = ", "), "\\right)$ at target $t$ (the last entry when there are no more), and at most ", cap, "."))
  }
  if (values >= 1)
    return(paste0("$", k, " = ", if (length(node$prior_mean) > 0) number_tex(min(floor(values), length(node$prior_mean) - 1)) else number_tex(floor(values)), "$", if (length(node$prior_mean) > 0) "." else paste0(", or ", cap, " if that is smaller.")))
  paste0("$", k, "$ is the smallest number for which $\\sum_{j \\le ", k, "} \\ell_{j} \\ge ", number_tex(values), " \\sum_{j} \\ell_{j}$, with $\\ell_{1} \\ge \\ell_{2} \\ge \\ldots$ the eigenvalues of $\\Gamma$, but at most 50 and at most ", cap, ".")
}

subspace_ess_text <- function(s, w)
{
  rule = s$node$k_ess
  document = w$document
  points = s$points > 0
  M = number_tex(rule$particles)
  R = number_tex(rule$draws)
  K = s$k
  x = "x_{jr}"
  grid = as.numeric(rule$grid)
  top = length(s$node$prior_mean) - 1
  shown = grid[grid <= max(top, 1)]
  annealed = w$recipe_sequence == "annealing"
  moved = subspace_reprojected(s, w)
  early = (length(moved) == 0) || is.null(moved[[1]]$order) || (moved[[1]]$order == "before_weighting")
  c(document$paragraph(paste0("The number $", K, "$ of directions is chosen by the effective sample size of draws from the prior, once the eigenvectors are known:")),
    document$steps(list(
      paste0("Draw ", M, " particles $i_{1}, \\ldots, i_{", M, "}$ independently, with probabilities $W_{i}$, and for each of them ", R, " vectors $\\xi_{jr} \\sim \\mathcal{N}\\left(0, ", s$Sigma, "\\right)$. The same draws serve every number of directions that is tried."),
      paste0("For $m$ directions, let $", s$Q, "$ and $", s$G, "$ be those of the first $m$ eigenvectors, and $", x, " = ", subspace_draw(s, "x_{i_{j}}", xi = "\\xi_{jr}"), "$, where $x_{i}$ is ", if (points) paste0("the row that particle $i$ keeps") else paste0("$", s$theta, "$ in particle $i$"),
             ". Let $E_{j} = \\left(\\sum_{r} v_{jr}\\right)^{2} / \\left(", R, " \\sum_{r} v_{jr}^{2}\\right)$, with $v_{jr}$ the value of ", if (points) paste0("$g\\left(", x, ", X_{i_{j}}\\right)", "^{\\lambda_{t}}$", if (early) "" else " (with $\\lambda_{0}$ at the start)")
             else paste0("$L", if (annealed) "^{\\lambda_{t}}" else "", "$ at $", x, "$ and the other parameters of particle $i_{j}$"), ". Then $F\\left(m\\right)$ is the median of $E_{1}, \\ldots, E_{", M, "}$."),
      paste0("$m$ may be any of ", number_list(shown, w), " that is at most $\\min\\left\\{d, P\\right\\} - 1$. ",
             if (rule$from == "previous") paste0("The first time, $", K, "$ is the smallest of these with $F\\left(m\\right) \\ge ", number_tex(rule$floor), "$. Later, start from the largest that is not above the last $", K, "$. If $F \\ge ", number_tex(rule$floor), "$ there, go down for as long as the next smaller one has this too; if not, go up to the first that has it.")
             else paste0("$", K, "$ is the smallest of these with $F\\left(m\\right) \\ge ", number_tex(rule$floor), "$."), " If there is none, $", K, "$ is the largest of them."))))
}

subspace_section <- function(s, w)
{
  document = w$document
  node = s$node
  points = s$points > 0
  reprojected = subspace_reprojected(s, w)
  priors = w$target_factors[vapply(w$factors[w$target_factors], is_prior_factor, logical(1))]
  likelihoods = setdiff(w$target_factors, priors)
  theta = s$theta
  x = if (points) paste0(theta, "_{n}") else theta
  size = if (length(node$prior_mean) > 0) paste0("$d = ", length(node$prior_mean), "$") else "$d$"
  N = number_tex(s$points)
  annealed = w$smc && (w$recipe_sequence == "annealing")
  one = if (annealed) ", each to the power 1 whatever $\\lambda_{t}$ is" else ""
  out = c(document$heading(paste0("The active subspace of $", theta, "$")),
    document$paragraph(paste0(if (points) paste0("Each row $", x, "$ of $", theta, "$, $n = 1, \\ldots, ", N, "$, is a vector of ") else paste0("$", theta, "$, as one vector, has "), size, " elements. The $d \\times ", s$k, "$ matrix $", s$Q, "$ has orthonormal columns, the active directions, and those of $", s$B, "$ complete them to an orthonormal basis. The coordinates of $", x, "$ are")),
    document$display(if (points) c(paste0(s$active, " &= ", s$Q, "^{\\top} \\left(", x, " - ", s$c, "\\right) \\quad \\text{(the same for every } n \\text{)}"), paste0("\\left[", s$inactive, "\\right]_{n} &= ", s$B, "^{\\top} \\left(", x, " - ", s$c, "\\right)"))
                     else c(paste0(s$active, " &= ", s$Q, "^{\\top} \\left(", x, " - ", s$c, "\\right), \\quad ", s$inactive, " = ", s$B, "^{\\top} \\left(", x, " - ", s$c, "\\right)"),
                       paste0(theta, " &= ", s$c, " + ", s$Q, " \\, ", s$active, " + ", s$B, " \\, ", s$inactive))),
    document$items(c(if (s$gaussian) c(where_item(s$c, as.vector(node$prior_mean), w, "the mean of the prior"), where_item(s$Sigma, node$prior_covariance, w, paste0("the covariance matrix of the prior, $", x, " \\sim \\mathcal{N}\\left(", s$c, ", ", s$Sigma, "\\right)$"), covariance = TRUE))
                     else paste0("$", s$c, " = 0$"))))
  if (points)
    out = c(out, document$paragraph(paste0("As the rows share $", s$active, "$, their joint density in the model is not the product of the densities of the rows but that product times $p_{Q}\\left(", s$active, "\\right)^{-", number_tex(s$points - 1), "}$, where $p_{Q}$ is the density of $\\mathcal{N}\\left(0, ", s$Q, "^{\\top} ", s$Sigma, " ", s$Q, "\\right)$. Every target has this factor too, with the present $", s$Q, "$. (It is $p_{Q}\\left(", s$active, "\\right) \\prod_{n} p\\left(", x, " \\mid ", s$active, "\\right)$.)")))
  # the matrix C
  gradient = if (points) paste0("$h_{in} = \\nabla \\log g\\left(", x, ", X_{i}\\right)$, the gradient in $", x, "$")
             else paste0("$h_{i} = \\nabla \\log L\\left(X_{i}\\right)$, the gradient in $", theta, "$, where $L\\left(X\\right) = ", factor_product(likelihoods, w), "$", one)
  if (node$draws > 0)
    C = c(paste0("\\Gamma &= \\frac{1}{", number_tex(node$draws), "} \\sum_{i = 1}^{", number_tex(node$draws), "} h_{i} h_{i}^{\\top}"),
          text = paste0("Here $h_{i}$ is the gradient in $", if (points) x else theta, "$ of $\\log ", if (points) paste0("g\\left(", x, ", X\\right)") else "L\\left(X\\right)", "$", if (points) "" else paste0(", with $L\\left(X\\right) = ", factor_product(likelihoods, w), "$", one, ","), " at the $i$th of ", number_tex(node$draws), " draws from $\\mathcal{N}\\left(", s$c, ", ", s$Sigma, "\\right)$, with the other parameters at ",
                        if (w$smc) "their values in a particle" else "their starting values", if (!w$smc || points) "" else " ($i$, starting again when they run out)", ". These draws have a generator of their own that always starts from the same seed, so they are the same in every run."))
  else if (points && (length(reprojected) > 0))
    C = c("\\Gamma &= \\sum_{i} W_{i} \\sum_{n} v_{in} \\, h_{in} h_{in}^{\\top}", text = paste0("Here ", gradient, ", and $v_{in} = g\\left(", x, ", X_{i}\\right)^{\\lambda} / \\sum_{m} g\\left(", theta, "_{m}, X_{i}\\right)^{\\lambda}$ are the weights of the rows of particle $i$, with $\\lambda$ the power of the target that the particles are weighted for ($\\lambda = 0$ and equal $W_{i}$ for those just drawn)."))
  else if (points)
    C = c(paste0("\\Gamma &= \\frac{1}{", N, " P} \\sum_{i} \\sum_{n} h_{in} h_{in}^{\\top}"), text = paste0("Here ", gradient, ", and the sum is over all the rows of the particles as they were first drawn."))
  else if (subspace_adaptive(s))
    C = c("\\Gamma &= \\sum_{i} W_{i} \\, h_{i} h_{i}^{\\top}", text = paste0("Here ", gradient, ", and the $X_{i}$ with their weights $W_{i}$ are the particles after the reweighting."))
  else
    C = c("\\Gamma &= \\frac{1}{P} \\sum_{i} h_{i} h_{i}^{\\top}", text = paste0("Here ", gradient, ", and the $X_{i}$ are the particles as they were first drawn."))
  out = c(out, document$paragraph(paste0("The subspace is estimated ", if (subspace_adaptive(s)) "again at every target" else "once", ". The columns of $", s$Q, "$ are the eigenvectors with the $", s$k, "$ largest eigenvalues, and those of $", s$B, "$ the other eigenvectors, of")),
    document$display(C[[1]]), document$paragraph(paste0(C[["text"]], " A gradient that is not finite counts as 0.", if (!subspace_adaptive(s) && ((length(node$k) > 1) || (length(node$k_ess) > 0))) paste0(" (The eigenvectors stay the same, and $", s$k, "$ changes.)") else "")),
    if (length(node$k_ess) == 0) document$paragraph(subspace_dimension_text(s, w)))
  if (length(node$k_ess) > 0)
    out = c(out, subspace_ess_text(s, w))
  if (length(reprojected) > 0)
    out = c(out, document$paragraph(paste0("To reproject the particles:")),
      document$steps(list(paste0("For each particle $i$, draw a row $u_{i}$ to keep, with $\\Pr\\left(u_{i} = n\\right) = v_{in}$."),
        paste0("Estimate the subspace, as above."),
        paste0("In each particle, replace every row but the kept one, independently, by"))),
      document$display(paste0(theta, "_{n} &\\leftarrow ", subspace_draw(s, paste0(theta, "_{u}"), xi = "\\xi_{n}"), ", \\quad \\xi_{n} \\sim \\mathcal{N}\\left(0, ", s$Sigma, "\\right), \\quad n \\ne u")),
      document$paragraph(paste0("with $", subspace_gain(s), "$: a draw from the prior given the active coordinates of the kept row, $u = u_{i}$. This leaves the target of the particles as it was, so the weights $W_{i}$ do not change.")))
  else if (points)
    out = c(out, document$paragraph(paste0("At the start the rows after the first are drawn again, so that they have the active coordinates of the first:")),
      document$display(paste0(theta, "_{n} &\\leftarrow ", subspace_draw(s, paste0(theta, "_{1}"), xi = "\\xi_{n}"), ", \\quad \\xi_{n} \\sim \\mathcal{N}\\left(0, ", s$Sigma, "\\right), \\quad n > 1")),
      document$paragraph(paste0("with $", subspace_gain(s), "$.")))
  out
}

# --- the moves on a block ----------------------------------------------------------------------

subspace_proposals <- c("norm_rw", "mvnorm_rw", "langevin", "hmc", "nuts", "pcn", "pcn_mala")

# what describe_move() needs for an entry with subspace = s.active or s.inactive
subspace_block <- function(entry, node, w)
{
  on = entry$subspace
  extra = setdiff(names(on), c("name", "block", "prior_moments", "pcn_mala_reference", "fresh", "fresh_rho"))
  if (length(extra) > 0)
    not_described(paste("its subspace has the setting", extra[1]))
  if (!is.list(node) || !(node$type %in% subspace_proposals))
    not_described("a move of this kind on a subspace")
  if (length(entry$transform) > 0 || any(c("multiple_try", "delayed_rejection", "screen", "exchange", "annealed", "averaged", "hierarchical") %in% names(entry)))
    not_described("it is on a subspace and has another setting that changes its scale or its acceptance step")
  s = subspace_symbols(on$name, w)
  active = on$block == "active"
  # (pcn and prior move the variable itself, also when it is the active block)
  whole = isTRUE(on$prior_moments)
  if ((s$points > 0) && !active && !whole)
    not_described("a move on the inactive coordinates of points other than pcn or prior")
  if ((s$points > 0) && active && (isTRUE(on$prior_moments) || isTRUE(on$pcn_mala_reference)))
    stop("write_algorithm: ", node$type, " on the active block of points is not available, so the run would stop.", call. = FALSE)
  x = if (whole) s$theta else if (active) s$active else s$inactive
  other = if (active) s$inactive else s$active
  kept = if (whole) paste0("The move changes the ", if (active) "active" else "inactive", " coordinates $", if (active) s$active else s$inactive, "$ of $", s$theta, "$ in its active subspace, described above, and keeps the ", if (active) paste0("others, $", s$inactive, "$") else "active ones", if (s$points > 0) ", in every row" else "", ".")
         else if (isTRUE(on$fresh)) paste0("The move changes the active coordinates $", s$active, "$ of the rows of $", s$theta, "$ in the active subspace described above, and draws the inactive ones of every row again.")
         else paste0("The move changes the ", if (active) "active" else "inactive", " coordinates $", x, "$ of $", s$theta, "$ in its active subspace, described above, and keeps the others, $", other, "$",
                     if (s$points > 0) paste0(", of every row: the proposal is $", s$theta, "_{n}' = ", s$theta, "_{n} + ", s$Q, " \\left(", x, "' - ", x, "\\right)$ for all $n$.")
                     else paste0(": the proposal is $", s$theta, "' = ", s$theta, " + ", if (active) s$Q else s$B, " \\left(", x, "' - ", x, "\\right)$."))
  # (prior(theta, subspace = ...) is pcn with rho = 0)
  name = if (isTRUE(on$prior_moments) && identical(as.numeric(node$parameters[[3]]), 0) && !("esjd" %in% smc_adaptation_types(entry$smc_adaptor))) "prior" else node$type
  list(name = name, s = s, x = x, active = active, whole = whole, fresh = isTRUE(on$fresh), rho = on$fresh_rho, moments = isTRUE(on$prior_moments), reference = isTRUE(on$pcn_mala_reference),
       title = paste0("$", s$theta, "$ in its ", if (active) "active" else "inactive", " directions"), text = kept)
}

# the proposal: that of the move, or one from the prior
subspace_proposal <- function(a, m, w, template)
{
  b = m$subspace
  s = b$s
  if (b$moments || b$reference)
    for (name in c("mean", "cov"))
      argument(a, name)
  if (b$whole)
  {
    rho = argument(a, "rho")
    tuned = "esjd" %in% smc_adaptation_types(m$entry$smc_adaptor)
    drawn = !tuned && identical(as.numeric(rho), 0)
    at = if (s$points > 0) paste0(s$theta, "_{n}") else s$theta
    new = if (s$points > 0) paste0(s$theta, "'_{n}") else paste0(s$theta, "'")
    xi = if (s$points > 0) "\\xi_{n}" else "\\xi"
    terms = subspace_draw(s, at, rho, xi)
    density = paste0(" In $R$ below, $p$ is the density of the prior $\\mathcal{N}\\left(", s$c, ", ", s$Sigma, "\\right)$: the proposal is reversible for it.")
    ratio = function(p) paste0("\\frac{", m$target, bracketed(m$y), " \\, ", p(at), "}{", m$target, bracketed(m$x), " \\, ", p(new), "}")
    if (b$active)
    {
      # Sigma between two blocks
      between = function(A, B) paste0(A, "^{\\top} ", s$Sigma, " ", B)
      gain = paste0(between(s$Q, s$B), " \\left(", between(s$B, s$B), "\\right)^{-1}")
      return(list(lines = c(paste0("m &= ", gain, " ", s$inactive, ", \\quad S = ", between(s$Q, s$Q), " - ", gain, " ", between(s$B, s$Q)),
                            paste0(s$active, "' &", if (drawn) "\\sim \\mathcal{N}\\left(m, S\\right)" else paste0("\\sim \\mathcal{N}\\left(m + \\rho \\left(", s$active, " - m\\right), \\left(1 - \\rho^{2}\\right) S\\right)")),
                            paste0(new, " &= ", at, " + ", s$Q, " \\left(", s$active, "' - ", s$active, "\\right)")),
                  where = if (!drawn) where_item("\\rho", rho, w),
                  text = paste0("Here $\\mathcal{N}\\left(m, S\\right)$ is the distribution of $", s$active, "$ in the prior given $", s$inactive, "$", if (drawn) ", from which the proposal is a draw" else "", ".", density),
                  ratio = ratio(function(v) paste0("p\\left(", v, "\\right)"))))
    }
    p = function(v) if (s$points > 0) paste0("\\prod_{n} p\\left(", v, "\\right)") else paste0("p\\left(", v, "\\right)")
    return(list(lines = c(paste0("m", if (s$points > 0) "_{n}" else "", " &= ", terms$mean, ", \\quad ", xi, " \\sim \\mathcal{N}\\left(0, ", s$Sigma, "\\right)"),
                          paste0(new, " &= m", if (s$points > 0) "_{n}" else "", if (drawn) "" else paste0(" + \\rho \\left(", at, " - m", if (s$points > 0) "_{n}" else "", "\\right)"), " + ", if (drawn) terms$noise else paste0("\\sqrt{1 - \\rho^{2}} \\left(", terms$noise, "\\right)"))),
                where = if (!drawn) where_item("\\rho", rho, w),
                text = paste0(if (s$points > 0) "This is done for each row $n$, independently. " else "", "Here $", subspace_gain(s), "$, and $m$ is the mean of ", if (s$points > 0) "the row" else paste0("$", s$theta, "$"), " in the prior given its active coordinates",
                              if (drawn) ", from which distribution the proposal is a draw" else "", ".", density),
                ratio = ratio(p)))
  }
  p = template(a, m, w)
  if (b$reference)
  {
    Q = if (b$active) s$Q else s$B
    p$where = c(p$where[1], "$\\mu = 0$", paste0("$S = ", Q, "^{\\top} ", s$Sigma, " ", Q, "$"))
    p$text = sub("is meant to be the distribution of $", paste0("is the distribution of $"), p$text, fixed = TRUE)
    p$text = c(p$text, paste0("(The run stops if $", s$active, "$ and $", s$inactive, "$ are not independent in the prior.)"))
  }
  if (b$fresh)
    p = with_fresh_rows(p, m, w)
  p
}

# a move of the active coordinates with the inactive ones of every row drawn again
with_fresh_rows <- function(p, m, w)
{
  b = m$subspace
  s = b$s
  if (!(p$ratio %in% c("symmetric", "density")) || (length(p$steps) > 0))
    not_described("fresh inactive coordinates with this proposal")
  tuned = any(vapply(smc_adaptation_nodes(m$entry$smc_adaptor), function(n) !is.null(n$parameters$fresh), logical(1)))
  rho = b$rho
  if (is.character(rho))
    rho = if (is.null(w$constants[[rho]])) stop("write_algorithm: fresh_rho = ", rho, ": no constant ", rho, " was given, so the run would stop.", call. = FALSE) else w$constants[[rho]]
  moving = tuned || (!is.null(rho) && (rho > 0))
  kept = paste0(s$theta, "_{n}")
  q = function(to, from) if (p$ratio == "symmetric") "" else paste0(" \\, q\\left(", to, " \\mid ", from, "\\right)")
  given = function(x, a) paste0(" \\prod_{n} p\\left(", x, " \\mid ", a, "\\right)")
  new = paste0(s$theta, "'_{n}")
  residual = paste0("\\left(", kept, " - ", s$c, " - ", s$G, " ", s$active, "\\right)")
  noise = paste0("\\left(\\xi_{n} - ", s$G, " ", s$Q, "^{\\top} \\xi_{n}\\right)")
  p$lines = c(p$lines, paste0(new, " &= ", s$c, " + ", s$G, " \\, ", m$y, " + ", if (moving) paste0("\\rho ", residual, " + \\sqrt{1 - \\rho^{2}} \\, ", noise) else sub("^\\\\left\\((.*)\\\\right\\)$", "\\1", noise), ", \\quad \\xi_{n} \\sim \\mathcal{N}\\left(0, ", s$Sigma, "\\right), \\quad n = 1, \\ldots, ", number_tex(s$points)))
  if (moving)
    p$where = c(p$where, if (is.null(rho)) "$\\rho$: set by the adaptation below" else where_item("\\rho", rho, w))
  p$text = c(p$text, paste0("Here $", subspace_gain(s), "$. In $R$ below, ", if (p$ratio == "symmetric") paste0("the densities of $", m$y, "$ cancel") else paste0("$q\\left(", m$y, " \\mid ", m$x, "\\right)$ is the normal density above of $", m$y, "$"),
                            ", and $p\\left(", kept, " \\mid ", m$x, "\\right) = p\\left(", kept, "\\right) / p_{Q}\\left(", m$x, "\\right)$ is the density of a row in the prior given its active coordinates."))
  p$ratio = paste0("\\frac{", m$target, bracketed(paste0(s$theta, "'")), q(m$x, m$y), given(kept, m$x), "}{", m$target, bracketed(s$theta), q(m$y, m$x), given(new, m$y), "}")
  p$moved = s$theta
  p
}

# --- adaptations to the particles ----------------------------------------------------------------

subspace_covariance <- function(x, k)
  paste0("\\left(1 - \\omega\\right) \\hat{S} + \\omega \\, \\mathrm{diag}\\left(\\hat{S}\\right)$, with $\\omega = ", k, " / \\left(P + ", k, "\\right)$ and $\\hat{S} = \\left(1 - \\sum_{i} W_{i}^{2}\\right)^{-1} \\sum_{i} W_{i} \\left(z_{i} - \\bar{z}\\right) \\left(z_{i} - \\bar{z}\\right)^{\\top}$, where $z_{i}$ is $", x, "$ in particle $i$ and $\\bar{z} = \\sum_{i} W_{i} z_{i}")

low_rank_text <- function(a, m, w)
{
  if (!(m$type %in% c("mvnorm_rw", "norm_rw", "langevin", "hmc", "nuts")) || !is.null(m$subspace) || (m$x == "z"))
    not_described(paste("low_rank with", m$type))
  s = subspace_symbols(argument(a, "subspace"), w)
  sd = if (is_given(a, "sd")) argument(a, "sd")
  if (s$points > 0)
    not_described("low_rank with a subspace of points")
  if (is.null(sd) && !s$gaussian)
    stop("write_algorithm: low_rank needs sd, or a prior that is a known normal distribution, so the run would stop.", call. = FALSE)
  c(w$document$paragraph(paste0("Adaptation to the particles, by ", w$document$code("low_rank"), ". Before it is used at a target, but after the active subspace of $", s$theta, "$ described above is found, $C$ is set to")),
    w$document$display(paste0("C &= ", s$Q, " \\, \\hat{S}_{Q} \\, ", s$Q, "^{\\top} + ", if (is.null(sd)) paste0(s$B, " ", s$B, "^{\\top} ", s$Sigma, " ", s$B, " ", s$B, "^{\\top}") else paste0(number_tex(sd), "^{2} \\left(\\mathbf{I} - ", s$Q, " ", s$Q, "^{\\top}\\right)"))),
    w$document$paragraph(paste0("Here $\\hat{S}_{Q} = ", subspace_covariance(s$active, s$k), "$. The step size is not changed by this. ($C$ stays as it was if this matrix is not positive definite.)")))
}

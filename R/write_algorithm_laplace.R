# write_algorithm() for Laplace(). Written from LaplaceApproximation::fit
# (src/laplace_approximation.cpp) and do_laplace() (src/algorithm_interface.cpp).

describe_laplace <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  variables = as.character(recipe$laplace$variables)
  if (length(intersect(w$target_factors, w$estimated_factors)) > 0)
    stop("write_algorithm: Laplace() stops for this model: a factor is estimated, and the mode of a noisy density is not a Laplace approximation.", call. = FALSE)
  transforms = switch(run$scale, auto = recipe$laplace$transform, section = recipe[["algorithm_transform"]], NULL)
  moved = length(transforms) > 0
  exact = run$derivatives == "exact"
  d = if (all(variables %in% names(run$initial_values))) sum(lengths(run$initial_values[variables])) else NULL
  x = variables_tex(paste(variables, collapse = ";"), w)
  z = if (moved) "z" else "X"
  target = if (moved) "\\tilde{\\pi}" else "\\pi"
  log_target = paste0("\\log ", target, "\\left(", z, "\\right)")

  add(document$heading("Target"))
  add(document$paragraph(paste0("The distribution of the parameters $X = ", x, "$ is approximated by a normal distribution at its mode. Its density is proportional to")))
  lines = paste0("\\pi\\left(X\\right) &= ", factor_product(w$target_factors, w))
  known = moved && all(vapply(transforms, function(t) t$kind %in% c("log", "lower", "upper", "logit"), logical(1)))
  if (moved)
    lines = c(lines, if (known) vapply(transforms, function(t) transform_tex(t, symbol_of(t$variable, w), paste0("z_{", symbol_of(t$variable, w), "}")), character(1)),
              "\\tilde{\\pi}\\left(z\\right) &= \\pi\\left(X\\right) \\left|\\det \\frac{\\partial X}{\\partial z}\\right|")
  add(document$display(lines))
  if (moved)
    add(document$paragraph(paste0("The approximation is made on $z$, which is $X$ on scales without bounds", if (known) " (elements are transformed one by one, and parameters that are not listed are unchanged)" else ", those given by the transforms of the section or of transform = auto", ". The mode is that of the density of $z$.")))
  add(factor_items(w))

  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Scale: ", switch(run$scale, auto = "without bounds, chosen from the parameters' distributions (transform = auto)", section = "that given in the algorithm section", "the model's own (transform = none)")),
    paste0("Tolerance for the gradient: $\\eta = ", number_tex(run$tolerance), "$", default_mark("tolerance", w)),
    paste0("Most iterations: $K = ", number_tex(run$max_iterations), "$", default_mark("max_iterations", w)),
    paste0("Derivatives: ", if (exact) "exact, from the model" else "exact where the model has them, and by central differences elsewhere", default_mark("derivatives", w)),
    paste0("Draws from the approximation: $P = ", number_tex(run$draws), "$", default_mark("draws", w)),
    paste0("Correction of the draws by importance sampling: ", if (run$correct) "yes" else "no", default_mark("correct", w)),
    paste0("Seed of the random numbers: ", number(run$seed), default_mark("seed", w)))))

  if (isTRUE(run$optimisers))
  {
    first = run$first_run
    steps = optimiser_steps(first, w, list(initial_step(first, w, w$add_missing)))
    add(document$heading("Where the search starts"))
    add(document$paragraph(paste0("The optimiser moves of the section are run first", if (first$number_of_chains > 1) ", from each of several starts" else "", ":")))
    add(document$items(steps$settings))
    add(steps$steps)
    add(steps$text)
    add(steps$moves)
  }

  add(document$heading("The mode"))
  start = if (isTRUE(run$optimisers)) paste0("Start $", z, "$ at the last point of those moves", if (run$first_run$number_of_chains > 1) " (of the start with the largest objective)" else "", if (length(run$initial_values) > 0) ", with the initial values given for any parameter that they do not have" else "", ".")
          else if (length(run$initial_values) > 0) paste0("Start at the initial values: ", paste(vapply(intersect(variables, names(run$initial_values)), function(v) paste0("$", symbol_of(v, w), "$: ", value_or_size(run$initial_values[[v]], w$max_values)), character(1)), collapse = "; "), ".")
          else "Start at the initial values (none are given in this call, and the run needs them)."
  add(document$paragraph(paste0("Write $g$ and $H$ for the gradient and the matrix of second derivatives of $", log_target, "$ in $", z, "$ at the current point.")))
  add(document$steps(list(start, list("For $k = 1, \\ldots, K$:",
    paste0("Stop if $\\left\\|g\\right\\| < \\eta$", if (exact) "." else ", or, when $g$ itself is found by differences, if $\\frac{1}{2} g^{\\top} p < 10^{-8}$ for the $p$ of the next step."),
    "Find the direction $p = V \\left(\\left|\\Lambda\\right| + 10^{-10} \\, \\mathbf{I}\\right)^{-1} V^{\\top} g$, where $-H = V \\Lambda V^{\\top}$ is an eigendecomposition and $\\left|\\Lambda\\right|$ has the absolute values of the eigenvalues.",
    paste0("Set $", z, " \\leftarrow ", z, " + s \\, p$, with $s$ the first of $1, \\frac{1}{2}, \\frac{1}{4}, \\ldots$ (at most 60 of them) for which $\\log ", target, "$ does not fall by more than $10^{-12}$ of its size. Stop if there is none.")))))
  if (!exact)
  {
    add(document$paragraph(paste0("Where the model has no exact gradient, $g$ is found from values of $\\log ", target, "$ at $", z, "_{j} \\pm h_{j}$, with $h_{j} = 10^{-3} \\max\\left\\{1, \\left|", z, "_{j}\\right|\\right\\}$, and $H$ from second differences of the values with ten times those steps. Where it has an exact gradient but no second derivatives, $H$ is found from the gradients at $", z, "_{j} \\pm 10^{-5} \\max\\left\\{1, \\left|", z, "_{j}\\right|\\right\\}$, and made symmetric.")))
    if (is.null(d) || (d > 10))
      add(document$paragraph(paste0("In that last case", if (is.null(d)) ", with more than 10 parameter values" else "", " the direction is not this one but that of L-BFGS, from the gradients of the last 10 steps, and $H$ is found only once, at the end.")))
  }
  add(document$heading("The approximation"))
  add(document$paragraph(paste0("With $m$ the point reached and $H$ the second derivatives there,")))
  add(document$display(c(paste0(z, " &\\approx \\mathcal{N}\\left(m, \\Sigma\\right), && \\Sigma = \\left(-H\\right)^{-1}"),
                         paste0("\\log \\hat{Z} &= \\log ", target, "\\left(m\\right) + \\frac{d}{2} \\log\\left(2 \\pi\\right) + \\frac{1}{2} \\log \\left|\\Sigma\\right|"))))
  add(document$paragraph(paste0("$d$ is the number of elements of $", z, "$ (and $2 \\pi$ has the number $\\pi$). $\\hat{Z}$ approximates the normalising constant of $\\pi$, the evidence. The run stops if $-H$ is not positive definite.",
                                if (moved) " The mode reported is $m$ on the model's scale, and the covariance matrix reported for that scale is $J \\Sigma J^{\\top}$, with $J$ the derivative of $X$ in $z$ at $m$." else "")))
  if (run$draws > 0)
  {
    add(document$heading("The draws"))
    add(document$steps(c(list(paste0("For $i = 1, \\ldots, P$, independently: draw $", if (moved) "z_{i}" else "X_{i}", " \\sim \\mathcal{N}\\left(m, \\Sigma\\right)$", if (moved) ", and let $X_{i}$ be the parameters at $z_{i}$" else "", ".")),
                         if (run$correct) list("Find the weights $w_{i}$ below, and $W_{i} = w_{i} / \\sum_{k} w_{k}$.", "Estimate the evidence again: $\\hat{Z}_{\\mathrm{IS}} = \\frac{1}{P} \\sum_{i} w_{i}$.") else NULL)))
    if (run$correct)
    {
      add(document$display(paste0("w_{i} &= \\frac{", target, "\\left(", if (moved) "z_{i}" else "X_{i}", "\\right)}{", normal_tex(paste0(if (moved) "z_{i}" else "X_{i}", "; m"), "\\Sigma"), "}")))
      add(document$paragraph("The points $X_{i}$ with the weights $W_{i}$ are then a sample for $\\pi$ itself, and not only for its approximation."))
    }
    else
      add(document$paragraph("The $X_{i}$, equally weighted, are a sample from the approximation."))
  }
  # (a section for a sampler: Laplace() takes only its settings)
  if (!isTRUE(run$optimisers) && (length(unlist(recipe[c("order_of_mcmc", "smc_kernel")])) > 0))
    add(document$paragraph("The moves of the algorithm section are not used: Laplace() uses only moves that are all optimisers, to find where to start."))
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "smc_kernel", "algorithm_transform", "algorithm_transform_none"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "smc_termination"), "Laplace")
  out
}

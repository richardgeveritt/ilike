# write_algorithm() for maximise(), and the templates of the optimiser moves
# (sgd, adam, newton, lbfgs), which MCMC() can run too. Written from
# src/optimiser_proposal_kernel.cpp and src/stochastic_approximation.h; n counts
# a chain's iterations from 1 (the code's k is n - 1).

optimiser_moves <- c("sgd", "adam", "newton", "lbfgs")

# a gradient from a minibatch (PlateLikelihoodEstimatorOutput::get_subsampled_gradient_of_log)
minibatch_text <- function(m, what, each = "each time")
  paste0(what, " is an estimate of the gradient, from minibatches: of each likelihood that is a product of $n > ", number_tex(m), "$ terms (written as statements in loops), $", number_tex(m),
         "$ terms are drawn without replacement, afresh ", each, ", and the sum of their gradients is multiplied by $n / ", number_tex(m), "$. The gradients of the other factors are exact.")

# a_n = a (n + A)^-kappa, or a constant
optimiser_gain <- function(symbol, value, a, w, meaning, default = FALSE)
{
  decay = argument(a, "decay")
  offset = if ("offset" %in% names(a$values)) argument(a, "offset") else 0
  letter = substr(symbol, 1, 1)
  if (decay == 0)
    return(list(line = NULL, symbol = letter, where = where_item(letter, value, w, meaning, default)))
  list(line = paste0(symbol, " &= ", letter, " \\, ", if (offset == 0) "n" else "\\left(n + A\\right)", "^{-\\kappa}"), symbol = symbol,
       where = c(where_item(letter, value, w, meaning, default), if (offset != 0) where_item("A", offset, w), where_item("\\kappa", decay, w)))
}

# a perturbation c_n = c n^-gamma
perturbation_size <- function(a, prefix, w, letter)
{
  decay = argument(a, paste0(prefix, "_decay"))
  list(line = paste0(letter, "_{n} &= ", letter, " \\, n^{-\\gamma", if (letter == "c") "" else "'", "}"), symbol = paste0(letter, "_{n}"),
       where = c(where_item(letter, argument(a, paste0(prefix, "_c")), w, "the size of the perturbation"),
                 where_item(paste0("\\gamma", if (letter == "c") "" else "'"), if (is.null(decay)) 0.101 else decay, w, default = is.null(decay))))
}
common_numbers_text <- function(common)
  if (is.null(common) || isTRUE(common)) "Where a value of $\\ell$ is itself an estimate, the values that are subtracted from each other are found with the same random numbers." else
    "Where a value of $\\ell$ is itself an estimate, each value has its own random numbers."

# the gradient g_n that a step uses: exact, or from values of the objective
optimiser_gradient <- function(a, m, w)
{
  x = m$x
  l = function(at) paste0(m$target, bracketed(at))
  if (is_given(a, "subsample") && is_given(a, "spsa_c"))
    stop("write_algorithm: a gradient estimated from values of the target does not go with subsample = m, so the run would stop.", call. = FALSE)
  if (is_given(a, "subsample"))
    return(list(lines = paste0("g_{n} &= \\hat{\\nabla} ", l(x)), text = minibatch_text(argument(a, "subsample"), paste0("$\\hat{\\nabla} ", l(x), "$"), "at each iteration"), perturbed = FALSE, minibatch = TRUE))
  if (!is_given(a, "spsa_c"))
    return(list(lines = paste0("g_{n} &= \\nabla ", l(x)), text = paste0("$\\nabla$ is the gradient in $", x, "$."), perturbed = FALSE))
  c_n = perturbation_size(a, "spsa", w, "c")
  value = function(key, default) { v = argument(a, paste0("spsa_", key)); if (is.null(v)) default else v }
  directions = value("directions", "rademacher")
  measurements = value("measurements", 2)
  difference = value("difference", if (measurements == 1) "one_point" else "central")
  repeats = value("repeats", 1)
  common = value("common", TRUE)
  factors = value("factors", "estimated")
  argument(a, "spsa_adjusted")
  spread = directions %in% c("sphere", "coordinates")
  slope = switch(difference,
                 central = paste0("\\frac{", l(paste0(x, " + c_{n} u_{r}")), " - ", l(paste0(x, " - c_{n} u_{r}")), "}{2 c_{n}}"),
                 forward = paste0("\\frac{", l(paste0(x, " + c_{n} u_{r}")), " - ", l(x), "}{c_{n}}"),
                 one_point = paste0("\\frac{", l(paste0(x, " + c_{n} u_{r}")), "}{c_{n}}"))
  R = if (directions == "coordinates") "d" else repeats
  one = identical(R, 1) || identical(as.numeric(repeats), 1) && (directions != "coordinates")
  sum = if (directions == "coordinates") "\\sum_{r = 1}^{d} " else paste0(if (one) "" else paste0("\\frac{1}{", R, "} \\sum_{r = 1}^{", R, "} "), if (spread) "d \\, " else "")
  if (one)
    slope = gsub("u_{r}", "u", slope, fixed = TRUE)
  u = if (one) "u" else "u_{r}"
  list(lines = c(c_n$line, paste0("g_{n} &= ", sum, slope, " \\, ", u)), where = c_n$where, perturbed = TRUE, central = difference == "central", directions = directions, repeats = repeats, common = common, factors = factors,
       text = c(paste0("$g_{n}$ is an estimate of the gradient, from values of $\\ell$. ",
                       switch(directions, rademacher = paste0("$", u, "$ has independent elements, each $1$ or $-1$ with probability $1/2$"), gaussian = paste0("$", u, " \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$"),
                              sphere = paste0("$", u, "$ is uniform on the unit sphere, and $d$ is the number of elements of $", x, "$"), coordinates = paste0("$u_{1}, \\ldots, u_{d}$ are the unit vectors of the $d$ elements of $", x, "$")),
                       if (one || (directions == "coordinates")) "" else ", drawn independently for each $r$", ". ", common_numbers_text(common)),
                if (factors == "estimated") "This estimate is made only for the part of $\\ell$ from factors that have no exact gradient; the exact gradient of the others is added to it."))
}

# steps that are not taken
optimiser_blocking <- function(a, m, w)
{
  step = argument(a, "block_step")
  objective = argument(a, "block_objective")
  repeats = argument(a, "block_repeats")
  c(if (!is.null(step)) paste0("A step longer than $", number_tex(step), "$ is not taken: $", m$x, "$ keeps its value."),
    if (!is.null(objective)) paste0("A step that lowers $\\ell$ by more than $", number_tex(objective), "$ is not taken",
                                    if (repeats == 1) "" else paste0(" (the average over ", repeats, " pairs of values, for a likelihood that is an estimate)"), ": $", m$x, "$ keeps its value."))
}

line_search_text <- function(m, p = "p_{n}")
  paste0("The step length $t_{n}$ is the first of $1, \\frac{1}{2}, \\frac{1}{4}, \\ldots$ (at most 60 of them) with $", m$target, bracketed(paste0(m$x, " + t_{n} ", p)), " \\ge ", m$target, bracketed(m$x),
         " + 10^{-4} \\, t_{n} \\, g_{n}^{\\top} ", p, " - 10^{-12} \\left|", m$target, bracketed(m$x), "\\right|$. If there is none, $", m$x, "$ keeps its value, and the move has stalled.")

optimiser_templates <- list(
  sgd = function(a, m, w)
  {
    g = optimiser_gradient(a, m, w)
    gain = optimiser_gain("a_{n}", argument(a, "rate"), a, w, "the gain", !is_given(a, "rate"))
    mass = argument(a, "mass")
    direction = if (isTRUE(argument(a, "sign"))) "\\operatorname{sign}\\left(g_{n}\\right)" else "g_{n}"
    list(lines = c(g$lines, gain$line, paste0(m$y, " &= ", m$x, " + ", gain$symbol, " \\, ", if (is.null(mass)) "" else "C \\, ", direction)),
         where = c(g$where, gain$where, if (!is.null(mass)) where_item("C", mass, w, covariance = TRUE)),
         text = c(g$text, if (direction != "g_{n}") "The sign is that of each element.", optimiser_blocking(a, m, w)), ratio = "climb")
  },
  adam = function(a, m, w)
  {
    g = optimiser_gradient(a, m, w)
    gain = optimiser_gain("a_{n}", argument(a, "rate"), a, w, "the step size", !is_given(a, "rate"))
    largest = isTRUE(argument(a, "amsgrad"))
    v = if (largest) "v^{*}_{n}" else "v_{n}"
    item = function(symbol, key) where_item(symbol, argument(a, key), w, default = !is_given(a, key))
    list(lines = c(g$lines, gain$line, "m_{n} &= \\beta_{1} m_{n - 1} + \\left(1 - \\beta_{1}\\right) g_{n}", "v_{n} &= \\beta_{2} v_{n - 1} + \\left(1 - \\beta_{2}\\right) g_{n}^{2}",
                   if (largest) "v^{*}_{n} &= \\max\\left\\{v^{*}_{n - 1}, v_{n}\\right\\}",
                   paste0(m$y, " &= ", m$x, " + ", gain$symbol, " \\, \\frac{m_{n} / \\left(1 - \\beta_{1}^{n}\\right)}{\\sqrt{", v, " / \\left(1 - \\beta_{2}^{n}\\right)} + \\epsilon}")),
         where = c(g$where, gain$where, item("\\beta_{1}", "beta1"), item("\\beta_{2}", "beta2"), item("\\epsilon", "epsilon")),
         text = c(g$text, paste0("At the start $m_{0} = v_{0} = ", if (largest) "v^{*}_{0} = " else "", "0$. Squares, roots", if (largest) ", quotients and maxima" else " and quotients", " are of each element."), optimiser_blocking(a, m, w)), ratio = "climb")
  },
  newton = function(a, m, w)
  {
    x = m$x
    l = function(at) paste0(m$target, bracketed(at))
    g = optimiser_gradient(a, m, w)
    searching = isTRUE(argument(a, "line_search"))
    model = isTRUE(argument(a, "hessian_model"))
    stein = isTRUE(argument(a, "hessian_stein"))
    map = argument(a, "hessian_map")
    delta = argument(a, "regularise")
    lines = g$lines
    where = g$where
    text = g$text
    if (model)
    {
      lines = c(lines, paste0("B_{n} &= -\\nabla^{2} ", l(x)))
      text = c(text, "$B_{n}$ is the exact matrix of second derivatives of $-\\ell$.")
    }
    else
    {
      # an estimate B^ of -(second derivatives) at each iteration, and their running mean
      if (stein)
      {
        own = is_given(a, "hessian_c")
        if (g$perturbed && (g$factors == "estimated"))
          stop("write_algorithm: newton(hessian = stein()) needs a gradient that is estimated for all its factors (factors = all), so the run would stop.", call. = FALSE)
        size = if (own) perturbation_size(a, "hessian", w, "b") else list(symbol = "c_{n}")
        repeats = if (own) { q = argument(a, "hessian_repeats"); if (is.null(q)) 1 else q } else g$repeats
        common = if (own) argument(a, "hessian_common") else g$common
        v = if (own) "v_{r}" else if (repeats == 1) "u" else "u_{r}"
        lines = c(lines, size$line,
                  paste0("\\hat{B}_{n} &= -", if (repeats == 1) "" else paste0("\\frac{1}{", repeats, "} \\sum_{r = 1}^{", repeats, "} "), "\\frac{", l(paste0(x, " + ", size$symbol, " ", v)), " + ", l(paste0(x, " - ", size$symbol, " ", v)), " - 2 \\, ", l(x),
                         "}{2 \\, ", sub("_{n}", "_{n}^{2}", size$symbol, fixed = TRUE), "} \\left(", v, " ", v, "^{\\top} - \\mathbf{I}\\right)"))
        where = c(where, size$where)
        text = c(text, if (own) c(paste0("$v_{r} \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$, independently", if (repeats == 1) " ($r = 1$ only)." else "."), if (!g$perturbed) common_numbers_text(common)) else "The values of $\\ell$ in $\\hat{B}_{n}$ are those of $g_{n}$, and one more at the current point.")
      }
      else
      {
        size = perturbation_size(a, "hessian", w, "b")
        repeats = argument(a, "hessian_repeats")
        if (is.null(repeats)) repeats = 1
        common = argument(a, "hessian_common")
        if (g$perturbed)
        {
          if (g$factors == "estimated")
            text = c(setdiff(text, grep("^This estimate is made only", text, value = TRUE)), "(The run stops if some of the factors have an exact gradient.)")
          if ((g$repeats > 1) || (repeats > 1))
            not_described("averages of several estimates of its Hessian from perturbations")
          lines = c(lines, size$line,
                    paste0("\\delta_{n} &= \\frac{", l(paste0(x, " + c_{n} u + b_{n} v")), " - ", l(paste0(x, " + c_{n} u")), " - ", l(paste0(x, " - c_{n} u + b_{n} v")), " + ", l(paste0(x, " - c_{n} u")), "}{b_{n}}"),
                    "\\hat{B}_{n} &= -\\frac{\\delta_{n}}{4 c_{n}} \\left(v u^{\\top} + u v^{\\top}\\right)")
          text = c(text, "$v$ is drawn as $u$ is, independently.")
        }
        else
        {
          lines = c(lines, size$line,
                    paste0("D_{r} &= \\frac{\\nabla ", l(paste0(x, " + b_{n} v_{r}")), " - \\nabla ", l(paste0(x, " - b_{n} v_{r}")), "}{2 b_{n}} \\, v_{r}^{\\top}"),
                    paste0("\\hat{B}_{n} &= -", if (repeats == 1) "" else paste0("\\frac{1}{", repeats, "} \\sum_{r = 1}^{", repeats, "} "), "\\tfrac{1}{2} \\left(D_{", if (repeats == 1) "1" else "r", "} + D_{", if (repeats == 1) "1" else "r", "}^{\\top}\\right)"))
          text = c(text, "$v_{r}$ has independent elements, each $1$ or $-1$ with probability $1/2$.", common_numbers_text(common),
                   if (isTRUE(g$minibatch)) "The two gradients in $D_{r}$ are estimates of the same kind, with one minibatch for both, drawn for this.")
        }
        where = c(where, size$where)
      }
      initial = argument(a, "hessian_initial")
      memory = argument(a, "hessian_memory")
      count = if (is.null(initial)) "n" else "n + 1"
      lines = c(lines, paste0("B_{n} &= \\left(1 - w_{n}\\right) B_{n - 1} + w_{n} \\hat{B}_{n}, && w_{n} = ", if (is.null(memory)) paste0("\\frac{1}{", count, "}") else paste0("\\frac{1}{\\min\\left\\{", count, ", M\\right\\}}")))
      where = c(where, if (!is.null(memory)) where_item("M", memory, w, "the memory of the mean"))
      text = c(text, if (is.null(initial)) "$B_{n}$ is the running mean of the estimates of the second derivatives of $-\\ell$ ($B_{0} = 0$)." else paste0("$B_{n}$ is the running mean of the estimates of the second derivatives of $-\\ell$, with $B_{0} = ", number_tex(initial), " \\, \\mathbf{I}$ counted as one of them."))
    }
    lines = c(lines, switch(map,
                            sqrt = "P_{n} &= V \\left(\\left|\\Lambda\\right| + \\delta \\, \\mathbf{I}\\right) V^{\\top}, && B_{n} = V \\Lambda V^{\\top}",
                            shift = "P_{n} &= B_{n} + \\delta \\, \\mathbf{I}",
                            diagonal = "P_{n} &= \\operatorname{diag}\\left(\\left|\\left(B_{n}\\right)_{ii}\\right| + \\delta\\right)"))
    where = c(where, where_item("\\delta", delta, w, default = !is_given(a, "regularise")))
    if (map == "sqrt")
      text = c(text, "$V \\Lambda V^{\\top}$ is the eigendecomposition of $B_{n}$, and $\\left|\\Lambda\\right|$ has the absolute values of the eigenvalues.")
    if (searching)
    {
      for (key in c("rate", "decay", "offset", "warmup"))
        argument(a, key)
      argument(a, "block_repeats")
      return(list(lines = c(lines, "p_{n} &= P_{n}^{-1} g_{n}", paste0(m$y, " &= ", x, " + t_{n} \\, p_{n}")), where = where, text = c(text, line_search_text(m)), ratio = "climb"))
    }
    gain = optimiser_gain("a_{n}", argument(a, "rate"), a, w, "the gain", !is_given(a, "rate"))
    lines = c(lines, gain$line, paste0(m$y, " &= ", x, " + ", gain$symbol, " \\, P_{n}^{-1} g_{n}"))
    if (map == "shift")
      text = c(text, paste0("If $P_{n}$ is not positive definite the step is not taken: $", x, "$ keeps its value."))
    warmup = argument(a, "warmup")
    if (warmup > 0)
    {
      rate = argument(a, "warmup_rate")
      offset = a$values$offset
      decay = a$values$decay
      text = c(text, paste0("For the first ", warmup, " iterations, while the mean accumulates, the step is instead $", m$y, " = ", x, " + ", number_tex(rate), if (decay == 0) "" else paste0(" \\, ", if (offset == 0) "n" else "\\left(n + A\\right)", "^{-\\kappa}"), " \\, g_{n}$."))
    }
    list(lines = lines, where = c(where, gain$where), text = c(text, optimiser_blocking(a, m, w)), ratio = "climb")
  },
  lbfgs = function(a, m, w)
    list(lines = c(paste0("g_{n} &= \\nabla ", m$target, bracketed(m$x)), "p_{n} &= H_{n} \\, g_{n}", paste0(m$y, " &= ", m$x, " + t_{n} \\, p_{n}")),
         where = where_item("M", argument(a, "memory"), w, "the number of pairs kept", !is_given(a, "memory")),
         text = c(paste0("$\\nabla$ is the gradient in $", m$x, "$. $H_{n}$ approximates the inverse of the second derivatives of $-\\ell$ from the last $M$ pairs $\\left(s, y\\right)$ of a step $s$ of this move and the change $y$ that followed in $-g$. Start from $\\frac{s^{\\top} y}{y^{\\top} y} \\, \\mathbf{I}$, with the newest pair, and for each pair in turn, the oldest first, replace"),
                  NULL),
         formula = "H &\\leftarrow \\left(\\mathbf{I} - \\rho \\, s \\, y^{\\top}\\right) H \\left(\\mathbf{I} - \\rho \\, y \\, s^{\\top}\\right) + \\rho \\, s \\, s^{\\top}, && \\rho = \\frac{1}{y^{\\top} s}",
         after = c("A pair is kept only if $s^{\\top} y > 10^{-10} \\left\\|s\\right\\| \\left\\|y\\right\\|$. When there are no pairs, or $g_{n}^{\\top} p_{n} \\le 0$, the pairs are dropped and $p_{n} = g_{n} / \\left\\|g_{n}\\right\\|$.", line_search_text(m)),
         ratio = "climb")
)

# robbins_monro: the root of a function h of the file, by the same recursions
root_template <- function(a, m, w, h)
{
  x = m$x
  at = function(point) paste0("h", bracketed(point))
  value = paste0("$h$ is ", function_text(h, w), ". It may be random: then each value of it is a new draw, unless said otherwise.")
  gain = optimiser_gain("a_{n}", argument(a, "rate"), a, w, "the gain", !is_given(a, "rate"))
  if (!is_given(a, "jacobian_c"))
  {
    C = argument(a, "scale")
    for (key in c("regularise", "warmup"))
      argument(a, key)
    return(list(lines = c(paste0("g_{n} &= ", at(x)), gain$line, paste0(m$y, " &= ", x, " + ", gain$symbol, " \\, ", if (is.null(C)) "" else "C \\, ", "g_{n}")),
                where = c(gain$where, if (!is.null(C)) where_item("C", C, w)), text = value, ratio = "climb"))
  }
  size = perturbation_size(a, "jacobian", w, "c")
  repeats = argument(a, "jacobian_repeats")
  if (is.null(repeats)) repeats = 1
  # (the two values of h share the generator whatever common is: it is for
  # estimated factors, which h is not)
  argument(a, "jacobian_common")
  delta = argument(a, "regularise")
  warmup = argument(a, "warmup")
  v = if (repeats == 1) "v" else "v_{r}"
  one = paste0("\\frac{", at(paste0(x, " + c_{n} ", v)), " - ", at(paste0(x, " - c_{n} ", v)), "}{2 c_{n}} \\, ", v, "^{\\top}")
  rate = if (warmup > 0) argument(a, "warmup_rate") else NULL
  if ((warmup > 0) && is.null(rate))
    stop("write_algorithm: robbins_monro: warmup = n takes steps with a gain of their own: give warmup_rate.", call. = FALSE)
  list(lines = c(paste0("g_{n} &= ", at(x)), size$line, paste0("\\hat{J}_{n} &= ", if (repeats == 1) "" else paste0("\\frac{1}{", repeats, "} \\sum_{r = 1}^{", repeats, "} "), one),
                 "J_{n} &= \\left(1 - \\frac{1}{n}\\right) J_{n - 1} + \\frac{1}{n} \\hat{J}_{n}", gain$line,
                 paste0(m$y, " &= ", x, " - ", gain$symbol, " \\left(J_{n} - \\delta \\, \\sigma_{n} \\, \\mathbf{I}\\right)^{-1} g_{n}")),
       where = c(size$where, where_item("\\delta", delta, w, default = !is_given(a, "regularise")), gain$where),
       text = c(value, paste0("$", v, "$ has independent elements, each $1$ or $-1$ with probability $1/2$", if (repeats == 1) "" else ", independently for each $r$", ". The two values of $h$ in $\\hat{J}_{n}$", if (repeats == 1) "" else " with the same $r$", " are found with the same random numbers."),
                "$J_{n}$ is the running mean of the estimates of the derivative of $h$ (its Jacobian matrix), with $J_{0} = 0$, and $\\sigma_{n}$ is its largest singular value.",
                if (warmup > 0) paste0("For the first ", warmup, " iterations, while the mean accumulates, the step is instead $", m$y, " = ", x, " + ", number_tex(rate), if (a$values$decay == 0) "" else paste0(" \\, ", if (a$values$offset == 0) "n" else "\\left(n + A\\right)", "^{-\\kappa}"), " \\, g_{n}$.")),
       ratio = "climb")
}

# what a move climbs
climbed_text <- function(entry, m, w)
{
  used = factor_numbers(entry, "unadjusted_factor_index")
  if (is.null(used))
    used = setdiff(w$target_factors, factor_numbers(entry, "unadjusted_cut_factor_index"))
  paste0("This move climbs $", m$target, "$, ", "where $\\ell\\left(X\\right) = ", log_sum(used, w), "$, as a function of $", m$x, "$ with the other parameters at their current values. It does not sample.")
}
log_sum <- function(numbers, w)
  paste(vapply(numbers, function(k) paste0("\\log ", factor_symbol(w$factor_names[k]), "\\left(X\\right)"), character(1)), collapse = " + ")

# --- maximise() ---------------------------------------------------------------------------

# the factors of the objective that maximise() reports (as run_optimiser_section: those
# the moves share, or all)
objective_factors <- function(recipe, w)
{
  used = lapply(recipe$unadjusted_proposal, factor_numbers, name = "unadjusted_factor_index")
  same = all(vapply(used, function(u) identical(sort(u), sort(used[[1]])), logical(1)))
  if (same && !is.null(used[[1]])) sort(used[[1]]) else w$target_factors
}

describe_maximise <- function(run, w)
{
  if (!is.null(run$recipe$saem) || !is.null(run$recipe$pgd))
    return(describe_latent_maximisation(run, w))
  if (run$name != "MCMC")
    return(describe_search(run, w))
  document = w$document
  recipe = run$recipe
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  objective = objective_factors(recipe, w)
  add(document$heading("Objective"))
  add(document$paragraph("The function to maximise is"))
  add(document$display(paste0("\\ell\\left(X\\right) &= ", log_sum(objective, w))))
  add(factor_items(w))
  used = lapply(recipe$unadjusted_proposal, factor_numbers, name = "unadjusted_factor_index")
  if (length(unique(used)) > 1)
    add(document$paragraph("The moves do not all climb this function: each says below which factors it uses. $\\ell$ is the function reported at the end."))

  steps = optimiser_steps(run, w, list(initial_step(run, w, w$add_missing)))
  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Number of starts (chains): ", number(run$number_of_chains), default_mark("number_of_chains", w), if (run$number_of_chains > 1) ". They are independent." else ""),
    steps$settings,
    if (recipe$mcmc_burn_in > 0) paste0("Iterations not stored at the start: ", number(recipe$mcmc_burn_in)),
    if (recipe$mcmc_thin > 1) paste0("One iteration in ", recipe$mcmc_thin, " is stored"),
    paste0("Seed of the random numbers: ", number(run$seed), default_mark("seed", w)))))
  add(document$heading("Algorithm"))
  add(document$paragraph(if (run$number_of_chains > 1) "From each start:" else "From the start:"))
  add(steps$steps)
  add(steps$text)
  unmoved = setdiff(recipe$unmoved_variables, names(run$fixed))
  if (length(unmoved) > 0)
    add(document$paragraph(paste0("No move changes $", paste(vapply(unmoved, symbol_of, character(1), w = w), collapse = "$, $"), "$: the starting value is kept.")))
  add(document$paragraph(paste0("The optimum reported is the last point stored", if (run$number_of_chains > 1) " of each chain" else "", ", with $\\ell$ there and the matrix of second derivatives of $\\ell$ at it, in the parameters that the moves change", if (run$number_of_chains > 1) " (for the first chain)" else "",
                                ". The average of the stored points of the second half of the iterations is reported too, for objectives known only with noise.")))
  add(steps$moves)
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "mcmc_thin", "mcmc_burn_in", "kernel_only_moves"), c("mcmc_termination", "mcmc_weights"), "maximise")
  out
}

# find_root(): a section of robbins_monro moves
describe_root <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  number = function(v) paste0("$", number_tex(v), "$")
  steps = optimiser_steps(run, w, list(initial_step(run, w, w$add_missing)))
  several = length(recipe$unadjusted_proposal) > 1
  out = c(document$heading("Problem"),
          document$paragraph(paste0("A value of the parameters is sought at which the function", if (several) "s $h$ of the moves below are" else " $h$ of the move below is", " 0.")),
          document$heading("Settings"),
          document$items(c(paste0("Number of starts (chains): ", number(run$number_of_chains), default_mark("number_of_chains", w), if (run$number_of_chains > 1) ". They are independent." else ""), steps$settings,
                           if (recipe$mcmc_burn_in > 0) paste0("Iterations not stored at the start: ", number(recipe$mcmc_burn_in)), if (recipe$mcmc_thin > 1) paste0("One iteration in ", recipe$mcmc_thin, " is stored"),
                           paste0("Seed of the random numbers: ", number(run$seed), default_mark("seed", w)))),
          document$heading("Algorithm"), document$paragraph(if (run$number_of_chains > 1) "From each start:" else "From the start:"), steps$steps, gsub("is the gradient that it used", "is the value of $h$ that it used", steps$text, fixed = TRUE),
          document$paragraph("The root reported is the last point stored, with the length of the last $g_{n}$. The average of the stored points of the second half of the iterations is reported too: it is the estimate to use when $h$ is random."),
          steps$moves)
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "mcmc_thin", "mcmc_burn_in", "kernel_only_moves"), c("mcmc_termination", "mcmc_weights"), "find_root")
  out
}

# the iterations of a section of optimisers: list(settings, steps, text, moves)
optimiser_steps <- function(run, w, start)
{
  document = w$document
  recipe = run$recipe
  a = bound_arguments(run$termination, "mcmc_termination", w$constants)
  moves = describe_moves(recipe, recipe$order_of_mcmc, w)
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  sweep = sweep_steps(length(moves), setdiff(seq_along(moves), skipped), run$weights)
  text = character(0)
  stop_step = NULL
  if (a$name == "iterations")
  {
    settings = paste0("Iterations: $N = ", number_tex(argument(a, "n")), "$", if (is.null(get_method(recipe, "mcmc_termination"))) " (default)" else "")
    loop = "For $n = 1, \\ldots, N$:"
  }
  else if (a$name == "converged")
  {
    settings = c(paste0("Tolerance for the length of $g_{n}$: $\\eta = ", number_tex(argument(a, "gradient")), "$", if (is_given(a, "gradient")) "" else " (default)"),
                 paste0("Most iterations: $N = ", number_tex(argument(a, "max_iterations")), "$", if (is_given(a, "max_iterations")) "" else " (default)"))
    loop = "For $n = 1, 2, \\ldots$:"
    stop_step = "Stop if every move has $\\left\\|g_{n}\\right\\| < \\eta$ or has stalled, or if $n = N$."
    text = document$paragraph(paste0("The $g_{n}$ of a move is the gradient that it used, found before its step.", if (any(vapply(moves, function(m) isTRUE(m$searches), logical(1)))) "" else " (Only a move with a line search can stall.)"))
  }
  else
  {
    settings = "Iterations: set by a stopping rule (see \"Not described\")"
    loop = "For $n = 1, 2, \\ldots$, until the stopping rule ends the run:"
    w$add_missing(paste("termination", a$name), "the rule for stopping is not written out")
  }
  list(settings = settings, steps = document$steps(c(start, list(c(list(loop), sweep, if (is.null(stop_step)) NULL else list(stop_step))))), text = text, moves = move_sections(moves, w, skipped))
}

# a search by annealing beyond power 1: SMC, then what maximise() takes from it
describe_search <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  sequence = run$sequence$sequences[[1]]
  a = bound_arguments(sequence, "smc_sequence", w$constants)
  level_set = a$name == "level_set"
  kind = if (level_set) recipe$level_set_objective else recipe$annealing_objective
  if (is.null(kind)) kind = "likelihood"
  priors = w$target_factors[vapply(w$factors[w$target_factors], is_prior_factor, logical(1))]
  listed = if ("factors" %in% names(a$values)) a$values$factors else NULL
  objective = if (!is.null(listed)) sort(as.integer(listed)) else if (kind == "likelihood") setdiff(w$target_factors, priors) else w$target_factors
  out = c(document$heading("Objective"),
          document$paragraph("The function to maximise is"), document$display(paste0("\\ell\\left(X\\right) &= ", log_sum(objective, w))),
          document$paragraph(if (level_set) "The search is by the sequential Monte Carlo sampler below." else "The search is by the sequential Monte Carlo sampler below, whose targets concentrate on the maximum as the power grows beyond 1."))
  run$recipe$track_best_variable = NULL
  out = c(out, describe_smc(run, w))
  whole = length(w$whole) > 0
  out = c(out, document$heading("The optimum"),
          document$paragraph(paste0("The optimum found is the particle $X_{i}$ of the last generation (after its moves) with the largest $\\ell\\left(X_{i}\\right)$.",
                                    if (level_set) "" else " The best point seen is reported too: the one with the largest $\\ell$ among the last generation and every generation that was reweighted from a power of 1 or more.")))
  if (is.null(run$refine))
    return(c(out, document$paragraph("The matrix of second derivatives of $\\ell$ at the optimum is reported with it.")))
  # the local optimisers that go on from the best point
  local = run$refine_run
  w$smc = FALSE
  prepare_moves = optimiser_steps(local, w, list(paste0("Start $X$ at ", if (level_set) "the optimum found" else "the best point seen", ".")))
  c(out, document$heading("Local search"),
    document$paragraph(paste0("The section ", document$code(run$refine), " of the file then climbs from there to the optimum reported, with $\\ell$ and its second derivatives there:")),
    document$items(prepare_moves$settings), prepare_moves$steps, prepare_moves$text,
    document$paragraph("The moves of the local search are"), prepare_moves$moves)
}

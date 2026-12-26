# write_algorithm(): likelihoods that integrate a variable out of the model,
# integrate x with laplace(), is(points = N), forward and enumeration, and the
# factor forward(inner) of another file's model. Written from
# LaplaceApproximation::fit and LaplaceLikelihoodEstimator::log_approximation,
# ImportanceSampler and ElementImportanceEstimator, and
# ParticleFilter::finite_state_log_likelihood with ForwardRecursion (src/).
# (integrate u with smc(...) is in write_algorithm_inner.R.)

# the section for factor k, as list(lines, what) or list(reason); NULL for other factors
integrated_section <- function(k, w)
{
  node = w$factors[[k]]$algorithmic_likelihood
  if (!is.list(node) || !is.list(node$model) || !(node$type %in% c("laplace", "is", "forward", "smc")))
    return(NULL)
  tryCatch(switch(node$type, laplace = laplace_factor_section(k, node, w), is = importance_factor_section(k, node, w), forward = forward_factor_section(k, node, w), smc = smc_factor_section(k, node, w)),
           ilike_not_described = function(e) list(reason = conditionMessage(e)))
}

known_settings <- function(node, known, what)
{
  extra = Filter(function(key) length(node[[key]]) > 0, setdiff(names(node), known))
  if (length(extra) > 0)
    not_described(paste(what, "has the setting", extra[1]))
}

# what is integrated: the density p(x | X) of the variable and the product g of the
# densities that read it, as list(text, x)
integrand <- function(k, node, w)
{
  known_settings(node$model, c("factor", recipe_parts_not_algorithm), "its inner model")
  all = variables_tex(gsub(",", ";", node$model_file, fixed = TRUE), w)
  joint = grepl(",", node$model_file, fixed = TRUE)
  x = if (joint) "z" else all
  factors = node$model$factor
  if ((length(factors) < 2) || is.null(factors[[1]]$evaluate_log_prior) || !all(vapply(factors[-1], function(f) !is.null(f$evaluate_log_likelihood), logical(1))))
    not_described("a term that reads the variable is not a density with a known value")
  own = Filter(Negate(is.null), lapply(factors[-1], function(f)
  {
    name = function_name_of(f$evaluate_log_likelihood)
    if (is.null(name) || startsWith(name, "ilike_")) NULL else function_text(f$evaluate_log_likelihood, w)
  }))
  list(x = x, text = paste0("$", if (joint) "z = ", all, "$", if (joint) ", the vector of all their elements," else "", " is integrated out of the model, so it is not one of the parameters $X$ of the target. $p\\left(", x, " \\mid X\\right)$ is its density in the model, and $g\\left(", x, ", X\\right)$ is the product of the densities of everything else in the model that reads it",
                            if (length(own) > 0) paste0(" (their logs include the value of ", paste(unlist(own), collapse = " and of "), ")") else "",
                            if (length(node$rank_one_factor) > 0) paste0(", with the soft constraint", if (length(node$extra_soft_factors) > 0) "s" else "", " on its sum") else "", ". The value of $", factor_symbol(w$factor_names[k]), "\\left(X\\right)$ "))
}
# (changed: what a sequence of targets outside changes in it, after X in f, after X in g, and after g)
integral_tex <- function(k, x, w, changed = c("", "", ""))
  paste0(factor_symbol(w$factor_names[k]), "\\left(X", changed[1], "\\right) &", "= \\int p\\left(", x, " \\mid X\\right) \\, g\\left(", x, ", X", changed[2], "\\right)", changed[3], " \\, d", x)

# --- the Laplace approximation -----------------------------------------------------------

laplace_factor_section <- function(k, node, w)
{
  document = w$document
  known_settings(node, c("type", "simulate", "constraint", "constraints", "rank_one_factor", "rank_one_variable", "extra_soft_factors", "extra_soft_variables", "model_file", "model", "parameters", "kernels_only", "constants"), "the factor")
  a = bound_arguments(list(type = "laplace", parameters = c(list(model = node$model_file), as.list(node$parameters))), "algorithmic_likelihood", w$constants)
  argument(a, "model")
  differenced = argument(a, "hessian") != "exact"
  sparse = argument(a, "sparse")
  tolerance = argument(a, "tolerance")
  most = argument(a, "max_iterations")
  unused_arguments(a)
  terms = integrand(k, node, w)
  x = terms$x
  names = variable_names(gsub(",", ";", node$model_file, fixed = TRUE))
  z = x
  hat = paste0("\\hat{", z, "}")
  h = function(at) paste0("h\\left(", at, "\\right)")

  # exact constraints, A z = 0
  specs = if (length(node$constraints) > 0) node$constraints else if (length(node$constraint) > 0) node$constraint else rep("none", length(names))
  rows = unlist(lapply(seq_along(specs), function(j)
  {
    symbol = symbol_of(names[j], w)
    if (specs[j] == "none") NULL
    else if (specs[j] == "sum") paste0("the sum of the elements of $", symbol, "$")
    else if (startsWith(specs[j], "components:")) paste0("the sum of $", symbol, "$ over each connected part of the graph ", document$code(sub("^components:", "", specs[j])))
    else if (startsWith(specs[j], "scaled_components:")) paste0("the sum of $", symbol, "$ over each connected part with two nodes or more of the graph ", document$code(sub("^scaled_components:", "", specs[j])))
    else not_described("it has an exact constraint of another kind")
  }))
  constrained = length(rows) > 0
  shifted = paste0("$p$ is the solution of $\\left(P + \\delta \\, \\mathbf{I}\\right) p = g'$", if (constrained) paste0(" for which $A \\left(", z, " + p\\right) = 0$, by a projection in the metric of that matrix") else "",
                   ", with $\\delta$ zero if $P$ is positive definite, and otherwise the first of $10^{-8} m, 10^{-7} m, \\ldots$ for which the sum is, where $m$ is the largest absolute value on the diagonal of $P$ (at least 1)",
                   if (constrained || (length(node$rank_one_factor) > 0)) ". (With the sparse matrices that are used above 200 elements, this test is made without the parts of $P$ that come from constraints on sums, exact or soft.)" else "")
  eigen = "$p = V \\left(\\left|\\Lambda\\right| + 10^{-10} \\, \\mathbf{I}\\right)^{-1} V^{\\top} g'$, where $P = V \\Lambda V^{\\top}$ is an eigendecomposition and $\\left|\\Lambda\\right|$ has the absolute values of the eigenvalues"
  direction = if (constrained || (sparse == "true")) paste0("Find the direction $p$: ", shifted, if (endsWith(shifted, ")") && grepl("sparse matrices", shifted)) "" else ".")
              else if (sparse == "false") paste0("Find the direction ", eigen, ".")
              else paste0("Find the direction. If $", z, "$ has at most 200 elements, ", eigen, ". If it has more, ", shifted, if (grepl("sparse matrices", shifted)) "" else ".")
  P = if (constrained) "-H + A^{\\top} A" else "-H"
  lines = c(document$heading(paste0("The Laplace approximation that computes $", factor_symbol(w$factor_names[k]), "$")),
    document$paragraph(paste0(terms$text, "is the Laplace approximation of the integral")),
    document$display(paste0(factor_symbol(w$factor_names[k]), "\\left(X\\right) &\\approx \\int ", h(x), " \\, d", x, ", && ", h(x), " = p\\left(", x, " \\mid X\\right) \\, g\\left(", x, ", X\\right)")),
    document$paragraph(paste0("which is found again at each $X$ with no random numbers.",
                              if (constrained) paste0(" There is an exact constraint, $A ", z, " = 0$: ", paste(rows, collapse = ", and "), " is 0", if ((length(rows) > 1) || any(grepl("omponents:", specs))) " ($A$ has a row for each sum)" else " ($A$ has one row)", ". The integral is then over the points that satisfy it, against a point mass at $A ", z, " = 0$.") else "",
                              " Write $g'$ and $H$ for the gradient and the matrix of second derivatives of $\\log h$ in $", z, "$, and $P = ", P, "$.")),
    document$steps(list(
      paste0("Start $", z, "$ at 0 or, for a value of $X$ proposed by a move, at the $", hat, "$ of the current value. If $", h(z), " = 0$ there, the value of the factor is 0."),
      list(paste0("Repeat, at most ", number_tex(most), " times:"),
           paste0("Stop if $\\left\\|g'\\right\\| < ", number_tex(tolerance), "$", if (constrained) " (its part along the constraint)" else "", "."),
           direction,
           paste0("Set $", z, " \\leftarrow ", z, " + s \\, p$, with $s$ the first of $1, \\frac{1}{2}, \\frac{1}{4}, \\ldots$ (at most 60 of them) for which $\\log h$ does not fall by more than $10^{-12}$ of its size. Stop if there is none.")),
      paste0("Set $", hat, "$ to the point reached, the mode of $h$."))),
    if (differenced) document$paragraph(paste0("Where the model does not give its second derivatives, $H$ is found by differences of the gradient. Its column $j$ is $\\left(g'\\left(", z, " + h_{j} u_{j}\\right) - g'\\left(", z, " - h_{j} u_{j}\\right)\\right) / \\left(2 h_{j}\\right)$, with $u_{j}$ the unit vector of element $j$ and $h_{j} = 10^{-5} \\max\\left\\{1, \\left|", z, "_{j}\\right|\\right\\}$, and it is then made symmetric.",
      if (sparse != "false") paste0(if (sparse == "true") " Here, with" else " With", " sparse matrices, several columns are found from one such difference, along the sum of their unit vectors, when no row of $H$ has an element in two of them; $h$ is then $10^{-5} \\max\\left\\{1, \\max_{j} \\left|", z, "_{j}\\right|\\right\\}$.") else "",
      if (!constrained && (sparse != "true")) paste0(" In this case, if $", z, "$ has more than 10 elements", if (sparse == "false") "" else " and at most 200", ", the direction $p$ is not the one above but that of L-BFGS, from the gradients of the last 10 steps ($p$ is the gradient, divided by its length if that is above 1, at the first step), a step also has to raise $\\log h$ by at least $10^{-4} \\, s \\, p^{\\top} g'$, and $H$ is found only once, at $", hat, "$.") else "")),
    document$paragraph("The value of the factor is then"),
    document$display(if (constrained) paste0("\\log ", factor_symbol(w$factor_names[k]), "\\left(X\\right) &= \\log ", h(hat), " + \\frac{d - r}{2} \\log\\left(2 \\pi\\right) - \\frac{1}{2} \\log \\left|P\\right| - \\frac{1}{2} \\log \\left|A P^{-1} A^{\\top}\\right|")
                     else paste0("\\log ", factor_symbol(w$factor_names[k]), "\\left(X\\right) &= \\log ", h(hat), " + \\frac{d}{2} \\log\\left(2 \\pi\\right) - \\frac{1}{2} \\log \\left|P\\right|")),
    document$paragraph(paste0("with $P$ at $", hat, "$, $d$ the number of elements of $", z, "$", if (constrained) ", $r$ the number of rows of $A$" else "", " (and $2 \\pi$ has the number $\\pi$). It is exact when $", x, "$ is normal given $X$ and the data. The run stops if $P$ is not positive definite there.")))
  list(lines = lines, what = "a likelihood with a variable integrated out by the Laplace approximation, described below")
}

# --- importance sampling -----------------------------------------------------------------

importance_factor_section <- function(k, node, w)
{
  document = w$document
  known_settings(node, c("type", "model_file", "model", "parameters", "kernels_only", "constants", "element", "rqmc_transform", "simulate"), "the factor")
  a = bound_arguments(list(type = "is", parameters = c(list(model = node$model_file), as.list(node$parameters))), "algorithmic_likelihood", w$constants)
  # (how the work is shared, and whether the points are kept for sample_path, change no draw)
  for (option in c("model", "parallel", "grain_size", "keep"))
    argument(a, option)
  points = argument(a, "points")
  draws = random_draws(argument(a, "random_numbers"), argument(a, "rqmc_scramble"))
  rqmc = draws$kind == "rqmc"
  smoothed = argument(a, "smoothing") != "none"
  as = if (is_given(a, "as")) argument(a, "as")
  inside = argument(a, "anneal") != "outside"
  unused_arguments(a)
  if (!is.null(as))
  {
    if (!is.null(node$element) || (inside && !(k %in% w$inside)))
      not_described("anneal = inside without an annealing sequence that has this factor")
    if (smoothed)
      not_described("Pareto smoothing of the weights of points that are a variable")
    return(points_factor_section(k, node, as, points, inside, w))
  }
  if (inside && !(k %in% w$inside))
    not_described("anneal = inside without an annealing sequence that has this factor")
  by_element = !is.null(node$element)
  if (by_element && smoothed)
    stop("write_algorithm: is(..., by = element) has no Pareto smoothing, so the run would stop.", call. = FALSE)
  blocks = if (by_element && isTRUE(as.logical(node$element$correlated))) node$element$blocks else 0
  # (its points are then kept, and weighted again at each target)
  sequences = unlist(lapply(w$recipe$method, function(m) m$smc_sequence$type))
  kept = inside || (w$smc && identical(sequences, "parameter"))
  if (kept && by_element)
    not_described("its points, element by element, along a sequence of targets that changes it")
  if (w$smc && !kept && any(sequences != "annealing") && !(identical(sequences, "data") && !enters_with_data(k, w)))
    not_described("its points may be kept and weighted again along the sequence of targets")
  terms = integrand(k, node, w)
  x = terms$x
  f = factor_symbol(w$factor_names[k])
  N = number_tex(points)
  # (at the target of a sequence outside that changes it)
  changed = if (inside) c("; \\lambda", "", "^{\\lambda}") else if (kept) c("; s", "; s", "") else c("", "", "")
  at_point = paste0("g\\left(", x, "^{(n)}, X", changed[2], "\\right)", changed[3])
  lines = c(document$heading(paste0("The importance sampling that estimates $", f, "$")),
    document$paragraph(paste0(terms$text, "is an estimate of the integral")),
    document$display(integral_tex(k, x, w, changed)),
    if (by_element) c(
      document$paragraph(paste0("The elements of $", x, "$ are independent given $X$, and each density in $g$ reads at most one of them. So $g$ is a product $g_{0}\\left(X\\right) \\prod_{j} g_{j}\\left(", x, "_{j}, X\\right)$, and the integral of each element is estimated on its own:")),
      document$steps(list(paste0("For $n = 1, \\ldots, ", N, "$", if (rqmc) "" else ", independently", ": draw $", x, "^{(n)} \\sim p\\left(\\cdot \\mid X\\right)$", if (rqmc) " with the quasi-random point $n$, below" else "", "."),
                          "Estimate the integral from these points by")),
      document$display(paste0("\\hat{", f, "}\\left(X\\right) &= g_{0}\\left(X\\right) \\prod_{j} \\frac{1}{", N, "} \\sum_{n = 1}^{", N, "} g_{j}\\left(", x, "_{j}^{(n)}, X\\right)")))
    else c(
      document$steps(Filter(Negate(is.null), list(paste0("For $n = 1, \\ldots, ", N, "$", if (rqmc) "" else ", independently", ": draw $", x, "^{(n)} \\sim p\\left(\\cdot \\mid X\\right)$", if (rqmc) " with the quasi-random point $n$, below" else "", if (smoothed) paste0(", and let $g_{n} = ", at_point, "$") else "", "."),
                          if (smoothed) paste0("Smooth $g_{1}, \\ldots, g_{", N, "}$ by the Pareto smoothing below.") else NULL,
                          "Estimate the integral from these points by"))),
      document$display(paste0("\\hat{", f, "}\\left(X", changed[1], "\\right) &= \\frac{1}{", N, "} \\sum_{n = 1}^{", N, "} ", if (smoothed) "g_{n}" else at_point))),
    if (rqmc) c(document$paragraph(paste0("The draw is made with the standard normal numbers $\\Phi^{-1}\\left(u\\right)$, where $u$ has the coordinates of point $n$ and $\\Phi$ is the distribution function of $\\mathcal{N}\\left(0, 1\\right)$: one coordinate for each number that the draw takes, in the order of the elements of $", x, "$. (A draw from $\\mathcal{N}\\left(m, V\\right)$ is $m + L z$ with these numbers $z$, and $V = L L^{\\top}$.)")),
                document$paragraph(rqmc_text(N, draws$scramble, ""))),
    if (kept) document$paragraph(paste0("Here $", if (inside) "\\lambda" else "s", "$ is its value at the target. The points of a value of $X$ are drawn once and kept from one target to the next, with that $X$ when it is copied in a resampling: only the weights change, so no random numbers are drawn while the next target is chosen.")),
    document$paragraph(paste0("The estimate is ", if (smoothed) "biased (by the smoothing)" else "unbiased", ", and it is used wherever $", f, "\\left(X\\right)$ is written. Each new $X$ has new points", if (blocks > 0) ", from random numbers that are partly kept, as described next" else "",
                              if (by_element) "." else paste0("; the weight of point $n$ among them is $", if (smoothed) "g_{n}" else at_point, "$ divided by the sum over the points."))),
    if (blocks > 0) element_blocks_text(blocks, x, f, w),
    if (smoothed) smoothing_section(w))
  list(lines = lines, what = "a likelihood with a variable integrated out, estimated by importance sampling as described below")
}

# is(points = N, as = T): the points are the rows of a variable T of the target, so the
# average is a function of the parameters and not an estimate
points_factor_section <- function(k, node, as, points, inside, w)
{
  document = w$document
  terms = integrand(k, node, w)
  f = factor_symbol(w$factor_names[k])
  T = symbol_of(as, w)
  N = number_tex(points)
  text = sub(paste0("The value of $", f, "\\left(X\\right)$ "), "", terms$text, fixed = TRUE)
  list(lines = c(document$heading(paste0("The average that is $", f, "$")),
      document$paragraph(paste0(text, "The integral is estimated by importance sampling with ", N, " points, and these points are parameters: they are the rows $", T, "_{1}, \\ldots, ", T, "_{", N, "}$ of $", T, "$. Each has the density $p\\left(", T, "_{n} \\mid X\\right)$ of $", terms$x, "$, among the prior densities of the target. The factor is")),
      document$display(paste0(f, "\\left(X", if (inside) "; \\lambda" else "", "\\right) &= \\frac{1}{", N, "} \\sum_{n = 1}^{", N, "} g\\left(", T, "_{n}, X\\right)", if (inside) "^{\\lambda}" else "")),
      document$paragraph(paste0("so a move changes the points only where it is said to. The weight of $", T, "_{n}$ as a value of $", terms$x, "$ is $g\\left(", T, "_{n}, X\\right)", if (inside) "^{\\lambda}" else "", "$ divided by the sum over the rows."))),
    what = "the average of a likelihood over points that are among the parameters, described below")
}

# --- sums over a state with finitely many values -------------------------------------------

forward_factor_section <- function(k, node, w)
{
  document = w$document
  f = factor_symbol(w$factor_names[k])
  statements = is.null(node$import_path)
  p = node$parameters
  known_settings(p, c("path", "states", "independent", "sum", "sum_gradients", "sum_value_gradients", "finite_names", "finite_lengths", "finite_sizes", if (statements) c("lagged", "lagged_states")), "the factor")
  several = (length(p$finite_names) > 1) || any(p$finite_lengths > 1)
  lagged = length(p$lagged) > 0
  if (isTRUE(p$independent) && (several || lagged))
    not_described("its variable has several parts")
  heading = document$heading(paste0("The sum that computes $", f, "$"))
  if (isTRUE(p$independent))
  {
    x = variables_tex(node$model_file, w)
    index = ssm_time_index(node$model, w$constants)
    return(list(lines = c(heading,
      document$paragraph(paste0("$", x, "$ is summed out of the model, so it is not one of the parameters $X$ of the target. Its ", number_tex(index$last - index$first + 1), " elements are independent given $X$, each with the values $1, \\ldots, ", number_tex(p$states), "$. The value of $", f, "\\left(X\\right)$ is, exactly,")),
      document$display(paste0(f, "\\left(X\\right) &= \\prod_{i = 1}^{", number_tex(index$last - index$first + 1), "} \\sum_{k = 1}^{", number_tex(p$states), "} \\Pr\\left(", x, "_{i} = k \\mid X\\right) \\, g_{i}\\left(k, X\\right)")),
      document$paragraph(paste0("where $g_{i}\\left(k, X\\right)$ is the product of the densities of the data whose statements read $", x, "_{i}$, at $", x, "_{i} = k$ (1 if there are none)."))),
      what = "a likelihood with a discrete variable summed out exactly, described below"))
  }
  if (statements)
  {
    x = variables_tex(node$model_file, w)
    index = ssm_time_index(node$model, w$constants)
    state = if (!several) paste0("element $t$ of $", x, "$, one of the values $1, \\ldots, K$ with $K = ", number_tex(p$states), "$") else
      paste0(paste(vapply(seq_along(p$finite_names), function(i) paste0(if (p$finite_lengths[i] > 1) paste0("row $t$ of $", symbol_of(p$finite_names[[i]], w), "$ ($", number_tex(p$finite_lengths[i]), "$ elements, each") else paste0("element $t$ of $", symbol_of(p$finite_names[[i]], w), "$ (") , " with the values $1, \\ldots, ", number_tex(p$finite_sizes[i]), "$)"), character(1)), collapse = ", and "),
             ", together. The $K = ", number_tex(p$states), "$ values that they can have together are numbered $1, \\ldots, K$")
    items = document$items(c(paste0("State $x_{t}$: ", state),
      paste0("First state, $p\\left(k\\right) = \\Pr\\left(x_{1} = k\\right)$: given by the statement", if (several) "s for the first elements or rows (the product of their probabilities)" else " for its first element"),
      paste0("Transition, $P_{t}\\left(j, k\\right) = \\Pr\\left(x_{t} = k \\mid x_{t - 1} = j\\right)$: given by the statement", if (several) "s for those at $t$ (the product of their probabilities)" else " for its element $t$"),
      paste0("Measurements, $g\\left(y_{t} \\mid k\\right)$: the product of the densities of the data whose statements read ", if (several) "the state at" else "element", " $t$, ", if (lagged) "and not the one before, " else "", "at $x_{t} = k$ (1 if there are none)"),
      if (lagged) paste0("Measurements that also read the state before, $h_{t}\\left(j, k\\right)$: the product of the densities of the data whose statements read ", paste(vapply(p$lagged_states, function(v) paste0("$", symbol_of(v, w), "$"), character(1)), collapse = " and "), " at $t$ and $t - 1$, at $x_{t - 1} = j$ and $x_{t} = k$ (1 if there are none)"),
      paste0("Steps: $t = 1, \\ldots, ", number_tex(index$last - index$first + 1), "$")))
    about = paste0("$", x, "$ is summed out of the model, so it is not one of the parameters $X$ of the target. ")
  }
  else
  {
    inner = new.env()
    for (key in ls(w))
      assign(key, get(key, envir = w), envir = inner)
    inner$whole = NULL
    inner$missing = list()
    prepare_description(list(recipe = node$model), inner)
    inner$constants = utils::modifyList(as.list(node$constants), as.list(w$constants))
    filter_options_not_described(node$model, inner)
    index = ssm_time_index(node$model, inner$constants)
    transition = describe_transition(node$model, inner)
    if (!transition$density)
      stop("write_algorithm: forward(inner) needs the density of the transition, which the model does not give, so the run would stop.", call. = FALSE)
    items = model_items(node$model, inner, transition, describe_measurements(inner), index)
    if (length(inner$whole) > 0)
      not_described(paste(inner$whole, collapse = ", "))
    if (length(inner$missing) > 0)
      not_described(inner$missing[[1]]$reason)
    items = c(items, document$paragraph(paste0("The state has the values $1, \\ldots, K$, with ", if (length(p$states) > 0 && (p$states > 0)) paste0("$K = ", number_tex(p$states), "$") else "$K$ the size of the transition's matrix",
      ". Write $p\\left(k\\right)$ for the probability of $k$ at the first step, $P_{t}\\left(j, k\\right)$ for that of a move from $j$ at step $t - 1$ to $k$ at step $t$", if (index$predictions == 1) "" else paste0(" (by the ", index$predictions, " transitions together)"), ", and $g\\left(y_{t} \\mid k\\right)$ for the product of the measurements' densities at $x_{t} = k$.")))
    about = paste0("The model of ", document$code(basename(node$import_path)), ", with the parameters $X$ held at their values, which its functions may read, is this state-space model. ")
    w$functions_used = inner$functions_used
  }
  h = if (lagged) " \\, h_{t}\\left(j, k\\right)" else ""
  list(lines = c(document$heading(paste0("The forward algorithm that computes $", f, "$")),
    document$paragraph(paste0(about, "The letters in this section are its own.")), items,
    document$paragraph("The likelihood of the data is found exactly, by a sum over the values of the state at each step:"),
    document$display(c("c_{1} &= \\sum_{k} p\\left(k\\right) \\, g\\left(y_{1} \\mid k\\right)", "\\phi_{1}\\left(k\\right) &= p\\left(k\\right) \\, g\\left(y_{1} \\mid k\\right) / c_{1}",
                       "c_{t} &= \\sum_{k} g\\left(y_{t} \\mid k\\right) \\sum_{j} \\phi_{t - 1}\\left(j\\right) P_{t}\\left(j, k\\right)" %+% h %+% ", && t > 1", "\\phi_{t}\\left(k\\right) &= g\\left(y_{t} \\mid k\\right) \\sum_{j} \\phi_{t - 1}\\left(j\\right) P_{t}\\left(j, k\\right)" %+% h %+% " / c_{t}, && t > 1",
                       paste0("\\log ", f, "\\left(X\\right) &= \\sum_{t} \\log c_{t}"))),
    document$paragraph("$\\phi_{t}\\left(k\\right)$ is the probability of $x_{t} = k$ given the data up to step $t$."), if (enters_with_data(k, w)) following_text(k, "forward", w)),
    what = "a likelihood with a hidden Markov chain summed out exactly, described below")
}

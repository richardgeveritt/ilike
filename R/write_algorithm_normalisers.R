# write_algorithm(): estimates of 1 / Z(theta) for a distribution whose normalising constant is not known, x ~ ising(...,
# normaliser = sav(...) | estimate(smc(...), debias = ...)), and the block-Poisson estimate of the exponential of a scoring
# rule. Written from UnnormalisedNormaliserEstimator and its output, FieldPath and block_poisson.h (src/).

# the section for factor k, as list(lines, what) or list(reason); NULL for other factors
normaliser_section <- function(k, w)
{
  f = w$factors[[k]]
  if (is.null(f$unnormalised_normaliser))
    return(NULL)
  tryCatch(normaliser_factor_section(k, f$unnormalised_normaliser, w), ilike_not_described = function(e) list(reason = conditionMessage(e)))
}

normaliser_factor_section <- function(k, s, w)
{
  document = w$document
  if (!is.null(s$path) && !w$smc)
    stop("write_algorithm: normaliser = sav(at = adaptive) is for SMC, so the run would stop.", call. = FALSE)
  if (isTRUE(as.logical(s$at_adaptive)) && is.null(s$path) && !(w$smc && identical(w$weighting, "marginal")))
    stop("write_algorithm: normaliser = sav(at = adaptive) without a path is for SMC with weighting = marginal, so the run would stop.", call. = FALSE)
  block = !is.null(s$engine)
  known_settings(s, c("variable", "potential", "sweep", "exact", "sweeps", "points", "normaliser", "at", "at_adaptive", "bridges", "bridge_sweeps", "replicates", "resampling", "resampling_scheme",
                      "normalise", "plugin", "roulette", "taylor", "block_poisson", "engine", "path", if (block) c("waste_free", "target")), "the estimate")
  x = symbol_of(s$variable, w)
  b = parameters_tex(s$normaliser, w)
  vector = length(s$normaliser) > 1
  R = if (is.null(s$replicates)) 1 else s$replicates
  name = factor_symbol(w$factor_names[k])
  value = paste0("\\hat{", name, "}\\left(X\\right)")
  gamma = density_symbol(s$variable, w)
  it = if (is.null(s$replicates) || (R == 1) || (!is.null(s$taylor) && isTRUE(s$taylor$joint))) "It is" else "Each is"
  field = list(it = it, x = x, b = b, vector = vector, gamma = gamma, Z = constant_symbol(x), settings = s, one = if (R > 1) "one replicate of " else "")
  joint = !is.null(s$taylor) && isTRUE(s$taylor$joint) && (R > 1)
  E = if ((R > 1) && !joint) "E" else value
  own_fields = function(name) is.null(name) || startsWith(name, "ilike_")
  base = !block && own_fields(function_name_of(s[["sweep"]])) && (is.null(s$exact) || own_fields(function_name_of(s$exact)))
  written = if (!is.null(s$path)) path_of_nodes_text(field, E, w)
            else if (is.null(s$plugin)) sav_text(field, E, w)
            else if (!is.null(s$block_poisson)) block_poisson_constant_text(field, s$block_poisson, E, name, w)
            else if (!is.null(s$taylor)) taylor_text(field, s$taylor, E, if (joint) R else 1, w)
            else if (!is.null(s$roulette)) roulette_text(field, s$roulette, E, w)
            else list(lines = c(document$paragraph(paste0(field$it, " $", if (field$it == "It is") E else "E", " = 1 / \\hat{Z}\\left(", b, "\\right)$, with $\\hat{Z}$ the estimate below. This is not an unbiased estimate of $1 / ", field$Z, "$, so the distribution that results is approximate: it comes closer to the right one with more particles and more steps.")),
                                constant_smc_text(field, s$plugin, w)))
  lines = c(document$heading(paste0("The estimate of the unknown constant, $", name, "$")),
    document$paragraph(paste0("The distribution of $", x, "$ given $", b, "$ is known only up to a constant. ", if (R > 1) paste0("For one of its $", R, "$ replicates, $") else "$", field$Z, "\\left(", b, "\\right)$, the sum (or integral) over all values $u$ ",
      if (R > 1) "of a replicate " else paste0("of $", x, "$ "), "of $", gamma, "\\left(u \\mid ", b, "\\right)$", if (base) " times the probability of $u$ under equal probabilities for the values of each element" else "", ", is not known. Here ", density_meaning(s$variable, "u", b, R, w),
      ". The value used for $", name, "\\left(X\\right)$ is an estimate, $", value, "$, of $1 / ", field$Z, "\\left(", b, "\\right)", if (R > 1) paste0("^{", R, "}") else "", "$", if (is.null(s$plugin) && is.null(s[["normalise"]])) ", times a number that does not depend on $X$" else "",
      ". The letters in this section are its own.")),
    if ((R > 1) && !joint) document$paragraph(paste0("$", value, "$ is the product of $", R, "$ independent estimates $E$, one for each replicate", if (isTRUE(w$sequence$name == "data")) " that the current target has. The estimate for a replicate is made when it enters" else "", ".")),
    written$lines,
    if (isTRUE(written$signed)) signed_text(value, w),
    if (isTRUE(s$block_poisson$correlated)) correlated_text(name, "the random numbers of the blocks are", blocks_change(s$block_poisson$blocks, FALSE, w), w)
    else document$paragraph("Each new $X$ has a new estimate, made with new draws."))
  w$constants_written = c(w$constants_written, s$variable)
  list(lines = lines, what = paste0("an estimate of the unknown constant $1 / ", field$Z, if (R > 1) paste0("^{", R, "}") else "", "$, described below"))
}

# n sweeps, given what
sweeps_by <- function(n, field, w) paste0(if (n == 1) "a sweep" else paste0("$", number_tex(n), "$ sweeps"))

# M draws at the parameters, weighted or moved to the fixed point
sav_text <- function(field, E, w)
{
  document = w$document
  s = field$settings
  M = s$points
  K = if (is.null(s$bridges)) 0 else s$bridges
  population = !is.null(s$resampling) && (s$resampling > 0)
  draw = field_draw(s, w)
  gamma = function(u, b) paste0(field$gamma, "\\left(", u, " \\mid ", b, "\\right)")
  hats = paste(vapply(s$normaliser, function(n) paste0("\\hat{", symbol_of(n, w), "}"), character(1)), collapse = ", ")
  brackets = function(text) if (field$vector) bracketed(text) else text
  M_tex = number_tex(M)
  sum = if (M == 1) "" else paste0("\\frac{1}{", M_tex, "} \\sum_{i = 1}^{", M_tex, "} ")
  normalise = s[["normalise"]]
  below = if (is.null(normalise)) "" else paste0("\\frac{1}{\\hat{Z}", bracketed(hats), "} ")
  first = paste0(if (M == 1) "Draw $u_{1}$" else paste0("For $i = 1, \\ldots, ", M_tex, "$, independently: draw $u_{i}$"), " from the distribution of ", field$one, "$", field$x, "$ given $", field$b, "$: ", draw$text, ".")
  i = if (M == 1) "1" else "i"
  path = paste0("Let $b_{k} = ", brackets(field$b), " + \\frac{k}{", K + 1, "} \\left(", brackets(hats), " - ", brackets(field$b), "\\right)$ for $k = 0, \\ldots, ", K + 1, "$.")
  chosen = if (is.null(s$target)) NULL else path_target(s$target, w)
  together = population && (!is.null(chosen) || !is.null(s$waste_free))
  steps = if (together) c(list(first), path_population_steps(M, "E'", if (is.null(s$waste_free)) NULL else s$waste_free, s$resampling, s$bridge_sweeps, chosen, K + 1, field, w,
      where = list(paste0("Let $b\\left(t\\right) = ", brackets(field$b), " + t \\left(", brackets(hats), " - ", brackets(field$b), "\\right)$.")),
      weight = function(new, old) paste0("\\frac{", gamma("u_{i}", paste0("b\\left(", new, "\\right)")), "}{", gamma("u_{i}", paste0("b\\left(", old, "\\right)")), "}"),
      move = function(new) paste0(" given $b\\left(", new, "\\right)$")),
      list(paste0("$", E, " = ", if (is.null(normalise)) "E'" else paste0("E' / \\hat{Z}", bracketed(hats)), "$.")))
    else if (K == 0) list(first, paste0("$", E, " = ", below, sum, "\\frac{", gamma(paste0("u_{", i, "}"), hats), "}{", gamma(paste0("u_{", i, "}"), field$b), "}$."))
    else if (!population) list(path, first, paste0("From $u_{", i, ", 0} = u_{", i, "}$, for $k = ", if (K <= 2) paste(1:K, collapse = ", ") else paste0("1, \\ldots, ", K), "$: make $u_{", i, ", k}$ from $u_{", i, ", k - 1}$ by ", sweeps_by(s$bridge_sweeps, field, w), " given $b_{k}$. ", sweep_text(s, w), "."),
      paste0("$", E, " = ", below, sum, "\\prod_{k = 0}^{", K, "} \\frac{", gamma(paste0("u_{", i, ", k}"), "b_{k + 1}"), "}{", gamma(paste0("u_{", i, ", k}"), "b_{k}"), "}$."))
    else list(path, first, paste0("Set $E' = 1$ and $W_{i} = 1 / ", M_tex, "$."),
      moved_together_steps("k", paste0("1, \\ldots, ", K + 1), K + 1, M_tex, "E'", s$resampling, s$bridge_sweeps, field, w),
      paste0("$", E, " = ", if (is.null(normalise)) "E'" else paste0("E' / \\hat{Z}", bracketed(hats)), "$."))
  scheme = if (population) resampled_together(s$resampling_scheme, if (is.null(s$waste_free)) M_tex else number_tex(s$waste_free), w)
  exact = draw$exact
  own = !is.null(s$exact) && startsWith(paste0(function_name_of(s$exact), ""), "ilike_")
  constant = paste0(field$Z, bracketed(hats))
  follows = isTRUE(as.logical(s$at_adaptive))
  items = if (follows) paste0("$", if (field$vector) bracketed(hats) else hats, "$: the weighted mean of $", field$b, "$ over the particles. It is found before each step of the sampler, from the particles and weights of the last target before they are resampled, and at the start as the mean over the first particles. All the estimates of a step use the same one") else
    vapply(seq_along(s$normaliser), function(j) where_item(paste0("\\hat{", symbol_of(s$normaliser[[j]], w), "}"), s$at[[j]], w, "a fixed value"), character(1))
  list(lines = c(document$paragraph(paste0(field$it, " made by the ", if (M == 1) "single" else "multiple", " auxiliary variable method (", if (M == 1) paste0(if (w$latex) "M{\\o}ller" else "M\u00f8ller", ", Pettitt, Reeves and Berthelsen, 2006") else "Murray, Ghahramani and MacKay, 2006", "):")),
    document$items(items), document$steps(steps), if (!is.null(scheme)) document$paragraph(scheme),
    if (together && !is.null(s$waste_free)) document$paragraph(sweep_text(s, w)),
    if (!is.null(chosen)) document$paragraph("The values of $t$ are chosen from the same draws, so this is not exactly an unbiased estimate, and the distribution of $X$ that the algorithm is for is approximate.") else
    document$paragraph(paste0(if (exact) "The expected value of $" else "With exact draws the expected value of $", E, "$ ", if (exact) "is" else "would be", " $", constant, " / ", field$Z, bracketed(field$b), "$", if (!is.null(normalise)) paste0(" divided by $\\hat{Z}", bracketed(hats), "$"),
      ", so ", if (exact) "the estimate changes nothing in the distribution of $X$ that the algorithm is for." else "the estimate would change nothing in the distribution of $X$ that the algorithm is for. The draws are approximate, and so is that distribution.",
      if (own) " The exact draws can be made only where the first parameter of the distribution is not negative; elsewhere the estimate is 0." else "",
      if (is.null(normalise) && (w$run_name != "MCMC")) paste0(" An estimate of the evidence has the factor $", constant, "$", if (field$one == "") "" else " for each replicate", " too much.") else "")),
    if (!is.null(normalise)) c(document$paragraph(paste0("$\\hat{Z}", bracketed(hats), "$ is made ", if (follows) paste0("each time that $", hats, "$ is found") else "once, before the run starts, and is the same number throughout", ". It is an estimate of $", constant, "$.")), constant_smc_text(field, normalise, w))))
}

# at = adaptive, path = nodes(neighbours = k, generations = L, exact = ...): the fixed point is reached through the points of
# earlier draws (PathTree, and path_log_estimate() of UnnormalisedNormaliserEstimator)
path_of_nodes_text <- function(field, E, w)
{
  document = w$document
  s = field$settings
  hats = paste(vapply(s$normaliser, function(n) paste0("\\hat{", symbol_of(n, w), "}"), character(1)), collapse = ", ")
  root = if (field$vector) bracketed(hats) else hats
  b = if (field$vector) bracketed(field$b) else field$b
  marginal = identical(w$weighting, "marginal")
  exact = is.null(s$path$exact) || isTRUE(as.logical(s$path$exact))
  normalise = s[["normalise"]]
  draw = field_draw(s, w)
  gamma = paste0(field$gamma, "\\left(u \\mid ", field$b, "\\right)")
  below = if (is.null(normalise)) "" else paste0("\\frac{1}{\\hat{Z}", bracketed(hats), "} \\, ")
  L = number_tex(s$path$generations)
  list(lines = c(document$paragraph(paste0(field$it, " made by path estimation (Everitt, Prangle, Maybank and Bell, 2017). $", gamma, "$ has to be of the form $h\\left(u\\right) \\exp\\left(", b, "^{\\top} S\\left(u\\right)\\right)$, and $S\\left(u\\right)$ is found from its values.")),
    document$items(c(paste0("$", root, "$: the weighted mean of $", field$b, "$ over the particles"), where_item("k", s$path$neighbours, w, "the number of neighbours"), where_item("L", s$path$generations, w, "the number of steps whose draws are kept"))),
    document$paragraph(paste0("The points are the values $c_{1}, c_{2}, \\ldots$ of $", field$b, "$ for which draws were made in the last $L$ steps of the sampler", if (marginal) "" else " (the values that its moves propose included)", ", each with its $S_{j} = S\\left(u\\right)$. A hop from $c$ to $c'$ costs $\\left(c' - c\\right)^{\\top} V \\left(c' - c\\right)$, with $V$ the sample covariance matrix of the $S_{j}$ of the latest step (at first $\\mathbf{I}$). To make an estimate:")),
    document$steps(list(
      paste0("Draw $u$ from the distribution of $", field$x, "$ given $", field$b, "$: ", draw$text, "."),
      paste0("Find the path $", b, " \\to c_{j_{1}} \\to \\cdots \\to c_{j_{q}} \\to ", root, "$ with the smallest cost, the sum of those of its hops. It may be the single hop from $", b, "$ to $", root, "$ ($q = 0$). The hops allowed are those to $", root, "$; those between a point and each of its $k$ nearest (among the other points and $", root, "$, by cost, and in either direction); and those between a point $c$ and the nearest $c'$ with $\\left(c' - c\\right)^{\\top} V \\left(", root, " - c'\\right) > 0$, if there is one. From $", b, "$ they are the hops to its own $k$ nearest, to its own nearest $c'$ of that kind, and to $", root, "$."),
      paste0("With $c_{j_{q + 1}} = ", root, "$, $", E, " = ", below, "\\exp\\left(\\left(c_{j_{1}} - ", b, "\\right)^{\\top} S\\left(u\\right) + \\sum_{i = 1}^{q} \\left(c_{j_{i + 1}} - c_{j_{i}}\\right)^{\\top} S_{j_{i}}\\right)$."))),
    document$paragraph(paste0(if (marginal) paste0("$", root, "$, the points and $V$ change before each step of the sampler, from the particles and weights of the last target before they are resampled; at the start $", root, "$ is the mean over the first particles, and there are no points. All the estimates of a step use the same ones.")
      else paste0("At each target but the last, after the reweighting and before the resampling, $", root, "$, the points and $V$ are found again from the weighted particles and the draws made so far (at the start $", root, "$ is the mean over the first particles, and there are no points). The estimate of each particle is then made again from the $u$ that it has, its $W_{i}$ is multiplied by the ratio of the new estimate to the old one, raised to the power that the factor has at the target, and $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i}$ before the $W_{i}$ are divided by their sum. The moves that follow use the new ones."))),
    document$paragraph(if (exact) paste0("At the last target the draws of earlier steps are not used for the result. For each point that a path goes through, a new draw is made there, shared by all the particles, and takes the place of the $S_{j}$ in the sum. The paths and the $u$ stay. ", if (marginal) "The weights and the estimate of the evidence of the last step are then found again with these estimates." else "The weights of the particles are multiplied by the ratios of the new estimates to the old ones, and $\\hat{Z}$ changes as above.")
      else "The draws of earlier steps are used at the last target too, so the result is approximate: they have been part of earlier weights."),
    if (is.null(normalise)) document$paragraph(paste0("An estimate of the evidence has the factor $", field$Z, bracketed(hats), "$, at the last $", root, "$, too much."))
    else c(document$paragraph(paste0("$\\hat{Z}", bracketed(hats), "$ is made each time that $", root, "$ is found. It is an estimate of $", field$Z, bracketed(hats), "$.")), constant_smc_text(field, normalise, w))))
}

# the steps of a population that is moved along b_0, ..., b_n with resampling: product takes in the mean weights
moved_together_steps <- function(k, range, last, P, product, threshold, sweeps, field, w)
{
  gamma = function(b) paste0(field$gamma, "\\left(u_{i} \\mid ", b, "\\right)")
  before = paste0("b_{", k, " - 1}")
  list(paste0("For $", k, " = ", range, "$:"),
       paste0("Weight: $w_{i} = \\frac{", gamma(paste0("b_{", k, "}")), "}{", gamma(before), "}$, then $", product, " \\leftarrow ", product, " \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{j} W_{j} w_{j}$."),
       paste0("If $", k, " = ", number_tex(last), "$, stop here."),
       paste0(if (threshold < 1) paste0("If $\\left(\\sum_{i} W_{i}^{2}\\right)^{-1} < ", number_tex(threshold), " \\times ", P, "$, resample") else "Resample", ": $u_{i} \\leftarrow u_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / ", P, "$."),
       paste0("Move each $u_{i}$ by ", sweeps_by(sweeps, field, w), " given $b_{", k, "}$."))
}
resampled_together <- function(scheme, P, w)
  paste0("The resampling: ", scheme_text(if (is.null(scheme)) "stratified" else as.character(scheme), "A", "W", P), ".")

# target = cess(p), on a path or in the sampler of a constant
path_target <- function(node, w)
{
  a = bound_arguments(node, "adaptive_target", w$constants)
  if (a$name != "cess")
    not_described(paste("the next target is chosen by", a$name))
  p = argument(a, "proportion")
  unused_arguments(a)
  p
}
# a population moved from t = 0 to t = 1 with waste-free chains (waste of them), or with values of t that are chosen (chosen:
# the proportion of cess()): make_path_smc() (src/recipe_factors.cpp), whose schedule is j / T
path_population_steps <- function(particles, product, waste, threshold, sweeps, chosen, T, field, w, where, weight, move)
{
  P = number_tex(particles)
  one = is.null(chosen)
  fixed = if (T == 1) "1" else paste0("the next of the values $", if (T == 2) "\\frac{1}{2}, 1" else paste0("\\frac{1}{", number_tex(T), "}, \\frac{2}{", number_tex(T), "}, \\ldots, 1"), "$")
  next_t = if (one) paste0("Let $t'$ be ", fixed, ".") else
    paste0("Choose $t'$, by $C = \\frac{", P, " \\left(\\sum_{i} W_{i} w_{i}\\right)^{2}}{\\sum_{i} W_{i} w_{i}^{2}}$, with the $w_{i}$ of the next step: $t'$ is ", fixed, " if $C \\ge ", number_tex(chosen), " \\times ", P, "$ there, and otherwise the value between $t$ and it at which $C$ is equal to that, found by 100 halvings of the interval.")
  moves = if (is.null(waste)) list(
      paste0(if (threshold < 1) paste0("If $\\left(\\sum_{i} W_{i}^{2}\\right)^{-1} < ", number_tex(threshold), " \\times ", P, "$, resample") else "Resample", ": $u_{i} \\leftarrow u_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / ", P, "$."),
      paste0("Move each $u_{i}$ by ", sweeps_by(if (is.null(sweeps)) 1 else sweeps, field, w), move("t'"), ".")) else
  {
    L = number_tex(particles / waste)
    list(paste0("Resample $", number_tex(waste), "$ of them: draw $A_{1}, \\ldots, A_{", number_tex(waste), "}$."),
         paste0("For $m = 1, \\ldots, ", number_tex(waste), "$, independently: set $Y_{m, 1} = u_{A_{m}}$, and for $l = 2, \\ldots, ", L, "$ make $Y_{m, l}$ from $Y_{m, l - 1}$ by a sweep", move("t'"), "."),
         paste0("Set $u_{\\left(m - 1\\right) ", L, " + l} = Y_{m, l}$ for every $m$ and $l$ at once, and $W_{i} = 1 / ", P, "$."))
  }
  c(where, list(paste0("Set $", product, " = 1$, $W_{i} = 1 / ", P, "$ and $t = 0$."),
    c(list("Repeat:"), next_t,
      paste0("Weight: $w_{i} = ", weight("t'", "t"), "$, then $", product, " \\leftarrow ", product, " \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{j} W_{j} w_{j}$."),
      "If $t' = 1$, stop here.", moves, "$t \\leftarrow t'$.")))
}

# Zhat(b): an SMC sampler from the base measure, where the parameters are 0
constant_smc_text <- function(field, settings, w)
{
  document = w$document
  s = field$settings
  known_settings(settings, c("particles", "steps", "sweeps", "resampling", "resampling_scheme", if (!is.null(s$engine)) "target"), "the sampler of the constant")
  P = number_tex(max(settings$particles, 2))
  T = settings$steps
  threshold = if (is.null(settings$resampling)) 1 else settings$resampling
  if (!is.null(s$engine))
    return(block_smc_text(field, settings, w))
  name = function_name_of(s[["sweep"]])
  own = is.null(name) || startsWith(name, "ilike_")
  steps = list(paste0("For $i = 1, \\ldots, ", P, "$, independently: draw $u_{i}$ ", if (own) "with independent elements, whose values have equal probabilities." else "by a sweep from an empty value, which the function fills, with all the parameters of the constant equal to 0."),
    paste0("Set $\\hat{Z} = 1$, $W_{i} = 1 / ", P, "$ and $b_{t} = \\frac{t}{", T, "} \\, b$."),
    moved_together_steps("t", if (T == 1) "1" else paste0("1, \\ldots, ", number_tex(T)), T, P, "\\hat{Z}", threshold, settings$sweeps, field, w))
  c(document$paragraph(paste0("$\\hat{Z}\\left(b\\right)$, an estimate of $", field$Z, "\\left(b\\right)$", if (own) "" else paste0(" divided by $", field$Z, "\\left(0\\right)$"), ", is made by an SMC sampler of its own:")),
    document$steps(steps),
    document$paragraph(paste0(sweep_text(s, w), ". ", resampled_together(settings$resampling_scheme, P, w), " The expected value of $\\hat{Z}\\left(b\\right)$ is ", if (own) paste0("$", field$Z, "\\left(b\\right)$") else paste0("$", field$Z, "\\left(b\\right) / ", field$Z, "\\left(0\\right)$"), ".")))
}

# the same for a distribution written as a block: b is fixed, and the terms of the log density are brought in by a power
# (make_smc_path() with the mode "evidence", src/recipe_factors.cpp)
block_smc_text <- function(field, settings, w)
{
  document = w$document
  P = number_tex(settings$particles)
  T = settings$steps
  threshold = if (is.null(settings$resampling)) 1 else settings$resampling
  x = w$document$code(field$settings$variable)
  waste = field$settings$waste_free
  chosen = if (is.null(settings$target)) NULL else path_target(settings$target, w)
  # (the default number of steps is not used when they are chosen)
  if (!is.null(chosen))
    T = 1
  together = !is.null(waste) || !is.null(chosen)
  c(document$paragraph(paste0("$\\hat{Z}\\left(b\\right)$, an estimate of $", field$Z, "\\left(b\\right)$, is made by an SMC sampler of its own. Let $p\\left(u \\mid b\\right)$ be the density that the statements of ", x, "'s block give to $u$, without the terms added to the log density:")),
    document$steps(if (together) c(list(paste0("For $i = 1, \\ldots, ", P, "$, independently: draw $u_{i} \\sim p\\left(\\cdot \\mid b\\right)$.")),
      path_population_steps(settings$particles, "\\hat{Z}", waste, threshold, settings$sweeps, chosen, T, field, w, list(),
        function(new, old) paste0("\\left(\\frac{", field$gamma, "\\left(u_{i} \\mid b\\right)}{p\\left(u_{i} \\mid b\\right)}\\right)^{", new, " - ", old, "}"),
        function(new) paste0(" for the distribution proportional to $p\\left(u \\mid b\\right)^{1 - ", new, "} \\, ", field$gamma, "\\left(u \\mid b\\right)^{", new, "}$"))) else list(
      paste0("For $i = 1, \\ldots, ", P, "$, independently: draw $u_{i} \\sim p\\left(\\cdot \\mid b\\right)$."),
      paste0("Set $\\hat{Z} = 1$ and $W_{i} = 1 / ", P, "$."),
      list(paste0("For $t = ", if (T == 1) "1" else paste0("1, \\ldots, ", number_tex(T)), "$:"),
           paste0("Weight: $w_{i} = \\left(\\frac{", field$gamma, "\\left(u_{i} \\mid b\\right)}{p\\left(u_{i} \\mid b\\right)}\\right)^{1 / ", T, "}$, then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{j} W_{j} w_{j}$."),
           paste0("If $t = ", number_tex(T), "$, stop here."),
           paste0(if (threshold < 1) paste0("If $\\left(\\sum_{i} W_{i}^{2}\\right)^{-1} < ", number_tex(threshold), " \\times ", P, "$, resample") else "Resample", ": $u_{i} \\leftarrow u_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / ", P, "$."),
           paste0("Move each $u_{i}$ by ", sweeps_by(settings$sweeps, field, w), " for the distribution proportional to $p\\left(u \\mid b\\right)^{1 - t / ", T, "} \\, ", field$gamma, "\\left(u \\mid b\\right)^{t / ", T, "}$.")))),
    document$paragraph(paste0(sweep_text(field$settings, w), ". ", resampled_together(settings$resampling_scheme, if (is.null(waste)) P else number_tex(waste), w), if (is.null(chosen)) paste0(" The expected value of $\\hat{Z}\\left(b\\right)$ is $", field$Z, "\\left(b\\right)$.") else " The values of $t$ are chosen from the same draws, so this is not exactly an unbiased estimate.")))
}

roulette_text <- function(field, settings, E, w)
{
  document = w$document
  q = number_tex(settings$continue)
  k = settings$scale
  Zb = paste0("\\hat{Z}_{0}")
  list(signed = TRUE, lines = c(
    document$paragraph(paste0(field$it, " made by Russian roulette, a series that is cut at a random place (Lyne, Girolami, ", if (w$latex) "Atchad\\'e" else "Atchad\u00e9", ", Strathmann and Simpson, 2015):")),
    document$steps(list(
      paste0("Make an estimate $\\hat{Z}_{0}$, and set $c = 1 / ", if (k == 1) "\\hat{Z}_{0}" else paste0("\\left(", number_tex(k), " \\, \\hat{Z}_{0}\\right)"), "$."),
      paste0("Draw $N$, with $\\Pr\\left(N \\ge n\\right) = ", q, "^{n}$ for $n = 0, 1, \\ldots$"),
      paste0("Make independent estimates $\\hat{Z}_{1}, \\ldots, \\hat{Z}_{N}$."))),
    document$display(paste0(E, " &= \\left|c \\left(1 + \\sum_{n = 1}^{N} \\frac{1}{", q, "^{n}} \\prod_{i = 1}^{n} \\left(1 - c \\, \\hat{Z}_{i}\\right)\\right)\\right|")),
    document$paragraph(paste0("Each $\\hat{Z}_{i}$ is an independent estimate $\\hat{Z}\\left(", field$b, "\\right)$, made as below. Without the absolute value, the expected value is $1 / ", field$Z, bracketed(field$b), "$ where the series converges.")),
    constant_smc_text(field, field$settings$plugin, w)))
}

taylor_text <- function(field, t, E, n, w)
{
  document = w$document
  known_settings(t, c("cycling", "pilot", "level", "alpha", "continue", "joint"), "taylor")
  n0 = number_tex(t$pilot)
  chosen = !(t$alpha > 0)
  given = t$continue > 0
  fallback = paste0("\\frac{1}{", number_tex(t$pilot + 1), "}")
  index = min(ceiling((1 - t$level) * 200), 200)
  cycle = isTRUE(as.logical(t$cycling))
  coefficient = if (n == 1) "" else paste0("\\binom{", number_tex(n), " + k - 1}{k} \\, ")
  steps = list(
    paste0("Make $", n0, "$ estimates. Let $\\bar{Z}$ be their mean, and $y_{1}, \\ldots, y_{", n0, "}$ the estimates divided by $\\bar{Z}$. Let $s^{2}$ be the variance of the $y_{i}$ (with divisor $", number_tex(t$pilot - 1), "$)."),
    if (chosen) paste0("Draw $200$ samples of size $", n0, "$ from the $y_{i}$, with replacement. For each, find $m_{b} / 2 + v_{b} / \\left(2 m_{b}\\right)$, with $m_{b}$ its mean and $v_{b}$ its variance (the same divisor). Let $r$ be number $", index, "$ of these $200$ in increasing order, and $x_{0} = \\max\\left\\{r, 1 + s^{2}\\right\\}$.")
    else paste0("Set $x_{0} = ", number_tex(1 / t$alpha), "$."),
    if (given) paste0("Set $p = ", number_tex(1 - t$continue), "$.")
    else if (chosen) paste0("Set $p = \\min\\left\\{1 - s^{2} / x_{0}^{2} - \\left(1 / x_{0} - 1\\right)^{2}, ", fallback, "\\right\\}$, or $p = ", fallback, "$ if this is not above 0.")
    else paste0("Set $p = ", fallback, "$."),
    "Draw $N$, with $\\Pr\\left(N \\ge k\\right) = \\left(1 - p\\right)^{k}$ for $k = 0, 1, \\ldots$",
    "Make $N$ new estimates $\\hat{Z}_{1}, \\ldots, \\hat{Z}_{N}$, and set $d_{i} = \\hat{Z}_{i} / \\left(x_{0} \\bar{Z}\\right) - 1$.",
    if (cycle) "For $k = 1, \\ldots, N$: $U_{k} = \\frac{1}{N} \\sum_{i = 1}^{N} d_{i} \\, d_{i + 1} \\cdots d_{i + k - 1}$, where $d_{N + j} = d_{j}$."
    else "For $k = 1, \\ldots, N$: $U_{k} = d_{1} \\, d_{2} \\cdots d_{k}$.")
  power = if (n == 1) "" else paste0("^{", number_tex(n), "}")
  list(signed = TRUE, lines = c(
    document$paragraph(paste0(field$it, " made from the Taylor series of $1 / Z", power, "$ about a point $x_{0} \\bar{Z}$, cut at a random place (Chopin, Crucinio and Singh, 2024", if (!chosen || (n > 1)) "; Chen and others, 2025" else "", "):")),
    document$steps(steps),
    document$display(paste0(E, " &= \\frac{1}{\\left(x_{0} \\bar{Z}\\right)", power, "} \\left|1 + \\sum_{k = 1}^{N} \\frac{\\left(-1\\right)^{k}}{\\left(1 - p\\right)^{k}} \\, ", coefficient, "U_{k}\\right|")),
    document$paragraph(paste0("Each estimate of $", field$Z, "$ is an independent $\\hat{Z}\\left(", field$b, "\\right)$, made as below. Without the absolute value, the expected value is $1 / ", field$Z, bracketed(field$b), power, "$ where the series converges.")),
    constant_smc_text(field, field$settings$plugin, w)))
}

# how a proposal changes the random numbers of the blocks (pilots: they have numbers of their own, as one more block)
blocks_change <- function(blocks, pilots, w)
  w$document$paragraph(paste0(if (pilots) paste0("one of the $", number_tex(blocks + 1), "$ sets of numbers, those of the $", number_tex(blocks), "$ blocks and that of the first estimates,") else paste0("one of the $", number_tex(blocks), "$ blocks"),
    " is chosen uniformly, and its random numbers are drawn again. Those of the others stay the same (Tran, Kohn, Quiroz and Villani, 2016).", if (pilots) "" else " $\\nu$ is always drawn again."))

block_poisson_constant_text <- function(field, b, E, name, w)
{
  document = w$document
  L = number_tex(b$blocks)
  m = number_tex(b$mean)
  a = number_tex(b$lower)
  list(signed = TRUE, lines = c(
    document$paragraph(paste0(field$it, " made by the block-Poisson estimator (Quiroz, Tran, Villani, Kohn and Dang, 2021; Yang and others, 2022), with a variable $\\nu > 0$ that is added to the model: given $", field$b, "$, $\\nu$ has the density $", field$Z, " \\, e^{-\\nu ", field$Z, "}$, so that the target needs $e^{-\\nu ", field$Z, "}$ in place of $1 / ", field$Z, "$.")),
    document$steps(list(
      paste0("For each block $l = 1, \\ldots, ", L, "$, independently: draw $\\chi_{l} \\sim \\mathrm{Poisson}\\left(", m, "\\right)$, and make $\\chi_{l}$ independent estimates $\\hat{Z}_{l, 1}, \\ldots, \\hat{Z}_{l, \\chi_{l}}$."),
      "Let $\\bar{Z}$ be the mean of all these estimates (if there are none, one more estimate, from the random numbers of block 1).",
      "Draw $\\xi \\sim \\mathrm{Exp}\\left(1\\right)$, and set $\\nu = \\xi / \\bar{Z}$.")),
    document$display(paste0(E, " &= \\frac{e^{\\xi}}{\\bar{Z}} \\left|\\prod_{l = 1}^{", L, "} e^{a / ", L, " + ", m, "} \\prod_{h = 1}^{\\chi_{l}} \\frac{-\\nu \\hat{Z}_{l, h} - a}{", if (b$mean == 1) "" else paste0(m, " \\times "), L, "}\\right|, \\quad a = ", a)),
    document$paragraph(paste0("Each estimate of $", field$Z, "$ is an independent $\\hat{Z}\\left(", field$b, "\\right)$, made as below. The product is an estimate of $e^{-\\nu ", field$Z, "}$ whose expected value, without the absolute value, is exact; $e^{\\xi} / \\bar{Z}$ is one over the density from which $\\nu$ was drawn.")),
    constant_smc_text(field, field$settings$plugin, w)))
}

# an estimate that can be negative
signed_text <- function(value, w)
{
  document = w$document
  last = " If several factors have a sign, it is their product."
  if (w$run_name == "MCMC")
    text = paste0("Before the absolute value is taken the estimate can be negative. Its sign, $s = \\pm 1$, is kept with $X$ and stored with each point (", document$code("Sign"), " in the output).", last, " The points alone are not a sample from the distribution wanted: the expected value of a function $h\\left(X\\right)$ under it is estimated by $\\sum_{n} s_{n} \\, h\\left(X_{n}\\right) / \\sum_{n} s_{n}$, over the stored points (", document$code("signed_mean()"), ").")
  else if (w$run_name %in% c("IS", "SMC_with_MCMC"))
    text = paste0("Before the absolute value is taken the estimate can be negative. Its sign, $s_{i} = \\pm 1$, is kept with ", if (w$run_name == "IS") "the point" else "the particle", " and stored (", document$code("Sign"), " in the output).", last, " With $W_{i}$ the weights at the end of the run, divided by their sum, the expected value of a function $h\\left(X\\right)$ is estimated by $\\sum_{i} W_{i} s_{i} \\, h\\left(X_{i}\\right) / \\sum_{i} W_{i} s_{i}$ (", document$code("signed_mean()"), "), and the estimate of the evidence that is returned is the one described below multiplied by $\\left|\\sum_{i} W_{i} s_{i}\\right|$.")
  else
    not_described(paste0("an estimate that can be negative, in ", w$run_name, "()"))
  document$paragraph(text)
}

all_constants_written <- function(w)
  (length(unknown_constants(w)) > 0) && all(vapply(unknown_constants(w), function(f) f$variable %in% w$constants_written, logical(1)))

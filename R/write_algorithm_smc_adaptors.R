# write_algorithm(): the adaptations of a move to the particles of SMC, beside gaussian()
# (write_algorithm_smc.R): esjd, pretune and score_fit. Written from ESJDAdaptor,
# PretuneAdaptor, ScoreFitSMCAdaptor and SMCMCMCMove::prepare_tuning() (src/).

# systematic resampling of values with weights, put in a random order
values_drawn_again <- function(P, weight)
  paste0("Draw $U \\sim \\mathcal{U}\\left(0, 1\\right)$, let $b_{i}$ be the smallest $k$ with $\\sum_{j \\le k} ", weight, " \\ge \\left(i - 1 + U\\right) / P$ for $i = 1, \\ldots, P$, and put $b_{1}, \\ldots, b_{P}$ in a uniformly random order.")

# |u|^2 in the metric of the particles
jump_metric <- function(a, x, when)
{
  full = argument(a, "metric") == "full"
  paste0(if (full) "$\\left\\|\\eta\\right\\|_{V}^{2} = \\eta^{\\top} V^{-1} \\eta$, with $V$ the covariance matrix" else "$\\left\\|\\eta\\right\\|_{V}^{2} = \\sum_{k} \\eta_{k}^{2} / V_{k}$, with $V_{k}$ the variance", " of ", if (full) paste0("$", x, "$") else paste0("element $k$ of $", x, "$"),
         " over the weighted particles, before they are resampled, at the target ", when, " (the sum over $i$ of $W_{i}$ times the ", if (full) "products" else "squares", " of their distances from the weighted mean)",
         if (full) "; if $V$ has no inverse, only its diagonal is used" else "", ". A variance of 0 counts as 1.")
}

esjd_text <- function(a, m, w)
{
  document = w$document
  # (the correlation of the rows of points that a move on a subspace draws again)
  fresh = is_given(a, "fresh")
  if (fresh && !isTRUE(m$subspace$fresh))
    stop("write_algorithm: esjd(fresh = ...) is for a move with fresh = s.inactive, so the run would stop.", call. = FALSE)
  if (fresh)
  {
    range = argument(a, "fresh")
    log_scale = argument(a, "initial") == "log_uniform"
  }
  type = m$type
  elements = type == "elements"
  hamiltonian = type %in% c("hmc", "nuts", "hug")
  ranges = list()
  add = function(symbol, name, integer = FALSE, most = NULL, log_start = FALSE) ranges[[length(ranges) + 1]] <<- list(symbol = symbol, range = argument(a, name), integer = integer, most = most, log = log_start)
  log_start = argument(a, "initial") == "log_uniform"
  if (hamiltonian)
  {
    add("\\tau_{i}", "step")
    if (is_given(a, "steps"))
      add("L_{i}", "steps", integer = TRUE)
  }
  else if (type == "pcn") add("\\tau_{i}", "beta", most = 1, log_start = log_start)
  else if (type == "pcn_mala") add("\\tau_{i}", "delta", most = 2, log_start = log_start)
  else if (elements || (type %in% c("norm_rw", "mvnorm_rw", "componentwise_rw", "pc_rw", "langevin", "hop"))) { if (!fresh || is_given(a, "scale")) add("\\tau_{i}", "scale") }
  else stop("write_algorithm: esjd is not for ", type, ", so the run would stop.", call. = FALSE)
  if (any(vapply(ranges, function(r) is.null(r$range), logical(1))))
    stop("write_algorithm: esjd needs the range of the first values, so the run would stop.", call. = FALSE)
  scaled = length(ranges) > 0
  if (fresh)
    ranges[[length(ranges) + 1]] = list(symbol = "\\beta_{i}", range = range, integer = FALSE, most = 1, log = log_scale)
  adapted = identical(m$adapted, "the particles")
  use = if (elements) paste0("$\\tau_{i} \\, ", m$h, "$ in place of $", m$h, "$, for every element")
        else switch(type, hmc = , nuts = "step size $\\varepsilon = \\tau_{i}$", hug = "step size $\\delta = \\tau_{i}$", pcn = "$\\rho = \\sqrt{1 - \\tau_{i}^{2}}$", pcn_mala = "$\\delta = \\tau_{i}$", hop = "$\\tau_{i} \\, \\lambda$ in place of $\\lambda$", componentwise_rw = "$\\tau_{i}^{2} s_{k}$ in place of $s_{k}$, for every $k$", pc_rw = "$\\tau_{i}^{2} s_{l}$ in place of $s_{l}$, for every $l$",
                    norm_rw = if (adapted) "$\\tau_{i}^{2} s$ in place of $s$" else "$\\tau_{i} \\, h$ in place of $h$", "$\\tau_{i}^{2} s$ in place of $s$")
  if (fresh)
    use = paste0(if (scaled) paste0(use, " and ") else "", "$\\rho = \\sqrt{1 - \\beta_{i}^{2}}$")
  integer = vapply(ranges, function(r) r$integer, logical(1))
  if (any(integer))
    use = paste0(use, " and $", if (type == "hug") "B" else "L", " = L_{i}$ ", if (type == "hug") "bounces" else "steps")
  sd = argument(a, "perturb")
  constant = argument(a, "a")
  first = vapply(ranges, function(r)
    if (r$range[1] == r$range[2]) paste0("$", r$symbol, " = ", number_tex(r$range[1]), "$ (for every particle, at every target)")
    else if (r$integer) paste0("$", r$symbol, "$ uniformly from $", round(r$range[1]), ", \\ldots, ", round(r$range[2]), "$")
    else paste0("$", if (r$log) paste0("\\log ", r$symbol) else r$symbol, " \\sim \\mathcal{U}\\left(", if (r$log) "\\log " else "", number_tex(r$range[1]), ", ", if (r$log) "\\log " else "", number_tex(r$range[2]), "\\right)$"), character(1))
  again = vapply(Filter(function(r) r$range[1] != r$range[2], ranges), function(r)
    if (r$integer) paste0("$", r$symbol, " \\leftarrow \\max\\left\\{1, L_{b_{i}} + D_{i}\\right\\}$, with $D_{i}$ equal to $-1$, $0$ or $1$ with equal probabilities")
    else paste0("$", r$symbol, " \\leftarrow ", if (!is.null(r$most)) paste0("\\min\\left\\{", r$most, ", ") else "", sub("_{i}", "_{b_{i}}", r$symbol, fixed = TRUE), " \\, e^{", number_tex(sd), " \\, \\zeta_{i}", if (r$symbol == "\\beta_{i}" && scaled) "'" else "", "}", if (!is.null(r$most)) "\\right\\}" else "", "$, with $\\zeta_{i}", if (r$symbol == "\\beta_{i}" && scaled) "'" else "", " \\sim \\mathcal{N}\\left(0, 1\\right)$"), character(1))
  whole = (type == "nuts") || isTRUE(m$unadjusted)
  # (with fresh rows the jump is that of all the elements of the points)
  if (fresh)
  {
    m = as.list(m)
    m$x = m$subspace$s$theta
    m$y = paste0(m$x, "'")
  }
  y = if (elements) paste0(m$x, "'") else m$y
  cost = if (!(type %in% c("hmc", "hug"))) "" else if (any(integer)) "L_{i}" else if (constant > 0) (if (type == "hug") "B" else "L") else ""
  score = if (whole) paste0("it is $\\left\\|", m$x, "^{+} - ", m$x, "\\right\\|_{V}^{2}", if (nzchar(cost)) paste0(" / ", cost) else "", "$, with $", m$x, "$ its value before all the $N$ iterations and $", m$x, "^{+}$ after them")
          else if (elements) paste0("it is the average of $\\alpha \\left(", y, " - ", m$x, "\\right)^{2}", if (argument(a, "metric") == "full") " \\, \\left(V^{-1}\\right)_{k k}$" else " / V_{k}$", " over all the moves of single elements that the particle made, with $\\alpha$ the acceptance probability of each, $k$ the number of its element, and ", if (argument(a, "metric") == "full") "$V$ the covariance matrix of all the elements of the variable" else "$V_{k}$ the variance of that element", " over the weighted particles, before they are resampled, at the target where the move was made. ", if (argument(a, "metric") == "full") "If $V$ has no inverse, only its diagonal is used. " else "", "A variance of 0 counts as 1")
          else paste0("it is the average of $\\alpha \\left\\|", y, " - ", m$x, "\\right\\|_{V}^{2}$ over the $N$ times that it made this move", if (nzchar(cost)) paste0(", divided by $", cost, "$") else "", ". Here $\\alpha$ is the acceptance probability, $", m$x, "$ the value before and $", y, "$ the proposed one")
  c(document$paragraph(paste0("Adaptation to the particles, by ", document$code("esjd"), " (Fearnhead and Taylor, 2013; Buchholz, Chopin and Jacob, 2021). Each particle $i$ makes this move with settings of its own: ", use, ". They are found just before the moves at each target, after the resampling:")),
    document$steps(list(paste0("The first time, draw ", paste(first, collapse = ", and "), ", for each $i$ independently."),
      if (length(again) == 0) "Later: the same values." else list("Later:", values_drawn_again("P", "\\omega_{j}"), paste0("At once for all $i$, set ", paste(again, collapse = ", and "), ".")))),
    if (length(again) > 0) c(document$paragraph(paste0("Here $\\omega_{j} = ", if (constant > 0) paste0("\\left(", number_tex(constant), " + \\Lambda_{j}\\right) / \\sum_{k} \\left(", number_tex(constant), " + \\Lambda_{k}\\right)") else "\\Lambda_{j} / \\sum_{k} \\Lambda_{k}", "$ (or $1 / P$ if the sum is 0). $\\Lambda_{j}$ says how far particle $j$ went with its settings when it was moved the last time: ", if (any(integer)) gsub("L_{i}", "L_{j}", score, fixed = TRUE) else score, ".")),
                                if (!elements) document$paragraph(jump_metric(a, m$x, "where that move was made")))
    else { argument(a, "metric"); NULL })
}

pretune_text <- function(a, m, w)
{
  document = w$document
  if (m$type != "hmc")
    stop("write_algorithm: pretune is for hmc, so the run would stop.", call. = FALSE)
  most = argument(a, "max_step")
  if (is.null(most))
    most = 2 * bound_arguments(m$entry[[m$kind]], m$kind, w$constants)$values$step
  if (!is.numeric(most) || (length(most) != 1))
    not_described("the first limit of pretune's steps depends on a step that is not a number")
  change = argument(a, "steps_change")
  target = argument(a, "target")
  number = function(name) number_tex(argument(a, name))
  c(document$paragraph(paste0("Adaptation to the particles, by ", document$code("pretune"), " (Buchholz, Chopin and Jacob, 2021). Each particle $i$ makes this move with a step size $\\varepsilon = \\varepsilon_{i}$ and a number of steps $L = L_{i}$ of its own. They come from trial moves, made just before the moves at each target, after the resampling. Two limits are kept from one target to the next: $\\varepsilon^{*}$, at first $", number_tex(most), "$, and $L^{*}$, at first $", number("max_steps"), "$.")),
    document$steps(list(
      paste0("For each particle $i$, independently: draw $e_{i} \\sim \\mathcal{U}\\left(0, \\varepsilon^{*}\\right)$ and $l_{i}$ uniformly from $1, \\ldots, L^{*}$, and make a proposal from the particle with $\\varepsilon = e_{i}$ and $L = l_{i}$, by the formulas above. It is not used otherwise. Let $\\Delta_{i} = H\\left(x_{0}, r_{0}\\right) - H\\left(x_{L}, r_{L}\\right)$, and $\\Lambda_{i} = \\min\\left\\{1, e^{\\Delta_{i}}\\right\\} \\left\\|x_{L} - x_{0}\\right\\|_{V}^{2} / l_{i}$."),
      paste0(values_drawn_again("P", "\\Lambda_{j} / \\sum_{m} \\Lambda_{m}"), " Set $\\varepsilon_{i} = e_{b_{i}}$ and $L_{i} = l_{b_{i}}$. (If all the $\\Lambda_{i}$ are 0 they count as equal.)"),
      if (change > 0) paste0("If more than a share $", number("raise_share"), "$ of the $L_{i}$ are above $", number("raise_above"), " \\, L^{*}$, set $L^{*} \\leftarrow L^{*} + ", number_tex(change), "$. If not, and more than a share $", number("lower_share"), "$ of them are below $", number("lower_below"), " \\, L^{*}$, set $L^{*} \\leftarrow \\max\\left\\{", number_tex(max(1, change)), ", L^{*} - ", number_tex(change), "\\right\\}$.")
      else { for (name in c("raise_share", "raise_above", "lower_share", "lower_below")) argument(a, name); "$L^{*}$ does not change." },
      paste0("Find the $\\beta_{0}$ and $\\beta_{1}$ that make $\\sum_{i} \\left|\\left|\\Delta_{i}\\right| - \\beta_{0} - \\beta_{1} e_{i}^{2}\\right|$ smallest, over the $\\Delta_{i}$ that are finite. With $q = \\left|\\log ", number_tex(target), "\\right|$, for the next target:"))),
    document$display("\\varepsilon^{*} &\\leftarrow \\begin{cases} \\sqrt{\\left(q - \\beta_{0}\\right) / \\beta_{1}} & \\text{if } \\beta_{1} > 0 \\text{ and } q > \\beta_{0} \\\\ \\varepsilon^{*} / 2 & \\text{if } \\beta_{0} \\ge q \\\\ 2 \\, \\varepsilon^{*} & \\text{otherwise} \\end{cases}"),
    document$paragraph("If fewer than 10 of the $\\Delta_{i}$ are finite, $\\varepsilon^{*} \\leftarrow \\varepsilon^{*} / 2$ instead."), document$paragraph(jump_metric(a, m$x, "that the particles are moved at")))
}

score_fit_from_particles <- function(a, m, w)
{
  document = w$document
  fit = score_fit_template(a, m, w, particles = TRUE)
  passes = number_tex(argument(a, "passes"))
  c(document$paragraph(paste0("Adaptation to the particles, by ", document$code("score_fit"), ". Before the move is used at a target, the masses are fitted to the weighted particles, before these are resampled. Let $o_{i}$ be the smallest $k$ with $\\sum_{j \\le k} W_{j} \\ge \\left(i - \\frac{1}{2}\\right) / P$, for $i = 1, \\ldots, P$. The particles are taken in the order $o_{1}, \\ldots, o_{P}$, ", if (passes == "1") "once" else paste("and all of this", passes, "times"), ". For the $n$th particle taken, $n = 1, 2, \\ldots$:")),
    document$display(fit$lines), document$items(fit$where), unlist(lapply(fit$text, document$paragraph)),
    document$paragraph("At each target $n$ starts again at 1 and what is said to have a first value starts again, but the $\\varphi$ go on from the values of the last target. The step size is not adapted by this."))
}

smc_adaptor_templates <- list(low_rank = function(a, m, w) low_rank_text(a, m, w), esjd = esjd_text, pretune = pretune_text, score_fit = score_fit_from_particles)

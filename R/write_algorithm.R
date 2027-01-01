# write_algorithm(): the algorithm that a call would run, written in LaTeX or
# markdown (dev/interface.md, "Writing out a model and an algorithm").
#
# The call is made, and stopped just before its sampler starts (prepared_run),
# so the text is written from what the sampler would have been given: settings
# from the file, the call and the defaults, all resolved. Built-ins are bound by
# the registry (bound_builtin_call), so their defaults are the engine's own.
# Each built-in has a template below, written from its kernel's code. An
# argument or setting that its template does not use is never dropped: the move
# (or setting) is listed under "Not described" instead.

# Called by an algorithm function just before it runs its sampler. Does nothing
# unless write_algorithm() is listening, in which case the function goes no further.
# (And the place where what every run needs just before it starts is done: the
# counts of the points where a differential equation has no solution, watch_odes.)
# (frame: given by prepare_run(), which watches the equations itself, and gives the options of the
# run as one list)
prepared_run <- function(name, ..., options = list(), frame = NULL)
{
  run = c(list(name = name, ...), options[!(names(options) %in% c("constants", "initial_values", "results_name", "results_path"))])
  signalCondition(structure(class = c("ilike_prepared_run", "condition"), list(message = name, call = NULL, run = run)))
  if (is.null(frame))
    watch_odes(ode_models(run$recipe), parent.frame())
}

# --- pieces -----------------------------------------------------------------------

# the arguments of a bound built-in; those read are marked, so that the others can be reported
bound_arguments <- function(node, role, constants, proposal_type = "", barker = FALSE)
{
  bound = bound_builtin_call(node, role, constants, proposal_type, barker)
  a = new.env()
  a$name = bound$builtin
  a$values = bound$arguments
  a$given = as.character(bound$given)
  a$settings = bound$settings
  a$used = "variable"
  a
}
argument <- function(a, name)
{
  a$used = c(a$used, name)
  a$values[[name]]
}
is_given <- function(a, name) name %in% a$given

unused_arguments <- function(a)
{
  left = setdiff(a$given, a$used)
  # (a given value equal to FALSE, 0 or "" asks for nothing)
  if (length(left) > 0)
    not_described(paste0(a$name, " has the ", if (length(left) == 1) "argument " else "arguments ", paste(left, collapse = ", ")))
}

variable_names <- function(block) strsplit(block, ";", fixed = TRUE)[[1]]

# "C = ..." for the list under a formula
where_item <- function(symbol, value, w, meaning = NULL, default = FALSE, covariance = FALSE)
{
  text = value_or_size(if (is.matrix(value) && (length(value) == 1)) value[1, 1] else value, w$max_values)
  # (a multiple of the identity is said to be one, whatever its size)
  if (is.matrix(value) && (nrow(value) == ncol(value)) && (nrow(value) > 1) && all(value == value[1, 1] * diag(nrow(value))))
    text = paste0("$", if (value[1, 1] == 1) "" else paste0(number_tex(value[1, 1]), " \\, "), "\\mathbf{I}$ ($", nrow(value), " \\times ", ncol(value), "$)")
  if (covariance && (length(value) == 1))
    text = if (isTRUE(as.vector(value) == 1)) "$\\mathbf{I}$" else sub("\\$$", " \\\\, \\\\mathbf{I}$", text)
  paste0("$", symbol, "$", if (is.null(meaning)) "" else paste0(", ", meaning), ": ", text, if (default) " (default)" else "")
}

normal_tex <- function(mean, variance) paste0("\\mathcal{N}", bracketed(paste0(mean, ", ", variance)))

# (ilike_with_parameters_f calls a function f of the file that takes no arguments)
function_name_of <- function(x) { name = attr(x, "ilike_function", exact = TRUE); if (is.null(name)) NULL else sub("^ilike_with_parameters_", "", name) }
function_text <- function(x, w)
{
  name = function_name_of(x)
  if (is.null(name) || startsWith(name, "ilike_"))
    return("a function of the file")
  w$functions_used = c(w$functions_used, name)
  paste("the function", w$document$code(name))
}

# --- the templates of proposals ---------------------------------------------------
#
# Each is a function of the bound arguments a and the move m, and returns
#   lines: the proposal, one formula per line;
#   where: what the letters are;
#   text: sentences after the formula;
#   ratio: how the acceptance ratio R is formed, "symmetric" (the target's ratio),
#     "density" (with the densities q above), or the formula itself.
# m$x, m$y: the symbols of the current and proposed block; m$target: the target's
# symbol as a function of the block; m$adapted: the adaptor's name, or NULL (an
# adapted Gaussian proposal is written with the scale s and covariance C that the
# adaptor changes).

gaussian_scale <- function(a, m, w)
{
  scale = argument(a, "scale")
  list(symbol = "s", where = c(where_item("C", argument(a, "cov"), w, covariance = TRUE),
                               where_item("s", scale, w, "the factor multiplying the covariance", !is_given(a, "scale"))))
}

# (the gradient of the target, or of the factors in gradient = [...] of a screened move)
# (or the estimate of it that a move with an acceptance step uses)
grad <- function(m, at = m$x) if (!is.null(m$estimated_gradient)) paste0("\\hat{g}", bracketed(at)) else paste0("\\nabla \\log ", if (is.null(m$gradient_of)) m$target else m$gradient_of, bracketed(at))
gradient_note <- function(m) if (!is.null(m$estimated_gradient)) m$estimated_gradient$text else paste0("$\\nabla$ is the gradient in $", m$x, "$.")

# gradient = zeroth_order(...) or spsa(...) of a move with an acceptance step: the settings are read, and grad() and
# gradient_note() are then those of the estimate (src/zeroth_order.h: the directions are kept for the whole use)
estimate_gradient <- function(a, m, w, x = m$x)
{
  if (!is_given(a, "spsa_c"))
    return(invisible(NULL))
  if (!is.null(argument(a, "spsa_decay")))
    not_described("the perturbation of its zeroth-order gradient has a decay")
  adaptors = m$entry[grep("_adaptors?$", names(m$entry))]
  if (any(c("score_fit", "precondition") %in% unlist(adaptors)) || any(c("score_fit", "precondition") %in% smc_adaptation_types(m$entry$smc_adaptor)))
    not_described("score_fit() or precondition() with a zeroth-order gradient")
  if (!is.null(m$gradient_of))
    not_described("its zeroth-order gradient is that of a surrogate")
  g = optimiser_gradient(a, list2env(list(x = x, target = paste0("\\log ", m$target))), w)
  fixed = function(text) gsub("$\\ell$", paste0("$\\log ", m$target, "$"), gsub("g_{n}", paste0("\\hat{g}", bracketed(x)), gsub("c_{n}", "c", text, fixed = TRUE), fixed = TRUE), fixed = TRUE)
  formula = sub("&= ", "= ", fixed(g$lines[length(g$lines)]), fixed = TRUE)
  text = fixed(sub(paste0(" ", common_numbers_text(g$common)), "", g$text, fixed = TRUE))
  directions = if (g$directions == "coordinates") "The formula is the same for every value in place of" else if (g$repeats == 1) "$u$ is drawn once for each use of the move, and is the same for every value in place of" else "The $u_{r}$ are drawn once for each use of the move, and are the same for every value in place of"
  m$estimated_gradient = list(where = g$where[1], text = paste0("In place of the gradient of $\\log ", m$target, "$ the move uses $", formula, "$. ", paste(text, collapse = " "), " ", directions, " $", x,
                              "$, so that $\\hat{g}$ is a fixed function while the move is made", if (g$directions == "coordinates") "." else ", and the move leaves the target invariant."))
  invisible(NULL)
}

proposal_templates <- list(
  norm_rw = function(a, m, w)
  {
    sd = argument(a, "sd")
    if (is.null(m$adapted))
      return(list(lines = paste0(m$y, " &\\sim ", normal_tex(m$x, "h^{2} \\, \\mathbf{I}")), where = where_item("h", sd, w), ratio = "symmetric"))
    list(lines = paste0(m$y, " &\\sim ", normal_tex(m$x, "s \\, C")),
         where = c(where_item("C", sd^2, w, "at the start", covariance = TRUE), where_item("s", 1, w, "at the start")), ratio = "symmetric")
  },
  mvnorm_rw = function(a, m, w)
  {
    g = gaussian_scale(a, m, w)
    list(lines = paste0(m$y, " &\\sim ", normal_tex(m$x, "s \\, C")), where = g$where, ratio = "symmetric")
  },
  unif_rw = function(a, m, w)
    list(lines = paste0(m$y, "_{i} &\\sim \\mathcal{U}", bracketed(paste0(m$x, "_{i} - h, ", m$x, "_{i} + h")), " \\quad \\text{independently for each element } i"),
         where = where_item("h", argument(a, "halfwidth"), w), ratio = "symmetric"),
  mvunif_rw = function(a, m, w)
    list(lines = paste0(m$y, "_{i} &\\sim \\mathcal{U}", bracketed(paste0(m$x, "_{i} - h_{i}, ", m$x, "_{i} + h_{i}")), " \\quad \\text{independently for each element } i"),
         where = where_item("h", argument(a, "halfwidth"), w), ratio = "symmetric"),
  componentwise_rw = function(a, m, w)
    list(lines = c("k &\\sim \\mathcal{U}\\left\\{1, \\ldots, d\\right\\}",
                   paste0(m$y, "_{k} &\\sim ", normal_tex(paste0(m$x, "_{k}"), "s_{k} \\, C_{kk}"))),
         where = c(where_item("C", argument(a, "cov"), w, covariance = TRUE),
                   where_item("s_{k}", argument(a, "scale"), w, "the same for every $k$ at the start", !is_given(a, "scale"))),
         text = paste0("Here $d$ is the number of elements of $", m$x, "$; the other elements keep their values."), ratio = "symmetric"),
  pc_rw = function(a, m, w)
  {
    directions = argument(a, "directions")
    list(lines = c("l &\\sim \\mathcal{U}\\left\\{1, \\ldots, m\\right\\}",
                   "\\xi &\\sim \\mathcal{N}\\left(0, 1\\right)",
                   paste0(m$y, " &= ", m$x, " + \\sqrt{s_{l} \\, \\rho_{l}} \\, \\xi \\, w_{l}")),
         where = c(where_item("C", argument(a, "cov"), w, covariance = TRUE),
                   where_item("s_{l}", argument(a, "scale"), w, "the same for every $l$ at the start", !is_given(a, "scale")),
                   if (directions == 0) "$m$: the number of directions, all of them (default)" else where_item("m", directions, w, "the number of directions")),
         text = "Here $w_{1}, w_{2}, \\ldots$ are the orthonormal eigenvectors of $C$, and $\\rho_{1} \\ge \\rho_{2} \\ge \\ldots$ its eigenvalues.",
         ratio = "symmetric")
  },
  mirror = function(a, m, w)
  {
    g = gaussian_scale(a, m, w)
    centre = argument(a, "mean")
    m$centre_size = length(centre)
    list(lines = paste0(m$y, " &\\sim ", normal_tex(paste0("2 \\, c - ", m$x), "s \\, C")),
         where = c(where_item("c", centre, w, "the centre of the reflection"), g$where), ratio = "symmetric")
  },
  tnorm_rw = function(a, m, w)
    list(lines = paste0(m$y, "_{i} &\\sim \\mathcal{N}_{\\left[a, b\\right]}", bracketed(paste0(m$x, "_{i}, h^{2}")), " \\quad \\text{independently for each element } i"),
         where = c(where_item("h", argument(a, "sd"), w), where_item("a", argument(a, "lower"), w, default = !is_given(a, "lower")),
                   where_item("b", argument(a, "upper"), w, default = !is_given(a, "upper"))),
         text = "Here $\\mathcal{N}_{\\left[a, b\\right]}$ is the normal distribution truncated to $\\left[a, b\\right]$.", ratio = "density"),
  pcn = function(a, m, w)
    list(lines = paste0(m$y, " &\\sim ", normal_tex(paste0("m + \\rho \\left(", m$x, " - m\\right)"), "\\left(1 - \\rho^{2}\\right) C")),
         where = c(where_item("m", argument(a, "mean"), w), where_item("C", argument(a, "cov"), w, covariance = TRUE), where_item("\\rho", argument(a, "rho"), w)),
         ratio = "density"),
  langevin = function(a, m, w)
  {
    if (!isTRUE(a$values$proximal))
      argument(a, "proximal")
    expanded = isTRUE(argument(a, "expanded_mean"))
    if (!is.null(m$entry$langevin_prox))
      return(proximal_langevin(a, m, w))
    if (expanded)
      return(expanded_mean_langevin(a, m, w))
    g = gaussian_scale(a, m, w)
    F = sampler_gradient(a, m, w)
    gradient = F$symbol
    list(lines = c(F$lines, paste0(m$y, " &\\sim ", normal_tex(paste0(m$x, " + \\frac{s}{2} \\, C \\, ", gradient), "s \\, C"))),
         where = c(g$where, F$where), text = F$text, ratio = "density")
  },
  barker = function(a, m, w)
  {
    g = gaussian_scale(a, m, w)
    if (!identical(m$unadjusted, TRUE))
      estimate_gradient(a, m, w)
    else if (is_given(a, "spsa_c"))
      not_described("the unadjusted form of barker with a zeroth-order gradient")
    list(lines = c("\\xi &\\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)",
                   paste0("g &= \\sqrt{s} \\, L^{\\top} \\, ", grad(m)),
                   "b_{i} &= \\begin{cases} 1 & \\text{with probability } 1 / \\left(1 + \\exp\\left(-\\xi_{i} \\, g_{i}\\right)\\right) \\\\ -1 & \\text{otherwise} \\end{cases}",
                   paste0(m$y, " &= ", m$x, " + \\sqrt{s} \\, L \\left(b_{1} \\xi_{1}, b_{2} \\xi_{2}, \\ldots\\right)^{\\top}")),
         where = c(g$where, m$estimated_gradient$where),
         text = paste0("Here $L$ is the lower Cholesky factor of $C$ ($C = L L^{\\top}$). ", gradient_note(m),
                       " The density of this proposal is $q\\left(", m$y, " \\mid ", m$x, "\\right) \\propto ", normal_tex(paste0(m$y, "; ", m$x), "s \\, C"),
                       " \\prod_{i} \\left(1 + \\exp\\left(-\\zeta_{i} \\, g_{i}\\right)\\right)^{-1}$, with $\\zeta = L^{-1} \\left(", m$y, " - ", m$x, "\\right) / \\sqrt{s}$."),
         ratio = "density")
  },
  hmc = function(a, m, w)
  {
    estimate_gradient(a, m, w, "x")
    h = hamiltonian_pieces(a, m, w)
    h$where = c(h$where, m$estimated_gradient$where)
    if (!is.null(m$estimated_gradient))
      h$text = paste(h$text, "If a value of $\\hat{g}$ is not finite, the proposal is rejected.")
    chances = argument(a, "chances")
    multinomial = argument(a, "sampling") != "end"
    jitter = argument(a, "jitter")
    if (is_given(a, "steps"))
      steps = where_item("L", argument(a, "steps"), w, "the number of leapfrog steps")
    else
    {
      # (as the engine: rounded half away from zero, at most max_steps, at least 1)
      L = floor(argument(a, "length") / a$values$step + 0.5)
      if (is_given(a, "max_steps"))
        L = min(L, argument(a, "max_steps"))
      L = max(1, L)
      steps = paste0(where_item("L", L, w, "the number of leapfrog steps"), ", from the trajectory length ", value_or_size(argument(a, "length"), w$max_values),
                     if (is_given(a, "max_steps")) paste0(" and at most ", value_or_size(a$values$max_steps, w$max_values), " steps") else "",
                     if (is.null(m$adapted)) "" else " and the step at the start (it does not change with the step)")
    }
    first = if (jitter > 0) "e &\\sim \\mathcal{U}\\left(\\varepsilon \\left(1 - j\\right), \\varepsilon \\left(1 + j\\right)\\right)"
    e = if (jitter > 0) "e" else "\\varepsilon"
    where = c(h$where, steps, if (jitter > 0) where_item("j", jitter, w))
    if (multinomial)
      return(list(lines = c(first, h$start), where = where,
                  text = c(paste0("A leapfrog step of size $h$ takes $\\left(x, r\\right)$ to $\\left(x^{+}, r^{+}\\right)$, with $r^{*} = r + \\frac{h}{2} ", grad(m, "x"), "$, $x^{+} = x + h \\, C \\, r^{*}$ and $r^{+} = r^{*} + \\frac{h}{2} ", grad(m, "x^{+}"), "$. $\\nabla$ is the gradient in $x$."),
                           "The next value is one of the points of the trajectory (multinomial sampling; Betancourt, 2017):"),
                  steps = c("Draw $F$ uniformly from $0, 1, \\ldots, L$.",
                            paste0("From $\\left(x_{0}, r_{0}\\right)$, make $F$ leapfrog steps of size $", e, "$, which give $\\left(x_{1}, r_{1}\\right), \\ldots, \\left(x_{F}, r_{F}\\right)$, and $L - F$ of size $-", e, "$, which give $\\left(x_{-1}, r_{-1}\\right), \\ldots, \\left(x_{F - L}, r_{F - L}\\right)$."),
                            paste0("Set $", m$x, "$ to one of these $L + 1$ points, $x_{l}$ with probability proportional to $\\exp\\left(-H\\left(x_{l}, r_{l}\\right)\\right)$. ($x_{0}$ is one of them. Points after a step that is not finite have probability 0.)")),
                  after = "There is no acceptance step.", ratio = "none"))
    if (chances > 0)
    {
      leaps = sub(", && l = 1, \\ldots, L", ", && l = 1, 2, \\ldots", h$steps(e), fixed = TRUE)
      return(list(lines = c(first, h$start, leaps), where = where, text = h$text,
                  steps = c(paste0("With extra chances (Campos and Sanz-Serna, 2015): draw $U \\sim \\mathcal{U}\\left(0, 1\\right)$."),
                            paste0("For $n = ", up_to(chances + 1), "$: go on to $\\left(x_{n L}, r_{n L}\\right)$. If $\\exp\\left(H", bracketed("x_{0}, r_{0}"), " - H", bracketed("x_{n L}, r_{n L}"), "\\right) \\ge U$, set $", m$x, " \\leftarrow x_{n L}$, and the move is done."),
                            paste0("If none passes, $", m$x, "$ keeps its value.")),
                  after = "There is no other acceptance step.", ratio = "none"))
    }
    # (without an accept step the energy is not used)
    if (isTRUE(m$unadjusted))
      return(list(lines = c(first, h$start[1:2], h$steps(e), paste0(m$y, " &= x_{L}")), where = where,
                  text = c(h$text, paste0("If a value along the way is not finite, $", m$y, " = ", m$x, "$.")), ratio = "density"))
    list(lines = c(first, h$start, h$steps(e), paste0(m$y, " &= x_{L}")),
         where = where, text = h$text,
         ratio = paste0("\\exp\\left(H", bracketed("x_{0}, r_{0}"), " - H", bracketed("x_{L}, r_{L}"), "\\right)"))
  },
  nuts = function(a, m, w)
  {
    paper = argument(a, "variant") != "stan"
    h = hamiltonian_pieces(a, m, w)
    depth = where_item("D", argument(a, "max_depth"), w, "the maximum number of doublings", !is_given(a, "max_depth"))
    if (paper)
      return(list(lines = h$start, where = c(h$where, depth),
         text = c(h$text,
                  paste0("A leapfrog step of size $e$ takes $\\left(x, r\\right)$ to $\\left(x^{+}, r^{+}\\right)$, with $r^{*} = r + \\frac{e}{2} ", grad(m, "x"),
                         "$, $x^{+} = x + e \\, C \\, r^{*}$ and $r^{+} = r^{*} + \\frac{e}{2} ", grad(m, "x^{+}"), "$."),
                  "This is Algorithm 3 of Hoffman and Gelman (2014). A part of a trajectory, with first state $\\left(x^{-}, r^{-}\\right)$ and last state $\\left(x^{+}, r^{+}\\right)$ in time, has not turned back if $\\left(x^{+} - x^{-}\\right) \\cdot v^{-} \\ge 0$ and $\\left(x^{+} - x^{-}\\right) \\cdot v^{+} \\ge 0$, where $v = C r$ at these states."),
         steps = c("Draw the slice, $U \\sim \\mathcal{U}\\left(0, \\exp\\left(-H\\left(x_{0}, r_{0}\\right)\\right)\\right)$. Start the trajectory with the single state $\\left(x_{0}, r_{0}\\right)$, which is also the candidate, and set $n = 1$. Repeat the next steps, for $j = 0, 1, \\ldots, D - 1$, until told to stop.",
                   "Choose forwards or backwards in time with probability $1/2$ each, and extend the trajectory from that end by $2^{j}$ leapfrog steps, of size $\\varepsilon$ or $-\\varepsilon$. These new states are built as a balanced binary tree. Let $n'$ be the number of them with $\\exp\\left(-H\\left(x, r\\right)\\right) \\ge U$, the states in the slice.",
                   "Stop, without using the new states, if one of them has $H\\left(x, r\\right) + \\log U \\ge 1000$ (or is not finite), or if one of the subtrees, or the whole of the new part, has turned back.",
                   "If $n' > 0$, draw one of the new states in the slice, uniformly. It replaces the candidate with probability $\\min\\left\\{1, n' / n\\right\\}$. Then set $n \\leftarrow n + n'$.",
                   "Stop if the whole trajectory has turned back."),
         after = paste0("The next value of $", m$x, "$ is that of the candidate. There is no acceptance step."), ratio = "none"))
    list(lines = h$start, where = c(h$where, depth),
         text = c(h$text,
                  paste0("A leapfrog step of size $e$ takes $\\left(x, r\\right)$ to $\\left(x^{+}, r^{+}\\right)$, with $r^{*} = r + \\frac{e}{2} ", grad(m, "x"),
                         "$, $x^{+} = x + e \\, C \\, r^{*}$ and $r^{+} = r^{*} + \\frac{e}{2} ", grad(m, "x^{+}"), "$."),
                  "A trajectory that joins two parts, left and right in time, goes on only if $v^{-} \\cdot \\rho > 0$ and $v^{+} \\cdot \\rho > 0$, where $v = C r$ at its first ($-$) and last ($+$) states and $\\rho$ is the sum of $r$ over its states. The same must hold for the left part with the first state of the right part added, and for the right part with the last state of the left part added."),
         steps = c("Start the trajectory with the single state $\\left(x_{0}, r_{0}\\right)$, which is also the candidate. Repeat the next steps, for $j = 0, 1, \\ldots, D - 1$, until told to stop.",
                   "Choose forwards or backwards in time with probability $1/2$ each, and extend the trajectory from that end by $2^{j}$ leapfrog steps, of size $\\varepsilon$ or $-\\varepsilon$. These new states are built as a balanced binary tree.",
                   "Stop, without using the new states, if one of them has $H\\left(x, r\\right) - H\\left(x_{0}, r_{0}\\right) > 1000$ (or not finite), or if the condition above fails for one of the subtrees.",
                   "Draw one of the new states with probabilities proportional to $\\exp\\left(-H\\left(x, r\\right)\\right)$. It replaces the candidate with probability $\\min\\left\\{1, W' / W\\right\\}$, where $W'$ and $W$ are the sums of $\\exp\\left(-H\\left(x, r\\right)\\right)$ over the new and the old states.",
                   "Stop if the condition above fails for the whole trajectory."),
         after = paste0("The next value of $", m$x, "$ is that of the candidate. There is no acceptance step."), ratio = "none")
  },
  zig_zag = function(a, m, w) pdmp_template(a, m, w, "zig_zag"),
  bps = function(a, m, w) pdmp_template(a, m, w, "bps"),
  boomerang = function(a, m, w) pdmp_template(a, m, w, "boomerang"),
  local_bps = function(a, m, w) local_bps_template(a, m, w),
  bouncy = function(a, m, w) bouncy_template(a, m, w),
  adaptive_langevin = function(a, m, w) thermostat_template(a, m, w),
  sghmc = function(a, m, w) thermostat_template(a, m, w),
  hug = function(a, m, w) hug_template(a, m, w),
  hop = function(a, m, w) hop_template(a, m, w),
  pcn_mala = function(a, m, w) pcn_mala_template(a, m, w),
  gibbs_with_gradients = function(a, m, w) discrete_gradient_template(a, m, w),
  discrete_langevin = function(a, m, w) discrete_gradient_template(a, m, w),
  grid_rw = function(a, m, w) grid_rw_template(a, m, w),
  slice = function(a, m, w)
  {
    width = argument(a, "width")
    lower = argument(a, "lower")
    upper = argument(a, "upper")
    slice_needs(m, w)
    whole = !(width > 0)
    if (whole && !(is.finite(lower) && is.finite(upper)))
      stop("write_algorithm: slice needs a width, or both limits (lower and upper), so the run would stop.", call. = FALSE)
    x = paste0("{", m$x, "}_{k}")
    pi = function(at) paste0(m$target, "\\left(", x, " = ", at, "\\right)")
    limits = is.finite(lower) || is.finite(upper)
    inside = function(end) if (is.finite(if (end == "L") lower else upper)) paste0(end, if (end == "L") " > a" else " < b", "$ and $") else ""
    list(head = paste0("Slice sampling (Neal, 2003). The elements $", x, "$ of $", m$x, "$ are moved in turn, $k = 1, 2, \\ldots$, each given the latest values of the others. For one element, a level is drawn under the density:"),
         lines = c("U &\\sim \\mathcal{U}\\left(0, 1\\right)", paste0("\\ell &= U \\, ", m$target, bracketed(m$x))),
         where = c(if (!whole) where_item("h", width, w, "the width"), if (is.finite(lower)) where_item("a", lower, w, "the lower limit"), if (is.finite(upper)) where_item("b", upper, w, "the upper limit"),
                   if (!whole) where_item("m", argument(a, "max_steps"), w, "the most steps outwards", !is_given(a, "max_steps"))),
         text = paste0("$", pi("\\xi"), "$ is $", m$target, "$ with $", x, "$ set to $\\xi$ and all else at its current value", if (limits) "; it counts as 0 outside the limits." else "."),
         steps_head = "Then:",
         steps = c(if (whole) "Set $L = a$ and $R = b$."
                   else c("Draw $U_{1}, U_{2} \\sim \\mathcal{U}\\left(0, 1\\right)$. Set $L = " %+% x %+% " - h \\, U_{1}$, $R = L + h$, $J = \\lfloor m \\, U_{2} \\rfloor$ and $K = m - 1 - J$.",
                          paste0("While $J > 0$ and $", inside("L"), pi("L"), " > \\ell$: set $L \\leftarrow L - h$ and $J \\leftarrow J - 1$."),
                          paste0("While $K > 0$ and $", inside("R"), pi("R"), " > \\ell$: set $R \\leftarrow R + h$ and $K \\leftarrow K - 1$."),
                          if (limits) paste0("Set ", paste(c(if (is.finite(lower)) "$L \\leftarrow \\max\\left\\{L, a\\right\\}$", if (is.finite(upper)) "$R \\leftarrow \\min\\left\\{R, b\\right\\}$"), collapse = " and "), ".")),
                   paste0("Draw $\\xi \\sim \\mathcal{U}\\left(L, R\\right)$. If $", pi("\\xi"), " > \\ell$, set $", x, " \\leftarrow \\xi$, and this element is done."),
                   paste0("Otherwise set $L \\leftarrow \\xi$ if $\\xi < ", x, "$, or $R \\leftarrow \\xi$ if not, and go back to step ", if (whole) 2 else if (limits) 5 else 4, ". (After 1000 draws the element would keep its value.)")),
         after = "There is no acceptance step.", ratio = "none", reads = "the levels")
  },
  elliptical = function(a, m, w)
  {
    slice_needs(m, w)
    reference = function(at) paste0("\\mathcal{N}\\left(", at, "; \\mu, S\\right)")
    given = is_given(a, "mean")
    list(head = "Elliptical slice sampling (Murray, Adams and MacKay, 2010). An ellipse through the current value, a level and an angle are drawn:",
         lines = c("\\nu &\\sim \\mathcal{N}\\left(0, S\\right), \\quad U \\sim \\mathcal{U}\\left(0, 1\\right), \\quad a \\sim \\mathcal{U}\\left(0, 2 \\pi\\right)",
                   paste0("\\ell &= U \\, \\frac{", m$target, bracketed(m$x), "}{", reference(m$x), "}"),
                   paste0(m$y, "\\left(a\\right) &= \\mu + \\left(", m$x, " - \\mu\\right) \\cos a + \\nu \\sin a")),
         where = c(where_item("\\mu", argument(a, "mean"), w), where_item("S", argument(a, "cov"), w, covariance = TRUE)),
         text = paste0("$\\mathcal{N}\\left(\\cdot; \\mu, S\\right)$ is a normal density", " (that of the distribution of $", m$x, "$ in the model, unless the file gives another), and $2 \\pi$ has the number $\\pi$."),
         steps_head = "Then:",
         steps = c("Set $a_{-} = a - 2 \\pi$ and $a_{+} = a$.",
                   paste0("If $", m$target, "\\left(", m$y, "\\left(a\\right)\\right) / ", reference(paste0(m$y, "\\left(a\\right)")), " > \\ell$, set $", m$x, " \\leftarrow ", m$y, "\\left(a\\right)$, and the move is done."),
                   "Otherwise set $a_{-} \\leftarrow a$ if $a < 0$, or $a_{+} \\leftarrow a$ if not. Draw $a \\sim \\mathcal{U}\\left(a_{-}, a_{+}\\right)$ and go back to step 2. (After 1000 tries the value would be kept.)"),
         after = "There is no acceptance step.", ratio = "none", reads = "the level")
  },
  normal_block = function(a, m, w)
    full_conditional(m, "normal", paste0("$", m$x, " \\sim \\mathcal{N}\\left(", m$x, "_{0} + Q^{-1} g\\left(", m$x, "_{0}\\right), Q^{-1}\\right)$, where $", m$x, "_{0}$ is the current value, $g = ", grad(m, "\\cdot"),
                                         "$ and $-Q$ is the constant matrix of second derivatives of $\\log ", m$target, "$, found from differences of $g$")),
  dirichlet_block = function(a, m, w)
    full_conditional(m, "Dirichlet", "its parameters are found from values of the log density"),
  normal_invgamma_block = function(a, m, w)
  {
    argument(a, "mean_first")
    full_conditional(m, "normal-inverse-gamma", "its parameters are found from values of the log density; the variance is drawn first, then the mean given the variance")
  }
)

# moves that need exact values of the factors they use (the engine's own rule: check_factors(), src/factor_needs.cpp)
slice_needs <- function(m, w) exact_factors(m$entry, "mh", w, "slice sampling needs the exact target")
exact_factors <- function(entry, prefix, w, reason)
{
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  used = setdiff(if (is.null(used)) w$target_factors else used, factor_numbers(entry, paste0(prefix, "_cut_factor_index")))
  estimated = intersect(used, w$estimated_factors)
  if (length(estimated) > 0)
    stop("write_algorithm: ", reason, ", but the value of the factor ", paste(w$factor_names[estimated], collapse = ", "), " is an estimate, so the run would stop.", call. = FALSE)
}

full_conditional <- function(m, family, how)
  list(lines = paste0(m$y, " &\\sim ", m$target, bracketed(paste0(m$y, " \\mid \\text{the other parameters}"))), where = character(0),
       text = paste0("This is a Gibbs draw: the full conditional is ", family, ", and ", how, "."),
       ratio = "density", after = "For an exact full conditional $R = 1$, up to rounding; the engine computes it all the same.")

# 1, 2 or 1, 2, 3 or 1, \ldots, n
up_to <- function(n) if (n <= 3) paste(seq_len(n), collapse = ", ") else paste0("1, \\ldots, ", number_tex(n))

# the states whose average acceptance probability adapts nuts
nuts_states <- function(m)
{
  node = m$entry[[m$kind]]
  paper = is.list(node) && identical(as.character(node$parameters$variant), "paper")
  if (paper) "the states that its last doubling built" else "all the states that the move built"
}

# what hmc and nuts share: the momentum, the energy, the leapfrog steps
hamiltonian_pieces <- function(a, m, w)
{
  mass = argument(a, "mass")
  identity = is.null(mass)
  energy = paste0("H\\left(x, r\\right) &= -\\log ", m$target, "\\left(x\\right) + \\tfrac{1}{2} \\, r^{\\top} C \\, r")
  list(start = c(paste0("x_{0} &= ", m$x), "r_{0} &\\sim \\mathcal{N}\\left(0, C^{-1}\\right)", energy),
       steps = function(e)
         c(paste0("r_{l - 1/2} &= r_{l - 1} + \\frac{", e, "}{2} \\, ", grad(m, "x_{l - 1}"), ", && l = 1, \\ldots, L"),
           paste0("x_{l} &= x_{l - 1} + ", e, " \\, C \\, r_{l - 1/2}"),
           paste0("r_{l} &= r_{l - 1/2} + \\frac{", e, "}{2} \\, ", grad(m, "x_{l}"))),
       where = c(where_item("\\varepsilon", argument(a, "step"), w, if (is.null(m$adapted)) "the step size" else "the step size, at the start"),
                 if (identity) "$C$, the inverse mass matrix: $\\mathbf{I}$ (default)"
                 else where_item("C", mass, w, "the inverse mass matrix", covariance = TRUE)),
       text = if (is.null(m$estimated_gradient)) "$\\nabla$ is the gradient in $x$." else gradient_note(m))
}

# independent proposals: q does not depend on the current value
independent_templates <- list(
  grid = function(a, m, w) grid_template(a, m, w),
  norm = function(a, m, w)
    list(lines = paste0(m$y, " &\\sim \\mathcal{N}\\left(m, h^{2}\\right)"), where = c(where_item("m", argument(a, "mean"), w), where_item("h", argument(a, "sd"), w))),
  mvnorm = function(a, m, w)
    list(lines = paste0(m$y, " &\\sim \\mathcal{N}\\left(m, C\\right)"), where = c(where_item("m", argument(a, "mean"), w), where_item("C", argument(a, "cov"), w, covariance = TRUE))),
  lnorm = function(a, m, w)
    list(lines = paste0("\\log ", m$y, " &\\sim \\mathcal{N}\\left(m, h^{2}\\right)"),
         where = c(where_item("m", argument(a, "meanlog"), w), where_item("h", argument(a, "sdlog"), w))),
  mvlnorm = function(a, m, w)
    list(lines = paste0("\\log ", m$y, " &\\sim \\mathcal{N}\\left(m, C\\right)"),
         where = c(where_item("m", argument(a, "meanlog"), w), where_item("C", argument(a, "covlog"), w, covariance = TRUE)),
         text = "The logarithm is of each element."),
  gamma = function(a, m, w)
    list(lines = paste0(m$y, " &\\sim \\mathrm{Gamma}\\left(a, b\\right)"), where = c(where_item("a", argument(a, "shape"), w, "the shape"), where_item("b", argument(a, "rate"), w, "the rate"))),
  tnorm = function(a, m, w)
    list(lines = paste0(m$y, " &\\sim \\mathcal{N}_{\\left[a, b\\right]}\\left(m, h^{2}\\right)"),
         where = c(where_item("m", argument(a, "mean"), w), where_item("h", argument(a, "sd"), w), where_item("a", argument(a, "lower"), w, default = !is_given(a, "lower")),
                   where_item("b", argument(a, "upper"), w, default = !is_given(a, "upper"))),
         text = "Here $\\mathcal{N}_{\\left[a, b\\right]}$ is the normal distribution truncated to $\\left[a, b\\right]$.")
)

# langevin(..., metric = expanded_mean) (hierarchical_draw() and hierarchical_log_density())
expanded_mean_langevin <- function(a, m, w)
{
  if (is_given(a, "cov"))
    argument(a, "cov")
  s = argument(a, "scale")
  F = sampler_gradient(a, m, w)
  mean = paste0("\\mu\\left(", m$x, "\\right)")
  piece = function(sign) paste0("\\mathcal{N}\\left(", sign, m$y, "_{i}; ", mean, "_{i}, s \\, ", m$x, "_{i}\\right)")
  list(lines = c(F$lines, paste0(m$y, "_{i} &= \\left|", mean, "_{i} + \\sqrt{s \\, ", m$x, "_{i}} \\, \\xi_{i}\\right|, \\quad \\xi_{i} \\sim \\mathcal{N}\\left(0, 1\\right)"),
                 paste0(mean, "_{i} &= ", m$x, "_{i} + \\frac{s}{2} \\left(", m$x, "_{i} \\left(", F$symbol, "\\right)_{i} + 1\\right)")),
       where = c(where_item("s", s, w, if (is.null(m$adapted)) NULL else "at the start"), F$where),
       text = c(F$text, paste0("This is the Langevin proposal with the metric $\\mathrm{diag}\\left(", m$x, "\\right)^{-1}$ (Patterson and Teh, 2013), for elements that are all positive: the run stops if one is not. Its density is $\\prod_{i} \\left(", piece(""), " + ", piece("-"), "\\right)$, because of the absolute value.")),
       ratio = "density")
}

# --- the templates of adaptation ----------------------------------------------------
#
# Each returns lines, where and text, as above. n counts the updates (one after
# each use of the move), alpha_n is the acceptance probability at the n-th.

adaptation_gain <- function(a, w)
{
  # (these three are resolved by the engine's own function)
  argument(a, "kappa")
  argument(a, "C")
  kappa = a$settings$kappa
  C = a$settings$C
  list(line = "\\gamma_{n} &= c \\left(n + 1\\right)^{-\\kappa}",
       where = c(where_item("c", C, w, default = !is_given(a, "C")), where_item("\\kappa", kappa, w, default = !is_given(a, "kappa"))))
}

adaptation_target <- function(a, m, w)
{
  argument(a, "target")
  target = a$settings$target
  if (target > 0)
    return(where_item("\\alpha^{*}", target, w, "the target acceptance rate", !is_given(a, "target")))
  if (m$type == "hop") # (HopProposalKernel::default_target_acceptance)
    return(paste0("$\\alpha^{*} = 0.4 \\times 2 \\, \\Phi\\left(-\\kappa / 2\\right) = ", number_tex(signif(0.8 * stats::pnorm(-m$kappa / 2), 4)), "$, the target acceptance rate (default), with $\\Phi$ the distribution function of $\\mathcal{N}\\left(0, 1\\right)$ and $\\kappa$ that of the proposal"))
  if (m$type != "mirror")
    not_described("its target acceptance rate is set by the proposal")
  if (is.null(m$centre_size)) # (mirror_default_target_acceptance)
    return("$\\alpha^{*}$, the target acceptance rate (default): 0.5, 0.42, 0.36, 0.33, 0.26, 0.25, 0.23 and 0.23 for a block of 1, 2, 3, 5, 10, 20, 50 and 100 elements, between these linear in the logarithm of their number, and 0.23 for more")
  where_item("\\alpha^{*}", signif(mirror_default_target(m$centre_size), 4), w, "the target acceptance rate", TRUE)
}

adaptation_averages <- function(a, what)
  if (isTRUE(argument(a, "averaged")))
    paste0("The proposal uses the running averages of ", what, " and not their latest values (the average after update $n$ is that of their first $n + 1$ values, the starting one included).")

# the mean and covariance recursions
adaptation_moments <- function(a, m, w, rao_blackwell = FALSE)
{
  refresh = argument(a, "refresh")
  x = m$x
  lines = if (rao_blackwell)
    c(paste0("\\mu_{n} &= \\mu_{n - 1} + \\gamma_{n} \\left(\\alpha_{n} \\, \\delta'_{n} + \\left(1 - \\alpha_{n}\\right) \\delta_{n}\\right)"),
      paste0("\\Sigma_{n} &= \\Sigma_{n - 1} + \\gamma_{n} \\left(\\alpha_{n} \\, \\delta'_{n} \\delta_{n}'^{\\top} + \\left(1 - \\alpha_{n}\\right) \\delta_{n} \\delta_{n}^{\\top} - \\Sigma_{n - 1}\\right)"))
  else
    c("\\mu_{n} &= \\mu_{n - 1} + \\gamma_{n} \\, \\delta_{n}",
      "\\Sigma_{n} &= \\Sigma_{n - 1} + \\gamma_{n} \\left(\\delta_{n} \\delta_{n}^{\\top} - \\Sigma_{n - 1}\\right)")
  every = if (refresh == 0) (if (a$name == "online_pc_am") "every update (default)" else paste0("every $d$ updates (default), $d$ the number of elements of $", x, "$"))
          else if (refresh == 1) "every update" else paste("every", refresh, "updates")
  every_joint = if (refresh == 0) "every $D$ updates, $D$ the number of elements of all the parameters" else every
  # (the kernels with a Gaussian mean of their own: writes_mean in the engine)
  centred = switch(m$type, mirror = "the centre of the reflection", boomerang = "the centre $x^{*}$")
  centre = if (m$type == "boomerang") (if (isTRUE(m$centre_given)) "the $x^{*}$ given (if it has as many elements as the parameters; otherwise the first value of the chain)" else "the first value of the chain") else if (!is.null(centred)) centred else "the first value of the chain"
  list(lines = lines,
       text = c(if (rao_blackwell) paste0("Here $\\delta'_{n} = ", m$y, " - \\mu_{n - 1}$ and $\\delta_{n} = ", x, " - \\mu_{n - 1}$, with $", x, "$ the value before the move and $", m$y, "$ the proposed one.")
                else paste0("Here $\\delta_{n} = ", x, " - \\mu_{n - 1}$, with $", x, "$ the value after the move."),
                paste0("At the start $\\mu_{0}$ is ", centre, " and $\\Sigma_{0}$ is the $C$ given above. The proposal's $C$ is set to $\\Sigma_{n}$ ", every, ", when that is positive definite",
                       if (!is.null(centred)) paste0("; ", centred, " is set to $\\mu_{n}$ at every update.") else "."),
                paste0("If the model has other parameters, not in this move, $C$ is instead the estimated covariance of $", x, "$ given them: $S_{xx} - S_{xr} S_{rr}^{-1} S_{rx}$, with $S$ the covariance matrix of $", x,
                       "$ and the other parameters $r$ over the chain so far, weighted by the same recursion (the weights normalised, corrected for bias, and $S$ shrunk towards its diagonal if it is not positive definite). It is set ", every_joint, ".",
                       if (m$type == "mirror") " The centre is then the matching conditional mean." else if (m$type == "boomerang") " $x^{*}$ is then set at the same updates, to the mean of the moved parameters." else "")))
}

# the scale towards a target acceptance rate; name: what is adapted
adaptation_scale <- function(a, m, w, symbol, index = "n")
{
  target = adaptation_target(a, m, w)
  if (!is_given(a, "venter_c"))
    return(list(lines = paste0("\\log ", symbol, " &\\leftarrow \\log ", symbol, " + \\gamma_{n} \\left(\\alpha_{n} - \\alpha^{*}\\right)"), where = target))
  part = function(name, default) if (is_given(a, name)) argument(a, name) else default
  # (the defaults of VenterGain)
  list(venter = TRUE,
       lines = c("c_{k} &= a \\left(k + 1\\right)^{-b}",
                 "\\hat{\\beta}_{k} &= \\frac{1}{k} \\sum_{i = 1}^{k} \\frac{\\alpha_{i}^{+} - \\alpha_{i}^{-}}{2 \\, c_{i - 1}}",
                 paste0("\\log ", symbol, " &\\leftarrow \\log ", symbol, " + \\gamma_{k} \\, \\frac{\\frac{1}{2} \\left(\\alpha_{k}^{+} + \\alpha_{k}^{-}\\right) - \\alpha^{*}}{\\max\\left\\{\\left|\\hat{\\beta}_{k}\\right|, f\\right\\}}")),
       where = c(target, where_item("a", part("venter_c", 0.2), w, default = !is_given(a, "venter_c")),
                 where_item("b", part("venter_decay", 0.101), w, default = !is_given(a, "venter_decay")),
                 where_item("f", part("venter_floor", 0.05), w, default = !is_given(a, "venter_floor"))),
       text = paste0("The uses of the move come in pairs, $k = 1, 2, \\ldots$: with $k$ pairs done, the first of the next pair is made with $\\log ", symbol, " + c_{k}$ in place of $\\log ", symbol,
                     "$ and the second with $\\log ", symbol, " - c_{k}$; $\\alpha^{+}$ and $\\alpha^{-}$ are their acceptance probabilities, and $\\log ", symbol, "$ is updated once per pair."))
}

join <- function(..., always = FALSE)
{
  parts = list(...)
  collect = function(name) unlist(lapply(parts, function(p) p[[name]]))
  list(lines = collect("lines"), where = collect("where"), text = collect("text"), always = always)
}

scale_note <- function(m)
  if (m$type %in% c("hmc", "nuts")) "Here $s = \\varepsilon^{2}$, the square of the step size." else if (m$type == "hug") "Here $s = \\delta^{2}$, the square of the step size." else if (m$type == "hop") "Here $s = \\lambda^{2}$." else NULL

adaptor_templates <- list(
  am = function(a, m, w) am_text(a, m, w, FALSE),
  control_variate = function(a, m, w)
  {
    if (is.null(m$batch))
      stop("write_algorithm: adapt = control_variate() is for a move with subsample = m, so the run would stop.", call. = FALSE)
    start = argument(a, "centre") == "start"
    n = if (identical(m$until$criterion, "iterations")) m$until$n else NULL
    if (start == !is.null(m$until) || (!start && is.null(n)))
      stop("write_algorithm: control_variate() needs until = iterations(n), or centre = start without it, so the run would stop.", call. = FALSE)
    list(own_end = TRUE, head = "for each likelihood $L = \\prod_{j = 1}^{n} L_{j}$ that has minibatches, once there is a centre $\\hat{x}$ the estimate of the gradient is",
         lines = paste0("\\hat{\\nabla} \\log L\\left(x\\right) &= \\nabla \\log L\\left(\\hat{x}\\right) + \\frac{n}{", number_tex(m$batch), "} \\sum_{j \\in S} \\left(\\nabla \\log L_{j}\\left(x\\right) - \\nabla \\log L_{j}\\left(\\hat{x}\\right)\\right)"),
         text = c(paste0("$S$ is the minibatch, of $", number_tex(m$batch), "$ terms. It is drawn as before."),
                  if (w$smc) "In the gradient of $\\log \\gamma_{t}$ this is multiplied by the power that $L$ has in $\\gamma_{t}$.",
                  if (start) "$\\hat{x}$ is the point where the chain is before its first use of this move, the other parameters included. This estimate is used after that first use, and $\\hat{x}$ does not change."
                  else paste0("$\\hat{x}$ is the mean of the values of $", m$x, "$ after uses ", floor(n / 2) + 1, " to ", n, " of the move, with the other parameters as they are after use ", n, ". Until then the estimate is the one without a centre, and afterwards $\\hat{x}$ does not change."),
                  if (length(m$entry$transform) > 0) "($\\hat{x}$ and these gradients are on the scale of the model, and the result is taken to the transformed scale exactly.)"))
  },
  rb_am = function(a, m, w) am_text(a, m, w, TRUE),
  score_fit = function(a, m, w) score_fit_template(a, m, w),
  spsa = function(a, m, w) spsa_template(a, m, w),
  acceptance_rate = function(a, m, w) acceptance_rate_template(a, m, w),
  precondition = function(a, m, w)
  {
    n = if (identical(m$until$criterion, "iterations")) m$until$n else NULL
    if (is.null(n))
      stop("write_algorithm: precondition() needs until = iterations(n), so the run would stop.", call. = FALSE)
    gradients = argument(a, "source") == "gradients"
    dense = isTRUE(argument(a, "dense"))
    floor_at = where_item("\\epsilon", argument(a, "epsilon"), w, "the smallest value allowed", !is_given(a, "epsilon"))
    g = if (is.null(m$batch)) grad(m) else sub("\\nabla", "\\hat{\\nabla}", grad(m), fixed = TRUE)
    list(own_end = TRUE, head = paste0("the matrix $C$ of the proposal is set once, after use ", n, " of the move, from the values of $", m$x, "$ after each of the uses ", floor(n / 2) + 1, " to ", n, ":"),
         lines = c("\\hat{\\sigma}_{i}^{2} &= \\operatorname{Var}\\left(" %+% m$x %+% "_{i}\\right)",
                   if (gradients) "\\hat{c}_{i} &= \\operatorname{Cov}\\left(" %+% m$x %+% "_{i}, g_{i}\\right)",
                   if (gradients) "C_{ii} &\\leftarrow \\begin{cases} \\max\\left\\{\\max\\left\\{\\hat{\\sigma}_{i}^{2}, \\epsilon\\right\\} / \\left(-\\hat{c}_{i}\\right), \\epsilon\\right\\} & \\text{if } \\hat{c}_{i} < 0 \\\\ \\max\\left\\{\\hat{\\sigma}_{i}^{2}, \\epsilon\\right\\} & \\text{otherwise} \\end{cases}"
                   else "C_{ii} &\\leftarrow \\max\\left\\{\\hat{\\sigma}_{i}^{2}, \\epsilon\\right\\}"),
         where = floor_at,
         text = c(paste0("The variances", if (gradients) " and covariances" else "", " are those of these ", n - floor(n / 2), " values (divisor ", n - floor(n / 2), "), and the other elements of $C$ are set to 0.",
                         if (gradients) paste0(" $g = ", g, "$ is the gradient at each of them", if (is.null(m$batch)) "." else ", estimated as in the proposal from a minibatch drawn for this purpose.") else ""),
                  "An element that has hardly moved, with $\\hat{\\sigma}_{i}^{2}$ at most $10^{-12}$ of its present $C_{ii}$, keeps that $C_{ii}$.",
                  if (dense) paste0("If the matrix ", if (gradients) paste0("$-\\operatorname{Cov}\\left(", m$x, ", g\\right)^{-1} \\operatorname{Var}\\left(", m$x, "\\right)$") else paste0("$\\operatorname{Var}\\left(", m$x, "\\right)$"),
                                    " of the same values, made symmetric by averaging it with its transpose, is positive definite, $C$ is set to that instead."),
                  if (m$type %in% thermostats) "This does not change the step size, and it does not happen again." else "This does not change the scale $s$, and it does not happen again."))
  },
  scaled_am = function(a, m, w)
  {
    g = adaptation_gain(a, w)
    s = adaptation_scale(a, m, w, "s")
    join(list(lines = g$line), s, adaptation_moments(a, m, w), list(where = g$where, text = c(scale_note(m), adaptation_averages(a, "$\\log s$, $\\mu$ and $\\Sigma$"))))
  },
  scale = function(a, m, w)
  {
    g = adaptation_gain(a, w)
    join(list(lines = g$line), adaptation_scale(a, m, w, "s"), list(where = g$where, text = c(scale_note(m), adaptation_averages(a, "$\\log s$"))))
  },
  componentwise_am = function(a, m, w)
  {
    g = adaptation_gain(a, w)
    join(list(lines = g$line), adaptation_scale(a, m, w, "s_{k}"), adaptation_moments(a, m, w),
         list(where = g$where, text = c("Only the $s_{k}$ of the element that was moved is updated.", adaptation_averages(a, "$\\log s_{k}$, $\\mu$ and $\\Sigma$"))))
  },
  pc_am = function(a, m, w)
  {
    g = adaptation_gain(a, w)
    join(list(lines = g$line), adaptation_scale(a, m, w, "s_{l}"), adaptation_moments(a, m, w),
         list(where = g$where, text = c("Only the $s_{l}$ of the direction that was used is updated. The directions $w_{l}$ and the $\\rho_{l}$ are computed again from $C$ whenever it is set.",
                                        adaptation_averages(a, "$\\log s_{l}$, $\\mu$ and $\\Sigma$"))))
  },
  online_pc_am = function(a, m, w)
  {
    g = adaptation_gain(a, w)
    join(list(lines = g$line), adaptation_scale(a, m, w, "s_{l}"), adaptation_moments(a, m, w),
         list(lines = c("P &= C \\, W \\, \\mathcal{L}\\left(W^{\\top} W\\right)^{-\\top}",
                        "W &\\leftarrow P \\, \\mathcal{T}\\left(\\mathcal{L}\\left(W^{\\top} W\\right)^{-1} W^{\\top} P\\right)^{-1}"),
              where = g$where,
              text = c("Only the $s_{l}$ of the direction that was used is updated.",
                       "The directions are not computed from $C$ but follow it: whenever $C$ is set, the last two formulas are applied once ($\\mathcal{L}$ and $\\mathcal{T}$ take the lower and upper triangular parts), then $w_{1}, w_{2}, \\ldots$ are the columns of $W$ made orthonormal in turn, and $\\rho_{l} = w_{l}^{\\top} C \\, w_{l}$. At the start $W$ has the columns $\\sqrt{\\rho_{l}} \\, w_{l}$.",
                       adaptation_averages(a, "$\\log s_{l}$, $\\mu$ and $\\Sigma$"))))
  },
  dual_averaging = function(a, m, w)
  {
    target = argument(a, "target")
    mass = argument(a, "mass")
    if ((mass != "none") && (!is.null(m$entry$hierarchical) || identical(m$entry[[m$kind]]$parameters$metric, "hessian")))
      stop("write_algorithm: dual_averaging with mass = ", mass, " needs a matrix to set, and the metric of this move depends on the position, so the run would stop.", call. = FALSE)
    find = argument(a, "find_step")
    hug = m$type == "hug"
    list(lines = c("h_{n} &= \\left(1 - \\frac{1}{n + t_{0}}\\right) h_{n - 1} + \\frac{1}{n + t_{0}} \\left(\\alpha^{*} - \\alpha_{n}\\right)",
                   "\\log \\varepsilon_{n} &= \\log\\left(10 \\, \\varepsilon_{0}\\right) - \\frac{\\sqrt{n}}{g} \\, h_{n}",
                   "\\log \\bar{\\varepsilon}_{n} &= n^{-\\kappa} \\log \\varepsilon_{n} + \\left(1 - n^{-\\kappa}\\right) \\log \\bar{\\varepsilon}_{n - 1}"),
         where = c(where_item("\\alpha^{*}", if (is.null(target)) 0.8 else target, w, "the target", is.null(target)),
                   where_item("g", argument(a, "gamma"), w, default = !is_given(a, "gamma")),
                   where_item("t_{0}", argument(a, "t0"), w, default = !is_given(a, "t0")),
                   where_item("\\kappa", argument(a, "kappa"), w, default = !is_given(a, "kappa"))),
         text = c(if (hug) "Here $\\varepsilon$ is the step size $\\delta$ of the proposal.", "At the start $h_{0} = 0$ and $\\log \\bar{\\varepsilon}_{0} = 0$. The next use of the move has step size $\\varepsilon_{n}$; when adaptation stops, the step size becomes $\\bar{\\varepsilon}_{n}$ and stays there.",
                  if (m$type == "nuts") paste0("For this move $\\alpha_{n}$ is the average, over ", nuts_states(m), ", of $\\min\\left\\{1, \\exp\\left(H\\left(x_{0}, r_{0}\\right) - H\\left(x, r\\right)\\right)\\right\\}$."),
                  if (isTRUE(find)) paste0("The step $\\varepsilon_{0}$ is found from the step given: with one ", if (hug) "velocity" else "momentum", " drawn for the purpose, it is doubled while a single ", if (hug) "bounce" else "leapfrog step", " from the current point has $", if (hug) "R" else "\\exp\\left(H\\left(x_{0}, r_{0}\\right) - H\\left(x_{1}, r_{1}\\right)\\right)", " > 1/2$, or else halved until this ratio is at least $1/2$", if (hug) " (which counts as 0 where the angle between the gradients at the point and at the bounce, in the metric, is more than half a right angle)" else "",
                                           if (is_given(a, "find_step")) "." else " (default).")
                  else "The step $\\varepsilon_{0}$ is the one given.",
                  if (mass != "none") mass_windows(mass, m)))
  }
)

am_text <- function(a, m, w, rao_blackwell)
{
  g = adaptation_gain(a, w)
  random_walk_step = argument(a, "random_walk_step")
  continuous = m$type %in% pdmp_moves
  fixed = if (continuous) c(if (rao_blackwell) "This move has no acceptance step, so $\\alpha_{n} = 1$.", if (m$type == "local_bps") "Only the diagonal of $C$ is used.")
          else if (m$type == "mirror") "The scale $s$ is not adapted."
          else if (m$type == "hop") "The scales $\\lambda$ and $\\kappa$ are not adapted: they are those given for the whole run."
          else if ((m$type == "hug") && random_walk_step) "The step size is not adapted: from the first update on it is $\\delta = 2.38 / \\sqrt{d}$, in place of the one given."
          else if ((m$type %in% c("hmc", "nuts", "hug")) && !random_walk_step) "The step size is not adapted: it is the one given for the whole run."
          else if (m$type %in% c("hmc", "nuts")) "The step size is not adapted: from the first update on it is $\\varepsilon = 2.38 / \\sqrt{d}$, in place of the one given."
          else "The scale is not adapted: from the first update on it is $s = 2.38^{2} / d$, in place of the one given."
  join(list(lines = g$line), adaptation_moments(a, m, w, rao_blackwell),
       list(where = g$where, text = c(fixed, adaptation_averages(a, "$\\mu$ and $\\Sigma$"))), always = continuous && !rao_blackwell)
}

mass_windows <- function(mass, m)
{
  n = if (identical(m$until$criterion, "iterations")) m$until$n else NULL
  if (is.null(n))
    stop("write_algorithm: dual_averaging(mass = ", mass, ") needs until = iterations(n), as its windows depend on n, so the run would stop.", call. = FALSE)
  # (as DualAveragingAdaptor::plan_windows)
  first = 75; last = 50; size = 25
  if (first + size + last > n)
  {
    first = floor(0.15 * n)
    last = floor(0.1 * n)
    size = n - first - last
  }
  ends = numeric(0)
  start = first
  while (start < n - last)
  {
    end = start + size
    if (end + 2 * size > n - last)
      end = n - last
    ends = c(ends, end)
    start = end
    size = 2 * size
  }
  paste0("The inverse mass matrix $C$ is estimated too. The updates from ", first + 1, " to ", n - last, " are divided into windows ending at ", paste(ends, collapse = ", "),
         ". At the end of a window of $k$ points $C$ is set to $\\frac{k}{k + 5} \\, S + \\frac{5 \\times 10^{-3}}{k + 5} \\, \\mathbf{I}$, with $S$ the sample covariance matrix of $", m$x, "$ in the window",
         if (mass == "diagonal") " (only its diagonal)" else "", ". That update does nothing else, and the recursions for the step size then start again, with $n = 1$ and a new $\\varepsilon_{0}$.")
}

# the built-ins that write_algorithm() cannot describe yet, or that MCMC() has no
# use for. (A test checks that every entry of the registry is here or above.)
algorithms_not_described <- list(
  moves = "dimension_jump",
  adaptors = "averaged",
  terminations = c("adaptive_iterations", "se"),
  other_functions = c("esjd", "pretune", "low_rank", "gaussian", "ess", "cess", "khat", "unique", "positive", "remaining", "stable", "always", "stochastic", "sqrt", "adjustment", "annealing", "level_set",
                      "nested_sampling", "tempering", "parameter", "data", "euclidean_uniform_abc", "gaussian_abc", "lp_uniform_abc", "ienki_abc", "sl", "wasserstein_abc", "mmd_abc",
                      "energy_score", "kernel_score", "mmd", "kf", "forward", "enkf", "pf", "ssm", "is", "laplace", "smc", "predictive_mean", "controlled", "euler_maruyama",
                      "lie_trotter", "strang", "linear_noise", "rk45", "rk4", "implicit", "iapf", "linear_gaussian_data_model", "linear_gaussian_transition_model"))

# --- one move ------------------------------------------------------------------------

transform_tex <- function(item, x, z)
{
  number = function(v) number_tex(v)
  if (!is.null(item$limits)) # (engine.md TL)
    return(moving_transform_tex(item, x, z))
  switch(item$kind,
         log = paste0(z, " &= \\log ", x),
         lower = paste0(z, " &= \\log\\left(", x, " - ", bracket_negative(number(item$lower)), "\\right)"),
         upper = paste0(z, " &= \\log\\left(", number(item$upper), " - ", x, "\\right)"),
         logit = paste0(z, " &= \\operatorname{logit}\\left(\\frac{", x, " - ", bracket_negative(number(item$lower)), "}{", number(item$upper - item$lower), "}\\right)"),
         ordered = ordered_transform_tex(item, x, z),
         simplex = simplex_transform_tex(function(k) paste0("{", x, "}_{", k, "}"), function(k) paste0("{", z, "}_{", k, "}"), "K", "k = 1, \\ldots, K - 1"),
         simplex_rows = simplex_transform_tex(function(k) paste0("{", x, "}_{r, ", k, "}"), function(k) paste0("{", z, "}_{r, ", k, "}"), item$lower,
                                              paste0("k = 1, \\ldots, ", item$lower - 1, " \\text{ and each row } r")),
         cov = matrix_transform_tex(x, z, TRUE),
         corr = matrix_transform_tex(x, z, FALSE),
         not_described(paste("it has a transform of the kind", item$kind)))
}
# cov and corr: the values are taken from the lower Cholesky factor, column by column (ElementwiseTransformComponent)
matrix_transform_tex <- function(x, z, covariance)
  if (covariance) paste0(z, " &= \\left(l_{ij}\\right)_{i \\ge j} \\text{ column by column}, \\quad l_{ii} = \\log L_{ii}, \\quad l_{ij} = L_{ij} \\text{ for } i > j, \\quad ", x, " = L L^{\\top}") else
    paste0(z, " &= \\left(l_{ij}\\right)_{i > j} \\text{ column by column}, \\quad l_{ij} = \\operatorname{artanh} \\frac{L_{ij}}{\\sqrt{1 - \\sum_{k < j} L_{ik}^{2}}}, \\quad ", x, " = L L^{\\top}")
# (engine.md TL) limits that are data or read other parameters: a and b, which
# moving_limits_text says are the ones in the variable's distribution
moving_transform_tex <- function(item, x, z)
{
  a = paste0("a_{", x, "}")
  b = paste0("b_{", x, "}")
  below = paste0("\\log\\left(", x, " - ", a, "\\right)")
  above = paste0("\\log\\left(", b, " - ", x, "\\right)")
  both = paste0("\\operatorname{logit}\\left(\\frac{", x, " - ", a, "}{", b, " - ", a, "}\\right)")
  paste0(z, " &= ", switch(item$kind, lower = below, upper = above, logit = both,
                            paste0("\\begin{cases} ", both, " & \\text{both limits finite} \\\\ ", below, " & \\text{only } ", a, " \\text{ finite} \\\\ ", above,
                                   " & \\text{only } ", b, " \\text{ finite} \\\\ ", x, " & \\text{neither} \\end{cases}")))
}
moving_limits_text <- function(item, x, moved, w)
{
  a = paste0("$a_{", x, "}$")
  b = paste0("$b_{", x, "}$")
  names = switch(item$kind, lower = paste(a, "is the lower limit"), upper = paste(b, "is the upper limit"), paste(a, "and", b, "are the limits"))
  one = item$kind %in% c("lower", "upper")
  reads = as.character(item$reads)
  symbols = function(v) paste0("$", vapply(v, function(name) symbol_of(name, w), character(1)), "$", collapse = ", ")
  together = intersect(reads, moved)
  paste0(names, " of $", x, "$ (of each of its elements, if it has several) in its distribution or in the move's transform",
         if (length(reads) == 0) "." else paste0(", at the current value of ", symbols(reads), "."),
         if (length(together) > 0) paste0(" The move changes ", symbols(together), " too, so ", if (one) "this limit is" else "these limits are",
                                          " found again at each point, from the new value of ", symbols(together), ". Taking the variables in an order in which each comes after those that its limits read makes the Jacobian triangular, so its determinant is the product of the derivatives of the elements, and gradients include the effect of ",
                                          symbols(together), " on the limits."))
}
# (C2790) an increasing vector: its first element, and the logs of its steps, on
# a scale without an upper limit
ordered_transform_tex <- function(item, x, z)
{
  number = function(v) bracket_negative(number_tex(v))
  element = function(k) paste0("{", x, "}_{", k, "}")
  line = if (is.infinite(item$upper)) element
         else if (is.infinite(item$lower)) function(k) paste0("-\\log\\left(", number_tex(item$upper), " - ", element(k), "\\right)")
         else function(k) paste0("\\operatorname{logit}\\left(\\frac{", element(k), " - ", number(item$lower), "}{", number_tex(item$upper - item$lower), "}\\right)")
  first = if (is.infinite(item$upper) && is.finite(item$lower)) paste0("\\log\\left(", element(1), if (item$lower != 0) paste0(" - ", number(item$lower)), "\\right)") else line(1)
  step = if (is.infinite(item$upper)) paste0(line("k"), " - ", line("k - 1")) else paste0("\\left[", line("k"), "\\right] - \\left[", line("k - 1"), "\\right]")
  paste0("{", z, "}_{1} &= ", first, ", \\quad {", z, "}_{k} = \\log\\left(", step, "\\right) \\text{ for } k > 1")
}
# (C3160) K probabilities: the logit of the share that each takes of what those
# before it leave, moved so that equal probabilities are at 0
simplex_transform_tex <- function(x, z, K, range)
  paste0(z("k"), " &= \\operatorname{logit}\\left(\\frac{", x("k"), "}{1 - \\sum_{l < k} ", x("l"), "}\\right) + \\log\\left(", K, " - k\\right), \\quad ", range)
# (how the elements are transformed, for the sentence before the formulas)
transform_manner <- function(transforms)
{
  if (any(vapply(transforms, function(t) t$kind %in% c("simplex", "simplex_rows"), logical(1)))) "probabilities through the share that each takes of what is left, other elements one by one"
  else if (any(vapply(transforms, function(t) t$kind == "ordered", logical(1)))) "an ordered vector through its steps, other elements one by one" else "elements are transformed one by one"
}
bracket_negative <- function(text) if (startsWith(text, "-")) bracketed(text) else text

factor_list <- function(numbers, w)
  paste0("$", paste(vapply(numbers, function(k) factor_symbol(w$factor_names[k]), character(1)), collapse = "$, $"), "$")

acceptance_rule <- function(entry)
{
  rule = if (is.null(entry$acceptance)) "metropolis" else entry$acceptance$rule
  switch(rule,
         metropolis = list(name = "", barker = FALSE, tex = "\\min\\left\\{1, R\\right\\}"),
         barker = list(name = "Barker's rule", barker = TRUE, tex = "\\frac{R}{1 + R}"),
         portkey = list(name = "the portkey rule", barker = TRUE, tex = paste0(number_tex(entry$acceptance$beta), " \\, \\frac{R}{1 + R}")),
         not_described(paste("it has the acceptance rule", rule)))
}

# what until = stable(...) watches (watched() and default_watch() of the adaptors); adaptor: its name
watched_text <- function(watch, adaptor, w)
{
  if (is.null(watch) || identical(watch, "default"))
    watch = switch(adaptor, am = , rb_am = "covariance", scaled_am = c("scale", "covariance"), scale = , dual_averaging = "scale", componentwise_am = , pc_am = , online_pc_am = c("component_scales", "covariance"), NULL)
  if (is.null(watch))
    return("no adapted quantity")
  names = vapply(watch, function(name) switch(name,
    scale = if (adaptor == "dual_averaging") "$\\bar{\\varepsilon}_{n}^{2}$" else if (adaptor == "elements") "the step size of the element" else "$s$",
    component_scales = "a scale of the elements or directions", mean = "an element of $\\mu_{n}$", covariance_elements = "an element of $\\Sigma_{n}$",
    covariance = "$\\left|\\Sigma_{n}\\right|^{1 / d}$ or the average of the diagonal of $\\Sigma_{n}$",
    paste("the setting", w$document$code(name))), character(1))
  paste("none of these,", paste(names, collapse = ", or "), ",")
}
until_text <- function(node, w, adaptor = "")
{
  number = function(v) paste0("$", number_tex(v), "$")
  switch(node$criterion,
         iterations = paste(number(node$n), "updates"),
         stable = {
           paste0(sub(" ,", ",", watched_text(node$watch, adaptor, w), fixed = TRUE), " differs from any of its values over the last ", number(node$window), " updates by more than ", number(node$tolerance),
                  if (identical(node$change, "absolute")) "" else ", relative to its size")
         },
         acceptance = paste0("the average of $\\alpha_{n}$ over the last ", number(node$window), " updates is within ", number(node$tolerance), " of $\\alpha^{*}$"),
         all = paste(vapply(node$items, function(i) paste0("(", until_text(i, w, adaptor), ")"), character(1)), collapse = " and "),
         any = paste(vapply(node$items, function(i) paste0("(", until_text(i, w, adaptor), ")"), character(1)), collapse = " or "),
         not_described(paste("it has the stopping rule", node$criterion)))
}
until_sentence <- function(node, w, adaptor = "")
  c(if (is.null(node)) (if (w$smc) "Adaptation goes on for all the uses." else "Adaptation goes on for the whole run.") else
    paste0("Adaptation stops after ", if (node$criterion == "iterations") until_text(node, w) else paste("the first update at which", until_text(node, w, adaptor)), ", and the proposal then stays as it is."),
    if (w$smc) own_adaptation_text)
# (MCMC::run() copies the kernels for each chain, and an SMC move is one chain for each particle)
own_adaptation_text <- "Each particle adapts for itself, from its own $N$ iterations at a target: $n$ counts its own uses of the move there, and at the next target it starts again from the proposal above. As the proposal changes with the particle's own past, these iterations leave $\\gamma_{t}$ invariant only approximately."
# (the adaptations that a particle can make for itself in SMC, as they are written)
own_adaptors <- c("control_variate", "score_fit", "spsa", "acceptance_rate", "precondition", "am", "rb_am", "scaled_am", "scale", "componentwise_am", "pc_am", "online_pc_am", "dual_averaging")

# the adaptation of a move, or NULL; kinds: the entry's keys used
move_adaptation <- function(node, until, m, w)
{
  m$until = until
  a = bound_arguments(node, "mcmc_adaptor", w$constants, m$type, m$barker)
  template = adaptor_templates[[a$name]]
  if (is.null(template))
    not_described(paste("it is adapted by", a$name))
  out = template(a, m, w)
  unused_arguments(a)
  if (!isTRUE(out$own_end))
    out$text = c(out$text, until_sentence(m$until, w, a$name))
  else if (w$smc)
    out$text = c(out$text, own_adaptation_text)
  out$name = a$name
  out
}

# the numbers in a factor index of the recipe (one-based)
factor_numbers <- function(entry, name)
  if (is.null(entry[[name]])) NULL else unique(as.integer(recipe_function_numbers(entry[[name]])))

# which factors the acceptance ratio (or gradient) reads
factors_sentence <- function(entry, prefix, w, what)
{
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  cut = factor_numbers(entry, paste0(prefix, "_cut_factor_index"))
  all_factors = w$target_factors
  if (is.null(used))
    used = setdiff(all_factors, cut)
  out = character(0)
  others = setdiff(all_factors, c(used, cut))
  if (length(others) > 0)
    out = paste0("Only the factor", if (length(used) == 1) " " else "s ", factor_list(used, w), if (length(used) == 1) " is" else " are", " evaluated for ", what, ": the others are taken not to depend on what is moved, so that they cancel.")
  if (length(cut) > 0)
    out = c(out, paste0("The file cuts the factors ", factor_list(cut, w), ": they are left out of ", what, " although they may depend on what is moved, so this move does not leave $", w$pi, "$ invariant."))
  estimated = intersect(used, w$estimated_factors)
  if (length(estimated) > 0)
    out = c(out, paste0("The values of ", factor_list(estimated, w), " are estimates. The estimate at the current point is kept, not made again, until a proposal is accepted."))
  out
}

# the parts of a move, as list(title, body); what is not known gives up the whole move.
# kernel: only its proposal, as the kernel of an SMC sampler (no acceptance step)
describe_move <- function(entry, kind, w, kernel = FALSE)
{
  check_correlated_move(entry, kind, w)
  coins = move_coins(entry, kind, w)
  if (any(particle_moves %in% names(entry)))
  {
    if (kernel)
      not_described("a move on a latent variable is no kernel")
    return(describe_particle_move(entry, kind, w))
  }
  if (!is.null(entry$involution))
  {
    if (kernel)
      not_described("a kernel has no acceptance step")
    return(describe_involution(entry, w, coins))
  }
  if (!is.null(entry$split_merge))
  {
    if (kernel)
      not_described("a move on a latent variable is no kernel")
    return(describe_split_merge(entry, w))
  }
  if (any(jump_moves %in% names(entry)))
  {
    if (kernel)
      not_described("a jump between numbers of components is no kernel")
    return(describe_jump(entry, kind, w))
  }
  prefix = sub("_proposal", "", kind)
  known = c(kind, "type", "transform", "acceptance", "coupling", paste0(prefix, c("_factor_index", "_cut_factor_index", "_adaptor", "_adaptor_until", "_adaptors")),
            paste0("simulate_", kind), paste0("evaluate_log_", kind), "m_elements", "robbins_monro_h", "pdmp_bound", "multiple_try", "delayed_rejection", "screen", "screen_prior", "screen_refresh", "screen_gradient", "langevin_prox", "annealed", "averaged", if (w$smc) "screen_pass", if (!w$smc || any(vapply(w$factors, function(f) !is.null(f$unnormalised_normaliser), logical(1)))) c("exchange", "exchange_points", "exchange_noisy", "exchange_parallel"), if (!kernel) "subspace", if (identical(entry[[kind]]$type, "gibbs_with_gradients") || identical(entry[[kind]]$type, "discrete_langevin")) "onehot", if (w$smc) "smc_adaptor")
  special = c(multiple_try = "multiple-try Metropolis", exchange = "the exchange algorithm, in a model whose constant is also estimated", delayed_rejection = "delayed rejection", subspace = "a subspace",
              hierarchical = "a metric that depends on the position")
  function_adapted = !is.null(entry[[paste0("adapt_", kind)]])
  if (function_adapted)
    known = c(known, paste0("adapt_", kind))
  if (is.list(entry[[kind]]) && (entry[[kind]]$type %in% metric_moves))
    known = c(known, "hierarchical")
  extra = setdiff(names(entry), known)
  if (w$smc && ("exchange" %in% extra) && !any(vapply(w$factors, function(f) is.list(f) && any(grepl("normaliser", names(f))), logical(1))))
    stop("write_algorithm: in SMC() an exchange move changes the parameters of a distribution whose normalising constant is not known, so the weights of the particles would be wrong, and the run would stop.", call. = FALSE)
  if (any(names(special) %in% extra))
    not_described(paste("it uses", special[[intersect(names(special), extra)[1]]]))
  if (length(extra) > 0)
    not_described(paste("it has the setting", extra[1]))
  # (one adaptor, or several of them: adapt = [a, b])
  adaptors = entry[[paste0(prefix, "_adaptors")]]
  if (!is.null(entry[[paste0(prefix, "_adaptor")]]))
    adaptors = list(list(adaptor = entry[[paste0(prefix, "_adaptor")]], until = entry[[paste0(prefix, "_adaptor_until")]]))
  if (function_adapted)
    adaptors = list()
  if (w$smc)
    for (item in adaptors)
      if (kernel || !(item$adaptor$type %in% own_adaptors))
        not_described(paste0("it adapts along each particle's own chain, by ", item$adaptor$type))
  if (!is.null(entry$m_elements))
    return(describe_element_move(entry, w))

  document = w$document
  unadjusted = kind == "unadjusted_proposal"
  rule = acceptance_rule(entry)
  node = entry[[kind]]
  m = new.env()
  m$type = if (is.list(node)) node$type else "function"
  m$barker = rule$barker
  m$independent = kind == "imh_proposal"
  m$entry = entry
  # (what else the lowering may put with a proposal)
  more = if (is.list(node)) setdiff(names(node), c("type", "variables", "parameters")) else character(0)
  more = setdiff(more, c("active_indicator", "active_dimension", if (identical(node$type, "choose")) c("components", "component_smc_adaptors", "cost", "change")))
  if (length(more) > 0)
    not_described(paste("its proposal has the setting", more[1]))
  if (kernel && any(c("multiple_try", "delayed_rejection", "screen", "exchange", "annealed", "averaged") %in% names(entry)))
    not_described("a kernel has no acceptance step")
  if ((length(entry$transform) > 0) && any(c("multiple_try", "delayed_rejection") %in% names(entry)))
    not_described("its acceptance step is on a transformed scale")
  m$unadjusted = unadjusted
  check_written_adaptors(m$type, adaptors, entry$smc_adaptor)
  m$kind = kind
  m$gradient_of = if (is.null(entry$screen_gradient)) NULL else "G"
  # (a metric that depends on the position: there is no matrix C to adapt, and the engine refuses that. gaussian(c) sets the scale of langevin)
  langevin = identical(m$type, "langevin")
  local = !is.null(entry$hierarchical) || (langevin && isTRUE(node$parameters$expanded_mean)) || (is.list(node) && identical(node$parameters$metric, "hessian"))
  m$no_matrix = local && langevin
  if (local)
  {
    used = vapply(adaptors, function(i) i$adaptor$type, character(1))
    if (!all(used %in% c("score_fit", "scale", "spsa", "dual_averaging", if (langevin) "control_variate")) || !all(smc_adaptation_types(entry$smc_adaptor) %in% c("score_fit", "esjd", "pretune", if (langevin) "gaussian")))
      stop("write_algorithm: the metric of this move depends on the position, so it has no covariance matrix to adapt, and the run would stop.", call. = FALSE)
  }
  from_smc = smc_adaptation_types(entry$smc_adaptor)
  # (esjd and pretune give each particle a value in place of the setting, or that multiplies it)
  m$adapted = if ("score_fit" %in% from_smc) "score_fit" else if (any(from_smc %in% c("gaussian", "low_rank"))) "the particles" else if (length(from_smc) > 0) NULL else if (length(adaptors) > 0) adaptors[[1]]$adaptor$type
  # (its settings are multiplied or replaced, and those of the proposal stay)
  if (identical(m$adapted, "spsa"))
    m$adapted = NULL
  drawn = if (is.list(node)) NULL else prior_proposal_variable(entry, kind)
  block = if (is.list(node)) variable_names(node$variables) else if (!is.null(drawn)) drawn else character(0)
  body = character(0)
  add = function(x) body <<- c(body, x)

  if (length(block) == 0)
  {
    m$x = "\\theta"
    m$target = w$pi
    title = "all or some of the parameters"
    add(document$paragraph("Here $\\theta$ stands for all the parameters. The function changes some of them; the others keep their values."))
  }
  else
  {
    symbols = vapply(block, function(v) symbol_of(v, w), character(1))
    m$x = if (length(block) == 1) symbols[[1]] else "u"
    m$target = w$pi
    title = paste0("$", paste(symbols, collapse = "$, $"), "$")
    if (length(block) > 1)
      add(document$paragraph(paste0("The variables move together, as the vector $u = \\left(", paste(symbols, collapse = ", "), "\\right)$ of all their elements.")))
  }
  if (!is.null(entry$subspace))
  {
    m$subspace = subspace_block(entry, node, w)
    m$x = m$subspace$x
    title = m$subspace$title
    add(document$paragraph(m$subspace$text))
  }
  m$own = m$x
  climbs = unadjusted && is.list(node) && (node$type %in% c(optimiser_moves, "robbins_monro"))
  if (climbs)
    m$target = "\\ell"
  if (length(entry$transform) > 0)
  {
    transforms = entry$transform
    moved = vapply(transforms, function(t) t$variable, character(1))
    if (!all(moved %in% block))
      not_described("its transform covers other variables")
    z = if (length(block) == 1) "z" else if (length(transforms) == 1) "\\zeta" else paste0("\\zeta_{", seq_along(transforms), "}")
    lines = vapply(seq_along(transforms), function(k) transform_tex(transforms[[k]], symbol_of(moved[k], w), z[k]), character(1))
    whole = m$x
    rest = setdiff(block, moved)
    add(document$paragraph(paste0("The move is made on a transformed scale (", transform_manner(transforms), "):")))
    if ((length(block) > 1))
    {
      parts = vapply(block, function(v) if (v %in% moved) z[match(v, moved)] else symbol_of(v, w), character(1))
      lines = c(lines, paste0("z &= \\left(", paste(parts, collapse = ", "), "\\right)"))
    }
    # (an optimiser climbs the same function on either scale, so no Jacobian)
    add(document$display(c(lines, if (climbs) paste0("\\tilde{\\ell}\\left(z\\right) &= \\ell\\left(", whole, "\\right)")
                                  else paste0(w$pi_tilde, "\\left(z\\right) &= ", w$pi, "\\left(", whole, "\\right) \\left|\\det \\frac{\\partial ", whole, "}{\\partial z}\\right|"))))
    for (item in transforms) # (engine.md TL)
      if (!is.null(item$limits))
        add(document$paragraph(moving_limits_text(item, symbol_of(item$variable, w), block, w)))
    m$x = "z"
    m$target = if (climbs) "\\tilde{\\ell}" else w$pi_tilde
  }
  m$y = paste0(m$x, "'")
  m$scalar = FALSE
  active = if (is.list(node)) active_note(node, m, w, length(adaptors) > 0 || !is.null(entry$smc_adaptor))
  if (!is.null(active))
    add(document$paragraph(active))

  # the proposal
  if (is.list(node) && identical(node$type, "choose"))
    return(c(list(title = title, name = "choose"), body = list(c(body, describe_choice(node, entry, kind, prefix, m, w, rule, coins, kernel)))))
  if (is.list(node))
  {
    a = bound_arguments(node, kind, w$constants)
    template = if (kind == "imh_proposal") independent_templates[[a$name]] else if (climbs) optimiser_templates[[a$name]] else if (!is.null(entry$hierarchical)) metric_templates[[a$name]] else proposal_templates[[a$name]]
    if (is.null(template) && !(climbs && (a$name == "robbins_monro")))
      not_described(paste("it is the move or proposal", a$name))
    m$type = a$name
    p = if (climbs && (a$name == "robbins_monro")) root_template(a, m, w, entry$robbins_monro_h) else if (!is.null(m$subspace)) subspace_proposal(a, m, w, template) else template(a, m, w)
    if (kind == "imh_proposal")
      p$ratio = "independent"
    unused_arguments(a)
  }
  else if (!is.null(drawn))
  {
    m$type = "prior"
    p = prior_proposal_template(m, w)
  }
  else
  {
    simulate = entry[[paste0("simulate_", kind)]]
    evaluate = entry[[paste0("evaluate_log_", kind)]]
    if (is.null(simulate))
      not_described("its proposal is not recognised")
    given = if (kind == "imh_proposal") "" else paste0(" \\mid ", m$x)
    p = list(lines = paste0(m$y, " &\\sim q\\left(\\cdot", given, "\\right)"), where = character(0),
             text = paste0("A draw from $q$ is made by ", function_text(simulate, w), if (is.null(evaluate)) "." else paste0(", and $\\log q$ is the value of ", function_text(evaluate, w), "."),
                           if (kind == "m_proposal") " The proposal is taken to be symmetric, $q\\left(\\theta' \\mid \\theta\\right) = q\\left(\\theta \\mid \\theta'\\right)$; this is not checked." else ""),
             ratio = switch(kind, m_proposal = "symmetric", imh_proposal = "independent", "density"))
  }
  adaptations = lapply(adaptors, function(item)
  {
    extra = setdiff(names(item), c("adaptor", "until"))
    if (length(extra) > 0)
      not_described(paste("its adaptation has the setting", extra[1]))
    move_adaptation(item$adaptor, item$until, m, w)
  })
  if (function_adapted)
    adaptations = list(function_adaptation(entry, prefix, kind, m, w))
  from_particles = if (is.null(entry$smc_adaptor)) NULL else smc_adaptation(entry$smc_adaptor, m, w)

  if (climbs)
  {
    add(document$paragraph(if (m$type == "robbins_monro") paste0("This move looks for a zero of a function $h$, in $", m$x, "$, with the other parameters at their current values. It does not sample.") else climbed_text(entry, m, w)))
    add(document$paragraph("At iteration $n$:"))
    add(document$display(p$lines))
    if (length(p$where) > 0)
      add(document$items(p$where))
    add(unlist(lapply(p$text, document$paragraph)))
    if (!is.null(p$formula))
      add(document$display(p$formula))
    add(unlist(lapply(p$after, document$paragraph)))
    add(document$paragraph(paste0("The new value of $", m$x, "$ is $", m$y, "$.")))
    return(list(title = title, name = m$type, body = body, searches = any(grepl("t_{n}", p$lines, fixed = TRUE))))
  }
  add(document$paragraph(if (is.null(p$head)) "Proposal:" else p$head))
  add(document$display(p$lines))
  if (length(p$where) > 0)
    add(document$items(p$where))
  for (text in p$text)
    add(document$paragraph(text))
  if (!is.null(p$steps_head))
    add(document$paragraph(p$steps_head))
  if (length(p$steps) > 0)
    add(document$steps(as.list(p$steps)))
  if (!is.null(p$steps_end))
    add(document$paragraph(p$steps_end))

  symmetric = (p$ratio == "symmetric") && (length(entry$transform) == 0)
  if (kernel)
  {
    if (!(p$ratio %in% c("symmetric", "density")))
      not_described(paste("the density of", m$type, "is not written out"))
    if (m$type %in% c("langevin", "barker"))
      for (text in factors_sentence(entry, prefix, w, "the gradient"))
        add(document$paragraph(text))
    add(from_particles)
    return(list(title = title, name = if (is.list(node) || !is.null(drawn)) m$type else "a proposal written in the file", body = body, symmetric = symmetric))
  }

  pi_ratio = paste0("\\frac{", m$target, bracketed(m$y), "}{", m$target, bracketed(m$x), "}")
  if (unadjusted)
  {
    if (!(p$ratio %in% c("symmetric", "density", "dynamics")))
      not_described(paste("the unadjusted form of", m$type, "is not written out"))
    add(document$paragraph(if (p$ratio == "dynamics") paste0("There is no acceptance step, so $", w$pi, "$ is left invariant only approximately.") else paste0("The proposal is always taken: $", m$x, " \\leftarrow ", m$y, "$, with no acceptance step, so $", w$pi, "$ is left invariant only approximately, if at all.")))
    sentences = if (m$type %in% c("langevin", "barker", "hmc", "discrete_langevin", thermostats)) factors_sentence(entry, prefix, w, "the gradient") else character(0)
  }
  else
  {
    own_step = !is.null(entry$annealed) || !is.null(entry$averaged) || !is.null(entry$exchange) || !is.null(entry$multiple_try) || !is.null(entry$delayed_rejection) || !is.null(entry$screen)
    if (own_step && (!(p$ratio %in% c("symmetric", "density", "independent")) || ((length(p$steps) > 0))))
      not_described(paste("this acceptance step with", m$type))
    if (!is.null(entry$screen) && any(c("multiple_try", "delayed_rejection", "annealed", "averaged") %in% names(entry)))
      stop("write_algorithm: this move makes its new point in a step of its own, so no screen can come before it, and the run would stop.", call. = FALSE)
    if (!is.null(entry$annealed))
      add(annealed_text(entry, m, w, p$ratio, rule))
    else if (!is.null(entry$averaged))
      add(averaged_text(entry, m, w, p$ratio, rule, coins))
    else if (!is.null(entry$exchange))
      add(exchange_text(entry, m, w, p$ratio, rule, coins, prefix))
    else if (!is.null(entry$multiple_try))
      add(multiple_try_text(entry$multiple_try, m, w, (p$ratio == "symmetric") && !isTRUE(entry$multiple_try$asymmetric)))
    else if (!is.null(entry$delayed_rejection))
      add(delayed_rejection_text(entry$delayed_rejection, m, w, adaptors))
    else if (!is.null(entry$screen))
      add(screen_text(entry, prefix, m, w, p$ratio, rule))
    else if (p$ratio != "none")
    {
      q = function(to, from) paste0("q", bracketed(paste0(to, if (p$ratio == "independent") "" else paste0(" \\mid ", from))))
      ratio = if (p$ratio == "symmetric") pi_ratio
              else if (p$ratio %in% c("density", "independent")) paste0("\\frac{", m$target, bracketed(m$y), " \\, ", q(m$x, m$y), "}{", m$target, bracketed(m$x), " \\, ", q(m$y, m$x), "}")
              else p$ratio
      add(document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")))
      add(document$display(c(paste0("R &= ", ratio), if (length(coins) == 0) paste0("\\alpha &= ", rule$tex))))
      moved = if (is.null(p$moved)) c(m$x, m$y) else paste0(p$moved, c("", "'"))
      if (length(coins) > 0)
        add(coin_decision(coins, moved[1], moved[2], entry, w))
      add(document$paragraph(paste0(if (length(coins) > 0) "" else paste0("With probability $\\alpha$, $", moved[1], " \\leftarrow ", moved[2], "$; otherwise $", moved[1], "$ keeps its value."),
                                    if (p$ratio == "density" && !grepl("q\\\\left", paste(p$text, collapse = "")))
                                      paste0(" $q\\left(", m$y, " \\mid ", m$x, "\\right)$ is the density of the proposal above.")
                                    else if (p$ratio == "independent") paste0(" $q\\left(", m$y, "\\right)$ is the density of the proposal", if (is.list(node)) " above." else ".") else "")))
    }
    sentences = factors_sentence(entry, prefix, w, if (!is.null(p$reads)) p$reads else if (p$ratio == "none") "$H$" else if (own_step) "the acceptance probabilities" else "$R$")
    if (!is.null(entry$annealed) || !is.null(entry$averaged))
      sentences = latent_factor_notes(entry, prefix, m, w)
    if (!is.null(entry$multiple_try))
      sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.", "Each point drawn has a new one, and the current point keeps its own.", sentences, fixed = TRUE)
    if ((m$type == "nuts") && (length(adaptations) > 0) && !any(grepl("the average", unlist(lapply(adaptations, function(x) c(x$text, x$where, x$lines))), fixed = TRUE)))
      sentences = c(sentences, paste0("In the adaptation below $\\alpha_{n}$ is the average, over ", nuts_states(m), ", of $\\min\\left\\{1, \\exp\\left(H\\left(x_{0}, r_{0}\\right) - H\\left(x, r\\right)\\right)\\right\\}$."))
    if ((!is.null(entry$screen) || (length(coins) > 0)) && (length(adaptations) > 0))
      sentences = c(sentences, "In the adaptation below $\\alpha_{n}$ is 1 if the proposal was accepted and 0 if not.")
  }
  if (unadjusted)
    sentences = sub("The estimate at the current point is kept, not made again, until a proposal is accepted.", "One is made at each new point, and kept until the point changes.", sentences, fixed = TRUE)
  sentences = c(sentences, several_proposals_note(entry, kind, w))
  if (any(grepl("nabla", p$lines, fixed = TRUE)))
    sentences = c(constant_gradient_note(entry, prefix, m, w), sentences)
  if (!is.null(m$gradient_of))
    sentences = c(paste0("$", m$gradient_of, "$ is the product of ", factor_list(as.integer(entry$screen_gradient), w), if (w$smc) screen_powers(as.integer(entry$screen_gradient), w) else "", ": the proposal uses the gradient of these factors only."), sentences)
  for (text in c(p$after, sentences))
    add(document$paragraph(text))
  if (length(adaptations) > 1)
    add(document$paragraph(paste0("The move has ", length(adaptations), " adaptations. After each use of the move they are made in this order.")))
  for (adaptation in adaptations)
    add(adaptation_text(adaptation, document))
  # (MCMCAdaptor::adapt_unless_stopped() with ProposalKernel::turned_back())
  if ((m$type == "hug") && any(vapply(adaptors, function(i) i$adaptor$type, character(1)) %in% c("dual_averaging", "scale", "scaled_am")))
  {
    hessian = identical(node$parameters$metric, "hessian")
    cosine = function(before, here, at) { S = if (hessian) paste0("\\Sigma\\left(", at, "\\right)") else "C"; paste0("\\frac{", before, "^{\\top} ", S, " \\, ", here, "}{\\sqrt{", before, "^{\\top} ", S, " \\, ", before, " \\; ", here, "^{\\top} ", S, " \\, ", here, "}}") }
    single = grepl("$B$, the number of bounces: $1$", paste(p$where, collapse = " "), fixed = TRUE)
    add(document$paragraph("In the adaptation $\\alpha_{n}$ is taken to be 0 if the trajectory went too far round the contour of the target between its bounces, which is when"))
    add(document$display(if (single) paste0(cosine("g_{0}", "g_{1}", "\\bar{x}_{1}"), " &< \\frac{1}{\\sqrt{2}}, \\quad g_{0} = \\nabla \\log ", m$target, "\\left(x_{0}\\right)")
                         else paste0("\\frac{1}{B - 1} \\sum_{l = 2}^{B} ", cosine("g_{l - 1}", "g_{l}", "\\bar{x}_{l}"), " &< 0")))
    add(document$paragraph(paste0("(The terms are cosines of angles between gradients, taken as 1 where a gradient is 0: ", if (single) "the angle is more than half a right angle, half way round." else "the angle is more than a right angle on average.", ") Such a trajectory comes back towards its start if it goes on, although it may be accepted. The move itself is as described above.")))
  }
  add(from_particles)
  list(title = title, name = if (!is.null(m$subspace)) m$subspace$name else if (is.list(node) || !is.null(drawn)) m$type else "a proposal written in the file", body = body)
}

adaptation_text <- function(adaptation, document)
  c(document$paragraph(if (!is.null(adaptation$head)) paste0("Adaptation, by ", document$code(adaptation$name), ": ", adaptation$head)
                       else paste0("Adaptation, by ", if (isTRUE(adaptation$plain)) adaptation$name else document$code(adaptation$name), ", after each use of the move ($n = 1, 2, \\ldots$ counts them", if (isTRUE(adaptation$always)) "" else ", and $\\alpha_{n}$ is the acceptance probability at the $n$th", "):")),
    document$display(adaptation$lines), if (length(adaptation$where) > 0) document$items(adaptation$where), unlist(lapply(adaptation$text, document$paragraph)))

# moves on single elements, in turn
describe_element_move <- function(entry, w)
{
  document = w$document
  e = entry$m_elements
  known = c("variable", "type", "rows", "columns", "scales", "values", "adapt", "adapt_until", "active_indicator", "active_dimension", if (w$smc) "smc_adapt",
            if (identical(e$type, "gibbs")) "free_labels", if (identical(e$type, "locally_balanced")) c("balance", "free_labels"))
  extra = setdiff(names(e), known)
  if (length(extra) > 0)
    not_described(paste("its elements have the setting", extra[1]))
  rule = acceptance_rule(entry)
  symbol = symbol_of(e$variable, w)
  rows = e$rows + 1
  columns = e$columns + 1
  consecutive = function(v) (length(v) == 1) || all(diff(v) == 1)
  if (all(columns == 1))
  {
    which = if ((length(rows) > 2) && consecutive(rows)) paste0("j = ", rows[1], ", \\ldots, ", rows[length(rows)])
            else if (length(rows) <= w$max_values) paste0("j = ", paste(rows, collapse = ", "))
            else paste0("j = ", rows[1], ", ", rows[2], ", ", rows[3], ", \\ldots, ", rows[length(rows)])
    x = paste0(symbol, "_{j}")
    label = "j"
  }
  else
  {
    if (length(rows) > w$max_values)
      which = paste0("\\left(i, j\\right) = \\left(", rows[1], ", ", columns[1], "\\right), \\left(", rows[2], ", ", columns[2], "\\right), \\ldots, \\left(", rows[length(rows)], ", ", columns[length(rows)], "\\right)")
    else
      which = paste0("\\left(i, j\\right) = ", paste0("\\left(", rows, ", ", columns, "\\right)", collapse = ", "))
    x = paste0(symbol, "_{i, j}")
    label = "i, j"
  }
  # (a variable with a single element has no index in the file)
  if ((length(rows) == 1) && (rows == 1) && all(columns == 1))
  {
    x = symbol
    which = NULL
  }
  y = paste0(x, "'")
  body = if (e$type == "locally_balanced") character(0) else document$paragraph(if (is.null(which)) paste0("The move is on $", x, "$, a single number.")
                            else paste0("The elements are moved one at a time, in the order $", which, "$, each given the latest values of the others",
                                        if ((all(columns == 1) && consecutive(rows)) || (length(rows) <= w$max_values)) "." else paste0(" (", length(rows), " elements, in the order of the file's loops).")))
  if (!is.null(e$active_indicator))
  {
    body = c(body, document$paragraph(paste0("An element that is not in the model is passed over: the move is made only for the ", if (e$active_dimension == 0) "elements" else "columns", " up to $", symbol_of(e$active_indicator, w), "$",
                                             if (any(columns > 1) && (e$active_dimension == 0)) " (in the first index)" else "", ".")))
  }
  gibbs_family = c(gibbs_normal = "normal", gibbs_gamma = "gamma", gibbs_invgamma = "inverse gamma", gibbs_beta = "beta")
  if ((e$type == "gibbs") || (e$type %in% names(gibbs_family)))
    exact_factors(entry, "m", w, "gibbs draws from the exact conditional distribution")
  adapted = !is.null(e$adapt) || !is.null(e$smc_adapt)
  reads = "$R$"
  if (e$type %in% c("norm_rw", "unif_rw", "flip"))
  {
    scales = e$scales
    one = length(unique(scales)) == 1
    h = if (one && !adapted) "h" else paste0("h_{", label, "}")
    lines = switch(e$type,
                   norm_rw = paste0(y, " &\\sim ", normal_tex(x, paste0(h, "^{2}"))),
                   unif_rw = paste0(y, " &\\sim \\mathcal{U}", bracketed(paste0(x, " - ", h, ", ", x, " + ", h))),
                   flip = paste0(y, " &= 1 - ", x))
    body = c(body, document$paragraph(if (is.null(which)) "Proposal:" else "Proposal for one element:"), document$display(lines),
             if (e$type != "flip") document$items(where_item(h, if (one) scales[1] else scales, w, if (adapted) "at the start")),
             document$paragraph(paste0("Acceptance", if (nzchar(rule$name)) paste0(", by ", rule$name) else "", ":")),
             document$display(c(paste0("R &= \\frac{", w$pi, "\\left(", y, "\\right)}{", w$pi, "\\left(", x, "\\right)}"), paste0("\\alpha &= ", rule$tex))),
             document$paragraph(paste0("With probability $\\alpha$, $", x, " \\leftarrow ", y, "$; otherwise $", x, "$ keeps its value.")))
  }
  else if (e$type %in% c("gibbs", "locally_balanced"))
  {
    values = e$values
    set = if (length(values) <= w$max_values) paste(vapply(values, number_tex, character(1)), collapse = ", ")
          else if (consecutive(values)) paste0(number_tex(values[1]), ", \\ldots, ", number_tex(values[length(values)]))
          else not_described("its element has many possible values")
    reads = if (e$type == "gibbs") "these probabilities" else "$g$"
    if (e$type == "locally_balanced")
      body = c(body, locally_balanced_text(e, x, which, rule, set, w))
    else
    body = c(body, document$paragraph(paste0(if (is.null(which)) "It" else "Each element", " is drawn from its full conditional distribution:")),
             document$display(paste0("\\Pr\\left(", x, " = v \\mid \\text{the other parameters}\\right) &= \\frac{", w$pi, "\\left(", x, " = v\\right)}{\\sum_{v'} ", w$pi, "\\left(", x, " = v'\\right)}, && v \\in \\left\\{", set, "\\right\\}")),
             if (isTRUE(e$free_labels)) document$paragraph("The labels that no other element has all give the same density, because the target is not changed by renaming them. So the density is found for one of them only, and used for each: the draw is the same, and takes less time."))
  }
  else if (e$type %in% names(gibbs_family))
  {
    body = c(body, document$paragraph(paste0(if (is.null(which)) "It" else "Each element", " is drawn from its full conditional distribution, which is ", gibbs_family[[e$type]],
                                             "; its two parameters are found from three or more values of the log density:")),
             document$display(paste0(y, " &\\sim ", w$pi, "\\left(\\cdot \\mid \\text{the other parameters}\\right)")),
             document$paragraph(paste0("The draw is then accepted or rejected, as a proposal of that distribution whatever the current value. For an exact full conditional the ratio $R$ is 1, up to rounding",
                                       if (rule$barker) paste0(", and the draw is accepted with probability $", rule$tex, "$.") else ", so the draw is accepted.")))
  }
  else
    not_described(paste("it moves elements by", e$type))
  for (text in factors_sentence(entry, "m", w, reads))
    body = c(body, document$paragraph(text))
  if (!is.null(e$smc_adapt))
    body = c(body, smc_element_adaptation(e$smc_adapt, h, x, w), if (!is.null(e$active_indicator)) document$paragraph("An element that is not in the model of a particle counts there with the value that it keeps."))
  if (!is.null(e$adapt))
  {
    # (elements have the default target of componentwise moves)
    a = bound_arguments(e$adapt, "mcmc_adaptor", w$constants, "componentwise_rw", rule$barker)
    if (a$name != "scale")
      not_described(paste("its elements are adapted by", a$name))
    m = list(type = "elements")
    g = adaptation_gain(a, w)
    out = join(list(lines = g$line), adaptation_scale(a, m, w, h), list(where = g$where, text = c(if (!is.null(which)) "Each element has its own step, adapted from its own acceptance probabilities.",
                                                                                                 adaptation_averages(a, paste0("$\\log ", h, "$")))))
    unused_arguments(a)
    out$text = c(out$text, until_sentence(e$adapt_until, w, "elements"))
    out$name = a$name
    body = c(body, adaptation_text(out, document))
  }
  list(title = paste0("$", if (is.null(which)) symbol else x, "$"), name = e$type, body = body)
}

# a block of variables: its symbol, or (a, b) for several
variables_tex <- function(block, w)
{
  symbols = vapply(variable_names(block), symbol_of, character(1), w = w)
  if (length(symbols) == 1) symbols[[1]] else bracketed(paste(symbols, collapse = ", "))
}

symbol_of <- function(name, w)
  if (name %in% names(w$symbols)) w$symbols[[name]] else default_symbol(name, FALSE)

# --- MCMC() ----------------------------------------------------------------------------

# the parts of a recipe that are the model, or notes of the compilation, and say
# nothing about how MCMC() runs
recipe_parts_not_algorithm <- c("prior_supports", "likelihood_supports", "record_adaptation", "padded_variables", "padded_indicators", "jump_paths", "conditional_own", "ilike_rich_factors", "ilike_kept_undrawn", "ilike_section_keys", "ilike_section_methods", 
  "data", "data_override", "factor", "mfds", "laplace", "constants", "declared_constants", "compiled_constants", "cpp_constants", "outer_constants", "source", "declarations", "factor_names", "power_is_a_variable", "fixed_sizes", "loop_sizes", "flat_priors", "intrinsic_priors", "variable_supports",
  "constant_types", "language", "uses_r_functions", "draws_in_r", "cpp_draws_in_r", "algorithms", "transition_model", "model_variables", "unknown_changes", "moved_on_scale", "write_factor_output", "check_factor_index",
  "number_of_threads", "show_progress", "progress_counts_iterations", "stored_variables", "ilike_bernoulli_factory_allowed", "ilike_surrogates_allowed", "ilike_pass_variables", "ilike_fit_along_chain",
  "ilike_refresh_by_default", "reparameterisation", "active_subspace", "force_rich_generations", "store_variables", "track_best_variable", "held_values", "mixture_gaussian", "in_place_moves", "integrations", "imports", "file", "parallel", "ode_setter", "ode_solver")

# what the descriptions of all the algorithms read
prepare_description <- function(run, w)
{
  recipe = run$recipe
  w$recipe = recipe
  w$weighting = run$weighting
  w$constants = run$constants
  w$factors = recipe$factor
  w$factor_names = recipe$factor_names
  if (length(w$factor_names) < length(w$factors))
    w$factor_names = c(w$factor_names, paste0("factor_", seq_along(w$factors)))[seq_along(w$factors)]
  is_surrogate = vapply(w$factors, function(f) !is.null(f$surrogate), logical(1))
  w$target_factors = which(!is_surrogate)
  if (length(w$target_factors) == 0)
    stop("write_algorithm: the recipe has no model (no prior and no likelihood): give the model's file too, e.g. c(\"model.ilike\", \"algorithm.ilike\").", call. = FALSE)
  w$estimated_factors = which(vapply(w$factors, factor_is_estimated, logical(1)))
  w$add_missing = function(what, reason) w$missing = c(w$missing, list(list(source = what, reason = reason)))
  # (those that a move screens with are written there; the others are listed at the end)
  w$surrogates = which(is_surrogate)
  w$surrogates_written = integer(0)
  w$unused = character(0)
}

# the factors f_k(X) multiplied together
factor_product <- function(numbers, w)
  paste(vapply(numbers, function(k) paste0(factor_symbol(w$factor_names[k]), "\\left(X\\right)"), character(1)), collapse = " \\, ")
factor_items <- function(w)
  c(w$document$items(vapply(w$target_factors, function(k) paste0("$", factor_symbol(w$factor_names[k]), "$: ", describe_factor(k, w)), character(1))), reparameterised_note(w), stored_note(w), padded_note(w), ode_note(w))
# how the model's differential equations are solved
ode_note <- function(w)
{
  if (is.null(w$recipe$ode_setter))
    return(character(0))
  s = ode_solver_settings(w$recipe[["ode_solver"]], w$constants)
  number = function(v) paste0("$", number_tex(v), "$")
  # what the two methods that choose their steps share: their error, and the steps' lengths
  adaptive = function(error, power)
    paste0(error, " and is accepted if $r = \\max_{i} \\left|e_{i}\\right| / \\left(",
           number_tex(s$absolute_tolerance), " + ", number_tex(s$tolerance), " \\max\\left(\\left|y_{i}\\right|, \\left|y^{+}_{i}\\right|\\right)\\right) \\leq 1$. ",
           "The next step tried has length $h \\min\\left(5, \\max\\left(0.2, 0.9 r^{-1/", power, "}\\right)\\right)$, or, after a step cut to end at one of the times, the length before the cut if that is longer. ",
           "The first has length $0.01 \\max\\left(\\max_{i} \\left|y_{i}\\right| / s_{i}, 1\\right) / \\max_{i} \\left(\\left|f_{i}\\right| / s_{i}\\right)$, with $f$ the rate of change at the initial state $y$ and $s_{i} = ",
           number_tex(s$absolute_tolerance), " + ", number_tex(s$tolerance), " \\left|y_{i}\\right|$, and ends by the first time. Where more than ", number(s$max_steps),
           " steps are tried, or the solution is not finite, the density is 0. Gradients are the exact derivatives of the computed solutions, with the lengths of the steps held fixed.")
  w$document$paragraph(if (s$name == "rk4")
    paste0("The differential equations of the model are solved by the classical fourth-order Runge-Kutta method, with ", number(s$steps),
           " steps of equal length between each two of the times. Gradients are the exact derivatives of these computed solutions.")
  else if (s$name == "implicit")
    paste0("The differential equations of the model, $dy / dt = f\\left(t, y\\right)$, are solved by Hairer and Wanner's singly diagonally implicit Runge-Kutta method of order 4 (SDIRK4, for stiff equations), whose steps end at each of the times. ",
           "The points $w$ of its stages are solutions of $w = w_{0} + \\tfrac{h}{4} f\\left(t', w\\right)$, with $w_{0}$ known from the stages before, found by Newton's method with the matrix $M = \\mathbf{I} - \\tfrac{h}{4} J$, $J$ the derivatives of $f$ in $y$ at the start of the step, or at the current $w$ where this converges slowly. ",
           "Where Newton's method does not converge the step is tried again with a quarter of its length. ",
           adaptive("A step of length $h$ from $y$ to $y^{+}$ has the estimated error $e = M^{-1} d$, with the $M$ of the start of the step and $d$ the difference from the method's solution of order 3,", "4"))
  else
    paste0("The differential equations of the model are solved by the Runge-Kutta method of Dormand and Prince, of order 5, whose steps end at each of the times. ",
           adaptive("A step of length $h$ from $y$ to $y^{+}$ has the estimated error $e$, the difference from the method's solution of order 4,", "5")))
}
fixed_items <- function(run, w)
  if (length(run$fixed) == 0) character(0) else
    c(w$document$paragraph("These are held at fixed values:"),
      w$document$items(vapply(names(run$fixed), function(n) paste0("$", symbol_of(n, w), "$ (", w$document$code(n), "): ", fixed_value(run$fixed[[n]], w)), character(1))))
notation_sentence <- function(w)
  w$document$paragraph(paste0("Below, $", w$pi, "$ of only some of the parameters is $", w$pi, "\\left(X\\right)$ as a function of them, the others being at their current values; $x'$ is a proposed value of $x$; and $\\mathbf{I}$ is an identity matrix (1 for a single number)."))
seed_item <- function(run)
  if (isTRUE(run$seed_elsewhere)) NULL else if (is.null(run$seed)) "Seed of the random numbers: none given, so each run differs" else paste0("Seed of the random numbers: $", number_tex(run$seed), "$")
default_mark <- function(argument, w) if (argument %in% w$given) "" else " (default)"

move_kinds = c("mh_proposal", "imh_proposal", "m_proposal", "unadjusted_proposal")

# the moves of a recipe, in order (those it numbers in order_of_mcmc)
describe_moves <- function(recipe, order, w)
{
  position = c(0, 0, 0, 0)
  moves = list()
  for (k in seq_along(order))
  {
    kind = move_kinds[order[k]]
    position[order[k]] = position[order[k]] + 1
    moves[[k]] = try_move(recipe[[kind]][[position[order[k]]]], kind, paste("move", k), w)
  }
  moves
}
try_move <- function(entry, kind, label, w, kernel = FALSE)
{
  functions = w$functions_used
  tryCatch(describe_move(entry, kind, w, kernel), ilike_not_described = function(e)
  {
    w$functions_used = functions
    node = entry[[kind]]
    what = if (is.list(node)) gsub(";", ", ", paste0(node$type, "(", node$variables, ")"), fixed = TRUE) else ""
    w$add_missing(paste0(label, if (nzchar(what)) paste0(", ", what) else ""), conditionMessage(e))
    list(title = "not described", name = NULL, symmetric = FALSE,
         body = w$document$paragraph(paste0("This ", if (kernel) "kernel" else "move", " is not written out: ", if (w$latex) escape_latex(conditionMessage(e)) else conditionMessage(e), ".")))
  })
}
# (of: which sampler they are moves of, when it is not the algorithm's own)
move_sections <- function(moves, w, skipped = integer(0), of = "")
{
  out = character(0)
  for (k in seq_along(moves))
    out = c(out, w$document$heading(paste0("Move ", k, of, ": ", moves[[k]]$title, move_name(moves[[k]], w), if (k %in% skipped) " (used only inside other moves)" else "")), moves[[k]]$body)
  out
}
move_name <- function(move, w)
  if (is.null(move$name)) "" else paste0(", ", if (grepl(" ", move$name)) move$name else w$document$code(move$name))

# the steps of one iteration of the moves
sweep_steps <- function(number_of_moves, in_sweep, weights)
{
  if (number_of_moves == 1)
    return(list("Make move 1."))
  if (is.null(weights$func))
    return(lapply(in_sweep, function(k) paste0("Make move ", k, ".")))
  weights = recipe_function_numbers(weights$func)
  random_sweep(number_of_moves, weights)
}
random_sweep <- function(number_of_moves, weights)
{
  list(paste0("Draw one move at random, move $k$ with probability $p_{k}$, and make it. Here $\\left(p_{1}, \\ldots, p_{", number_of_moves, "}\\right)$ is ",
              value_or_size(signif(weights / sum(weights), 6), Inf), "."))
}

# whatever is left in the recipe and its settings
list_what_is_left <- function(run, w, parts, settings, name)
{
  recipe = run$recipe
  # (in the file, but not part of the run: said, and not among what is missing)
  for (k in setdiff(w$surrogates, w$surrogates_written))
    w$unused = c(w$unused, paste0(w$document$code(w$factor_names[k]), ": it is a surrogate, not part of the target, and no move here uses it."))
  # (a section shared with SMC(): what importance sampling has no use for)
  if (name == "IS")
  {
    idle = intersect(names(recipe), c("waste_free_chains", "waste_free_chunk_size", "move_only_after_resampling", "ilike_pass_allowed", "initial_points"))
    unread = intersect(setdiff(unlist(lapply(recipe$method, names)), settings), c("smc_sequence", "enk_sequence", "adaptive_target", "adaptive_resampling"))
    said = setdiff(c(idle, unread), "ilike_pass_allowed")
    if (length(said) > 0)
      w$unused = c(w$unused, paste0("settings for SMC, which IS() does not use: ", paste(vapply(said, w$document$code, character(1)), collapse = ", "), "."))
    parts = c(parts, idle)
    settings = c(settings, unread)
  }
  if (all_constants_written(w))
    parts = c(parts, "unnormalised", "unnormalised_parameters", "unnormalised_engines")
  for (part in setdiff(names(recipe), c(parts, "method", "is_proposal", "unmoved_variables", recipe_parts_not_algorithm)))
    if (length(recipe[[part]]) > 0)
      w$add_missing(part, "this part of the prepared recipe is not known to write_algorithm()")
  for (setting in setdiff(unlist(lapply(recipe$method, names)), settings))
    w$add_missing(setting, paste0("this setting of the file is not known to write_algorithm() for ", name, "()"))
  if (length(run$algorithm_parameters) > 0)
    w$add_missing(paste(c("proposal parameters:", names(run$algorithm_parameters)), collapse = " "), "how the algorithm uses them is not written out")
}

describe_mcmc <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  missing = w$add_missing
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  defaulted = function(argument) default_mark(argument, w)

  add(document$heading("Target"))
  add(document$paragraph("Markov chain Monte Carlo is run on the distribution of the parameters $X$ whose density is proportional to"))
  add(document$display(paste0(w$pi, "\\left(X\\right) &\\propto ", target_product(w))))
  add(factor_items(w))
  add(fixed_items(run, w))
  add(unnormalised_note(run, w))
  add(notation_sentence(w))

  # the settings
  iterations = NULL
  converged = NULL
  stopping = bound_arguments(run$termination, "mcmc_termination", run$constants)
  if (stopping$name == "iterations")
    iterations = argument(stopping, "n")
  else if (stopping$name == "converged")
    converged = list(tolerance = argument(stopping, "gradient"), most = argument(stopping, "max_iterations"))
  else
    missing(paste("termination", stopping$name), "the rule for stopping is not written out")
  thin = recipe$mcmc_thin
  burn_in = recipe$mcmc_burn_in
  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Number of chains: ", number(run$number_of_chains), defaulted("number_of_chains"), if (run$number_of_chains > 1) ". They are independent." else ""),
    if (!is.null(converged)) paste0("Iterations of each chain: at most $N = ", number_tex(converged$most), "$. The chain ends before that when, for every optimiser move, the gradient it used has length below $", number_tex(converged$tolerance), "$ or its line search has stalled") else
    paste0("Iterations of each chain: ", if (is.null(iterations)) "$N$, set by a stopping rule (see \"Not described\")" else paste0("$N = ", number_tex(iterations), "$"),
           if (is.null(get_method(recipe, "mcmc_termination"))) " (default)" else ""),
    paste0("Burn-in: $B = ", number_tex(burn_in), "$", defaulted("burn_in")),
    paste0("Thinning: $T = ", number_tex(thin), "$", defaulted("thin")),
    seed_item(run))))

  # the moves, in the order of the iteration
  w$chains = run$number_of_chains
  order = recipe$order_of_mcmc
  if (length(order) == 0)
    stop("write_algorithm: the algorithm has no moves, so MCMC() cannot run it.", call. = FALSE)
  moves = describe_moves(recipe, order, w)
  skipped = if (is.null(recipe$kernel_only_moves)) integer(0) else recipe$kernel_only_moves + 1
  in_sweep = setdiff(seq_along(moves), skipped)

  start = if (is.null(w$start_text)) initial_step(run, w, missing) else w$start_text
  sweep = sweep_steps(length(moves), in_sweep, run$weights)
  w$recipe_sequence = "none"
  subspaces = tryCatch(subspace_plan(run, w), ilike_not_described = function(e) { missing("subspaces", conditionMessage(e)); NULL })
  store = paste0("If $n > B$ and $n - B$ is a multiple of $T$, store $X$.")
  if ((burn_in == 0) && (thin == 1))
    store = "Store $X$."
  add(document$heading("Algorithm"))
  add(document$paragraph(if (run$number_of_chains > 1) "For each chain:" else "The chain:"))
  add(document$steps(c(list(start), as.list(subspaces$start), list(c(list("For $n = 1, \\ldots, N$:"), sweep, list(store))))))
  unmoved = setdiff(recipe$unmoved_variables, names(run$fixed))
  if (length(unmoved) > 0)
    add(document$paragraph(paste0("No move changes $", paste(vapply(unmoved, symbol_of, character(1), w = w), collapse = "$, $"), "$: the starting value is kept.")))
  if (!is.null(iterations))
  {
    stored = max(0, (iterations - burn_in) %/% thin)
    add(document$paragraph(paste0("The result is the ", number(stored), " stored points of ", if (run$number_of_chains > 1) "each" else "the", " chain", if (stored == 0) " (nothing is stored: the run is too short)" else "",
                                  ", a sample whose distribution approximates $", w$pi, "$ when the moves below leave $", w$pi, "$ invariant.")))
  }

  add(subspaces$sections)
  add(move_sections(moves, w, skipped))

  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "subspaces", "subspace_points", "mcmc_thin", "mcmc_burn_in", "kernel_only_moves", if (!is.null(w$held)) c("ilike_held_annealing", "ilike_held_constant_power", "annealing_from")),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence"), "MCMC")
  # (a sequence of targets is kept in the recipe for both SMC and ensemble Kalman methods)
  if (is.null(w$held) && any(c("smc_sequence", "enk_sequence") %in% unlist(lapply(recipe$method, names))))
    missing("sequence", "a sequence of targets, for SMC; what MCMC() makes of it is not written out, and the target may differ from the one above")
  out
}

fixed_value <- function(value, w)
  if (is.numeric(value)) value_or_size(value, w$max_values) else "given"

describe_factor <- function(k, w)
{
  f = w$factors[[k]]
  missing = function(reason) w$missing = c(w$missing, list(list(source = paste("factor", w$factor_names[k]), reason = reason)))
  exact = function(value, what)
  {
    name = function_name_of(value)
    if (is.null(name) || startsWith(name, "ilike_"))
      return(paste0(what, ", given by the statements of the model"))
    paste0(what, ", with $\\log ", factor_symbol(w$factor_names[k]), "$ equal to the value of ", function_text(value, w))
  }
  if (!is.null(f$unnormalised_gradient))
    return(paste0("equal to 1; it is there only to give moves an estimate of the gradient of $-\\log ", constant_symbol(symbol_of(f$unnormalised_gradient$variable, w)), "$, the unknown constant described below"))
  # (computed by a filter on another file's model: in a section of its own)
  complete = complete_data_section(k, w)
  if (!is.null(complete$lines))
  {
    w$inner_sections = c(w$inner_sections, complete$lines)
    return("the density of a latent path and its data, from a state-space model that is described below")
  }
  filter = if (is.null(complete)) inner_filter_section(k, w) else complete
  if (!is.null(filter$lines))
  {
    w$inner_sections = c(w$inner_sections, filter$lines)
    return(paste0(if (k %in% w$estimated_factors) "a likelihood, estimated by a filter" else "a likelihood, computed by a filter", " that is described below"))
  }
  if (!is.null(filter$reason))
  {
    missing(paste0("it is computed by ", f$algorithmic_likelihood$type, ", which is not written out: ", filter$reason))
    return(paste0("a likelihood computed by ", w$document$code(f$algorithmic_likelihood$type), " (see \"Not described\")"))
  }
  integrated = integrated_section(k, w)
  if (!is.null(integrated$lines))
  {
    w$inner_sections = c(w$inner_sections, integrated$lines)
    return(integrated$what)
  }
  if (!is.null(integrated$reason))
  {
    missing(paste0("it is computed by ", f$algorithmic_likelihood$type, ", which is not written out: ", integrated$reason))
    return(paste0("a likelihood computed by ", w$document$code(f$algorithmic_likelihood$type), " (see \"Not described\")"))
  }
  corrected = multifidelity_section(k, w)
  if (!is.null(corrected$lines))
  {
    w$inner_sections = c(w$inner_sections, corrected$lines)
    return(corrected$what)
  }
  if (!is.null(corrected$reason))
  {
    missing(paste0("it is estimated from two likelihoods, which is not written out: ", corrected$reason))
    return("a likelihood that is estimated (see \"Not described\")")
  }
  simulated = simulated_section(k, w)
  if (!is.null(simulated$lines))
  {
    w$inner_sections = c(w$inner_sections, simulated$lines)
    return(simulated$what)
  }
  if (!is.null(simulated$reason))
  {
    missing(paste0("it is estimated from simulated data, which is not written out: ", simulated$reason))
    return("a likelihood that is estimated (see \"Not described\")")
  }
  if (!is.null(f$bernoulli_factory))
  {
    coin = coin_section(k, w)
    if (!is.null(coin$lines))
    {
      w$inner_sections = c(w$inner_sections, coin$lines)
      return(coin$what)
    }
    missing(paste0("it is known only through a Bernoulli factory, which is not written out: ", coin$reason))
    return("a likelihood known only through a Bernoulli factory (see \"Not described\")")
  }
  constant = normaliser_section(k, w)
  if (!is.null(constant$lines))
  {
    w$inner_sections = c(w$inner_sections, constant$lines)
    return(constant$what)
  }
  if (!is.null(constant$reason))
  {
    missing(paste0("it is estimated, which is not written out: ", constant$reason))
    return("a likelihood that is estimated (see \"Not described\")")
  }
  if (k %in% w$estimated_factors)
  {
    missing("it is estimated, and the method is not written out")
    return("a likelihood that is estimated (see \"Not described\")")
  }
  if (!is.null(f$fitted_surrogate))
    return(paste0("a quadratic function, fitted to the values of $\\log ", factor_symbol(w$factor_names[f$surrogate_for]), "$, as described below"))
  if (!is.null(f$evaluate_log_prior))
    return(exact(f$evaluate_log_prior, "a prior density"))
  if (!is.null(f$pro_copies) && !is.null(f$plate))
  {
    pro = pro_section(k, w)
    w$inner_sections = c(w$inner_sections, pro$lines)
    return(pro$what)
  }
  if (!is.null(f$evaluate_log_likelihood) && is.null(f$algorithmic_likelihood))
    return(exact(f$evaluate_log_likelihood, "a likelihood"))
  if (is.list(f$prior))
  {
    a = bound_arguments(f$prior, "prior", w$constants)
    template = independent_templates[[a$name]]
    if (!is.null(template))
    {
      p = template(a, list(y = variables_tex(f$prior$variables, w)), w)
      return(paste0("the prior density $", sub(" &\\sim ", " \\sim ", p$lines, fixed = TRUE), "$, with ", paste(p$where, collapse = "; ")))
    }
  }
  gaussian = gaussian_likelihood(k, w)
  if (!is.null(gaussian))
    return(gaussian)
  kind = f$algorithmic_likelihood$type
  missing(if (is.null(kind)) "how it is computed is not written out" else paste("it is computed by", paste0(kind, ","), "which is not written out"))
  if (is.null(kind)) "see \"Not described\"" else paste0("a likelihood computed by ", w$document$code(kind), " (see \"Not described\")")
}

initial_step <- function(run, w, missing)
  paste0(start_text(run, w, missing), missing_paths(run, w))
start_text <- function(run, w, missing)
{
  if (length(run$initial_values) > 0)
  {
    first = run$initial_values[[1]]
    small = (length(run$initial_values) <= 3) && all(vapply(run$initial_values, function(v) all(vapply(v, is.numeric, logical(1))), logical(1)))
    if (!small)
      return("Start $X$ at the initial values given for the chain.")
    values = vapply(run$initial_values, function(v) paste(vapply(names(v), function(n) paste0("$", symbol_of(n, w), "$: ", value_or_size(v[[n]], w$max_values)), character(1)), collapse = "; "), character(1))
    if (length(unique(values)) == 1)
      return(paste0("Start at ", values[1], "."))
    return(paste0("Start at ", paste0(values, " (chain ", seq_along(values), ")", collapse = ", "), "."))
  }
  if (is.null(run$recipe$is_proposal))
    return("Draw $X$ from the prior.")
  text = proposal_text(run, w)
  if (is.null(text))
  {
    missing("proposal", "the distribution of the starting points is not written out")
    return("Draw $X$ from the proposal given in the file (see \"Not described\").")
  }
  paste0("Draw $X$ from the proposal of the file: ", text, ".")
}

# the proposal of a section (proposal = ...), or NULL if it cannot be written.
# density: also where the values of its density come from
proposal_text <- function(run, w, density = FALSE)
  tryCatch({
    parts = vapply(run$recipe$is_proposal, function(p)
    {
      if (is.null(p$is_proposal))
      {
        if (is.null(p$simulate_is_proposal))
          not_described("")
        if (startsWith(function_name_of(p$simulate_is_proposal), "ilike_"))
          not_described("")
        return(paste0("a draw made by ", function_text(p$simulate_is_proposal, w),
                      if (density && !is.null(p$evaluate_log_is_proposal)) paste0(", whose log density is the value of ", function_text(p$evaluate_log_is_proposal, w)) else ""))
      }
      a = bound_arguments(p$is_proposal, "is_proposal", run$constants)
      template = independent_templates[[a$name]]
      if (is.null(template))
        not_described("")
      d = template(a, list(y = variables_tex(p$is_proposal$variables, w)), w)
      unused_arguments(a)
      paste0("$", sub(" &\\sim ", " \\sim ", d$lines, fixed = TRUE), "$, with ", paste(d$where, collapse = "; "))
    }, character(1))
    paste(parts, collapse = "; and ")
  }, ilike_not_described = function(e) NULL)

# --- the document -----------------------------------------------------------------------

describable_functions <- c("MCMC", "SMC", "SMC_with_MCMC", "SMC_marginal", "IS", "PF", "KF", "EnKF", "IENKI", "MFDS", "maximise", "find_root", "Laplace", "INLA", "unbiased_MCMC", "path_sampling", "bridge_sampling")

#' Write an algorithm as mathematics
#'
#' Writes, in LaTeX or markdown, the algorithm that a call to \code{\link{MCMC}}, \code{\link{SMC}}, \code{\link{IS}}, \code{\link{PF}}, \code{\link{KF}}, \code{\link{EnKF}}, \code{\link{IENKI}}, \code{\link{MFDS}}, \code{\link{maximise}}, \code{\link{Laplace}}, \code{\link{INLA}}, \code{\link{unbiased_MCMC}}, \code{\link{path_sampling}} or \code{\link{bridge_sampling}} would run: its target or sequence of targets, its settings, its steps, and for each move the proposal, the acceptance probability and the adaptation as formulas. Put the function around the call, exactly as you would run it.
#'
#' The call is made (so the model is compiled if it needs to be) but stopped just before its sampler starts: nothing is written, and the state of R's random numbers is left as it was. The text is written from what the sampler would have been given, so settings come from the file, the call and the defaults as they would in the run, and defaults are marked as such. Checks that are made only when the sampler starts are not made here.
#'
#' Anything that cannot be described exactly is listed in a section "Not described", so that nothing is left out without saying so. A move that is not known is not written at all, and nor are the steps of a sampler that has an option which changes them. What the file has but the run does not use, such as a surrogate that no move reads, is listed apart.
#'
#' Moves (and the kernels of SMC) described now are the Metropolis, Metropolis-Hastings, independent and unadjusted moves whose proposals are random walks (\code{norm_rw}, \code{mvnorm_rw}, \code{unif_rw}, \code{mvunif_rw}, \code{tnorm_rw}, \code{componentwise_rw}, \code{pc_rw}), \code{mirror}, \code{pcn}, \code{langevin}, \code{barker}, \code{hmc}, \code{nuts}, the built-in distributions, or functions of the file; moves on elements; moves on a variable whose length an indicator sets; \code{gibbs}; the piecewise-deterministic moves \code{zig_zag}, \code{bps}, \code{boomerang} and \code{local_bps}, and \code{bouncy}; \code{slice} and \code{elliptical}; the thermostats \code{adaptive_langevin} and \code{sghmc}; \code{hug}, \code{hop} (adapted ones too) and \code{pcn_mala}; \code{langevin} with a proximal map (\code{prox}); for discrete variables, \code{gibbs_with_gradients}, \code{discrete_langevin}, \code{grid} and \code{grid_rw}; \code{multiple_try}, \code{delayed_rejection}, and delayed acceptance (\code{screen}); the reversible jumps \code{birth_death} and \code{rj}, with their averages (\code{points}) and bridges; \code{exchange} for the parameters of a distribution with an unknown normalising constant; the split-merge sampler \code{conditional_smc(z, sequence = split_merge())}; \code{involution}; \code{annealed} and \code{averaged} (over candidates, or over the paths of a filter; not yet the latter in SMC); the moves on latent variables \code{conditional_smc}, \code{conditional_is}, \code{sample_path}, \code{ffbs} and \code{pimh}; the adaptation methods \code{am}, \code{rb_am}, \code{scaled_am}, \code{scale}, \code{componentwise_am}, \code{pc_am}, \code{online_pc_am}, \code{dual_averaging}, \code{control_variate}, \code{precondition}, \code{score_fit} (with \code{metric = hierarchical} of \code{hmc}, \code{nuts} and \code{langevin}), \code{spsa} and \code{acceptance_rate} (one, or several together), and adaptation by a function of the file, the rules that stop it, and in SMC adaptation by each particle for itself (by a function of the file too), and \code{smc_adapt} with \code{gaussian}, \code{esjd}, \code{pretune}, \code{score_fit} and \code{low_rank} (one, or several together); and changes of variable by logarithms and logits.
#'
#' For \code{SMC}, all three weightings are described, with the sequences \code{annealing}, \code{parameter}, \code{level_set}, \code{nested_sampling} (the particles that are kept, the estimate of the evidence, and the second run of \code{unbiased = TRUE}), \code{models} (the jumps between the models, the bridges and the estimate for each model) and \code{data} (the data points of statements, of a filter as in SMC squared, or of a scoring rule), fixed schedules and the adaptive targets \code{cess}, \code{khat} and \code{unique} (or several of them, by \code{all_of}), and resampling decided by \code{ess} or \code{khat}. Moves by \code{choose} of several proposals are described, with how each particle's proposal is chosen. Waste-free chains, copies of fewer first points, rounds, Pareto smoothing of the weights and the estimates of the evidence by path sampling are described. Active subspaces are described, with the moves on their two blocks, for a vector and for the points of \code{integrate ... with is(..., as = T)} with their reprojection. A twisted kernel (\code{twisting = controlled(...)}) is described. Divide-and-conquer SMC (\code{tree = ...}) is described: the tree with the settings of its nodes, their targets, how the children are joined, and the steps of a node with each weighting. For \code{IS}, the proposal can be the prior, a built-in distribution, functions of the file, a mixture or a proposal made by \code{\link{fit_proposal}}; adaptive importance sampling (\code{iterations} above 1, with \code{adapt} \code{means} or \code{amis}) and Pareto smoothing are described. Estimates whose random numbers are kept from one to the next (\code{correlated = ...}) or are quasi-random points (\code{random_numbers = rqmc}) are described for the particle filter, the ensemble Kalman filter and importance sampling. For \code{INLA}, the text adds to that of \code{Laplace} the points and their weights, the evidence, the distribution of each element of the variable that is integrated out, the joint draws and the checks (not \code{check_method = "annealed"}). For \code{path_sampling} and \code{bridge_sampling} it has the path, how the estimate and its standard error are made from the draws, and the chains, pairs of chains or SMC sampler that they come from.
#'
#' For the filters (\code{PF}, \code{KF}, \code{EnKF}), the state-space model is written with the state \eqn{x_t} and the data \eqn{y_t}: Gaussian transitions and measurements, random walks and functions of the file. A state that follows a stochastic differential equation is written with its numerical scheme. For \code{PF}, proposals, look-aheads, bridges, exact observations and twisting (\code{controlled} and \code{iapf}, with the fits of the policy, and what is kept from one run to the next by \code{warm_start}) are described, and so are quasi-random numbers. A state of several variables, each with a transition of its own, is written out for all three filters. For \code{EnKF} and \code{IENKI}, all three updates (\code{stochastic}, \code{sqrt} and \code{adjustment}) and all the estimators are. A likelihood that is computed by a filter on another file's model (\code{pf(inner)}, \code{kf(inner)}, \code{enkf(inner)}) is described in a section of its own, and so is one that integrates a variable out: \code{integrate x with laplace()}, \code{is(points = N)}, \code{smc(...)}, \code{forward} or \code{enumeration}, and \code{forward(inner)}; for \code{forward} also a state of several variables, and data that depend on two states in a row. So are the likelihoods estimated from simulated data by \code{sbi(...)}: the ABC methods, synthetic likelihood and the scoring rules, debiased (\code{debias}) or over copies of the parameters (\code{pro}), and with the random numbers of another likelihood (\code{seeds}). So are the estimates of an unknown normalising constant (\code{normaliser = sav(...)}, with \code{at = adaptive} and \code{path = nodes(...)} too, or \code{estimate(smc(...))}, with each form of \code{debias}), and the likelihoods known only through a coin (\code{bernoulli_factory}), with the decisions that are made by flipping it.
#'
#' For \code{MFDS}, the iterations, both updates, the known and the estimated noise and the rule for stopping are described, the two stages for a hierarchical model, and the importance sampling of \code{correct = TRUE}. For \code{maximise}, the moves \code{sgd}, \code{adam}, \code{newton} and \code{lbfgs} are described, searches by annealing or on level sets with a local search after them (\code{refine}), and \code{saem} and \code{pgd} for models with latent variables, with their standard errors. For \code{find_root}, both recursions of \code{robbins_monro} are. For \code{Laplace}, the scale, the search for the mode (after the optimiser moves of the section, if it has some), the normal approximation, the evidence, the draws and their correction by importance sampling are described. Gradients from minibatches (\code{subsample}) are described wherever they can be used in these. For \code{unbiased_MCMC}, the pairs of chains, the coupling of each move, the estimate and budgets are described.
#'
#' A move that draws a variable from the model's own statements (\code{prior(u)}), locally balanced moves, Gibbs moves on labels that are interchangeable, the matrices of \code{reparameterise}, and likelihoods by \code{multifidelity} are described. So are the options of \code{conditional_smc} (waste-free chains, a sequence of values of a parameter, factors that are estimates, and the run of an inner sampler), and proposals that are mixtures, with each rule for their weights and with the path of a point and its component. The two-coin algorithm of a likelihood known through a coin (\code{bernoulli_factory}) is described in involutions, exchange moves and moves by \code{averaged} too, as are exchange moves behind a \code{screen}, moves on the scale of a covariance or correlation matrix (\code{cov}, \code{corr}), and the couplings of \code{hop}, \code{pcn}, \code{pcn_mala}, exchange moves and moves with a \code{screen} in \code{unbiased_MCMC}. For jumps between models with an estimated likelihood, the text says which random numbers are kept and which are drawn again. Distributions written as a block are described with replicates, with moves of their own, and with waste-free chains or chosen values on the path of an estimate. Adaptation is described where the moves of a block adapt, where each particle of SMC finds a \code{control_variate} for itself, and for moves whose metric depends on the position (\code{dual_averaging}, \code{pretune} and \code{spsa} too). So are the noise that \code{sghmc} estimates for a zeroth-order gradient, and a policy that an SMC sampler inside a likelihood keeps from run to run.
#'
#' The target's factors are named, not written out: use \code{\link{write_model}} for the model's equations.
#'
#' @param call A call to \code{MCMC}, \code{SMC} (or \code{SMC_with_MCMC} or \code{SMC_marginal}), \code{IS}, \code{PF}, \code{KF}, \code{EnKF}, \code{IENKI}, \code{MFDS}, \code{maximise}, \code{find_root}, \code{Laplace}, \code{INLA}, \code{unbiased_MCMC}, \code{path_sampling} or \code{bridge_sampling}, e.g. \code{MCMC("model.ilike", number_of_chains = 4)}. Its \code{results_name} is ignored.
#' @param format (optional) "latex" (default) or "markdown" (with the mathematics between dollar signs).
#' @param file (optional) A file to write the text to.
#' @param overwrite (optional) If TRUE, replace \code{file} if it exists. Default FALSE.
#' @param symbols (optional) A named list or vector giving the LaTeX symbols of some of the names in the file, as in \code{\link{write_model}}.
#' @param code (optional) If TRUE (default), include the file's algorithm section, and the source of its code sections when the algorithm uses a function in them (only when the call names the file, not a compiled recipe).
#' @param max_values (optional) Vectors and matrices with more values than this are described by their size only (default 12).
#' @param standalone (optional) If TRUE, a LaTeX document that can be compiled on its own (with the amsmath, amssymb and textcomp packages); by default, text to include in a document. No effect for markdown.
#' @param strict (optional) If TRUE, stop if anything cannot be described, instead of listing it. Default FALSE.
#' @return The text (a character string, which prints as it is), invisibly if it is written to a file. Its attribute "not_described" holds what is not described.
#' @seealso \code{\link{write_model}}
#' @examples
#' \dontrun{
#' file = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
#' write_algorithm(MCMC(file, number_of_chains = 4), format = "markdown")
#' file = system.file("extdata", "lang_smc_backward.ilike", package = "ilike")
#' write_algorithm(SMC(file, algorithm = "langevin", number_of_particles = 1000), format = "markdown")
#' }
#' @export
write_algorithm <- function(call, format = c("latex", "markdown"), file = NULL, overwrite = FALSE, symbols = list(), code = TRUE,
                            max_values = 12, standalone = FALSE, strict = FALSE)
{
  format = match.arg(format)
  check_writer_arguments("write_algorithm", file, overwrite, symbols)
  expression = substitute(call)
  caller = parent.frame()
  head = if (is.call(expression)) expression[[1]] else NULL
  if (is.call(head) && (length(head) == 3) && (as.character(head[[1]]) %in% c("::", ":::")))
    head = head[[3]]
  name = if (is.symbol(head)) as.character(head) else ""
  if (!(name %in% describable_functions))
    stop("write_algorithm: give a call to ", paste(describable_functions, collapse = " or "), ", e.g. write_algorithm(MCMC(\"model.ilike\"))",
         if (nzchar(name) && exists(name, envir = asNamespace("ilike"), mode = "function", inherits = FALSE)) paste0("; ", name, "() is not described yet") else "", ".", call. = FALSE)

  run_function = get(name, envir = asNamespace("ilike"))
  prepared_call = match.call(run_function, expression)
  prepared_call[[1]] = run_function
  # (nothing is run, so nothing is written)
  prepared_call$results_name = NULL
  prepared_call$results_path = NULL
  # (MFDS() needs a name; nothing is written to it)
  if (name == "MFDS")
    prepared_call$results_name = "ilike_not_written"
  if ("progress" %in% c(names(formals(run_function)), if (name == "SMC") "progress"))
    prepared_call$progress = FALSE
  if (is.null(prepared_call$recipe))
    stop("write_algorithm: the call has no recipe.", call. = FALSE)
  recipe = eval(prepared_call$recipe, caller)
  prepared_call$recipe = recipe
  filenames = if (is.character(recipe)) recipe else NULL

  # the random numbers as they were
  had_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed = if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  # (a function may call others while it prepares, e.g. IS() to try the model at
  # one point: only the run of the function called, or of the one it runs, counts)
  runs = switch(name, SMC = c("SMC_with_MCMC", "SMC_marginal"), maximise = c("MCMC", "SMC_with_MCMC"), find_root = "MCMC", name)
  captured = function(prepared_call)
  {
    before = .ilike_env$describing
    .ilike_env$describing = runs # (prepare_run() gives back what is described, and nothing is run)
    on.exit(.ilike_env$describing <- before)
    withRestarts({
      withCallingHandlers(suppressMessages(eval(prepared_call, caller)),
                          ilike_prepared_run = function(condition) if (condition$run$name %in% runs) invokeRestart("ilike_described", condition$run))
      NULL
    }, ilike_described = function(run) run)
  }
  run = captured(prepared_call)
  if (is.null(run))
    stop("write_algorithm: ", name, "() finished without preparing a run.", call. = FALSE)

  # (MFDS() on a hierarchical model ends with MCMC() on the hyperparameters, by the
  # section's moves: prepared here on the file's own model, for its settings)
  if ((run$name == "MFDS") && isTRUE(run$hierarchical))
  {
    if (length(run$recipe$order_of_mcmc) == 0)
      stop("write_algorithm: MFDS() stops for this model: it is hierarchical, and the algorithm section has no move for its hyperparameters.", call. = FALSE)
    second = mfds_second_stage(run$original, run$algorithm)
    runs = "MCMC"
    run$second_run = captured(as.call(list(MCMC, recipe = second, algorithm = names(second$algorithms), constants = run$constants, progress = FALSE,
                                           number_of_chains = if (length(run$initial_values) > 0) length(run$initial_values) else run$number_of_chains)))
  }
  # (Laplace() runs a section of optimiser moves first, by maximise())
  if ((run$name == "Laplace") && isTRUE(run$optimisers))
  {
    runs = "MCMC"
    run$first_run = captured(as.call(list(maximise, recipe = run$for_moves, algorithm = run$section, constants = run$constants, seed = run$seed,
                                          initial_values = if (is.null(run$initial_values)) list() else list(run$initial_values))))
  }
  # (maximise() runs MCMC() or SMC(); a local search after it is a run of its own)
  if ((name == "maximise") && !is.null(prepared_call$refine) && (run$name != "MCMC"))
  {
    run$refine = as.character(eval(prepared_call$refine, caller))
    local = prepared_call
    local$algorithm = run$refine
    local[c("refine", "initial_values")] = NULL
    # (the search's own arguments are not the local optimisers')
    local = local[c(TRUE, names(local)[-1] %in% c("recipe", "algorithm", "constants", "seed"))]
    run$refine_run = captured(local)
  }

  # (a function that runs others: what they were given, to describe them)
  if (length(run$inner_calls) > 0)
    run$inner_runs = lapply(run$inner_calls, function(inner)
    {
      runs <<- inner$name
      captured(as.call(inner$call))
    })

  w = new.env()
  w$document = document_writer(format)
  w$latex = format == "latex"
  w$max_values = max_values
  w$missing = list()
  w$functions_used = character(0)
  sections = if (is.null(filenames)) list() else file_sections(filenames)
  statements = do.call(c, lapply(sections, function(s) s$statements))
  w$model_statements = do.call(c, lapply(Filter(function(s) s$section == "model", sections), function(s) s$statements))
  w$symbols = if (length(statements) > 0) model_symbols(statements, symbols) else unlist(symbols)
  # the arguments given, in the call or in the algorithm's section
  w$given = names(prepared_call)
  chosen = Filter(function(s) (s$section == "algorithm") && (is.null(prepared_call$algorithm) || (is.character(s$name) && (s$name %in% c(run$algorithm, run$refine)))), sections)
  for (setting in names(run$settings))
    w$given = c(w$given, setting, paste0("number_of_", setting))

  w$smc = !(run$name %in% c("MCMC", "unbiased_MCMC", "Laplace", "INLA", "path_sampling", "bridge_sampling"))
  w$initial_values = run$initial_values
  w$run_name = if (name %in% c("maximise", "find_root")) name else run$name
  w$pi = if (w$smc) "\\gamma_{t}" else "\\pi"
  w$pi_tilde = if (w$smc) "\\tilde{\\gamma}_{t}" else "\\tilde{\\pi}"
  prepare_description(run, w)
  out = if (name == "maximise") describe_maximise(run, w) else if (name == "find_root") describe_root(run, w) else if (name == "Laplace") describe_laplace(run, w) else if (name == "INLA") describe_inla(run, w) else if (name == "path_sampling") describe_path_sampling(run, w) else if (name == "bridge_sampling") describe_bridge_sampling(run, w) else switch(run$name, MFDS = (if (isTRUE(run$hierarchical)) describe_mfds_hierarchical(run, w) else describe_mfds(run, w)), unbiased_MCMC = describe_unbiased_mcmc(run, w), MCMC = describe_mcmc(run, w), IS = describe_is(run, w), PF = , KF = , EnKF = describe_filter(run, w), IENKI = describe_ienki(run, w), describe_smc(run, w))
  out = c(out, w$inner_sections)
  out = c(out, khat_section(out, w))
  missing_names = vapply(w$missing, function(m) m$source, character(1))
  if (strict && (length(w$missing) > 0))
    stop("write_algorithm: not described: ", paste(vapply(w$missing, function(m) paste0(m$source, " (", m$reason, ")"), character(1)), collapse = "; "), ".", call. = FALSE)
  document = w$document
  if (length(w$unused) > 0)
    out = c(out, document$heading("In the file, but not used"), document$items(unique(w$unused)))
  if (length(w$missing) > 0)
    out = c(out, document$heading("Not described"),
            document$paragraph("These are part of the run, and are not described above:"),
            document$items(vapply(w$missing, function(m)
              paste0(document$code(m$source), ": ", if (w$latex) escape_latex(m$reason) else m$reason, "."), character(1))))
  if (code)
  {
    for (s in chosen)
    {
      lines = vapply(s$statements, statement_source, character(1))
      out = c(out, document$heading("The algorithm in the file"),
              document$verbatim(c(paste0("algorithm ", if (is.null(s$name)) "" else paste0(s$name, " "), "{"), paste0("  ", lines), "}"), "text"))
    }
    if (length(w$functions_used) > 0)
      for (language in c("cpp", "r", "py", "jl"))
      {
        source = Filter(function(s) (s$section == language) && any(vapply(w$functions_used, function(f) grepl(paste0("\\b", f, "\\b"), s$code), logical(1))), sections)
        out = c(out, code_section(source, language, document))
      }
  }
  finish_document(out, format, standalone, file, missing_names)
}

# the sections of some ilike files (converted to this version's language)
file_sections <- function(filenames)
{
  prepared = prepare_ilike_versions(filenames)
  on.exit(unlink(prepared$temporary), add = TRUE)
  texts = vapply(prepared$files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
  if (!all(vapply(texts, is_ilike_language_text, logical(1))))
    return(list())
  do.call(c, lapply(seq_along(texts), function(i) ilike_language_syntax_tree(texts[[i]], filenames[i], FALSE)$sections))
}

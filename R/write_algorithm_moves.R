# write_algorithm(): the thermostats (adaptive_langevin, sghmc), hug, hop, pcn_mala,
# the proposals for discrete variables (gibbs_with_gradients, discrete_langevin,
# grid, grid_rw), and the moves with an acceptance step of their own: multiple_try,
# delayed_rejection and delayed acceptance (screen). Written from
# ThermostatProposalKernel, HMCProposalKernel::bounce_step, HopProposalKernel,
# PCNLangevinProposalKernel, DiscreteGradientProposalKernel, grid_kernels.cpp,
# MultipleTryStep, DelayedRejectionMCMC, and decide_by_stages() with
# set_move_stages() (src/).

thermostats <- c("adaptive_langevin", "sghmc")
# which adaptations of these moves are written; and those from the particles of SMC,
# whose c is for a scale that they do not have
written_adaptors <- list(adaptive_langevin = c("precondition", "control_variate"), sghmc = c("precondition", "control_variate"), hop = c("scale", "spsa", "am", "rb_am", "scaled_am"), hug = c("scale", "spsa", "am", "rb_am", "scaled_am", "dual_averaging"), pcn_mala = character(0),
                         gibbs_with_gradients = character(0), discrete_langevin = character(0), grid = character(0), grid_rw = character(0))
check_written_adaptors <- function(type, adaptors, smc_adaptor)
{
  if (!(type %in% names(written_adaptors)))
    return(invisible(NULL))
  for (item in adaptors)
    if (!(item$adaptor$type %in% written_adaptors[[type]]))
      not_described(paste("it is adapted by", item$adaptor$type))
  for (node in smc_adaptation_nodes(smc_adaptor))
  {
    own = smc_adaptation_types(node)
    if ((own == "esjd") && (type %in% thermostats))
      stop("write_algorithm: esjd is not for ", type, ", so the run would stop.", call. = FALSE)
    if (!((own == "gaussian") && (type %in% c(thermostats, "hug", "hop")) && (length(node$parameters) == 0)) && !((own == "esjd") && (type %in% c("hug", "hop", "pcn_mala"))))
      not_described("its adaptation to the particles")
  }
}

# the gradient that an unadjusted move uses: exact, from minibatches, or from
# values of the target, as list(symbol, lines, where, text)
sampler_gradient <- function(a, m, w)
{
  argument(a, "zero_variance")
  batch = argument(a, "subsample")
  m$batch = batch
  if (!is.null(batch))
  {
    symbol = sub("\\nabla", "\\hat{\\nabla}", grad(m), fixed = TRUE)
    return(list(symbol = symbol, text = minibatch_text(batch, paste0("$", symbol, "$"), "for each step")))
  }
  if (!is_given(a, "spsa_c"))
    return(list(symbol = grad(m), text = gradient_note(m)))
  if (!identical(m$unadjusted, TRUE) && (a$name == "langevin"))
  {
    estimate_gradient(a, m, w)
    return(list(symbol = grad(m), where = m$estimated_gradient$where, text = gradient_note(m)))
  }
  if (!is.null(argument(a, "spsa_decay")))
    not_described("the perturbation of its zeroth-order gradient has a decay")
  sampler = list2env(list(x = m$x, target = paste0("\\log ", m$target)))
  g = optimiser_gradient(a, sampler, w)
  fixed = function(text) gsub("$\\ell$", paste0("$\\log ", m$target, "$"), gsub("g_{n}", "g", gsub("c_{n}", "c", text, fixed = TRUE), fixed = TRUE), fixed = TRUE)
  list(symbol = "g", directions = g$directions, repeats = as.numeric(g$repeats), lines = fixed(g$lines[length(g$lines)]), where = g$where[1], text = c(fixed(g$text), "It is made afresh for each step."))
}

# --- moves with a momentum that is kept, and a friction ----------------------------------------

thermostat_template <- function(a, m, w)
{
  x = m$x
  fixed = a$name == "sghmc"
  F = sampler_gradient(a, m, w)
  extra = argument(a, "gradient_noise")
  estimated = fixed && isTRUE(argument(a, "estimate_noise"))
  first_order = argument(a, "integrator") %in% c("pad", "euler")
  mass = argument(a, "mass")
  # (Z6: the spread of the estimates of several random directions, or two estimates)
  zeroth = estimated && (F$symbol == "g")
  directions = if (zeroth && (F$directions != "coordinates")) F$repeats else 1
  spread = zeroth && (directions >= 2) && !(extra > 0)
  noise = function(symbol) paste0(symbol, " \\sim \\mathcal{N}\\left(0, C^{-1}\\right)")
  force = if (extra > 0) paste0("F &= ", F$symbol, " + s \\, \\zeta, \\quad ", noise("\\zeta")) else paste0("F &= ", F$symbol)
  root = "\\quad \\sigma = \\sqrt{2 \\max\\left\\{\\xi - \\frac{1}{n} \\sum_{k = 1}^{n} b_{k}, 0\\right\\}}"
  if (spread)
    force = c("F &= g", paste0("b_{n} &= \\frac{h}{2 d} \\sum_{i} C_{ii} \\frac{S_{i}^{2}}{", number_tex(directions), "}, ", root))
  else if (estimated)
    force = c("F &= \\frac{1}{2} \\left(F_{a} + F_{b}\\right)", "b_{n} &= \\frac{h}{8 d} \\sum_{i} C_{ii} \\left(F_{a} - F_{b}\\right)_{i}^{2}, \\quad \\sigma = \\sqrt{2 \\max\\left\\{\\xi - \\frac{1}{n} \\sum_{k = 1}^{n} b_{k}, 0\\right\\}}")
  heat = function(factor) if (fixed) NULL else paste0("\\xi &\\leftarrow \\xi + \\frac{h}{", factor, "\\mu} \\left(p^{\\top} C \\, p - d\\right)")
  move = function(size) paste0(x, " &\\leftarrow ", x, " + ", size, " \\, C \\, p")
  steps = if (first_order) c(paste0("p &\\leftarrow p + h \\, F - h \\, \\xi \\, p + \\sqrt{h} \\, \\sigma \\, \\eta, \\quad ", noise("\\eta")), move("h"), heat(""))
          else c("p &\\leftarrow p + h \\, F", move("\\frac{h}{2}"), heat("2 "),
                 paste0("p &\\leftarrow e^{-\\xi h} \\, p + \\sigma \\sqrt{\\frac{1 - e^{-2 \\xi h}}{2 \\xi}} \\, \\eta, \\quad ", noise("\\eta")), heat("2 "), move("\\frac{h}{2}"))
  B = if (fixed) argument(a, "noise") else NULL
  if (fixed && !estimated && !(B < argument(a, "friction")))
    stop("write_algorithm: sghmc needs noise below friction, so the run would stop.", call. = FALSE)
  list(head = paste0(if (fixed) "Stochastic gradient Hamiltonian Monte Carlo (Chen, Fox and Guestrin, 2014)" else "The adaptive Langevin thermostat (Leimkuhler and Shang, 2016)",
                     ": $", x, "$ has a momentum $p$, of the same size", if (fixed) "." else ", and a friction $\\xi$, a number.", " One use of the move makes these changes, in this order:"),
       lines = c(F$lines, force, steps),
       where = c(where_item("h", argument(a, "step"), w, "the step size"), F$where,
                 if (fixed) where_item("\\xi", argument(a, "friction"), w, "the friction", !is_given(a, "friction")) else where_item("\\mu", argument(a, "mu"), w, "the mass of the thermostat", !is_given(a, "mu")),
                 if (fixed) { if (!estimated) c(paste0("$\\sigma = \\sqrt{2 \\left(\\xi - B\\right)}$"), where_item("B", B, w, "the noise of the gradient", !is_given(a, "noise"))) } else where_item("\\sigma", argument(a, "sigma"), w, "the scale of the noise that is added", !is_given(a, "sigma")),
                 if (identical(m$adapted, "the particles")) "$C$, the inverse mass matrix, set from the particles as described below" else if (is.null(mass)) "$C$, the inverse mass matrix: $\\mathbf{I}$ (default)" else where_item("C", mass, w, "the inverse mass matrix", covariance = TRUE),
                 if (extra > 0) where_item("s", extra, w, if (estimated) "the scale of the artificial noise" else NULL)),
       text = c(F$text,
                if (spread) paste0("$g$ is the average of the estimates that its $", number_tex(directions), "$ directions $u_{r}$ give, each with any exact part of the gradient added, and $S_{i}^{2}$ is the sample variance of element $i$ of these estimates (divisor $", number_tex(directions - 1), "$). $n$ counts the uses of the move", if (w$smc) " by the particle" else "", ".")
                else if (estimated) paste0("$F_{a}$ and $F_{b}$ are two independent estimates of the gradient, ", if (!is.null(m$batch)) paste0("each from a minibatch of ", max(1, m$batch %/% (if (m$batch >= 2) 2 else 1)), " terms") else if (zeroth) (if (F$directions == "coordinates") "each a $g$, made again from new values" else "each a $g$, with directions of its own") else paste0("each $", F$symbol, "$"),
                                      if (extra > 0) paste0(" plus $\\sqrt{2} \\, s \\, \\zeta$ with its own $", noise("\\zeta"), "$") else "", ". $n$ counts the uses of the move", if (w$smc) " by the particle" else "", "."),
                if (!first_order) paste0("At the first use the first change is $p \\leftarrow p + \\frac{h}{2} F$. If $\\xi h = 0$, the root is $\\sqrt{h}$."),
                paste0("$d$ is the number of elements of $", x, "$. Before the first use, $p$ is drawn from $\\mathcal{N}\\left(0, C^{-1}\\right)$", if (fixed) "" else " and $\\xi = \\sigma^{2} / 2$", ". After that ", if (fixed) "it is" else "both are", " kept from one use of the move to the next",
                       if (w$smc) ", and stay with the particle when that is resampled" else "", ", except that $p$ is drawn again (and the next use counts as a first one for it) if $C$ has changed.")),
       ratio = "dynamics")
}

# --- proposals along and across the contours of the target ----------------------------------------

hug_template <- function(a, m, w)
{
  local = argument(a, "metric") != "global"
  chances = argument(a, "chances")
  smallest = argument(a, "epsilon")
  step = argument(a, "step")
  length = argument(a, "length")
  most = argument(a, "max_steps")
  steps = argument(a, "steps")
  B = if (!is.null(steps)) steps else max(1, min(floor(length / step + 0.5), if (is.null(most)) Inf else most))
  if (length(intersect(m$adapted, written_adaptors$hug)) > 0)
  {
    if (local && !all(m$adapted %in% c("scale", "dual_averaging")))
      stop("write_algorithm: the metric of this move depends on the position, so it has no covariance matrix to adapt, and the run would stop.", call. = FALSE)
    if (chances > 0)
      not_described("it has extra chances, and is adapted")
  }
  at_start = if (is.null(m$adapted)) "the step size" else "the step size, at the start"
  bounces = paste0("the number of bounces", if (!is.null(m$adapted) && is.null(steps)) ", from the step at the start (it does not change with the step)")
  jitter = argument(a, "jitter")
  mass = argument(a, "mass")
  x = m$x
  jittered = if (jitter > 0) paste0("Each time the move is used its step size is drawn uniformly between $", number_tex(1 - jitter), " \\, \\delta$ and $", number_tex(1 + jitter), " \\, \\delta$, and is the same for all its bounces.")
  if (local)
    return(list(head = paste0("The Hug proposal with a local metric (HugHess; Ludkin and Sherlock, 2023): $", x, "$ moves with a velocity $v$ that bounces off the gradient, close to a contour of the target. Start from $x_{0} = ", x, "$ and $v_{0} \\sim \\mathcal{N}\\left(0, \\Sigma\\left(x_{0}\\right)\\right)$. For $l = 1, \\ldots, B$:"),
       lines = c("\\bar{x}_{l} &= x_{l - 1} + \\frac{\\delta}{2} \\, v_{l - 1}, \\quad g_{l} = \\nabla \\log " %+% m$target %+% "\\left(\\bar{x}_{l}\\right)",
                 "v_{l} &= v_{l - 1} - \\frac{2 \\, g_{l}^{\\top} v_{l - 1}}{g_{l}^{\\top} \\Sigma\\left(\\bar{x}_{l}\\right) g_{l}} \\, \\Sigma\\left(\\bar{x}_{l}\\right) g_{l}", "x_{l} &= \\bar{x}_{l} + \\frac{\\delta}{2} \\, v_{l}"),
       where = c(where_item("\\delta", step, w, at_start), where_item("B", B, w, bounces)),
       text = c(paste0("The proposal is $", m$y, " = x_{B}$. ($v$ does not change where $g_{l} = 0$.)"), jittered, hessian_metric_text(m, smallest, w), "$\\mathcal{N}\\left(v; 0, \\Sigma\\right)$ is a normal density at $v$."),
       ratio = paste0("\\frac{", m$target, bracketed(m$y), "}{", m$target, bracketed(m$x), "} \\, \\frac{\\mathcal{N}\\left(v_{B}; 0, \\Sigma\\left(x_{B}\\right)\\right)}{\\mathcal{N}\\left(v_{0}; 0, \\Sigma\\left(x_{0}\\right)\\right)}")))
  out = list(head = paste0("The Hug proposal (Ludkin and Sherlock, 2023): $", x, "$ moves with a velocity $v$ that bounces off the gradient, close to a contour of the target. Start from $x_{0} = ", x, "$ and $v_{0} \\sim \\mathcal{N}\\left(0, C\\right)$. For $l = 1, " %+% (if (chances > 0) "2, \\ldots$:" else "\\ldots, B$:")),
       lines = c("\\bar{x}_{l} &= x_{l - 1} + \\frac{\\delta}{2} \\, v_{l - 1}, \\quad g_{l} = \\nabla \\log " %+% m$target %+% "\\left(\\bar{x}_{l}\\right)",
                 "v_{l} &= v_{l - 1} - \\frac{2 \\, g_{l}^{\\top} v_{l - 1}}{g_{l}^{\\top} C \\, g_{l}} \\, C \\, g_{l}", "x_{l} &= \\bar{x}_{l} + \\frac{\\delta}{2} \\, v_{l}"),
       where = c(where_item("\\delta", step, w, at_start), where_item("B", B, w, bounces), if (identical(m$adapted, "the particles")) "$C$, the covariance matrix of the velocity, set from the particles as described below" else if (is.null(mass)) "$C$, the covariance matrix of the velocity: $\\mathbf{I}$ (default)" else where_item("C", mass, w, "the covariance matrix of the velocity", covariance = TRUE)),
       text = c(paste0("The proposal is $", m$y, " = x_{B}$. ($v$ does not change where $g_{l} = 0$.)"), jittered),
       ratio = paste0("\\frac{", m$target, bracketed(m$y), "}{", m$target, bracketed(m$x), "} \\, \\exp\\left(\\frac{1}{2} v_{0}^{\\top} C^{-1} v_{0} - \\frac{1}{2} v_{B}^{\\top} C^{-1} v_{B}\\right)"))
  if (chances > 0)
  {
    out$text[1] = "($v$ does not change where $g_{l} = 0$.)"
    out$steps = c("With extra chances (Campos and Sanz-Serna, 2015): draw $U \\sim \\mathcal{U}\\left(0, 1\\right)$.",
                  paste0("For $n = ", up_to(chances + 1), "$: go on to $\\left(x_{n B}, v_{n B}\\right)$. If $\\frac{", m$target, bracketed("x_{n B}"), "}{", m$target, bracketed("x_{0}"), "} \\, \\exp\\left(\\frac{1}{2} v_{0}^{\\top} C^{-1} v_{0} - \\frac{1}{2} v_{n B}^{\\top} C^{-1} v_{n B}\\right) \\ge U$, set $", x, " \\leftarrow x_{n B}$, and the move is done."),
                  paste0("If none passes, $", x, "$ keeps its value."))
    out$after = "There is no other acceptance step."
    out$ratio = "none"
    out$reads = "the ratio"
  }
  out
}

# metric = hessian (LocalMetric::from_hessian()): the matrix Sigma at a point, with its root A if that is used
hessian_metric_text <- function(m, smallest, w, root = FALSE)
  paste0("$\\Sigma\\left(x\\right)$ is found from the second derivatives of $\\log ", m$target, "$ in $", m$x, "$ at the point $x$. Let $V$ and $l_{1}, l_{2}, \\ldots$ be the eigenvectors (columns) and eigenvalues of minus their matrix. Then $\\Sigma\\left(x\\right) = V D^{-1} V^{\\top}$, where the diagonal matrix $D$ has $d_{i} = l_{i}$ if every $l_{i} > ", number_tex(smallest), "$, and otherwise $d_{i} = \\left|l_{i}\\right| + ", number_tex(smallest), "$ for every $i$.",
         if (root) " Its root is $A\\left(x\\right) = V D^{-1 / 2}$, so $\\Sigma\\left(x\\right) = A\\left(x\\right) A\\left(x\\right)^{\\top}$." else "")

hop_template <- function(a, m, w)
{
  local = argument(a, "metric") != "global"
  smallest = argument(a, "epsilon")
  cov = argument(a, "cov")
  m$kappa = argument(a, "kappa")
  if (local && any(m$adapted %in% c("am", "rb_am", "scaled_am")))
    stop("write_algorithm: the metric of this move depends on the position, so it has no covariance matrix to adapt, and the run would stop.", call. = FALSE)
  if (local)
  {
    A = paste0("A\\left(", m$x, "\\right)")
    return(list(lines = c(paste0(m$y, " &\\sim ", normal_tex(m$x, paste0("\\frac{1}{r^{2}} \\, ", A, " \\left(\\lambda \\kappa \\, \\mathbf{I} + \\left(\\lambda^{2} - \\lambda \\kappa\\right) e \\, e^{\\top}\\right) ", A, "^{\\top}"))),
                   paste0("g &= ", A, "^{\\top} \\, ", grad(m), ", \\quad e = \\frac{g}{\\left\\|g\\right\\|}, \\quad r = \\max\\left\\{1, \\left\\|g\\right\\|\\right\\}")),
         where = c(where_item("\\lambda", argument(a, "lambda"), w, if (is.null(m$adapted)) "the scale along the gradient" else "the scale along the gradient, at the start"), where_item("\\kappa", argument(a, "kappa"), w)),
         text = c(paste0("This is the Hop proposal with a local metric (HopHess; Ludkin and Sherlock, 2023). $e = 0$ if $g = 0$. ", gradient_note(m), " The proposal back from $", m$y, "$ has $A$, $g$ and $r$ at $", m$y, "$."), hessian_metric_text(m, smallest, w, TRUE)), ratio = "density"))
  }
  list(lines = c(paste0(m$y, " &\\sim ", normal_tex(m$x, "\\frac{1}{r^{2}} \\, L \\left(\\lambda \\kappa \\, \\mathbf{I} + \\left(\\lambda^{2} - \\lambda \\kappa\\right) e \\, e^{\\top}\\right) L^{\\top}")),
                 paste0("g &= L^{\\top} \\, ", grad(m), ", \\quad e = \\frac{g}{\\left\\|g\\right\\|}, \\quad r = \\max\\left\\{1, \\left\\|g\\right\\|\\right\\}")),
       where = c(where_item("\\lambda", argument(a, "lambda"), w, if (is.null(m$adapted)) "the scale along the gradient" else "the scale along the gradient, at the start"), where_item("\\kappa", argument(a, "kappa"), w),
                 if (identical(m$adapted, "the particles")) "$C$, set from the particles as described below" else if (is.null(cov)) "$C$: $\\mathbf{I}$ (default)" else where_item("C", cov, w, covariance = TRUE)),
       text = paste0("This is the Hop proposal (Ludkin and Sherlock, 2023). $L$ is the lower Cholesky factor of $C$ ($C = L L^{\\top}$), and $e = 0$ if $g = 0$. ", gradient_note(m)), ratio = "density")
}

pcn_mala_template <- function(a, m, w)
  list(lines = c(paste0(m$y, " &= \\mu + \\frac{2 - \\delta}{2 + \\delta} \\left(", m$x, " - \\mu\\right) + \\frac{2 \\delta}{2 + \\delta} \\left(S \\, ", grad(m), " + ", m$x, " - \\mu\\right) + \\frac{\\sqrt{8 \\delta}}{2 + \\delta} \\, \\epsilon"), "\\epsilon &\\sim \\mathcal{N}\\left(0, S\\right)"),
       where = c(where_item("\\delta", argument(a, "delta"), w, "the step size"), where_item("\\mu", argument(a, "mean"), w), where_item("S", argument(a, "cov"), w, covariance = TRUE)),
       text = paste0("$\\mathcal{N}\\left(\\mu, S\\right)$ is meant to be the distribution of $", m$x, "$ in the model. ", gradient_note(m)), ratio = "density")

# --- discrete variables --------------------------------------------------------------------------------

discrete_gradient_template <- function(a, m, w)
{
  one = a$name == "gibbs_with_gradients"
  onehot = m$entry$onehot
  x = m$x
  g = paste0("\\partial_{i} \\log ", m$target, bracketed(x))
  if (is.null(onehot))
    list(lines = c(paste0("D_{i} &= \\left(1 - 2 ", x, "_{i}\\right) \\, ", g), if (one) "\\rho_{i} &= \\frac{e^{D_{i} / 2}}{\\sum_{k} e^{D_{k} / 2}}" else "\\rho_{i} &= \\frac{1}{1 + \\exp\\left(-\\frac{D_{i}}{2} + \\frac{1}{2 \\alpha}\\right)}"),
         where = if (!one) where_item("\\alpha", argument(a, "step"), w, "the step size"),
         text = c(paste0("The elements of $", x, "$ are 0 or 1, and $\\partial_{i}$ is the derivative of the log target in element $i$, as if $", x, "$ were continuous, so that $D_{i}$ approximates the change that flipping element $i$ makes."),
                  if (one) paste0("One element is flipped: $", m$y, " = ", x, "$, except that $", m$y, "_{i} = 1 - ", x, "_{i}$ for one $i$, drawn with probabilities $\\rho_{i}$. So $q\\left(", m$y, " \\mid ", x, "\\right) = \\rho_{i}$, and $q\\left(", x, " \\mid ", m$y, "\\right)$ is the $\\rho_{i}$ of the same $i$ at $", m$y, "$.")
                  else paste0("Each element is flipped independently, $", m$y, "_{i} = 1 - ", x, "_{i}$ with probability $\\rho_{i}$. So $q\\left(", m$y, " \\mid ", x, "\\right) = \\prod_{i} \\rho_{i}^{1\\left\\{", m$y, "_{i} \\ne ", x, "_{i}\\right\\}} \\left(1 - \\rho_{i}\\right)^{1\\left\\{", m$y, "_{i} = ", x, "_{i}\\right\\}}$.")),
         ratio = "density")
  else
    list(lines = c(paste0("D_{ik} &= G_{ik} - G_{i, ", x, "_{i}}"), if (one) "\\rho_{ik} &\\propto e^{D_{ik} / 2}, \\quad k \\ne " %+% x %+% "_{i}" else paste0("\\rho_{ik} &\\propto \\exp\\left(\\frac{D_{ik}}{2} - \\frac{1}{2 \\alpha} \\, 1\\left\\{k \\ne ", x, "_{i}\\right\\}\\right)")),
         where = if (!one) where_item("\\alpha", argument(a, "step"), w, "the step size"),
         text = c(paste0("The elements of $", x, "$ are categories $1, \\ldots, ", number_tex(onehot$categories), "$. $G_{ik}$ is the derivative of the log target in $h_{ik}$, when element $i$ is written as the vector $h_{i}$ with a 1 at its category and 0 elsewhere, so that $D_{ik}$ approximates the change from giving element $i$ the category $k$."),
                  if (one) paste0("One element is changed: the pair $\\left(i, k\\right)$ is drawn with probabilities $\\rho_{ik}$, which sum to 1 over all pairs with $k \\ne ", x, "_{i}$, and $", m$y, "_{i} = k$. $q\\left(", m$y, " \\mid ", x, "\\right)$ is this $\\rho_{ik}$.")
                  else paste0("Each element is drawn independently, $", m$y, "_{i} = k$ with probability $\\rho_{ik}$, where $\\sum_{k} \\rho_{ik} = 1$ for each $i$. $q\\left(", m$y, " \\mid ", x, "\\right)$ is the product of these probabilities.")),
         ratio = "density")
}

grid_items <- function(values, w)
  if (length(values) <= w$max_values) paste0("$", paste(vapply(values, number_tex, character(1)), collapse = ", "), "$") else paste0(length(values), " values from $", number_tex(values[1]), "$ to $", number_tex(values[length(values)]), "$")
grid_template <- function(a, m, w)
{
  weights = argument(a, "log_weights")
  list(lines = paste0(m$y, " &\\sim \\operatorname{Grid}\\left(v, \\ell\\right)"),
       where = c("$\\operatorname{Grid}\\left(v, \\ell\\right)$, the distribution on the values $v_{k}$ with probabilities proportional to $e^{\\ell_{k}}$", paste0("$v$: ", grid_items(argument(a, "values"), w)), where_item("\\ell", weights, w)))
}
grid_rw_template <- function(a, m, w)
  list(lines = paste0(m$y, " &= v_{k \\pm 1}, \\quad \\text{each with probability } \\tfrac{1}{2}, \\text{ for } ", m$x, " = v_{k}"), where = paste0("$v_{1} < v_{2} < \\ldots$, the grid: ", grid_items(sort(argument(a, "values")), w)),
       text = paste0("At an end of the grid, a step off it leaves $", m$y, " = ", m$x, "$."), ratio = "symmetric")

# --- acceptance steps of their own ----------------------------------------------------------------------

# multiple_try(q, ...), after the proposal has been written
multiple_try_text <- function(s, m, w, symmetric)
{
  document = w$document
  x = m$x
  y = m$y
  pi = function(at) paste0(m$target, bracketed(at))
  extra = setdiff(names(s), c("tries", "threshold", "max_tries", "asymmetric", "parallel"))
  if (length(extra) > 0)
    not_described(paste("multiple_try has the setting", extra[1]))
  if (is.null(s$threshold))
  {
    n = number_tex(s$tries)
    omega = function(at, from) paste0("\\omega\\left(", at, " \\mid ", from, "\\right)")
    return(c(document$paragraph(paste0("Multiple-try Metropolis (Liu, Liang and Wong, 2000): this proposal is used many times. Points are weighed by $", omega("b", "a"), " = ", if (symmetric) paste0(pi("b"), "$.") else paste0(pi("b"), " / q\\left(b \\mid a\\right)$, with $q$ the density of the proposal."))),
      document$steps(list(paste0("Draw $y_{1}, \\ldots, y_{", n, "}$ independently from the proposal at $", x, "$."), paste0("Set $", y, "$ to one of them, $y_{j}$ with probability proportional to $", omega("y_{j}", x), "$. If all the weights are 0, $", x, "$ keeps its value and the move ends."),
                          paste0("Draw $z_{1}, \\ldots, z_{", number_tex(s$tries - 1), "}$ independently from the proposal at $", y, "$, and set $z_{", n, "} = ", x, "$."),
                          paste0("With probability $\\alpha$, $", x, " \\leftarrow ", y, "$; otherwise $", x, "$ keeps its value."))),
      document$display(c(paste0("R &= \\frac{\\sum_{j = 1}^{", n, "} ", omega("y_{j}", x), "}{\\sum_{j = 1}^{", n, "} ", omega("z_{j}", y), "}"), "\\alpha &= \\min\\left\\{1, R\\right\\}"))))
  }
  N = number_tex(s$max_tries)
  rule = function(points, from) paste0("the first $k \\ge 2$ with $\\sum_{j \\le k} ", pi(paste0(points, "_{j}")), " \\ge ", number_tex(s$threshold), " \\, ", pi(from), "$, or $k = ", N, "$ if there is none before")
  c(document$paragraph("Multiple-try Metropolis with a random number of tries (Andrieu, Lee and Livingstone, 2020): this proposal, which is symmetric, is used until a rule stops it."),
    document$steps(list(paste0("Draw $y_{1}, y_{2}, \\ldots$ one after another, independently, from the proposal at $", x, "$, and stop at $n$: ", rule("y", x), "."),
                        paste0("Set $", y, " = y_{l}$, with $l$ one of $1, \\ldots, n - 1$, drawn with probability proportional to $", pi("y_{l}"), "$. If these are all 0, $", x, "$ keeps its value and the move ends."),
                        paste0("Set $z_{1} = ", x, "$, draw $z_{2}, z_{3}, \\ldots$ in the same way from the proposal at $", y, "$, and stop at $m$: ", rule("z", y), "."),
                        "Draw $r$ uniformly from $1, \\ldots, m - 1$. Exchange $y_{1}$ with $y_{l}$ in the first list, and $z_{1}$ with $z_{r}$ in the second. If the rule would now stop either list at another place than before, the move is rejected.",
                        paste0("With probability $\\alpha$, $", x, " \\leftarrow ", y, "$; otherwise $", x, "$ keeps its value."))),
    document$display(c(paste0("R &= \\frac{m - 1}{n - 1} \\, \\frac{\\sum_{j = 1}^{n - 1} ", pi("y_{j}"), "}{\\sum_{j = 1}^{m - 1} ", pi("z_{j}"), "}"), "\\alpha &= \\min\\left\\{1, R\\right\\}")))
}

# delayed_rejection(q1, q2, ...), after the first proposal has been written
delayed_rejection_text <- function(s, m, w, adaptors)
{
  document = w$document
  extra = setdiff(names(s), c("second", "stages", "adapted"))
  if (length(extra) > 0)
    not_described(paste("delayed_rejection has the setting", extra[1]))
  x = m$x
  K = length(s$stages) + 1
  later = unlist(lapply(seq_along(s$stages), function(j)
  {
    node = s$stages[[j]]
    a = bound_arguments(node, "mh_proposal", w$constants)
    template = proposal_templates[[a$name]]
    if (is.null(template))
      not_described(paste("a stage of it is", a$name))
    own = list2env(as.list(m))
    own$type = a$name
    own$y = paste0("y_{", j + 1, "}")
    p = template(a, own, w)
    unused_arguments(a)
    if (!(p$ratio %in% c("symmetric", "density")) || !is.null(own$batch))
      not_described(paste("a stage of it is", a$name))
    c(document$paragraph(paste0("Proposal of stage ", j + 1, ", ", document$code(a$name), " (its letters are its own):")), document$display(p$lines), if (length(p$where) > 0) document$items(p$where), unlist(lapply(p$text, document$paragraph)))
  }))
  pi = function(at) paste0(m$target, bracketed(at))
  general = "\\alpha_{j}\\left(z_{0}, \\ldots, z_{j}\\right) &= \\min\\left\\{1, \\frac{" %+% pi("z_{j}") %+% "}{" %+% pi("z_{0}") %+%
    "} \\prod_{i = 1}^{j} \\frac{q_{i}\\left(z_{j - i} \\mid z_{j}\\right)}{q_{i}\\left(z_{i} \\mid z_{0}\\right)} \\prod_{i = 1}^{j - 1} \\frac{1 - \\alpha_{i}\\left(z_{j}, z_{j - 1}, \\ldots, z_{j - i}\\right)}{1 - \\alpha_{i}\\left(z_{0}, z_{1}, \\ldots, z_{i}\\right)}\\right\\}"
  c(later, document$paragraph(paste0("Delayed rejection (Tierney and Mira, 1999; Green and Mira, 2001), in at most ", K, " stages. Write $y_{1}$ for the $", m$y, "$ of the first proposal, and $q_{j}\\left(\\cdot \\mid \\cdot\\right)$ for the density of the proposal of stage $j$. All of them start from $", x, "$.")),
    document$steps(list(list(paste0("For $j = 1, \\ldots, ", K, "$:"), paste0("Draw $y_{j}$ from $q_{j}\\left(\\cdot \\mid ", x, "\\right)$."),
                                                                          paste0("With probability $\\alpha_{j}\\left(", x, ", y_{1}, \\ldots, y_{j}\\right)$, $", x, " \\leftarrow y_{j}$ and the move ends.")), paste0("If no stage accepts, $", x, "$ keeps its value."))),
    document$paragraph("The probabilities are, for a list of points $z_{0}, \\ldots, z_{j}$,"), document$display(general),
    document$paragraph("which for $j = 1$ is the usual one, and for $j > 1$ uses the probabilities of the earlier stages along the list and along its reverse. If one of those along the reverse is 1, $\\alpha_{j} = 0$."),
    if (length(adaptors) > 0) document$paragraph("In the adaptation below, $\\alpha_{n}$ and the proposed point are those of the first stage. It is the first proposal that is adapted. After each update, a later stage with a normal random walk or Langevin proposal has its covariance matrix (that of the whole step) set to a multiple of the first proposal's. The multiple is the ratio of the averages of their diagonals just after the first update."))
}

# delayed acceptance: the stages of screen = [...], in place of the acceptance step
screen_text <- function(entry, prefix, m, w, ratio, rule, last = NULL)
{
  document = w$document
  used = factor_numbers(entry, paste0(prefix, "_factor_index"))
  if (is.null(used))
    used = w$target_factors
  used = setdiff(used, factor_numbers(entry, paste0(prefix, "_cut_factor_index")))
  sets = lapply(entry$screen, as.integer)
  if (!identical(entry$screen_prior, FALSE))
    sets[[1]] = union(used[vapply(w$factors[used], is_prior_factor, logical(1))], sets[[1]])
  sets = c(sets, list(used))
  surrogates = setdiff(unlist(sets), w$target_factors)
  fitted = Filter(function(k) !is.null(w$factors[[k]]$fitted_surrogate), surrogates)
  if ((length(fitted) > 0) && !w$smc && !identical(w$run_name, "MCMC"))
    stop("write_algorithm: fitted(...) surrogates are for MCMC() and SMC(), so the run would stop.", call. = FALSE)
  if (w$smc && !identical(w$sequence$objective, "likelihood"))
    not_described("delayed acceptance, with annealing for optimisation")
  K = length(sets)
  new = setdiff(surrogates, w$surrogates_written)
  items = vapply(new, function(k) paste0("$", factor_symbol(w$factor_names[k]), "$: ", describe_factor(k, w)), character(1))
  w$surrogates_written = c(w$surrogates_written, new)
  estimated = intersect(surrogates, w$estimated_factors)
  # (one that shares its random numbers with another factor is not made again on its own)
  paired = Filter(function(k) !is.null(seeds_partner(k, w)), surrogates)
  if (isTRUE(entry$screen_refresh) && (length(paired) > 0))
    stop("write_algorithm: refresh = true does not go with a surrogate that shares its random numbers with another factor (sbi(..., seeds = ...)), so the run would stop.", call. = FALSE)
  refreshed = if (isTRUE(entry$screen_refresh)) surrogates else if (is.null(entry$screen_refresh) && !w$smc) setdiff(estimated, paired) else integer(0)
  D = function(k, at) paste0("D_{", k, "}", bracketed(at))
  q = if (ratio == "symmetric") "" else paste0(" \\, \\frac{q", if (ratio == "independent") bracketed(m$x) else bracketed(paste0(m$x, " \\mid ", m$y)), "}{q", if (ratio == "independent") bracketed(m$y) else bracketed(paste0(m$y, " \\mid ", m$x)), "}")
  # (a move on a transformed scale: the change of variables is in the first stage)
  scaled = m$x != m$own
  jacobian = if (scaled) paste0(" \\, \\frac{\\left|\\det \\partial ", m$own, "' / \\partial ", m$y, "\\right|}{\\left|\\det \\partial ", m$own, " / \\partial ", m$x, "\\right|}") else ""
  each = function(k) gsub("R", paste0("R_{", k, "}"), rule$tex, fixed = TRUE)
  c(if (length(new) > 0) c(document$paragraph(paste0("The move uses ", if (length(new) == 1) "a surrogate, which is" else "surrogates, which are", " not part of the target:")), document$items(items)),
    document$paragraph(paste0("Delayed acceptance (Christen and Fox, 2005), in ", K, " stages", if (nzchar(rule$name)) paste0(", each by ", rule$name) else "", ". Let $D_{k}$ be the product of the factors of stage $k$:")),
    document$items(vapply(seq_len(K), function(k) paste0("$D_{", k, "}$: ", if (w$smc && (k == K) && setequal(used, w$target_factors)) "$\\gamma_{t}$" else factor_list(sets[[k]], w)), character(1))),
    if (w$smc) document$paragraph(paste0("The factors of the target in these products are as they are in $\\gamma_{t}$, with the same powers", if (length(surrogates) > 0) paste0(". ", screen_powers(surrogates, w, TRUE)) else ".")),
    document$display(c(paste0("R_{1} &= \\frac{", D(1, m$y), "}{", D(1, m$x), "}", jacobian, q), paste0("R_{k} &= \\frac{", D("k", m$y), "}{", D("k", m$x), "} \\, \\frac{", D("k - 1", m$x), "}{", D("k - 1", m$y), "}", if (is.null(last) || (K > 2)) "" else paste0(" \\, ", last), ", && k = ", if (K == 2) "2" else paste0("2, \\ldots, ", K)))),
    if (!is.null(last)) document$paragraph(paste0(if (K > 2) paste0("$R_{", K, "}$ is also multiplied by $", last, "$, the estimate above. ") else "", "So $", last, "$ is needed only at the last stage, and the draws for it are made only for a proposal that has passed the others.")),
    document$steps(list(paste0("For $k = 1, \\ldots, ", K, "$: find $R_{k}$, and with probability $1 - \\alpha_{k}$, $\\alpha_{k} = ", each("k"), "$, reject the proposal: $", m$x, "$ keeps its value, and no later stage is needed."), paste0("If every stage has been passed, $", m$x, " \\leftarrow ", m$y, "$."))),
    if (scaled) document$paragraph(paste0("$", m$own, "$ and $", m$own, "'$ are the values on the model's scale that $", m$x, "$ and $", m$y, "$ stand for, and $D_{k}$ is found at them.")),
    if (nzchar(q)) document$paragraph("$q$ is the density of the proposal."),
    if (length(estimated) > 0) document$paragraph(paste0("The value of ", factor_list(estimated, w), " is an estimate, made for the proposed point at its stage, and kept with the point if that is accepted.")),
    if (w$smc && (length(estimated) > 0)) document$paragraph(paste0("Each of the first particles is given an estimate too, which stays with the particle when that is resampled", if (length(refreshed) == 0) ", and is not made again until a proposal is accepted" else "", ".")),
    if (length(fitted) > 0) fitted_surrogate_text(fitted, w),
    if (!is.null(entry$screen_pass)) screen_pass_text(entry$screen_pass, m, w, q),
    if (length(refreshed) > 0) document$paragraph(paste0("At the start of every iteration of the chain, before its first move, the value of ", factor_list(refreshed, w), " at the current point is ", if (all(refreshed %in% estimated)) "estimated again, with new random numbers." else "found again (with new random numbers, for an estimate).")))
}

# --- delayed acceptance inside SMC ------------------------------------------------------

# how the surrogates among the factors enter at a target of an annealing sequence
screen_powers <- function(numbers, w, sentence = FALSE)
{
  surrogates = setdiff(numbers, w$target_factors)
  if (length(surrogates) == 0)
    return(if (sentence) "" else ", each as it is in $\\gamma_{t}$")
  text = unlist(lapply(surrogates, function(k)
  {
    f = paste0("$", factor_symbol(w$factor_names[k]), "$")
    lik = w$factors[[k]]$surrogate_for
    powers = isTRUE(w$sequence$name %in% c("annealing", "tempering"))
    if (powers && !is.null(lik) && (lik %in% w$sequence$raised))
      paste0(f, " is raised to the same power as $", factor_symbol(w$factor_names[lik]), "$")
    else if (powers)
      paste0(f, " is not raised to a power")
    else if (identical(w$sequence$name, "data"))
      paste0(f, " does not change along the sequence")
  }))
  if (length(text) == 0)
    return(if (sentence) "" else ", each as it is in $\\gamma_{t}$")
  if (sentence) paste0(paste(text, collapse = ", and "), ".") else paste0(" (those of the target as they are in $\\gamma_{t}$; ", paste(text, collapse = ", and "), ")")
}

# surrogate s = fitted(lik, variables = [...])
fitted_surrogate_text <- function(fitted, w)
  unlist(lapply(fitted, function(k)
  {
    f = factor_symbol(w$factor_names[k])
    lik = factor_symbol(w$factor_names[w$factors[[k]]$surrogate_for])
    symbols = vapply(w$factors[[k]]$fitted_surrogate$variables, symbol_of, character(1), w = w)
    B = if (is.null(w$recipe$mcmc_burn_in)) 0 else w$recipe$mcmc_burn_in
    c(w$document$paragraph(paste0(if (w$smc) paste0("$", f, "$ is fitted to the values of $\\log ", lik, "$ (without its power) at the particles at each target, before they are resampled. Every particle counts once, whatever its weight. With")
                                  else paste0("$", f, "$ is fitted along the chain. After each iteration $n", if (B > 0) " \\le B" else "", "$ the state of the chain, $X_{n}$, is put on a list. When $n$ is a power of 2 ($n = 1, 2, 4, 8, \\ldots$), $", f, "$ is then fitted to the values of $\\log ", lik, "$ at all the states on the list. With"), " $z$ the $d$ elements of $", paste(symbols, collapse = "$, $"), "$ in one vector, it is")),
      w$document$display(c(paste0("\\log ", f, "\\left(X\\right) &= \\phi\\left(z\\right)^{\\top} c"),
                           "\\phi\\left(z\\right) &= \\left(1, z_{1}, \\ldots, z_{d}, z_{1} z_{1}, z_{1} z_{2}, \\ldots, z_{d} z_{d}\\right)^{\\top}",
                           "c &= \\left(F^{\\top} F + \\delta \\mathbf{I}\\right)^{-1} F^{\\top} l",
                           "\\delta &= 10^{-8} \\max\\left\\{1, \\frac{1}{p} \\sum_{j} \\left(F^{\\top} F\\right)_{jj}\\right\\}")),
      w$document$paragraph(paste0("with a row $\\phi\\left(z_{i}\\right)^{\\top}$ of $F$ and an element $l_{i} = \\log ", lik, "\\left(X_{i}\\right)$ of $l$ for each ", if (w$smc) "particle" else "state", " where this is finite, and $p = 1 + d + d \\left(d + 1\\right) / 2$ columns. If there are fewer than $2 p$ rows $c$ is not changed, and $", f, " = 1$ until the first fit.", if (w$smc) "" else " After each fit the value at the current state is found again.")),
      if (!w$smc) w$document$paragraph(paste0(if (B > 0) "After the burn-in the fit stays as it is, so each iteration that is stored leaves the target invariant." else "As there is no burn-in, the fits go on, ever more rarely, and the chain has the target as its limit, as an adaptive chain does.",
                                              if (isTRUE(w$chains > 1)) paste0(" The chains are run one after another, each with a list of its own, but a chain starts with the $c$ that the one before it left. The value of $", f, "$ at its starting point is 1 until a proposal is accepted or $", f, "$ is fitted.") else "")))
  }))

# smc_adapt = pass(eps, A): the tolerance of the first stage, chosen from the particles
screen_pass_text <- function(pass, m, w, q)
{
  document = w$document
  A = number_tex(pass$passing)
  code = document$code(pass$variable)
  c(document$paragraph(paste0("The tolerance $\\epsilon$ of the first stage, the value of ", code, ", is chosen from the particles at each target, after they are resampled and before the moves:")),
    document$steps(Filter(Negate(is.null), list(
      paste0("For each particle $i$, independently: draw $Y_{i}$ from the proposal of this move at $X_{i}$, and simulate the data of the first stage there."),
      paste0("Let $\\alpha_{1, i}\\left(\\epsilon\\right) = \\min\\left\\{1, R_{1}\\right\\}$ for the proposal $Y_{i}$ from $X_{i}$, with the simulations of both compared with the data at the tolerance $\\epsilon$ (no new ones are made)."),
      paste0("Set $\\epsilon$ to the smallest value with $\\sum_{i} \\alpha_{1, i}\\left(\\epsilon\\right) \\ge ", A, "$, the expected number of particles that pass, found like this: double $1$ until the sum is at least $", A, "$ (or $\\epsilon \\ge 10^{12}$), and then halve the interval from $0$ to that value 60 times, keeping the upper end."),
      if (isTRUE(pass$reuse)) "Use $Y_{i}$ as the first proposal of particle $i$: accept or reject it by the stages above. The iterations of the moves follow."
      else "The $Y_{i}$ are not used again."))),
    if (isTRUE(pass$reuse)) document$paragraph("As $\\epsilon$ depends on the proposals that are decided with it, this first use of the move does not leave $\\gamma_{t}$ exactly invariant."))
}

# the steps of the sampler that prepare the screens: which = "fit" (before the resampling) or "pass" (after it)
screen_step <- function(recipe, which)
{
  entries = unlist(recipe[move_kinds], recursive = FALSE)
  if (which == "pass")
    return(if (any(vapply(entries, function(e) is.list(e) && !is.null(e$screen_pass), logical(1)))) "Choose the tolerance of the first stage of the moves with delayed acceptance, as described with each." else NULL)
  read = unlist(lapply(entries, function(e) if (is.list(e)) unlist(e$screen)))
  if (any(vapply(as.integer(read), function(k) !is.null(recipe$factor[[k]]$fitted_surrogate), logical(1)))) "Fit the surrogates of the moves with delayed acceptance, as described with each." else NULL
}

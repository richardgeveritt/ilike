# write_algorithm(): metric = hierarchical(...) of hmc, nuts and langevin, with the adaptor
# that learns it, score_fit; the adaptor spsa; and the adaptation of the named parameters of
# a proposal written by the user, by acceptance_rate or by a function of the file. Written
# from HierarchicalMetric, HMCProposalKernel::hierarchical_step(), NoUTurnMCMC,
# LangevinProposalKernel, ScoreFitAdaptor, SPSAAdaptor and ProposalParameterAdaptor (src/).

# --- a metric that depends on the position --------------------------------------------------------

metric_moves <- c("hmc", "nuts", "langevin")

# the masses, as list(lines, where, text): M_{b, i} for element i of block b
metric_pieces <- function(m, w, point = "x")
{
  blocks = m$entry$hierarchical$blocks
  fitted = identical(m$adapted, "score_fit")
  moved = variable_names(m$entry[[m$kind]]$variables)
  one_variable = length(moved) == 1
  # (a variable of a transformed move is read on the move's scale)
  scaled = vapply(m$entry$transform, function(t) t$variable, character(1))
  name_tex = function(v) if (v %in% scaled) paste0("z_{", symbol_of(v, w), "}") else symbol_of(v, w)
  given = character(0)
  feature_tex = function(f, b, t, k)
    if (as.character(f$kind) == "4")
    {
      h = paste0("h_{", b, if (length(blocks[[b]]$terms) > 1) paste0(", ", t) else "", ", ", k, "}")
      reads = as.character(unlist(f$reads))
      given <<- c(given, paste0("$", h, "$ is the value of the expression that the file gives as feature ", k, if (length(blocks[[b]]$terms) > 1) paste0(" of term ", t) else "", " of block ", b, " (for element $i$, if $i$ is in it)."))
      paste0(h, bracketed(paste(vapply(reads, name_tex, character(1)), collapse = ", ")))
    }
    else switch(as.character(f$kind), "0" = number_tex(f$value), "1" = paste0("{", name_tex(f$variable), "}_{", f$element + 1, "}"), "2" = paste0("{", name_tex(f$variable), "}_{i}"), "3" = name_tex(f$variable),
           not_described("its metric has a feature of a kind that is not known"))
  lines = character(0)
  starts = character(0)
  members = character(0)
  for (b in seq_along(blocks))
  {
    terms = blocks[[b]]$terms
    parts = vapply(seq_along(terms), function(t)
    {
      features = vapply(seq_along(terms[[t]]$features), function(k) feature_tex(terms[[t]]$features[[k]], b, t, k), character(1))
      phi = as.numeric(terms[[t]]$phi)
      if (fitted)
      {
        starts <<- c(starts, paste0("$\\varphi_{", b, ", ", t, ", i} = ", if (length(phi) == 1) number_tex(phi) else bracketed(paste(vapply(phi, number_tex, character(1)), collapse = ", ")), "$"))
        return(paste0("\\exp\\left(", paste0("\\varphi_{", b, ", ", t, ", i, ", seq_along(features), "}", ifelse(features == "1", "", paste0(" \\, ", features)), collapse = " + "), "\\right)"))
      }
      keep = phi != 0
      if (!any(keep))
        return("1")
      factor = vapply(which(keep), function(k) if (features[k] == "1") number_tex(phi[k]) else if (phi[k] == 1) features[k] else if (phi[k] == -1) paste0("-", features[k]) else paste0(number_tex(phi[k]), " \\, ", features[k]), character(1))
      paste0("\\exp\\left(", gsub("+ -", "- ", paste(factor, collapse = " + "), fixed = TRUE), "\\right)")
    }, character(1))
    lines = c(lines, paste0("M_{", b, ", i}", bracketed(point), " &= ", paste(parts, collapse = " + ")))
    members = c(members, paste0("block ", b, " is $", if (length(blocks[[b]]$variables) == 1) name_tex(blocks[[b]]$variables[[1]]) else bracketed(paste(vapply(blocks[[b]]$variables, name_tex, character(1)), collapse = ", ")), "$"))
  }
  list(lines = lines, number = length(blocks),
       text = c(paste0("The elements of $", m$x, "$ are in ", length(blocks), " blocks: ", paste(members, collapse = ", "), ". $M", bracketed(point), "$ is a diagonal matrix, with $M_{b, i}", bracketed(point), "$ for element $i$ of block $b$. It is found with the values that the variables in its formula have at the point $", point, "$, and does not depend on block $b$ itself."), unique(given),
                if (length(scaled) > 0) paste0("($", paste(unique(vapply(scaled, name_tex, character(1))), collapse = "$, $"), "$ is the variable of that name on the transformed scale.)"),
                if (fitted) paste0("At the start ", paste(starts, collapse = ", "), " for every element $i$.")))
}

# one step of size e of the dynamics under this metric, as a list of steps
metric_step <- function(pieces, m, e)
{
  K = pieces$number
  order = c(if (K > 1) K:2, 1, if (K > 1) 2:K)
  c(paste0("$r \\leftarrow r + \\frac{", e, "}{2} \\left(", grad(m, "x"), " - \\frac{1}{2} \\nabla \\log \\left|M\\left(x\\right)\\right|\\right)$."),
    paste0("For $b = ", paste(order, collapse = ", "), "$ in this order, with $h = ", if (K > 1) paste0(e, " / 2$, except that $h = ", e, "$ for $b = 1$:") else paste0(e, "$:"),
           " $x_{b} \\leftarrow x_{b} + h \\, M_{b}\\left(x\\right)^{-1} r_{b}$ and $r \\leftarrow r + \\frac{h}{2} \\sum_{i} \\frac{r_{b, i}^{2}}{M_{b, i}\\left(x\\right)} \\, \\nabla \\log M_{b, i}\\left(x\\right)$."),
    paste0("$r \\leftarrow r + \\frac{", e, "}{2} \\left(", grad(m, "x"), " - \\frac{1}{2} \\nabla \\log \\left|M\\left(x\\right)\\right|\\right)$."))
}
metric_energy <- function(m) c("r_{0} &\\sim \\mathcal{N}\\left(0, M\\left(x_{0}\\right)\\right)",
                               paste0("H\\left(x, r\\right) &= -\\log ", m$target, "\\left(x\\right) + \\tfrac{1}{2} \\, r^{\\top} M\\left(x\\right)^{-1} r + \\tfrac{1}{2} \\log \\left|M\\left(x\\right)\\right|"))

metric_templates <- list(
  hmc = function(a, m, w)
  {
    if (argument(a, "chances") > 0 || (argument(a, "sampling") != "end"))
      stop("write_algorithm: metric = hierarchical is not for hmc with chances or sampling = multinomial, so the run would stop.", call. = FALSE)
    if (!is_given(a, "steps"))
      not_described("its trajectory has a length, with a metric that depends on the position")
    pieces = metric_pieces(m, w)
    jitter = argument(a, "jitter")
    e = if (jitter > 0) "e" else "\\varepsilon"
    argument(a, "mass")
    list(lines = c(if (jitter > 0) "e &\\sim \\mathcal{U}\\left(\\varepsilon \\left(1 - j\\right), \\varepsilon \\left(1 + j\\right)\\right)", paste0("x_{0} &= ", m$x), metric_energy(m), pieces$lines),
         where = c(where_item("\\varepsilon", argument(a, "step"), w, if (is.null(m$adapted)) "the step size" else "the step size, at the start"), where_item("L", argument(a, "steps"), w, "the number of steps"), if (jitter > 0) where_item("j", jitter, w)),
         text = c(pieces$text, "$\\nabla$ is the gradient in $x$, and $x_{b}$, $r_{b}$ and $M_{b}$ are the parts of $x$, $r$ and $M$ for block $b$."),
         steps_head = paste0("Set $\\left(x, r\\right) = \\left(x_{0}, r_{0}\\right)$ and make these changes $L$ times (Kailas, Vihola and Wallin, 2026):"), steps = metric_step(pieces, m, e),
         steps_end = paste0("The result is $\\left(x_{L}, r_{L}\\right)$, and the proposal is $", m$y, " = x_{L}$."),
         ratio = paste0("\\exp\\left(H", bracketed("x_{0}, r_{0}"), " - H", bracketed("x_{L}, r_{L}"), "\\right)"))
  },
  nuts = function(a, m, w)
  {
    argument(a, "mass")
    pieces = metric_pieces(m, w)
    p = proposal_templates$nuts(a, m, w)
    p$lines = c(paste0("x_{0} &= ", m$x), metric_energy(m), pieces$lines)
    p$where = p$where[!startsWith(p$where, "$C$")]
    leap = grep("A leapfrog step of size $e$ takes", p$text, fixed = TRUE)
    turn = grep("where $v = C r$", p$text, fixed = TRUE)
    if ((length(leap) != 1) || (length(turn) != 1))
      stop("write_algorithm: the text of nuts has changed; metric_templates needs the same change.", call. = FALSE)
    p$text[leap] = paste("A leapfrog step of size $e$ changes $\\left(x, r\\right)$ like this (Kailas, Vihola and Wallin, 2026):", paste0("(", 1:3, ") ", metric_step(pieces, m, "e"), collapse = " "))
    p$text[turn] = sub("$v = C r$", "$v = M\\left(x\\right)^{-1} r$", p$text[turn], fixed = TRUE)
    p$text = c(pieces$text, p$text)
    p
  },
  langevin = function(a, m, w)
  {
    argument(a, "cov")
    for (flag in c("proximal", "expanded_mean"))
      if (isTRUE(argument(a, flag)))
        not_described("langevin has two metrics")
    if (!identical(m$unadjusted, TRUE) && is_given(a, "spsa_c"))
      not_described("its gradient is estimated from values of the target, under an acceptance step")
    pieces = metric_pieces(m, w, m$x)
    F = sampler_gradient(a, m, w)
    at = bracketed(m$x)
    list(lines = c(F$lines, paste0(m$y, " &\\sim ", normal_tex(paste0(m$x, " + \\frac{s}{2} \\, M", at, "^{-1} \\, ", F$symbol), paste0("s \\, M", at, "^{-1}"))), pieces$lines),
         where = c(where_item("s", argument(a, "scale"), w, "the factor multiplying the covariance", !is_given(a, "scale")), F$where), text = c(pieces$text, F$text), ratio = "density")
  })

# (in SMC the same fit is made to the particles, without the step: score_fit_from_particles)
score_fit_template <- function(a, m, w, particles = FALSE)
{
  if (is.null(m$entry$hierarchical))
    stop("write_algorithm: score_fit() learns metric = hierarchical(...), which this move does not have, so the run would stop.", call. = FALSE)
  argument(a, "passes")
  step = isTRUE(argument(a, "step")) && !particles
  kesten = argument(a, "step_rule") == "kesten"
  upper = isTRUE(argument(a, "upper"))
  centre = isTRUE(argument(a, "centre"))
  clip = isTRUE(argument(a, "clip"))
  precondition = isTRUE(argument(a, "precondition"))
  floor_at = argument(a, "step_floor")
  quantile = argument(a, "quantile")
  n0 = argument(a, "n0")
  rate = argument(a, "rate")
  constant = vapply(m$entry$hierarchical$blocks, function(b) all(vapply(b$terms, function(t) all(vapply(t$features, function(f) f$kind == 0, logical(1))), logical(1))), logical(1))
  learnt = if (upper) seq_along(constant) else which(!constant)
  # the step size
  gain = if (step) adaptation_gain(a, w)
  target = if (step) adaptation_target(a, m, w)
  if (particles)
    for (name in c("target", "kappa", "C"))
      argument(a, name)
  floor_text = if (step && (floor_at > 0)) (if (m$type == "langevin") paste0("$s$ is not let below $", number_tex(floor_at), "^{2}$ times its first value.") else paste0("The step size is not let below $", number_tex(floor_at), "$ times its first value.", if (kesten) " (Both $\\log \\varepsilon$ and $\\xi$ are raised to that limit.)" else ""))
  size = if (particles) list() else if (!step) list(text = "The step size is not adapted.")
         else if (kesten)
           list(lines = c("\\xi &\\leftarrow \\xi - \\left(n_{0} + K\\right)^{-\\kappa} \\left(\\alpha^{*} - \\alpha_{n}\\right)", "\\log \\varepsilon &\\leftarrow \\left(1 - e_{n}\\right) \\log \\varepsilon + e_{n} \\, \\xi, \\quad e_{n} = \\left(n_{0} + n - 1\\right)^{-\\kappa}"), where = target,
                text = c("Here $\\alpha_{n}$ is the average of $\\min\\left\\{1, \\exp\\left(H\\left(x_{0}, r_{0}\\right) - H\\left(x, r\\right)\\right)\\right\\}$ over the states of the last extension of the trajectory, $K$ is the number of times that $\\alpha^{*} - \\alpha_{n}$ has changed sign before, and $\\xi$ starts at $\\log \\varepsilon$.", floor_text))
         else
           list(lines = c(gain$line, "\\log s &\\leftarrow \\log s + \\gamma_{n} \\left(\\alpha_{n} - \\alpha^{*}\\right)"), where = c(target, gain$where),
                text = c(scale_note(m), if (m$type == "nuts") paste0("For this move $\\alpha_{n}$ is the average, over ", nuts_states(m), ", of $\\min\\left\\{1, \\exp\\left(H\\left(x_{0}, r_{0}\\right) - H\\left(x, r\\right)\\right)\\right\\}$."), floor_text))
  # the masses
  lines = c(paste0("\\eta_{n} &= \\left(n + n_{0}\\right)^{-\\kappa", if (kesten || !step) "" else "'", "}, \\quad g = ", grad(m)),
            if (centre) "\\bar{g} &\\leftarrow \\left(1 - \\eta_{n}\\right) \\bar{g} + \\eta_{n} \\, g, \\quad g \\leftarrow g - \\bar{g}",
            if (clip) "o &= 1\\left\\{\\left\\|g\\right\\| > \\ell\\right\\}, \\quad g \\leftarrow g \\, \\min\\left\\{1, \\ell / \\left\\|g\\right\\|\\right\\}, \\quad \\log \\ell \\leftarrow \\log \\ell + \\eta_{n} \\left(o - \\left(1 - q\\right)\\right)",
            if (precondition) "S_{b, t} &\\leftarrow \\left(1 - \\eta_{n}\\right) S_{b, t} + \\eta_{n} \\, \\frac{1}{n_{b}} \\sum_{i = 1}^{n_{b}} f_{b, t, i} \\, f_{b, t, i}^{\\top}",
            paste0("\\varphi_{b, t, i} &\\leftarrow \\varphi_{b, t, i} - \\eta_{n} \\left(1 - \\frac{g_{b, i}^{2}}{M_{b, i}\\left(", m$x, "\\right)}\\right) \\frac{\\exp\\left(\\varphi_{b, t, i}^{\\top} f_{b, t, i}\\right)}{M_{b, i}\\left(", m$x, "\\right)} \\, ", if (precondition) "S_{b, t}^{-1} \\, " else "", "f_{b, t, i}"))
  power = if (kesten || !step) "\\kappa" else "\\kappa'"
  list(lines = c(size$lines, lines),
       where = c(size$where, where_item("n_{0}", n0, w, default = !is_given(a, "n0")), where_item(power, rate, w, default = !is_given(a, "rate")), if (clip) where_item("q", quantile, w, "the share of the gradients that are not shortened", !is_given(a, "quantile"))),
       text = c(size$text, paste0("The ", if (step) "other formulas fit" else "formulas fit", " the masses, for ", if (length(learnt) == length(constant)) "every block $b$" else paste0("$b = ", paste(learnt, collapse = ", "), "$ (the other masses are constant and are not changed)"), ", every element $i$ of it and every term $t$ of its mass. $", m$x, "$ is ", if (particles) "the particle's value" else "the value after the move", ", and $f_{b, t, i}$ the vector of what $\\varphi_{b, t, i, 1}, \\varphi_{b, t, i, 2}, \\ldots$ multiply in $M_{b, i}\\left(", m$x, "\\right)$. The new $\\varphi$ are all found from the old ones.",
                                    if (!is.null(m$batch)) " The gradient $g$ is the exact one, not from a minibatch." else ""),
                if (centre) "$\\bar{g}$ starts at 0.", if (clip) "$\\ell$ starts at the first $\\left\\|g\\right\\|$.", if (precondition) "$S_{b, t}$ starts at $\\mathbf{I}$, and $n_{b}$ is the number of elements of block $b$."))
}

# --- settings tuned by simultaneous perturbation -------------------------------------------------------

spsa_template <- function(a, m, w)
{
  hamiltonian = m$type %in% c("hmc", "nuts", "hug")
  if (!(m$type %in% c("norm_rw", "mvnorm_rw", "langevin", "hmc", "nuts", "hug", "hop")))
    stop("write_algorithm: adapt = spsa() is for norm_rw, mvnorm_rw, langevin, hmc, nuts, hug and hop, so the run would stop.", call. = FALSE)
  settings = argument(a, "settings")
  settings = if (nzchar(settings)) strsplit(settings, ",", fixed = TRUE)[[1]] else if (hamiltonian) "step" else "scale"
  argument(a, "criterion")
  if ("steps" %in% settings && !("steps" %in% names(m$entry[[m$kind]]$parameters)))
    not_described("spsa tunes the number of steps of a trajectory that is given by its length")
  two = argument(a, "measurements") == 2
  N = number_tex(argument(a, "repeats"))
  several = length(settings) > 1
  tau = function(k) if (several) paste0("\\tau_{", k, "}") else "\\tau"
  meaning = vapply(seq_along(settings), function(k)
    switch(settings[k], step = paste0(if (m$type == "hug") "$\\delta = " else "$\\varepsilon = ", tau(k), "$, which starts at the step size given"), steps = paste0(if (m$type == "hug") "$B = \\max" else "$L = \\max\\left\\{1, \\left\\lfloor ", tau(k), " \\right\\rceil\\right\\}$, which starts at the number of steps given"),
           scale = switch(m$type, norm_rw = "$\\tau \\, h$ in place of $h$, with $\\tau = 1$ at the start", hop = "$\\tau \\, \\lambda$ in place of $\\lambda$, with $\\tau = 1$ at the start", "$\\tau^{2} s$ in place of $s$, with $\\tau = 1$ at the start")), character(1))
  cost = if (m$type == "hmc") "\\frac{1}{L} \\, " else if (m$type == "hug") "\\frac{1}{B} \\, " else ""
  slope = if (two) "\\frac{\\log \\bar{J}^{+} - \\log \\bar{J}^{-}}{2 \\, c_{k}}" else "\\frac{\\log \\bar{J}^{+} - \\ell_{k}}{c_{k}}"
  list(head = paste0("the move is made with ", paste(meaning, collapse = ", and with "), ". ", if (several) "The $\\tau$ are" else "$\\tau$ is", " tuned for the expected squared jump", if (m$type == "hmc") " per step" else if (m$type == "hug") " per bounce" else "", ", by simultaneous perturbation (Spall, 1992). With $k = 0, 1, \\ldots$ updates made, use $n$ of the move gives a jump $J_{n}$, and the update is"),
       lines = c(paste0("J_{n} &= ", cost, "\\alpha_{n} \\sum_{i} \\frac{\\left(", m$y, "_{i} - ", m$x, "_{i}\\right)^{2}}{V_{i}}"),
                 paste0("\\log \\tau &\\leftarrow \\log \\tau + \\left[a_{k} \\, ", slope, " \\, \\Delta\\right]_{-1/2}^{1/2}"),
                 "a_{k} &= a \\left(k + 1 + A\\right)^{-\\kappa}, \\quad c_{k} = c \\left(k + 1\\right)^{-\\nu}"),
       where = c(where_item("a", argument(a, "rate"), w, default = !is_given(a, "rate")), where_item("A", argument(a, "offset"), w, default = !is_given(a, "offset")), where_item("\\kappa", argument(a, "decay"), w, default = !is_given(a, "decay")),
                 where_item("c", argument(a, "c"), w, default = !is_given(a, "c")), where_item("\\nu", argument(a, "c_decay"), w, default = !is_given(a, "c_decay"))),
       text = c(paste0(if (several) "Each element of $\\Delta$ is" else "$\\Delta$ is", " $1$ or $-1$ with probability $\\frac{1}{2}$, drawn again after each update, with random numbers that are the same in every chain and every run. ",
                       if (two) paste0("For each update the move is made $", N, "$ times with $\\log \\tau + c_{k} \\Delta$ in place of $\\log \\tau$, and then $", N, "$ times with $\\log \\tau - c_{k} \\Delta$; $\\bar{J}^{+}$ and $\\bar{J}^{-}$ are the averages of the $J_{n}$ of the two groups.")
                       else paste0("For each update the move is made $", N, "$ times with $\\log \\tau + c_{k} \\Delta$ in place of $\\log \\tau$, and $\\bar{J}^{+}$ is the average of these $J_{n}$. $\\ell_{k}$ is the average of the $\\log \\bar{J}^{+}$ of the $k$ updates before; the first time, $\\tau$ does not change."), " The square brackets limit each change to $\\frac{1}{2}$ in size."),
                paste0("$\\alpha_{n}$ is the acceptance probability at use $n$", if (m$type == "nuts") paste0(" (the average over ", nuts_states(m), ")") else "", ", $", m$x, "$ the value before the move and $", m$y, "$ the ", if (m$type == "nuts") "value after it" else "proposed one", ". $V_{i}$ is the variance of element $i$ over the values after uses $1$ to $n$ (divisor $n - 1$); all the $V_{i}$ are 1 while $n \\le 10$, or if one of them is 0. An average $\\bar{J}$ below $10^{-300}$ counts as $10^{-300}$."),
                if (!is.null(m$until)) "When adaptation stops, $\\tau$ is used without the $c_{k} \\Delta$."))
}

# --- the parameters of a proposal written by the user -----------------------------------------------------

parameter_start <- function(name, w)
{
  value = w$constants[[name]]
  if (is.null(value))
    value = w$recipe$declared_constants[[name]]
  if (is.numeric(value)) paste0("; it starts at ", value_or_size(value, w$max_values)) else ""
}

acceptance_rate_template <- function(a, m, w)
{
  name = argument(a, "parameter")
  symbol = symbol_of(name, w)
  g = adaptation_gain(a, w)
  join(list(lines = g$line), adaptation_scale(a, m, w, symbol),
       list(where = g$where, text = c(paste0("$", symbol, "$ is the proposal parameter ", w$document$code(name), " that the proposal's function reads (each of its elements, if it has several)", parameter_start(name, w), "."), adaptation_averages(a, paste0("$\\log ", symbol, "$")))))
}

# adapt = cpp::f, averaged(cpp::f) or adam(cpp::f, ...)
function_adaptation <- function(entry, prefix, kind, m, w)
{
  adaptor = entry[[paste0(prefix, "_adaptor")]]
  type = if (is.null(adaptor)) "function" else adaptor$type
  if (!(type %in% c("function", "averaged", "adam")))
    not_described(paste("its adaptation function goes with", type))
  adam = type == "adam"
  averaged = (type == "averaged") || (adam && isTRUE(adaptor$averaged))
  until = entry[[paste0(prefix, "_adaptor_until")]]
  code = function_text(entry[[paste0("adapt_", kind)]], w)
  constant = if (adam) adaptor$rate else 1
  kappa = if (adam) adaptor$decay else 0.6
  used = if (adam) "D_{n}" else "H_{n}"
  list(name = if (adam) "adam" else "a function of the file", plain = !adam,
       lines = c("\\gamma_{n} &= c \\left(n + 1\\right)^{-\\kappa}", paste0("H_{n} &= H\\left(\\vartheta_{n - 1}, ", m$x, ", ", m$y, ", ", m$x, "^{+}, \\alpha_{n}\\right)"),
                 if (adam) c("G_{n} &= \\beta_{1} G_{n - 1} + \\left(1 - \\beta_{1}\\right) H_{n}, \\quad U_{n} = \\beta_{2} U_{n - 1} + \\left(1 - \\beta_{2}\\right) H_{n}^{2}",
                             "D_{n} &= \\frac{G_{n} / \\left(1 - \\beta_{1}^{n}\\right)}{\\sqrt{U_{n} / \\left(1 - \\beta_{2}^{n}\\right)} + \\epsilon}"),
                 paste0("\\vartheta_{n} &= \\vartheta_{n - 1} + \\gamma_{n} \\, ", used)),
       where = c(where_item("c", constant, w), where_item("\\kappa", kappa, w), if (adam) c(where_item("\\beta_{1}", adaptor$beta1, w), where_item("\\beta_{2}", adaptor$beta2, w), where_item("\\epsilon", adaptor$epsilon, w))),
       text = c(paste0("$\\vartheta$ stands for the parameters of the proposal, which start at the values of the file's constants. $H$ is ", code, ". It is given $", m$x, "$, the state before the move, $", m$y, "$, the proposed one, and $", m$x, "^{+}$, the one after it, and only the parameters for which it returns a value change."),
                if (adam) "These are for each element, with $G_{0} = U_{0} = 0$.",
                if (averaged) "The proposal uses the running average of $\\vartheta$ and not its latest value (the average after update $n$ is that of its first $n + 1$ values, the starting one included).",
                until_sentence(until, w)))
}

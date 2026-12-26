# write_algorithm(): states that follow a stochastic differential equation (sde),
# exact observations of one ([y, u] ~ sde(...)), and twisting = controlled(...) or
# iapf(...) in particle filters and in SMC with a backward kernel. Written from
# SDEKernel, TwistedKernel, QuadraticPolicy, ControlledRuns, and
# ParticleFilter::add_lookahead, records_of and controlled_start, and
# SMCGeneric::add_twisting_lookahead (src/).

# --- one step of an sde ------------------------------------------------------------------

# x_t given x_{t - 1} by a numerical scheme with step h, as state_equation() gives
# it, with scheme and the variables that are observed exactly
sde_equation <- function(sde, w, to, from)
{
  extra = setdiff(names(sde), c("linear", "linear_function", "diffusion", "diffusion_function", "nonlinear", "flow", "inverse_flow", "log_jacobian", "variables", "observed", "scheme_node", "h", "drift", "jacobian", "reads_state"))
  if (length(extra) > 0)
    not_described(paste("its stochastic differential equation has the setting", extra[1]))
  scheme = "lie_trotter"
  flow_steps = 10
  tolerance = 0
  absolute = 0
  stiff = FALSE
  if (!is.null(sde$scheme_node))
  {
    a = bound_arguments(sde$scheme_node$builtin, "scheme", w$constants)
    scheme = a$name
    if (scheme %in% c("lie_trotter", "strang"))
      flow_steps = argument(a, "flow_steps")
    if (scheme %in% c("lie_trotter", "linear_noise"))
      stiff = isTRUE(as.logical(argument(a, "stiff")))
    if (scheme == "lie_trotter")
      tolerance = absolute = argument(a, "flow_tolerance")
    if (stiff && tolerance == 0)
      tolerance = absolute = 1e-6
    if (scheme == "linear_noise")
    {
      tolerance = argument(a, "tolerance")
      absolute = argument(a, "absolute_tolerance")
    }
    unused_arguments(a)
  }
  A = if (is.null(sde$linear)) sde$linear_function else sde$linear
  Sigma = if (is.null(sde$diffusion)) sde$diffusion_function else sde$diffusion
  linear = !is.null(A)
  whole = !is.null(sde$drift) # (drift = [...]: gamma is what is left of it)
  nonlinear = !is.null(sde$nonlinear) || !is.null(sde$flow) || whole
  numerical = nonlinear && is.null(sde$flow)
  # the drift itself, for the schemes that do not split it
  drift = function(at) if (whole) paste0("F\\left(", at, "\\right)") else if (linear && nonlinear) paste0("A \\, ", at, " + \\gamma\\left(", at, "\\right)") else if (linear) paste0("A \\, ", at) else
    paste0("\\gamma\\left(", at, "\\right)")
  split = scheme %in% c("lie_trotter", "strang")
  each = is.list(sde$flow)
  functions = function(value)
    if (is.list(value)) paste0("the functions ", paste(sub("^the function ", "", vapply(value, function_text, character(1), w = w)), collapse = ", "), ", one for each variable of the state") else function_text(value, w)
  flow = function(time, at) if (nonlinear) paste0("\\Gamma_{", time, "}\\left(", at, "\\right)") else at
  decay = function(at) if (linear) paste0("e^{A h} \\, ", at) else at
  half = "h / 2"
  equation = paste0("dx = ", if (whole) "F\\left(x\\right)" else if (linear && nonlinear) "\\left(A x + \\gamma\\left(x\\right)\\right)" else if (linear) "A x" else "\\gamma\\left(x\\right)", " \\, dt + \\Sigma \\, dW")
  text = switch(scheme,
    euler_maruyama = paste0(to, " \\sim ", normal_tex(paste0(from, " + h ", if (whole) drift(from) else if (linear && nonlinear) paste0("\\left(A \\, ", from, " + \\gamma\\left(", from, "\\right)\\right)") else if (linear) paste0("A \\, ", from) else paste0("\\gamma\\left(", from, "\\right)")), "h \\, \\Sigma \\Sigma^{\\top}")),
    lie_trotter = paste0(to, " \\sim ", normal_tex(decay(flow("h", from)), "C")),
    strang = paste0(to, " = ", flow(half, "\\omega"), ", \\quad \\omega \\sim ", normal_tex(decay(flow(half, from)), "C")),
    linear_noise = paste0(to, " \\sim ", normal_tex("m_{h}", "S_{h}")),
    not_described(paste("its numerical scheme is", scheme)))
  expressions = function(name) paste0("the expressions of ", w$document$code(paste0(name, " = [...]")), " in the file")
  solved = if (tolerance > 0) paste0("by ", if (stiff) "Hairer and Wanner's implicit Runge-Kutta method SDIRK4, of order 4, for stiff equations" else "the Runge-Kutta method of Dormand and Prince, of order 5", ", with a relative tolerance of $", number_tex(tolerance), "$ and an absolute one of $", number_tex(absolute), "$ at each step") else
    paste0("found by ", number_tex(flow_steps), " equal steps of the classical fourth-order Runge-Kutta method")
  where = c(paste0("a step of length $h = ", number_tex(sde$h), "$ of the ", c(euler_maruyama = "Euler-Maruyama", lie_trotter = "Lie-Trotter splitting", strang = "Strang splitting", linear_noise = "linear noise")[[scheme]], " scheme for $", equation, "$"),
            if (whole) paste0("$F$: ", expressions("drift")),
            if (linear && !(whole && !split)) matrix_item("A", A, w), matrix_item("\\Sigma", Sigma, w),
            if (whole && split) paste0("$\\gamma\\left(x\\right) = F\\left(x\\right)", if (linear) " - A x" else "", "$"),
            if (nonlinear && !is.null(sde$nonlinear) && (!split || is.null(sde$flow)))
              if (is.null(sde$jacobian)) matrix_item("\\gamma", sde$nonlinear, w) else paste0("$\\gamma$: ", expressions("nonlinear")),
            if (scheme == "linear_noise") paste0("$m_{h}$ and $S_{h}$ are the solution at time $h$ of $dm / du = ", drift("m"), "$ and $dS / du = J\\left(m\\right) S + S J\\left(m\\right)^{\\top} + \\Sigma \\Sigma^{\\top}$, from $m = ", from,
              "$ and $S = 0$, with $J$ the matrix of the derivatives of $", drift("x"), "$ in $x$, found ", solved),
            if (split) paste0("$C = \\int_{0}^{h} e^{A u} \\, \\Sigma \\Sigma^{\\top} \\, e^{A^{\\top} u} \\, du$", if (linear) "" else " (here $A = 0$)"),
            if (split && nonlinear) paste0("$\\Gamma_{u}\\left(x\\right)$, where the solution of $dz / dt = \\gamma\\left(z\\right)$ from $z = x$ is at time $u$: ",
              if (is.null(sde$flow)) solved else paste0("the value of ", functions(sde$flow))),
            if (scheme == "strang" && nonlinear) paste0("the density of $", to, "$ is that of $\\omega = \\Gamma_{h / 2}^{-1}\\left(", to, "\\right)$ divided by $J\\left(\\omega\\right) = \\left|\\det \\partial \\Gamma_{h / 2}\\left(\\omega\\right) / \\partial \\omega\\right|$, ", if (numerical) "both of the map $\\Gamma_{h / 2}$ as those steps compute it: its inverse by Newton's method, and the derivatives of its steps. Where there is no inverse the density is 0" else paste0("with $\\Gamma_{h / 2}^{-1}$ the value of ", functions(sde$inverse_flow),
              " and $\\log J$ ", if (is.list(sde$log_jacobian)) "the sum of the values" else "the value", " of ", functions(sde$log_jacobian))))
  observed = as.character(sde$observed)
  variables = if (is.null(sde$variables)) NULL else as.character(sde$variables)
  list(text = text, linear = FALSE, where = where, scheme = scheme, nonlinear = nonlinear, observed = observed, latent = setdiff(variables, observed), variables = variables)
}

# --- filters that observe an sde exactly, or that are twisted -------------------------------

# what a filter's step number is called, and what is known at a step
filter_clock <- function(recipe, index)
{
  bridges = if (is.null(recipe$bridges)) 1 else as.numeric(recipe$bridges)
  observations = index$last - index$first + 1
  list(bridges = bridges, letter = if (bridges > 1) "s" else "t", last = (observations - 1) * bridges + 1)
}
bridges_item <- function(clock, index, w)
  if (clock$bridges > 1)
    paste0("Bridges: $", number_tex(clock$bridges), "$ steps of the filter from one observation to the next. The filter's steps are $s = 1, \\ldots, ", number_tex(clock$last), "$. Step $s = ", number_tex(clock$bridges), " \\left(t - 1\\right) + 1$ is at step $t$ of the data, and $g_{s}\\left(x\\right) = g\\left(y_{t} \\mid x\\right)$ there; at the other steps there are no data, and $g_{s} = 1$. ",
           w$document$code(index$time), " advances by $", number_tex(index$time_step / clock$bridges), "$ at each step, and ", w$document$code(index$index), " changes only at the steps with data")

# list(settings, steps) of such a filter; the parts are those of particle_filter_parts()
twisted_filter_parts <- function(recipe, w, particles, index, transition, measurements, resampling)
{
  document = w$document
  clock = filter_clock(recipe, index)
  exact = length(transition$observed) > 0
  latent = !exact || (length(transition$latent) > 0)
  twisted = !is.null(recipe$twisting)
  bridged = clock$bridges > 1
  strang = identical(transition$scheme, "strang") && transition$nonlinear
  if (index$predictions != 1)
    stop("write_algorithm: ", if (twisted) "twisting" else "an sde with exact observations", " needs one prediction for each update, so the run would stop.", call. = FALSE)
  if (!is.null(recipe$lookahead) || !is.null(recipe$transition_proposal) || !is.null(recipe$is_proposal))
    stop("write_algorithm: ", if (twisted) "twisting" else "an sde with exact observations", " does not go with a look-ahead or proposals of the file, so the run would stop.", call. = FALSE)
  if (twisted && !latent)
    stop("write_algorithm: the sde observes its whole state exactly, so there is nothing to twist and the run would stop.", call. = FALSE)
  s = clock$letter
  S = number_tex(clock$last)
  g = if (length(measurements) == 0) NULL else if (bridged) "g_{s}\\left(X_{i}\\right)" else "g\\left(y_{t} \\mid X_{i}\\right)"
  data_step = if (bridged) "a step with data" else "every step"
  exact_text = if (exact) document$paragraph(paste0("Write $x = \\left(x^{\\mathrm{o}}, x^{\\mathrm{l}}\\right)$ for the state, with $x^{\\mathrm{o}}$ the part that is observed exactly, ", paste(vapply(transition$observed, document$code, character(1)), collapse = ", "),
    if (latent) paste0(", and $x^{\\mathrm{l}}$ the rest, ", paste(vapply(transition$latent, document$code, character(1)), collapse = ", ")) else " (here all of it, and $x^{\\mathrm{l}}$ is empty)", ". At ", data_step, " $x^{\\mathrm{o}}$ is its data, $y^{\\mathrm{o}}$",
    if (bridged) "; at the others it is drawn like the rest" else "", ". For a step $f$ to $x'$ that ends at data, $f\\left(y^{\\mathrm{o}} \\mid x\\right)$ is the density of $x'^{\\mathrm{o}}$ there, and $f\\left(x'^{\\mathrm{l}} \\mid y^{\\mathrm{o}}, x\\right)$ the conditional density of the rest",
    if (strang) ". Both are found from the normal distribution of $\\omega$: the data fix its part $\\omega^{\\mathrm{o}} = \\Gamma_{h / 2}^{-1}\\left(y^{\\mathrm{o}}\\right)$, whose density is divided by $J$ for that part, and $\\omega^{\\mathrm{l}}$ given it is normal, with $x'^{\\mathrm{l}} = \\Gamma_{h / 2}\\left(\\omega^{\\mathrm{l}}\\right)$." else ", both from the normal distribution of the step."))
  settings = c(paste0("Number of particles: $P = ", number_tex(particles), "$", if (twisted) " in each run" else ""), bridges_item(clock, index, w),
               if (!is.null(resampling)) paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme))
  reweigh = "$\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$."
  resample = if (is.null(resampling)) "" else paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$, then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$.")
  loop = paste0("For $", s, " = 1, 2, \\ldots, ", S, "$:")
  result = "$\\hat{Z}$ estimates the likelihood of the data, and the weighted particles $\\left(X_{i}, W_{i}\\right)$ at the last step approximate the distribution of the last state given all the data"
  if (!twisted)
  {
    steps = c(exact_text, document$steps(list(
      paste0("For $i = 1, \\ldots, P$: set $X_{i}^{\\mathrm{o}}$ to the first data", if (latent) ", draw $X_{i}^{\\mathrm{l}} \\sim p$ independently," else "", " and set $W_{i} = 1 / P$. Set $\\hat{Z} = 1$."),
      list(loop, paste0("Weight, with $w_{i}$ below: ", reweigh), paste0("Stop if $", s, " = ", S, "$."), resample,
           paste0("Move each particle, independently: keep $X_{i}^{-} = X_{i}$. ", if (bridged) "If the next step has no data, draw $X_{i} \\sim f\\left(\\cdot \\mid X_{i}\\right)$. If it has, s" else "S", "et $X_{i}^{\\mathrm{o}} = y^{\\mathrm{o}}$, the data of the next step",
                  if (latent) ", and draw $X_{i}^{\\mathrm{l}} \\sim f\\left(\\cdot \\mid y^{\\mathrm{o}}, X_{i}^{-}\\right)$." else ".")))),
      document$paragraph("The weights are"),
      document$display(paste0("w_{i} &= ", if (is.null(g)) "" else paste0(g, " \\, "), "\\begin{cases} f\\left(y^{\\mathrm{o}} \\mid X_{i}^{-}\\right) & \\text{at a step with data, } ", s, " > 1 \\\\ 1 & \\text{otherwise} \\end{cases}")),
      document$paragraph("The density of the first data $y^{\\mathrm{o}}$ is not part of $\\hat{Z}$: the model gives none."))
    return(list(settings = settings, steps = steps, result = result))
  }

  plan = twisting_plan(recipe$twisting, w, "filter", clock$bridges)
  settings = c(settings, plan$settings)
  psi = function(at, k = s) paste0("\\psi_{", k, "}\\left(", at, "\\right)")
  after = paste0(s, " + 1")
  look = function(phi) paste0("\\int f\\left(x' \\mid x\\right) \\, ", phi, "_{", after, "}\\left(x'\\right) \\, dx'")
  at_data = function(phi) paste0("f\\left(y^{\\mathrm{o}} \\mid x\\right) \\int f\\left(x'^{\\mathrm{l}} \\mid y^{\\mathrm{o}}, x\\right) \\, ", phi, "_{", after, "}\\left(y^{\\mathrm{o}}, x'^{\\mathrm{l}}\\right) \\, dx'^{\\mathrm{l}}")
  first = if (exact) paste0("\\int p\\left(x^{\\mathrm{l}}\\right) \\, \\psi_{1}\\left(y^{\\mathrm{o}}, x^{\\mathrm{l}}\\right) \\, dx^{\\mathrm{l}}") else "\\int p\\left(x\\right) \\, \\psi_{1}\\left(x\\right) \\, dx"
  steps = c(exact_text,
    document$paragraph(paste0("The particles are steered towards the data ahead by a policy, a function of the state for each step,")),
    document$display(paste0(psi("x"), " &= \\exp\\left(-x^{\\top} A_{", s, "} \\, x - b_{", s, "}^{\\top} x - c_{", s, "}\\right), && ", s, " = 1, \\ldots, ", S)),
    document$paragraph(paste0("(these $A_{", s, "}$ and $b_{", s, "}$ are not those of the model), which is found as described below. For a policy, let")),
    document$display(c(paste0("H_{0} &= ", first),
      if (exact && !bridged) paste0("H_{t}\\left(x\\right) &= ", at_data("\\psi"), ", && t < ", S) else paste0("H_{", s, "}\\left(x\\right) &= ", look("\\psi"), ", && ", s, " < ", S, if (exact) " \\text{, if the next step has no data}" else ""),
      if (exact && bridged) paste0("H_{s}\\left(x\\right) &= ", at_data("\\psi"), ", && \\text{if it has}"),
      paste0("H_{", S, "} &= 1"))),
    document$paragraph("One run of the filter with this policy is"),
    document$steps(list(
      paste0("For $i = 1, \\ldots, P$, independently: ", if (exact) "set $X_{i}^{\\mathrm{o}}$ to the first data $y^{\\mathrm{o}}$, draw $X_{i}^{\\mathrm{l}}$ from the density $p\\left(x^{\\mathrm{l}}\\right) \\psi_{1}\\left(y^{\\mathrm{o}}, x^{\\mathrm{l}}\\right) / H_{0}$," else "draw $X_{i}$ from the density $p\\left(x\\right) \\psi_{1}\\left(x\\right) / H_{0}$", " and set $W_{i} = 1 / P$. Set $\\hat{Z} = 1$."),
      list(loop, paste0("Weight, with $w_{i}$ below: ", reweigh), paste0("Stop if $", s, " = ", S, "$."), resample,
           paste0("Move each particle, independently: with $x = X_{i}$, ", if (!exact || bridged) paste0(if (exact) "if the next step has no data, " else "", "draw the new $X_{i}$ from the density $f\\left(x' \\mid x\\right) \\psi_{", after, "}\\left(x'\\right) / H_{", s, "}\\left(x\\right)$.") else "",
                  if (exact) paste0(if (bridged) " If it has, s" else "s", "et $X_{i}^{\\mathrm{o}}$ to its data $y^{\\mathrm{o}}$, and draw $X_{i}^{\\mathrm{l}}$ from the density proportional to $f\\left(x'^{\\mathrm{l}} \\mid y^{\\mathrm{o}}, x\\right) \\psi_{", after, "}\\left(y^{\\mathrm{o}}, x'^{\\mathrm{l}}\\right)$.") else "")))),
    document$paragraph("The weights are"),
    document$display(paste0("w_{i} &= ", if (is.null(g)) "" else paste0(g, " \\, "), "\\frac{H_{", s, "}\\left(X_{i}\\right)}{", psi("X_{i}"), "} \\, \\begin{cases} H_{0} & ", s, " = 1 \\\\ 1 & ", s, " > 1 \\end{cases}")),
    if (!is.null(g) && !bridged) document$paragraph(paste0("Here $", g, "$ is the density of the data at step $t$", if (length(measurements) > 1) ", the product over the measurements" else "", ".")),
    gaussian_twist_text(w, exact),
    if (strang) document$paragraph(paste0("After the first step the policy is a function of $\\omega = \\Gamma_{h / 2}^{-1}\\left(x\\right)$, in which a step is normal, and not of $x$ itself: $", psi("x"), "$ stands for $", psi("\\Gamma_{h / 2}^{-1}\\left(x\\right)"), "$ when $", s, " > 1$. New particles are drawn as $\\omega$, and then $X_{i} = \\Gamma_{h / 2}\\left(\\omega\\right)$.", if (exact) " Where $x^{\\mathrm{o}}$ is fixed, it is $\\omega^{\\mathrm{o}}$ that has the place of $y^{\\mathrm{o}}$ in $\\psi$." else "", " In the fit below, too, $\\varphi_{", s, "}$ is a function of $\\omega$, and the $X_{", s, ", i}$ in the sum of squares are the $\\omega$ of the points.")),
    policy_text(plan, w, s, S, exact, bridged, "filter"))
  list(settings = settings, steps = steps, result = paste0("the $\\hat{Z}$ and the particles are those of the last run: ", result))
}

# a normal density times exp(-x'Ax - b'x - c)
gaussian_twist_text <- function(w, exact)
  c(w$document$paragraph("All these are normal densities times the exponential of a quadratic, so the integrals and the draws are exact. For a normal density with mean $m$ and covariance matrix $V$, and a policy with coefficients $A$, $b$ and $c$, let $Q = V^{-1} + 2 A$ and $r = V^{-1} m - b$. Then"),
    w$document$display(c("\\log \\int \\mathcal{N}\\left(x; m, V\\right) \\, \\psi\\left(x\\right) \\, dx &= -\\frac{1}{2} \\log \\left|V\\right| - \\frac{1}{2} \\log \\left|Q\\right| + \\frac{1}{2} r^{\\top} Q^{-1} r - \\frac{1}{2} m^{\\top} V^{-1} m - c",
                         "\\frac{\\mathcal{N}\\left(x; m, V\\right) \\, \\psi\\left(x\\right)}{\\int \\mathcal{N}\\left(x; m, V\\right) \\, \\psi\\left(x\\right) \\, dx} &= \\mathcal{N}\\left(x; Q^{-1} r, Q^{-1}\\right)")),
    if (exact) w$document$paragraph("Where $x^{\\mathrm{o}} = y^{\\mathrm{o}}$ is fixed, $\\psi$ is a function of $x^{\\mathrm{l}}$ of the same form, with the coefficients $A_{\\mathrm{ll}}$, $b_{\\mathrm{l}} + 2 A_{\\mathrm{lo}} \\, y^{\\mathrm{o}}$ and $c + y^{\\mathrm{o} \\top} A_{\\mathrm{oo}} \\, y^{\\mathrm{o}} + b_{\\mathrm{o}}^{\\top} y^{\\mathrm{o}}$."))

# --- how the policy is found ------------------------------------------------------------------

twisting_plan <- function(node, w, sampler, bridges = 1)
{
  if (is.null(node$builtin))
    not_described("its twisting is not known to write_algorithm()")
  extra = setdiff(names(node), "builtin")
  if (length(extra) > 0)
    not_described(paste("its twisting has the setting", extra[1]))
  a = bound_arguments(node$builtin, "twisting", w$constants)
  document = w$document
  plan = list(name = a$name, refine = argument(a, "refine"), diagonal = FALSE, coarse = FALSE, ess = NULL)
  if (a$name == "controlled")
  {
    plan$iterations = argument(a, "iterations")
    plan$diagonal = isTRUE(argument(a, "diagonal"))
    plan$coarse = argument(a, "start") == "coarse"
    if (is_given(a, "ess"))
      plan$ess = argument(a, "ess")
    # (between the runs of one factor, at different parameters; one run has no other)
    plan$warm = argument(a, "warm_start")
    if (identical(w$own_filter, TRUE) || ((sampler == "smc") && is.null(w$outer)))
      plan$warm = "none"
    if (plan$coarse && (bridges == 1))
      stop("write_algorithm: controlled(start = \"coarse\") is for a filter with bridges, so the run would stop.", call. = FALSE)
    if ((sampler == "smc") && (plan$refine != "incremental"))
      stop("write_algorithm: SMC() refines the policy incrementally (refine), so the run would stop.", call. = FALSE)
    plan$settings = c(paste0("Twisting: ", document$code("controlled"), ", with ", if (is.null(plan$ess)) "$I = " else "at most $I = ", number_tex(plan$iterations), "$ fits of the policy", if (is_given(a, "iterations")) "" else " (default)"),
                      if (!is.null(plan$ess)) where_item("e", plan$ess, w, "the proportion of the particles that the effective sample size should reach"))
  }
  else if (a$name == "iapf")
  {
    if (sampler == "smc")
      stop("write_algorithm: twisting = iapf(...) is for particle filters, so the run would stop.", call. = FALSE)
    plan$iterations = argument(a, "max_iterations")
    plan$settings = c(paste0("Twisting: ", document$code("iapf"), " (the iterated auxiliary particle filter)"),
                      where_item("I", plan$iterations, w, "the most fits of the policy", !is_given(a, "max_iterations")), where_item("k", argument(a, "k"), w, "the estimates looked back at", !is_given(a, "k")),
                      where_item("\\tau", argument(a, "tau"), w, "the relative standard deviation to reach", !is_given(a, "tau")))
  }
  else
    not_described(paste("its twisting is", a$name))
  unused_arguments(a)
  plan
}

# s: the step's letter; S: the last step (or move); sampler: "filter" or "smc"
policy_text <- function(plan, w, s, S, exact, bridged, sampler)
{
  document = w$document
  direct = plan$refine == "direct"
  after = paste0(s, " + 1")
  smc = sampler == "smc"
  fit = "Fit the policy to that run, as below."
  pilot = paste0("Make a run with the present policy (a pilot run).")
  most = number_tex(plan$iterations)
  start = if (plan$coarse) "Start from the policy found by the coarse start, below." else paste0("Start from $\\psi_{", s, "} = 1$ for every $", s, "$ (all coefficients 0).")
  last = paste0("Make the run whose results are kept, with the ", if (plan$iterations == 0) "policy as it is" else "last policy", ".")
  procedure = if (plan$iterations == 0) list(start, last)
    else if (plan$name == "iapf") list(start, list("For $l = 1, 2, \\ldots$:", paste0(pilot, " Let $\\hat{Z}_{l}$ be its estimate and $P_{l}$ its number of particles."),
      paste0("Stop if $l > k + 1$ and the standard deviation of $\\hat{Z}_{l - k}, \\ldots, \\hat{Z}_{l}$ (divisor $k$) is less than $\\tau$ times their mean, or if $l = ", most, " + 1$."), fit,
      "If $l > k$, $P_{l - k} = P_{l}$, and $\\hat{Z}_{l - k}, \\ldots, \\hat{Z}_{l}$ go down anywhere from one to the next, double $P$ for the runs after this one."), paste0(last, " It has the last $P$."))
    else if (!is.null(plan$ess)) list(start, list("For $l = 1, 2, \\ldots$:", paste0(pilot, " Let $E_{l}$ be the smallest value over its steps of $1 / \\left(P \\sum_{i} W_{i}^{2}\\right)$, after the weighting."),
      paste0("Stop if $E_{l} \\ge e$, if $l > 1$ and $E_{l} \\le E_{l - 1}$, or if $l = ", most, " + 1$."), fit), last)
    else list(start, list(paste0("Repeat ", most, if (plan$iterations == 1) " time:" else " times:"), pilot, fit), last)

  X = paste0("X_{", s, ", i}")
  kernel = if (smc) paste0("K_{", after, "}\\left(x' \\mid ", X, "\\right)") else paste0("f\\left(x' \\mid ", X, "\\right)")
  integral = if (direct) paste0("\\int ", kernel, " \\, \\varphi_{", after, "}\\left(x'\\right) \\, dx'")
             else paste0("\\frac{1}{H_{", if (smc) after else s, "}\\left(", X, "\\right)} \\int ", kernel, " \\, \\psi_{", after, "}\\left(x'\\right) \\, \\varphi_{", after, "}\\left(x'\\right) \\, dx'")
  potential = if (smc) paste0("G_{", s, ", i}") else if (!direct) paste0("w_{", s, ", i}") else if (bridged) paste0("g_{s}\\left(", X, "\\right)") else paste0("g\\left(y_{t} \\mid ", X, "\\right)")
  size = if (plan$diagonal) "2 D + 1" else "D \\left(D + 1\\right) / 2 + D + 1"
  c(document$paragraph("The policy is found from earlier runs:"),
    document$steps(procedure),
    if (identical(plan$warm, "fixed")) document$paragraph(paste0("This is done the first time only. The policy found then is kept, and every later run, at other values of ", if (smc) "$OUTER$" else "the parameters", ", is one run with it (warm start: fixed).")),
    if (identical(plan$warm, "previous")) document$paragraph(paste0("The first time it starts as said. Later, at other values of ", if (smc) "$OUTER$" else "the parameters", ", it starts from the last policy found, whatever the values it was found for, in place of ", if (plan$coarse) "the coarse start" else paste0("$\\psi_{", s, "} = 1$"), " (warm start: previous). The policy then depends on where the sampler has been, so a sampler that uses these estimates is not guaranteed to leave its target invariant.")),
    if (plan$coarse) c(document$paragraph(paste0("The coarse start:")),
      document$steps(list(
        "Run this whole procedure, without a coarse start, for the filter without bridges: its steps are those of the data, $f$ is one step from one to the next, and it has a policy of its own. Let $X_{t, i}$ be the particles of its last run at step $t$, after the weighting.",
        "These are the points at the steps with data. From each $X_{t, i}$ (except at the last $t$), draw from $f$ one step after another, with no policy and no data, to get the points at the steps up to the next data.",
        paste0("Fit the policy to these points as below, but with $v_{i}$ made in the direct way: ", if (exact) "$v_{i} = -\\log\\left(g_{s}\\left(X_{s, i}\\right) H'_{s}\\left(X_{s, i}\\right)\\right)$, with $H'_{s}$ the $H_{s}$ above for the policy $\\varphi$ in place of $\\psi$ (and $g_{s} = 1$ if the model has no other measurements)" else "$v_{i} = -\\log g_{s}\\left(X_{s, i}\\right) - \\log \\int f\\left(x' \\mid X_{s, i}\\right) \\varphi_{s + 1}\\left(x'\\right) dx'$ (no integral at the last step)",
               ". Then $\\psi_{s} = \\varphi_{s}$.")))),
    document$paragraph(paste0("The fit goes backwards, $", s, " = ", S, ", \\ldots, 1$. ", if (smc) paste0("$", X, "$ are the new particles $X'_{i}$ of the pilot run at step $", s, "$, and $", potential, "$ is $c_{i} / V_{i}$ there, times the $w_{i}$ of the next step's reweighting and, unless that is the last, its $H_{", after, "}\\left(", X, "\\right)$. ")
                              else paste0("$", X, "$ are the particles of the pilot run at step $", s, "$, after the weighting and before the resampling", if (direct) ". " else paste0(", and $", potential, "$ their $w_{i}$ there. ")),
                              "Let")),
    document$display(c(
      if (exact && direct) paste0("v_{i} &= -\\log\\left(", if (bridged) paste0("g_{s}\\left(", X, "\\right)") else "", " H'_{", s, "}\\left(", X, "\\right)\\right)")
      else paste0("v_{i} &= -\\log ", potential, " - \\log ", integral),
      paste0("\\varphi_{", s, "}\\left(x\\right) &= \\exp\\left(-x^{\\top} \\bar{A} \\, x - \\bar{b}^{\\top} x - \\bar{c}\\right)"),
      paste0("\\left(\\bar{A}, \\bar{b}, \\bar{c}\\right) &= \\operatorname{argmin} \\sum_{i} \\left(v_{i} - ", X, "^{\\top} \\bar{A} \\, ", X, " - \\bar{b}^{\\top} ", X, " - \\bar{c}\\right)^{2}"))),
    document$paragraph(paste0(if (exact && direct) paste0("with $H'_{", s, "}$ the $H_{", s, "}$ above for the policy $\\varphi$ in place of $\\psi$. ") else paste0("with no integral at $", s, " = ", S, "$. ",
                                if (exact) paste0(if (bridged) "If the next step has data, read this" else "Read this", " with $x'^{\\mathrm{o}}$ at its data and $f\\left(x'^{\\mathrm{l}} \\mid y^{\\mathrm{o}}, x\\right)$ in place of $f$, both in the integral and in $H_{", s, "}$, which then has no factor $f\\left(y^{\\mathrm{o}} \\mid x\\right)$: that density is already in $", potential, "$. ") else ""),
                              "$\\bar{A}$ is ", if (plan$diagonal) "diagonal" else "symmetric", ". Points whose $v_{i}$ is not finite are left out.",
                              if (exact) " At a step with data the fit is on $x^{\\mathrm{l}}$ alone, and the coefficients of $x^{\\mathrm{o}}$ are 0." else "",
                              " When every step is done, set ", if (direct) paste0("$\\psi_{", s, "} = \\varphi_{", s, "}$") else paste0("$\\psi_{", s, "} \\leftarrow \\psi_{", s, "} \\, \\varphi_{", s, "}$"), " for all $", s, "$ (the coefficients ", if (direct) "are replaced" else "are added", ").")),
    document$paragraph(paste0("With $D$ the number of elements in the fit, $\\varphi_{", s, "} = 1$ is used instead if there are fewer than $", size, "$ points, if the least-squares problem has no single solution, or if $V^{-1} + 2 A$ is not positive definite. There $A$ is the matrix that $\\psi_{", s, "}$ would have, and $V$ the covariance matrix of ",
                              if (smc) paste0("$K_{", s, "}$ from the first particle before resampling.") else paste0("the step that leads to step $", s, "$, from the first particle of step $", s, " - 1$ (of $p$ at step 1)", if (exact) ", given the data if there are any" else "", "."))),
    document$paragraph("The estimate of the last run is unbiased whatever the policy is, because the policy does not depend on that run's random numbers."))
}

# SMC with a backward kernel, its forward kernel twisted: the steps of
# kernel_sampler_steps() with the policy's look-ahead
twisted_sampler_steps <- function(w, first, sequence, choice, resampling, ending, kernel, plan, adapts)
{
  document = w$document
  moves = length(sequence$schedule) - 2
  if (moves < 1)
    stop("write_algorithm: twisting needs a schedule of at least three values, so the run would stop.", call. = FALSE)
  if (!(kernel$name %in% c("langevin", "norm_rw", "mvnorm_rw")))
    not_described(paste("twisting with the kernel", kernel$name))
  M = number_tex(moves)
  steps = Filter(Negate(is.null), list(
    choice$step,
    paste0("Reweight: $", reweight_lines, "$, then $\\hat{Z}_{t} = \\tilde{Z}_{t - 1} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$."),
    paste0("Stop if $\\gamma_{t}$ is the last target.", ending),
    if (adapts) "Adapt the kernel to the weighted particles, as described below.",
    "Look ahead: $\\hat{Z}_{t} \\leftarrow \\hat{Z}_{t} \\sum_{i} W_{i} H_{t}\\left(X_{i}\\right)$ and $W_{i} \\leftarrow W_{i} H_{t}\\left(X_{i}\\right) / \\sum_{k} W_{k} H_{t}\\left(X_{k}\\right)$.",
    paste0("Resample ", resampling$rule, ": draw $A_{1}, \\ldots, A_{P}$ and set $V_{i} = 1 / P$. If not, $A_{i} = i$ and $V_{i} = W_{i}$."),
    "Draw new particles: $X'_{i}$ from the density $K_{t}\\left(x' \\mid X_{A_{i}}\\right) \\psi_{t}\\left(x'\\right) / H_{t}\\left(X_{A_{i}}\\right)$.",
    "Weight them for $\\gamma_{t}$ by $c_{i}$, below: $\\tilde{Z}_{t} = \\hat{Z}_{t} \\sum_{i} c_{i}$. Then set $X_{i} = X'_{i}$ and $W_{i} = c_{i} / \\sum_{k} c_{k}$."))
  c(document$paragraph(paste0("The new particles are steered towards the later targets by a policy. In what follows $x$ is the vector of the elements that the kernel moves, and $K_{t}$ is the kernel $K$ below at the target $\\gamma_{t}$. The policy has a function for each of the $", M, "$ moves,")),
    document$display(c(paste0("\\psi_{t}\\left(x\\right) &= \\exp\\left(-x^{\\top} A_{t} \\, x - b_{t}^{\\top} x - c_{t}\\right), && t = 1, \\ldots, ", M), "H_{t}\\left(X\\right) &= \\int K_{t}\\left(x' \\mid X\\right) \\, \\psi_{t}\\left(x'\\right) \\, dx'")),
    document$paragraph("(these $A_{t}$ and $c_{t}$ are not the ancestors and weights of the steps), and it is found as described below. One run with a policy is"),
    document$steps(list(sub("$\\hat{Z} = 1$", "$\\tilde{Z}_{0} = 1$", start_step(first), fixed = TRUE), c(list("For $t = 1, 2, \\ldots$:"), steps))),
    document$paragraph("The weights of the new particles are"),
    document$display("c_{i} &= V_{i} \\, \\frac{\\gamma_{t}\\left(X'_{i}\\right) \\, K_{t}\\left(X_{A_{i}} \\mid X'_{i}\\right)}{\\gamma_{t}\\left(X_{A_{i}}\\right) \\, K_{t}\\left(X'_{i} \\mid X_{A_{i}}\\right) \\, \\psi_{t}\\left(X'_{i}\\right)}"),
    document$paragraph("If $K$ can give points where $\\gamma_{t}$ is zero (known from the model, or from the step at which it first happens), $c_{i}$ is also multiplied by the number of draws from $K_{t}\\left(\\cdot \\mid X'_{i}\\right)$ needed to get one point where the prior, and the likelihood if it can be zero too, is not zero."),
    gaussian_twist_text(w, FALSE),
    policy_text(plan, w, "t", M, FALSE, FALSE, "smc"),
    document$paragraph(if (!is.null(w$result)) w$result else "The result is $\\log \\hat{Z}_{t}$ at the last target of the last run, an estimate of its normalising constant, and that run's weighted particles $\\left(X_{i}, W_{i}\\right)$ there."))
}

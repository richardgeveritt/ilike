# write_algorithm(): the piecewise-deterministic moves (zig_zag, bps, boomerang,
# local_bps), the discrete-time bouncy sampler, and how a pair of chains is
# coupled in bps and boomerang. Written from PDMPMCMC::run_process,
# run_local_bps and coupled_refresh (src/pdmp_mcmc.cpp) and
# DiscreteBouncyMCMC::move (src/discrete_bouncy_mcmc.cpp).

pdmp_moves <- c("zig_zag", "bps", "boomerang", "local_bps")

pdmp_kept <- function(m, w, extra = NULL)
  paste0("The velocity $v$ is part of the state: it is kept from one use of the move to the next",
         if (w$smc) ", and stays with the particle when that is resampled" else "", ".", extra)

# the time that the process runs for: its item, and the step that starts a run
pdmp_time <- function(a, w)
{
  argument(a, "time")
  if (is_given(a, "random_time"))
    return(list(where = where_item("\\eta", argument(a, "random_time"), w, "the rate of the time that the process runs for"),
                step = "Draw the time that the process runs for, $\\Delta \\sim \\mathrm{Exp}\\left(\\eta\\right)$. Set $t = 0$."))
  list(where = where_item("\\Delta", a$values$time, w, "the time that the process runs for", !is_given(a, "time")), step = "Set $t = 0$.")
}

# t_max, and how it is tuned
pdmp_horizon <- function(a, w)
{
  t_max = argument(a, "t_max")
  tuned = is_given(a, "tune_iterations")
  n = argument(a, "tune_iterations")
  list(where = where_item("H", t_max, w, if (tuned) "the longest time for which a bound is used, at the start" else "the longest time for which a bound is used", !is_given(a, "t_max")),
       text = if (tuned) paste0("$H$ is tuned in the first $", number_tex(n), "$ uses of the move, which take $2^{-3} H, 2^{-2} H, \\ldots, 2^{3} H$ in turn, with the $H$ given above. Over the second half of them the gradients evaluated and the time run are added up for each of the seven. From then on $H$ is the one with the fewest gradients for each unit of time."))
}

pdmp_faces <- function(a)
{
  lower = argument(a, "lower")
  upper = argument(a, "upper")
  if (is.null(lower) && is.null(upper)) NULL else
    list(lower = lower, upper = upper, text = paste(c(if (!is.null(lower)) paste0("$", number_tex(lower), "$"), if (!is.null(upper)) paste0("$", number_tex(upper), "$")), collapse = " and "))
}

pdmp_violations <- "If every bound holds, the move leaves the target invariant exactly. A rate found above its bound is counted, and a warning after the run says how often that happened."

pdmp_template <- function(a, m, w, process)
{
  x = m$x
  zig_zag = process == "zig_zag"
  boomerang = process == "boomerang"
  C = argument(a, "mass")
  identity = is.null(C) && is.null(m$adapted)
  rotation = if (zig_zag) argument(a, "rotation") else "none"
  rotated = rotation != "none"
  time = pdmp_time(a, w)
  horizon = pdmp_horizon(a, w)
  # (the box is not used on a transformed scale, which has no faces)
  faces = pdmp_faces(a)
  if (length(m$entry$transform) > 0)
    faces = NULL
  if (rotated && !is.null(faces))
    stop("write_algorithm: zig_zag: a rotation is not available for a variable with a bounded support, so the run would stop.", call. = FALSE)
  batch = argument(a, "subsample")
  m$batch = batch
  nabla = if (is.null(batch)) "\\nabla" else "\\hat{\\nabla}"
  refresh = if (zig_zag) 0 else argument(a, "refresh")
  mean = if (boomerang) argument(a, "mean") else NULL
  m$centre_given = !is.null(mean)

  # the path, the rates, and what an event does
  at = paste0(x, "\\left(r\\right)")
  gradient = paste0(nabla, " \\log ", m$target, "\\left(", at, "\\right)")
  Cg = function(g) if (identity) g else paste0("C \\, ", g)
  gCg = if (identity) "g^{\\top} g" else "g^{\\top} C \\, g"
  if (boomerang)
    lines = c(paste0(at, " &= x^{*} + \\cos\\left(r\\right) \\left(", x, " - x^{*}\\right) + \\sin\\left(r\\right) v"),
              paste0("v\\left(r\\right) &= \\cos\\left(r\\right) v - \\sin\\left(r\\right) \\left(", x, " - x^{*}\\right)"),
              paste0("g\\left(r\\right) &= ", gradient, " + ", if (identity) "" else "C^{-1} ", "\\left(", at, " - x^{*}\\right)"),
              "\\lambda\\left(r\\right) &= \\max\\left\\{0, -v\\left(r\\right)^{\\top} g\\left(r\\right)\\right\\}")
  else
    lines = c(paste0(at, " &= ", x, " + r \\, v"), paste0("g\\left(r\\right) &= ", gradient),
              if (rotated) c("\\lambda_{i}\\left(r\\right) &= \\max\\left\\{0, -w_{i} \\left(M^{\\top} g\\left(r\\right)\\right)_{i}\\right\\}, && v = M w", "\\lambda\\left(r\\right) &= \\sum_{i} \\lambda_{i}\\left(r\\right)")
              else if (zig_zag) c("\\lambda_{i}\\left(r\\right) &= \\max\\left\\{0, -v_{i} \\, g_{i}\\left(r\\right)\\right\\}", "\\lambda\\left(r\\right) &= \\sum_{i} \\lambda_{i}\\left(r\\right)")
              else "\\lambda\\left(r\\right) &= \\max\\left\\{0, -v^{\\top} g\\left(r\\right)\\right\\}")
  law = if (rotated) "$v = M w$, where each $w_{i}$ is $1$ or $-1$ with probability $1/2$"
        else if (zig_zag) paste0("$v_{i} = ", if (identity) "" else "\\sqrt{C_{ii}} \\, ", "w_{i}$, where each $w_{i}$ is $1$ or $-1$ with probability $1/2$")
        else paste0("$v \\sim \\mathcal{N}\\left(0, ", if (identity) "\\mathbf{I}" else "C", "\\right)$")
  flip = if (rotated) "w_{i} \\leftarrow -w_{i}" else "v_{i} \\leftarrow -v_{i}"

  # the bound
  user = m$entry$pdmp_bound
  safety = argument(a, "safety")
  draws = argument(a, "bound_draws")
  rule = argument(a, "bound")
  times = if (safety > 1) "$c$ times " else ""
  rows = FALSE
  if (!is.null(user))
  {
    rows = isTRUE(user$matrix)
    called = function_text(user[["function"]], w)
    bound = paste0("Find the bound $\\bar{\\lambda}$ on $\\left[0, h\\right]$: ", times, "what is returned by ", called, ", given the parameters at the current point, $v$, $h$", if (isTRUE(user$centred)) ", the data and the centre of the control variates (see below)" else " and the data", ".")
    after = if (rows) paste0("One row of the result is $\\left(a, b\\right)$, for the bound $\\bar{\\lambda}\\left(r\\right) = \\max\\left\\{0, a + b \\, r\\right\\}$; with one column, $b = 0$. ",
                             if (zig_zag) "One row bounds $\\lambda$. With a row for each element, row $i$ bounds $\\lambda_{i}$: then every element has proposed times of its own, from its own bound, the earliest is taken, and it flips that element with probability $\\lambda_{i}\\left(r\\right) / \\bar{\\lambda}_{i}\\left(r\\right)$, or else that element's next time is drawn." else "")
            else "The bound is one number, the same for all of $\\left[0, h\\right]$."
  }
  else if ((rule == "monotone") && !is.null(batch))
    stop("write_algorithm: ", process, ": bound = monotone does not hold for gradients from minibatches, so the run would stop.", call. = FALSE)
  else if (rule == "monotone")
  {
    bound = paste0("Set the bound $\\bar{\\lambda}$ to ", times, "the larger of $\\lambda\\left(0\\right)$ and $\\lambda\\left(h\\right)$.")
    after = "The bound holds if $\\lambda$ has no higher value between the two ends, for example if it is monotone or convex there."
  }
  else if (!is.null(batch))
  {
    bound = paste0("Set the bound $\\bar{\\lambda}$ to ", times, "the largest of ", 2 * draws + 2, " rates, ", draws + 1, " at $r = 0$ and ", draws + 1, " at $r = h$, from minibatches of their own.")
    after = "This bound may be too small for some minibatches."
  }
  else
  {
    bound = paste0("Set the bound $\\bar{\\lambda}$ to ", times, "the largest value of $\\lambda$ on $\\left[0, h\\right]$ that is found by Brent's method (at most 12 values), with $\\lambda\\left(0\\right)$ and $\\lambda\\left(h\\right)$ included.")
    after = "This bound is too small if the search misses the highest peak of $\\lambda$."
  }
  bar = if (rows) "\\bar{\\lambda}\\left(r\\right)" else "\\bar{\\lambda}"
  next_time = function(from) if (rows) paste0("the first time after ", from, " of a Poisson process with rate $\\bar{\\lambda}\\left(r\\right)$") else paste0(if (from == "$0$") "" else paste(from, "plus "), "a draw from $\\mathrm{Exp}\\left(\\bar{\\lambda}\\right)$")

  # one run
  move_to = function(r) paste0("move to $", if (boomerang) paste0("\\left(", x, ", v\\right) \\leftarrow \\left(", x, "\\left(", r, "\\right), v\\left(", r, "\\right)\\right)") else paste0(x, " \\leftarrow ", x, "\\left(", r, "\\right)"), "$, set $t \\leftarrow t + ", r, "$")
  event = if (zig_zag) paste0("choose the element $i$ with probability $\\lambda_{i}\\left(r\\right) / \\lambda\\left(r\\right)$ and set $", flip, "$")
          else paste0("set $v \\leftarrow v - 2 \\, \\frac{v^{\\top} g}{", gCg, "} \\, ", Cg("g"), "$ with $g = g\\left(r\\right)$")
  reflect = if (zig_zag || identity) "$v_{i} \\leftarrow -v_{i}$" else "$v \\leftarrow v - \\frac{2 \\, v_{i}}{C_{ii}} \\, C_{\\cdot i}$, where $C_{\\cdot i}$ is column $i$ of $C$"
  loop = c("While $t < \\Delta$:",
           paste0("Set $h = \\min\\left\\{H, \\Delta - t", if (is.null(faces)) "" else ", \\tau", "\\right\\}$",
                  if (is.null(faces)) "" else paste0(", where $\\tau$ is the time at which the path first has an element $i$ of $", x, "$ at a face of the support, ", faces$text), "."),
           bound,
           paste0("Let $r$ be ", next_time("$0$"), ".", if (refresh > 0) " Draw a time $r' \\sim \\mathrm{Exp}\\left(\\rho\\right)$ for a refreshment." else ""),
           paste0("While $r < ", if (refresh > 0) "\\min\\left\\{h, r'\\right\\}" else "h", "$: with probability $\\lambda\\left(r\\right) / ", bar, "$ there is an event. Then ", move_to("r"), ", ", event,
                  ", and begin this loop again. Otherwise replace $r$ by ", next_time("$r$"), "."),
           if (refresh > 0) paste0("If $r' < h$: ", move_to("r'"), ", draw a new $v \\sim \\mathcal{N}\\left(0, ", if (identity) "\\mathbf{I}" else "C", "\\right)$, and begin this loop again."),
           paste0(sub("^m", "M", move_to("h")), ".", if (is.null(faces)) "" else paste0(" If $h = \\tau$, the path is reflected: ", reflect, ".")))
  steps = list(paste0("At the first use of the move", if (w$smc) " for a particle" else " in a chain", ", draw ", law, "."), time$step, as.list(loop),
               paste0("The point reached is the next value of $", x, "$. There is no acceptance step."))

  note = paste0("$\\nabla$ is the gradient in $", x, "$, and $", x, "$ and $v$ are the values at the start of the current piece of the path, with $r$ the time since then.")
  keeps = if (!is.null(m$adapted) || rotated)
    paste0(" What is kept is $w$, with $v = ", if (rotated) "M w$" else if (zig_zag) "\\left(\\sqrt{C_{11}} \\, w_{1}, \\sqrt{C_{22}} \\, w_{2}, \\ldots\\right)$" else "L w$ and $C = L L^{\\top}$ (Cholesky)", if (!is.null(m$adapted)) ", so $v$ changes when $C$ does." else ".")
  list(head = "The parameters move along a path, at a velocity $v$ that changes at random times (events). After a time $r$ with no event, the position, the gradient there and the rate of events are:",
       lines = lines,
       where = c(time$where, horizon$where,
                 if (is.null(C)) paste0("$C$, ", if (zig_zag) "whose diagonal has the squares of the speeds" else "the covariance matrix of the velocity", if (is.null(m$adapted)) "" else ", at the start", ": $\\mathbf{I}$ (default)")
                 else where_item("C", C, w, paste0(if (zig_zag && !rotated) "whose diagonal has the squares of the speeds" else "the covariance matrix of the velocity", if (is.null(m$adapted)) "" else ", at the start"), covariance = TRUE),
                 if (rotated) paste0("$M$: ", if (rotation == "cholesky") "the lower Cholesky factor of $C$" else "the symmetric square root of $C$", ", so that $C = M M^{\\top}$"),
                 if (boomerang) (if (is.null(mean)) paste0("$x^{*}$, the centre", if (is.null(m$adapted)) "" else ", at the start", ": $0$ (default)") else where_item("x^{*}", mean, w, if (is.null(m$adapted)) "the centre" else "the centre, at the start")),
                 if (!zig_zag) where_item("\\rho", refresh, w, "the rate of refreshments of the velocity", !is_given(a, "refresh")),
                 if (safety > 1) where_item("c", safety, w, "the factor that makes the bounds larger")),
       text = c(note, if (boomerang) paste0("The path is an ellipse about $x^{*}$, and $g$ is the gradient of $\\log ", m$target, "$ less that of the log density of $\\mathcal{N}\\left(x^{*}, C\\right)$, so there are no events if the target is that normal distribution."),
                if (!is.null(batch)) c(minibatch_text(batch, paste0("$", gradient, "$"), "for each rate"), "An event uses the same estimate as the rate that made it. Where a piece of the path starts, an estimate that was already made at that point is used again.")),
       steps_head = "One use of the move:", steps = steps,
       after = c(pdmp_kept(m, w, keeps), after, pdmp_violations, horizon$text,
                 if (!is.null(faces)) "If the gradient is not finite at the end of $\\left[0, h\\right]$ (where the density is 0 at a face), $h$ is halved until it is, and nothing is reflected then.",
                 if (isTRUE(if ("skeleton" %in% names(a$values)) argument(a, "skeleton"))) "The start and the end of the path, and the point and the velocity after each event, are stored too."),
       reads = "$g$", ratio = "none")
}

local_bps_template <- function(a, m, w)
{
  x = m$x
  C = argument(a, "mass")
  identity = is.null(C) && is.null(m$adapted)
  time = pdmp_time(a, w)
  horizon = pdmp_horizon(a, w)
  faces = pdmp_faces(a)
  transformed = length(m$entry$transform) > 0
  if (transformed)
    faces = NULL
  refresh = argument(a, "refresh")
  locally = argument(a, "refreshment") == "local"
  safety = argument(a, "safety")
  monotone = argument(a, "bound") == "monotone"
  times = if (safety > 1) "$c$ times " else ""
  law = if (identity) "\\mathcal{N}\\left(0, 1\\right)" else "\\mathcal{N}\\left(0, C_{ii}\\right)"
  events = c(
    "If it is the end of the interval of factor $k$, give that factor a new clock.",
    paste0("If it is the proposed time $s_{k}$ of factor $k$: with probability $\\lambda_{k} / \\bar{\\lambda}_{k}$, with $\\lambda_{k}$ the rate at that time, there is an event. Then set $v_{S_{k}} \\leftarrow v_{S_{k}} - 2 \\, \\frac{v_{S_{k}}^{\\top} g_{k}}{",
           if (identity) "g_{k}^{\\top} g_{k}} \\, g_{k}" else "g_{k}^{\\top} C_{k} \\, g_{k}} \\, C_{k} \\, g_{k}", "$, and give a new clock to every factor that reads an element in $S_{k}$. Otherwise add another draw from $\\mathrm{Exp}\\left(\\bar{\\lambda}_{k}\\right)$ to $s_{k}$."),
    if (refresh > 0) (if (locally) paste0("If it is a refreshment: choose a factor $k$, each with probability $1 / K$, draw a new $v_{i} \\sim ", law, "$ for each $i$ in $S_{k}$, and give a new clock to every factor that reads one of these elements.")
                      else paste0("If it is a refreshment: draw a new $v_{i} \\sim ", law, "$ for every $i$, and give every factor a new clock.")),
    if (!is.null(faces)) paste0("If it is the time at which $", x, "_{i}$ reaches a face of the support, ", faces$text, ": set $v_{i} \\leftarrow -v_{i}$, and give a new clock to every factor that reads $", x, "_{i}$."))
  list(head = "The parameters move along a path, at a velocity $v$ that changes at random times (events). The target is written as a product of factors $f_{1}, \\ldots, f_{K}$, and each has events of its own, at the rate",
       lines = c("\\lambda_{k} &= \\max\\left\\{0, -v_{S_{k}}^{\\top} g_{k}\\right\\}", paste0("g_{k} &= \\nabla_{S_{k}} \\log f_{k}\\left(", x, "\\right)")),
       where = c(time$where, horizon$where,
                 if (is.null(C)) paste0("$C$, whose diagonal has the variances of the velocity", if (is.null(m$adapted)) "" else ", at the start", ": $\\mathbf{I}$ (default)")
                 else where_item("C", C, w, paste0("whose diagonal has the variances of the velocity (the rest of it is not used)", if (is.null(m$adapted)) "" else ", at the start"), covariance = TRUE),
                 where_item("\\rho", refresh, w, "the rate of refreshments of the velocity", !is_given(a, "refresh")),
                 if (safety > 1) where_item("c", safety, w, "the factor that makes the bounds larger")),
       text = c(paste0("$S_{k}$ is the set of the elements of $", x, "$ that $f_{k}$ depends on, and $v_{S_{k}}$ has those elements of $v$. ", if (identity) "" else "$C_{k}$ is the diagonal matrix with the $C_{ii}$ of those elements. ",
                       "Each term of a statement in a loop, in the prior or the likelihood, is a factor. A part of the target that is not such a product of terms is one factor.",
                       if (transformed) " For the transformed scale, the $\\log\\left|\\partial / \\partial z\\right|$ term of each element is one more factor." else ""),
                paste0("To give factor $k$ a new clock at time $t$: set $h = \\min\\left\\{H, \\Delta - t\\right\\}$", if (is.null(faces)) "" else ", or less if an element in $S_{k}$ reaches a face of the support before that",
                       "; set the bound $\\bar{\\lambda}_{k}$ to ", times, if (monotone) "the larger of its rates at the two ends of $\\left[t, t + h\\right]$ along the present path" else "the largest value of its rate on $\\left[t, t + h\\right]$, along the present path, that is found by Brent's method (at most 12 values), with the two ends included",
                       "; and set $s_{k} = t$ plus a draw from $\\mathrm{Exp}\\left(\\bar{\\lambda}_{k}\\right)$. If $s_{k} > t + h$, there is no proposed time in this interval.")),
       steps_head = "One use of the move:",
       steps = list(paste0("At the first use of the move", if (w$smc) " for a particle" else " in a chain", ", draw $v_{i} \\sim ", law, "$ for every $i$."), time$step, "Give every factor a clock.",
                    as.list(c(paste0("Find the earliest of the proposed times, the ends of the intervals", if (refresh > 0) ", the next refreshment (the first after a time drawn from $\\mathrm{Exp}\\left(\\rho\\right)$)" else "", if (is.null(faces)) "" else ", the times at which an element reaches a face",
                                     ". If it is after $\\Delta$, set $", x, " \\leftarrow ", x, " + \\left(\\Delta - t\\right) v$ and stop. Otherwise move there, $", x, "$ changing at velocity $v$, set $t$ to it, do one of these, and find the next:"), Filter(Negate(is.null), events)))),
       after = c("There is no acceptance step.", pdmp_kept(m, w, if (!is.null(m$adapted)) " What is kept is $w$, with $v_{i} = \\sqrt{C_{ii}} \\, w_{i}$, so $v$ changes when $C$ does."),
                 if (monotone) "A bound holds if the rate has no higher value between the two ends, for example if $f_{k}$ is log-concave." else "A bound is too small if the search misses the highest peak of the rate.",
                 pdmp_violations, horizon$text,
                 if (!is.null(faces)) "If a rate is not finite at the end of its interval (where a density is 0 at a face), $h$ is halved until it is."),
       reads = "the rates", ratio = "none")
}

bouncy_template <- function(a, m, w)
{
  x = m$x
  C = argument(a, "mass")
  bounce = argument(a, "bounce")
  rho = argument(a, "persistence")
  if (!(bounce %in% c("outer", "inner", "normal")) || (rho >= 1))
    stop("write_algorithm: bouncy: bounce is outer, inner or normal, and persistence is below 1.", call. = FALSE)
  x1 = paste0(x, "_{1}")
  x2 = paste0(x, "_{2}")
  pi = function(at) paste0(m$target, bracketed(at))
  Cp = function(p) if (is.null(C)) p else paste0("C \\, ", p)
  gC = if (is.null(C)) "g^{\\top}" else "g^{\\top} C \\,"
  reflected = paste0("2 \\, \\frac{", gC, " p}{", gC, " g} \\, g")
  lines = c(paste0(x1, " &= ", x, " + \\varepsilon \\, ", Cp("p")), paste0("\\alpha_{1} &= \\min\\left\\{1, \\frac{", pi(x1), "}{", pi(x), "}\\right\\}"),
            paste0("g &= ", grad(m, if (bounce == "inner") x else x1)),
            paste0("p' &= ", if (bounce == "normal") paste0("-p + ", reflected) else paste0("p - ", reflected)))
  lines = if (bounce == "inner")
    c(lines, paste0("\\alpha_{2} &= \\min\\left\\{1, \\frac{1 - \\min\\left\\{1, ", pi(paste0(x, " - \\varepsilon \\, ", Cp("p'"))), " / ", pi(x), "\\right\\}}{1 - \\alpha_{1}}\\right\\}"))
  else c(lines, paste0(x2, " &= ", x1, " + \\varepsilon \\, ", Cp("p'")),
         paste0("\\alpha_{2} &= \\min\\left\\{1, \\frac{", pi(x2), " \\left(1 - \\min\\left\\{1, ", pi(x1), " / ", pi(x2), "\\right\\}\\right)}{", pi(x), " \\left(1 - \\alpha_{1}\\right)}\\right\\}"))
  law = if (is.null(C)) "\\mathcal{N}\\left(0, \\mathbf{I}\\right)" else "\\mathcal{N}\\left(0, C^{-1}\\right)"
  list(head = "The state has a momentum $p$ as well. From $p$ and the current value, write", lines = lines,
       where = c(where_item("\\varepsilon", argument(a, "step"), w, "the step size"),
                 if (is.null(C)) "Covariance matrix of the momentum: $\\mathbf{I}$ (default)" else where_item("C", C, w, "the inverse of the covariance matrix of the momentum", covariance = TRUE),
                 where_item("\\rho", rho, w, "the part of the momentum that is kept", !is_given(a, "persistence"))),
       text = paste0("$\\nabla$ is the gradient in $", x, "$."),
       steps_head = "One use of the move:",
       steps = list(paste0("At the first use of the move", if (w$smc) " for a particle" else " in a chain", ", draw $p \\sim ", law, "$."),
                    paste0("Refresh the momentum: $p \\leftarrow \\rho \\, p + \\sqrt{1 - \\rho^{2}} \\, \\xi$, with $\\xi \\sim ", law, "$."),
                    paste0("With probability $\\alpha_{1}$, set $", x, " \\leftarrow ", x1, "$ and stop ($p$ stays)."),
                    if (bounce == "inner") paste0("Otherwise, with probability $\\alpha_{2}$, set $p \\leftarrow p'$ and stop ($", x, "$ stays).")
                    else paste0("Otherwise, with probability $\\alpha_{2}$, set $\\left(", x, ", p\\right) \\leftarrow \\left(", x2, ", p'\\right)$ and stop."),
                    paste0("Otherwise set $p \\leftarrow -p$ ($", x, "$ stays).")),
       after = c(paste0("The momentum $p$ is kept from one use of the move to the next", if (w$smc) ", and stays with the particle when that is resampled" else "", "."),
                 paste0("If ", if (bounce == "inner") "" else paste0("$", pi(x1), " = 0$ or "), "$g$ is not finite, $\\alpha_{2} = 0$.")),
       reads = "$\\alpha_{1}$ and $\\alpha_{2}$", ratio = "none")
}

# the coupling of bps and boomerang in a pair of chains (what PDMPMCMC::can_couple refuses is refused here)
pdmp_coupling <- function(entry, kind, w)
{
  document = w$document
  node = entry[[kind]]
  a = bound_arguments(node, kind, w$constants)
  refuse = function(why) stop("write_algorithm: unbiased_MCMC() stops for this algorithm: ", why, ".", call. = FALSE)
  if (!(node$type %in% c("bps", "boomerang")))
    refuse(paste(node$type, "cannot be coupled (bps and boomerang can)"))
  if (!(a$values$refresh > 0))
    refuse("two chains can meet only at refreshments of the velocity, so refresh must be above 0")
  if (is_given(a, "subsample"))
    refuse("gradients from minibatches cannot be coupled")
  if (is_given(a, "tune_iterations") || !is.null(entry$mh_adaptor) || !is.null(entry$mh_adaptors))
    refuse("the move adapts, and the moves of a pair must stay the same")
  boomerang = node$type == "boomerang"
  z = if (length(entry$transform) > 0) " (on the transformed scale)" else ""
  c(document$paragraph(paste0("Coupling of the two chains, by their refreshments: write $x$ and $y$ for the two chains' values", z, ", and $C = L L^{\\top}$ (Cholesky). The process runs for the same time $\\Delta$ in both, their refreshments are at the same times, and the random numbers for the times of events and for accepting them are the same. At a refreshment, let $d$ be the time until the next one, a draw from $\\mathrm{Exp}\\left(\\rho\\right)$. The new velocities are $v_{x} = L w_{x}$ and $v_{y} = L w_{y}$:")),
    document$steps(list(
      "Draw $w_{x} \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)$ and $u \\sim \\mathcal{U}\\left(0, 1\\right)$.",
      paste0("Set $\\delta = ", if (boomerang) "\\frac{\\cos d}{\\sin d}" else "\\frac{1}{d}", " \\, L^{-1} \\left(x - y\\right)$. With this difference between $w_{y}$ and $w_{x}$, the chains are at the same point after the time $d$ if neither has an event before."),
      "If $u \\le \\exp\\left(\\frac{1}{2} \\left\\|w_{x}\\right\\|^{2} - \\frac{1}{2} \\left\\|w_{x} + \\delta\\right\\|^{2}\\right)$, set $w_{y} = w_{x} + \\delta$.",
      "Otherwise set $w_{y} = w_{x} - 2 \\, e \\, e^{\\top} w_{x}$, with $e = \\delta / \\left\\|\\delta\\right\\|$.")),
    document$paragraph("Each velocity has its own correct distribution. When the chains are at the same point at a refreshment, $\\delta = 0$ and their new velocities are equal, so they stay together. The chains have met only when their velocities are equal too."))
}

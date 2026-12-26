# write_algorithm() for path_sampling() and bridge_sampling(). Written from R/path_sampling.R and R/bridge_sampling.R.
# Both run other samplers (chains at points of a path, an SMC sampler, pairs of coupled chains) and make an estimate
# from their draws: the estimate is written here, and the sampler by its own text (describe_mcmc() and so on), with
# the target that it has in the run.

# the target of a sampler, up to a constant; w$held: some factors at powers that are held (list(letter, raised, from))
target_product <- function(w)
{
  held = w$held
  if (is.null(held) || (length(c(held$raised, held$from)) == 0))
    return(factor_product(w$target_factors, w))
  power = function(numbers, exponent) paste0(if (length(numbers) == 1) factor_product(numbers, w) else paste0("\\left(", factor_product(numbers, w), "\\right)"), "^{", exponent, "}")
  rest = setdiff(w$target_factors, c(held$raised, held$from))
  paste(c(if (length(rest) > 0) factor_product(rest, w), if (length(held$from) > 0) power(held$from, paste0("1 - ", held$letter)), if (length(held$raised) > 0) power(held$raised, held$letter)), collapse = " \\, ")
}

# the factors that an annealing (sequence = annealing(...)) raises, and those that it lowers
held_powers <- function(sequences, recipe, w, letter = "\\lambda")
{
  listed = sequences$sequences[[1]]$arguments$factors
  target = w$target_factors
  if (is.null(listed) && !is.null(recipe$is_proposal))
    not_described("an annealing without factors, with a proposal for the first particles")
  list(letter = letter, raised = if (is.null(listed)) setdiff(target, target[vapply(w$factors[target], is_prior_factor, logical(1))]) else as.integer(listed), from = as.integer(unlist(recipe$annealing_from)))
}

# the path of a run: list(annealed, l (its letter), at (its values' letter), values, U, lines ...)
evidence_path <- function(run, w)
{
  sequence = run$sequences$sequences[[1]]
  annealed = !identical(as.character(sequence$builtin), "parameter")
  if (annealed)
  {
    held = held_powers(run$sequences, run$recipe, w)
    if (length(intersect(c(held$raised, held$from), w$estimated_factors)) > 0)
      stop("write_algorithm: ", run$name, "() needs factors with exact values along the path, and one is an estimate, so the run would stop.", call. = FALSE)
    signs = c(paste0("\\log ", vapply(held$raised, function(k) factor_product(k, w), character(1))), if (length(held$from) > 0) paste0("- \\log ", vapply(held$from, function(k) factor_product(k, w), character(1))))
    return(list(annealed = TRUE, l = "\\lambda", held = held, U = gsub("+ -", "-", paste(signs, collapse = " + "), fixed = TRUE), values = NULL, name = "the power"))
  }
  s = symbol_of(as.character(sequence$arguments[[1]]), w)
  listed = sequence$arguments$factors
  list(annealed = FALSE, l = s, held = list(letter = s, raised = integer(0), from = integer(0)), values = as.numeric(sequence$arguments[[2]]), used = if (is.null(listed)) w$target_factors else as.integer(listed), all = is.null(listed), name = paste0("$", s, "$"))
}

path_section <- function(path, w, slope = TRUE)
{
  document = w$document
  l = path$l
  held = w$held
  w$held = path$held
  product = target_product(w)
  w$held = held
  c(document$heading("The path"),
    document$paragraph(paste0("Let $\\pi_{", l, "}$ be the distribution of the parameters $X$", if (path$annealed) "" else paste0(" other than $", l, "$"), " whose density is proportional to")),
    document$display(paste0("q_{", l, "}\\left(X\\right) &= ", product)),
    if (!path$annealed) document$paragraph(paste0("with $", l, "$ held at its value, and all the factors with their normalising constants.")),
    document$paragraph(paste0("and let $Z\\left(", l, "\\right)$ be the integral of $q_{", l, "}$. The factors are")),
    factor_items(w),
    if (slope) c(document$paragraph(paste0("The estimate uses the identity")),
      document$display(paste0("\\frac{d}{d ", l, "} \\log Z\\left(", l, "\\right) &= \\mathbb{E}_{", l, "}\\left[U_{", l, "}\\left(X\\right)\\right], \\quad U_{", l, "}\\left(X\\right) = ", path_slope(path, w))),
      document$paragraph(paste0("where $\\mathbb{E}_{", l, "}$ is the expected value under $\\pi_{", l, "}$", if (path$annealed) paste0(" ($U$ does not depend on $", l, "$)") else ", and the derivative is the exact one", "."))))
}
path_slope <- function(path, w)
  if (path$annealed) path$U else paste0("\\frac{\\partial}{\\partial ", path$l, "} ", if (length(path$used) == 1) paste0("\\log ", factor_product(path$used, w)) else paste0("\\log\\left(", factor_product(path$used, w), "\\right)"))

numbers_listed <- function(x, w)
  if (length(x) <= w$max_values) paste0("$", vapply(x, number_tex, character(1)), "$", collapse = ", ") else paste0("$", length(x), "$ values from $", number_tex(x[1]), "$ to $", number_tex(x[length(x)]), "$")

# the text of a sampler that the function runs, with its own target
sampler_text <- function(inner, w, held = NULL, start = NULL)
{
  w$smc = inner$name %in% c("SMC_with_MCMC", "SMC_marginal")
  w$run_name = inner$name
  sub = if (is.null(held)) "" else paste0("_{", held$letter, "}")
  w$pi = if (w$smc) "\\gamma_{t}" else paste0("\\pi", sub)
  w$pi_tilde = if (w$smc) "\\tilde{\\gamma}_{t}" else paste0("\\tilde{\\pi}", sub)
  w$start_text = start
  prepare_description(inner, w)
  w$held = held
  # (its seed is given with the estimate, as the points of the path have different ones)
  inner$seed_elsewhere = !is.null(held)
  out = switch(inner$name, MCMC = describe_mcmc(inner, w), unbiased_MCMC = describe_unbiased_mcmc(inner, w), SMC_with_MCMC = describe_smc(inner, w))
  w$held = w$start_text = NULL
  out
}

# where the chains start: at draws from the prior, or at the values given
path_start <- function(run, path, w, both = FALSE)
{
  l = if (path$annealed) "" else paste0(", with $", path$l, "$ at its value")
  if (length(run$initial_values) == 0)
    return(paste0(if (both) "Draw $X_{0}$ and $Y_{0}$ independently" else "Draw $X$", " from the prior", if (path$annealed) "" else paste0(" (where it reads $", path$l, "$, with the first value of the path)"), l, "."))
  text = sub("\\.$", "", start_text(list(initial_values = run$initial_values[1], recipe = run$recipe), w, w$add_missing))
  paste0(if (both) paste0(sub("^Start", "Start both chains", text), l, ". These are $X_{0}$ and $Y_{0}$.") else paste0(text, l, "."))
}

# the trapezoidal rule over the points of a path
trapezoid_tex <- function(l) paste0("\\sum_{j = 1}^{J - 1} \\frac{", l, "_{j + 1} - ", l, "_{j}}{2} \\left(\\hat{E}_{j} + \\hat{E}_{j + 1}\\right)")

# density of the points of the unbiased method after a pilot (path_density())
tuned_density_steps <- function(run, path, w)
  list(paste0("For each value $g_{1} < g_{2} < \\ldots$ of the grid (", numbers_listed(sort(unique(run$grid)), w), "): run $", number_tex(run$pilot_pairs), "$ pairs of chains with $", path$l, " = g_{j}$, as below, and let $h_{j}$ be the square root of the average of their $H^{2}$."),
       "Let $q$ be the density proportional to the piecewise linear function that has the value $h_{j}$ at $g_{j}$.")

describe_path_sampling <- function(run, w)
{
  document = w$document
  out = character(0)
  add = function(x) out <<- c(out, x)
  path = evidence_path(run, w)
  l = path$l
  mark = function(argument) default_mark(argument, w)
  add(path_section(path, w, run$method != "tempering"))
  ends = if (path$annealed) "\\log Z\\left(1\\right) - \\log Z\\left(0\\right)" else paste0("\\log Z\\left(", number_tex(path$values[length(path$values)]), "\\right) - \\log Z\\left(", number_tex(path$values[1]), "\\right)")
  if (!path$annealed && !is.null(run$grid) && (run$method %in% c("mcmc", "tempering")))
    ends = paste0("\\log Z\\left(", number_tex(run$grid[length(run$grid)]), "\\right) - \\log Z\\left(", number_tex(run$grid[1]), "\\right)")
  inner = run$inner_runs[[1]]
  number = function(v) paste0("$", number_tex(v), "$")
  grid = if (is.null(run$grid)) path$values else run$grid
  if (run$method == "mcmc")
  {
    add(document$heading("Settings"))
    add(document$items(c(paste0("Points of the path, $", l, "_{1}, \\ldots, ", l, "_{J}$: ", numbers_listed(grid, w), mark("grid")), paste0("Share of each chain that is discarded: ", number(run$discard), mark("discard")), paste0("Seed: $\\varsigma = ", number_tex(run$seed), "$", mark("seed")))))
    add(document$heading("The estimate"))
    add(document$steps(list(
      paste0("For $j = 1, \\ldots, J$: run the chain below with $", l, " = ", l, "_{j}$, with a start of its own and seed $\\varsigma + j$. Leave out the first $\\lfloor ", number_tex(run$discard), " \\, n \\rfloor$ of its $n$ stored points. Let $\\hat{E}_{j}$ be the average of $U_{", l, "_{j}}\\left(X\\right)$ over the others."),
      paste0("The estimate of $", ends, "$ is"))))
    add(document$display(paste0("&", trapezoid_tex(l))))
    add(document$paragraph("The error of this trapezoidal rule stays however long the chains are, and becomes smaller with more points."))
    add(document$paragraph(paste0("The chain, for one value of $", l, "$, is this one.")))
    add(sampler_text(inner, w, path$held, path_start(run, path, w)))
  }
  else if (run$method == "smc")
  {
    add(document$heading("The estimate"))
    if (path$annealed)
      add(document$paragraph(paste0("One run of the SMC sampler below is made. The estimate of $", ends, "$ is its estimate of the log evidence by path sampling, described below, less that of the target that the sequence starts from (the first term of it, if it has one).")))
    else
    {
      add(document$steps(list(
        paste0("Run the SMC sampler below once. At each target $j = 1, \\ldots, J$, with its value $", l, "_{j}$, take the particles after they are reweighted and before they are resampled, $X_{i}$ with weights $W_{i}$, and let $\\hat{E}_{j} = \\sum_{i} W_{i} \\, U_{", l, "_{j}}\\left(X_{i}\\right)$."),
        paste0("The estimate of the change of $\\log Z$ from the first of these values to the last is"))))
      add(document$display(paste0("&", trapezoid_tex(l))))
    }
    add(sampler_text(inner, w))
  }
  else if (run$method == "unbiased")
  {
    tuned = identical(run$powers, "tuned")
    interval = if (path$annealed) c(0, 1) else range(path$values)
    span = paste0("\\left[", number_tex(interval[1]), ", ", number_tex(interval[2]), "\\right]")
    down = !path$annealed && (path$values[length(path$values)] < path$values[1])
    if (is.null(run$grid)) run$grid = path$values
    add(document$heading("Settings"))
    add(document$items(c(paste0("Number of pairs: $P = ", number_tex(run$pairs), "$", mark("pairs")), paste0("Distribution of the points: ", if (tuned) "tuned by a pilot run" else "uniform", mark("powers")), paste0("Level of the interval: ", number(run$level), mark("level")), paste0("Seed: ", number(run$seed), mark("seed")))))
    add(document$heading("The estimate"))
    add(document$paragraph("This is the estimator of Rischard, Jacob and Pillai (2018)."))
    add(document$steps(c(if (tuned) tuned_density_steps(run, path, w) else list(paste0("Let $q$ be the uniform density on $", span, "$.")),
      list(paste0("For $p = 1, \\ldots, P$, independently: draw $", l, "_{p} \\sim q$, and run the pair of chains below with $", l, " = ", l, "_{p}$. It gives $H_{p}$, the unbiased estimate of $\\mathbb{E}_{", l, "_{p}}\\left[U_{", l, "_{p}}\\left(X\\right)\\right]$: the $H$ below with $h = U_{", l, "_{p}}$."),
           paste0("With $V_{p} = ", if (down) "-" else "", "H_{p} / q\\left(", l, "_{p}\\right)$, the estimate of $", ends, "$ is the average of the $V_{p}$. It is unbiased. Its standard error is the standard deviation of the $V_{p}$ divided by $\\sqrt{P}$, and the interval is the estimate $\\pm ", number_tex(signif(stats::qnorm(1 - (1 - run$level) / 2), 4)), "$ standard errors.")))))
    if (down)
      add(document$paragraph(paste0("(The minus sign is there because the path goes down, from $", number_tex(path$values[1]), "$ to $", number_tex(path$values[length(path$values)]), "$.)")))
    add(sampler_text(inner, w, path$held, path_start(run, path, w, TRUE)))
  }
  else
    add(describe_tempering(run, path, ends, w))
  out
}

# --- simulated tempering -------------------------------------------------------------------------------

describe_tempering <- function(run, path, ends, w)
{
  document = w$document
  mark = function(argument) default_mark(argument, w)
  l = path$l
  inner = run$inner_runs[[1]]
  random = !is.null(inner$weights$func)
  grid = if (is.null(run$grid)) path$values else run$grid
  n = length(grid)
  rounds = run$rounds
  short = "\\max\\left\\{50, \\lceil " %+% number_tex(run$pilot) %+% " N \\rceil\\right\\}"
  c(document$heading("Settings"),
    document$items(c(paste0("Points of the path, $", l, "_{1}, \\ldots, ", l, "_{J}$: ", numbers_listed(grid, w), mark("grid")), paste0("Share of the iterations for a pilot: $", number_tex(run$pilot), "$", mark("pilot")),
                     paste0("Share of each chain that is discarded: $", number_tex(run$discard), "$", mark("discard")), if (rounds > 1) paste0("Rounds: $", number_tex(rounds), "$"), paste0("Seed: $", number_tex(run$seed), "$", mark("seed")))),
    document$heading("The estimate"),
    document$paragraph(paste0("One chain moves over $X$ and the number $j$ of a point of the path (simulated tempering). Its target is proportional to $q_{", l, "_{j}}\\left(X\\right) e^{-c_{j}}$, with constants $c_{1}, \\ldots, c_{J}$ that make it visit all the points.")),
    document$steps(c(
      list(paste0("The pilot: for each $j$, run the chain below with $", l, " = ", l, "_{j}$ held, and $", short, "$ iterations in place of $N$. Leave out the first share of each. Set $c_{j}$ to the estimate of $\\log Z\\left(", l, "_{j}\\right) - \\log Z\\left(", l, "_{1}\\right)$ from the bridges below between neighbouring points.")),
      if (rounds > 1) list(paste0("For $r = 1, \\ldots, ", number_tex(rounds - 1), "$: run the chain over $X$ and $j$, in the next step, with $", short, "$ iterations, and set $c_{j} = \\hat{c}_{j}$, its estimates below.")),
      list(c(list(paste0("Run the chain over $X$ and $j$ for $N$ iterations, from ", if (length(run$initial_values) > 0) "the initial value given" else "a draw from the prior", " and $j = 1$. One iteration is", if (random) ", each with probability $\\frac{1}{2}$, one of these" else "", ":")),
             list(paste0("Change $X$ by ", if (random) "one of the moves below, drawn as said there" else "the moves below", ", with $", l, " = ", l, "_{j}$."),
                  paste0("Propose $j' = j + 1$ or $j' = j - 1$, each with probability $\\frac{1}{2}$. If there is no such point $j$ does not change. Otherwise $j \\leftarrow j'$ with probability $\\min\\left\\{1, \\frac{q_{", l, "_{j'}}\\left(X\\right) e^{-c_{j'}}}{q_{", l, "_{j}}\\left(X\\right) e^{-c_{j}}}\\right\\}$."))),
           "Leave out the first share of its stored points. The estimates are, with averages over the $n$ others,"))),
    document$display(c(paste0("p_{j}\\left(X\\right) &= \\frac{q_{", l, "_{j}}\\left(X\\right) e^{-c_{j}}}{\\sum_{i} q_{", l, "_{i}}\\left(X\\right) e^{-c_{i}}}, \\quad \\bar{p}_{j} = \\frac{1}{n} \\sum_{X} p_{j}\\left(X\\right)"),
                       "\\hat{c}_{j} &= c_{j} - c_{1} + \\log \\bar{p}_{j} - \\log \\bar{p}_{1}")),
    document$paragraph(paste0("The estimate of $", ends, "$ is $\\hat{c}_{J}$. Its standard error is that of the average of $p_{J}\\left(X\\right) / \\bar{p}_{J} - p_{1}\\left(X\\right) / \\bar{p}_{1}$, by batch means: with $b = \\lfloor \\sqrt{n} \\rfloor$ and $B = \\lfloor n / b \\rfloor$ batches of $b$ consecutive points, $\\sqrt{V / B}$, where $V$ is the sample variance of the averages of the batches.")),
    bridge_text(path, w, "mcmc", 1e-10, 1000, "The bridges between the points"),
    document$paragraph("With the points of the chain over $X$ and $j$, put together by their $j$, in place of the chains at each point, the same bridges give a second estimate, if there are at least 20 points for each $j$."),
    document$paragraph(paste0("The chain with $", l, "$ held is this one.")),
    sampler_text(inner, w, path$held, path_start(run, path, w)))
}

# --- bridges ---------------------------------------------------------------------------------------------

# Meng and Wong's estimate between neighbouring points of a path (bridge_chain())
bridge_text <- function(path, w, sampler, tolerance, most, heading)
{
  document = w$document
  l = path$l
  ratio = function(a, b) if (path$annealed) paste0("\\exp\\left(\\left(", l, "_{", a, "} - ", l, "_{", b, "}\\right) U\\left(X\\right)\\right)") else paste0("\\frac{q_{", l, "_{", a, "}}\\left(X\\right)}{q_{", l, "_{", b, "}}\\left(X\\right)}")
  c(document$heading(heading),
    document$paragraph(paste0("For neighbouring points $j$ and $j + 1$, let $\\rho\\left(X\\right) = ", ratio("j + 1", "j"), "$",
                              if (path$annealed) paste0(", with $U\\left(X\\right) = ", path$U, "$") else if (path$all) "" else paste0(" (only the factors ", factor_list(path$used, w), " are evaluated for it: the others are taken not to depend on $", l, "$)"),
                              ". Let $\\langle \\cdot \\rangle_{j}$ be the average over the draws at point $j$", if (sampler == "smc") ", with their weights $W_{i}$" else "", ", and $n_{j}$ their effective number. ", if (sampler == "smc") "This is $n_{j} = 1 / \\sum_{i} W_{i}^{2}$." else
      "For $n$ values, in $B$ batches of $b = \\lfloor \\sqrt{n} \\rfloor$ consecutive ones, it is $\\min\\left\\{n, B V / V_{B}\\right\\}$, with $V$ the sample variance of $\\log \\rho$ over the values and $V_{B}$ that of its averages over the batches ($n$, if $B < 2$ or $V = 0$).")),
    document$paragraph("The ratio $r = Z_{j + 1} / Z_{j}$ is estimated by the optimal bridge of Meng and Wong (1996), the solution of"),
    document$display(c("r &= \\frac{\\left\\langle \\rho / \\left(a_{1} \\rho + a_{0} r\\right) \\right\\rangle_{j}}{\\left\\langle 1 / \\left(a_{1} \\rho + a_{0} r\\right) \\right\\rangle_{j + 1}}, \\quad a_{0} = \\frac{n_{j}}{n_{j} + n_{j + 1}}, \\quad a_{1} = 1 - a_{0}")),
    document$paragraph(paste0("found by putting the last $r$ in the right-hand side, from $r = e^{\\mu}$ with $\\mu$ the median of $\\log \\rho$ over the draws at both points, until $\\log r$ changes by less than $", number_tex(tolerance), "$, or ", most, " times.")))
}
bridge_error_tex <- function() c("e_{j} &= \\frac{V_{j}\\left(f\\right)}{n_{j} \\left\\langle f \\right\\rangle_{j}^{2}} + \\frac{V_{j + 1}\\left(g\\right)}{n_{j + 1} \\left\\langle g \\right\\rangle_{j + 1}^{2}}, \\quad f = \\frac{\\rho}{a_{1} \\rho + a_{0} r}, \\quad g = \\frac{1}{a_{1} \\rho + a_{0} r}")

describe_bridge_sampling <- function(run, w)
{
  if (run$bridge == "normal")
    return(describe_normal_bridge(run, w))
  document = w$document
  out = character(0)
  add = function(x) out <<- c(out, x)
  mark = function(argument) default_mark(argument, w)
  path = evidence_path(run, w)
  l = path$l
  tuned = identical(run$grid, "tuned")
  smc = run$sampler == "smc"
  if (run$sampler == "tempering")
  {
    ends = if (path$annealed) "\\log Z\\left(1\\right) - \\log Z\\left(0\\right)" else paste0("\\log Z\\left(", l, "_{J}\\right) - \\log Z\\left(", l, "_{1}\\right)")
    if (is.null(run$grid) && path$annealed)
      run$grid = (0:20 / 20)^5
    add(path_section(path, w, FALSE))
    add(document$paragraph("The estimate returned is the second one below: that of the bridges from the points of the chain over $X$ and $j$. Its standard error is the square root of the sum of the relative errors of the bridges,"))
    add(document$display(bridge_error_tex()))
    add(document$paragraph("with $V_{j}$ the variance over the draws at point $j$. The run stops if a point has fewer than 20 of them."))
    add(describe_tempering(run, path, ends, w))
    return(out)
  }
  add(path_section(path, w, FALSE))
  grid = if (is.null(run$grid) || tuned) (if (path$annealed) (0:20 / 20)^5 else path$values) else run$grid
  if (!smc)
  {
    add(document$heading("Settings"))
    add(document$items(c(paste0("Points of the path, $", l, "_{1}, \\ldots, ", l, "_{J}$: ", numbers_listed(grid, w), mark("grid"), if (tuned) ", for the pilot; then tuned" else ""), if (tuned) paste0("Share of the iterations for the pilot: $", number_tex(run$pilot), "$", mark("pilot")),
                         paste0("Share of each chain that is discarded: $", number_tex(run$discard), "$", mark("discard")), paste0("Seed: $\\varsigma = ", number_tex(run$seed), "$", mark("seed")))))
  }
  add(document$heading("The estimate"))
  chains = paste0("For $j = 1, \\ldots, J$: run the chain below with $", l, " = ", l, "_{j}$, with a start of its own and seed $\\varsigma + j$. The draws at point $j$ are its $n$ stored points, less the first $\\lfloor ", number_tex(run$discard), " \\, n \\rfloor$.")
  add(document$steps(Filter(Negate(is.null), list(
    if (tuned) paste0("The pilot: do the next steps with $\\max\\left\\{50, \\lceil ", number_tex(run$pilot), " N \\rceil\\right\\}$ iterations in place of $N$ and seed $\\varsigma + 1000$. For each bridge let $d_{j}^{2}$ be the average of the variances of $\\log \\rho$ over the draws at $j$ and over those at $j + 1$. Put the points at the places $0, d_{1}, d_{1} + d_{2}, \\ldots$ of a line, and let $", l, "$ be linear between them. The new points, as many, are the values at equal distances along this line, with the same ends."),
    if (smc) paste0("Run the SMC sampler below once. Its targets, at the values $", l, "_{1}, \\ldots, ", l, "_{J}$, are the points of the path. The draws at point $j$ are the particles after they are reweighted for target $j$ and before they are resampled, with their weights $W_{i}$.") else chains,
    "Estimate $\\log r_{j}$, the log of the ratio $Z_{j + 1} / Z_{j}$, for each $j < J$ by the bridge below.",
    paste0("The estimate of $\\log Z\\left(", l, "_{J}\\right) - \\log Z\\left(", l, "_{1}\\right)$ is $\\sum_{j} \\log r_{j}$. Its standard error is $\\sqrt{\\sum_{j} e_{j}}$, with the relative errors $e_{j}$ below.")))))
  if (smc && path$annealed)
  {
    add(document$paragraph(paste0("The estimate returned is that of $\\log Z\\left(1\\right) - \\log Z\\left(0\\right)$. If the first of these values is above 0 or the last below 1, the ends are added:")))
    add(document$display(c("\\log Z\\left(\\lambda_{1}\\right) - \\log Z\\left(0\\right) &= -\\log \\left\\langle e^{-\\lambda_{1} U\\left(X\\right)} \\right\\rangle_{1}", "\\log Z\\left(1\\right) - \\log Z\\left(\\lambda_{J}\\right) &= \\log \\left\\langle e^{\\left(1 - \\lambda_{J}\\right) U\\left(X\\right)} \\right\\rangle_{J}")))
  }
  add(bridge_text(path, w, run$sampler, run$tolerance, run$max_iterations, "One bridge"))
  add(document$paragraph("Its relative error (Fruhwirth-Schnatter, 2004) is"))
  add(document$display(bridge_error_tex()))
  add(document$paragraph("with $V_{j}$ the variance over the draws at point $j$."))
  add(document$paragraph(paste0(if (smc) "The sampler is this one." else paste0("The chain, for one value of $", l, "$, is this one."))))
  add(if (smc) sampler_text(run$inner_runs[[1]], w) else sampler_text(run$inner_runs[[1]], w, path$held, path_start(run, path, w)))
  out
}

# bridge = "normal": from draws of the posterior to a normal distribution fitted to half of them
describe_normal_bridge <- function(run, w)
{
  document = w$document
  mark = function(argument) default_mark(argument, w)
  if (length(intersect(w$target_factors, w$estimated_factors)) > 0)
    w$add_missing("estimated factors", "what the noise of an estimated density does to the estimate is not written out")
  supports = if (isTRUE(run$transform)) run$recipe$variable_supports else NULL
  maps = unlist(lapply(names(supports), function(v)
  {
    s = supports[[v]]
    kind = switch(as.character(s$kind), log = "lower", as.character(s$kind))
    x = symbol_of(v, w)
    low = number_tex(as.numeric(s$lower)); high = number_tex(as.numeric(s$upper))
    switch(kind, lower = paste0("$z = \\log ", if (identical(as.numeric(s$lower), 0)) x else paste0("\\left(", x, " - ", bracket_negative(low), "\\right)"), "$ for $", x, "$"), upper = paste0("$z = \\log\\left(", high, " - ", x, "\\right)$ for $", x, "$"),
           logit = paste0("$z = \\log \\frac{", x, " - ", bracket_negative(low), "}{", high, " - ", x, "}$ for $", x, "$"), NULL)
  }))
  given = isTRUE(run$samples_given)
  c(document$heading("Target"),
    document$paragraph("The estimate is of $\\log Z$, with $Z$ the integral over the parameters $X$ of"),
    document$display(paste0("\\pi\\left(X\\right) &= ", factor_product(w$target_factors, w))),
    factor_items(w),
    document$paragraph(if (length(maps) > 0) paste0("The parameters are put on scales without bounds, element by element: ", paste(maps, collapse = "; "), ". The others stay as they are. $z$ is the vector of all their elements, and $\\tilde{\\pi}\\left(z\\right) = \\pi\\left(X\\right) \\left|\\det \\partial X / \\partial z\\right|$.")
                       else "$z$ is the vector of all the elements of $X$, on their own scales, and $\\tilde{\\pi}\\left(z\\right) = \\pi\\left(X\\right)$."),
    document$heading("The estimate"),
    document$steps(list(
      if (given) "Take the draws given (samples), in the order of their chains and iterations: $z_{1}, \\ldots, z_{N}$ on the scale above."
      else paste0("Run the chain below. Leave out the points of the first $\\lfloor ", number_tex(run$burn_in), " \\, N' \\rfloor$ iterations", if (nzchar(mark("burn_in"))) " (default)" else "", ", $N'$ the number of its last one. The others are $z_{1}, \\ldots, z_{N}$ on the scale above."),
      "Fit: let $g$ be the density of the normal distribution with the mean and the sample covariance matrix of $z_{1}, z_{3}, z_{5}, \\ldots$",
      "Use $z_{2}, z_{4}, \\ldots$ as the draws from the posterior: call them $a_{1}, \\ldots, a_{n}$.",
      paste0("Draw $b_{1}, \\ldots, b_{n}$ independently from $g$ (seed ", number_tex(run$seed), ")."),
      "With $\\rho = \\tilde{\\pi} / g$, the estimate is $\\log r$ for the solution $r$ of the equation of Meng and Wong (1996):")),
    document$display("r &= \\frac{\\frac{1}{n} \\sum_{i} \\rho\\left(b_{i}\\right) / \\left(\\rho\\left(b_{i}\\right) + r\\right)}{\\frac{1}{n} \\sum_{i} 1 / \\left(\\rho\\left(a_{i}\\right) + r\\right)}"),
    document$paragraph(paste0("It is found by putting the last $r$ in the right-hand side, from the median of the $\\rho\\left(a_{i}\\right)$, until $\\log r$ changes by less than $", number_tex(run$tolerance), "$", mark("tolerance"), ", or $", number_tex(run$max_iterations), "$ times", mark("max_iterations"), ".")),
    document$paragraph("Its standard error is $\\sqrt{e}$, with the relative error (Fruhwirth-Schnatter, 2004)"),
    document$display("e &= \\frac{V\\left(f\\right)}{n \\bar{f}^{2}} + \\frac{V_{B} / B}{\\bar{g}^{2}}, \\quad f_{i} = \\frac{\\rho\\left(b_{i}\\right)}{\\rho\\left(b_{i}\\right) + r}, \\quad g_{i} = \\frac{1}{\\rho\\left(a_{i}\\right) + r}"),
    document$paragraph("Here $\\bar{f}$, $\\bar{g}$ are the averages, $V$ is the sample variance, and $V_{B}$ is the sample variance of the averages of the $g_{i}$ over $B = \\lfloor n / b \\rfloor$ batches of $b = \\lfloor \\sqrt{n} \\rfloor$ consecutive ones, because the draws of a chain are not independent."),
    if (!given) c(document$paragraph("The chain is this one."), sampler_text(run$inner_runs[[1]], w)))
}
bracket_negative <- function(x) if (startsWith(x, "-")) paste0("\\left(", x, "\\right)") else x

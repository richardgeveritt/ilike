# write_algorithm(): likelihoods estimated from simulated data, sbi(method, ...):
# ABC (euclidean_uniform_abc, lp_uniform_abc, gaussian_abc, wasserstein_abc,
# mmd_abc), synthetic likelihood (sl, and ienki_abc with epsilon = 0) and scoring
# rules (energy_score, kernel_score, mmd). Written from LpUniformABCKernelFactor,
# GaussianABCKernelFactor, DiscrepancyABCKernelFactor with discrepancy(),
# GaussianDensityEstimatorOutput and ScoringRuleDensityEstimator (src/).

abc_methods <- c("euclidean_uniform_abc", "lp_uniform_abc", "gaussian_abc", "wasserstein_abc", "mmd_abc")
scoring_rules <- c("energy_score", "kernel_score", "mmd")

# the section for factor k, as list(lines, what) or list(reason); NULL for other factors
simulated_section <- function(k, w)
{
  f = w$factors[[k]]
  if (!is.list(f$sbi_likelihood))
    return(NULL)
  tryCatch(simulated_factor_section(k, f, w), ilike_not_described = function(e) list(reason = conditionMessage(e)))
}

simulated_factor_section <- function(k, f, w)
{
  coin = !is.null(f$bernoulli_factory) # (R's name of a noise function in another language is generated, so it is not written)
  copies = f$pro_copies
  debias = f$sbi_debias
  known_settings(f, c("simulate_data_model", "sbi_likelihood", "data_variable", "summary_statistics", "generator_jacobian", "generator_vjp", "summary_jacobian", "generator_noise_dimension",
                      "simulate_given_data", "generator_jacobian_given_data", "generator_vjp_given_data", "sbi_covariates", "sbi_rows", "rows_from",
                      "forecast_simulate", "forecast_from", "forecast_rows", "forecast_jacobian", "forecast_vjp", "surrogate", "surrogate_for", "bernoulli_factory", "pro_copies", "pro_variables", "pro_rate", "sbi_debias", "sbi_random_numbers", "seeds_from", "generator_noise_function", "sbi_engine", "sbi_engine_sweeps"), "the factor")
  partner = seeds_partner(k, w)
  a = bound_arguments(f$sbi_likelihood, "sbi_likelihood", w$constants)
  # (what is stored, and how the work is shared, change no draw's distribution)
  for (option in c("store_output", "parallel", "grain_size"))
    argument(a, option)
  document = w$document
  symbol = factor_symbol(w$factor_names[k])
  data = f$data_variable
  if (!is.character(data))
    data = tryCatch(generated_function_value(data, TRUE, FALSE), error = function(e) NULL)
  if (!is.character(data))
    not_described("the names of its data are not known")
  data = variable_names(data)
  M = argument(a, "number_of_points")
  summaries = f$summary_statistics
  by_row = !is.null(f$forecast_simulate) || !is.null(f$simulate_given_data)
  rule = a$name %in% scoring_rules
  generator = any(grepl("^(generator|forecast)_(jacobian|vjp)", names(f)))
  reduced = rule && !is.null(summaries)
  if (reduced && by_row)
    not_described("its data are reduced to summaries for a scoring rule that goes row by row")

  # the simulator
  makes = Filter(Negate(is.null), list(f$forecast_simulate, f$simulate_given_data, f$simulate_data_model))
  makes = if (length(makes) == 0) NULL else makes[[1]] # (none for a block: sbi_engine)
  name = if (is.null(makes)) NULL else function_name_of(makes)
  own = is.null(name) || startsWith(name, "ilike_")
  by = if (own) "the file's simulator" else function_text(makes, w)
  if (generator)
    by = "the generator of the file, from noise that it draws first"
  # (likelihood = abc(...) | sl(...) of a distribution known up to a constant: its own draws and statistic)
  field = field_of_factor(k, w)
  what_summary = if (is.null(summaries)) NULL else if (is.null(field)) paste0("the value of ", function_text(summaries, w)) else field_summary_text(field, document$code)
  if (!is.null(field))
    by = field_simulation_text(field, document$code)
  covariates = if (is.null(f$sbi_covariates)) character(0) else variable_names(f$sbi_covariates)
  items = c(paste0("Data, $y$: ", paste(vapply(data, document$code, character(1)), collapse = ", "), if (rule || by_row || (a$name %in% c("wasserstein_abc", "mmd_abc"))) paste0("; $y_{i}$ is ", if (reduced) "row $i$ of its summaries $S\\left(y\\right)$ (element $i$ of a vector)" else if (length(data) > 1) "row $i$ of them together" else "its row $i$ (element $i$ of a vector)") else ""),
            if (!is.null(summaries)) paste0("Summaries, $S$: ", what_summary),
            paste0("Simulator: ", if (!is.null(f$forecast_simulate)) "a forecast of one row of the data, given $X$ and the rows before it," else if (reduced) "data given $X$, whose summaries are like one row of $S\\left(y\\right)$," else if (rule && !by_row) "one observation given $X$, like a row of the data," else "a data set given $X$",
                   if (is.null(field)) " is made by " else " is ", by, if (length(covariates) > 0) paste0(", which is given the data's ", paste(vapply(covariates, document$code, character(1)), collapse = ", ")) else if (!is.null(f$simulate_given_data)) ", which may read the data" else ""))
  if (coin && !(a$name %in% c("euclidean_uniform_abc", "lp_uniform_abc", "gaussian_abc")))
    not_described(paste("a coin made from", a$name))
  if (!is.null(debias) && (!rule || !is.null(copies)))
    not_described("its estimate is debiased")
  body = if (rule) scoring_rule_text(a, f, M, by_row, symbol, w, enters_with_data(k, w), debias)
         else if (a$name %in% abc_methods) abc_text(a, M, !is.null(summaries), if (coin) "L" else symbol, w)
         else synthetic_likelihood_text(a, M, !is.null(summaries), symbol, w)
  unused_arguments(a)
  if (coin)
    return(list(what = paste0("$c\\left(X\\right)$, a bound on a likelihood that is known only through a coin, described below"), lines = coin_lines(symbol, "upper", w,
      c(document$items(c(items, body$items)), document$paragraph("The likelihood is the expected value of an estimate $\\hat{L}$ from simulated data:"), body$lines,
        document$paragraph(paste0("To flip the coin at $X$: make $\\hat{L}\\left(X\\right)$ from new simulations. The coin is heads with probability $\\hat{L}\\left(X\\right) / c\\left(X\\right)$, where $c\\left(X\\right)$ is the largest value that $K$ can have, ", body$most, "."))))))
  if (!is.null(copies))
    items = c(items, copies_item(f, w))
  if (!is.null(f$sbi_random_numbers))
    body$lines = c(body$lines, noise_points_text(f, M, w))
  list(what = paste0(if (rule) "in place of a likelihood, a loss estimated" else "a likelihood, estimated", " from simulated data as described below"),
       lines = c(document$heading(paste0("The simulations that estimate $", symbol, "$")),
         document$paragraph(paste0("The value used for $", symbol, "\\left(X\\right)$ is an estimate, $\\hat{", symbol, "}\\left(X\\right)$, from simulated data. The letters in this section are its own.")),
         document$items(c(items, body$items)), body$lines,
         if (isTRUE(debias$correlated)) correlated_text(symbol, "the sets of random numbers are", blocks_change(debias$blocks, TRUE, w), w) else document$paragraph(paste0("Each new $X$ has new simulations.", if (body$follows) " When the sequence changes $\\epsilon$, those of a particle are kept, and only the kernel is found again." else "")),
         if (!is.null(partner)) document$paragraph(paste0("$", symbol, "$ and $", factor_symbol(w$factor_names[partner]), "$ share their random numbers. At each $X$, simulation $j$ of one starts from the same state of the random number generator as simulation $j$ of the other, so that the two are the same as far as they draw the same numbers in the same order. The one that is found second at $X$ takes the states of the first. A new $X$ has new ones, and those of a point that is kept are kept with it.")),
         if (generator) document$paragraph(paste0("The gradient of $\\log \\hat{", symbol, "}\\left(X\\right)$, where a move uses it, is the exact gradient of this estimate through the simulations, with their noise held fixed."))))
}

# the statement x ~ ising | potts | unnormalised(..., likelihood = ...) that a factor x_likelihood was made from, as
# field_likelihood_settings(); NULL for other factors
field_of_factor <- function(k, w)
{
  name = w$factor_names[k]
  if (!endsWith(name, "_likelihood"))
    return(NULL)
  x = sub("_likelihood$", "", name)
  found = Filter(function(st) identical(st$operator, "~") && identical(st$target$name, x) && call_of(st$value, c("ising", "potts", "unnormalised")) && !is.null(st$value$arguments$likelihood), w$model_statements)
  if (length(found) == 0)
    return(if (is.null(w$factors[[k]]$sbi_engine)) NULL else not_described("the statement of its block is not known, as the recipe was given without its file"))
  call = found[[1]]$value
  block = (call[["function"]] == "unnormalised") && is.null(call$arguments$log)
  s = field_likelihood_settings(call, block)
  s$own_moves = block && !is.null(block_moves(x, w))
  s
}

# sbi(..., seeds = s): the other factor of the pair, or NULL
seeds_partner <- function(k, w)
{
  other = if (is.list(w$factors[[k]])) w$factors[[k]]$seeds_from
  if (is.null(other))
    other = which(vapply(w$factors, function(g) is.list(g) && !is.null(g$seeds_from) && (as.integer(g$seeds_from) == k), logical(1)))
  if (length(other) == 0) NULL else as.integer(other)[1]
}

# --- approximate Bayesian computation ------------------------------------------------------

abc_text <- function(a, M, summarised, symbol, w)
{
  document = w$document
  M = number_tex(M)
  discrepancy = a$name %in% c("wasserstein_abc", "mmd_abc")
  variable = argument(a, "tolerance_variable")
  tolerance = argument(a, "tolerance")
  sequence = Filter(Negate(is.null), lapply(w$recipe$method, function(m) m$smc_sequence))
  follows = w$smc && (length(sequence) > 0) && (variable %in% unlist(lapply(sequence, function(s) s$variables)))
  passed = w$smc && any(vapply(unlist(w$recipe[move_kinds], recursive = FALSE), function(e) is.list(e) && identical(e$screen_pass$variable, variable), logical(1)))
  epsilon = if (passed) paste0("$\\epsilon$, the tolerance: the value of ", document$code(variable), ", chosen at each target as described with the move")
            else if (follows) paste0("$\\epsilon$, the tolerance: the value of ", document$code(variable), " at the target $\\gamma_{t}$, given by the sequence")
            else where_item("\\epsilon", tolerance, w, "the tolerance")
  s = if (summarised) "s_{j}" else "z_{j}"
  observed = if (summarised) "S\\left(y\\right)" else "y"
  weigh = function(kernel) c(
    document$steps(list(paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate a data set $z_{j}$ given $X$", if (summarised) ", and find $s_{j} = S\\left(z_{j}\\right)$." else "."),
                        "Average a kernel over them, which is large when they are close to the data:")),
    document$display(c(paste0("\\hat{", symbol, "}\\left(X\\right) &= \\frac{1}{", M, "} \\sum_{j = 1}^{", M, "} K\\left(", s, "\\right)"), kernel)))
  infinite = if (!passed && (follows || is.infinite(tolerance))) document$paragraph("For $\\epsilon = \\infty$ the kernel is 1.")
  if (!discrepancy)
  {
    argument(a, "scale_variable")
    scale = argument(a, "scale")
    scaled = length(scale) > 0
    x = if (summarised) "s" else "z"
    difference = paste0(if (scaled) "\\frac{" else "", x, "_{i} - ", if (summarised) "S_{i}\\left(y\\right)" else "y_{i}", if (scaled) "}{\\sigma_{i}}" else "")
    product = if (scaled) " \\, \\prod_{i} \\sigma_{i}" else ""
    items = c(epsilon, if (scaled) where_item("\\sigma", scale, w, "the scales"))
    size = paste0("$D$ is the number of ", if (summarised) "summaries" else "values in the data", ", and $i$ runs over them")
    if (a$name == "gaussian_abc")
      return(list(items = items, follows = follows, most = paste0("$1 / \\left(\\left(2 \\pi\\right)^{D / 2} \\, \\epsilon^{D}", product, "\\right)$"), lines = c(weigh(paste0("K\\left(", x, "\\right) &= \\frac{1}{\\left(2 \\pi\\right)^{D / 2} \\, \\epsilon^{D}", product, "} \\, \\exp\\left(-\\frac{1}{2 \\epsilon^{2}} \\sum_{i} \\left(", difference, "\\right)^{2}\\right)")),
        document$paragraph(paste0(size, " ($2 \\pi$ has the number $\\pi$).")), infinite)))
    p = if (a$name == "lp_uniform_abc") number_tex(argument(a, "p")) else "2"
    distance = if (p == "2") paste0("\\sqrt{\\sum_{i} \\left(", difference, "\\right)^{2}}") else if (p == "1") paste0("\\sum_{i} \\left|", difference, "\\right|") else paste0("\\left(\\sum_{i} \\left|", difference, "\\right|^{", p, "}\\right)^{1 / ", p, "}")
    return(list(items = items, follows = follows, most = "$1 / V$", lines = c(weigh(c(
        paste0("K\\left(", x, "\\right) &= \\begin{cases} 1 / V & \\text{if } \\rho\\left(", x, "\\right) \\le \\epsilon \\\\ 0 & \\text{otherwise} \\end{cases}"),
        paste0("\\rho\\left(", x, "\\right) &= ", distance),
        paste0("V &= \\frac{\\left(2 \\, \\Gamma\\left(1 + 1 / ", p, "\\right)\\right)^{D}}{\\Gamma\\left(1 + D / ", p, "\\right)} \\, \\epsilon^{D}", product))),
      document$paragraph(paste0(size, "; $V$ is the volume of the region where $\\rho \\le \\epsilon$, so that the kernel is a density.")), infinite)))
  }

  # whole data sets, compared by a distance between their rows
  lags = argument(a, "lags")
  gaussian = argument(a, "kernel") == "gaussian"
  embedded = length(lags) > 0
  r = if (embedded) "r" else "z"
  o = if (embedded) "o" else "y"
  kernel = if (gaussian) "K\\left(z\\right) &= \\exp\\left(-\\frac{\\rho\\left(z\\right)^{2}}{2 \\epsilon^{2}}\\right)" else "K\\left(z\\right) &= \\begin{cases} 1 & \\text{if } \\rho\\left(z\\right) \\le \\epsilon \\\\ 0 & \\text{otherwise} \\end{cases}"
  text = c("The kernel is not divided by its integral.",
           if (embedded) paste0("The two data sets are compared as sets of blocks, to take in their order in time: $r_{i}$ is made of the rows ", paste0("$", vapply(lags, function(l) paste0("z_{i", if (l < max(lags)) paste0(" + ", number_tex(max(lags) - l)) else "", "}"), character(1)), "$", collapse = ", "),
                                " of the simulated data, and $o_{i}$ of the same rows of $y$, for $i = 1, \\ldots, n$ with $n$ the number of rows less ", number_tex(max(lags)), ".") else "$n$ is the number of rows.")
  if (a$name == "mmd_abc")
  {
    bandwidth = argument(a, "bandwidth")
    return(list(follows = follows, items = c(epsilon, if (is.null(bandwidth)) paste0("$h$, the bandwidth: the median distance between two of the $", o, "_{i}$, of the first 1000 (default)") else where_item("h", bandwidth, w, "the bandwidth")),
      lines = c(weigh(c(kernel, paste0("\\rho\\left(z\\right)^{2} &= \\frac{1}{n^{2}} \\sum_{i, l} \\left(\\kappa\\left(", r, "_{i}, ", r, "_{l}\\right) + \\kappa\\left(", o, "_{i}, ", o, "_{l}\\right) - 2 \\, \\kappa\\left(", r, "_{i}, ", o, "_{l}\\right)\\right)"),
                               "\\kappa\\left(u, v\\right) &= \\exp\\left(-\\left\\|u - v\\right\\|^{2} / \\left(2 h^{2}\\right)\\right)")),
                document$paragraph(paste0("$\\rho$ is the maximum mean discrepancy between the two sets of rows. ", paste(text, collapse = " "))), infinite)))
  }
  p = number_tex(argument(a, "p"))
  curve = argument(a, "curve")
  method = argument(a, "method")
  curve_order = paste0("the rows of both data sets together, each coordinate standardised by its mean and standard deviation there and mapped to $\\left(0, 1\\right)$ by $1 / \\left(1 + e^{-u}\\right)$, are put in their order along a Hilbert curve (ordinary order in one dimension)",
                       if (length(curve) > 0) ", with $\\lambda i$ as one more coordinate of row $i$" else "", "; then $\\sigma$ pairs the first simulated row in this order with the first observed one, and so on")
  pairing = switch(method,
                   exact = "$\\sigma$ is the pairing of the two sets of rows, one to one, that makes $\\rho$ smallest, so that $\\rho$ is the Wasserstein distance between them.",
                   sort = "$\\sigma$ pairs the smallest simulated value with the smallest observed one, and so on, which makes $\\rho$ smallest: it is the Wasserstein distance between the two sets.",
                   hilbert = paste0("$\\sigma$ is a pairing of the two sets of rows that approximates the best one: ", curve_order, "."),
                   swapping = paste0("$\\sigma$ is a pairing of the two sets of rows that approximates the best one: ", curve_order, ". After that, for every $i < l$ in turn, $\\sigma\\left(i\\right)$ and $\\sigma\\left(l\\right)$ are swapped if this makes the sum smaller, over and over until no swap does (or 1000 times)."))
  power = function(text, p) if (p == "1") text else paste0("\\left(", text, "\\right)^{", p, "}")
  cost = paste0("\\left\\|", r, "_{i} - ", o, "_{\\sigma\\left(i\\right)}\\right\\|", if (length(curve) > 0) " + \\lambda \\left|i - \\sigma\\left(i\\right)\\right|" else "")
  sum = paste0("\\frac{1}{n} \\sum_{i = 1}^{n} ", if ((p == "1") && (length(curve) > 0)) paste0("\\left(", cost, "\\right)") else power(cost, p))
  list(follows = follows, items = c(epsilon, if (length(curve) > 0) where_item("\\lambda", curve, w, "the cost of a step in time")),
       lines = c(weigh(c(kernel, paste0("\\rho\\left(z\\right) &= ", if (p == "1") sum else paste0("\\left(", sum, "\\right)^{1 / ", p, "}")))), document$paragraph(pairing), document$paragraph(paste(text, collapse = " ")), infinite))
}

# --- synthetic likelihood --------------------------------------------------------------------

synthetic_likelihood_text <- function(a, M, summarised, symbol, w)
{
  document = w$document
  if (a$name == "ienki_abc")
  {
    if (argument(a, "epsilon") != 0)
      return(ienki_abc_text(a, M, summarised, symbol, w))
    estimator = argument(a, "estimator")
    if (is.null(estimator))
      estimator = c("product", "gaussian", "unbiased_gaussian", "path", "corrected_path")[argument(a, "estimator_type") + 1]
    if (!(estimator %in% c("product", "gaussian", "unbiased_gaussian")))
      stop("write_algorithm: ienki_abc with epsilon = 0 takes the estimator product, gaussian or unbiased_gaussian, so the run would stop.", call. = FALSE)
    unbiased = estimator == "unbiased_gaussian"
    # (at epsilon = 0 there is one target, and nothing to shift)
    for (option in c("tolerance_variable", "shifter", "number_of_targets", "significance_level", "lag", "scale_variable", "scale", "on_summary", "estimator_type"))
      argument(a, option)
  }
  else
    unbiased = isTRUE(argument(a, "unbiased"))
  s = if (summarised) "s" else "z"
  y = if (summarised) "S\\left(y\\right)" else "y"
  items = where_item("M", M, w, "the number of simulations")
  M = "M"
  density = "\\left(2 \\pi\\right)^{-D / 2} \\, \\left|\\hat{\\Sigma}\\right|^{-1 / 2} \\, \\exp\\left(-\\frac{1}{2} \\left(" %+% y %+% " - \\hat{\\mu}\\right)^{\\top} \\hat{\\Sigma}^{-1} \\left(" %+% y %+% " - \\hat{\\mu}\\right)\\right)"
  moments = c(paste0("\\hat{\\mu} &= \\frac{1}{", M, "} \\sum_{j} ", s, "_{j}"), paste0("\\hat{\\Sigma} &= \\frac{1}{", M, " - 1} \\sum_{j} \\left(", s, "_{j} - \\hat{\\mu}\\right) \\left(", s, "_{j} - \\hat{\\mu}\\right)^{\\top}"))
  what = if (summarised) "summaries" else "data"
  lines = c(document$steps(list(paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate a data set $z_{j}$ given $X$", if (summarised) ", and find $s_{j} = S\\left(z_{j}\\right)$." else "."),
                                paste0("Take the ", what, " to be normal, with the mean and covariance matrix of the simulated ones", if (unbiased) ", and estimate that density at the observed ones without bias:" else ":"))),
    if (!unbiased) c(document$display(c(paste0("\\hat{", symbol, "}\\left(X\\right) &= ", density), moments)),
      document$paragraph(paste0("$D$ is the number of ", if (summarised) "summaries" else "values in the data", " ($2 \\pi$ has the number $\\pi$). If $\\hat{\\Sigma}$ is not positive definite, $10^{-13} \\, \\mathbf{I}$ is added to it.")))
    else c(document$display(c(paste0("\\hat{", symbol, "}\\left(X\\right) &= \\left(2 \\pi\\right)^{-D / 2} \\, \\frac{c\\left(D, ", M, " - 2\\right)}{c\\left(D, ", M, " - 1\\right) \\left(1 - 1 / ", M, "\\right)^{D / 2}} \\, \\left|B\\right|^{-\\left(", M, " - D - 2\\right) / 2} \\, \\psi\\left(B - \\frac{\\left(", y, " - \\hat{\\mu}\\right) \\left(", y, " - \\hat{\\mu}\\right)^{\\top}}{1 - 1 / ", M, "}\\right)^{\\left(", M, " - D - 3\\right) / 2}"),
        paste0("B &= \\left(", M, " - 1\\right) \\hat{\\Sigma}"), moments,
        "c\\left(D, \\nu\\right) &= \\frac{2^{-D \\nu / 2} \\, \\pi^{-D \\left(D - 1\\right) / 4}}{\\prod_{i = 1}^{D} \\Gamma\\left(\\left(\\nu - i + 1\\right) / 2\\right)}")),
      document$paragraph(paste0("This is the estimate of Ghurye and Olkin (1969). $D$ is the number of ", if (summarised) "summaries" else "values in the data", ", and $\\psi\\left(B\\right) = \\left|B\\right|$ if $B$ is positive definite and 0 if not. If $\\hat{\\Sigma}$ is not positive definite, $10^{-13} \\, \\mathbf{I}$ is added to it.")),
      document$paragraph(paste0("This needs $", M, " > D + 3$. With fewer simulations the value is that of the normal density with mean $\\hat{\\mu}$ and covariance matrix $\\hat{\\Sigma}$ instead, which is not unbiased."))))
  list(items = items, lines = lines, follows = FALSE)
}

# --- scoring rules -----------------------------------------------------------------------------

scoring_rule_text <- function(a, f, M, by_row, symbol, w, entering = FALSE, debias = NULL)
{
  document = w$document
  v_statistic = (a$name == "mmd") && (argument(a, "statistic") == "v")
  if ((M < 2) && !v_statistic)
    stop("write_algorithm: a scoring rule needs at least two simulations, so the run would stop.", call. = FALSE)
  if (by_row && (a$name == "mmd"))
    not_described("the mmd is found row by row")
  rate = argument(a, "rate")
  # (pro: M simulations at each copy, all together)
  given = "$X$"
  if (!is.null(f$pro_copies))
  {
    given = paste0(if (M == 1) "copy $j$" else paste0("copy $\\left\\lceil j / ", number_tex(M), "\\right\\rceil$"), " of the parameters")
    M = M * f$pro_copies
    rate = rate * f$pro_rate
  }
  M = number_tex(M)
  # by row: each simulation has a row for each one scored, and row i is scored by them
  z = function(j) if (by_row) paste0("z_{", j, ", i}") else paste0("z_{", j, "}")
  pairs = function(of) paste0("\\frac{1}{", M, " \\left(", M, " - 1\\right)} \\sum_{j \\ne l} ", of)
  if (a$name == "energy_score")
  {
    beta = argument(a, "beta")
    power = if (beta == 1) "" else "^{\\beta}"
    distance = function(u, v) paste0("\\left\\|", u, " - ", v, "\\right\\|", power)
    lines = paste0("\\hat{\\ell}\\left(X\\right) &= \\sum_{i} \\left(\\frac{2}{", M, "} \\sum_{j} ", distance(z("j"), "y_{i}"), " - ", pairs(distance(z("j"), z("l"))), "\\right)")
    where = if (beta == 1) NULL else where_item("\\beta", beta, w, "the power")
    name = "the energy score"
  }
  else
  {
    bandwidth = argument(a, "bandwidth")
    kernel = function(u, v) paste0("\\kappa\\left(", u, ", ", v, "\\right)")
    simulated = if (v_statistic) paste0("\\frac{1}{", M, "^{2}} \\sum_{j, l} ", kernel(z("j"), z("l"))) else pairs(kernel(z("j"), z("l")))
    lines = c(if (a$name == "kernel_score") paste0("\\hat{\\ell}\\left(X\\right) &= \\sum_{i} \\left(", simulated, " - \\frac{2}{", M, "} \\sum_{j} ", kernel(z("j"), "y_{i}"), "\\right)")
              else paste0("\\hat{\\ell}\\left(X\\right) &= n \\left(", simulated, " + ", if (v_statistic) "\\frac{1}{n^{2}} \\sum_{i, l} " else "\\frac{1}{n \\left(n - 1\\right)} \\sum_{i \\ne l} ", kernel("y_{i}", "y_{l}"), " - \\frac{2}{", M, " \\, n} \\sum_{i, j} ", kernel(z("j"), "y_{i}"), "\\right)"),
              paste0(kernel("u", "v"), " &= \\exp\\left(-\\left\\|u - v\\right\\|^{2} / \\left(2 h^{2}\\right)\\right)"))
    where = if (is.null(bandwidth)) paste0("$h$, the bandwidth: the median distance between two observations, of the first 1000", if (by_row) " that are scored" else "", " (default)") else where_item("h", bandwidth, w, "the bandwidth")
    name = if (a$name == "kernel_score") "the kernel score" else "$n$ times the squared maximum mean discrepancy between the simulated and the observed ones"
  }
  shares = NULL
  if (entering)
  {
    # (each observation with its share in the target)
    d = w$data_sequence
    lines = if (a$name == "mmd") sub("n \\left(", "\\left(\\sum_{i} a_{i}\\right) \\left(", sub(paste0(" - \\frac{2}{", M, " \\, n} \\sum_{i, j} ", kernel(z("j"), "y_{i}"), "\\right)"), paste0("\\right) - \\frac{2}{", M, "} \\sum_{i, j} a_{i} \\, ", kernel(z("j"), "y_{i}")), lines, fixed = TRUE), fixed = TRUE)
            else sub("\\sum_{i} \\left(", "\\sum_{i} a_{i} \\left(", lines, fixed = TRUE)
    shares = w$document$paragraph(paste0("The sequence of targets takes in the $n$ ", if (by_row) "rows that are scored" else "observations", " one after another", if (d$order == "given") ", in their order" else ", in a random order that is drawn uniformly from the seed before the run starts, and kept", ". At the fraction $\\varphi$, ",
      if (d$anneal) "$n \\varphi = \\kappa + \\rho$ with $\\kappa$ whole and $0 \\le \\rho < 1$, and $a_{i} = 1$ for the first $\\kappa$ of them, $a_{i} = \\rho$ for the next one" else "$a_{i} = 1$ for the first $\\left\\lceil n \\varphi \\right\\rceil$ of them", " and $a_{i} = 0$ for the rest. ",
      if (!is.null(f$forecast_simulate)) "The forecasts of a row are simulated when it enters, and kept" else "The simulations of a particle are kept", " when the target changes."))
  }
  first = if (!is.null(f$forecast_simulate)) f$forecast_from else f$rows_from
  rows = if (length(f$forecast_rows) == 1 && nzchar(f$forecast_rows)) paste0("Rows that are scored: those listed in ", document$code(f$forecast_rows))
         else if (by_row) paste0("Rows that are scored: ", if (is.null(first) || (first <= 1)) "all of them" else paste0("from row ", number_tex(first), " to the last"))
  step = if (!is.null(f$forecast_simulate)) paste0("For $j = 1, \\ldots, ", M, "$ and each row $i$ that is scored, independently: simulate a forecast $z_{j, i}$ of $y_{i}$ given ", given, " and the data before it.")
         else if (by_row) paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate a data set given ", given, ", with rows $z_{j, i}$.")
         else if (!is.null(f$summary_statistics)) paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate data given ", given, ", and set $z_{j}$ to their summaries.")
         else paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate one observation $z_{j}$ given ", given, ".")
  if (!is.null(debias))
  {
    if (entering)
      stop("write_algorithm: a debiased scoring rule does not go with a sequence over the data, so the run would stop.", call. = FALSE)
    known_settings(debias, c("blocks", "mean", "pilots", "correlated"), "block_poisson")
    L = number_tex(debias$blocks)
    m = number_tex(debias$mean)
    hat = paste0("\\hat{", symbol, "}\\left(X\\right)")
    return(list(follows = FALSE, items = c(rows, where_item("\\omega", rate, w, "the learning rate", !is_given(a, "rate")), where),
      lines = c(document$paragraph("An estimate $\\hat{\\ell}$ of a loss $\\ell$ is made like this:"), document$steps(list(step)), document$display(lines),
        document$paragraph(paste0("The loss is ", name, if (a$name == "mmd") ", with $n$ the number of observations" else paste0(", summed over the ", if (by_row) "rows that are scored" else "observations"), ".")),
        document$paragraph(paste0("The value used is an estimate of $e^{-\\omega \\ell\\left(X\\right)}$, made from many such estimates by the block-Poisson estimator (Quiroz, Tran, Villani, Kohn and Dang, 2021):")),
        document$steps(list(
          paste0("Make ", if (debias$pilots == 1) "one estimate" else paste0("$", number_tex(debias$pilots), "$ independent estimates"), " of the loss, and let $a = -\\omega \\bar{\\ell} - ", number_tex(debias$mean * debias$blocks), "$, with $\\bar{\\ell}$ ", if (debias$pilots == 1) "its value." else "their mean."),
          paste0("For each block $b = 1, \\ldots, ", L, "$, independently: draw $\\chi_{b} \\sim \\mathrm{Poisson}\\left(", m, "\\right)$, and make $\\chi_{b}$ new independent estimates $\\hat{\\ell}_{b, 1}, \\ldots, \\hat{\\ell}_{b, \\chi_{b}}$."))),
        document$display(paste0(hat, " &= \\left|\\prod_{b = 1}^{", L, "} e^{a / ", L, " + ", m, "} \\prod_{h = 1}^{\\chi_{b}} \\frac{-\\omega \\hat{\\ell}_{b, h} - a}{", number_tex(debias$mean * debias$blocks), "}\\right|")),
        document$paragraph("Without the absolute value, its expected value is $e^{-\\omega \\ell\\left(X\\right)}$ exactly."),
        signed_text(hat, w))))
  }
  list(follows = FALSE, items = c(rows, where_item("\\omega", rate, w, "the learning rate", !is_given(a, "rate")), where),
       lines = c(document$steps(list(step, "Estimate a loss from them, and take its exponential:")),
         document$display(c(paste0("\\hat{", symbol, "}\\left(X\\right) &= \\exp\\left(-\\omega \\, \\hat{\\ell}\\left(X\\right)\\right)"), lines)),
         document$paragraph(paste0("The loss is ", name, if (a$name == "mmd") paste0(", with $n$ the number of observations", if (v_statistic) "." else "; it is estimated without bias.") else paste0(", summed over the ", if (by_row) "rows that are scored" else "observations", "; it is estimated without bias, but $\\hat{", symbol, "}$ is not an unbiased estimate of $\\exp\\left(-\\omega \\, \\ell\\left(X\\right)\\right)$, so the target depends a little on the number of simulations."))), shares))
}

# ienki_abc with a positive tolerance: a run of ensemble Kalman inversion whose members are the simulated data or
# summaries themselves (EnsembleKalmanInversion with DirectABCGaussianMeasurementCovarianceEstimator, set_abc_schedule())
ienki_abc_text <- function(a, M, summarised, symbol, w)
{
  document = w$document
  estimator = argument(a, "estimator")
  number = argument(a, "estimator_type")
  if (is.null(estimator))
    estimator = c("product", "gaussian", "unbiased_gaussian", "path", "corrected_path")[number + 1]
  # (on_summary = false: the members are data sets, and their summaries are what is measured)
  raw = !isTRUE(as.logical(argument(a, "on_summary"))) && summarised
  level = argument(a, "significance_level")
  tolerance = argument(a, "tolerance_variable")
  if (w$smc && (tolerance %in% unlist(lapply(w$recipe$method, function(m) lapply(m$smc_sequence$sequences, function(q) q$arguments[[1]])))))
    stop("write_algorithm: the tolerance of ienki_abc cannot be changed by a sequence, so the run would stop.", call. = FALSE)
  # (the lag is of what is kept, and changes no value)
  argument(a, "lag")
  scaled = !is.null(argument(a, "scale_variable"))
  scale = argument(a, "scale")
  shifter = argument(a, "shifter")
  s = if (summarised && !raw) "s" else "z"
  measured = if (raw) "S\\left(z\\right)" else s
  y = if (summarised) "S\\left(y\\right)" else "y"
  if (raw && (shifter == "sqrt"))
    stop("write_algorithm: shifter = sqrt is not for summaries of the ensemble's data (on_summary = false), so the run would stop.", call. = FALSE)
  update = ensemble_update(shifter, "gaussian", "\\Delta_{t}^{-1}", "y", w, !raw)
  steps = ienki_steps(NULL, w, list(step = paste0(if (level < 1) paste0("Find $q$, the $p$-value below of a test that the members come from a normal distribution. If $q > ", number_tex(level), "$, take $\\lambda_{t} = 1$, so that this step is the last. If not, take") else "Take", " $\\lambda_{t}$, the next of the values below", if (level < 1) "." else ",", if (level < 1) " Set" else " and", " $\\Delta_{t} = \\lambda_{t} - \\lambda_{t - 1}$.")), update, estimator, "linear", FALSE, shifter)
  # (the state is what is measured: H is the identity matrix)
  steps = gsub("find $h_{j} = H X_{j}$", if (raw) "find $h_{j} = S\\left(X_{j}\\right)$" else "set $h_{j} = X_{j}$", steps, fixed = TRUE)
  steps = gsub("$X_{j} \\sim p$, the prior. Set $\\hat{Z} = 1$ and $\\lambda_{0}$ as above", paste0("a data set $z_{j}$ given $X$", if (summarised && !raw) ", and set $X_{j} = S\\left(z_{j}\\right)$" else ", and set $X_{j} = z_{j}$", ". Set $\\hat{Z} = 1$ and $\\lambda_{0} = 0$"), steps, fixed = TRUE)
  steps = gsub("The result is $\\log \\hat{Z}$, an estimate of the log of the normalising constant of the last target, and the members $X_{j}$ after the last update.",
               paste0("The value of $\\hat{", symbol, "}\\left(X\\right)$ is $\\hat{Z}$."), steps, fixed = TRUE)
  steps = gsub("- \\tilde{K} H", "- \\tilde{K}", steps, fixed = TRUE)
  if (summarised)
    for (part in c("\\left(y;", "\\left(y -", "\\left(y\\right)", "of $y$", "at $y$"))
      steps = gsub(part, sub("y", "y^{\\\\ast}", part, fixed = FALSE), steps, fixed = TRUE)
  steps = gsub("of $X$ with $h$", paste0("of $", s, "$ with $h$"), steps, fixed = TRUE)
  letters = function(lines) gsub("X_{j}", paste0(s, "_{j}"), gsub("\\bar{X}", paste0("\\bar{", s, "}"), gsub("C_{xh}", paste0("C_{", s, "h}"), lines, fixed = TRUE), fixed = TRUE), fixed = TRUE)
  steps = letters(steps)
  same = paste0("set $", s, "_{j} = z_{j}$")
  steps = gsub(paste0(", and ", same), "", steps, fixed = TRUE)
  observed = if (summarised) "y^{\\ast}" else "y"
  lines = c(
    document$paragraph(paste0("The value is an estimate of $\\int p\\left(", s, " \\mid X\\right) \\, \\mathcal{N}\\left(", observed, "; ", measured, ", R\\right) d", s, "$", if (summarised) paste0(", with $y^{\\ast} = ", y, "$ and $p\\left(", s, " \\mid X\\right)$ the distribution of the ", if (raw) "simulated data" else "summaries") else "",
                              ", with $R$ diagonal and $R_{ii} = \\epsilon^{2}", if (scaled) " v_{i}^{2}" else "", "$. It is made by a run of ensemble Kalman inversion over $", s, "$, with $X$ held at its value, along the targets $p\\left(", s, " \\mid X\\right) \\, \\mathcal{N}\\left(", observed, "; ", measured, ", R\\right)^{\\lambda_{t}}$.")),
    steps,
    document$paragraph(paste0("The values $\\lambda_{1}, \\ldots, \\lambda_{T}$ are found from the first ensemble. Let $\\kappa$ be the average over the elements $i$ of the standard deviation of the $", if (raw) "h" else s, "_{j, i}$ (divisor $N - 1$)", if (scaled) " divided by $v_{i}$" else "", ". If $\\kappa < \\epsilon$ there is one step, $\\lambda_{1} = 1$. If not, $\\lambda_{T} = 1$ and")),
    document$display("\\lambda_{t} &= \\frac{\\epsilon^{2}}{\\kappa^{2} - \\epsilon^{2}} \\left(\\left(\\frac{\\kappa}{\\epsilon}\\right)^{2 t / T} - 1\\right), && t < T"),
    if (level < 1) normality_test_text(s, w))
  list(items = c(where_item("N", M, w, "the number of simulations, the members of the ensemble"), where_item("\\epsilon", a$values$epsilon, w, "the tolerance"), where_item("T", argument(a, "number_of_targets"), w, "the number of targets"),
                 if (scaled) where_item("v", as.numeric(scale), w, "the scale of the elements"), paste0("Update of the members (shifter): ", document$code(shifter)), paste0("Estimator: ", document$code(estimator))),
       lines = lines, follows = FALSE)
}

# the p-value of hz() (inst/include/utils.h): the test of Henze and Zirkler for a multivariate normal distribution
normality_test_text <- function(s, w)
{
  document = w$document
  c(document$paragraph(paste0("The test is that of Henze and Zirkler (1990), for the elements of $", s, "$ whose variance over the ensemble is not 0. Let $m$ be their number, $\\bar{", s, "}$ and $C$ the mean and covariance matrix of the members (divisor $N$), and")),
    document$display(c("b^{2} &= \\frac{1}{2} \\left(\\frac{\\left(2 m + 1\\right) N}{4}\\right)^{2 / \\left(m + 4\\right)}",
                       paste0("D_{j} &= \\left(", s, "_{j} - \\bar{", s, "}\\right)^{\\top} C^{-1} \\left(", s, "_{j} - \\bar{", s, "}\\right), \\quad D_{j l} = \\left(", s, "_{j} - ", s, "_{l}\\right)^{\\top} C^{-1} \\left(", s, "_{j} - ", s, "_{l}\\right)"),
                       "H &= \\frac{1}{N} \\sum_{j, l} e^{-b^{2} D_{j l} / 2} - 2 \\left(1 + b^{2}\\right)^{-m / 2} \\sum_{j} e^{-b^{2} D_{j} / \\left(2 \\left(1 + b^{2}\\right)\\right)} + N \\left(1 + 2 b^{2}\\right)^{-m / 2}")),
    document$paragraph("($H = 4 N$ if $C$ is singular.) $q$ is the probability that a variable with a log-normal distribution of mean $\\mu$ and variance $\\tau^{2}$ is larger than $H$, where, with $a = 1 + 2 b^{2}$ and $c = \\left(1 + b^{2}\\right) \\left(1 + 3 b^{2}\\right)$,"),
    document$display(c("\\mu &= 1 - a^{-m / 2} \\left(1 + \\frac{m b^{2}}{a} + \\frac{m \\left(m + 2\\right) b^{4}}{2 a^{2}}\\right)",
                       paste0("\\tau^{2} &= 2 \\left(1 + 4 b^{2}\\right)^{-m / 2} + 2 a^{-m} \\left(1 + \\frac{2 m b^{4}}{a^{2}} + \\frac{3 m \\left(m + 2\\right) b^{8}}{4 a^{4}}\\right)"),
                       "&\\quad - 4 c^{-m / 2} \\left(1 + \\frac{3 m b^{4}}{2 c} + \\frac{m \\left(m + 2\\right) b^{8}}{2 c^{2}}\\right)")))
}

# random_numbers = rqmc: the standard normal noise of the simulations (RQMCNoiseSimulator)
noise_points_text <- function(f, M, w)
{
  d = f$generator_noise_dimension
  row = if (is.null(f$simulate_given_data)) "" else " for each row"
  copies = f$pro_copies
  w$document$paragraph(paste0("The noise of a simulation is $", number_tex(d), "$ standard normal ", if (d == 1) "number" else "numbers", row, ". Those of the $", number_tex(M), "$ simulations", if (is.null(copies)) "" else " at each copy",
    " are not independent. Each is $\\Phi^{-1}\\left(v\\right)$, with $\\Phi$ the distribution function of $\\mathcal{N}\\left(0, 1\\right)$ and $v$ a coordinate of a quasi-random point, one point for each simulation. ",
    rqmc_text(number_tex(M), if (identical(as.numeric(f$sbi_random_numbers), 2)) "shift" else "owen", ""), if (is.null(copies)) "" else " Each copy has points of its own."))
}

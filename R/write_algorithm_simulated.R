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
  if (!is.list(f$sbi_likelihood) || !is.null(f$bernoulli_factory))
    return(NULL)
  tryCatch(simulated_factor_section(k, f, w), ilike_not_described = function(e) list(reason = conditionMessage(e)))
}

simulated_factor_section <- function(k, f, w)
{
  options = c(sbi_debias = "its estimate is debiased", pro_copies = "it is taken over copies of the parameters (pro)", sbi_engine = "its data are simulated by moves on a field",
              sbi_random_numbers = "its noise comes from quasi-random points")
  used = intersect(names(options), names(f))
  if (length(used) > 0)
    not_described(options[[used[1]]])
  known_settings(f, c("simulate_data_model", "sbi_likelihood", "data_variable", "summary_statistics", "generator_jacobian", "generator_vjp", "summary_jacobian", "generator_noise_dimension",
                      "simulate_given_data", "generator_jacobian_given_data", "generator_vjp_given_data", "sbi_covariates", "sbi_rows", "rows_from",
                      "forecast_simulate", "forecast_from", "forecast_rows", "forecast_jacobian", "forecast_vjp", "surrogate", "surrogate_for"), "the factor")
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
  if (rule && !is.null(summaries))
    not_described("its data are reduced to summaries for a scoring rule")

  # the simulator
  makes = Filter(Negate(is.null), list(f$forecast_simulate, f$simulate_given_data, f$simulate_data_model))[[1]]
  name = function_name_of(makes)
  own = is.null(name) || startsWith(name, "ilike_")
  by = if (own) "the file's simulator" else function_text(makes, w)
  if (generator)
    by = "the generator of the file, from noise that it draws first"
  covariates = if (is.null(f$sbi_covariates)) character(0) else variable_names(f$sbi_covariates)
  items = c(paste0("Data, $y$: ", paste(vapply(data, document$code, character(1)), collapse = ", "), if (rule || by_row || (a$name %in% c("wasserstein_abc", "mmd_abc"))) paste0("; $y_{i}$ is ", if (length(data) > 1) "row $i$ of them together" else "its row $i$ (element $i$ of a vector)") else ""),
            if (!is.null(summaries)) paste0("Summaries, $S$: the value of ", function_text(summaries, w)),
            paste0("Simulator: ", if (!is.null(f$forecast_simulate)) "a forecast of one row of the data, given $X$ and the rows before it," else if (rule && !by_row) "one observation given $X$, like a row of the data," else "a data set given $X$",
                   " is made by ", by, if (length(covariates) > 0) paste0(", which is given the data's ", paste(vapply(covariates, document$code, character(1)), collapse = ", ")) else if (!is.null(f$simulate_given_data)) ", which may read the data" else ""))
  body = if (rule) scoring_rule_text(a, f, M, by_row, symbol, w, enters_with_data(k, w))
         else if (a$name %in% abc_methods) abc_text(a, M, !is.null(summaries), symbol, w)
         else synthetic_likelihood_text(a, M, !is.null(summaries), symbol, w)
  unused_arguments(a)
  list(what = paste0(if (rule) "in place of a likelihood, a loss estimated" else "a likelihood, estimated", " from simulated data as described below"),
       lines = c(document$heading(paste0("The simulations that estimate $", symbol, "$")),
         document$paragraph(paste0("The value used for $", symbol, "\\left(X\\right)$ is an estimate, $\\hat{", symbol, "}\\left(X\\right)$, from simulated data. The letters in this section are its own.")),
         document$items(c(items, body$items)), body$lines,
         document$paragraph(paste0("Each new $X$ has new simulations.", if (body$follows) " When the sequence changes $\\epsilon$, those of a particle are kept, and only the kernel is found again." else "")),
         if (generator) document$paragraph(paste0("The gradient of $\\log \\hat{", symbol, "}\\left(X\\right)$, where a move uses it, is the exact gradient of this estimate through the simulations, with their noise held fixed."))))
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
      return(list(items = items, follows = follows, lines = c(weigh(paste0("K\\left(", x, "\\right) &= \\frac{1}{\\left(2 \\pi\\right)^{D / 2} \\, \\epsilon^{D}", product, "} \\, \\exp\\left(-\\frac{1}{2 \\epsilon^{2}} \\sum_{i} \\left(", difference, "\\right)^{2}\\right)")),
        document$paragraph(paste0(size, " ($2 \\pi$ has the number $\\pi$).")), infinite)))
    p = if (a$name == "lp_uniform_abc") number_tex(argument(a, "p")) else "2"
    distance = if (p == "2") paste0("\\sqrt{\\sum_{i} \\left(", difference, "\\right)^{2}}") else if (p == "1") paste0("\\sum_{i} \\left|", difference, "\\right|") else paste0("\\left(\\sum_{i} \\left|", difference, "\\right|^{", p, "}\\right)^{1 / ", p, "}")
    return(list(items = items, follows = follows, lines = c(weigh(c(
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
      not_described("each value comes from a run of ensemble Kalman inversion (ienki_abc)")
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

scoring_rule_text <- function(a, f, M, by_row, symbol, w, entering = FALSE)
{
  document = w$document
  v_statistic = (a$name == "mmd") && (argument(a, "statistic") == "v")
  if ((M < 2) && !v_statistic)
    stop("write_algorithm: a scoring rule needs at least two simulations, so the run would stop.", call. = FALSE)
  if (by_row && (a$name == "mmd"))
    not_described("the mmd is found row by row")
  rate = argument(a, "rate")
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
  step = if (!is.null(f$forecast_simulate)) paste0("For $j = 1, \\ldots, ", M, "$ and each row $i$ that is scored, independently: simulate a forecast $z_{j, i}$ of $y_{i}$ given $X$ and the data before it.")
         else if (by_row) paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate a data set given $X$, with rows $z_{j, i}$.")
         else paste0("For $j = 1, \\ldots, ", M, "$, independently: simulate one observation $z_{j}$ given $X$.")
  list(follows = FALSE, items = c(rows, where_item("\\omega", rate, w, "the learning rate", !is_given(a, "rate")), where),
       lines = c(document$steps(list(step, "Estimate a loss from them, and take its exponential:")),
         document$display(c(paste0("\\hat{", symbol, "}\\left(X\\right) &= \\exp\\left(-\\omega \\, \\hat{\\ell}\\left(X\\right)\\right)"), lines)),
         document$paragraph(paste0("The loss is ", name, if (a$name == "mmd") paste0(", with $n$ the number of observations", if (v_statistic) "." else "; it is estimated without bias.") else paste0(", summed over the ", if (by_row) "rows that are scored" else "observations", "; it is estimated without bias, but $\\hat{", symbol, "}$ is not an unbiased estimate of $\\exp\\left(-\\omega \\, \\ell\\left(X\\right)\\right)$, so the target depends a little on the number of simulations."))), shares))
}

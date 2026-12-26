# write_algorithm() for MFDS(). The update is that of the ensemble Kalman
# methods (ensemble_update in write_algorithm_filters.R), with the prior's mean
# as further data.

describe_mfds <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  # (exact names: "$" would take mfds_transform for mfds, and noise_reason for noise)
  mfds = recipe[["mfds"]]
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  # (what MFDS() itself stops for, when its engine starts)
  stops = function(...) stop("write_algorithm: MFDS() stops for this model: ", ..., call. = FALSE)
  if (!is.null(mfds[["prior_reason"]]))
    stops("it needs a Gaussian prior (or a log-normal one, or a transformation of a Gaussian), but ", mfds[["prior_reason"]], ".")
  if (!is.null(mfds[["simulate_reason"]]))
    stops("it needs a likelihood it can simulate, but ", mfds[["simulate_reason"]], ".")
  # (an ABC likelihood with a Gaussian kernel: E, its covariance, is part of the noise)
  kernel = is.null(mfds[["noise"]]) && (run$noise != "estimated") &&
    any(vapply(recipe$factor, function(f) is.list(f) && identical(f$sbi_likelihood$type, "gaussian_abc"), logical(1)))
  only_kernel = kernel && (run$noise == "known")
  if ((run$noise == "known") && is.null(mfds[["noise"]]) && !kernel)
    stops("noise = known needs Gaussian data whose covariance depends on no parameter.")
  known = !is.null(mfds[["noise"]]) && (run$noise != "estimated")
  shifter = shifter_of(recipe, w)
  if (is.null(run$shifter))
    shifter = list(name = if (known || only_kernel) "adjustment" else "stochastic", default = " (default)")
  if (shifter$name == "sqrt")
    stops("the shifter sqrt is not available for it.")
  settles = (known || only_kernel) && (shifter$name == "adjustment")
  if ((run$tolerance > 0) && !settles)
    stops(if (run$tolerance_given) "tolerance is not available" else "number_of_iterations is needed",
          ", since with the stochastic update or an estimated noise the ensemble never settles.")
  if (length(recipe$algorithm_transform) > 0)
    stops("transform = auto (or a list) is not available for it.")

  moments = mfds_moments(recipe, w$constants)
  if (length(moments$prior) == 0)
    not_described("the prior's mean and covariance are not known to write_algorithm()")
  own_transform = !is.null(recipe[["mfds_transform"]])
  variables = names(moments$prior)
  logs = vapply(moments$prior, function(p) p$log, logical(1))
  parts = ifelse(logs, paste0("\\log ", vapply(variables, symbol_of, character(1), w = w)), vapply(variables, symbol_of, character(1), w = w))
  block = function(values, what) paste0(what, " of $", parts, "$: ", vapply(values, function(v) value_or_size(if (length(v) == 1) v[1] else v, w$max_values), character(1)))

  add(document$heading("Model"))
  add(document$paragraph(paste0("MFDS moves an ensemble of $N$ members $X_{j}$, with $X = ", if (length(parts) == 1) parts else bracketed(paste(parts, collapse = ", ")), "$",
                                if (any(logs)) " (logarithms are of each element)" else "", ". Its fixed point approximates the posterior, and is exact for a linear Gaussian model. It uses")))
  add(document$items(c(
    paste0("the prior $X \\sim \\mathcal{N}\\left(m_{0}, C_{0}\\right)$", if (length(variables) > 1) ", with independent blocks" else "", ". ",
           paste(c(block(lapply(moments$prior, function(p) p$mean), "Mean"), block(lapply(moments$prior, function(p) p$covariance), "covariance")), collapse = "; ")),
    if (own_transform) paste0("the model's parameters, which are made from $X$ by the function given as ", document$code("transform"), " in the algorithm section"),
    paste0("the data $y$ (", paste(vapply(if (length(moments$noise) > 0) names(moments$noise) else mfds_data_names(recipe), document$code, character(1)), collapse = ", "), " in the file), all as one vector",
           if (known) paste0(": $y \\sim \\mathcal{N}\\left(h\\left(X\\right), R\\right)$, where $h\\left(X\\right)$ is the mean of the data given the parameters. ",
                             paste0("Covariance $R$ of ", vapply(names(moments$noise), document$code, character(1)), ": ",
                                    vapply(moments$noise, function(v) matrix_text(v, w), character(1)), collapse = "; "))
           else ", which are simulated given the parameters"))))
  if (length(w$factors) > 0)
  {
    others = w$target_factors[!vapply(w$factors[w$target_factors], is_prior_factor, logical(1))]
    add(document$paragraph(paste0("The likelihood is that of the factor", if (length(others) > 1) "s " else " ", factor_list(others, w), " of the file.")))
  }

  add(document$heading("Settings"))
  add(document$items(c(
    paste0("Number of ensemble members: $N = ", number_tex(run$number_of_particles), "$"),
    paste0("Step: $\\Delta = ", number_tex(run$delta_t), "$", default_mark("delta_t", w)),
    if (run$tolerance > 0) c(paste0("Tolerance for stopping: $\\epsilon = ", number_tex(run$tolerance), "$", if (run$tolerance_given) "" else " (default)"),
                             paste0("Most iterations: $T = ", number_tex(run$number_of_iterations), "$", default_mark("number_of_iterations", w)))
    else paste0("Iterations: $T = ", number_tex(run$number_of_iterations), "$"),
    paste0("Covariance of the noise: ", if (known) "known, from the model" else if (only_kernel) "$E$, that of the ABC kernel" else if (kernel) "$E + \\hat{R}$, that of the ABC kernel plus the simulator's, estimated from the ensemble" else "estimated from the ensemble", default_mark("noise", w)),
    paste0("Update of the members (shifter): ", document$code(shifter$name), shifter$default),
    seed_item(run))))

  V = if (known) "\\Delta^{-1} \\begin{pmatrix} R & 0 \\\\ 0 & C_{0} \\end{pmatrix}"
      else if (only_kernel) "\\Delta^{-1} \\begin{pmatrix} E & 0 \\\\ 0 & C_{0} \\end{pmatrix}"
      else if (kernel) "\\begin{pmatrix} \\left(\\Delta^{-1} - 1\\right) \\hat{R} + \\Delta^{-1} E & 0 \\\\ 0 & \\Delta^{-1} \\, C_{0} \\end{pmatrix}"
      else "\\begin{pmatrix} \\left(\\Delta^{-1} - 1\\right) \\hat{R} & 0 \\\\ 0 & \\Delta^{-1} \\, C_{0} \\end{pmatrix}"
  update = ensemble_update(shifter$name, "gaussian", "\\Delta^{-1}", "z", w, FALSE, V = V)
  add(document$heading("Algorithm"))
  add(document$steps(list(
    "For $j = 1, \\ldots, N$, independently: draw $X_{j} \\sim \\mathcal{N}\\left(m_{0}, C_{0}\\right)$.",
    Filter(Negate(is.null), list(if (run$tolerance > 0) "For $t = 1, 2, \\ldots$:" else "For $t = 1, \\ldots, T$:",
      "If $t > 1$, spread the members about their mean $\\bar{X}$: $X_{j} \\leftarrow \\bar{X} + \\left(X_{j} - \\bar{X}\\right) / \\sqrt{1 - \\Delta}$.",
      if (known) "For each member, find $g_{j} = h\\left(X_{j}\\right)$." else "For each member, simulate data $g_{j}$ given $X_{j}$, independently.",
      "Update the members, as below, with the data and the prior's mean as one observation: $z = \\left(y, m_{0}\\right)$, predicted by $h_{j} = \\left(g_{j}, X_{j}\\right)$.",
      "Store the members.",
      if (run$tolerance > 0) "If $t > 1$, find the distance $\\delta_{t}$ below. Stop if $\\delta_{t} < \\epsilon$ and $\\delta_{t - 1} < \\epsilon$, or if $t = T$.")))))
  add(document$paragraph("The update is"))
  add(document$display(update$lines))
  add(unlist(lapply(update$text, document$paragraph)))
  if (kernel)
    add(document$paragraph("$E$ is the covariance matrix of the ABC kernel: diagonal, with elements $\\epsilon_{\\mathrm{ABC}}^{2} s_{i}^{2}$, for the kernel's tolerance $\\epsilon_{\\mathrm{ABC}}$ and the scale $s_{i}$ of each value of the data or of its summaries (1 when none is given); it is 0 for data without such a kernel."))
  if (!known && !only_kernel)
    add(document$paragraph("$\\hat{R} = C_{gg} - C_{gX} C_{XX}^{-1} C_{Xg}$ estimates the covariance of the data's noise, from the sample covariance matrices of the $g_{j}$ and $X_{j}$."))
  if (run$tolerance > 0)
  {
    add(document$paragraph("The distance left is judged from the change in one iteration, in standard deviations of the posterior:"))
    add(document$display(c("\\delta_{t} &= \\frac{1}{\\Delta \\sqrt{d}} \\max\\left\\{\\left\\|L^{-1} \\left(\\bar{X}_{t} - \\bar{X}_{t - 1}\\right)\\right\\|, \\; \\tfrac{1}{2} \\left\\|L^{-1} C_{t} L^{-\\top} - \\mathbf{I}\\right\\|_{F}\\right\\}")))
    add(document$paragraph("Here $\\bar{X}_{t}$ and $C_{t}$ are the mean and covariance matrix of the members after the update of iteration $t$, $C_{t - 1} = L L^{\\top}$ is the Cholesky factorisation, $d$ is the number of elements of $X$, and $\\left\\|\\cdot\\right\\|_{F}$ is the Frobenius norm. ($\\delta_{1} = \\infty$.)"))
  }
  add(document$paragraph(paste0("The result is the members after the last update, an equally weighted sample", if (any(logs) || own_transform) ", written on the model's own scale" else "", if (run$correct) "." else ". There is no estimate of the evidence.")))

  if (run$correct)
    add(mfds_correction(run, variables, w, stops))
  if (length(recipe$order_of_mcmc) > 0)
    w$unused = c(w$unused, "the moves of the section, which MFDS() does not make.")
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "kernel_only_moves", "mfds_transform"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "enk_shifter"), "MFDS")
  out
}

# correct = TRUE: importance sampling from a proposal fitted to the last ensemble
mfds_correction <- function(run, variables, w, stops)
{
  document = w$document
  if (any(vapply(w$factors[w$target_factors], function(f) !is.null(f$simulate_data_model) && is.null(f$sbi_likelihood), logical(1))))
    stops("correct = TRUE needs a likelihood that can be evaluated or estimated, not a simulator alone.")
  node = list(variables = variables, df = if (is.finite(run$df)) run$df else 0, prior_weight = run$prior_weight, scale = "auto")
  first = fitted_proposal(node, run$recipe, w, "the mean and covariance matrix (divisor $N - 1$) of the members after the last update, on this scale")
  c(document$heading("The correction"),
    document$paragraph("The ensemble's distribution is an approximation. Importance sampling (correct = TRUE) then gives weighted points for the posterior itself, whose density is proportional to"),
    document$display(paste0("\\gamma\\left(X\\right) &= ", factor_product(w$target_factors, w))),
    factor_items(w),
    document$items(c(paste0("Number of points: $P = ", number_tex(run$draws), "$", default_mark("draws", w)),
                     paste0("Weight of the prior in the proposal: $\\rho = ", number_tex(run$prior_weight), "$", default_mark("prior_weight", w)),
                     if (is.finite(run$df)) paste0("Degrees of freedom: $\\nu = ", number_tex(run$df), "$", default_mark("df", w)) else "A normal proposal (df = Inf)")),
    document$paragraph("In this section $X$ is all the parameters on the model's own scale. The proposal is"), first$details,
    importance_steps(first, w$target_factors, FALSE, w))
}

# a covariance: a number or a multiple of the identity where it is one
matrix_text <- function(value, w)
{
  if (length(value) == 1)
    return(value_or_size(value[1], w$max_values))
  if (all(value == value[1, 1] * diag(nrow(value))))
    return(paste0("$", number_tex(value[1, 1]), " \\, \\mathbf{I}$"))
  value_or_size(value, w$max_values)
}

mfds_data_names <- function(recipe)
{
  names = tryCatch(generated_function_value(recipe[["mfds"]][["data_variable"]], TRUE, FALSE), error = function(e) NULL)
  if (is.null(names)) "data" else strsplit(names, ";", fixed = TRUE)[[1]]
}

# --- hierarchical models ------------------------------------------------------------------
#
# Two stages (R/mfds_groups.R, src/mfds_groups.cpp): an ensemble and points for
# the groups of parameters, then MCMC on the hyperparameters.

describe_mfds_hierarchical <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  mfds = recipe[["mfds"]]
  out = character(0)
  add = function(x) out <<- c(out, x)
  number = function(v) paste0("$", number_tex(v), "$")
  stops = function(...) stop("write_algorithm: MFDS() stops for this model: ", ..., call. = FALSE)
  if (identical(run$noise, "estimated"))
    stops("noise = estimated is not available for a hierarchical model.")
  if (is.null(mfds[["mean"]]))
    stops("a hierarchical model needs Gaussian data with a covariance that depends on no parameter, or on hyperparameters only, but ", mfds[["noise_reason"]], ".")
  if (shifter_of(recipe, w)$name != "adjustment" && !is.null(run$shifter))
    stops("the groups of a hierarchical model are moved by the adjustment update.")
  second = run$second_run
  unknown = is.null(mfds[["noise"]])
  R = if (unknown) "R_{k}\\left(\\phi\\right)" else "R_{k}"
  settles = run$tolerance > 0
  Gaussian = is.infinite(run$df)
  given = run$working_prior
  has_start = length(run$initial_values) > 0
  transforms = recipe$laplace$transform
  known_kinds = length(transforms) > 0 && all(vapply(transforms, function(t) t$kind %in% c("log", "lower", "upper", "logit"), logical(1)))
  data_names = mfds_data_names(recipe)

  add(document$heading("Model"))
  add(document$paragraph("The model is hierarchical. Its parameters are of two sorts: $\\theta$, those that the mean of the data reads, and the hyperparameters $\\phi$, the others. The elements of $\\theta$ fall into groups $\\theta_{1}, \\ldots, \\theta_{K}$, which are independent given $\\phi$: two elements are in one group if a term of the prior or of the likelihood, or the mean of one value of the data, reads both. The data fall into the same groups:"))
  add(document$display(c("p\\left(\\phi, \\theta \\mid y\\right) &\\propto p\\left(\\phi\\right) \\prod_{k = 1}^{K} p\\left(\\theta_{k} \\mid \\phi\\right) \\, " %+% normal_tex(paste0("y_{k}; g_{k}\\left(\\theta_{k}\\right)"), R))))
  moved = setdiff(all_model_variables(recipe), second$recipe$unmoved_variables)
  add(document$items(c(
    paste0("$y$ is the data (", paste(vapply(data_names, document$code, character(1)), collapse = ", "), " in the file), $g_{k}$ the mean of the data of group $k$, and $", R, "$ the covariance matrix of their noise", if (unknown) ", which depends on hyperparameters" else ", which depends on no parameter"),
    if (length(moved) > 0) paste0("The moves of the section change $", paste(vapply(moved, symbol_of, character(1), w = w), collapse = "$, $"), "$, which are hyperparameters"),
    "The groups are found from the model's statements, and by evaluating the mean of the data at a few points where some of the groups are changed")))
  add(document$paragraph("The factors of the model are"))
  add(factor_items(w))
  if (length(transforms) > 0)
  {
    add(document$paragraph(paste0("Stage 1 works on $u$, the parameters on scales without bounds (elements are transformed one by one)", if (known_kinds) ":" else ": those that have bounds are transformed as by transform = auto.")))
    if (known_kinds)
      add(document$display(vapply(transforms, function(t) transform_tex(t, symbol_of(t$variable, w), paste0("u_{", symbol_of(t$variable, w), "}")), character(1))))
    add(document$paragraph("The others are unchanged. $u_{k}$ is $\\theta_{k}$ on this scale."))
  }
  else
    add(document$paragraph("No parameter has bounds, so below $u_{k} = \\theta_{k}$."))

  add(document$heading("Settings"))
  chains = second$number_of_chains
  a = bound_arguments(second$termination, "mcmc_termination", second$constants)
  iterations = if (a$name == "iterations") argument(a, "n") else NULL
  if (is.null(iterations))
    w$add_missing(paste("termination", a$name), "the rule for stopping the chains is not written out")
  burn_in = second$recipe$mcmc_burn_in
  thin = second$recipe$mcmc_thin
  add(document$items(c(
    paste0("Number of ensemble members: $J = ", number_tex(run$number_of_particles), "$"),
    paste0("Step: $\\Delta = ", number_tex(run$delta_t), "$", default_mark("delta_t", w)),
    if (settles) c(paste0("Tolerance for stopping the ensemble: $\\epsilon = ", number_tex(run$tolerance), "$", if (run$tolerance_given) "" else " (default)"),
                   paste0("Most iterations of the ensemble: $T = ", number_tex(run$number_of_iterations), "$", default_mark("number_of_iterations", w)))
    else paste0("Iterations of the ensemble: $T = ", number_tex(run$number_of_iterations), "$"),
    paste0("Points for each group: $N = ", number_tex(run$draws), "$", if (run$draws_given) "" else " (default)"),
    if (Gaussian) "Points from a normal distribution fitted to the ensemble (df = Inf)" else paste0("Degrees of freedom of the distribution fitted to the ensemble: $\\nu = ", number_tex(run$df), "$", default_mark("df", w)),
    paste0("Proportion of the working prior in the points: $\\rho = ", number_tex(run$prior_weight), "$", default_mark("prior_weight", w)),
    paste0("Chains for the hyperparameters: ", number(chains), if (has_start) "" else default_mark("number_of_chains", w), if (chains > 1) ". They are independent." else ""),
    if (!is.null(iterations)) paste0("Iterations of each chain: $Q = ", number_tex(iterations), "$", if (is.null(get_method(second$recipe, "mcmc_termination"))) " (default)" else ""),
    paste0("Burn-in: $B = ", number_tex(burn_in), "$", if (is.null(second$settings$burn_in)) " (default)" else ""),
    paste0("Thinning: every ", if (thin == 1) "iteration" else paste0(number_tex(thin), "th iteration"), " is stored", if (is.null(second$settings$thin)) " (default)" else ""),
    seed_item(run))))

  # stage 1
  add(document$heading("Stage 1: the groups"))
  add(document$paragraph("Each group has a wide working prior $\\mathcal{N}\\left(r_{k}, S_{k}\\right)$ for $u_{k}$, in place of $p\\left(\\theta_{k} \\mid \\phi\\right)$, so that the groups can be fitted apart from each other and from $\\phi$. It is not a part of the model, and it does not change what the result estimates."))
  drawn = "$r_{k}$ and $S_{k}$ are the mean and covariance matrix of $u_{k}$ in $4000$ draws from the model's prior ($\\phi$, then $\\theta$), each element of a draw first moved to the nearest end of the central 99% of its draws if it is outside"
  if (w$latex)
    drawn = sub("99%", "99\\\\%", drawn)
  add(document$items(c(
    if (length(given) > 0) vapply(names(given), function(n) paste0("Working prior of $u_{", symbol_of(n, w), "}$", if (length(transforms) == 0) paste0(" (that is, of $", symbol_of(n, w), "$)") else "", ", for each element on its own: mean ", number(given[[n]][1]), ", standard deviation ", number(given[[n]][2])), character(1)),
    paste0(if (length(given) > 0) "For any other parameters in $\\theta$, " else "", drawn, "."))))
  if (unknown)
    add(document$paragraph(paste0("In this stage the noise is that at one value $\\phi^{*}$ of the hyperparameters, $R_{k}^{*} = R_{k}\\left(\\phi^{*}\\right)$: ",
                                  if (has_start) "the first starting value given." else "of $401$ draws from the prior, the one at which the determinant of the noise covariance matrix of all the data is the median.")))
  R1 = if (unknown) "R_{k}^{*}" else "R_{k}"
  add(document$steps(list(
    "For $j = 1, \\ldots, J$ and each group $k$, independently: draw $U_{k j} \\sim \\mathcal{N}\\left(r_{k}, S_{k}\\right)$.",
    Filter(Negate(is.null), list(if (settles) "For $t = 1, 2, \\ldots$:" else "For $t = 1, \\ldots, T$:",
      "If $t > 1$, spread the members about their mean in each group: $U_{k j} \\leftarrow \\bar{U}_{k} + \\left(U_{k j} - \\bar{U}_{k}\\right) / \\sqrt{1 - \\Delta}$.",
      "For each member $j$, evaluate the mean of all the data once, at $\\left(U_{1 j}, \\ldots, U_{K j}\\right)$. This gives $g_{k j}$, the mean of $y_{k}$, for every group.",
      "Update the members of each group $k$, as below, from $z = \\left(y_{k}, r_{k}\\right)$, predicted by $h_{j} = \\left(g_{k j}, U_{k j}\\right)$.",
      if (settles) "If $t > 1$, find $\\delta_{t}$ below. Stop if $\\delta_{t} < \\epsilon$ and $\\delta_{t - 1} < \\epsilon$, or if $t = T$.")))))
  update = ensemble_update("adjustment", "gaussian", "\\Delta^{-1}", "z", w, FALSE, V = paste0("\\Delta^{-1} \\begin{pmatrix} ", R1, " & 0 \\\\ 0 & S_{k} \\end{pmatrix}"))
  in_group = function(x) gsub("\\left(N - 1", "\\left(J - 1", gsub("N - 1", "J - 1", x, fixed = TRUE), fixed = TRUE)
  add(document$paragraph("The update of group $k$, with $X_{j}$ for $U_{k j}$, is"))
  add(document$display(update$lines))
  add(unlist(lapply(in_group(update$text), document$paragraph)))
  if (settles)
  {
    add(document$paragraph("The distance left is judged from the change in one iteration, in standard deviations, in the group where it is largest:"))
    add(document$display("\\delta_{t} &= \\max_{k} \\frac{1}{\\Delta \\sqrt{d_{k}}} \\max\\left\\{\\left\\|L^{-1} \\left(m_{k} - m_{k}^{-}\\right)\\right\\|, \\; \\tfrac{1}{2} \\left\\|L^{-1} C_{k} L^{-\\top} - \\mathbf{I}\\right\\|_{F}\\right\\}"))
    add(document$paragraph("Here $m_{k}$ and $C_{k}$ are the mean and covariance matrix of the members of group $k$ after the update, $m_{k}^{-}$ and $C_{k}^{-} = L L^{\\top}$ (Cholesky) those after the update of the iteration before, $d_{k}$ is the number of elements of $u_{k}$, and $\\left\\|\\cdot\\right\\|_{F}$ is the Frobenius norm."))
  }

  # the points
  add(document$heading("The points"))
  fitted = function(m, C) if (Gaussian) normal_tex(paste0("u; ", m), C) else paste0("t_{\\nu}", bracketed(paste0("u; ", m, ", ", C)))
  add(document$paragraph("With $m_{k}$ and $C_{k}$ the mean and covariance matrix of the last ensemble in group $k$, $N$ points are drawn for each group, independently, from"))
  add(document$display(if (!unknown) paste0("q_{k}\\left(u\\right) &= \\left(1 - \\rho\\right) ", fitted("m_{k}", "C_{k}"), " + \\rho \\, ", normal_tex("u; r_{k}", "S_{k}"))
                       else c(paste0("q_{k}\\left(u\\right) &= \\left(1 - \\rho\\right) \\frac{1}{3} \\sum_{l = 0}^{2} ", fitted("m_{k l}", "C_{k l}"), " + \\rho \\, ", normal_tex("u; r_{k}", "S_{k}")),
                              "C_{k l}^{-1} &= S_{k}^{-1} + \\frac{1}{c_{l}} \\left(C_{k}^{-1} - S_{k}^{-1}\\right)",
                              "m_{k l} &= C_{k l} \\left(S_{k}^{-1} r_{k} + \\frac{1}{c_{l}} \\left(C_{k}^{-1} m_{k} - S_{k}^{-1} r_{k}\\right)\\right)")))
  add(document$paragraph(paste0(if (Gaussian) "" else "$t_{\\nu}\\left(u; m, C\\right)$ is the density of the multivariate $t$ distribution with $\\nu$ degrees of freedom, centre $m$ and scale matrix $C$. ",
                                if (unknown) paste0("The fit is also used as it would be if the noise were $c_{l}$ times that of this stage: $c_{0} = 1$, and $c_{1}$ and $c_{2}$ are ",
                                                    if (length(recipe[["flat_priors"]]) > 0) "$0.1$ and $10$ (some of the priors cannot be simulated)."
                                                    else "the 10th and 90th percentiles, over $400$ draws of $\\phi$ from the prior, of $\\left(\\left|R_{k}\\left(\\phi\\right)\\right| / \\left|R_{k}^{*}\\right|\\right)^{1 / n_{k}}$, with $n_{k}$ the size of $y_{k}$.", " A part whose covariance matrix is not positive definite is left out.") else "")))
  add(document$paragraph("Call them $u_{k i}$, and $\\theta_{k i}$ on the model's scale, $i = 1, \\ldots, N$. The mean of all the data is evaluated once for each $i$, at the $i$th points of all the groups, which gives $g_{k}\\left(\\theta_{k i}\\right)$. Each point has the weight"))
  jacobian = if (length(transforms) > 0) " \\left|\\frac{d \\theta_{k i}}{d u_{k i}}\\right|" else ""
  add(document$display(if (unknown) paste0("w_{k i}\\left(\\phi\\right) &= \\frac{", normal_tex("y_{k}; g_{k}\\left(\\theta_{k i}\\right)", R), "}{q_{k}\\left(u_{k i}\\right)}", jacobian)
                       else paste0("w_{k i} &= \\frac{", normal_tex("y_{k}; g_{k}\\left(\\theta_{k i}\\right)", R), "}{q_{k}\\left(u_{k i}\\right)}", jacobian)))
  add(document$paragraph("From here on the mean of the data is not evaluated again."))

  # stage 2
  weight = if (unknown) "w_{k i}\\left(\\phi\\right)" else "w_{k i}"
  add(document$heading("Stage 2: the hyperparameters"))
  add(document$paragraph("Markov chain Monte Carlo is run on $\\phi$ alone, with density proportional to"))
  add(document$display(paste0("\\pi\\left(\\phi\\right) &\\propto p\\left(\\phi\\right) \\prod_{k = 1}^{K} \\frac{1}{N} \\sum_{i = 1}^{N} ", weight, " \\, p\\left(\\theta_{k i} \\mid \\phi\\right)")))
  add(document$paragraph("Each average is the importance sampling estimate of $p\\left(y_{k} \\mid \\phi\\right)$ from the points of the group, so $\\pi$ tends to the posterior of $\\phi$ as $N$ grows, however good or bad the fit of stage 1 was."))
  w$pi = "\\pi"
  moves = describe_moves(second$recipe, second$recipe$order_of_mcmc, w)
  skipped = if (is.null(second$recipe$kernel_only_moves)) integer(0) else second$recipe$kernel_only_moves + 1
  start = if (has_start) paste0("Start $\\phi$ at the values of the hyperparameters in the initial values given", if (chains > 1) " for the chain" else "", ".")
          else "Start: draw $1000$ values of $\\phi$ from its prior, and take one of them, with probabilities proportional to $\\pi\\left(\\phi\\right) / p\\left(\\phi\\right)$." %+% (if (chains > 1) " (The same $1000$ for every chain.)" else "")
  store = if ((burn_in == 0) && (thin == 1)) "Store $\\phi$." else if (thin == 1) "If $n > B$, store $\\phi$." else paste0("If $n > B$ and $n - B$ is a multiple of $", thin, "$, store $\\phi$.")
  add(document$paragraph(if (chains > 1) "For each chain:" else "The chain:"))
  add(document$steps(list(start, c(list(if (is.null(iterations)) "For $n = 1, 2, \\ldots$, until the stopping rule ends the run:" else "For $n = 1, \\ldots, Q$:"), sweep_steps(length(moves), setdiff(seq_along(moves), skipped), second$weights), list(store)))))
  add(document$paragraph("Then, for each stored value of $\\phi$ and each group $k$, independently: draw $i$ from $1, \\ldots, N$ with"))
  add(document$display(paste0("\\Pr\\left(i\\right) &\\propto ", weight, " \\, p\\left(\\theta_{k i} \\mid \\phi\\right)")))
  add(document$paragraph("and set $\\theta_{k} = \\theta_{k i}$. The result is the stored values of $\\phi$ with these $\\theta$. The number of points that represent each group, $1 / \\sum_{i} \\Pr\\left(i\\right)^{2}$ averaged over the stored values, is reported with it."))
  add(document$paragraph("In the moves, $\\pi$ of only some of the hyperparameters is $\\pi\\left(\\phi\\right)$ as a function of them, the others being at their current values; $x'$ is a proposed value of $x$; and $\\mathbf{I}$ is an identity matrix (1 for a single number)."))
  add(move_sections(moves, w, skipped))
  list_what_is_left(within_run(run, recipe = second$recipe), w, c("order_of_mcmc", move_kinds, "mcmc_thin", "mcmc_burn_in", "kernel_only_moves"), c("mcmc_termination", "mcmc_weights"), "MFDS")
  out
}

# the variables that the model's prior draws
all_model_variables <- function(recipe)
{
  names = as.character(recipe$laplace$variables)
  if (length(names) == 0) character(0) else names
}

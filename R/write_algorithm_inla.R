# write_algorithm() for INLA(). Written from R/inla.R, do_inla_points() (src/algorithm_interface.cpp) and
# LaplaceLikelihoodEstimator::simplified_terms() and check_terms() (src/laplace_likelihood_estimator.cpp).
# The mode of the hyperparameters is found by Laplace(), whose text comes first (write_algorithm_laplace.R).

describe_inla <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  out = describe_laplace(run$inner_runs[[1]], w)
  add = function(x) out <<- c(out, x)
  mark = function(argument) default_mark(argument, w)
  integrated = Filter(function(k) { node = w$factors[[k]]$algorithmic_likelihood; is.list(node) && identical(node$type, "laplace") }, w$target_factors)
  if (length(integrated) == 0)
    stop("write_algorithm: INLA() needs a variable that is integrated out by the Laplace approximation (integrate x with laplace()), so the run would stop.", call. = FALSE)
  # (the points use the factor that is found last)
  k = integrated[length(integrated)]
  node = w$factors[[k]]$algorithmic_likelihood
  joint = grepl(",", node$model_file, fixed = TRUE)
  x = if (joint) "z" else variables_tex(gsub(",", ";", node$model_file, fixed = TRUE), w)
  # (the letter of the point on the scale without bounds is z in the text of Laplace())
  latent = if (joint) "\\zeta" else x
  moved = length(switch(run$inner_runs[[1]]$scale, auto = recipe$laplace$transform, section = recipe[["algorithm_transform"]], NULL)) > 0
  z = if (moved) "z" else "X"
  target = if (moved) "\\tilde{\\pi}" else "\\pi"
  design = as.character(run$design)
  d = number_tex(run$step)
  c0 = number_tex(run$cut)
  f0 = number_tex(run$f0)
  if ((design == "grid") || (design == "auto"))
    grid = list(
      paste0("For each coordinate $j$ of $u$ and each sign: for $k = 1, 2, \\ldots$, find $\\ell$ at the point whose coordinate $j$ is $\\pm k \\delta$ and whose others are 0. Stop at the first $k$ with $\\ell < \\ell\\left(0\\right) - \\frac{1}{2} c^{2}$ (or where $\\ell$ is not finite, or at $k = 100$), and let $\\pm \\left(k - 1\\right) \\delta$ be the limit on this side."),
      "The points are all those whose coordinates are multiples of $\\delta$ between these limits. Set $v_{k} = 1$ for each.",
      "Leave out the points with $\\ell_{k} < \\max_{i} \\ell_{i} - \\frac{1}{2} c^{2}$, or with $\\ell_{k}$ not finite.")
  if ((design == "ccd") || (design == "auto"))
    ccd = list(
      "The points are $u = 0$; $\\pm f_{0} \\sqrt{m} \\, e_{j}$ for each coordinate $j$, with $e_{j}$ its unit vector; and the $2^{m}$ points whose coordinates are all $f_{0}$ or $-f_{0}$.",
      "Set $v_{k} = 1$ for $u = 0$, and $v_{k} = \\left[\\left(n - 1\\right) e^{-m f_{0}^{2} / 2} \\left(f_{0}^{2} - 1\\right)\\right]^{-1}$ for the others, with $n = 1 + 2 m + 2^{m}$ the number of points.",
      "Leave out the points where $\\ell_{k}$ is not finite.")
  evidence = list(grid = "\\log \\hat{Z} &= \\log \\sum_{k} v_{k} e^{\\ell_{k}} + m \\log \\delta + \\frac{1}{2} \\log \\left|\\Sigma\\right|",
                  ccd = "\\log \\hat{Z} &= \\log \\sum_{k} v_{k} e^{\\ell_{k}} + \\frac{m}{2} \\log\\left(2 \\pi\\right) + \\frac{1}{2} \\log \\left|\\Sigma\\right| + \\log \\frac{f_{0}^{2} - 1}{f_{0}^{2}}")
  # (auto: by the number of hyperparameters, known when their values are)
  given = run$initial_values[as.character(recipe$laplace$variables)]
  m = if (!is.null(run$initial_values) && !any(vapply(given, is.null, logical(1)))) sum(lengths(given)) else NULL
  chosen = if (design != "auto") design else if (is.null(m)) "auto" else if (m <= 2) "grid" else "ccd"
  if (chosen == "ccd" && !is.null(m) && (m > 8))
    stop("write_algorithm: INLA() has design = \"ccd\" for at most 8 hyperparameters, so the run would stop.", call. = FALSE)
  simplified = run$latent != "gaussian"
  rho = number_tex(run$simplified_cutoff)

  add(document$heading("Integrated nested Laplace approximations"))
  add(document$paragraph(paste0("The steps above are the first part of INLA (Rue, Martino and Chopin, 2009): they give the mode, written $\\hat{", z, "}$ from here on, and the covariance matrix $\\Sigma$ of the approximation of the hyperparameters. The rest replaces that approximation by a set of points with weights. From here on $m$ is the number of elements of $", z, "$.")))
  add(document$items(c(
    paste0("Points: ", switch(design, auto = paste0("a grid if $m \\le 2$, and a central composite design if $m > 2$ (design = auto", if (is.null(m)) "" else paste0("; here $m = ", m, "$"), ")"), grid = "a grid", ccd = "a central composite design"), mark("design")),
    if (chosen != "ccd") c(paste0("Step of the grid: $\\delta = ", d, "$", mark("step")), paste0("How far it goes: $c = ", c0, "$", mark("cut"))),
    if (chosen != "grid") paste0("Scale of the design: $f_{0} = ", f0, "$", mark("f0")),
    paste0("Distribution of each element of $", latent, "$ at a point: ", switch(run$latent, auto = "by the simplified Laplace approximation (normal, if a term of the model has no third derivative)", simplified = "by the simplified Laplace approximation", gaussian = "normal"), mark("latent")),
    if (simplified && !is.null(run$elements)) paste0("Elements with the simplified approximation: ", paste0("$", run$elements, "$", collapse = ", "), ". The others are normal at each point"),
    if (simplified && (run$simplified_cutoff > 0)) paste0("Correlations left out of it: those below $", rho, "$"),
    if (run$draws > 0) paste0("Joint draws: $", number_tex(run$draws), "$"))))
  add(document$paragraph(paste0("Let $\\Sigma = V \\Lambda V^{\\top}$ be the eigendecomposition, and $", z, "\\left(u\\right) = \\hat{", z, "} + V \\Lambda^{1/2} u$. Write $\\ell\\left(u\\right) = \\log ", target, "$ at $", z, "\\left(u\\right)$: the density above, with its constants, in which $", latent, "$ is integrated out by the Laplace approximation.")))
  if (chosen == "auto")
  {
    add(document$paragraph("The grid, if $m \\le 2$:")); add(document$steps(grid))
    add(document$paragraph("The central composite design, if $m > 2$:")); add(document$steps(ccd))
  }
  else
  {
    add(document$paragraph("The points $u_{1}, u_{2}, \\ldots$ and their volumes $v_{k}$, with $\\ell_{k} = \\ell\\left(u_{k}\\right)$:"))
    add(document$steps(if (chosen == "grid") grid else ccd))
  }
  add(document$paragraph("The weights of the points, and the estimate of the evidence, are"))
  add(document$display(c("w_{k} &= \\frac{v_{k} e^{\\ell_{k}}}{\\sum_{i} v_{i} e^{\\ell_{i}}}", unlist(if (chosen == "auto") evidence else evidence[chosen], use.names = FALSE))))
  if (chosen == "auto")
    add(document$paragraph("The first estimate is that for the grid."))
  add(document$paragraph(paste0("The posterior distribution of the hyperparameters $X$ is that of the points $X_{k}$, the values of $X$ at $", z, "\\left(u_{k}\\right)$, with the weights $w_{k}$. The means and standard deviations returned are those of this distribution.")))

  add(document$heading(paste0("The distribution of $", latent, "$")))
  if (joint)
    add(document$paragraph(paste0("$\\zeta = ", variables_tex(gsub(",", ";", node$model_file, fixed = TRUE), w), "$, the vector of all their elements, is the vector that is integrated out.")))
  hat = paste0("\\hat{", latent, "}")
  add(document$paragraph(paste0("At point $k$ let $", hat, "$ be the mode of the inner approximation and $S$ its covariance matrix ($P^{-1}$ in the section on that approximation, given the exact constraints if there are any). The distribution of element $i$ of $", latent, "$ is the mixture, over the points with weights $w_{k}$, of")))
  normal = paste0("\\mathcal{N}\\left(", hat, "_{i}, S_{ii}\\right)")
  if (!simplified)
    add(document$display(paste0("&", normal)))
  else
  {
    add(document$paragraph(paste0("the skew-normal distribution that has mean $", hat, "_{i} + s_{i}$, variance $S_{ii}$ and skewness $\\kappa_{i}$",
                                  if (!is.null(run$elements)) paste0(" for the elements listed, and of $", normal, "$ for the others") else "", ", with")))
    add(document$display(c("b_{a} &= S_{a i} / S_{ii}", "\\gamma_{3} &= \\sum_{a, b', c} T_{a b' c} \\, b_{a} b_{b'} b_{c}",
                           "\\gamma_{1} &= \\frac{1}{2} \\left(\\sum_{a} b_{a} \\sum_{b', c} S_{b' c} T_{a b' c} - S_{ii} \\gamma_{3}\\right)",
                           "s_{i} &= \\gamma_{1} S_{ii} + \\frac{1}{2} \\gamma_{3} S_{ii}^{2}, \\quad \\kappa_{i} = \\gamma_{3} S_{ii}^{3/2}")))
    add(document$paragraph(paste0("Here $T$ has the third derivatives in $", latent, "$, at $", hat, "$, of the log of the function that is integrated. The skewness is not allowed beyond $\\pm 0.995$.",
                                  if (run$simplified_cutoff > 0) paste0(" $b_{a}$ is replaced by 0 for each $a \\ne i$ with $\\left|S_{a i}\\right| / \\sqrt{S_{a a} S_{ii}} < ", rho, "$.") else "",
                                  " An element with $S_{ii} = 0$ stays at $", hat, "_{i}$. The skew-normal distribution with density proportional to $\\phi\\left(t\\right) \\Phi\\left(\\alpha t\\right)$, $t = \\left(y - \\xi\\right) / \\omega$, has these moments for")))
    add(document$display(c("q &= \\left(\\frac{2 \\left|\\kappa_{i}\\right|}{4 - \\pi}\\right)^{1/3}, \\quad \\delta_{i} = \\operatorname{sign}\\left(\\kappa_{i}\\right) \\sqrt{\\frac{\\pi}{2}} \\, \\frac{q}{\\sqrt{1 + q^{2}}}",
                           paste0("\\omega &= \\sqrt{\\frac{S_{ii}}{1 - 2 \\delta_{i}^{2} / \\pi}}, \\quad \\alpha = \\frac{\\delta_{i}}{\\sqrt{1 - \\delta_{i}^{2}}}, \\quad \\xi = ", hat, "_{i} + s_{i} - \\omega \\delta_{i} \\sqrt{\\frac{2}{\\pi}}"))))
  }
  add(document$paragraph("The means, standard deviations and quantiles returned for each element are those of its mixture."))

  if (run$draws > 0)
  {
    add(document$heading("Joint draws"))
    add(document$steps(list(paste0("For $i = 1, \\ldots, ", number_tex(run$draws), "$, independently: choose a point, $k$ with probability $w_{k}$, and take its $X_{k}$."),
                            paste0("Draw $", latent, "$ from $\\mathcal{N}\\left(", hat, ", S\\right)$ at that point", if (simplified) " (without the simplified Laplace correction)" else "", "."))))
  }

  if (run$check > 0)
  {
    {
      M = number_tex(run$check)
      annealed = run$check_method != "importance"
      add(document$heading("The check of the inner approximation"))
      add(document$paragraph(paste0("With $h\\left(", latent, "\\right)$ the function that is integrated at point $k$, and $L_{k}$ the Laplace approximation of the log of its integral (the value of $\\log ", factor_symbol(w$factor_names[k]), "$):")))
      if (annealed)
        add(annealed_check_text(run, latent, hat, w))
      add(document$steps(if (annealed) list(
        "Let $I_{k}$ be the value of $\\log \\hat{I}$ at the end of the sampler for point $k$.",
        "Replace $\\ell_{k}$ by $\\ell_{k} + I_{k} - L_{k}$, and find the weights, the evidence and the moments of $X$ again by the formulas above, for the same points.",
        paste0("The mean and second moment of each element of $", latent, "$ are the averages, with these new weights of the points, of $\\sum_{j} W_{j} ", latent, "_{i}^{(j)}$ and $\\sum_{j} W_{j} \\left(", latent, "_{i}^{(j)}\\right)^{2}$ at the end of the sampler.")) else list(
        paste0("Draw $", latent, "^{(1)}, \\ldots, ", latent, "^{(", M, ")}$ independently from $\\mathcal{N}\\left(", hat, ", S\\right)$, with weights $r_{n} = h\\left(", latent, "^{(n)}\\right) / \\mathcal{N}\\left(", latent, "^{(n)}; ", hat, ", S\\right)$."),
        paste0("The estimate of the log of the integral is $I_{k} = \\log \\frac{1}{", M, "} \\sum_{n} r_{n}$, and the effective sample size $\\left(\\sum_{n} r_{n}\\right)^{2} / \\sum_{n} r_{n}^{2}$."),
        "Replace $\\ell_{k}$ by $\\ell_{k} + I_{k} - L_{k}$, and find the weights, the evidence and the moments of $X$ again by the formulas above, for the same points.",
        paste0("The mean and second moment of each element of $", latent, "$ are the averages, with these new weights of the points, of $\\sum_{n} r_{n} ", latent, "_{i}^{(n)} / \\sum_{n} r_{n}$ and $\\sum_{n} r_{n} \\left(", latent, "_{i}^{(n)}\\right)^{2} / \\sum_{n} r_{n}$."))))
      add(document$paragraph("These values are returned beside the others, which they do not change."))
    }
  }
  if (run$check_joint > 0)
  {
    N = number_tex(run$check_joint)
    M = max(run$check, 1)
    add(document$heading("The joint check"))
    add(document$paragraph("The points are replaced by draws, so that neither they nor the inner approximation leave an error that does not become smaller with more draws. Let $\\bar{u}$ and $C_{u}$ be the mean and covariance matrix of $u$ over the points $u_{k}$ with weights $w_{k}$."))
    add(document$steps(list(
      paste0("Draw $u^{(1)}, \\ldots, u^{(", N, ")}$ independently from $q$, the multivariate $t$ distribution with 5 degrees of freedom, centre $\\bar{u}$ and scale matrix $C_{u}$."),
      paste0("For each, find $\\ell\\left(u^{(i)}\\right)$, and $I_{i} - L_{i}$ by ", if ((run$check > 0) && (run$check_method != "importance")) "importance sampling, not by the sampler of the check" else if (run$check > 0) "the steps of the check" else "the steps of the check of the inner approximation", ", with ", if (M == 1) "one draw" else paste0("$", number_tex(M), "$ draws"), " of $", latent, "$: draw $", latent, "^{(n)} \\sim \\mathcal{N}\\left(", hat, ", S\\right)$ there, with weights $r_{n} = h\\left(", latent, "^{(n)}\\right) / \\mathcal{N}\\left(", latent, "^{(n)}; ", hat, ", S\\right)$, and let $I_{i}$ be the log of their average and $L_{i}$ the Laplace approximation."),
      "Give draw $i$ the weights $a_{i} = e^{\\ell\\left(u^{(i)}\\right)} / q\\left(u^{(i)}\\right)$ and $a_{i}' = a_{i} \\, e^{I_{i} - L_{i}}$.")))
    add(document$paragraph(paste0("The draws with the weights $a_{i}$ approximate the posterior distribution without the error of the points, and with the weights $a_{i}'$ without the error of the inner approximation too. The two estimates of the log evidence are $\\log \\frac{1}{", N, "} \\sum_{i} a_{i} + \\frac{1}{2} \\log \\left|\\Sigma\\right|$ and the same with $a_{i}'$.")))
  }
  out
}

# check_method = "annealed": an SMC sampler from the inner Gaussian to the function that is integrated, at one point
# (LaplaceLikelihoodEstimator::annealed_check_terms; the moves' settings are those of ESJDSMCAdaptor)
annealed_check_text <- function(run, latent, hat, w)
{
  document = w$document
  P = number_tex(run$check)
  u = paste0(latent, "^{(i)}")
  new = paste0(latent, "'")
  normal = function(x) paste0("\\mathcal{N}\\left(", x, "; ", hat, ", S\\right)")
  # (the text of the adaptation is that of esjd in SMC(), where i counts the particles, P is their number and N that of
  # the uses of the move)
  tuned = if (is.null(run$check_rho)) smc_adaptation(list(type = "esjd", variables = "x", parameters = list(beta = c(0.05, 1))), list(type = "pcn", x = latent, y = new), w)
  c(document$paragraph(paste0("The log of the integral is estimated by an SMC sampler at each point. Let $r\\left(", latent, "\\right) = h\\left(", latent, "\\right) / ", normal(latent), "$. The targets are proportional to $", normal(latent), " \\, r\\left(", latent, "\\right)^{\\beta}$, with $\\beta$ from 0 to 1. There are $P = ", P, "$ particles.")),
    document$steps(list(
      paste0("For $i = 1, \\ldots, P$, independently: draw $", u, " \\sim \\mathcal{N}\\left(", hat, ", S\\right)$, and set $W_{i} = 1 / P$. Set $\\beta = 0$ and $\\hat{I} = 1$."),
      list("Repeat:",
        paste0("Choose the next value $\\beta' > \\beta$: 1 if the conditional effective sample size, $P \\left(\\sum_{i} W_{i} v_{i}\\right)^{2} / \\sum_{i} W_{i} v_{i}^{2}$ with $v_{i} = r\\left(", u, "\\right)^{\\beta' - \\beta}$, is at least $0.9 \\, P$ there, and otherwise the value at which it is $0.9 \\, P$, found by 100 bisections."),
        "Weight: $\\hat{I} \\leftarrow \\hat{I} \\sum_{i} W_{i} v_{i}$, then $W_{i} \\leftarrow W_{i} v_{i} / \\sum_{j} W_{j} v_{j}$, and $\\beta \\leftarrow \\beta'$.",
        "Stop if $\\beta = 1$.",
        paste0("Resample if $1 / \\sum_{i} W_{i}^{2} < P / 2$: set $", u, " \\leftarrow ", latent, "^{\\left(A_{i}\\right)}$ for every $i$ at once, and $W_{i} = 1 / P$."),
        paste0("Move each particle, independently, by $N = ", number_tex(run$check_moves), "$ uses of the move below.")))),
    document$paragraph(paste0("The resampling: ", scheme_text("stratified", "A", "W", "P"), ". The move is ", document$code("pcn"), ":")),
    document$display(c(paste0(new, " &= ", hat, " + \\rho \\left(", latent, " - ", hat, "\\right) + \\sqrt{1 - \\rho^{2}} \\, \\varepsilon, \\quad \\varepsilon \\sim \\mathcal{N}\\left(0, S\\right)"),
                       paste0("\\alpha &= \\min\\left\\{1, \\left(\\frac{r\\left(", new, "\\right)}{r\\left(", latent, "\\right)}\\right)^{\\beta}\\right\\}"))),
    if (is.null(tuned)) document$items(where_item("\\rho", run$check_rho, w)),
    document$paragraph(paste0("With probability $\\alpha$, $", latent, " \\leftarrow ", new, "$; otherwise it keeps its value.")), tuned,
    document$paragraph("After that:"))
}

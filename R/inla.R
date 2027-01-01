#' Integrated nested Laplace approximation (INLA).
#'
#' For a model with a latent field integrated out by the Laplace approximation (\code{integrate x with laplace()}),
#' the posterior of the other parameters theta (the hyperparameters) and the marginals of the latent field, as in
#' Rue, Martino and Chopin (2009). theta's posterior is explored at design points around its mode, on the scale
#' standardised by the mode and the Hessian there (found by \code{\link{Laplace}} on theta, on the unconstrained
#' scale): a grid (\code{design = "grid"}, points every \code{step} standard deviations, as far along each axis as
#' the log density stays within \code{cut^2/2} of its mode, as R-INLA explores, and then those of the box so made
#' that stay within it), or a central composite design (\code{design = "ccd"}: the mode, 2m axial
#' points and the 2^m corners of a cube, at radius \code{f0} sqrt(m), with weights exact for a Gaussian's mass and
#' second moment). The default is the grid for at most two hyperparameters and the CCD above. Each point carries the
#' Gaussian approximation of the latent field given theta, N(xhat, H^-1); the latent marginals are the mixtures of
#' these over the points, or with \code{latent = "simplified"} of skew-normals fitted to the simplified Laplace
#' approximation (Rue, Martino and Chopin 2009, section 3.2.3): the third-order term of the inner density adds a
#' shift of the mean and a skewness to each element's marginal.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param initial_values A named list: where the search for theta's mode starts.
#' @param design (optional) "auto" (default), "grid" or "ccd".
#' @param step (optional) The grid's spacing, in standard deviations (default 1).
#' @param cut (optional) The grid explores and keeps points whose log density is within cut^2/2 of the mode's (default 4: R-INLA's 2.5 left about 1% error in the moments of a skewed hyperparameter in a test).
#' @param f0 (optional) The CCD's radius factor (default 1.1, as R-INLA).
#' @param draws (optional) The number of joint draws of (theta, x) from the approximation (default 0). They are drawn
#' from the Gaussians (the simplified correction is to the marginals only).
#' @param latent (optional) "auto" (default: "simplified" when every term reading x has third derivatives, which ilike
#' generates for model statements, and "gaussian" otherwise, with a note), "simplified" or "gaussian".
#' @param elements (optional) The elements of x (numbered from 1) given the simplified correction (default: all; each
#' element costs a pass over the model's terms and a solve at each point, so a subset saves time on large fields).
#' The others' marginals are Gaussian mixtures.
#' @param check (optional) The number of importance draws of x at each design point for a check of the inner Laplace
#' approximation (default 0: none). Each point's draws come from its Gaussian, weighted by the inner density over the
#' Gaussian's. This gives each point's effective sample size and an importance estimate of log p(y | theta) to set
#' against the Laplace value, and theta's weights, the evidence and the latent means and sds recomputed with those
#' estimates. For a large field the weights can degenerate even when the marginals are good (the small errors of many
#' elements add up): a low effective sample size there need not mean a poor approximation.
#' @param check_method (optional) "importance" (default: \code{check}'s draws from each point's Gaussian, weighted by the
#' inner density) or "annealed": an SMC sampler of \code{check} particles at each point from the Gaussian to the inner
#' density, through the targets Gaussian^(1 - beta) times inner^beta (beta chosen by the conditional ESS, 0.9), with
#' \code{check_moves} pCN moves about the Gaussian per step (whose acceptance uses only the part of the inner density the
#' Gaussian misses, so they do not slow down with the field's size). Its evidence estimates p(y | theta) where the
#' importance weights degenerate (a large field), at the cost of more evaluations; \code{check} then has \code{steps},
#' the number of tempering steps, in place of the effective sample size.
#' @param check_moves (optional) The number of pCN moves per tempering step of the annealed check (default 5).
#' @param simplified_cutoff (optional) The simplified Laplace terms' sums over the latent field are truncated where an element's correlation with the element being corrected is below this (as R-INLA does), and elements whose truncated sums no term of the model links share one pass of the third derivatives: faster for large fields. 0 (default) truncates nothing (exact; elements still share passes where they are exactly uncorrelated, e.g. an iid field). The result's simplified_passes gives the passes per point.
#' @param check_rho (optional) For the annealed check: NULL (default) tunes the pCN moves' rho for each particle from
#' the population's expected squared jumps (esjd; beta = sqrt(1 - rho^2) in `[0.05, 1]`); a number in `[0, 1)` fixes rho.
#' @param check_joint (optional) The number of draws of theta for a joint check of the whole
#' approximation (default 0: none), which also sees the design's error in theta. theta is drawn from a t distribution
#' with 5 degrees of freedom at INLA's posterior mean and covariance (on the standardised scale), and x from the inner
#' Gaussian refitted at each draw (\code{check} draws of x, or one). Each draw's weight is the Laplace density of theta
#' over the t's (the continuous Laplace posterior, with no design) times the inner correction of \code{check}. Each
#' draw costs an inner fit, as a design point does.
#' @param transform (optional) "auto" (default) or "none": the scale of theta's Gaussian, as in \code{Laplace}.
#' @param algorithm (optional) The name of an algorithm section whose settings apply.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param theta_derivatives Required: "differences". The likelihood integrated over x has an exact gradient (through the
#' inner mode), but theta's Hessian would need fourth derivatives, so it is made by central differences of the gradient
#' (or of the value, for a term without third derivatives), which must be asked for.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{theta}, a data frame of the design points (theta on the model's scale, the log density on the
#' transformed scale and the normalised weight); \code{theta_summary} (each component of theta: mean and sd under the
#' weights); \code{latent}, a data frame with one row per element of the latent field (mean, sd, and the 2.5%, 50%
#' and 97.5% quantiles of the mixture, and the method, "simplified" or "gaussian"); \code{latent_note} (why the
#' simplified correction was not made, under latent = "auto"); with \code{check > 0}, \code{check} (one row per
#' design point: theta, the effective sample size, the Laplace and importance values of log p(y | theta) and their
#' difference), \code{check_theta_summary}, \code{check_log_evidence} and \code{check_latent} (each element's
#' mean and sd from the weighted draws); with \code{check_joint > 0}, \code{joint}, a list: \code{theta_summary} (each component's mean and sd three ways:
#' INLA's, the continuous Laplace posterior's (its difference from INLA's is the design's error) and the exact
#' posterior's (its difference from the Laplace one is the inner Laplace error)), \code{log_evidence} (the same three),
#' \code{ess} (of the theta weights and of the joint weights), \code{latent} (each element's mean and sd under the
#' exact posterior) and \code{draws} (theta and the two log weights of each draw); \code{log_evidence}; \code{mode}, the mode of theta; \code{design};
#' \code{draws}, a data frame of joint draws of theta and x (when draws > 0); and \code{laplace}, the Laplace
#' approximation of theta.
#' @export
INLA = function(recipe,
                initial_values,
                design = "auto",
                step = 1,
                cut = 4,
                f0 = 1.1,
                draws = 0,
                transform = "auto",
                algorithm = NULL,
                constants = list(),
                seed = 1,
                theta_derivatives = NULL,
                latent = "auto",
                elements = NULL,
                check = 0,
                check_joint = 0,
                check_method = "importance",
                check_moves = 5,
                check_rho = NULL,
                simplified_cutoff = 0,
                model_parameter_list,
                algorithm_parameter_list)
{
  given = names(match.call())[-1]
  refuse_old_parameter_lists(given)
  plan = inla_plan(environment(), given) # (the section's settings are put in place of the defaults)
  prepared = plan$prepared
  variables = plan$variables
  watch_odes(ode_models(prepared$recipe), environment())

  # 1. theta's mode and Hessian (Laplace on theta, its likelihood integrated over x by Laplace)
  # (Laplace reads the same algorithm section: INLA's own settings there, design, check, ...,
  # which INLA has taken above, are not Laplace's, and Laplace must not stop on them)
  .ilike_env$laplace_for_inla = TRUE
  on.exit(.ilike_env$laplace_for_inla <- NULL, add = TRUE)
  L = Laplace(recipe, initial_values = initial_values, draws = 0, transform = transform, algorithm = algorithm,
              constants = constants, seed = seed,
              derivatives = theta_derivatives)
  m = length(L$mode_transformed)
  e = eigen(L$covariance_transformed, symmetric = TRUE)
  root = e$vectors %*% diag(sqrt(pmax(e$values, 0)), m, m)
  if (design == "auto")
    design = if (m <= 2) "grid" else "ccd"

  # 2. the design on the standardised scale u (z = mode + root u)
  transform_source = if (L$transformed) "auto" else "none"
  if (L$transformed && !is.null(prepared$recipe[["algorithm_transform"]]) && !("transform" %in% names(match.call())))
    transform_source = "section"
  start = L$mode
  # (C561) counts: joint draws of x at each point, made in C++ (dense, or from the
  # sparse factor above 3000 elements; exact constraints kept)
  # (I4 (b)) simplified: the elements given the simplified Laplace terms (and
  # whether they are required, or may be left out with a note)
  # (I4 (c)) check: importance draws of x at each point
  # (A) method: "importance" (C563) or "annealed" (tempered SMC, pCN moves)
  evaluate = function(u, counts = integer(0), simplified = integer(0), required = FALSE, check = 0, method = "importance")
    do_inla_points(prepared$recipe, prepared$constants, proposal_constants(prepared$recipe, prepared$constants), start, variables,
                   transform_source, sweep(u %*% t(root), 2, L$mode_transformed, "+"), seed, as.integer(counts),
                   as.integer(simplified), required, as.integer(check), method, as.integer(check_moves),
                   if (is.null(check_rho)) NA_real_ else as.numeric(check_rho), as.numeric(simplified_cutoff))
  if (design == "grid")
  {
    # (as R-INLA) along each axis, outwards from the mode until the log density
    # has dropped by more than cut^2/2; then the box those bounds make, pruned
    top = evaluate(matrix(0, 1, m))$log_target
    lower = upper = integer(m)
    for (j in seq_len(m))
      for (direction in c(-1, 1))
      {
        k = 0
        repeat
        {
          k = k + 1
          probe = matrix(0, 1, m)
          probe[1, j] = direction*k*step
          value = evaluate(probe)$log_target
          if (!is.finite(value) || (value < top - cut^2/2) || (k >= 100))
            break
        }
        if (direction < 0) lower[j] = -(k - 1) else upper[j] = k - 1
      }
    axes = lapply(seq_len(m), function(j) seq(lower[j], upper[j])*step)
    u = as.matrix(expand.grid(axes))
    volume = rep(1, nrow(u))
  }
  else if (design == "ccd")
  {
    if (m > 8)
      stop("INLA: design = \"ccd\" uses the full cube's corners, for at most 8 hyperparameters for now.")
    corners = as.matrix(expand.grid(rep(list(c(-1, 1)), m)))*f0
    axial = rbind(diag(m), -diag(m))*f0*sqrt(m)
    u = rbind(rep(0, m), axial, corners)
    n_points = nrow(u)
    # weights exact for a Gaussian's normalisation and second moment: the
    # centre 1, each other point delta = 1/((n_points - 1) exp(-m f0^2/2) (f0^2 - 1))
    delta = 1/((n_points - 1)*exp(-m*f0^2/2)*(f0^2 - 1))
    volume = c(1, rep(delta, n_points - 1))
  }
  else
    stop("INLA: design is \"auto\", \"grid\" or \"ccd\".")
  simplified = integer(0)
  if (latent != "gaussian")
  {
    simplified = if (is.null(elements)) seq_len(ncol(evaluate(matrix(0, 1, m))$latent_modes)) else as.integer(elements)
    if (anyDuplicated(simplified) || any(simplified < 1))
      stop("INLA: elements are distinct element numbers, from 1.", call. = FALSE)
  }
  if (!is.numeric(check) || (length(check) != 1) || (check < 0))
    stop("INLA: check is a number of draws (0 for none).", call. = FALSE)
  if (!(check_method %in% c("importance", "annealed")))
    stop("INLA: check_method is \"importance\" or \"annealed\".", call. = FALSE)
  if ((check_method == "annealed") && (check == 0))
    stop("INLA: check_method = \"annealed\" uses check = M particles: give check > 0.", call. = FALSE)
  if ((check_method == "annealed") && (check < 2))
    stop("INLA: the annealed check needs at least 2 particles (check = M).", call. = FALSE)
  if (!is.null(check_rho) && (!is.numeric(check_rho) || (length(check_rho) != 1) || (check_rho < 0) || (check_rho >= 1)))
    stop("INLA: check_rho is NULL (the pCN moves' rho tuned per particle) or a number in [0, 1).", call. = FALSE)
  if (!is.numeric(check_moves) || (length(check_moves) != 1) || (check_moves < 1) || (check_moves != round(check_moves)))
    stop("INLA: check_moves is a whole number, 1 or more.", call. = FALSE)
  if (!is.numeric(check_joint) || (length(check_joint) != 1) || (check_joint < 0) || (check_joint != round(check_joint)))
    stop("INLA: check_joint is a number of draws of theta (0 for none).", call. = FALSE)
  P = evaluate(u, simplified = simplified, required = (latent == "simplified"), check = check, method = check_method)
  latent_note = NULL
  if ((length(simplified) > 0) && (length(P$latent_shifts) == 0))
  {
    latent_note = paste0("the latent marginals are Gaussian mixtures: the simplified Laplace correction was not made (", P$simplified_note, ")")
    simplified = integer(0)
  }
  # (T, C585) a truncated correction is said so
  if ((length(simplified) > 0) && (length(P$latent_shifts) > 0) && (simplified_cutoff > 0))
    latent_note = paste0("the simplified Laplace terms were truncated at correlation ", simplified_cutoff, " (", P$simplified_passes,
                         " third-derivative passes per point at most)")
  keep = is.finite(P$log_target)
  if (design == "grid")
    keep = keep & (P$log_target >= max(P$log_target[keep]) - cut^2/2)
  log_target = P$log_target[keep]
  w = volume[keep]*exp(log_target - max(log_target))
  weights = w/sum(w)

  # the evidence: grid, the sum times the cell's volume; CCD, scaled to be exact for a Gaussian
  log_det_root = sum(log(sqrt(pmax(e$values, 0))))
  evidence_of = function(log_target)
  {
    v = volume[keep]*exp(log_target - max(log_target))
    log_sum = max(log_target) + log(sum(v))
    if (design == "grid") log_sum + m*log(step) + log_det_root else log_sum + (m/2)*log(2*pi) + log_det_root + log((f0^2 - 1)/f0^2)
  }
  log_evidence = evidence_of(log_target)

  theta = as.data.frame(P$theta[keep, , drop = FALSE])
  names(theta) = if (ncol(theta) == length(variables)) variables else paste0("theta", seq_len(ncol(theta)))
  theta$log_density = log_target
  theta$weight = weights
  value_columns = setdiff(names(theta), c("log_density", "weight"))
  theta_summary = data.frame(parameter = value_columns,
                             mean = sapply(value_columns, function(v) sum(weights*theta[[v]])),
                             sd = sapply(value_columns, function(v) sqrt(sum(weights*(theta[[v]] - sum(weights*theta[[v]]))^2))),
                             row.names = NULL)

  # 3. the latent marginals: mixtures over the points of N(xhat_k, H_k^-1)
  modes = P$latent_modes[keep, , drop = FALSE]
  sds = sqrt(P$latent_variances[keep, , drop = FALSE])
  # (I4 (b)) each point's marginal of element j: Gaussian, or the skew-normal
  # with the simplified Laplace mean, sd and skewness
  means = modes
  skews = matrix(0, nrow(modes), ncol(modes))
  if (length(simplified) > 0)
  {
    means[, simplified] = modes[, simplified, drop = FALSE] + P$latent_shifts[keep, , drop = FALSE]
    skews[, simplified] = P$latent_skewnesses[keep, , drop = FALSE]
  }
  mean_x = colSums(weights*means)
  sd_x = sqrt(pmax(colSums(weights*(sds^2 + means^2)) - mean_x^2, 0))
  quantile_of = function(j, p)
  {
    if (all(skews[, j] == 0))
      cdf = function(v) sum(weights*pnorm(v, means[, j], sds[, j])) - p
    else
    {
      sn = skew_normal_from_moments(means[, j], sds[, j], skews[, j])
      cdf = function(v) sum(weights*skew_normal_cdf(v, sn$xi, sn$omega, sn$alpha)) - p
    }
    uniroot(cdf, c(min(means[, j] - 10*sds[, j]), max(means[, j] + 10*sds[, j])), tol = 1e-10)$root
  }
  method = rep("gaussian", length(mean_x))
  method[simplified] = "simplified"
  labels = inla_latent_labels(P, length(mean_x))
  latent = data.frame(variable = labels$variable, element = labels$element, mean = mean_x, sd = sd_x,
                      q025 = sapply(seq_along(mean_x), quantile_of, p = 0.025),
                      q50 = sapply(seq_along(mean_x), quantile_of, p = 0.5),
                      q975 = sapply(seq_along(mean_x), quantile_of, p = 0.975),
                      method = method)

  # (I4 (c)) the importance check: at each point, log p(y | theta_k) estimated
  # by the mean of the weights; theta's log density, its weights, the evidence
  # and the latent moments recomputed with it in place of the Laplace value
  check_frame = check_theta_summary = check_log_evidence = check_latent = NULL
  if (check > 0)
  {
    lw = P$check_log_weights[keep, , drop = FALSE]
    top = apply(lw, 1, max)
    importance = top + log(rowMeans(exp(lw - top)))
    # (A) annealed: lw's one column is the SMC's log evidence; no ESS (the last
    # generation is resampled; the number of tempering steps says how far the
    # Gaussian was from the inner density)
    ess = if (check_method == "annealed") rep(NA_real_, nrow(lw)) else apply(lw, 1, function(l) { v = exp(l - max(l)); sum(v)^2/sum(v^2) })
    laplace_value = P$check_laplace[keep]
    check_frame = theta[, value_columns, drop = FALSE]
    check_frame$ess = ess
    check_frame$laplace = laplace_value
    check_frame$importance = importance
    check_frame$difference = importance - laplace_value
    if (check_method == "annealed")
      check_frame$steps = P$check_steps[keep]
    corrected = log_target + (importance - laplace_value)
    cw = volume[keep]*exp(corrected - max(corrected))
    cw = cw/sum(cw)
    check_frame$weight = cw
    check_theta_summary = data.frame(parameter = value_columns,
                                     mean = sapply(value_columns, function(v) sum(cw*theta[[v]])),
                                     sd = sapply(value_columns, function(v) sqrt(sum(cw*(theta[[v]] - sum(cw*theta[[v]]))^2))),
                                     row.names = NULL)
    check_log_evidence = evidence_of(corrected)
    cm = colSums(cw*P$check_means[keep, , drop = FALSE])
    cs = colSums(cw*P$check_seconds[keep, , drop = FALSE])
    labels = inla_latent_labels(P, length(cm))
    check_latent = data.frame(variable = labels$variable, element = labels$element, mean = cm, sd = sqrt(pmax(cs - cm^2, 0)))
    rownames(check_frame) = NULL
  }

  # (I4 (c2), dev/algorithms/optimisation.md) the joint check: u from a t with 5
  # degrees of freedom at INLA's posterior mean and covariance of u, x from the
  # inner Gaussian refitted there (check, or one, draws). The weight factorises:
  # exp(log_target)/q(u), the continuous Laplace density of theta over q (no
  # quadrature), times C563's inner correction exp(importance - laplace). The
  # first factor alone gives the continuous Laplace posterior (against INLA's:
  # the design's error); both give the exact posterior (against the first: the
  # inner Laplace error).
  joint = NULL
  if (check_joint > 0)
  {
    nu = 5
    u_kept = u[keep, , drop = FALSE]
    centre = colSums(weights*u_kept)
    spread = crossprod(sqrt(weights)*sweep(u_kept, 2, centre))
    spread_root = chol(spread)
    set.seed(r_seed(seed))
    z = matrix(rnorm(check_joint*m), check_joint, m)
    scale = sqrt(rchisq(check_joint, nu)/nu)
    u_joint = sweep((z %*% spread_root)/scale, 2, centre, "+")
    distance = rowSums(((sweep(u_joint, 2, centre)) %*% backsolve(spread_root, diag(m)))^2)
    log_q = lgamma((nu + m)/2) - lgamma(nu/2) - (m/2)*log(nu*pi) - sum(log(diag(spread_root))) -
      ((nu + m)/2)*log(1 + distance/nu)
    J = evaluate(u_joint, check = max(check, 1))
    log_theta_weight = as.vector(J$log_target) - log_q
    lwj = J$check_log_weights
    tops = apply(lwj, 1, max)
    log_inner_weight = as.vector(tops + log(rowMeans(exp(lwj - tops))) - J$check_laplace)
    finite = is.finite(log_theta_weight) & is.finite(log_inner_weight)
    log_theta_weight[!finite] = -Inf
    log_inner_weight[!finite] = 0
    normalised = function(l) { v = exp(l - max(l)); v/sum(v) }
    ess_of = function(v) 1/sum(v^2)
    w_laplace = normalised(log_theta_weight)
    w_exact = normalised(log_theta_weight + log_inner_weight)
    log_mean = function(l) max(l) + log(mean(exp(l - max(l))))
    theta_joint = as.data.frame(J$theta)
    names(theta_joint) = value_columns
    moments = function(v, w) c(sum(w*v), sqrt(sum(w*(v - sum(w*v))^2)))
    rows = lapply(value_columns, function(v) c(theta_summary$mean[theta_summary$parameter == v],
                                               theta_summary$sd[theta_summary$parameter == v],
                                               moments(theta_joint[[v]], w_laplace), moments(theta_joint[[v]], w_exact)))
    joint_summary = data.frame(parameter = value_columns, do.call(rbind, rows), row.names = NULL)
    names(joint_summary)[-1] = c("inla_mean", "inla_sd", "laplace_mean", "laplace_sd", "exact_mean", "exact_sd")
    jm = colSums(w_exact*J$check_means)
    js = colSums(w_exact*J$check_seconds)
    joint_draws = theta_joint
    joint_draws$log_weight_theta = log_theta_weight
    joint_draws$log_weight_inner = log_inner_weight
    joint = list(theta_summary = joint_summary,
                 log_evidence = c(inla = log_evidence, laplace = log_mean(log_theta_weight) + log_det_root,
                                  exact = log_mean(log_theta_weight + log_inner_weight) + log_det_root),
                 ess = c(theta = ess_of(w_laplace), joint = ess_of(w_exact)),
                 latent = data.frame(variable = inla_latent_labels(P, length(jm))$variable, element = inla_latent_labels(P, length(jm))$element,
                                     mean = jm, sd = sqrt(pmax(js - jm^2, 0))),
                 draws = joint_draws)
  }

  # 4. joint draws: a point by its weight, then x from its Gaussian
  draw_frame = NULL
  if (draws > 0)
  {
    set.seed(r_seed(seed))
    k = sample.int(length(weights), draws, replace = TRUE, prob = weights)
    counts = tabulate(k, nbins = length(weights))
    chosen = which(counts > 0)
    D = evaluate(u[keep, , drop = FALSE][chosen, , drop = FALSE], counts[chosen])
    xs = do.call(rbind, lapply(D$latent_draws, as.matrix))
    rows = rep(chosen, counts[chosen])
    draw_frame = cbind(theta[rows, value_columns, drop = FALSE], setNames(as.data.frame(xs), with(inla_latent_labels(P, ncol(modes)), paste0(variable, "[", element, "]"))))
    rownames(draw_frame) = NULL
  }
  list(theta = theta, theta_summary = theta_summary, latent = latent, latent_note = latent_note, log_evidence = log_evidence,
       mode = L$mode, design = design, draws = draw_frame, laplace = L, check = check_frame,
       check_theta_summary = check_theta_summary, check_log_evidence = check_log_evidence, check_latent = check_latent,
       joint = joint, simplified_passes = if (length(P$latent_shifts) > 0) P$simplified_passes else NULL)
}

# What INLA() is asked for: its arguments (frame: its environment; given: the names of those given in the
# call) with the section's settings, checked, and the recipe compiled (left in frame). described: what
# write_algorithm() writes out (the mode of the hyperparameters is found by Laplace(), which is described
# from its call)
inla_plan <- function(frame, given)
{
  reset_informs()
  if (is.character(frame$recipe))
    frame$recipe = compile(filenames = frame$recipe, constants = frame$constants)
  recipe = frame$recipe
  if (!identical(recipe$language, "ilike"))
    stop("INLA: a recipe in the ilike language is needed.", call. = FALSE)
  refuse_discrete_gaussian(recipe, "INLA")
  warn_flat_evidence(recipe, "INLA")
  prepared = if (length(recipe$algorithms) > 0) prepare_recipe(recipe, frame$algorithm, frame$constants, transform_allowed = TRUE) else
    list(recipe = recipe, constants = frame$constants, settings = list())
  apply_algorithm_settings("INLA", prepared$settings, given, frame)
  # (checked after the section's settings are read, so that either may be given there)
  # (C557, C560) theta's Hessian is made by differences (of the exact gradient
  # through the inner mode), which are asked for explicitly (owner: "Keep it required")
  if (!identical(frame$theta_derivatives, "differences"))
    stop("INLA: theta's Hessian needs derivatives of the integrated likelihood that are not available exactly (fourth derivatives): ",
         "give theta_derivatives = \"differences\" (central differences of its exact gradient).", call. = FALSE)
  if (!(frame$latent %in% c("auto", "simplified", "gaussian")))
    stop("INLA: latent is \"auto\", \"simplified\" or \"gaussian\".", call. = FALSE)
  variables = as.character(recipe$laplace$variables)
  if (length(variables) == 0)
    stop("INLA: the model has no hyperparameters (parameters other than the variable integrated out).", call. = FALSE)
  described = function()
  {
    start = if ("initial_values" %in% given) list(initial_values = frame$initial_values)
    c(list(name = "INLA", settings = prepared$settings, recipe = prepared$recipe, constants = prepared$constants,
           inner_calls = list(list(name = "Laplace", call = c(list(Laplace, recipe = recipe, draws = 0, transform = frame$transform, constants = frame$constants, seed = frame$seed,
                                                                   derivatives = frame$theta_derivatives),
                                                              if (!is.null(frame$algorithm)) list(algorithm = frame$algorithm), start)))),
      start, mget(c("algorithm", "design", "step", "cut", "f0", "draws", "latent", "elements", "check", "check_joint", "check_method", "check_moves", "check_rho",
                    "simplified_cutoff", "seed"), envir = frame))
  }
  list(prepared = prepared, variables = variables, described = described)
}

# (I4 (b)) the skew-normal SN(xi, omega, alpha) with mean m, sd s and skewness g
# (by the moments, as R-INLA fits the simplified Laplace marginals; |g| capped
# at 0.995, below the family's limit of 0.9953). Vectorised. Internal.
skew_normal_from_moments = function(m, s, g)
{
  g = pmin(pmax(g, -0.995), 0.995)
  r = (2*abs(g)/(4 - pi))^(1/3)
  delta = sign(g)*sqrt(pi/2)*r/sqrt(1 + r^2)
  omega = s/sqrt(1 - 2*delta^2/pi)
  list(xi = m - omega*delta*sqrt(2/pi), omega = omega, alpha = delta/sqrt(1 - delta^2))
}

# (I4 (b)) the skew-normal's cdf, Phi(z) - 2 T(z, alpha) with z = (v - xi)/omega,
# T Owen's function: T(h, a) = (1/2 pi) int_0^atan(a) exp(-h^2/(2 cos^2 t)) dt, a
# smooth bounded integrand, by 32-point Gauss-Legendre. Vectorised over xi,
# omega and alpha. Internal.
skew_normal_cdf = function(v, xi, omega, alpha)
{
  z = (v - xi)/omega
  nodes = gauss_legendre_32
  top = atan(alpha)
  t = outer(top/2, nodes$x + 1)
  owen = (top/2)*rowSums(sweep(exp(-(z^2)/(2*cos(t)^2)), 2, nodes$w, "*"))/(2*pi)
  pnorm(z) - 2*owen
}

# the 32 Gauss-Legendre nodes and weights on [-1, 1] (Golub and Welsch)
gauss_legendre_32 = local({
  k = 32
  i = seq_len(k - 1)
  J = matrix(0, k, k)
  J[cbind(i, i + 1)] = i/sqrt(4*i^2 - 1)
  J[cbind(i + 1, i)] = i/sqrt(4*i^2 - 1)
  e = eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2*e$vectors[1, ]^2)
})

# (B2) each latent element's variable and element number: for integrate [x, u]
# with laplace(…), the variables of the list in order; for one variable, its
# name and 1..n
inla_latent_labels = function(P, n)
{
  if (!is.null(P$latent_variables) && (length(P$latent_variables) == n))
    return(list(variable = as.character(P$latent_variables), element = as.integer(P$latent_elements)))
  list(variable = rep(as.character(P$latent), n), element = seq_len(n))
}

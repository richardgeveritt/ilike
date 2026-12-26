#' Zero-variance estimates of posterior expectations from an MCMC run.
#'
#' Replaces the plain average of f(theta) over a chain by the average of
#' f(theta) + a'z(theta), where z are control variates of expectation zero under
#' the posterior made from the gradient g of the log posterior (Mira, Solgi &
#' Imparato 2013; Baker, Fearnhead, Fox & Nemeth 2019, section 4). With
#' \code{degree = 1}, z = g; with \code{degree = 2}, also theta_j g_k +
#' theta_k g_j for j < k and theta_j g_j + 1. The coefficients a are fitted by
#' least squares over the chain's points. The estimate is unbiased whatever a
#' is (in the limit of a long chain); fitted, it can be far less variable:
#' degree 1 gives the mean of a Gaussian posterior exactly, degree 2 its second
#' moments.
#'
#' The gradients at the points are either computed exactly after the run
#' (\code{gradients = "exact"}, the default: one full gradient per stored point,
#' for any MCMC run; give the compiled model as \code{recipe}), or those a
#' Langevin move recorded during the run (\code{gradients = "stored"}: the move
#' given \code{zero_variance = true} records the point each step started from
#' and the gradient it used there, minibatch or control-variate estimates
#' included; free, and what stochastic gradient methods need for large data).
#' With stored gradients the points are those start points, and f is a function
#' of the move's variable only. When the move has a transform (\code{transform =
#' [log(s)]}, say), the control variates are made on the move's scale, where
#' the chain samples and the target's tails vanish, from the gradient it used
#' there, while f is evaluated at the variable itself.
#'
#' @param results_directory The folder in which the results of an MCMC run are stored.
#' @param f (optional) A function of a point (a named list of the parameters' values) returning a number or a numeric vector (default: every element of the variables used).
#' @param degree (optional) 1 or 2, the degree of the polynomial behind the control variates (default 1).
#' @param gradients (optional) "exact" (default) or "stored".
#' @param recipe (with exact gradients) The compiled model (the output of \code{\link{compile}}) the run used.
#' @param variables (optional) The variables whose gradients make the control variates (default: every parameter, with exact gradients; the recorded variable, with stored ones).
#' @param burn_in (optional) The number of stored iterations of each chain to leave out (default 0).
#' @param sampler (optional) "mcmc" (default), or "smc" for the final generation of an SMC run: its particles with their weights, the coefficients fitted by weighted least squares, the estimates and variances weighted (exact gradients only).
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of the one to use.
#' @return A data frame with one row per element of f's value: Element, Mean (the plain average, weighted for SMC), ZeroVariance (the zero-variance estimate) and Reduction (the residual variance of the corrected values over that of the plain ones); for SMC also ESS, the generation's effective sample size.
#' @export
zero_variance = function(results_directory, f = NULL, degree = 1, gradients = "exact", recipe = NULL,
                         variables = NULL, burn_in = 0, sampler = "mcmc", algorithm = NULL)
{
  if (!(sampler %in% c("mcmc", "smc")))
    stop("zero_variance: sampler is \"mcmc\" or \"smc\".")
  if ((sampler == "smc") && (gradients != "exact"))
    stop("zero_variance: an SMC run has no stored gradients; use gradients = \"exact\".")
  w = NULL
  if (!(degree %in% c(1, 2)))
    stop("zero_variance: degree is 1 or 2.")
  if (!(gradients %in% c("exact", "stored")))
    stop("zero_variance: gradients is \"exact\" or \"stored\".")
  if (gradients == "exact")
  {
    if (is.null(recipe))
      stop("zero_variance: with exact gradients, give the compiled model as recipe (the output of compile()).")
    if (sampler == "smc")
    {
      # (L1) the final generation: its particles as the points, with their weights
      output = load_smc_output(results_directory)
      output = output[output$Target == max(output$Target), ]
      output = output[output$Iteration == max(output$Iteration), ]
      output$Chain = output$Particle
      output$Iteration = 1
      burn_in = 0
    }
    else
      output = load_mcmc_output(results_directory)
    if (is.null(variables))
      variables = unique(output$ParameterName)
    unknown = setdiff(variables, unique(output$ParameterName))
    if (length(unknown) > 0)
      stop("zero_variance: unknown variables: ", paste(unknown, collapse = ", "), ".")
    keys = paste(output$Chain, output$Iteration)
    order_of_points = unique(keys)
    rows = split(seq_len(nrow(output)), factor(keys, levels = order_of_points))
    point_of = function(r) {
      sub = output[r, ]
      parameters = list()
      for (name in unique(sub$ParameterName))
      {
        values = sub[sub$ParameterName == name, ]
        parameters[[name]] = values$Value[order(values$Dimension)]
      }
      parameters
    }
    points = lapply(rows, point_of)
    first = sapply(rows, function(r) output$Iteration[r[1]])
    keep = first > burn_in
    points = points[keep]
    if (sampler == "smc")
    {
      lw = sapply(rows[keep], function(r) output$LogWeight[r[1]])
      w = exp(lw - max(lw))
      w = w/sum(w)
    }
    prepared = prepare_recipe(recipe, algorithm, list())
    G = do_gradients_at_stored_points(prepared$recipe, prepared$constants, unname(points), variables, 1)
    theta = t(sapply(points, function(p) unlist(p[variables], use.names = FALSE)))
    if (length(variables) == 1 && length(points[[1]][[variables]]) == 1)
      theta = matrix(theta, ncol = 1)
    x = theta
    element_names = unlist(lapply(variables, function(v) if (length(points[[1]][[v]]) == 1) v else paste0(v, "[", seq_along(points[[1]][[v]]), "]")))
  }
  else
  {
    h5_path = file.path(results_directory, "ilike_smc", "output.h5")
    if (!file.exists(h5_path))
      stop(paste("HDF5 output file not found:", h5_path))
    h5f = hdf5r::H5File$new(h5_path, mode = "r")
    on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
    # (C597) records on a transformed scale are tgradient_<v>: (x, z, g), the
    # control variates made on z (where the chain samples, and the tails
    # vanish), f evaluated at the model-scale point x
    attributes = hdf5r::h5attr_names(h5f)
    plain = if ("gradient_variables" %in% attributes) h5f$attr_open("gradient_variables")$read() else character(0)
    transformed = if ("tgradient_variables" %in% attributes) h5f$attr_open("tgradient_variables")$read() else character(0)
    recorded = c(plain, transformed)
    if (length(recorded) == 0)
      stop("zero_variance: the output holds no stored gradients (give the langevin or adaptive_langevin move zero_variance = true).")
    if (is.null(variables))
      variables = recorded[1]
    if ((length(variables) != 1) || !(variables %in% recorded))
      stop("zero_variance: with stored gradients, variables is one recorded variable (recorded: ", paste(recorded, collapse = ", "), ").")
    on_transformed = variables %in% transformed
    targets = sort(as.integer(names(h5f[["iteration"]])))
    raw = h5f[[paste0("iteration/", max(targets), if (on_transformed) "/tgradient_" else "/gradient_", variables)]]$read()
    values = if (is.matrix(raw)) t(raw) else matrix(raw, nrow = 1)
    values = values[values[, 2] > burn_in, , drop = FALSE]
    if (on_transformed)
    {
      # (chain, iteration, d_x, x, z, g)
      dx = values[1, 3]
      d = (ncol(values) - 3 - dx)/2
      x = values[, 3 + seq_len(dx), drop = FALSE]
      theta = values[, 3 + dx + seq_len(d), drop = FALSE]
      G = values[, 3 + dx + d + seq_len(d), drop = FALSE]
    }
    else
    {
      d = (ncol(values) - 2)/2
      theta = values[, 2 + seq_len(d), drop = FALSE]
      G = values[, 2 + d + seq_len(d), drop = FALSE]
      x = theta
      dx = d
    }
    points = lapply(seq_len(nrow(x)), function(i) stats::setNames(list(x[i, ]), variables))
    element_names = if (dx == 1) variables else paste0(variables, "[", seq_len(dx), "]")
  }
  if (nrow(G) < 3)
    stop("zero_variance: too few points.")
  # the control variates
  Z = G
  if (degree == 2)
  {
    p = ncol(theta)
    extra = list()
    for (j in seq_len(p))
      for (k in j:p)
        extra[[length(extra) + 1]] = if (j == k) theta[, j]*G[, j] + 1 else theta[, j]*G[, k] + theta[, k]*G[, j]
    Z = cbind(Z, do.call(cbind, extra))
  }
  # f at the points
  if (is.null(f))
  {
    Fv = x
    f_names = element_names
  }
  else
  {
    values = lapply(points, function(p) as.numeric(f(p)))
    Fv = do.call(rbind, values)
    first_value = f(points[[1]])
    f_names = if (!is.null(names(first_value))) names(first_value) else paste0("f", seq_len(ncol(Fv)))
  }
  # least squares of each f on the control variates (with an intercept): the
  # corrected values f - Z beta, Z having expectation zero under the posterior;
  # (L1) for SMC weighted by the particles' normalised weights w
  if (is.null(w))
    w = rep(1/nrow(Z), nrow(Z))
  weighted_mean = function(a) sum(w*a)
  weighted_var = function(a) sum(w*(a - weighted_mean(a))^2)
  Zc = sweep(Z, 2, apply(Z, 2, weighted_mean))
  root = sqrt(w)
  out = data.frame(Element = f_names, Mean = NA_real_, ZeroVariance = NA_real_, Reduction = NA_real_)
  for (k in seq_len(ncol(Fv)))
  {
    y = Fv[, k]
    beta = qr.coef(qr(root*Zc), root*(y - weighted_mean(y)))
    beta[is.na(beta)] = 0
    corrected = y - as.vector(Z %*% beta)
    out$Mean[k] = weighted_mean(y)
    out$ZeroVariance[k] = weighted_mean(corrected)
    out$Reduction[k] = if (weighted_var(y) > 0) weighted_var(corrected)/weighted_var(y) else NA_real_
  }
  if (sampler == "smc")
    out$ESS = 1/sum(w^2)
  out
}

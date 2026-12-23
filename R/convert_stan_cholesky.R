# Cholesky factors in Stan programs (C2940).
#
# A parameter cholesky_factor_corr[K] L is written as its correlation matrix
# R = L L', L_corr ~ lkj(eta, K): Stan's lkj_corr_cholesky(eta) is the
# distribution of L when R has lkj(eta), so the model is the same in other
# coordinates.
#
# Any factor L of a matrix S that is read by its elements is a node, defined by
# the elements before it (a series, computed once in an evaluation):
#   L[i, i] = sqrt(S[i, i] - sum_k<i L[i, k]^2)
#   L[i, j] = (S[i, j] - sum_k<j L[i, k] L[j, k]) / L[j, j], i > j
# tr$covariance holds S for each known factor, by its name; its node is added at
# the end, if something reads it (stan_emit_factors).

stan_call_node <- function(name, ...) list(kind = "call", name = name, arguments = list(...))
stan_name_node <- function(name) list(kind = "name", name = name)

# a new name for a variable of the file
stan_fresh_name <- function(tr, name)
{
  while (!is.null(tr$declarations[[name]]) || !is.null(tr$locals[[name]]) || name %in% tr$indices) name = paste0(name, "_")
  name
}

# the parameter L: its correlation matrix is the parameter, and L a node
stan_declare_factor <- function(tr, st)
{
  if (length(st$array_dims) > 0) stop("convert_stan_model: ", st$name, " is an array of Cholesky factors, which cannot be translated.")
  K = stan_value(tr, st$sizes[[1]])
  if (is.null(K)) stop("convert_stan_model: the size of ", st$name, " must be known from the data.")
  R = stan_fresh_name(tr, paste0(st$name, "_corr"))
  tr$declarations[[R]] = utils::modifyList(st, list(name = R, type = "corr_matrix", role = "parameter"))
  stan_declare_node(tr, st$name, c(K, K))
  tr$covariance[[st$name]] = stan_name_node(R)
  tr$correlation[[st$name]] = R
}

# a matrix that is a node of the file
stan_declare_node <- function(tr, name, dims)
{
  tr$declarations[[name]] = list(kind = "declare", name = name, type = "matrix", sizes = lapply(dims, stan_number_node), array_dims = list(), role = "node")
  tr$assigned = c(tr$assigned, name)
}

# the matrix S = L L' of an expression that is a Cholesky factor, or NULL
stan_covariance_of <- function(tr, L)
{
  if (L$kind == "name") return(tr$covariance[[L$name]])
  if (L$kind != "call") return(NULL)
  if (L$name == "cholesky_decompose" && length(L$arguments) == 1) return(L$arguments[[1]])
  if (L$name == "diag_pre_multiply" && length(L$arguments) == 2)
  {
    S = stan_covariance_of(tr, L$arguments[[2]])
    if (!is.null(S)) return(stan_call_node("quad_form_diag", S, L$arguments[[1]]))
  }
  NULL
}

# cholesky_decompose(S) as the name of a node (S as it is now: a scratch
# variable may change later)
stan_factor_node <- function(tr, S, name = NULL)
{
  S = stan_expand(tr, S)
  shape = stan_shape_of(tr, S)
  if (is.null(shape) || length(shape$n) != 2 || shape$n[1] != shape$n[2])
    stop("convert_stan_model: the Cholesky factor of a matrix that is not known by its elements cannot be translated.")
  if (is.null(name)) name = stan_fresh_name(tr, paste0("chol", length(tr$covariance) + 1))
  stan_declare_node(tr, name, shape$n)
  tr$covariance[[name]] = S
  stan_name_node(name)
}

stan_reads_name <- function(tr, name) any(grepl(paste0("(^|[^A-Za-z0-9_])", name, "($|[^A-Za-z0-9_])"), tr$statements))

# the nodes of the factors that are read, after the statements that read them
stan_emit_factors <- function(tr)
{
  tr$depth = 1
  tr$indices = character(0)
  done = character(0)
  repeat
  {
    # (the node of one may read another)
    name = Filter(function(L) !(L %in% done) && stan_reads_name(tr, L), names(tr$covariance))
    if (length(name) == 0) break
    name = name[1]
    if (length(done) == 0) stan_line(tr, "// Cholesky factors, each element from those before it")
    done = c(done, name)
    S = tr$covariance[[name]]
    n = stan_shape_of(tr, S)$n[1]
    if (S$kind != "name")
    {
      # (its elements are read many times)
      of = stan_fresh_name(tr, paste0(name, "_cov"))
      stan_declare_node(tr, of, c(n, n))
      at = c(stan_new_index(tr), stan_new_index(tr))
      stan_line(tr, paste0("for (", at[1], " in 1:", n, ") for (", at[2], " in 1:", n, ") ", of, "[", at[1], ", ", at[2], "] <- ", stan_element(tr, S, at)))
      S = stan_name_node(of)
    }
    i = stan_new_index(tr); j = stan_new_index(tr); k = stan_new_index(tr)
    L = function(a, b) paste0(name, "[", a, ", ", b, "]")
    s = function(a, b) paste0(S$name, "[", a, ", ", b, "]")
    stan_line(tr, paste0("for (", i, " in 1:", n, ") for (", j, " in 1:", n, ") ", L(i, j), " <- ifelse(", j, " > ", i, ", 0, ifelse(", i, " == ", j, ", sqrt(", s(i, i),
                         " - sum(", k, " in 1:(", i, " - 1), ", L(i, k), "^2)), (", s(i, j), " - sum(", k, " in 1:(", j, " - 1), ", L(i, k), " * ", L(j, k), ")) / ", L(j, j), "))"))
  }
}

# Stan's flat prior on L (no statement for it), given that its correlations have
# lkj(1): lkj_corr_cholesky(L | 1) is prod_k L[k, k]^(K - k), and is taken out
stan_flat_factor <- function(tr, name)
{
  K = stan_value(tr, tr$declarations[[name]]$sizes[[1]])
  if (K < 3) return(character(0)) # (the powers are 0: |dR/dL| is that of k = 2, ..., K - 1)
  k = stan_new_index(tr)
  paste0("  factor flat_", name, " += -sum(", k, " in 2:", K - 1, ", (", K, " - ", k, ") * log(", name, "[", k, ", ", k, "]))")
}

# the density of multi_normal(mu, S) as a term, for a point that is not a
# parameter or data with a distribution of its own (an expression, a transformed
# variable): with S = L L' and L r = y - mu, it is -(K log(2 pi) + r'r)/2 - sum_k log L[k, k].
# r is a node, each element from those before it
stan_multi_normal_term <- function(tr, y, mu, L = NULL, S = NULL)
{
  if (length(tr$loops) > 1) stop("convert_stan_model: a multivariate normal density as a term inside two loops cannot be translated.")
  if (!is.null(S)) L = stan_factor_node(tr, S)
  else
  {
    shape = stan_shape_of(tr, L)
    if (is.null(shape) || length(shape$n) != 2) stop("convert_stan_model: this Cholesky factor of a multivariate normal density cannot be translated.")
  }
  if (length(tr$indices) > 0 && any(stan_reads(if (is.null(S)) L else tr$covariance[[L$name]]) %in% tr$indices) && !is.null(S))
    stop("convert_stan_model: a multivariate normal density whose covariance matrix changes within a loop cannot be translated.")
  y = stan_expand(tr, y); mu = stan_expand(tr, mu)
  K = stan_shape_of(tr, L)$n[1]
  shape = stan_shape_of(tr, y)
  if (is.null(shape) || !(length(shape$n) %in% 1:2) || shape$n[length(shape$n)] != K)
    stop("convert_stan_model: the point of a multivariate normal density must be a vector, or an array of vectors, of known size.")
  loop = NULL
  if (length(shape$n) == 2)
  {
    if (length(tr$loops) > 0) stop("convert_stan_model: a multivariate normal density of an array of vectors inside a loop cannot be translated.")
    loop = list(index = stan_new_index(tr), to = shape$n[1])
  }
  else if (length(tr$loops) == 1)
  {
    # (the node for all the values up to the loop's last: those not read are not computed)
    to = stan_known(tr, tr$loops[[1]]$to)
    if (is.null(to)) stop("convert_stan_model: a multivariate normal density in a loop whose end is not known from the data cannot be translated.")
    loop = list(index = tr$loops[[1]]$variable, to = to)
  }
  row = length(shape$n) == 2
  r = stan_fresh_name(tr, paste0("residual", length(tr$residuals) + 1))
  stan_declare_node(tr, r, c(if (!is.null(loop)) loop$to, K))
  tr$residuals = c(tr$residuals, r)
  k = stan_new_index(tr); j = stan_new_index(tr); m = stan_new_index(tr)
  at = function(b) paste0(r, "[", if (!is.null(loop)) paste0(loop$index, ", "), b, "]")
  centre = { s = stan_shape_of(tr, mu); if (is.null(s)) stop("convert_stan_model: the mean of a multivariate normal density cannot be translated.")
             stan_element(tr, mu, if (length(s$n) == 2) c(loop$index, k) else k) }
  # (at the top level, its loops to numbers: added after the block)
  tr$later = c(tr$later, paste0("  ", if (!is.null(loop)) paste0("for (", loop$index, " in 1:", loop$to, ") "), "for (", k, " in 1:", K, ") ", at(k), " <- ((",
    stan_element(tr, y, if (row) c(loop$index, k) else k), ") - (", centre, ") - sum(", j, " in 1:(", k, " - 1), ", condition_operand(stan_element(tr, L, c(k, j))), " * ", at(j), ")) / ",
    condition_operand(stan_element(tr, L, c(k, k)))))
  tr$factor_count = tr$factor_count + 1
  text = paste0(stan_number_text(-K*log(2*pi)/2), " - sum(", m, " in 1:", K, ", log(", stan_element(tr, L, c(m, m)), ") + 0.5 * ", at(m), "^2)")
  if (length(tr$conditions) > 0) text = paste0("ifelse(", stan_condition(tr, Reduce(stan_and, tr$conditions)), ", ", text, ", 0)")
  stan_line(tr, paste0(if (row) paste0("for (", loop$index, " in 1:", loop$to, ") "), "factor target", tr$factor_count, " += ", text))
}

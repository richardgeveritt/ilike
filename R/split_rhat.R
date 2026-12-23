# Whether the chains of an MCMC run agree: used by MCMC(check_chains = TRUE) and
# by MFDS() on hierarchical models.

# The rank-normalised split R-hat of one parameter (Vehtari, Gelman, Simpson,
# Carpenter and Burkner 2021): near 1 when the chains agree. The larger of
# those of the values and of their distances from the median (chains with the
# same centre but different spreads). From the second half of each chain, as
# the first may be warm-up, cut in two so that a chain still drifting shows.
# NA when a chain has under 40 values, or no value ever changes.
split_rhat = function(x, chain)
{
  pieces = lapply(split(x, chain), function(v) {
    half = length(v) %/% 4
    v = utils::tail(v, 2*half)
    cbind(v[seq_len(half)], v[half + seq_len(half)])
  })
  n = min(vapply(pieces, nrow, 1L))
  if (n < 10)
    return(NA_real_)
  z = do.call(cbind, lapply(pieces, function(p) p[seq_len(n), , drop = FALSE]))
  if (!all(is.finite(z)) || all(z == z[1]))
    return(NA_real_)
  one = function(z) {
    r = matrix(stats::qnorm((rank(z) - 0.375)/(length(z) + 0.25)), nrow(z))
    within = mean(apply(r, 2, stats::var))
    between = stats::var(colMeans(r))
    if (within == 0) (if (between == 0) 1 else Inf) else sqrt((n - 1)/n + between/within)
  }
  max(one(z), one(abs(z - stats::median(z))))
}

# The R-hat of every parameter's every element in a results folder, named as
# mu or beta[2], with a warning when any is above 1.05 (MCMC(check_chains = TRUE))
check_mcmc_chains = function(results_directory)
{
  output = load_mcmc_output(results_directory)
  name = as.character(output$ParameterName)
  sizes = tapply(output$Dimension, name, max)
  label = ifelse(sizes[name] == 1, name, paste0(name, "[", output$Dimension, "]"))
  rows = split(seq_along(label), factor(label, unique(label)))
  rhat = vapply(rows, function(r) split_rhat(output$Value[r], output$Chain[r]), 1)
  one = length(unique(output$Chain)) == 1
  if (all(is.na(rhat)))
    warning("MCMC: check_chains could not compare the chains: it needs at least 40 stored iterations of each, and values that change.", call. = FALSE)
  else if (any(rhat > 1.05, na.rm = TRUE))
    warning("MCMC: ", if (one) "the chain is still drifting" else "the chains disagree", " (R-hat is ", signif(max(rhat, na.rm = TRUE), 3), " for ", names(rhat)[which.max(rhat)],
            if (length(rhat) > 1) paste0(", and above 1.05 for ", sum(rhat > 1.05, na.rm = TRUE), " of ", length(rhat), " values"),
            "; it should be below 1.05), so the results may be wrong. Run for longer (termination), or use moves that mix better.", call. = FALSE)
  rhat
}

log_likelihood = function(B, X, Y)
{
  stopifnot(identical(dim(B), c(2L, 3L)))
  sum(dnorm(Y, X %*% B, 0.8, log = TRUE))
}

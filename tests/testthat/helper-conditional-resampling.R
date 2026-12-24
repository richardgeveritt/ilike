# conditional resampling as write_algorithm() describes it, for the tests that simulate the text in R

smallest = function(W, points) pmin(findInterval(points, cumsum(W), left.open = TRUE) + 1, length(W))
# A_1 = 1 and the others given that, by each scheme
conditional_ancestors = function(W, scheme)
{
  P = length(W)
  if (scheme == "multinomial")
    return(c(1, sample.int(P, P - 1, TRUE, W)))
  c = P * W[1]
  b = floor(c)
  r = c - b
  if (scheme == "residual")
  {
    fixed = rep(seq_len(P), floor(P * W))
    of_the_fixed = runif(1) < b / c
    drawn = P - length(fixed) - !of_the_fixed
    rest = if (of_the_fixed) fixed[-match(1, fixed)] else fixed
    return(c(1, rest, if (drawn > 0) sample.int(P, drawn, TRUE, P * W - floor(P * W))))
  }
  V = if (c <= 1) runif(1, 0, c) else if (runif(1) < r * (b + 1) / c) runif(1, 0, r) else runif(1, r, 1)
  U = if (scheme == "systematic") rep(V, P) else replace(runif(P), if (c <= 1) 1 else b + 1, V)
  A = smallest(W, (seq_len(P) - 1 + U) / P)
  first = sample.int(max(1, sum(A == 1)), 1)
  c(A[first:P], A[seq_len(first - 1)])
}

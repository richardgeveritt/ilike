# conditional resampling as write_algorithm() describes it, for the tests that simulate the text in R

smallest = function(W, points) pmin(findInterval(points, cumsum(W), left.open = TRUE) + 1, length(W))
# A_1 = 1 and the others given that, by each scheme
conditional_ancestors = function(W, scheme)
{
  P = length(W)
  if (scheme == "multinomial")
    return(c(1, sample.int(P, P - 1, TRUE, W)))
  if (scheme == "stratified")
  {
    # on the particles in a random order: the ordinary scheme, given that the first particle has a copy that is put first
    # (by rejection, each draw kept in proportion to its number of copies)
    order = sample.int(P)
    repeat
    {
      A = order[smallest(W[order], (seq_len(P) - 1 + runif(P)) / P)]
      if (runif(1) < sum(A == 1) / P)
        break
    }
    at = which(A == 1)
    first = at[sample.int(length(at), 1)]
    return(A[(seq_len(P) + first - 2) %% P + 1])
  }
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
  A = smallest(W, (seq_len(P) - 1 + V) / P)
  first = sample.int(max(1, sum(A == 1)), 1)
  c(A[first:P], A[seq_len(first - 1)])
}

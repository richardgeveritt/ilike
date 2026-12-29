# evaluate_vector

**Shows.** A vector crosses in with its elements in order (the prior and the regressors treat the two differently, so swapped elements change both values). It needs nothing the runner does not have, apart from `factors` in the second run.

**Reference.** b = (0.4, -1.3), S = [[1, 0.3], [0.3, 2]], m = (0.5, -0.5):
prior = -log(2 pi) - log(det S)/2 - (b - m)' S^-1 (b - m)/2; likelihood = `sum(dnorm(y, X %*% b, 0.7, log = TRUE))`.

**Tolerance.** 1e-8: no Monte Carlo error.

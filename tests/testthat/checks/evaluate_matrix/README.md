# evaluate_matrix

**Shows.** A matrix that is not square crosses in by columns. This is the check for a front end that hands over a matrix stored by rows.

**Reference.** s = 0.8 and B = [[0.3, -0.6, 1.2], [0.9, 0.1, -0.4]]:
`dgamma(0.8, 2, 1, log = TRUE) + sum(dnorm(B, 0, 2, log = TRUE)) + sum(dnorm(Y, X %*% B, 0.8, log = TRUE))`.
The same six numbers read by rows give -28.80848, far from -51.54801, so the mistake cannot pass.

**Tolerance.** 1e-8: no Monte Carlo error.

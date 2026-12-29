# gradient_matrix

**Shows.** A gradient that is not square coming out in the shape of its variable; and gradients at several points, one row for each (3 points of 6 numbers: again not square).

**Reference.** At s = 0.8, with B as in `evaluate_matrix`: X'(Y - X B)/s^2 - B/2^2 in B, and 1/s - 1 - 12/s + RSS/s^3 in s, where RSS is the sum of the squares of Y - X B. The last run is of the likelihood alone (the request leaves the priors out unless told otherwise), so it has no term -B/4. The formulas were compared with central differences of the log density (largest difference 2e-6, the error of the differences).

**Tolerance.** 1e-8: no Monte Carlo error.

# mcmc_gradient_move

**Shows.** A move that uses gradients, and the table of the moves' diagnostics.

**Reference.** Posterior covariance C = (S^-1 + X'X/0.49)^-1 and mean C (S^-1 m + X'y/0.49).

**Tolerance.** 4,000 iterations of an efficient sampler. Allowing for twice the variance of independent draws, the standard error is sqrt(2 * 0.1/4000) = 0.007 for a mean and 0.1 sqrt(2 * 2/4000) = 0.003 for a variance; the tolerances are at least four of them. Measured over 20 seeds: 0.005 for the means and 0.0026 for the variances.

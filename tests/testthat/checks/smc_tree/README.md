# smc_tree

**Shows.** The form of `SMC` that has its own function in the core.

**Reference.** Integrating the means out, y is normal with mean 0 and covariance 9 + 1 (same group) + 1 (same observation). The posterior means are the covariances of mu0 and mu[j] with y, times the inverse of that matrix, times y.

**Tolerance.** 2,000 particles at each node. The posterior standard deviations are 0.69 (mu0) and about 0.63 (mu[j]). Allowing for twice the variance of independent draws: 0.69 sqrt(2/2000) = 0.022 for a mean, and about 0.035 for the log evidence (four nodes). The tolerances are four of these. Measured over 20 seeds: 0.016 for the means and 0.06 for the log evidence, so the latter's tolerance is only 2.6 standard deviations.

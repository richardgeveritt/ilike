# laplace

**Shows.** An entry that returns a list (a number, a matrix, a list in the list) and also writes draws.

**Reference.** The posterior is normal, so the approximation is exact: its mode, its covariance and the evidence are those of `mcmc_gradient_move` and `smc_with_mcmc`.

**Tolerance.** 1e-6 for the values: the search stops at a gradient of 1e-8. 10,000 independent draws give a mean a standard error of 0.0032; the tolerance is more than four of them.

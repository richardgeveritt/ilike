# smc_marginal

**Shows.** The entry `SMC_marginal`, whose section has a `kernel` in place of moves.

**Reference.** As in `smc_with_mcmc`.

**Tolerance.** 2,000 particles. Each step estimates the evidence afresh, so the error is that of one step: about 1/sqrt(2000) = 0.022 to 0.03. A mean has a standard error of about 0.32/sqrt(1000) = 0.01. The tolerances are four of these. Measured over 20 seeds: 0.016 for the log evidence and 0.007 for the means.

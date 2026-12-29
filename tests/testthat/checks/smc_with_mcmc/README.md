# smc_with_mcmc

**Shows.** Weighted particles over several targets. In the second run the table's size is known: the sequence [0, 0.02, 0.08, 0.25, 0.5, 1] has five targets after its start, each with 500 particles of 2 numbers. (The scalar model of `log_density_prior` has the other forms of sequence.)

**Reference.** The evidence: y is normal with mean X m and covariance X S X' + 0.49 I. The posterior: as in `mcmc_gradient_move`.

**Tolerance.** The method simulated 20 times in Python with 400 particles and ten steps gave standard deviations of 0.052 (log evidence) and 0.013 (a mean): 0.017 and 0.004 with 4,000, and 0.05 with 500. The tolerances are four or more of these. Measured over 20 seeds: 0.026 for the log evidence of the first run (the tolerance is 2.6 of these) and 0.093 for that of the short run (2.7).

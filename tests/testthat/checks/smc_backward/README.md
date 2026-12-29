# smc_backward

**Shows.** The entry `SMC`, which reads `weighting` in the section to choose the method.

**Reference.** As in `smc_with_mcmc`.

**Tolerance.** 10,000 particles. The method simulated 20 times in Python with 500 particles, ten steps and steps of 0.35 posterior standard deviations gave a log evidence with standard deviation 0.18, so 0.04 with 10,000. ilike chooses its own sequence, so this is a guide only; the tolerance is five of them. Measured over 20 seeds: 0.039 for the log evidence and 0.007 for the means.

# mfds_groups

**Shows.** The hierarchical form of `MFDS`, which has seven functions of its own in the core and writes chains, not ensembles.

**Reference.** Integrating theta out, y[k] is N(mu, 0.7^2 + 1), so mu is normal with precision 1/4 + 6/1.49. The mean of theta[k] is y[k] w + (1 - w) E(mu), with w = 0.49/1.49.

**Tolerance.** An existing test of the method holds the mean to 0.2 posterior standard deviations and the standard deviation to 12 per cent; the tolerances are the same (0.2 * 0.48 for mu, 0.2 * 0.66 for theta[4], and 0.06 for the variance of mu). This is a bound found by running, not a derived error. Measured over 20 seeds: 0.015 for the mean of mu, 0.006 for its variance and 0.023 for theta[4].

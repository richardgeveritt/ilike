# mcmc_burn_in_and_thinning

**Shows.** Settings of a run taken from the file's section (2 chains, burn-in 100, thinning 5), chains with no starting values, and the two settings read back from the results folder.

**Reference.** 1,100 iterations, less 100, one in 5: 200 stored for each of 2 chains, so 400 rows. The mean is the exact posterior mean.

**Tolerance.** One in 5 of a chain that needs about 6 iterations for an independent draw: about 400/1.6 = 250 independent draws, so a standard error of 0.442/sqrt(250) = 0.028. The tolerance is four of them. The number of rows and the settings are exact.

# unbiased_mcmc

**Shows.** Coupled chains and their table of weighted states, some with negative weights.

**Reference.** The exact posterior mean. The weights of a pair sum to 1, so the weighted mean over the table is the average over the pairs, which is the unbiased estimate.

**Tolerance.** 200 pairs, each averaging 181 iterations of a chain that needs about 6 for an independent draw: 0.442 sqrt(6/181/200) = 0.0057, a little more with the bias correction. The tolerance is about five of these. The number of rows depends on when the pairs meet, so it is not given.

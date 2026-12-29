# particle_filter_inside_mcmc

**Shows.** The reader's hardest case: the particles of the filter run at each iteration, read with their outer points.

**Reference.** The likelihood of a is the Kalman filter's (`evaluate_imported_model`), so the posterior on (0, 1) is found by Simpson's rule with 400 intervals. The mean of the last state is the filter's mean at a, averaged over that posterior. Each of the 2,000 iterations stores its filter's 100 final particles. The filter run at the starting point is stored too, as an outer target of its own (`ExternalTarget` 1; the chain is 2), so the table has 2,001 times 100 rows, and `mean` is over the last outer target only: the starting filter's weights also sum to 1, so with it the mean would be half the starting point's.

**Tolerance.** The posterior standard deviation of a is 0.28. Allowing for 8 iterations to each independent draw (a wide random walk on (0, 1), with a noisy likelihood), the standard errors are 0.28 sqrt(8/2000) = 0.018 for the mean and 0.005 for the variance. The tolerances are about four of these. The state's mean varies little with a: over 20 seeds its standard deviation is 0.0026, and its tolerance is about six of these.

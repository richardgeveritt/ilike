# importance_sampling_cpp

**Shows.** A model with a `cpp` section compiles from the front end, and a constant given at the run reaches the C++ function.

**Reference.** The model of `importance_sampling`, with standard deviation 1 and then 2: y has covariance sd^2 I + 9, and the posterior mean is (sum(y)/sd^2)/(5/sd^2 + 1/9).

**Tolerance.** With sd = 1 as in `importance_sampling`. With sd = 2 the relative variance of the weights is 1.63 (numerical integration), so the standard errors are 0.009 for the log evidence and 0.86/sqrt(20000/2.63) = 0.010 for the mean. The tolerances are five of these.

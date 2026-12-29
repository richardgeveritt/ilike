# evaluate_imported_model

**Shows.** A file that imports another is found and compiled, the outer model's parameter reaches the inner one, and constants for the imported file cross as a list inside the list.

**Reference.** The Kalman recursions for x[1] ~ N(0, 1), x[t] = a x[t-1] + N(0, q), y[t] = x[t] + N(0, 1), at a = 0.7, with q = 0.5 and 0.8. The prior of a is uniform on (0, 1), whose log density is 0. The recursions were compared with the joint normal density of all the observations, on the model of `kalman_filter`.

**Tolerance.** 1e-8: no Monte Carlo error.

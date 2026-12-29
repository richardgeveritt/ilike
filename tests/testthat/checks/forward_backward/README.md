# forward_backward

**Shows.** An evaluation that returns a named list: a number, two matrices of 4 times by 3 states, and a vector. The transition matrix is not symmetric, so one read by columns gives other numbers.

**Reference.** All 3^4 = 81 paths are written out; each has the probability of the path times the densities of the observations. The sum is the likelihood, the share of the paths with x[t] = k is the smoothing, the same with the data cut at t is the filtering, and the largest term is the most probable path (values from 1).

**Tolerance.** 1e-8: no Monte Carlo error.

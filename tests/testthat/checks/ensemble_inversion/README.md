# ensemble_inversion

**Shows.** The entry `IENKI`, with a measurement matrix of 3 rows and 2 columns written in the file.

**Reference.** The model is linear with normal noise, so the method tends to the exact posterior: covariance C = (S^-1 + H'R^-1 H)^-1, mean C H'R^-1 y.

**Tolerance.** The method simulated 30 times in Python with 500 members gave a mean with standard deviation 0.034, so 0.0075 with 10,000; the variance has about 0.26 sqrt(2/10000) = 0.004. The tolerances are more than four of these. Measured over 20 seeds: 0.006 for the means, 0.003 for the variance and 0.009 for the log evidence.

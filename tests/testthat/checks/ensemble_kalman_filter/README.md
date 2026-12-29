# ensemble_kalman_filter

**Shows.** Output without weights: the table of an ensemble has no columns for weights and ancestors.

**Reference.** The Kalman filter. For a linear model with normal noise the ensemble filter tends to it as the ensemble grows.

**Tolerance.** Simulated 30 times in Python with 500 members: standard deviations of 0.062 (log evidence) and 0.027 (a mean); with 5,000 members 0.020 and 0.0087. The bias, of order 1/5000, is much smaller. The tolerances are four or more of these.

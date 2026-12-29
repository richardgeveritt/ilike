# particle_filter

**Shows.** The particle filter, whose targets are the times.

**Reference.** The Kalman filter's evidence and its mean at the last time (`kalman_filter`).

**Tolerance.** The same filter simulated 40 times in Python with 500 particles gave standard deviations of 0.096 (log evidence), 0.029 and 0.022 (means); with 5,000 they are 0.030, 0.009 and 0.007. The tolerances are at least four of these.

# simulate_forecast

**Shows.** The forecast request: the row asked for is counted from 1, the data reach the function as a matrix, and the draws come back with one row for each (4 by 2).

**Reference.** The forecast has no noise: (phi y[t-1, 1] + t, phi y[t-1, 2]). At phi = 0.5 and t = 3, row 2 of y is (0.9, -1.2), so each draw is (0.45 + 3, -0.6). A time counted from 0 gives another first number.

**Tolerance.** 1e-12.

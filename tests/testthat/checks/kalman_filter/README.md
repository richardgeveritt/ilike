# kalman_filter

**Shows.** An entry with no seed and no draws, whose table is exact. This is the sharpest test of reading a table: columns in the wrong place fail to eight digits. The measurement matrix is 3 by 2 and the data 5 by 3.

**Reference.** The evidence is the log density of all 15 measurements under their joint normal distribution. It was computed in two ways, from that distribution and from the Kalman recursions, and they agree to 13 digits. The means and standard deviations are those of the recursions.

**Tolerance.** 1e-8.

# importance_sampling

**Shows.** The simplest weighted output: a mean that forgets the weights is 0, not 0.88.

**Reference.** y is normal with mean 0 and covariance I + 9 (every entry of the second part is 9); the posterior is N(0.88043, 0.19565).

**Tolerance.** The relative variance of the weights, by numerical integration, is 4.04. With 20,000 points the log evidence has standard error sqrt(4.04/20000) = 0.014, and the sample is worth 20000/5.04 = 4,000 independent draws, giving 0.007 for the mean and 0.0044 for the variance. The tolerances are about five of these. (Simulated 40 times in Python with 1,000 points: 0.075 for the log evidence, against 0.064 by this formula.)

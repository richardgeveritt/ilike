# flat_prior_warning

**Shows.** A warning reaches the front end, beside the result.

**Reference.** With a flat prior the posterior is N(mean(y), 1/5), and the likelihood integrated over mu is prod(dnorm(y, mean(y), 1)) sqrt(2 pi/5).

**Tolerance.** 20,000 points from N(1, 1): the weights are those of N(0.9, 0.2) against N(1, 1). Their relative variance is 0.68 (numerical integration), so the standard errors are sqrt(0.7/20000) = 0.006 and 0.447 sqrt(1.7/20000) = 0.004. The tolerances are more than four of these.

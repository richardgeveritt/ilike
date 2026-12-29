# mcmc_one_chain

**Shows.** The plainest use of the most used entry, and the table of a chain.

**Reference.** Conjugate normal model: the posterior variance is 1/(5 + 1/9) and the mean is that times sum(y) = 4.5. The table has one row for each of the 20,000 iterations.

**Tolerance.** The same random walk simulated 40 times in Python with 5,000 iterations gave standard deviations of 0.0098 (mean) and 0.0085 (variance), so about 0.005 and 0.0043 with 20,000. The tolerances are about five of these.

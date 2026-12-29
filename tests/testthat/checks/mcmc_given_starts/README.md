# mcmc_given_starts

**Shows.** Starting values for several chains cross, each to its own chain, with a matrix of 2 rows and 3 columns; and a matrix is read back from the table by columns. Only s is moved, so B stays at its start, and the check is exact although the entry is random.

**Reference.** The starting values themselves. `mean` is over both chains, so it is their average; the entries of chain 1 and chain 2 are looked up one by one. The table has 2 chains, 50 iterations and 7 numbers.

**Tolerance.** 1e-12.

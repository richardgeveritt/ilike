# mcmc_discrete

**Shows.** Whole numbers cross as starting values, and a move is made for each element in a loop. The four means differ, so elements out of order fail.

**Reference.** All 16 states written out: 0.3 or 0.7 for each element, exp(0.5 s s') for each pair of neighbours (with values -1 and 1), and a normal density for each observation.

**Tolerance.** 10,000 sweeps. The standard deviation of an element is at most 0.5; allowing for 2.5 sweeps to each independent draw, the standard error is 0.5 sqrt(2.5/10000) = 0.008. The tolerance is four of them.

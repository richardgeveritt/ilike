# mfds

**Shows.** The entry `MFDS`, which returns nothing but its folder.

**Reference.** As in `ensemble_inversion`. With the noise known and the default update, the method uses no random numbers after its first ensemble and settles on the exact posterior of a linear model.

**Tolerance.** The run stops when it is within 0.001 posterior standard deviations (0.0005 here). `variance` divides by the number of members, 1,000, where the ensemble's own covariance divides by 999: a difference of 0.0003. 0.002 allows for both.

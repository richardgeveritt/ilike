# evaluate_scalar

**Shows.** One number crosses in and one comes back; the factors are numbered from 1 (the parameters' statements are factor 1, those of `y` factor 2). A front end that numbers from 0 gives the prior where the likelihood is asked for, or stops.

**Reference.** With mu = 0.5: `dnorm(0.5, 0, 3, log = TRUE)` for factor 1, `sum(dnorm(y, 0.5, 1, log = TRUE))` for factor 2, and their sum.

**Tolerance.** 1e-8: no Monte Carlo error.

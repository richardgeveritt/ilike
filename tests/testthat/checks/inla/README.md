# inla

**Shows.** The inner evaluations of INLA, which are in the core. `INLA()` itself is written in R and stays there at 0.1, so this check needs R; it is here so that the evaluations are proved when the rest moves.

**Reference.** With normal data the field's distribution given mu is normal, and so is the posterior of mu. y has covariance 4 + (0.8^2 + 0.5^2) I, and the mean of x[i] is 0.64 times element i of its inverse times y.

**Tolerance.** The only error is that of adding up over a grid of mu with steps of one standard deviation out to four. For a normal density the spacing gives an error of about 5e-9 and the cut one of about 3e-6. 1e-3 allows for the search and the differences.

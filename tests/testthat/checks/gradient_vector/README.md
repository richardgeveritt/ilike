# gradient_vector

**Shows.** The gradient request, a variable passed by name, and a column of numbers coming back.

**Reference.** S^-1 (m - b) + X'(y - X b)/0.7^2 at b = (0.4, -1.3). In R:
`solve(S, m - b) + t(X) %*% (y - X %*% b)/0.7^2`.

**Tolerance.** 1e-8: no Monte Carlo error, and the model's own derivatives are exact.

# host_function_python

**Shows.** The call back into the host's language. The Python function multiplies X (4 by 2) by B (2 by 3), so a matrix that arrives with another shape stops, and one that arrives transposed gives another value.

**Reference.** `sum(dnorm(B, 0, 2, log = TRUE)) + sum(dnorm(Y, X %*% B, 0.8, log = TRUE))`, B as in `evaluate_matrix`.

**Tolerance.** 1e-8: no Monte Carlo error.

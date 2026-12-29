# hessian

**Shows.** The Hessian request, a list of names passed in, and their order in the answer: s first, then B by columns.

**Reference.** With E = Y - X B and RSS the sum of its squares:
- s, s: -1/s^2 + 12/s^2 - 3 RSS/s^4
- s, B: -2 X'E/s^3
- B[i, j], B[k, l]: 0 if j is not l, otherwise -(X'X)[i, k]/s^2 - (1/4 if i = k)

Compared with central differences of the log density: largest difference 3e-5, the error of the differences.

**Tolerance.** 1e-7: no Monte Carlo error, but terms of size 100 are added.

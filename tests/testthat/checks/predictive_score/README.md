# predictive_score

**Shows.** A list of parameter values, their log weights and a data set cross in. The simulator is deterministic (it returns theta), so the answer has no Monte Carlo error.

**Reference.** For simulations x with weights v (summing to 1) and test values y: 2 sum_i sum_a v[a] |x[a] - y[i]| - n sum_{a != b} v[a] v[b] |x[a] - x[b]| / (1 - sum v^2). The last factor makes the second term unbiased.
- One simulation each: x = (1, -0.5), v = (0.25, 0.75). The first part is 2 (0.25 (0.8 + 0.5 + 1.4) + 0.75 (0.7 + 2.0 + 0.1)) = 5.55; the second is 3 * 0.5625/0.375 = 4.5. The score is 1.05.
- Two each: v = (0.125, 0.125, 0.375, 0.375); the second part is 3 * 0.5625/0.6875.

**Tolerance.** 1e-8.

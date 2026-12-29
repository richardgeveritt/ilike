# constant_new_compile

**Shows.** A constant whose value is fixed when compiling makes the model compile again when a run gives it another value. A front end that skipped this would return the first value (-51.54801) for both runs. The second run also checks that a message for the user reaches the front end.

**Reference.** As in `evaluate_matrix`, with the prior's standard deviation 2 and then 0.5.

**Tolerance.** 1e-8: no Monte Carlo error.

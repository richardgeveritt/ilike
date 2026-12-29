# refuse_during_a_run

**Shows.** An exception inside the engine becomes the front end's own error, in a run and in an evaluation, and the session survives (the second run follows the first).

**Reference.** The transition matrix has rows that sum to 0.85 at p = 0.3. The message is in `src/categorical_transition_kernel.cpp:80`. The matrix depends on p, so this cannot be seen when compiling.

# ensemble_smoother

**Shows.** A run whose value carries a large array beside the evidence: members by times by states (5,000 by 5 by 2).

**Reference.** The Kalman smoother's means (the Rauch-Tung-Striebel recursions run back from the filter). The elements after the first index are counted by columns: times 1 to 5 of the first state, then of the second, so element 8 is time 3 of the second state. At time 1 the smoothed and filtered means differ, so a filter without the smoother fails.

**Tolerance.** Simulated as in `ensemble_kalman_filter`: standard deviation 0.030 at the first time with 500 members, so 0.0095 with 5,000. The tolerance is more than four of these.

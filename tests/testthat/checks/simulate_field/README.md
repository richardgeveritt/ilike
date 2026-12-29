# simulate_field

**Shows.** The request for draws of a distribution whose normalising constant is not known, and draws coming back with one row for each and one column for each site.

**Reference.** Three sites in a line, s = 2x - 1: probability proportional to exp(0.4 (s1 s2 + s2 s3) + 0.3 s1 - 0.5 s2 + 0.8 s3), summed over the 8 fields. The three means differ, so sites in the wrong order fail.

**Tolerance.** 20,000 independent draws: the standard error of a mean is at most 0.5/sqrt(20000) = 0.0035; 0.015 is four of them.

# pareto

**Shows.** The helpers that need no model, and a long vector in and out in the same order.

**Reference.** The estimate of Zhang and Stephens (2009) for a generalised Pareto distribution, with the tail length and the prior on k of Vehtari, Simpson, Gelman, Yao and Gabry (2024). Written out again from the formulas for this check, not copied from ilike. In phase 2, compare with the package loo if it is installed: `loo::psis(w, r_eff = 1)`, whose `diagnostics$pareto_k` is k and whose `log_weights` are the smoothed ones less a constant.

**Tolerance.** 1e-8: no Monte Carlo error; the two ways of adding up differ only in rounding.

#ifndef PARETOSMOOTHING_H
#define PARETOSMOOTHING_H

#include "linear_algebra.h"

namespace ilike
{

// (dev/algorithms/smc.md P7) Pareto-smoothed importance sampling's
// diagnostic (Vehtari, Simpson, Gelman, Yao & Gabry, "Pareto smoothed
// importance sampling", JMLR 2024): the shape k of a generalised Pareto
// distribution fitted to the largest M = ceil(min(N/5, 3 sqrt N)) weights,
// as exceedances over the next largest, by Zhang & Stephens' (2009)
// estimator with the weakly informative prior on k that the paper uses.
// Large k means a heavy right tail of the weights: k > 0.7 flags an
// estimate that is not reliable. Of log weights (unnormalised: the shape
// does not depend on the scale). Weights of -inf are left out (zero
// weight). NaN if any weight is NaN or +inf, or if fewer than 5 are in the
// tail; -inf if the tail's weights are all equal (no tail at all, as with
// equal weights).
double pareto_k_hat(const arma::colvec &log_weights);

// (P7 stage 3, smoothing = pareto) Pareto smoothing of log weights, in
// place: the M largest are replaced by the quantiles of the generalised
// Pareto distribution fitted to them (k-hat with the prior, the scale from
// the fit before the prior's shrinkage, as the reference code does), at
// (z - 1/2)/M above the cut-off, and truncated at the largest raw weight.
// Returns k-hat. Left unchanged when k-hat cannot be found (NaN: a NaN or
// +inf weight, fewer than 25 finite weights) or there is no tail (-inf).
double pareto_smooth_log_weights(arma::colvec &log_weights);

// (smoothing = pareto(above = a)) the same, but only when the raw weights'
// k-hat is at least above (from -inf: always, as pareto_smooth_log_weights).
// Returns the raw k-hat either way.
double pareto_smooth_log_weights_above(arma::colvec &log_weights, double above);

// (P7 stage 2, the target role of khat(c), following the CESS) k-hat of the
// distribution of values (log_values: a step's incremental log weights) in
// which particle i has probability proportional to exp(log_particle_weights[i])
// (the normalised weights before the step). With N_eff = 1/sum p_i^2 for the
// normalised p, the tail is the largest values holding probability
// M/N_eff, M = ceil(min(N_eff/5, 3 sqrt N_eff)); the fit's averages are
// weighted by p within the tail, and its sample size (grid, first quartile,
// prior) is the tail's effective size (sum p)^2/sum p^2. With equal p it is
// pareto_k_hat. Particles of probability 0 or value -inf are left out; NaN
// for a NaN or +inf value, or M < 5.
double weighted_pareto_k_hat(const arma::colvec &log_values,
                             const arma::colvec &log_particle_weights);

}

#endif

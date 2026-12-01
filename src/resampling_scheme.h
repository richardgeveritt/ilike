#ifndef RESAMPLINGSCHEME_H
#define RESAMPLINGSCHEME_H

#include <RcppArmadillo.h>
#include <string>
#include <vector>
#include "distributions.h"

namespace ilike
{

// (C366, dev/algorithms/conditional-smc.md D1) The resampling schemes, shared
// by every SMC-type algorithm. Each gives every particle an expected number
// of copies N W^m (unbiased); they differ in how the copies are spread.
//  - multinomial: each ancestor drawn independently by the weights;
//  - stratified: one uniform in each of N strata of [0, 1);
//  - systematic: one uniform for all strata (points (U + n)/N);
//  - residual: floor(N W^m) copies of each, the rest drawn multinomially
//    from the remainders.
enum class ResamplingScheme { multinomial, stratified, systematic, residual };

// The scheme of a name ("multinomial", "stratified", "systematic",
// "residual"); who names the caller in the error for another name.
ResamplingScheme resampling_scheme_from_name(const std::string &name, const std::string &who);
std::string resampling_scheme_name(ResamplingScheme scheme);

// M ancestors drawn from the normalised weights W (summing to one) with the
// given uniforms (at least M; the schemes use u[0..M-1], systematic only
// u[0], residual only as many as it needs). The ancestors come in increasing
// order for stratified, systematic and residual (residual: the fixed copies
// first, then the drawn ones), in u's order for multinomial.
std::vector<size_t> resample_ancestors(ResamplingScheme scheme,
                                       const arma::colvec &W,
                                       const arma::colvec &u,
                                       size_t M);

// Conditional resampling for conditional SMC: N ancestors with ancestor[0] =
// 0 (the reference, particle 0, keeps its own ancestor), the rest drawn from
// the scheme conditional on that (Chopin & Singh 2015, Bernoulli, section 5:
// conditional residual and systematic resampling; stratified by the same
// argument). Random numbers from rng.
void conditional_resample_ancestors(ResamplingScheme scheme,
                                    const arma::colvec &W,
                                    RandomNumberGenerator &rng,
                                    std::vector<size_t> &ancestors,
                                    size_t draws = 0);

// (C385) the same with the reference at any position of the weights' order
// (draw 0's ancestor is `reference`), M draws (M = N unless given)
void conditional_resample_ancestors_at(ResamplingScheme scheme,
                                       const arma::colvec &W,
                                       size_t reference,
                                       RandomNumberGenerator &rng,
                                       std::vector<size_t> &ancestors,
                                       size_t draws = 0);

}

#endif

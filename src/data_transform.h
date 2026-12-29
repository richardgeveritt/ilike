#ifndef DATATRANSFORM_H
#define DATATRANSFORM_H

#include "linear_algebra.h"
#include <string>
#include "parameters.h"
#include "ilike_spectral.h"

namespace ilike
{

// (engine item 14, dev/engine.md; WH6, dev/algorithms/state-space.md Q13) A
// stateful data transform: data derived from the raw data by a recursion
// over time, carried by a filter's factors (HMMFactors) instead of being
// made in advance. at(t, data) gives the derived value at filter time t,
// advancing the transform's state from the time it is at, and starting
// again if t is earlier; the raw data are read by their absolute position,
// so a store that grows needs no change here.
class DataTransform
{
public:
  DataTransform(const std::string &name_in) : name(name_in) {}
  virtual ~DataTransform() {}
  virtual DataTransform* duplicate() const = 0;
  virtual arma::mat at(size_t time, const Data &all_data) = 0;
  // the name the value has in the time's data
  const std::string& get_name() const { return this->name; }
protected:
  std::string name;
};

// The recursive local spectral estimate of a local Whittle measurement: at
// filter time t, the estimate after samples 0..(t + 1) hop - 1 of the
// signal, a row of M values; for several series (WH-E) the p x p
// cross-spectral matrices, packed as a p x 2pM matrix.
class RecursiveSpectrumTransform : public DataTransform
{
public:
  RecursiveSpectrumTransform(const std::string &name_in, const std::string &factor_in, const std::string &signal_in,
                             double forgetting, double lag_window, size_t M, size_t hop_in);
  DataTransform* duplicate() const { return new RecursiveSpectrumTransform(*this); }
  arma::mat at(size_t time, const Data &all_data);
private:
  std::string factor, signal;
  size_t hop;
  double forgetting, lag_window;
  size_t M;
  RecursiveSpectrum estimate;
  // (WH-E) several series (a signal of several columns, one row per sample):
  // made at the first time, when the number of series is known
  arma::uword series = 0;
  RecursiveCrossSpectrum cross;
  bool computed = false;  // whether row holds the estimate at time
  size_t time = 0;
  arma::mat row;
};

}

#endif

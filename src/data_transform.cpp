#include "data_transform.h"
#include "hooks.h"

namespace ilike
{

RecursiveSpectrumTransform::RecursiveSpectrumTransform(const std::string &name_in, const std::string &factor_in, const std::string &signal_in,
                                                       double forgetting, double lag_window, size_t M, size_t hop_in)
: DataTransform(name_in), factor(factor_in), signal(signal_in), hop(hop_in), forgetting(forgetting), lag_window(lag_window), M(M),
  estimate(forgetting, lag_window, M)
{
  if (this->hop < 1)
    ilike::stop("local_whittle: hop is a whole number of samples, at least 1.");
}

arma::mat RecursiveSpectrumTransform::at(size_t time, const Data &all_data)
{
  if (this->computed && (time == this->time))
    return this->row;
  const arma::mat &y = all_data[this->signal];
  // one series (a vector), or several (one column each, one row per sample)
  const bool several = (y.n_rows > 1) && (y.n_cols > 1);
  const arma::uword length = several ? y.n_rows : y.n_elem;
  if (several && (this->series != y.n_cols))
  {
    this->series = y.n_cols;
    this->cross = RecursiveCrossSpectrum(this->forgetting, this->lag_window, this->M, this->series);
  }
  const arma::uword needed = arma::uword(time + 1)*this->hop;  // samples 0..needed - 1
  if (needed > length)
    ilike::stop("local_whittle (factor " + this->factor + "): the filter's time " + std::to_string(time) +
               " has no spectral estimate: the signal of " + std::to_string(length) + " samples gives " +
               std::to_string(length/this->hop) + " (times 0 to " + std::to_string((long)(length/this->hop) - 1) +
               ", the estimate at sample hop - 1 + time × hop), so the last index of ssm(…) is at most " +
               std::to_string((long)(length/this->hop) - 1) + ".");
  if (several)
  {
    if (this->cross.samples() > needed)
      this->cross.reset();
    for (arma::uword s = this->cross.samples(); s < needed; ++s)
    {
      const arma::colvec v = y.row(s).t();
      if (!v.is_finite())
        ilike::stop("local_whittle (factor " + this->factor + "): sample " + std::to_string(s + 1) + " (row " + std::to_string(s + 1) +
                   ") of the signal " + this->signal + " has a missing or infinite value.");
      this->cross.add(v);
    }
    this->row = this->cross.estimate();
    this->time = time;
    this->computed = true;
    return this->row;
  }
  if (this->estimate.samples() > needed)
    this->estimate.reset();
  for (arma::uword s = this->estimate.samples(); s < needed; ++s)
  {
    const double v = y(s);
    if (!std::isfinite(v))
      ilike::stop("local_whittle (factor " + this->factor + "): sample " + std::to_string(s + 1) + " of the signal " + this->signal +
                 " is missing or infinite.");
    this->estimate.add(v);
  }
  this->row = this->estimate.estimate();
  this->time = time;
  this->computed = true;
  return this->row;
}

}

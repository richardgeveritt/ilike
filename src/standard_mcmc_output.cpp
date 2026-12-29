#include "move_state.h"
#include "hooks.h"
#include <algorithm>
#include <iterator>
#include "standard_mcmc_output.h"
#include "particle.h"
#include "factor_variables.h"
#include "ensemble_factor_variables.h"
#include "transform.h"
#include "mcmc_termination.h"
#include "mcmc.h"

namespace ilike
{
StandardMCMCOutput::StandardMCMCOutput()
:MoveOutput()
{
  this->iteration_counter = 0;
  this->termination.reset();
  this->storage_decided = false;
  this->rich_storage = false;
  this->thin = 1;
  this->number_of_iterations_seen = 0;
}

StandardMCMCOutput::StandardMCMCOutput(MCMCTermination* termination_in)
{
  this->iteration_counter = 0;
  this->termination.reset(termination_in);
  this->storage_decided = false;
  this->rich_storage = false;
  this->thin = 1;
  this->number_of_iterations_seen = 0;
}

bool StandardMCMCOutput::reset_for_new_chain(const MCMC* mcmc_in, Particle &scratch)
{
  if ((this->get_mcmc() != mcmc_in) || this->records_adaptation || this->diagnostics)
    return false;
  this->iteration_counter = 0;
  if (this->storage_decided)
    this->store = SampleStore(); // (a fresh store: its layout and extra columns are decided again by the new chain)
  this->output.clear();
  this->last_iteration_stored = false;
  this->signs.clear(); // (U9 R5: as the points; SMC reuses chain objects between generations)
  this->signs_recorded = false;
  this->storage_decided = false;
  this->rich_storage = false;
  this->number_of_iterations_seen = 0;
  this->adaptation_trace.clear();
  this->adaptation_final.clear();
  this->adaptation_columns = 0;
  this->adaptation_rows = 0;
  this->adaptation_column_names.clear();
  this->algorithm_parameters.clear();
  if (this->termination != NULL)
    this->termination->set_parameters(this); // (its counter: this output's)
  scratch = std::move(this->current);
  return true;
}

StandardMCMCOutput::~StandardMCMCOutput()
{
  this->termination.reset();
}

//Copy constructor for the StandardMCMCOutput class.
StandardMCMCOutput::StandardMCMCOutput(const StandardMCMCOutput &another)
:MoveOutput(another)
{
  this->make_copy(another);
}

void StandardMCMCOutput::operator=(const StandardMCMCOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->termination.reset();
  
  MoveOutput::operator=(another);
  this->make_copy(another);
}

void StandardMCMCOutput::make_copy(const StandardMCMCOutput &another)
{
  if (another.termination!=NULL)
  {
    this->termination.reset(another.termination->duplicate());
    // the copy's rule reads the copy's own iteration counter (it read the
    // original's: harmless while copies were never run again; a copied output
    // reused for a new chain then never stopped, C262)
    this->termination->set_parameters(this);
  }
  else
    this->termination.reset();
  
  this->iteration_counter = another.iteration_counter;
  this->algorithm_parameters = another.algorithm_parameters;
  this->output = another.output;
  this->last_iteration_stored = another.last_iteration_stored;
  this->current = another.current;
  this->store = another.store;
  this->storage_decided = another.storage_decided;
  this->rich_storage = another.rich_storage;
  this->thin = another.thin;
  this->burn_in = another.burn_in;
  this->number_of_iterations_seen = another.number_of_iterations_seen;
  this->records_adaptation = another.records_adaptation;
  this->adaptation_columns = another.adaptation_columns;
  this->adaptation_rows = another.adaptation_rows;
  this->adaptation_column_names = another.adaptation_column_names;
  this->adaptation_trace = another.adaptation_trace;
  this->adaptation_final = another.adaptation_final;
  this->diagnostics.reset(another.diagnostics ? new Diagnostics(*another.diagnostics) : NULL);
  this->signs_recorded = another.signs_recorded;
  this->signs = another.signs;
}

void StandardMCMCOutput::push_back(const Particle &particle_in)
{
  this->record(particle_in);
  this->current = particle_in;
}

void StandardMCMCOutput::record(const Particle &particle_in)
{
  this->number_of_iterations_seen = this->number_of_iterations_seen + 1;
  this->last_iteration_stored = false;
  // (IF3, C420) the burn-in is not stored; then every thin-th iteration after it
  if (this->number_of_iterations_seen <= this->burn_in)
  {
      return;
  }
  if ((this->thin > 1) && (((this->number_of_iterations_seen - this->burn_in) % this->thin) != 0))
  {
      return;
  }
  this->store_state(particle_in, false);
}

// (WP, dev/algorithms/smc.md) an SMC's chain, whose output is the chain's
// final state only: that state stored, whatever the burn-in and thinning
void StandardMCMCOutput::record_final(const Particle &particle_in)
{
  this->store_state(particle_in, true);
}

void StandardMCMCOutput::store_state(const Particle &particle_in, bool only_one)
{
  // a stored iteration: with it, the adaptation state after this iteration
  if (this->records_adaptation)
  {
    const size_t before = this->adaptation_trace.size();
    this->get_mcmc()->append_adaptation_state(NULL, &this->adaptation_trace, false, "");
    const size_t columns = this->adaptation_trace.size() - before;
    if (columns != this->adaptation_columns)
    {
      // an adaptor's first update (it has no columns before that)
      const std::vector<double> row(this->adaptation_trace.begin() + before, this->adaptation_trace.end());
      this->adaptation_trace.resize(before);
      this->align_adaptation_trace();
      this->adaptation_trace.insert(this->adaptation_trace.end(), row.begin(), row.end());
    }
    this->adaptation_rows = this->adaptation_rows + 1;
  }
  if (this->diagnostics)
  {
    this->diagnostics->rows.insert(this->diagnostics->rows.end(), this->diagnostics->pending.begin(), this->diagnostics->pending.end());
    // (C528) the skeletons the PDMP moves left in the particle's move state
    Diagnostics &d = *this->diagnostics;
    d.stored_iterations = d.stored_iterations + 1;
    if (particle_in.move_state != NULL)
    {
      // a record's rows, each with the stored iteration first; first_column is
      // where its values start (the gradients' count is not kept); added once:
      // only when newer (time or count, column 0) than the last added
      auto add = [&](const std::string &record, const arma::mat &values, arma::uword first_column) {
        if ((values.n_rows == 0) || (values.n_cols < 2))
          return;
        const double newest = values(values.n_rows - 1, 0);
        auto last = d.record_last.find(record);
        if ((last != d.record_last.end()) && !(newest > last->second))
          return; // (the move did not run since: already added)
        d.record_last[record] = newest;
        d.record_width[record] = values.n_cols - first_column + 1;
        std::vector<double> &rows = d.records[record];
        for (arma::uword r = 0; r < values.n_rows; ++r)
        {
          rows.push_back(double(d.stored_iterations));
          for (arma::uword c = first_column; c < values.n_cols; ++c)
            rows.push_back(values(r, c));
        }
      };
      const std::string &skeleton = skeleton_state_prefix(), &gradient = gradient_state_prefix(),
                        &transformed = transformed_gradient_state_prefix();
      for (const std::string &name : particle_in.move_state->get_vector_variables())
      {
        if (name.compare(0, skeleton.size(), skeleton) == 0)
          add("skeleton_" + name.substr(skeleton.size()), (*particle_in.move_state)[name], 0);
        else if (name.compare(0, gradient.size(), gradient) == 0)
        {
          // (one row: count, point, gradient)
          const arma::mat &value = (*particle_in.move_state)[name];
          add("gradient_" + name.substr(gradient.size()), arma::mat(arma::vectorise(value).t()), 1);
        }
        else if (name.compare(0, transformed.size(), transformed) == 0)
        {
          // (C597) one row: count, d_x, x, z, g
          const arma::mat &value = (*particle_in.move_state)[name];
          add("tgradient_" + name.substr(transformed.size()), arma::mat(arma::vectorise(value).t()), 1);
        }
      }
    }
  }

  if (!this->storage_decided)
  {
    // Compact storage needs every factor output to have a compact record,
    // and no ensemble factors (see the members in the header).
    this->rich_storage = (particle_in.ensemble_factor_variables!=NULL) ||
      ((particle_in.factor_variables!=NULL) && !particle_in.factor_variables->has_compact_values());
    if (!this->rich_storage)
    {
      size_t number_of_values = 0;
      if (particle_in.factor_variables!=NULL)
        number_of_values = particle_in.factor_variables->number_of_compact_values();
      this->store.set_number_of_extra_columns(number_of_values);
      this->compact_scratch.assign(number_of_values, 0.0);
      size_t known = (this->termination!=NULL) ? this->termination->get_known_number_of_iterations() : 0;
      if (!only_one && (known > this->burn_in))
        this->store.reserve_after_first((known - this->burn_in)/this->thin + 1);
    }
    // (dev/plan.md 3.22 U9 R2) signed pseudo-marginal: each stored point's sign
    this->signs_recorded = (particle_in.factor_variables!=NULL) && particle_in.factor_variables->may_be_negative();
    this->storage_decided = true;
  }
  if (this->signs_recorded)
    this->signs.push_back(particle_in.factor_variables->sign());

  if (this->rich_storage)
  {
    this->output.push_back(particle_in);
    this->last_iteration_stored = true;
  }
  else
  {
    if (this->compact_scratch.size() > 0)
    {
      particle_in.factor_variables->compact_values(this->compact_scratch.data());
      this->store.append(particle_in.parameters, this->compact_scratch.data());
    }
    else
    {
      this->store.append(particle_in.parameters);
    }
    // (as in the rich branch: write_factors writes the last stored state, when
    // it is the current one, with the current state's following runs)
    this->last_iteration_stored = true;
  }
}

// (WS, WP) an SMC chain whose output is its final state only, but which
// recorded every state (it adapts or records diagnostics), keeps only its
// final state: its last stored state when that is the final one, else the
// final state itself (then the adaptation trace,
// diagnostics and records, kept per stored state, keep the last stored
// state's row)
void StandardMCMCOutput::keep_only_final_state()
{
  const size_t n = this->length();
  if (n == 0)
    return;
  if (this->rich_storage)
  {
    if (this->last_iteration_stored)
    {
      if (n > 1)
        this->output.erase(this->output.begin(), this->output.end() - 1);
    }
    else
    {
      this->output.clear();
      this->output.push_back(this->current);
    }
  }
  else
  {
    if (n > 1)
      this->store.keep_points(std::vector<size_t>(1, n - 1));
    if (!this->last_iteration_stored)
    {
      std::vector<double> extras(this->store.get_number_of_extra_columns(), 0.0);
      // (C2340) the current state's record may be longer than the stored
      // ones' (SMC^2's exchange step, after the chain): a store of its own
      if (!extras.empty() && (this->current.factor_variables != NULL) &&
          (this->current.factor_variables->number_of_compact_values() != extras.size()))
      {
        extras.assign(this->current.factor_variables->number_of_compact_values(), 0.0);
        this->store = SampleStore();
        this->store.set_number_of_extra_columns(extras.size());
        this->store.prepare(this->current.parameters, 1);
      }
      if (!extras.empty() && (this->current.factor_variables != NULL))
        this->current.factor_variables->compact_values(extras.data());
      this->store.set_point(0, this->current.parameters, extras.empty() ? NULL : extras.data());
    }
  }
  if (this->signs_recorded && (this->signs.size() == n))
  {
    double last = (!this->last_iteration_stored && (this->current.factor_variables != NULL)) ?
      this->current.factor_variables->sign() : this->signs.back();
    this->signs.assign(1, last);
  }
  if (this->records_adaptation && (this->adaptation_columns > 0) &&
      (this->adaptation_trace.size() == n*this->adaptation_columns))
    this->adaptation_trace.erase(this->adaptation_trace.begin(),
                                 this->adaptation_trace.end() - this->adaptation_columns);
  if (this->adaptation_rows == n)
    this->adaptation_rows = 1;
  if (this->diagnostics)
  {
    Diagnostics &d = *this->diagnostics;
    const size_t width = d.names.size();
    if ((width > 0) && (d.rows.size() == n*width))
      d.rows.erase(d.rows.begin(), d.rows.end() - width);
    // the records' rows of the last stored iteration, numbered 1
    for (auto &record : d.records)
    {
      const size_t w = d.record_width[record.first];
      std::vector<double> kept;
      for (size_t r = 0; (w > 0) && (r + w <= record.second.size()); r += w)
        if (record.second[r] == double(d.stored_iterations))
        {
          kept.push_back(1.0);
          kept.insert(kept.end(), record.second.begin() + r + 1, record.second.begin() + r + w);
        }
      record.second.swap(kept);
    }
    d.stored_iterations = 1;
  }
  this->last_iteration_stored = true;
}

void StandardMCMCOutput::set_current(Particle &&particle_in)
{
  this->current = std::move(particle_in);
}

void StandardMCMCOutput::replace_current(Particle &&particle_in)
{
  this->current = std::move(particle_in);
  const size_t n = this->length();
  if (!this->last_iteration_stored || (n == 0))
    return;
  if (this->rich_storage)
    this->output.back() = this->current;
  else
  {
    std::vector<double> extras(this->store.get_number_of_extra_columns(), 0.0);
    if (!extras.empty() && (this->current.factor_variables != NULL))
    {
      if (this->current.factor_variables->number_of_compact_values() != extras.size())
        ilike::stop("SMC: a particle's factors changed their number of stored values when it was transformed.");
      this->current.factor_variables->compact_values(extras.data());
    }
    this->store.set_point(n - 1, this->current.parameters, extras.empty() ? NULL : extras.data());
  }
  if (this->signs_recorded && (this->signs.size() == n) && (this->current.factor_variables != NULL))
    this->signs.back() = this->current.factor_variables->sign();
}

void StandardMCMCOutput::set_burn_in(size_t burn_in_in)
{
  this->burn_in = burn_in_in;
}

void StandardMCMCOutput::set_thin(size_t thin_in)
{
  if (thin_in < 1)
    ilike::stop("MCMC: thin must be at least 1.");
  this->thin = thin_in;
}

Particle& StandardMCMCOutput::back()
{
  return this->current;
}

Particle StandardMCMCOutput::back() const
{
  return this->current;
}

std::vector<Parameters> StandardMCMCOutput::get_vector_of_parameters() const
{
  std::vector<Parameters> local_output;
  if (this->rich_storage)
  {
    local_output.reserve(this->output.size());
    for (auto i=this->output.begin(); i!=this->output.end(); ++i)
      local_output.push_back(i->parameters);
  }
  else
  {
    size_t n = this->store.size();
    local_output.reserve(n);
    for (size_t i=0; i<n; ++i)
      local_output.push_back(this->store.parameters_at(i));
  }
  return local_output;
}

void StandardMCMCOutput::write_vector_points(const std::vector<std::string> &variables,
                                             std::ofstream &file_stream,
                                             std::shared_ptr<Transform> transform) const
{
  if(file_stream.is_open())
  {
    std::vector<Parameters> points = this->get_vector_of_parameters();
    file_stream.precision(std::numeric_limits<double>::max_digits10);
    for (auto i = points.begin(); i!=points.end(); ++i)
    {
      if (transform==NULL)
        i->get_rowvec(variables).raw_print(file_stream);
      else
        transform->inverse_transform(*i).get_rowvec(variables).raw_print(file_stream);
    }
  }
}

void StandardMCMCOutput::write_any_points(const std::vector<std::string> &variables,
                                          std::ofstream &file_stream) const
{
}

size_t StandardMCMCOutput::fill_vector_points_transposed(const std::vector<std::string> &variables,
                                                         arma::mat &destination,
                                                         size_t first_column) const
{
  if (this->rich_storage)
    return MoveOutput::fill_vector_points_transposed(variables, destination, first_column);
  size_t n = this->store.size();
  if (n > 0)
    this->store.fill_transposed(variables, destination, first_column);
  return n;
}

arma::mat StandardMCMCOutput::get_matrix_of_vector_points(const std::vector<std::string> &variables,
                                                           std::shared_ptr<Transform> transform) const
{
  if (this->rich_storage)
  {
    if (this->output.empty())
      return arma::mat();
    arma::rowvec first_row;
    if (transform == NULL)
      first_row = this->output.front().get_rowvec(variables);
    else
      first_row = transform->inverse_transform(this->output.front().parameters).get_rowvec(variables);
    arma::mat result(this->output.size(), first_row.n_elem);
    size_t row = 0;
    for (auto i = this->output.begin(); i != this->output.end(); ++i, ++row)
    {
      if (transform == NULL)
        result.row(row) = i->get_rowvec(variables);
      else
        result.row(row) = transform->inverse_transform(i->parameters).get_rowvec(variables);
    }
    return result;
  }

  size_t n = this->store.size();
  if (n == 0)
    return arma::mat();
  if (transform == NULL)
  {
    return this->store.matrix_of(variables);
  }
  std::vector<Parameters> points = this->get_vector_of_parameters();
  arma::rowvec first_row = transform->inverse_transform(points[0]).get_rowvec(variables);
  arma::mat result(n, first_row.n_elem);
  for (size_t i=0; i<n; ++i)
    result.row(i) = transform->inverse_transform(points[i]).get_rowvec(variables);
  return result;
}

void StandardMCMCOutput::write_factors(const std::string &directory_name,
                                       const std::string &index) const
{
  if (this->rich_storage)
  {
    for (auto i = this->output.begin();
         i!=this->output.end();
         ++i)
    {
      if (i->factor_variables!=NULL)
      {
        // (dev/algorithms/active-subspaces.md AS6) the last stored state, when
        // it is the current one: outputs that follow the caller's annealing
        // with their points kept are written as the caller has weighted them
        // since (at its latest target)
        if (this->last_iteration_stored && (std::next(i) == this->output.end()) && (this->current.factor_variables != NULL))
          i->factor_variables->write_to_file_with_current(directory_name, index, this->current.factor_variables.get());
        else
          i->factor_variables->write_to_file(directory_name,
                                             index);
      }
    }
    return;
  }

  if ((this->current.factor_variables==NULL) || (this->store.get_number_of_extra_columns()==0))
    return;
  size_t n = this->store.size();
  // Every stored iteration is written with the values it had when it was
  // stored (the current state's factor outputs are only used to reach the
  // estimators that write them); except, as in the rich branch above, the
  // last stored state when it is the current one: there the outputs of runs
  // that follow the caller (SMC²'s filters) are written from the current
  // state, which the caller has weighted since at its latest target
  for (size_t i=0; i<n; ++i)
  {
    if (this->last_iteration_stored && (i + 1 == n))
      this->current.factor_variables->write_compact_values_with_current(directory_name, index, this->store.extras_of(i));
    else
      this->current.factor_variables->write_compact_values(directory_name, index, this->store.extras_of(i));
  }
}

void StandardMCMCOutput::write_ensemble_factors(const std::string &directory_name,
                                                const std::string &index) const
{
  // Compact storage is only used without ensemble factor variables.
  for (auto i = this->output.begin();
       i!=this->output.end();
       ++i)
  {
    if (i->ensemble_factor_variables!=NULL)
    {
      i->ensemble_factor_variables->write_to_file(directory_name,
                                                  index);
    }
  }
}

size_t StandardMCMCOutput::length() const
{
  if (this->rich_storage)
    return this->output.size();
  return this->store.size();
}

void StandardMCMCOutput::close_ofstreams()
{
  if (this->rich_storage)
  {
    for (auto i = this->output.begin();
         i!=this->output.end();
         ++i)
    {
      if (i->factor_variables!=NULL)
      {
        i->factor_variables->close_ofstreams();
      }
      if (i->ensemble_factor_variables!=NULL)
      {
        i->ensemble_factor_variables->close_ofstreams();
      }
    }
    return;
  }
  // the stored records were written through the current state's factor
  // outputs (same estimators), so closing those flushes them
  if (this->current.factor_variables!=NULL)
    this->current.factor_variables->close_ofstreams();
}

size_t* StandardMCMCOutput::get_iteration_counter_pointer()
{
  return &this->iteration_counter;
}

void StandardMCMCOutput::increment_counter()
{
  this->iteration_counter = this->iteration_counter + 1;
}

void StandardMCMCOutput::reset_counter()
{
  this->iteration_counter = 0;
}

void StandardMCMCOutput::mcmc_adapt()
{
  this->get_mcmc()->mcmc_adapt(this->current,
                               this->iteration_counter);
}

void StandardMCMCOutput::mcmc_adapt(const Particle &current_particle)
{
  this->get_mcmc()->mcmc_adapt(current_particle,
                               this->iteration_counter);
}

bool StandardMCMCOutput::terminate() const
{
  return this->termination->terminate();
}

bool StandardMCMCOutput::terminate(const Particle &current) const
{
  return this->termination->terminate(current);
}

Particle StandardMCMCOutput::move(RandomNumberGenerator &rng,
                                  const Particle &particle) const
{
  return this->get_mcmc()->move(rng, particle);
}

Particle StandardMCMCOutput::subsample_move(RandomNumberGenerator &rng,
                                            const Particle &particle) const
{
  return this->get_mcmc()->subsample_move(rng, particle);
}

Parameters StandardMCMCOutput::get_current_algorithm_parameters() const
{
  return this->algorithm_parameters.back();
}

bool StandardMCMCOutput::repoint_to(const Factors* factors)
{
  if ((this->current.factor_variables!=NULL) && !this->current.factor_variables->repoint_to(factors))
    return false;
  for (auto i = this->output.begin(); i != this->output.end(); ++i)
  {
    if ((i->factor_variables!=NULL) && !i->factor_variables->repoint_to(factors))
      return false;
  }
  return true;
}

bool StandardMCMCOutput::repoint_home(const ParticleHome &home)
{
  if ((home.mcmc == NULL) || !this->point_to_mcmc(home.mcmc))
    return false;
  if (!this->current.repoint_home(home))
    return false;
  for (auto i = this->output.begin(); i != this->output.end(); ++i)
    if (!i->repoint_home(home))
      return false;
  return true;
}

void StandardMCMCOutput::start_recording_adaptation()
{
  this->records_adaptation = true;
  this->adaptation_trace.clear();
  this->adaptation_final.clear();
  this->adaptation_columns = 0;
  this->adaptation_rows = 0;
  this->adaptation_column_names.clear();
}

void StandardMCMCOutput::start_recording_diagnostics(const std::vector<std::string> &names)
{
  this->diagnostics.reset(new Diagnostics());
  this->diagnostics->names = names;
  this->diagnostics->pending.assign(names.size(), 0.0);
  for (size_t c=0; c<names.size(); ++c)
  {
    const std::string &name = names[c];
    if ((name == "divergent") || ((name.size() > 10) && (name.compare(name.size() - 10, 10, ".divergent") == 0)))
      this->diagnostics->divergent_columns.push_back(c);
    const std::string violations = "bound_violations";
    if ((name == violations) || ((name.size() > violations.size()) &&
                                 (name.compare(name.size() - violations.size() - 1, violations.size() + 1, "." + violations) == 0)))
      this->diagnostics->violation_columns.push_back(c);
  }
}

void StandardMCMCOutput::note_diagnostics(const double* row, bool after_warm_up)
{
  Diagnostics &d = *this->diagnostics;
  std::copy(row, row + d.pending.size(), d.pending.begin());
  if (after_warm_up)
  {
    d.iterations_after_warm_up = d.iterations_after_warm_up + 1;
    // (an iteration of a scan is divergent if one of its moves was)
    bool divergent = false;
    for (size_t c : d.divergent_columns)
      divergent = divergent || ((row[c] != 0.0) && !std::isnan(row[c]));
    if (divergent)
      d.divergent_after_warm_up = d.divergent_after_warm_up + 1;
    for (size_t c : d.violation_columns)
      if (row[c] > 0.0)
        d.violations_after_warm_up = d.violations_after_warm_up + size_t(row[c]);
  }
}

size_t StandardMCMCOutput::fill_diagnostics_transposed(arma::mat &destination,
                                                       size_t first_column) const
{
  size_t columns = this->diagnostics_columns();
  if (columns == 0)
    return 0;
  if (destination.n_rows != columns)
    ilike::stop("StandardMCMCOutput: chains with different diagnostics cannot be written together.");
  size_t rows = this->diagnostics->rows.size()/columns;
  for (size_t r=0; r<rows; ++r)
    for (size_t c=0; c<columns; ++c)
      destination(c, first_column + r) = this->diagnostics->rows[r*columns + c];
  return rows;
}

size_t StandardMCMCOutput::fill_signs(std::vector<double> &destination) const
{
  destination.insert(destination.end(), this->signs.begin(), this->signs.end());
  return this->signs.size();
}

void StandardMCMCOutput::diagnostics_names(std::vector<std::string> &names) const
{
  names.clear();
  if (this->diagnostics)
    names = this->diagnostics->names;
}

void StandardMCMCOutput::count_divergences(size_t &divergent, size_t &iterations) const
{
  if (!this->diagnostics)
    return;
  divergent = divergent + this->diagnostics->divergent_after_warm_up;
  iterations = iterations + this->diagnostics->iterations_after_warm_up;
}

void StandardMCMCOutput::count_bound_violations(size_t &violations) const
{
  if (this->diagnostics)
    violations = violations + this->diagnostics->violations_after_warm_up;
}

void StandardMCMCOutput::record_names(std::vector<std::string> &names) const
{
  if (!this->diagnostics)
    return;
  for (const auto &entry : this->diagnostics->records)
    if (std::find(names.begin(), names.end(), entry.first) == names.end())
      names.push_back(entry.first);
}

size_t StandardMCMCOutput::fill_record(const std::string &name, std::vector<double> &rows, size_t &width) const
{
  if (!this->diagnostics)
    return 0;
  auto found = this->diagnostics->records.find(name);
  if (found == this->diagnostics->records.end())
    return 0;
  width = this->diagnostics->record_width.at(name);
  rows.insert(rows.end(), found->second.begin(), found->second.end());
  return found->second.size()/width;
}

// The columns of the adaptation trace made those the move has now. An adaptor
// has no columns until its first update, which with moves drawn at random may
// come after iterations are stored: the rows stored before it get NaN in its
// columns. (Columns are only ever added, so the old names keep their order.)
void StandardMCMCOutput::align_adaptation_trace()
{
  std::vector<std::string> names;
  this->get_mcmc()->append_adaptation_state(&names, NULL, false, "");
  if (this->adaptation_rows > 0)
  {
    const std::vector<size_t> positions = positions_of_names(this->adaptation_column_names, names);
    std::vector<double> aligned(this->adaptation_rows*names.size(), arma::datum::nan);
    for (size_t r = 0; r < this->adaptation_rows; ++r)
      for (size_t c = 0; c < this->adaptation_columns; ++c)
        aligned[r*names.size() + positions[c]] = this->adaptation_trace[r*this->adaptation_columns + c];
    this->adaptation_trace.swap(aligned);
  }
  this->adaptation_columns = names.size();
  this->adaptation_column_names.swap(names);
}

void StandardMCMCOutput::finish_adaptation()
{
  // (an adaptor first used after the last stored iteration)
  std::vector<double> now;
  this->get_mcmc()->append_adaptation_state(NULL, &now, false, "");
  if (now.size() != this->adaptation_columns)
    this->align_adaptation_trace();
  this->adaptation_final.clear();
  this->get_mcmc()->append_adaptation_state(NULL, &this->adaptation_final, true, "");
}

size_t StandardMCMCOutput::adaptation_trace_columns() const
{
  return this->records_adaptation ? this->adaptation_columns : 0;
}

size_t StandardMCMCOutput::adaptation_final_columns() const
{
  return this->records_adaptation ? this->adaptation_final.size() : 0;
}

size_t StandardMCMCOutput::fill_adaptation_trace_transposed(arma::mat &destination,
                                                            size_t first_column) const
{
  if (this->adaptation_columns==0)
    return 0;
  size_t rows = this->adaptation_trace.size()/this->adaptation_columns;
  if (destination.n_rows!=this->adaptation_columns)
    ilike::stop("StandardMCMCOutput: chains with different adaptation outputs cannot be written together.");
  for (size_t r=0; r<rows; ++r)
    for (size_t c=0; c<this->adaptation_columns; ++c)
      destination(c, first_column + r) = this->adaptation_trace[r*this->adaptation_columns + c];
  return rows;
}

void StandardMCMCOutput::fill_adaptation_final(arma::mat &destination,
                                               size_t column) const
{
  if (destination.n_rows!=this->adaptation_final.size())
    ilike::stop("StandardMCMCOutput: chains with different adaptation outputs cannot be written together.");
  for (size_t c=0; c<this->adaptation_final.size(); ++c)
    destination(c, column) = this->adaptation_final[c];
}

void StandardMCMCOutput::adaptation_names(std::vector<std::string> &trace_names,
                                          std::vector<std::string> &final_names) const
{
  // const: the names do not change the move
  MCMC* mcmc = const_cast<StandardMCMCOutput*>(this)->get_mcmc();
  mcmc->append_adaptation_state(&trace_names, NULL, false, "");
  mcmc->append_adaptation_state(&final_names, NULL, true, "");
}

}

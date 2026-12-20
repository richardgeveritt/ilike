#include <sstream>
#include "sequencer.h"
#include "smc_criterion.h"
#include "smc_termination.h"
#include "smc_worker.h"
#include "smc_output.h"
#include "smc.h"
#include "index.h"
#include "utils.h"

void inform_once(const std::string &note); // (recipe_utilities.cpp)

namespace ilike
{
  Sequencer::Sequencer()
  {
    this->criterion.reset();
    this->termination.reset();
    this->number_of_bisections = 100;
    this->find_scale = false;
  }

  Sequencer::~Sequencer()
  {
    this->criterion.reset();
    this->termination.reset();
  }

  Sequencer::Sequencer(SMCWorker *the_worker_in,
                       const std::vector<double> &schedule_in,
                       const std::string &variable_in,
                       size_t number_of_bisections_in,
                       SMCCriterion *criterion_in,
                       SMCTermination *termination_in)
  {
    std::vector<std::vector<double>> schedules_in;
    schedules_in.push_back(schedule_in);
    std::vector<std::string> variable_names_in;
    variable_names_in.push_back(variable_in);
    this->setup(the_worker_in,
                schedules_in,
                variable_names_in,
                number_of_bisections_in,
                criterion_in,
                termination_in);
  }

  Sequencer::Sequencer(SMCWorker *the_worker_in,
                       const std::vector<std::vector<double>> &schedules_in,
                       const std::vector<std::string> &variable_names_in,
                       size_t number_of_bisections_in,
                       SMCCriterion *criterion_in,
                       SMCTermination *termination_in)
  {
    this->setup(the_worker_in,
                schedules_in,
                variable_names_in,
                number_of_bisections_in,
                criterion_in,
                termination_in);
  }

  void Sequencer::setup(SMCWorker *the_worker_in,
                        const std::vector<std::vector<double>> &schedules_in,
                        const std::vector<std::string> &variable_names_in,
                        size_t number_of_bisections_in,
                        SMCCriterion *criterion_in,
                        SMCTermination *termination_in)
  {
    this->the_worker = the_worker_in;
    this->schedules = schedules_in;
    this->variable_names = variable_names_in;
    this->criterion.reset(criterion_in);
    this->termination.reset(termination_in);

    this->number_of_bisections = number_of_bisections_in;

    if ((this->schedules.size() < 1) || (this->schedules.size() < 1) || (this->schedules.size() != this->variable_names.size()))
      Rcpp::stop("Sequencer::setup - invalid schedule.");

    std::vector<size_t> sizes;
    sizes.reserve(this->schedules.size());
    use_final.reserve(this->schedules.size());
    for (size_t i = 0;
         i < this->schedules.size();
         ++i)
    {
      if (this->schedules[i].size() < 1)
        Rcpp::stop("Sequencer::setup - invalid schedule.");
      sizes.push_back(this->schedules[i].size());

      use_final.push_back(true);
    }
    this->mileometer = Mileometer(sizes);
    this->schedule_difference = arma::datum::inf;

    this->reset();

    this->find_scale = false;
  }

  // (dev/plan.md 3.22 U4) every value of a schedule variable is set here, so
  // that a path's parameters follow it
  void Sequencer::set_schedule_value(const std::string &name, double value)
  {
    this->schedule_parameters[name] = value;
    if (!this->path_names.empty() && (name == this->variable_names.back()))
      this->apply_path();
  }

  // (dev/plan.md 3.22 U4) an annealed path between two values of some
  // parameters, along the last schedule variable t (from 0 to 1): each is set
  // to start + t (end - start), exactly start at t = 0 and end at t = 1, in
  // the schedule parameters (whose matrices the particles share), so the
  // factors read them as usual
  void Sequencer::set_path(const std::vector<std::string> &names, const Parameters &start, const Parameters &end, bool geometric)
  {
    this->path_geometric = geometric;
    this->path_names = names;
    this->path_start = start.deep_copy();
    this->path_end = end.deep_copy();
    for (const std::string &name : names)
      if (this->schedule_parameters.find_vector(name) == NULL)
        this->schedule_parameters[name] = this->path_start[name];
    this->apply_path();
  }

  void Sequencer::apply_path()
  {
    if (this->variable_names.empty() || (this->schedule_parameters.find_vector(this->variable_names.back()) == NULL))
      return;
    double t = this->schedule_parameters[this->variable_names.back()][0];
    for (const std::string &name : this->path_names)
    {
      arma::mat &value = this->schedule_parameters[name];
      const arma::mat &a = this->path_start[name];
      const arma::mat &b = this->path_end[name];
      if (this->path_geometric)
      {
        // (L11) the geometric bridge: the factors mix the two ends themselves
        value = a;
        this->schedule_parameters[name + "_ilike_bridge_end"] = b;
        continue;
      }
      if (t == 0.0)
        value = a;
      else if (t == 1.0)
        value = b;
      else
        value = a + t*(b - a);
    }
  }

  void Sequencer::set_criterion_resampling_scheme(ResamplingScheme scheme_in)
  {
    if (this->criterion != NULL)
      this->criterion->set_resampling_scheme(scheme_in);
  }

  void Sequencer::set_initial_schedule_parameters()
  {
    this->mileometer.reset();
    this->previous_bisect_value = this->schedules.back().front();
    this->mileometer.increment();

    for (size_t i = 0; i < this->variable_names.size(); ++i)
    {
      double value_to_use;
      if ((this->use_final[i] == true) && (this->mileometer[i] == 0))
      {
        value_to_use = this->schedules[i][this->schedules[i].size() - 1];
      }
      else
      {
        value_to_use = this->schedules[i][this->mileometer[i]];
      }
      this->set_schedule_value(this->variable_names[i], value_to_use);

      if (i == this->variable_names.size() - 1)
      {
        // do I need use_final?
        this->current_bisect_value = this->schedules[i][this->mileometer[i]];
      }
    }
  }

  void Sequencer::set_schedule_parameters()
  {
    for (size_t i = 0; i < this->variable_names.size(); ++i)
    {
      double value_to_use;
      if ((this->use_final[i] == true) && (this->mileometer[i] == 0))
      {
        value_to_use = this->schedules[i][this->schedules[i].size() - 1];
      }
      else
      {
        value_to_use = this->schedules[i][this->mileometer[i]];
      }
      this->set_schedule_value(this->variable_names[i], value_to_use);

      this->mileometer.increment();

      if (i == this->variable_names.size() - 1)
      {
        // do I need use_final?
        this->current_bisect_value = this->schedules[i][this->mileometer[i]];
      }
    }
  }

  Sequencer::Sequencer(const Sequencer &another)
  {
    this->make_copy(another);
  }

  Sequencer &Sequencer::operator=(const Sequencer &another)
  {
    if (this == &another)
      return *this;

    this->schedules.clear();
    this->variable_names.clear();

    this->criterion.reset();
    this->termination.reset();

    this->make_copy(another);

    return *this;
  }

  void Sequencer::make_copy(const Sequencer &another)
  {
    this->schedules = another.schedules;
    this->variable_names = another.variable_names;
    this->use_final = another.use_final;
    this->direction = another.direction;
    this->mileometer = another.mileometer;
    this->current_score = another.current_score;
    this->current_bisect_value = another.current_bisect_value;
    this->previous_bisect_value = another.previous_bisect_value;
    this->stuck = another.stuck;
    this->hold_at_end = another.hold_at_end;
    this->held_at_end = another.held_at_end;
    this->the_worker = another.the_worker;
    if (another.criterion != NULL)
      this->criterion.reset(another.criterion->duplicate());
    else
      this->criterion.reset();
    if (another.termination != NULL)
      this->termination.reset(another.termination->duplicate());
    else
      this->termination.reset();
    this->number_of_bisections = another.number_of_bisections;
    this->schedule_difference = another.schedule_difference;
    this->schedule_parameters = another.schedule_parameters;
    this->find_scale = another.find_scale;
    this->scale_variable = another.scale_variable;
    this->scale_variables = another.scale_variables;
    this->path_names = another.path_names;
    this->path_start = another.path_start.deep_copy();
    this->path_end = another.path_end.deep_copy();
  }

  Sequencer::Sequencer(Sequencer &&another)
  {
    this->make_copy(std::move(another));
  }

  Sequencer &Sequencer::operator=(Sequencer &&another)
  {
    if (this == &another)
      return *this;

    this->schedules.clear();
    this->variable_names.clear();

    this->criterion.reset();
    this->termination.reset();

    this->make_copy(std::move(another));

    return *this;
  }

  void Sequencer::make_copy(Sequencer &&another)
  {
    this->schedules = std::move(another.schedules);
    this->variable_names = std::move(another.variable_names);
    this->use_final = std::move(another.use_final);
    this->direction = std::move(another.direction);
    this->mileometer = std::move(another.mileometer);
    this->current_score = std::move(another.current_score);
    this->current_bisect_value = std::move(another.current_bisect_value);
    this->previous_bisect_value = std::move(another.previous_bisect_value);
    this->stuck = another.stuck;
    this->hold_at_end = another.hold_at_end;
    this->held_at_end = another.held_at_end;
    this->number_of_bisections = another.number_of_bisections;
    this->the_worker = std::move(another.the_worker);
    this->criterion = std::move(another.criterion);
    this->termination = std::move(another.termination);
    this->schedule_parameters = std::move(another.schedule_parameters);
    this->find_scale = std::move(another.find_scale);
    this->scale_variable = std::move(another.scale_variable);
    this->path_names = std::move(another.path_names);
    this->path_start = std::move(another.path_start);
    this->path_end = std::move(another.path_end);

    another.schedules = std::vector<std::vector<double>>();
    another.variable_names = std::vector<std::string>();
    another.direction = 0.0;
    another.mileometer = Mileometer();
    another.current_bisect_value = 0.0;
    another.previous_bisect_value = 0.0;
    another.current_score = 0.0;
    another.the_worker = NULL;
    another.criterion.reset();
    another.termination.reset();
    another.schedule_parameters = another.schedule_parameters;
    another.number_of_bisections = 0;
    another.find_scale = false;
    another.scale_variable = "";
  }

  void Sequencer::find_desired_criterion(SMCOutput *current_state)
  {
    this->criterion->find_desired_criterion(current_state);
  }

  void Sequencer::subsample_find_desired_criterion(SMCOutput *current_state)
  {
    this->criterion->subsample_find_desired_criterion(current_state);
  }

  // new method:
  // sets desried ess via looking at current and last particle sets (based on \pi_t/\pi_t+1)
  // does bisection with this target
  // should also work for generic?

  Parameters Sequencer::start_target_schedule()
  {
    if (this->variable_names.empty() || this->schedules.empty() || this->schedules.back().empty())
      return this->schedule_parameters.deep_copy();
    const std::string &name = this->variable_names.back();
    const arma::mat* now = this->schedule_parameters.find_vector(name);
    if (now == NULL)
      return this->schedule_parameters.deep_copy();
    double saved = (*now)[0];
    this->set_schedule_value(name, this->schedules.back().front());
    Parameters start = this->schedule_parameters.deep_copy();
    this->set_schedule_value(name, saved);
    return start;
  }

  void Sequencer::find_next_target_bisection(SMCOutput *current_state,
                                             const Index *index)
  {

    // (ML4, dev/algorithms/optimisation.md) hold_at_end: once the schedule's
    // last point is reached, every later target is that point again (the
    // weights then come only from what else changed: parameters held outside
    // the schedule, as SMCs-LVM's theta)
    if (this->held_at_end)
    {
      this->set_schedule_value(this->variable_names.back(), this->schedules.back().back());
      this->the_worker->the_smc->weight_for_adapting_sequence(index,
                                                              current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
      this->current_score = (*this->criterion.get())(current_state->back());
      this->schedule_difference = 0.0;
      return;
    }

    // see if we need to do the bisection

    this->set_schedule_value(this->variable_names.back(), this->current_bisect_value);

    // if we want to make this generic, need to hide the next two lines in a function that can have different choices

    // if we have not just found a value for the parameter that is at one of the points in the schedule
    // Tolerance for "the next schedule point has been reached": a tiny
    // fraction of the step to it from the previous point, at most 1. With no
    // previous point (the first point of the schedule, e.g. an importance
    // sampler's single target) the step is taken as 1: this used to read
    // schedules.back()[-1], outside the vector (B25).
    size_t schedule_position = this->mileometer.back();
    double schedule_step = 1.0;
    if (schedule_position > 0)
      schedule_step = std::abs(this->schedules.back()[schedule_position] - this->schedules.back()[schedule_position - 1]);
    double small_value = std::min(schedule_step, 1.0) * std::pow(0.5, 30.0);
    if (this->direction * this->current_bisect_value >= this->direction * this->schedules.back()[this->mileometer.back()] - small_value)
    {
      // check to see if we already reached the next point in the schedule

      this->the_worker->the_smc->weight_for_adapting_sequence(index,
                                                              current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

      this->current_score = (*this->criterion.get())(current_state->back());

      if (this->current_score >= 0.0)
      {
        this->schedule_difference = this->schedules.back()[this->mileometer.back()] - this->previous_bisect_value; // this->current_bisect_value;//-this->schedules.back()[this->mileometer.back()-1];
                                                                                                                   // this->mileometer.increment();
        // The point just reached is where the next step starts (the next
        // schedule_difference, and the start of any bisection, are measured from it).
        this->previous_bisect_value = this->schedules.back()[this->mileometer.back()];

        this->set_schedule_parameters();
        if (this->hold_at_end && this->mileometer.at_start())
          this->held_at_end = true;

        return;
      }

      // if there is only one value in the schedule, but we did not get to the end in one go, then we need to determine the start point in order to do the bisection.

      // first identify if there is only one value in the schedule
      if (this->previous_bisect_value == arma::datum::inf)
      {
        // we will assume that we need to find an upper bound
        // perform a doubling routine, which we keep doing until we obtain an upper bound (max 300 iterations)

        if (this->current_bisect_value == 0.0)
          this->current_bisect_value = this->current_bisect_value + 0.00001;
        double new_bisect_value = 0.0;

        for (size_t i = 0; i < 300; ++i)
        {
          new_bisect_value = 2.0 * this->current_bisect_value;

          this->set_schedule_value(this->variable_names.back(), new_bisect_value);

          // Call SMC specific weight here (done for MCMC, just target for PMC).
          this->the_worker->the_smc->weight_for_adapting_sequence(index,
                                                                  current_state->back());
          current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

          this->current_score = (*this->criterion.get())(current_state->back());

          this->current_bisect_value = new_bisect_value;

          if (this->current_score >= 0.0)
          {
            break;
          }
        }

        if (this->schedules.back().size() > 1)
        {
          if (this->current_bisect_value < this->schedules.back()[1]) // don't think this can happen, but checking anyway
          {
            Rcpp::stop("Sequencer::find_next_target_bisection - first non-infinite value of schedule set too small.");
          }
        }

      }
      else
      {

        this->current_bisect_value = this->previous_bisect_value;
      }
    }

    this->previous_bisect_value = this->current_bisect_value;
    double next_value = this->schedules.back()[this->mileometer.back()];
    double bisect_size = abs(next_value - this->current_bisect_value) / 2.0;
    double current_direction = this->direction;
    double new_bisect_value = 0.0;
    double starting_value = this->current_bisect_value;
    // the last value whose score was not negative (the current target's, to
    // begin with)
    double safe_value = starting_value;

    for (size_t i = 0; i < this->number_of_bisections; ++i)
    {
      new_bisect_value = this->current_bisect_value + current_direction * bisect_size;

      bisect_size = bisect_size / 2.0;

      this->set_schedule_value(this->variable_names.back(), new_bisect_value);

      // Call SMC specific weight here (done for MCMC, just target for PMC).
      this->the_worker->the_smc->weight_for_adapting_sequence(index,
                                                              current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

      this->current_score = (*this->criterion.get())(current_state->back());

      current_direction = std::copysign(1.0, this->current_score) * this->direction;

      this->current_bisect_value = new_bisect_value;
      if (this->current_score >= 0.0)
        safe_value = new_bisect_value;

      if (this->current_score == 0.0)
      {
        break;
      }
    }

    // (C581) a last value that leaves no particle with positive weight (the
    // criterion jumps there: level sets whose particles are tied, which no
    // level splits) is not taken: the last value with a non-negative score
    // is. If that is the current target, no target can follow it, and the run
    // stops there (stuck), rather than collapsing or not moving.
    if (log_sum_exp(current_state->back().unnormalised_log_weights) == -arma::datum::inf)
    {
      this->current_bisect_value = safe_value;
      this->set_schedule_value(this->variable_names.back(), safe_value);
      this->the_worker->the_smc->weight_for_adapting_sequence(index,
                                                              current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
      this->current_score = (*this->criterion.get())(current_state->back());
      if (safe_value == starting_value)
      {
        this->stuck = true;
        inform_once("SMC: the next target could not be placed (no value of " + this->variable_names.back() +
                    " beyond the current one keeps any particle: e.g. level sets whose particles all have the same value); "
                    "the run stops at the current target.");
      }
    }

    this->schedule_difference = this->current_bisect_value - starting_value;
    this->previous_bisect_value = this->current_bisect_value;

    if ((this->direction * this->current_bisect_value >= this->direction * this->schedules.back()[this->mileometer.back()] - small_value))
    {
      this->mileometer.increment();
      if (this->hold_at_end && this->mileometer.at_start())
        this->held_at_end = true;
    }

    // Check if we went past the end.

  }

  void Sequencer::find_next_target_quantile(SMCOutput *current_state,
                                            const Index *index)
  {
    // for now, just move on to the next target in the list

    Rcpp::stop("Sequencer::find_next_target_quantile - not yet implemented.");
  }

  // new method:
  // sets desried ess via looking at current and last particle sets (based on \pi_t/\pi_t+1)
  // does bisection with this target
  // should also work for generic?

  void Sequencer::subsample_find_next_target_bisection(SMCOutput *current_state,
                                                       const Index *index)
  {

    // see if we need to do the bisection

    this->set_schedule_value(this->variable_names.back(), this->current_bisect_value);

    // if we want to make this generic, need to hide the next two lines in a function that can have different choices

    // Tolerance for "the next schedule point has been reached": a tiny
    // fraction of the step to it from the previous point, at most 1. With no
    // previous point (the first point of the schedule, e.g. an importance
    // sampler's single target) the step is taken as 1: this used to read
    // schedules.back()[-1], outside the vector (B25).
    size_t schedule_position = this->mileometer.back();
    double schedule_step = 1.0;
    if (schedule_position > 0)
      schedule_step = std::abs(this->schedules.back()[schedule_position] - this->schedules.back()[schedule_position - 1]);
    double small_value = std::min(schedule_step, 1.0) * std::pow(0.5, 30.0);
    // if we have not just found a value for the parameter that is at one of the points in the schedule
    if (this->direction * this->current_bisect_value >= this->direction * this->schedules.back()[this->mileometer.back()] - small_value)
    {
      // check to see if we already reached the next point in the schedule

      this->the_worker->the_smc->subsample_weight_for_adapting_sequence(index,
                                                                        current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

      this->current_score = (*this->criterion.get())(current_state->back());
      if (this->current_score >= 0.0)
      {
        this->schedule_difference = this->schedules.back()[this->mileometer.back()] - this->previous_bisect_value; // this->schedules.back()[this->mileometer.back()-1];
                                                                                                                   // this->mileometer.increment();
        // The point just reached is where the next step starts (the next
        // schedule_difference, and the start of any bisection, are measured from it).
        this->previous_bisect_value = this->schedules.back()[this->mileometer.back()];
        this->set_schedule_parameters();

        return;
      }

      // if there is only one value in the schedule, but we did not get to the end in one go, then we need to determine the start point in order to do the bisection.

      // first identify if there is only one value in the schedule
      if (this->previous_bisect_value == arma::datum::inf) // change to checking for infinity
      {
        // we will assume that we need to find an upper bound
        // perform a doubling routine, which we keep doing until we obtain an upper bound (max 300 iterations)

        if (this->current_bisect_value == 0.0)
          this->current_bisect_value = this->current_bisect_value + 0.00001;
        double new_bisect_value = 0.0;

        for (size_t i = 0; i < 300; ++i)
        {
          new_bisect_value = 2.0 * this->current_bisect_value;

          this->set_schedule_value(this->variable_names.back(), new_bisect_value);

          // Call SMC specific weight here (done for MCMC, just target for PMC).
          this->the_worker->the_smc->subsample_weight_for_adapting_sequence(index,
                                                                            current_state->back());
          current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

          this->current_score = (*this->criterion.get())(current_state->back());

          this->current_bisect_value = new_bisect_value;

          if (this->current_score >= 0.0)
          {
            break;
          }
        }

        if (this->schedules.back().size() > 1)
        {
          if (this->current_bisect_value < this->schedules.back()[1]) // don't think this can happen, but checking anyway
          {
            Rcpp::stop("Sequencer::find_next_target_bisection - first non-infinite value of schedule set too small.");
          }
        }

      }
      else
      {

        this->current_bisect_value = this->previous_bisect_value;
      }
    }

    this->previous_bisect_value = this->current_bisect_value;
    double next_value = this->schedules.back()[this->mileometer.back()];
    double bisect_size = abs(next_value - this->current_bisect_value) / 2.0;
    double current_direction = this->direction;
    double new_bisect_value = 0.0;
    double starting_value = this->current_bisect_value;
    double safe_value = starting_value; // ((C587) as find_next_target_bisection)

    for (size_t i = 0; i < this->number_of_bisections; ++i)
    {
      new_bisect_value = this->current_bisect_value + current_direction * bisect_size;

      bisect_size = bisect_size / 2.0;

      this->set_schedule_value(this->variable_names.back(), new_bisect_value);

      // Call SMC specific weight here (done for MCMC, just target for PMC).
      this->the_worker->the_smc->subsample_weight_for_adapting_sequence(index,
                                                                        current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());

      this->current_score = (*this->criterion.get())(current_state->back());

      current_direction = std::copysign(1.0, this->current_score) * this->direction;

      this->current_bisect_value = new_bisect_value;
      if (this->current_score >= 0.0)
        safe_value = new_bisect_value;

      if (this->current_score == 0.0)
      {
        break;
      }
    }

    // (C581, C587) a value that leaves no particle is not taken (as in
    // find_next_target_bisection); none beyond the current target: stuck
    if (log_sum_exp(current_state->back().unnormalised_log_weights) == -arma::datum::inf)
    {
      this->current_bisect_value = safe_value;
      this->set_schedule_value(this->variable_names.back(), safe_value);
      this->the_worker->the_smc->subsample_weight_for_adapting_sequence(index,
                                                                        current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
      this->current_score = (*this->criterion.get())(current_state->back());
      if (safe_value == starting_value)
      {
        this->stuck = true;
        inform_once("SMC: the next target could not be placed (no value of " + this->variable_names.back() +
                    " beyond the current one keeps any particle); the run stops at the current target.");
      }
    }

    this->schedule_difference = this->current_bisect_value - starting_value;
    this->previous_bisect_value = this->current_bisect_value;

    if ((this->direction * this->current_bisect_value >= this->direction * this->schedules.back()[this->mileometer.back()] - small_value))
    {
      this->mileometer.increment();
    }

    // Check if we went past the end.

  }

  void Sequencer::subsample_find_next_target_quantile(SMCOutput *current_state,
                                                      const Index *index)
  {

    Rcpp::stop("Sequencer::find_next_target_quantile - not yet implemented.");
  }

  double Sequencer::progress_fraction(std::string &status) const
  {
    if (this->variable_names.empty() || this->schedules.empty() || this->schedules.back().empty())
      return -1.0;
    const std::string &name = this->variable_names.back();
    double current = this->schedule_parameters[name][0];
    std::ostringstream text;
    text << name << " = " << current;
    status = text.str();
    double start = this->schedules.back().front();
    double end = this->schedules.back().back();
    if (std::isinf(start) || std::isinf(end) || std::isinf(current) || (start == end))
      return -1.0;
    double fraction = (current - start)/(end - start);
    return std::min(1.0, std::max(0.0, fraction));
  }

  bool Sequencer::check_termination()
  {
    // (ML4) held at the end: the run's end is decided elsewhere
    if (this->hold_at_end)
      return this->stuck;
    if (this->mileometer.at_start() || this->stuck)
      return true;
    else
    {
      if ((this->termination != NULL) && (this->termination->terminate(this->schedule_difference)))
        return true;
    }
    return false;
  }

  bool Sequencer::check_termination(double score)
  {
    if (this->mileometer.at_start() || this->stuck)
      return true;
    return (this->termination != NULL) && this->termination->terminate(score);
  }

  void Sequencer::set_next_with_parameter(const Parameters &parameters_in)
  {
    std::vector<double> new_schedule;
    new_schedule.reserve(2);
    new_schedule.push_back(this->schedules.back()[this->mileometer.back()]);
    new_schedule.push_back(parameters_in[this->variable_names.back()][0]);
    this->schedules.back() = new_schedule;
    this->mileometer.reset_final_dimension(2);
    if (this->schedules.back().back() >= this->schedules.back().front())
    {
      this->direction = 1.0;
    }
    else
    {
      this->direction = -1.0;
    }

    this->mileometer.increment();
    this->current_bisect_value = new_schedule[1];
  }

  void Sequencer::reset()
  {
    this->stuck = false;
    this->held_at_end = false;
    if (this->schedules.back().back() >= this->schedules.back().front())
    {
      this->direction = 1.0;
    }
    else
    {
      this->direction = -1.0;
    }

    this->set_initial_schedule_parameters();

    // Use epsilon_doubling in abc.r if we need help finding a maximum value to begin with.
  }
}

#ifndef SEQUENCER_H
#define SEQUENCER_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <string>
#include <vector>
#include "particles.h"
#include "mileometer.h"
#include "resampling_scheme.h"

namespace ilike
{

  class SMCCriterion;
  class SMCTermination;
  class SMCWorker;
  class SMCOutput;
  class Index;
  class ImportanceSampler;
  class SMCMCMCMove;
  class SMCGeneric;

  class Sequencer
  {
  public:
    Sequencer();
    virtual ~Sequencer();

    Sequencer(SMCWorker *the_worker_in,
              const std::vector<double> &schedule_in,
              const std::string &variable_in,
              size_t number_of_bisections_in,
              SMCCriterion *criterion_in = NULL,
              SMCTermination *termination_in = NULL);

    Sequencer(SMCWorker *the_worker_in,
              const std::vector<std::vector<double>> &schedules_in,
              const std::vector<std::string> &variable_names_in,
              size_t number_of_bisections_in,
              SMCCriterion *criterion_in = NULL,
              SMCTermination *termination_in = NULL);

    Sequencer(const Sequencer &another);
    Sequencer &operator=(const Sequencer &another);

    Sequencer(Sequencer &&another);
    Sequencer &operator=(Sequencer &&another);

    void find_desired_criterion(SMCOutput *current_state);
    // (DA4) the run's resampling scheme, given to the criterion (unique(U))
    void set_criterion_resampling_scheme(ResamplingScheme scheme_in);

    // The worker this sequencer weights through (after its SMC has been
    // copied, B29).
    void set_worker(SMCWorker *the_worker_in) { this->the_worker = the_worker_in; }

    // (AS10) the schedule of the first target (the start of the schedule),
    // where the initial particles are: a copy (the shared matrices are left
    // as they were). Before the first step the schedule's matrices already
    // hold the first target chosen, not the start.
    Parameters start_target_schedule();

    void find_next_target_bisection(SMCOutput *current_state,
                                    const Index *index);

    void find_next_target_quantile(SMCOutput *current_state,
                                   const Index *index);




    bool check_termination();
    // (NS-H) with the score given (a record's), not the schedule's change
    bool check_termination(double score);

    // Progress along the (last) schedule for a progress bar (dev/plan.md
    // 3.11): fraction in [0,1] of the way from its start to its end, or a
    // negative value when an end is infinite; status: "variable=value".
    double progress_fraction(std::string &status) const;

    void set_next_with_parameter(const Parameters &parameters_in);

    Parameters schedule_parameters;

    void reset();

    // (dev/plan.md 3.22 U4) parameters moved along the last schedule variable
    // t in [0, 1], from start to end (an annealed path between two points)
    // (L11) geometric: the parameters stay at start, with each end value beside
    // it (name + "_ilike_bridge_end", read by BridgeLikelihoodEstimator)
    void set_path(const std::vector<std::string> &names, const Parameters &start, const Parameters &end, bool geometric = false);
    // the last schedule variable's current value, and its first point; and
    // setting it (with a path's parameters following)
    double last_value() const { return this->schedule_parameters[this->variable_names.back()][0]; }
    double first_point() const { return this->schedules.back().front(); }
    // (OA1) a sequence variable with a schedule (last_value and first_point
    // may be called)
    bool has_schedule() const { return !this->variable_names.empty() && !this->schedules.empty() && !this->schedules.back().empty(); }
    void set_last_value(double value) { this->set_schedule_value(this->variable_names.back(), value); }
    // (ML4) after the schedule's last point, stay there (each later target
    // is the last point again) and never end the run by the schedule: for
    // an SMC whose run is ended by something else (SMCs-LVM's parameter
    // steps, which go on at power 1 after the annealing)
    void set_hold_at_end(bool hold) { this->hold_at_end = hold; }
    bool is_held_at_end() const { return this->held_at_end; }

  protected:
    void set_schedule_value(const std::string &name, double value);
    void apply_path();
    std::vector<std::string> path_names;
    Parameters path_start;
    Parameters path_end;
    bool path_geometric = false;

    friend ImportanceSampler;
    friend SMCMCMCMove; // (dev/plan.md 3.21 (c4): the schedule, for early stopping)
    friend SMCGeneric;  // (T1 stage c: several schedule variables per step, run_given)

    void setup(SMCWorker *the_worker_in,
               const std::vector<std::vector<double>> &schedules_in,
               const std::vector<std::string> &variable_names_in,
               size_t number_of_bisections_in,
               SMCCriterion *criterion_in,
               SMCTermination *termination_in);

    void set_initial_schedule_parameters();
    void set_schedule_parameters();

    void make_copy(const Sequencer &another);
    void make_copy(Sequencer &&another);

    // Creates a particular way of indexing some distributions.
    Mileometer mileometer;

    double current_bisect_value;
    double previous_bisect_value;

    // The back end of the vector contains the variable we will cycle over fastest.
    std::vector<std::vector<double>> schedules;
    std::vector<std::string> variable_names;
    std::vector<bool> use_final; // for each variable, if we reach the last value, do we set the parameters to use the final value, or the one at the beginning.
    double direction;            // does not need to be read in

    double current_score;

    double schedule_difference;

    size_t number_of_bisections;

    // info required to automatically determine target
    // so far, for EnKI-ABC only
    std::string scale_variable;
    bool find_scale;
    std::vector<std::string> scale_variables;

    // not stored here
    SMCWorker *the_worker;

    // stored here
    // owned (dev/plan.md 3.5, CH3)
    std::unique_ptr<SMCCriterion> criterion;
    std::unique_ptr<SMCTermination> termination;
    // (C581) the bisection found no next target (see find_next_target_bisection)
    bool stuck = false;
    // (ML4) see set_hold_at_end
    bool hold_at_end = false;
    bool held_at_end = false;
  };

  // (C5240) A sequence's own variable (the power of annealing(...), a level,
  // the share of the data) is set in every particle, over a variable of the
  // model with its name. own_sequence_names: the variables of the sequences of
  // those kinds (parameter(s, ...) and models(k, ...) are of the model's own
  // variables). refuse_sequence_names: stops if one is among those a draw gives
  std::vector<std::string> own_sequence_names(const std::vector<std::string> &types, const std::vector<std::string> &variables);
  void refuse_sequence_names(const std::vector<std::string> &sequence_names, const std::vector<std::string> &model_variables);
}

#endif

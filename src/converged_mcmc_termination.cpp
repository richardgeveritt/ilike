#include "converged_mcmc_termination.h"
#include "particle.h"

namespace ilike
{

ConvergedMCMCTermination::ConvergedMCMCTermination()
:MCMCTermination()
{
}

ConvergedMCMCTermination::ConvergedMCMCTermination(double tolerance_in, size_t max_number_of_iterations_in)
:MCMCTermination(), tolerance(tolerance_in), max_number_of_iterations(max_number_of_iterations_in)
{
}

ConvergedMCMCTermination::~ConvergedMCMCTermination()
{
}

ConvergedMCMCTermination::ConvergedMCMCTermination(const ConvergedMCMCTermination &another)
:MCMCTermination(another)
{
  this->make_copy(another);
}

void ConvergedMCMCTermination::operator=(const ConvergedMCMCTermination &another)
{
  if (this == &another)
    return;
  MCMCTermination::operator=(another);
  this->make_copy(another);
}

MCMCTermination* ConvergedMCMCTermination::duplicate() const
{
  return new ConvergedMCMCTermination(*this);
}

void ConvergedMCMCTermination::make_copy(const ConvergedMCMCTermination &another)
{
  this->tolerance = another.tolerance;
  this->max_number_of_iterations = another.max_number_of_iterations;
  this->counter = another.counter;
  this->output = another.output;
}

void ConvergedMCMCTermination::set_parameters(StandardMCMCOutput* mcmc_output)
{
  this->output = mcmc_output;
  this->counter = mcmc_output->get_iteration_counter_pointer();
}

bool ConvergedMCMCTermination::terminate()
{
  // without the current state: the iterations' limit only
  bool stop = (*this->counter >= this->max_number_of_iterations);
  if (stop)
    *this->counter = 0;
  return stop;
}

bool ConvergedMCMCTermination::terminate(const Particle &current)
{
  bool stop = (*this->counter >= this->max_number_of_iterations);
  if (!stop && (*this->counter > 0) && (current.move_state != NULL))
  {
    bool found = false, small = true;
    for (const std::string &key : current.move_state->get_vector_variables())
      if (key.rfind("ilike_optimiser_", 0) == 0)
      {
        const arma::mat &state = (*current.move_state)[key];
        if (state.n_elem < 3)
          continue;
        found = true;
        // (E) element 3 = 2: an exact optimiser's line search found no step
        // that raises the objective (the optimum as far as it can be found)
        const bool stalled = (state.n_elem > 3) && (state(3) == 2.0);
        if (!(state(2) < this->tolerance) && !stalled)
          small = false;
      }
    stop = found && small;
  }
  if (stop)
    *this->counter = 0;
  return stop;
}

}

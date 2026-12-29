#include "pdmp_mcmc_output.h"
#include "hooks.h"

namespace ilike
{
PDMPMCMCOutput::PDMPMCMCOutput()
:MoveOutput()
{
}

PDMPMCMCOutput::~PDMPMCMCOutput()
{
  
}

//Copy constructor for the PDMPMCMCOutput class.
PDMPMCMCOutput::PDMPMCMCOutput(const PDMPMCMCOutput &another)
:MoveOutput(another)
{
  this->make_copy(another);
}

void PDMPMCMCOutput::operator=(const PDMPMCMCOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  MoveOutput::operator=(another);
  this->make_copy(another);
}

MoveOutput* PDMPMCMCOutput::duplicate() const
{
  return( new PDMPMCMCOutput(*this));
}

void PDMPMCMCOutput::make_copy(const PDMPMCMCOutput &another)
{
  this->dummy = another.dummy;
}

Particle& PDMPMCMCOutput::back()
{
  return dummy;
}

Particle PDMPMCMCOutput::back() const
{
  return dummy;
}

std::vector<Parameters> PDMPMCMCOutput::get_vector_of_parameters() const
{
  ilike::stop("PDMPMCMCOutput::get_vector_of_parameters() - not written yet.");
}

void PDMPMCMCOutput::write_vector_points(const std::vector<std::string> &variables,
                                         std::ofstream &file_stream,
                                         std::shared_ptr<Transform> transform) const
{
  
}

void PDMPMCMCOutput::write_any_points(const std::vector<std::string> &variables,
                                      std::ofstream &file_stream) const
{
  
}

arma::mat PDMPMCMCOutput::get_matrix_of_vector_points(const std::vector<std::string> &variables,
                                                       std::shared_ptr<Transform> transform) const
{
  return arma::mat();
}

void PDMPMCMCOutput::write_factors(const std::string &directory_name,
                                   const std::string &index) const
{
  
}

void PDMPMCMCOutput::write_ensemble_factors(const std::string &directory_name,
                                            const std::string &index) const
{
  
}

size_t PDMPMCMCOutput::length() const
{
  ilike::stop("PDMPMCMCOutput::length - not written yet.");
}

void PDMPMCMCOutput::close_ofstreams()
{
}

Parameters PDMPMCMCOutput::get_current_algorithm_parameters() const
{
  return Parameters();
}
}

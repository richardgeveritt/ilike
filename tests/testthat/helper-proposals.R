run_mcmc_fixture <- function(model, algorithm, results_name, initial_values,
                             constants = list(), seed = 2, ...)
{
  # MCMC with the model and algorithm in two files from inst/extdata; further
  # arguments go to MCMC()
  filenames = system.file("extdata", c(model, algorithm), package = "ilike")
  recipe = ilike::compile(filenames, constants = constants)
  ilike::MCMC(recipe, results_name = results_name, seed = seed,
              initial_values = list(initial_values),
              constants = constants, ...)
  ilike::load_mcmc_output(results_name)
}

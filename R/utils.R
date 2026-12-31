utils::globalVariables(c(
  "Dimension",
  "ParameterName"
))

#' Gets a seed for random number generation.
#'
#' The seed that a run takes when it is given none, made from the time: another at each call.
#'
#' @return A whole number below 2^53, which R holds exactly.
#' @export
rdtsc_seed <- function()
{
  return(default_seed())
}


log_sum_exp <- function(x){
  xmax = which.max(x)
  if (sum(xmax)==0)
  {
    -Inf
  }
  else
  {
    result = log1p(sum(exp(x[-xmax]-x[xmax])))+x[xmax]
    if (is.nan(result))
    {
      -Inf
    }
    else
    {
      result
    }
  }
}


stratified_resample_u<-function(log_weights,u)
{
  norm_log_weights = log_weights - log_sum_exp(log_weights)
  P = length(norm_log_weights)
  W = exp(norm_log_weights)
  cw = cumsum(W / sum(W))
  n = length(W)
  u = u/n
  v = u + (0:(n-1))/n

  j = 1
  indices = matrix(0,n)
  for (i in 1:n)
  {
    while(cw[j] < v[i])
    {
      j = j+1
    }
    indices[i] = j
  }

  return(indices)
}


stratified_resample<-function(log_weights)
{
  n = length(log_weights)
  u = stats::runif(n,0,1)/n
  return(stratified_resample_u(log_weights,u))
}


# can take unnormalised weights
ess <- function(log_weights)
{
  the_ess = exp(2*log_sum_exp(log_weights) - log_sum_exp(2*log_weights))

  if (is.nan(the_ess))
  {
    return(0)
  }
  else
  {
    return(the_ess)
  }
}


cess <- function(normalised_log_weights, log_incremental_weights)
{
  if (all(log_incremental_weights==-Inf))
  {
    return(0)
  }
  else if (all(log_incremental_weights==Inf))
  {
    return(length(log_incremental_weights))
  }
  else
  {
    return(exp(log(length(log_incremental_weights)) + 2*(log_sum_exp(normalised_log_weights + log_incremental_weights)) - log_sum_exp(normalised_log_weights + 2*log_incremental_weights)))
  }
}


make_results_directory <- function(results_name,results_path)
{
  if (!dir.exists(results_path))
  {
    stop(paste("Directory ",results_path," does not exist.",sep=""))
  }

  if (grepl("^(/|~|[A-Za-z]:[/\\\\])", results_name))
    stop("results_name is the name of a folder made in results_path, not a path: give results_path = \"", dirname(results_name),
         "\", results_name = \"", basename(results_name), "\".", call. = FALSE)

  # Check if path/name exists: if not, create it; if yes, check if we want to replace it.
  results_directory = paste(results_path,"/",results_name,sep="")
  if (dir.exists(results_directory))
  {
    if (interactive())
    {
      if (utils::askYesNo(paste("Results directory ",results_directory," already exists.\nDo you want to delete this directory just for the sake of getting some new results?\nCAUTION: this operation is not reversible!",sep="")))
      {
        unlink(results_directory, recursive=TRUE)
        dir.create(results_directory)
      }
      else
      {
        stop("Exiting.")
      }
    }
    else
    {
      stop(paste("Results directory ",results_directory," already exists - cannot overwrite.",sep=""))
    }
  }
  else
  {
    dir.create(results_directory)
  }

  # if the calling function stops before anything is written, the empty folder is
  # removed (left behind, it stopped the corrected call: "already exists")
  made = results_directory
  do.call(on.exit, list(bquote(if (length(list.files(.(made))) == 0) unlink(.(made), recursive = TRUE)), add = TRUE), envir = parent.frame())

  results_directory = paste(results_directory,"/ilike",sep="")
  return(results_directory)
}

# A run's seed: the one given, or a new one. A model that draws in R (functions in
# R, or C++ that uses R's generator) also has R's generator set from it, so that the
# run can be repeated. For other models R's generator is left as it is.
seed_run = function(recipe, seed)
{
  if (is.null(seed))
    seed = default_seed()
  else if (!is.numeric(seed) || (length(seed) != 1) || !is.finite(seed))
    stop("seed is one whole number.", call. = FALSE)
  if (draws_in_r(recipe))
    set.seed(r_seed(seed))
  seed
}

# An argument that R has not evaluated yet, evaluated with R's generator set from the
# run's seed: starting values drawn in the call, as in MCMC(..., initial_values =
# list(list(theta = rnorm(1))), seed = 1), are then the same each time. R's generator is
# put back as it was. (A model that draws in R has had it set by seed_run().)
evaluate_with_seed = function(recipe, seed, argument)
{
  if (!draws_in_r(recipe))
  {
    saved = globalenv()[[".Random.seed"]]
    on.exit(if (is.null(saved)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", saved, envir = globalenv()))
    set.seed(r_seed(seed))
  }
  argument
}

# (compile() settles it for a file in the ilike language)
draws_in_r = function(recipe)
{
  known = recipe[["draws_in_r"]]
  if (is.null(known)) recipe_uses_r_functions(recipe) else known
}

# Whether C++ in a model file draws from R's generator and not from the run's:
# R's own functions (R::rnorm), Rcpp's (Rcpp::rnorm(n, ...), also without the Rcpp::,
# told from ilike's rnorm(rng, ...) by its first argument), and Armadillo's (arma::randn),
# which in R are R's. A C++ matter of R alone: elsewhere there is no such generator.
cpp_draws_in_r = function(code)
{
  code = paste(code, collapse = "\n")
  if (!nzchar(code))
    return(FALSE)
  code = gsub("//[^\n]*", " ", gsub("(?s)/[*].*?[*]/", " ", code, perl = TRUE))
  distributions = "r(norm|unif|gamma|beta|exp|binom|pois|t|f|chisq|nchisq|cauchy|geom|hyper|logis|lnorm|nbinom|nbinom_mu|weibull|wilcox|signrank)"
  # (plain text first: the patterns take longer, and most models have none of these)
  named = any(vapply(c("R::", "Rf::", "Rcpp::", "RcppArmadillo::", "rand", "rnd", "unif_index", "shuffle"), grepl, NA, x = code, fixed = TRUE))
  if (named && (grepl(paste0("(?<![A-Za-z0-9_])(R|Rf|Rcpp)::", distributions, "\\s*\\("), code, perl = TRUE) ||
      grepl("(?<![A-Za-z0-9_])((Rcpp|RcppArmadillo)::sample|(R::)?(unif_rand|norm_rand|exp_rand|R_unif_index))\\s*\\(", code, perl = TRUE) ||
      grepl("(?<![A-Za-z0-9_])(rand[uni]|randg|randperm|mvnrnd|chi2rnd|i?wishrnd|sprand[un])\\s*(<[^>]*>)?\\s*\\(|fill::rand[un]\\b|arma::shuffle\\s*\\(", code, perl = TRUE)))
    return(TRUE)
  # a call without a namespace. ilike's has a generator as its first argument; Rcpp's a
  # number or a name, how many to draw. (Anything else, such as the declaration of a
  # function of that name, is left.) The generators' names are found first, and are
  # nearly always the one name rng.
  generators = unique(regmatches(code, gregexpr("(?<=RandomNumberGenerator)[ &]+[A-Za-z_][A-Za-z0-9_]*", code, perl = TRUE))[[1]])
  generators = paste(gsub("[ &]", "", generators), collapse = "|")
  grepl(paste0("(?<![A-Za-z0-9_:.])", distributions, "\\s*\\(\\s*", if (nzchar(generators)) paste0("(?!(", generators, ")\\s*[,)])"),
               "[A-Za-z0-9_.]+\\s*[,)]"), code, perl = TRUE)
}

# R's seed from an algorithm's seed: its first nine digits. The seed is
# written without scientific notation: as.character() writes a number with
# few significant digits (a clock reading ending in zeros, as from a coarse
# clock when no seed is given) as e.g. "1.234567e+12", whose first nine
# characters are not a number, and set.seed() then failed.
r_seed = function(seed)
{
  as.numeric(substr(format(seed, scientific = FALSE, trim = TRUE), 1, 9))
}

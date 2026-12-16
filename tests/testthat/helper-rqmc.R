# The AR(1) state-space model shared by the quasi-random number tests of the
# ensemble Kalman filter and the particle filter (test-enkf-rqmc.R,
# test-pf-rqmc.R; dev/algorithms/kalman.md QM-2).

rqmc_ar1_file = function(dir, prior = "norm(0, 1)", n = 50)
{
  set.seed(4); x = numeric(n); x[1] = rnorm(1)
  for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(n), 3)
  f = file.path(dir, "ar1.ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", paste0("  x ~ ", prior),
               "  transition x = linear_gaussian(matrix = 0.7, covariance = 0.5)",
               "  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = 1)",
               paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"), f)
  f
}

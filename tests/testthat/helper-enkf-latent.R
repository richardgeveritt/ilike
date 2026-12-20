# The latent-observation models shared by test-enkf-latent.R and
# test-enkf-smoother.R (dev/algorithms/kalman.md QM-12, QM-13).

# a Gaussian data model through the latent layer: z ~ N(w, 0.5^2), w ~ N(x, 0.25),
# so the model is linear-Gaussian and the Kalman filter gives the exact
# likelihood (z = x + noise of variance 0.5)
enkf_latent_gaussian = function(d, n = 20, path = "")
{
  set.seed(7); x = numeric(n); x[1] = rnorm(1); for (t in 2:n) x[t] = 0.7*x[t - 1] + rnorm(1, 0, sqrt(0.5))
  z = round(x + rnorm(n, 0, sqrt(0.5)), 3)
  time = c(paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
           "             time_difference = dt, time_step = 1, predictions_per_update = 1)")
  writeLines(c("data { vector z }", "model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = 0.7, covariance = 0.5)",
               "  factor obs = linear_gaussian(data = w, state = x, matrix = 1, covariance = 0.25)", "  z ~ norm(w, 0.5)", time, "}"),
             file.path(d, "inner_gaussian.ilike"))
  m = P = mp = Pp = numeric(n); ll = 0
  for (t in 1:n) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = 0.7*m[t - 1]; Pp[t] = 0.49*P[t - 1] + 0.5 }
    ll = ll + dnorm(z[t], mp[t], sqrt(Pp[t] + 0.5), log = TRUE)
    K = Pp[t]/(Pp[t] + 0.5); m[t] = mp[t] + K*(z[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (n - 1):1) { J = P[t]*0.7/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  list(z = z, log_likelihood = ll, smoothed_mean = ms, smoothed_variance = Ps, n = n)
}

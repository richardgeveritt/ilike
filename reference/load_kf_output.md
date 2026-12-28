# Loading Kalman filter output into R memory.

The output of
[`KF`](https://richardgeveritt.github.io/ilike/reference/KF.md) is not a
sample: at each time the filter's distribution of the state is Gaussian,
so its means and standard deviations are loaded.

## Usage

``` r
load_kf_output(results_directory)
```

## Arguments

- results_directory:

  The folder in which the results are stored.

## Value

A data frame with one row for each element of the state at each time:
Target (the time's number, from 1), TargetParameters (the values of the
time variables there), NormalisingConstant (the log marginal likelihood
of the data up to this time), ParameterName and Dimension (the element
of the state), Mean and SD (of the filtering distribution, given the
data up to this time), and PredictedMean and PredictedSD (given the data
before it). Its attribute covariances is a list with the filtering
covariance matrix of the whole state at each time.

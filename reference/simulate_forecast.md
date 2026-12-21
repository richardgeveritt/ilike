# Draw from a prequential model's one-step-ahead forecast.

Calls the forecast of a factor `sbi(..., forecast = f, ...)` (a
simulator drawing one row at a time) from R: `n` draws of row `t` of its
data variable, given the data, at each point. With the history of a
sequential decision problem in the data (the states so far and the
actions taken, the action just chosen included), row `t` one beyond the
last state forecasts the next state; it also gives posterior predictive
forecasts of any prequential model.

## Usage

``` r
simulate_forecast(
  recipe,
  parameters,
  t,
  data = NULL,
  n = 1,
  factor = NULL,
  seed = NULL
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or an ilike file.

- parameters:

  One point (a named list of the parameters' values), or a list of
  points such as `smc_draws` gives.

- t:

  The row forecast (numbered from 1); the forecast reads the rows before
  it.

- data:

  (optional) A named list of data variables replacing the recipe's
  (default: the recipe's data).

- n:

  (optional) The number of draws at each point (default 1).

- factor:

  (optional) The factor, by name or number from 1 (default: the only
  factor with a forecast).

- seed:

  (optional) The seed for the random number generator.

## Value

For one point, an `n` x d matrix (one draw of the row per row); for a
list of points, a list of them.

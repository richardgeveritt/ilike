# Checks stored as data

Each folder is one check: a model file with its algorithm sections, and `check.json`, which names the runs and the values expected of them. They hold no R code (except the models that call functions of a host language), so any front end of ilike can run them. R's runner is `../test-checks.R`; `core/run_checks.cpp` runs them without R. A folder's `README.md`, where there is one, says what the check shows, where its reference comes from and why its tolerance is what it is.

No reference value comes from ilike itself. A check that fails is a fault in the check or in the package: find out which. Do not widen a tolerance or change a reference to make it pass.

## The top of check.json

| Field | Meaning |
|---|---|
| `format` | the number of this form, 1; a runner refuses a higher one. Absent: 1 |
| `description` | one sentence |
| `file` | the model file; absent when every run is a `helper_` function |
| `slow` | true: run nightly only |
| `needs` | what the host must have: `"r"`, `"python"`, `"julia"`. A runner without it skips the check |
| `runs` | the runs, in order |
| `expect` | expectations added to those of every run |

## A run

| Field | Meaning |
|---|---|
| `function` | an entry (`MCMC`, `IS`, `KF`, ...), an evaluation (`evaluate_...`) or a helper with no model (`helper_...`) |
| `algorithm`, `seed` | the section of the file; the seed. A run with no `seed` is of a function that takes none |
| `constants` | values for the file's constants; those of an imported file are an object under the import's name |
| `initial_values` | one start (an object), or a list with one object for each chain |
| `expect` | the expectations below |
| `error` | in place of `expect`: part of the message of a call that must be refused, when compiling or running |
| `message`, `warning` | part of a message, or a warning, that the run must give beside its result |
| `name` | a name for later runs of the same check to refer to |
| `identical_to`, `differs_from` | an earlier run's name: what the two return and store (all but the seconds taken) is exactly equal, or is not |

Numbers are written as a number, a list (a vector) or, for a matrix, `{"rows": 2, "columns": 3, "by_columns": [...]}`.

The evaluations, with their inputs. All take `parameters` (a value for each variable) unless it says otherwise; `factors` are numbers from 1, and all factors are used when it is absent.

| Function | Further inputs | Returns |
|---|---|---|
| `evaluate_log` | `factors` | the log density |
| `evaluate_gradient` | `variable`, `factors` | the gradient, in the variable's shape |
| `evaluate_hessian` | `variables`, `factors` | the second derivatives in the variables stacked in that order, each by columns |
| `evaluate_gradients_at_points` | `variable`, `points` (one per row), `factors` (absent: those of the likelihood) | `points`, `gradients` |
| `evaluate_data` | no `parameters` | the data, by name |
| `evaluate_terms` | `factors` (one) | the terms of that factor |
| `evaluate_predictive_score` | `parameters_list`, `log_weights`, `factors` (one), `draws` (for each point), `data` (the test data); no `parameters` | the score |
| `evaluate_forward_backward` | | `log_likelihood`, `filtering`, `smoothing`, `viterbi` |
| `evaluate_simulate_forecast` | `time`, `draws` | one draw per row |
| `evaluate_simulate_unnormalised` | `variable`, `draws` | one draw per row |
| `helper_pareto_k_hat`, `helper_pareto_smooth_log_weights` | `arguments`: `log_weights`; no `parameters` | the shape k; the smoothed log weights |

## An expectation

Every value has an absolute `tolerance` and a `source`. The means, variances, entries and shapes of what a run stored are computed by the core (`src/results_quantities.h`), so that every runner compares the same numbers. `quantity` is one of:

- `log_evidence`: the number a run returns.
- `value`: what an evaluation or an entry returns: a number, a vector or a matrix. `name` picks one part of a list; a list of names is a path.
- `mean`, `variance`: of `element` (from 1) of `variable`. For weighted points, over the last target, with the stored weights; for chains, over every stored iteration of every chain; for pairs of coupled chains, with their signed weights. `nesting_level` and `factor` pick the points of an algorithm run inside another, at the last target of both. With `name` and no `variable`: over the first index of a returned array, where `element` counts the other indices by columns.
- `table`: the shape of the table `table`: its `columns` in order, its number of `rows` (left out when it is random) and some of its `attributes`.
- `entry`: the one entry of `column` in the row of `table` that `where` picks. A text must be equal.

The tables: `output` (points, particles or ensemble members), `filter` (the Kalman filter's means), `pairs` (coupled chains), `adaptation`, `adaptation_final`, `skeleton`, `diagnostics`, `tuning`, `inner_particles`.

## A tolerance that holds a random value

Runs are repeatable, so a check passes or fails always; the tolerance matters when a change alters the order of the random numbers. Make it four to six standard deviations, found over several seeds: less fails by chance, and much more finds nothing.

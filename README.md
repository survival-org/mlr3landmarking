# mlr3landmarking

Landmarking and longitudinal-summary pipeline operators for the
[mlr3proba](https://github.com/mlr-org/mlr3proba) survival ecosystem.

The package provides `mlr3pipelines` operators and pipeline constructors for
landmark-based survival prediction. It supports optional summaries of
longitudinal data as random effects, mean values, last values, or functional
principal component scores, followed by a survival learner. Optional preprocessing PipeOps can be composed with the survival learner
using `%>>%` and `as_learner()`.

At a chosen landmark time, subjects must be under observation and event-free.
The default `cohort_action = "error"` reports subjects who would be excluded;
use `prepare_landmark_cohort()` before resampling to define the cohort first,
or set `cohort_action = "filter"` to filter within the pipeline with a warning.
Remaining survival times are rebased to the landmark time.
## Pipeline operators

| Dictionary key | Class | Input and purpose |
|---|---|---|
| `landmark_tfd` | `PipeOpLandmark` | Survival task with functional (`tfd`) features; applies landmarking and truncates curves when TFD processing is enabled. |
| `landmark_long` | `PipeOpLandmarkLong` | Survival task plus a separate longitudinal table; filters measurements to the landmark. |
| `random_effect_tfd` | `PipeOpRandomEffect` | Survival task with TFD features; adds subject-level random intercept and slope features. |
| `random_effect_long` | `PipeOpRandomEffectLong` | Survival task plus a Long table; adds subject-level random intercept and slope features. |
| `mean_value_tfd` | `PipeOpMeanValueTFD` | Survival task with TFD features; adds one mean-value feature per functional feature. |
| `mean_value_long` | `PipeOpMeanValueLong` | Survival task plus a Long table; adds one mean-value feature per selected longitudinal feature. |
| `last_value_tfd` | `PipeOpLastValueTFD` | Survival task with TFD features; adds the last observed value per functional feature. |
| `last_value_long` | `PipeOpLastValueLong` | Survival task plus a Long table; adds the last observed value per selected longitudinal feature. |
| `functional_pca_tfd` | `PipeOpFunctionalPcaTFD` | Survival task with TFD features; extracts functional principal component scores, with optional interpolation. |
| `functional_pca_long` | `PipeOpFunctionalPcaLong` | Survival task plus a Long table; converts selected measurements to functional curves and extracts FPCA scores. |

## Pipeline constructors

- `pipeline_landmark_surv_tfd()` uses functional data stored in the task.
- `pipeline_landmark_surv_long()` uses a separate longitudinal table.

Both constructors allow an optional `summary_op`. Set `graph_learner = TRUE`
to return a trainable GraphLearner. To add preprocessing steps, compose them
with the survival learner and pass the resulting GraphLearner as `learner`.
By default, `cohort_action = "error"` makes the landmark operator stop and
list the subject IDs that would be removed. Set
`cohort_action = "filter"` to retain those subjects' existing filtering
behavior with a warning.

For resampling or benchmarking, prepare the landmark cohort before splitting:

```r
pipeline = pipeline_landmark_surv_long(
  learner = as_learner(
    po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
  ),
  long = long,
  landmark_time = 2,
  long_features = "marker",
  min_points = 2L,
  drop_empty = TRUE,
  summary_op = po("last_value_long", feature_cols = "marker"),
  graph_learner = TRUE
)

task_cohort = prepare_landmark_cohort(task, pipeline)
split = partition(task_cohort, ratio = 0.8)
pipeline$train(task_cohort, row_ids = split$train)
prediction = pipeline$predict(task_cohort, row_ids = split$test)
```

## Convert Long data to TFD columns

`long_to_tfd_data()` converts selected numeric measurements from a Long table
into irregular TFD feature columns and adds them to a copy of the baseline
table. It preserves all baseline rows in their original order, including
subjects without valid measurements for a selected feature. It returns a
data.table; create the `TaskSurv` explicitly afterwards:

```r
task_data = long_to_tfd_data(
  baseline = baseline,
  long = long,
  long_time_col = "fuptime",
  features = c("marker_a", "marker_b")
)

task = TaskSurv$new(
  id = "survival_tfd",
  backend = task_data,
  time = "time",
  event = "event"
)
task$col_roles$group = "id"
task$col_roles$feature = setdiff(task$col_roles$feature, "id")
```

If `features = NULL`, numeric Long columns other than the ID and measurement
time columns are selected automatically. Missing or non-finite measurements
are omitted from the curves. See `?long_to_tfd_data` for all arguments and
validation rules.

## Summary methods and measurement requirements

The following summary methods are available for both supported data formats:

- `random_effect_tfd` / `random_effect_long` add subject-specific random intercepts and slopes.
- `mean_value_tfd` / `mean_value_long` add the mean of the observed values for each feature.
- `last_value_tfd` / `last_value_long` add the last observed value for each feature.
- `functional_pca_tfd` / `functional_pca_long` replace curves with FPCA scores. Interpolation can be enabled and configured with `grid`; `n_components` controls the number of scores per feature.

Pass one summary operator through `summary_op`. For example:

```r
summary_op = po("functional_pca_tfd",
  interpol = TRUE,
  grid = "minmax",
  n_components = 2L
)
```

The summary operators process each longitudinal feature separately.
`min_points` specifies the minimum number of valid measurements required for a
subject and feature. With `drop_empty = TRUE`, subjects that do not meet this
requirement are excluded from the prepared cohort. With `drop_empty = FALSE`,
they remain and affected summary features can be `NA`; an imputation PipeOp
can be composed before the survival learner with `%>>%`. If `summary_op = NULL`,
no longitudinal summary is computed: TFD features are removed, and the separate
Long table is not used. `prepare_landmark_cohort()` applies the configured
eligibility rules without rebasing follow-up times or transforming trajectories.

## Installation

```r
# install.packages("pak")
pak::pak("survival-org/mlr3landmarking")
```

## Status

Early development. The operators come from a student project and have not yet
been validated on real data; interfaces will change.

## Authorship

The landmarking and random-effect pipeline operators were originally
implemented by **Rudolf Schwaab** as a student project at the Department of
Statistics, LMU Munich, inside a fork of `mlr3proba`. This repository ports
that work into a standalone add-on package with `mlr3proba` as a dependency,
preserving the original commit history and authorship. The package
infrastructure, theory and benchmarking are being developed by
**Leo Pitzer** as part of his Bachelor's thesis.

## License

LGPL-3, following `mlr3proba`.

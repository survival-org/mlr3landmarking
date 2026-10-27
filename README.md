# mlr3landmarking

Landmarking and random-effect pipeline operators for the
[mlr3proba](https://github.com/mlr-org/mlr3proba) survival ecosystem.

The package provides `mlr3pipelines` operators for landmark-based survival
prediction. At a chosen landmark time, subjects who are still at risk are
retained and their remaining follow-up time is rebased. A longitudinal summary
is optional: random effects are one available way to summarize measurements
observed up to the landmark.

## Pipeline operators

| Dictionary key | Class | Input and purpose |
|---|---|---|
| `landmark_tfd` | `PipeOpLandmark` | Survival task with functional (`tfd`) features; applies landmarking and truncates curves when TFD processing is enabled. |
| `landmark_long` | `PipeOpLandmarkLong` | Survival task plus a separate longitudinal table; filters measurements to the landmark. |
| `random_effect_tfd` | `PipeOpRandomEffect` | Survival task with TFD features; adds subject-level random intercept and slope features. |
| `random_effect_long` | `PipeOpRandomEffectLong` | Survival task plus a Long table; adds subject-level random intercept and slope features. |

## Pipeline constructors

- `pipeline_landmark_surv_tfd()` uses functional data stored in the task.
- `pipeline_landmark_surv_long()` uses a separate longitudinal table.

Both constructors allow an optional `summary_op` and optional task-to-task
PipeOps through `ops`. Set `graph_learner = TRUE` to return a trainable
GraphLearner.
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

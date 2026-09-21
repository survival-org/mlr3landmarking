# mlr3landmarking

Landmarking and random-effect pipeline operators for the
[mlr3proba](https://github.com/mlr-org/mlr3proba) survival ecosystem.

The package provides `mlr3pipelines` operators for dynamic prediction by
landmarking: a survival task is cut at a landmark time, longitudinal
(functional) covariate histories are summarised up to that time, and
subject-level random effects estimated from those histories are added as
features. A ready-made pipeline combines both steps into a graph learner.

## Pipeline operators

| Dictionary key | Class | Purpose |
|---|---|---|
| `landmark` | `PipeOpLandmark` | Cut a survival task at a landmark time |
| `landmark_long` | `PipeOpLandmarkLong` | Landmarking with longitudinal data as a separate input |
| `random_effect` | `PipeOpRandomEffect` | Subject-level random effects as features |
| `random_effect_long` | `PipeOpRandomEffectLong` | Random effects from a separate longitudinal input |
| `landmark_randomeffects_surv` | pipeline | Landmarking + random effects as a graph learner |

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

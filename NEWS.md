# mlr3landmarking (development version)

* Added `long_to_tfd_data()` to convert longitudinal measurements into
  TFD columns while preserving the baseline rows and their order. The
  function returns a data.table; callers create the task explicitly.

* Removed the `ops` argument from both pipeline constructors. Compose optional
  preprocessing PipeOps with the survival learner using `%>>%` and pass the
  resulting GraphLearner through `learner`.

* Ported the landmarking and random-effect `PipeOp`s and the combined pipeline
  from Rudolf Schwaab's `mlr3proba` fork into a standalone add-on package, with
  the original commit history preserved.
* Added package infrastructure: `DESCRIPTION`, registration hooks for the
  `mlr3pipelines` dictionaries, `testthat` setup and `R-CMD-check` on CI.
* Removed a leftover `browser()` call in `PipeOpRandomEffect$.prep_tables()`
  that aborted `$train()` in non-interactive sessions.
* Added landmarking pipelines for TFD and separate longitudinal data. Both
  pipelines support an optional summary operator and optional task-to-task
  PipeOps before the survival learner.
* Added mean-value, last-value and functional-PCA summary operators for both
  TFD and longitudinal data.
* Added optional interpolation to the functional-PCA operators, with
  configurable grids and numbers of components. Functional-PCA and interpolation 
  are based on the mlr3fda package.
* Applied `min_points` separately to each longitudinal feature. With
  `drop_empty = FALSE`, subjects below the threshold can be retained with
  missing summary features for downstream handling.
* Expanded the operator and pipeline documentation with usage examples.
* Added `prepare_landmark_cohort()` to select eligible subjects before
  resampling or benchmarking. Landmark pipelines now default to
  `cohort_action = "error"` and report the IDs excluded by risk-set or
  `min_points` requirements. Set `cohort_action = "filter"` to filter within
  the pipeline with a warning.

* Preserved original task row IDs when landmarking, summary, and FPCA PipeOps
  update or filter tasks, so pipeline predictions can be matched to their
  input task rows.
* Deep-cloned fitted FPCA and interpolation PipeOps stored inside the
  functional-PCA operators, preventing cloned trained operators from sharing
  mutable fitted state.
* Made prediction-time cohort exclusions explicit. With
  `cohort_action = "error"`, exclusions report the affected subject IDs; with
  `cohort_action = "filter"`, a warning reports that predictions omit subjects.
  Use `prepare_landmark_cohort()` before resampling or benchmarking to define
  the cohort consistently.
* Changed `ops` in the landmark pipeline constructors to accept an optional
  task-to-task Graph composed with `%>>%`; use `NULL` when no extra
  operators are needed.

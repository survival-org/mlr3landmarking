# mlr3landmarking (development version)

* Ported the landmarking and random-effect `PipeOp`s and the combined pipeline
  from Rudolf Schwaab's `mlr3proba` fork into a standalone add-on package, with
  the original commit history preserved.
* Added package infrastructure: `DESCRIPTION`, registration hooks for the
  `mlr3pipelines` dictionaries, `testthat` setup and `R-CMD-check` on CI.
* Known gap: the three ported tests are skipped unless `{pencal}` is installed,
  so the operators are not yet covered by executed tests.

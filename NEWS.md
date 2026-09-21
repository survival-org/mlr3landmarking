# mlr3landmarking (development version)

* Ported the landmarking and random-effect `PipeOp`s and the combined pipeline
  from Rudolf Schwaab's `mlr3proba` fork into a standalone add-on package, with
  the original commit history preserved.
* Added package infrastructure: `DESCRIPTION`, registration hooks for the
  `mlr3pipelines` dictionaries, `testthat` setup and `R-CMD-check` on CI.
* Removed a leftover `browser()` call in `PipeOpRandomEffect$.prep_tables()`
  that aborted `$train()` in non-interactive sessions.
* Test status with `{pencal}` and `{survcomp}` installed: 4 passing, 1 failing.
  The failure is a design question rather than a defect: after landmarking,
  subjects with no observations of a longitudinal marker before the landmark
  time make `.check_ids()` abort (`'SGOT': no observations after na.omit for
  11 subject(s)`). Whether such subjects should be dropped, imputed or fall
  back to the population mean is open. `lme4` also reports convergence
  warnings on the test data.

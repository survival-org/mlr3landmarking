library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)
library(mlr3landmarking)


make_cohort_test_data = function() {
  ids = 1:30
  baseline = data.table(
    id = ids,
    time = c(1, 2, seq(4, 31, length.out = 28)),
    event = rep(c(0, 1), length.out = length(ids)),
    baseline_x = seq_along(ids) / 10
  )

  long = data.table(
    id = rep(ids, each = 3L),
    fuptime = rep(0:2, times = length(ids))
  )
  long[, marker := id + fuptime / 10]

  # Subject 3 has only one valid observation by landmark time 2.
  long[id == 3 & fuptime %in% c(1, 2), marker := NA_real_]

  task = TaskSurv$new(
    id = "cohort_test",
    backend = baseline,
    time = "time",
    event = "event"
  )
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")

  list(task = task, baseline = baseline, long = long, ids = ids)
}


test_that("long landmark cohort errors by default and can be prepared before splitting", {
  dat = make_cohort_test_data()

  op = po(
    "landmark_long",
    landmark_time = 2,
    long = dat$long,
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = "marker",
    min_points = 2L,
    drop_empty = TRUE
  )

  error = tryCatch(
    op$train(list(dat$task)),
    error = identity
  )
  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "Landmark cohort validation failed")
  expect_match(conditionMessage(error), "ids: '1', '2'")
  expect_match(conditionMessage(error), "feature 'marker' ids: '3'")

  pipeline_unprepared = pipeline_landmark_surv_long(
    learner = lrn("surv.coxph"),
    long = dat$long,
    landmark_time = 2,
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = "marker",
    min_points = 2L,
    drop_empty = TRUE,
    summary_op = po("last_value_long", feature_cols = "marker"),
    graph_learner = TRUE
  )
  expect_error(
    pipeline_unprepared$train(dat$task),
    "Landmark cohort validation failed"
  )

  pipeline = pipeline_landmark_surv_long(
    learner = lrn("surv.coxph"),
    long = dat$long,
    landmark_time = 2,
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = "marker",
    min_points = 2L,
    drop_empty = TRUE,
    summary_op = po("last_value_long", feature_cols = "marker"),
    graph_learner = TRUE
  )

  cohort = prepare_landmark_cohort(dat$task, pipeline)
  cohort_ids = as.character(cohort$data(cols = "id")[["id"]])

  # IDs 1 and 2 are outside the risk set; ID 3 fails min_points.
  expect_equal(cohort_ids, as.character(4:30))
  expect_equal(cohort$nrow, 27L)

  # Preparation filters rows but leaves their original survival times intact.
  expect_equal(
    cohort$data(cols = "time")[["time"]],
    dat$baseline[id %in% 4:30, time]
  )

  # The default error action accepts the prepared cohort without filtering.
  result = op$train(list(cohort))
  expect_equal(result[[1L]]$nrow, cohort$nrow)
})


test_that("TFD landmark cohort preparation applies min_points with a summary operator", {
  dat = make_cohort_test_data()

  curves = tf::tfd(
    dat$long,
    id = "id",
    arg = "fuptime",
    value = "marker"
  )
  curve_idx = match(as.character(dat$ids), names(curves))
  curves = curves[curve_idx]
  names(curves) = as.character(dat$ids)

  task_data = copy(dat$baseline)
  task_data[["marker"]] = curves
  task = TaskSurv$new(
    id = "cohort_test_tfd",
    backend = task_data,
    time = "time",
    event = "event"
  )
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")

  op = po(
    "landmark_tfd",
    landmark_time = 2,
    process_tfd = FALSE
  )

  error = tryCatch(
    op$train(list(task)),
    error = identity
  )
  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "Landmark cohort validation failed")
  expect_match(conditionMessage(error), "ids: '1', '2'")

  pipeline_unprepared = pipeline_landmark_surv_tfd(
    learner = lrn("surv.coxph"),
    landmark_time = 2,
    summary_op = NULL,
    graph_learner = TRUE
  )
  expect_error(
    pipeline_unprepared$train(task),
    "Landmark cohort validation failed"
  )

  pipeline = pipeline_landmark_surv_tfd(
    learner = lrn("surv.coxph"),
    landmark_time = 2,
    summary_op = po("last_value_tfd"),
    min_points = 2L,
    drop_empty = TRUE,
    graph_learner = TRUE
  )

  cohort = prepare_landmark_cohort(task, pipeline)
  cohort_ids = as.character(cohort$data(cols = "id")[["id"]])

  expect_equal(cohort_ids, as.character(4:30))
  expect_equal(cohort$nrow, 27L)
  expect_equal(
    cohort$data(cols = "time")[["time"]],
    dat$baseline[id %in% 4:30, time]
  )

  # The default error action accepts the prepared cohort without filtering.
  result = op$train(list(cohort))[[1L]]
  expect_equal(result$nrow, cohort$nrow)
})

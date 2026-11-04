library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)


make_landmark_long_data = function() {
  ids = 1:5
  
  baseline = data.table(
    id = ids,
    time = c(2, 3, 5, 8, 10),
    event = c(1, 0, 1, 0, 1),
    baselineAge = 40:44
  )
  
  long = data.table(
    id = rep(ids, each = 3L),
    fuptime = rep(c(1, 2, 4), times = length(ids))
  )
  
  long[, serBilir := id + fuptime / 10]
  long[, albumin := id * 2 + fuptime / 5]
  
  # Subject 3 has only one valid serBilir measurement by landmark time 3.
  long[id == 3 & fuptime == 2, serBilir := NA_real_]
  
  task = TaskSurv$new(
    id = "toy_landmark_long",
    backend = baseline,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  list(task = task, long = long)
}


make_landmark_long_op = function(
    task,
    long,
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    long_features = c("serBilir", "albumin"),
    cohort_action = "filter"
) {
  po(
    "landmark_long",
    landmark_time = landmark_time,
    long = long,
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = long_features,
    min_points = min_points,
    drop_empty = drop_empty,
    cohort_action = cohort_action
  )
}


test_that("PipeOpLandmarkLong filters the risk set and rebases survival time", {
  dat = make_landmark_long_data()
  op = make_landmark_long_op(dat$task, dat$long)
  
  expect_warning(
    { result = op$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  
  task_out = result[[1L]]
  long_out = result[[2L]]
  
  task_data = task_out$data(cols = c("id", "time", "event"))
  
  # Subjects 1 and 2 have time <= 3 and are removed.
  expect_equal(as.character(task_data$id), c("3", "4", "5"))
  
  # Survival time is measured from the landmark.
  expect_equal(task_data$time, c(2, 5, 7))
  
  # Event indicators are unchanged.
  expect_equal(task_data$event, c(1, 0, 1))
  
  # The long output contains only at-risk subjects and measurements at or before 3.
  expect_setequal(unique(as.character(long_out$id)), c("3", "4", "5"))
  expect_true(all(long_out$fuptime <= 3))
  
  # The second output is marked as Long.
  expect_s3_class(long_out, "Long")
})


test_that("PipeOpLandmarkLong applies min_points according to drop_empty", {
  dat = make_landmark_long_data()
  
  op_keep = make_landmark_long_op(
    dat$task,
    dat$long,
    min_points = 2L,
    drop_empty = FALSE
  )
  
  expect_warning(
    { result_keep = op_keep$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  task_keep = result_keep[[1L]]
  long_keep = result_keep[[2L]]
  
  # Subject 3 remains in the task, even though it fails min_points for serBilir.
  expect_equal(
    as.character(task_keep$data(cols = "id")[["id"]]),
    c("3", "4", "5")
  )
  
  # Subject 3 has one non-missing serBilir value by the landmark.
  subject_3_valid = long_keep[
    as.character(id) == "3" & !is.na(serBilir),
    .N
  ]
  expect_equal(subject_3_valid, 1L)
  
  op_drop = make_landmark_long_op(
    dat$task,
    dat$long,
    min_points = 2L,
    drop_empty = TRUE
  )
  
  expect_warning(
    { result_drop = op_drop$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  task_drop = result_drop[[1L]]
  long_drop = result_drop[[2L]]
  
  # Subject 3 is removed because every feature must meet min_points.
  expect_equal(
    as.character(task_drop$data(cols = "id")[["id"]]),
    c("4", "5")
  )
  expect_setequal(unique(as.character(long_drop$id)), c("4", "5"))
})


test_that("PipeOpLandmarkLong keeps at-risk subjects without long rows when drop_empty is FALSE", {
  dat = make_landmark_long_data()
  
  # Subject 3 has no rows at all in the longitudinal table.
  long_without_subject_3 = dat$long[as.character(id) != "3"]
  
  op = make_landmark_long_op(
    dat$task,
    long_without_subject_3,
    min_points = 1L,
    drop_empty = FALSE
  )
  
  expect_warning(
    { result = op$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  task_out = result[[1L]]
  long_out = result[[2L]]
  
  # Subject 3 remains in the at-risk task.
  expect_equal(
    as.character(task_out$data(cols = "id")[["id"]]),
    c("3", "4", "5")
  )
  
  # There are no longitudinal rows for subject 3.
  expect_false("3" %in% as.character(long_out$id))
})


test_that("PipeOpLandmarkLong removes subjects without long rows when drop_empty is TRUE", {
  dat = make_landmark_long_data()
  long_without_subject_3 = dat$long[as.character(id) != "3"]
  
  op = make_landmark_long_op(
    dat$task,
    long_without_subject_3,
    min_points = 1L,
    drop_empty = TRUE
  )
  
  expect_warning(
    { result = op$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  task_out = result[[1L]]
  long_out = result[[2L]]
  
  expect_equal(
    as.character(task_out$data(cols = "id")[["id"]]),
    c("4", "5")
  )
  expect_setequal(unique(as.character(long_out$id)), c("4", "5"))
})


test_that("PipeOpLandmarkLong predicts new rows using the trained configuration", {
  dat = make_landmark_long_data()
  op = make_landmark_long_op(dat$task, dat$long)
  
  expect_warning(
    op$train(list(dat$task)),
    "Subjects were filtered inside the landmark pipeline"
  )
  
  task_test = dat$task$clone(deep = TRUE)
  task_test$filter(c(4L, 5L))
  
  predicted = op$predict(list(task_test))
  task_out = predicted[[1L]]
  long_out = predicted[[2L]]
  
  expect_equal(
    as.character(task_out$data(cols = "id")[["id"]]),
    c("4", "5")
  )
  expect_equal(task_out$data(cols = "time")[["time"]], c(5, 7))
  expect_setequal(unique(as.character(long_out$id)), c("4", "5"))
  expect_true(all(long_out$fuptime <= 3))
  expect_s3_class(long_out, "Long")
})


test_that("PipeOpLandmarkLong preserves task roles and output columns", {
  dat = make_landmark_long_data()
  op = make_landmark_long_op(dat$task, dat$long)
  
  expect_warning(
    { result = op$train(list(dat$task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  task_out = result[[1L]]
  long_out = result[[2L]]
  
  expect_identical(task_out$col_roles$group, "id")
  expect_setequal(task_out$target_names, dat$task$target_names)
  expect_setequal(task_out$feature_names, "baselineAge")
  expect_setequal(
    names(long_out),
    c("id", "fuptime", "serBilir", "albumin")
  )
})


test_that("PipeOpLandmarkLong errors when no subject is at risk", {
  dat = make_landmark_long_data()
  op = make_landmark_long_op(
    dat$task,
    dat$long,
    landmark_time = 10,
    cohort_action = "error"
  )
  
  expect_error(
    op$train(list(dat$task)),
    "Landmark cohort validation failed"
  )
})


test_that("PipeOpLandmarkLong errors when no long rows remain before the landmark", {
  dat = make_landmark_long_data()
  long_after_landmark = copy(dat$long)
  long_after_landmark[, fuptime := fuptime + 10]
  
  op = make_landmark_long_op(
    dat$task,
    long_after_landmark,
    landmark_time = 3
  )
  
  expect_error(
    op$train(list(dat$task)),
    "No rows remain in 'long' after filtering"
  )
})


test_that("PipeOpLandmarkLong errors when the task has no group column", {
  dat = make_landmark_long_data()
  dat$task$col_roles$group = character()
  
  op = make_landmark_long_op(dat$task, dat$long)
  
  expect_error(
    op$train(list(dat$task)),
    "No group column set on task"
  )
})


test_that("PipeOpLandmarkLong errors when a requested long feature is missing", {
  dat = make_landmark_long_data()
  
  op = make_landmark_long_op(
    dat$task,
    dat$long,
    long_features = c("serBilir", "missing_feature")
  )
  
  expect_error(
    op$train(list(dat$task)),
    "Missing long_features"
  )
})

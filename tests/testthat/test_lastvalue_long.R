library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)


make_last_value_long_case = function() {
  ids = 1:6
  
  baseline = data.table(
    id = ids,
    time = 10 + ids,
    event = rep(c(0, 1), length.out = length(ids)),
    baseline_x = 20 + ids
  )
  
  long = CJ(id = ids, fuptime = 0:2)
  
  long[, marker_a := 10 * id + fuptime]
  long[, marker_b := 100 * id + fuptime]
  
  # ID 2: the latest marker_a measurement is missing.
  long[id == 2 & fuptime == 2, marker_a := NA_real_]
  
  # ID 6: only one valid marker_a measurement remains.
  long[id == 6 & fuptime > 0, marker_a := NA_real_]
  
  # ID 1: the latest marker_b measurement is non-finite.
  long[id == 1 & fuptime == 2, marker_b := Inf]
  
  # ID 5 has no longitudinal rows.
  long = long[id != 5]
  
  task = TaskSurv$new(
    id = "toy_last_value_long",
    backend = baseline,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  class(long) = c("Long", class(long))
  
  list(
    task = task,
    long = long
  )
}


make_last_value_long_op = function(min_points = 2L) {
  po(
    "last_value_long",
    long_id_col = "id",
    long_time_col = "fuptime",
    feature_cols = c("marker_a", "marker_b"),
    min_points = min_points
  )
}


test_that("PipeOpLastValueLong extracts the latest valid values", {
  dat = make_last_value_long_case()
  op = make_last_value_long_op()
  
  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )
  
  expect_equal(trained$nrow, dat$task$nrow)
  expect_identical(trained$col_roles$group, "id")
  expect_setequal(trained$target_names, dat$task$target_names)
  expect_true(all(c(
    "marker_a_last_value",
    "marker_b_last_value"
  ) %in% trained$feature_names))
  
  # ID 1: marker_a at time 2 is 12. The non-finite marker_b value at time 2
  # is ignored, so the latest valid marker_b value is 101.
  expect_equal(
    result[as.character(id) == "1", marker_a_last_value],
    12
  )
  expect_equal(
    result[as.character(id) == "1", marker_b_last_value],
    101
  )
  
  # ID 2: the missing marker_a value at time 2 is skipped.
  expect_equal(
    result[as.character(id) == "2", marker_a_last_value],
    21
  )
  expect_equal(
    result[as.character(id) == "2", marker_b_last_value],
    202
  )
  
  # ID 6 has too few marker_a measurements, but enough marker_b measurements.
  expect_true(is.na(
    result[as.character(id) == "6", marker_a_last_value]
  ))
  expect_equal(
    result[as.character(id) == "6", marker_b_last_value],
    602
  )
  
  # ID 5 has no longitudinal rows but remains in the task with missing values.
  expect_true(all(is.na(result[
    as.character(id) == "5",
    .(marker_a_last_value, marker_b_last_value)
  ])))
})


test_that("PipeOpLastValueLong preserves task IDs and baseline features", {
  dat = make_last_value_long_case()
  op = make_last_value_long_op()
  
  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )
  
  expect_equal(trained$nrow, dat$task$nrow)
  expect_equal(
    as.character(result$id),
    as.character(dat$task$data(cols = "id")[["id"]])
  )
  expect_true("baseline_x" %in% trained$feature_names)
  expect_equal(
    result$baseline_x,
    dat$task$data(cols = "baseline_x")[["baseline_x"]]
  )
})


test_that("PipeOpLastValueLong predicts from new Long data", {
  dat = make_last_value_long_case()
  op = make_last_value_long_op()
  
  op$train(list(dat$task, dat$long))
  
  task_test = dat$task$clone(deep = TRUE)
  task_test$filter(c(1L, 2L))
  
  long_test = copy(dat$long[as.character(id) %in% c("1", "2")])
  long_test[, marker_a := marker_a + 100]
  class(long_test) = c("Long", setdiff(class(long_test), "Long"))
  
  predicted = op$predict(list(task_test, long_test))[[1L]]
  result = as.data.table(
    predicted$data(cols = c("id", predicted$feature_names, predicted$target_names))
  )
  
  expect_equal(predicted$nrow, 2L)
  expect_equal(as.character(result$id), c("1", "2"))
  expect_equal(
    result[as.character(id) == "1", marker_a_last_value],
    112
  )
  expect_equal(
    result[as.character(id) == "2", marker_a_last_value],
    121
  )
})


test_that("PipeOpLastValueLong returns NA if nobody meets min_points", {
  dat = make_last_value_long_case()
  op = make_last_value_long_op(min_points = 4L)
  
  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )
  
  expect_equal(trained$nrow, dat$task$nrow)
  expect_true(all(is.na(result$marker_a_last_value)))
  expect_true(all(is.na(result$marker_b_last_value)))
})


test_that("PipeOpLastValueLong errors if the task has no group column", {
  dat = make_last_value_long_case()
  dat$task$col_roles$group = character()
  
  op = make_last_value_long_op()
  
  expect_error(
    op$train(list(dat$task, dat$long)),
    "Task must have exactly one group column"
  )
})


test_that("PipeOpLastValueLong errors if a requested Long feature is missing", {
  dat = make_last_value_long_case()
  long_without_marker_b = copy(dat$long)
  long_without_marker_b[, marker_b := NULL]
  
  op = make_last_value_long_op()
  
  expect_error(
    op$train(list(dat$task, long_without_marker_b)),
    "Unknown longitudinal features: marker_b"
  )
})
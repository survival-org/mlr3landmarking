library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)


make_mean_value_long_case = function() {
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

  long[id == 2 & fuptime == 2, marker_a := NA_real_]
  long[id == 6 & fuptime > 0, marker_a := NA_real_]
  long[id == 1 & fuptime == 2, marker_b := Inf]
  long = long[id != 5]

  task = TaskSurv$new(
    id = "toy_mean_value_long",
    backend = baseline,
    time = "time",
    event = "event"
  )
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  class(long) = c("Long", class(long))

  list(task = task, long = long)
}


make_mean_value_long_op = function(min_points = 2L) {
  po(
    "mean_value_long",
    long_id_col = "id",
    long_time_col = "fuptime",
    feature_cols = c("marker_a", "marker_b"),
    min_points = min_points
  )
}


test_that("PipeOpMeanValueLong computes feature means from valid observations", {
  dat = make_mean_value_long_case()
  op = make_mean_value_long_op()

  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )

  expect_equal(trained$nrow, dat$task$nrow)
  expect_identical(trained$col_roles$group, "id")
  expect_setequal(trained$target_names, dat$task$target_names)
  expect_true(all(c(
    "marker_a_mean_value",
    "marker_b_mean_value"
  ) %in% trained$feature_names))

  expect_equal(
    result[as.character(id) == "1", marker_a_mean_value],
    11
  )
  expect_equal(
    result[as.character(id) == "1", marker_b_mean_value],
    100.5
  )
  expect_equal(
    result[as.character(id) == "2", marker_a_mean_value],
    20.5
  )
  expect_equal(
    result[as.character(id) == "2", marker_b_mean_value],
    201
  )

  # ID 6 has too few marker_a observations but enough marker_b observations.
  expect_true(is.na(
    result[as.character(id) == "6", marker_a_mean_value]
  ))
  expect_equal(
    result[as.character(id) == "6", marker_b_mean_value],
    601
  )

  # ID 5 has no Long rows and remains with missing summaries.
  expect_true(all(is.na(result[
    as.character(id) == "5",
    .(marker_a_mean_value, marker_b_mean_value)
  ])))
})


test_that("PipeOpMeanValueLong preserves IDs and baseline features", {
  dat = make_mean_value_long_case()
  op = make_mean_value_long_op()

  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )

  expect_equal(trained$nrow, dat$task$nrow)
  expect_equal(
    as.character(result$id),
    as.character(dat$task$data(cols = "id")[["id"]])
  )
  expect_equal(
    result$baseline_x,
    dat$task$data(cols = "baseline_x")[["baseline_x"]]
  )
})


test_that("PipeOpMeanValueLong predicts from new Long data", {
  dat = make_mean_value_long_case()
  op = make_mean_value_long_op()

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
    result[as.character(id) == "1", marker_a_mean_value],
    111
  )
  expect_equal(
    result[as.character(id) == "2", marker_a_mean_value],
    120.5
  )
})


test_that("PipeOpMeanValueLong returns NA if nobody meets min_points", {
  dat = make_mean_value_long_case()
  op = make_mean_value_long_op(min_points = 4L)

  trained = op$train(list(dat$task, dat$long))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )

  expect_equal(trained$nrow, dat$task$nrow)
  expect_true(all(is.na(result$marker_a_mean_value)))
  expect_true(all(is.na(result$marker_b_mean_value)))
})


test_that("PipeOpMeanValueLong errors if task has no group column", {
  dat = make_mean_value_long_case()
  dat$task$col_roles$group = character()

  expect_error(
    make_mean_value_long_op()$train(list(dat$task, dat$long)),
    "Task must have exactly one group column"
  )
})


test_that("PipeOpMeanValueLong errors if a requested Long feature is missing", {
  dat = make_mean_value_long_case()
  long_without_marker_b = copy(dat$long)
  long_without_marker_b[, marker_b := NULL]

  expect_error(
    make_mean_value_long_op()$train(list(dat$task, long_without_marker_b)),
    "Unknown longitudinal features: marker_b"
  )
})
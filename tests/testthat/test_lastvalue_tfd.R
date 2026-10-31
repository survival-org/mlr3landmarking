library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)


make_last_value_tfd_case = function(ids = 1:6, offset = 0) {
  times = 0:2

  baseline = data.table(
    id = ids,
    time = 10 + seq_along(ids),
    event = rep(c(0, 1), length.out = length(ids)),
    baseline_x = 20 + seq_along(ids)
  )

  long = CJ(id = ids, fuptime = times)
  long[, marker_a := 10 * id + fuptime + offset]
  long[, marker_b := 100 * id + fuptime]

  long[id == ids[[2L]] & fuptime == 2, marker_a := NA_real_]
  long[id == ids[[length(ids)]] & fuptime > 0, marker_a := NA_real_]
  long[id == ids[[1L]] & fuptime == 2, marker_b := Inf]
  long[id == ids[[5L]], marker_a := NA_real_]

  features = c("marker_a", "marker_b")
  curves = setNames(
    lapply(features, function(feature) {
      suppressWarnings(tf::tfd(
        long,
        id = "id",
        arg = "fuptime",
        value = feature
      ))
    }),
    features
  )

  for (feature in features) {
    curve_ids = names(curves[[feature]])
    idx = match(as.character(ids), curve_ids)
    stopifnot(!anyNA(idx))

    curves[[feature]] = curves[[feature]][idx]
    names(curves[[feature]]) = as.character(ids)
  }

  task_data = baseline[, .(id, time, event, baseline_x)]
  for (feature in features) {
    task_data[[feature]] = curves[[feature]]
  }

  task = TaskSurv$new(
    id = paste0("toy_last_value_tfd_", min(ids), "_", offset),
    backend = task_data,
    time = "time",
    event = "event"
  )
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")

  list(task = task, features = features, ids = ids)
}


make_last_value_tfd_op = function(min_points = 2L) {
  po("last_value_tfd", min_points = min_points)
}


test_that("PipeOpLastValueTFD extracts the latest valid curve values", {
  dat = make_last_value_tfd_case()
  op = make_last_value_tfd_op()

  trained = op$train(list(dat$task))[[1L]]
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

  first_id = dat$ids[[1L]]
  expect_equal(
    result[id == first_id, marker_a_last_value],
    10 * first_id + 2
  )
  expect_equal(
    result[id == first_id, marker_b_last_value],
    100 * first_id + 1
  )

  second_id = dat$ids[[2L]]
  expect_equal(
    result[id == second_id, marker_a_last_value],
    10 * second_id + 1
  )

  last_id = dat$ids[[length(dat$ids)]]
  expect_true(is.na(result[id == last_id, marker_a_last_value]))
  expect_equal(
    result[id == last_id, marker_b_last_value],
    100 * last_id + 2
  )

  empty_curve_id = dat$ids[[5L]]
  expect_true(is.na(result[id == empty_curve_id, marker_a_last_value]))
  expect_equal(trained$nrow, length(dat$ids))
})


test_that("PipeOpLastValueTFD preserves baseline features and row order", {
  dat = make_last_value_tfd_case()
  op = make_last_value_tfd_op()

  trained = op$train(list(dat$task))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )

  expect_equal(as.character(result$id), as.character(dat$ids))
  expect_equal(
    result$baseline_x,
    dat$task$data(cols = "baseline_x")[["baseline_x"]]
  )
  expect_equal(result$time, dat$task$data(cols = "time")[["time"]])
  expect_equal(result$event, dat$task$data(cols = "event")[["event"]])
})


test_that("PipeOpLastValueTFD predicts summaries from new curves", {
  train_dat = make_last_value_tfd_case()
  test_dat = make_last_value_tfd_case(offset = 100)
  op = make_last_value_tfd_op()

  op$train(list(train_dat$task))
  predicted = op$predict(list(test_dat$task))[[1L]]
  result = as.data.table(
    predicted$data(cols = c("id", predicted$feature_names, predicted$target_names))
  )

  expect_equal(predicted$nrow, test_dat$task$nrow)
  expect_equal(as.character(result$id), as.character(test_dat$ids))
  expect_equal(
    result[id == test_dat$ids[[1L]], marker_a_last_value],
    10 * test_dat$ids[[1L]] + 102
  )
  expect_true(is.na(
    result[id == test_dat$ids[[5L]], marker_a_last_value]
  ))
})


test_that("PipeOpLastValueTFD returns NA if nobody meets min_points", {
  dat = make_last_value_tfd_case()
  op = make_last_value_tfd_op(min_points = 4L)

  trained = op$train(list(dat$task))[[1L]]
  result = as.data.table(
    trained$data(cols = c("id", trained$feature_names, trained$target_names))
  )

  expect_equal(trained$nrow, dat$task$nrow)
  expect_true(all(is.na(result$marker_a_last_value)))
  expect_true(all(is.na(result$marker_b_last_value)))
})


test_that("PipeOpLastValueTFD preserves non-consecutive subject IDs", {
  ids = c(10L, 20L, 30L, 40L, 50L, 60L)
  dat = make_last_value_tfd_case(ids = ids)
  op = make_last_value_tfd_op()

  trained = op$train(list(dat$task))[[1L]]

  expect_equal(
    as.character(trained$data(cols = "id")[["id"]]),
    as.character(ids)
  )
})


test_that("PipeOpLastValueTFD errors if the task has no group column", {
  dat = make_last_value_tfd_case()
  dat$task$col_roles$group = character()
  op = make_last_value_tfd_op()

  expect_error(
    op$train(list(dat$task)),
    "Task must have exactly one group column"
  )
})


test_that("PipeOpLastValueTFD errors if the task has no functional features", {
  dat = make_last_value_tfd_case()
  task_data = as.data.table(dat$task$data(cols = c(
    "id", "baseline_x", dat$task$target_names
  )))
  task = TaskSurv$new(
    id = "toy_last_value_no_tfd",
    backend = task_data,
    time = "time",
    event = "event"
  )
  task$col_roles$group = "id"

  op = make_last_value_tfd_op()

  expect_error(
    op$train(list(task)),
    "No functional"
  )
})
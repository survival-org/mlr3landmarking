library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)


make_random_effect_tfd_case = function() {
  set.seed(1)
  
  ids = 1:24
  times = 0:4
  
  baseline = data.table(
    id = ids,
    time = 8 + ids / 2,
    event = rep(c(0, 1), length.out = length(ids)),
    baselineAge = 40 + ids
  )
  
  long = CJ(id = ids, fuptime = times)
  
  intercept_a = rnorm(length(ids), sd = 1.5)
  slope_a = rnorm(length(ids), sd = 0.35)
  intercept_b = rnorm(length(ids), sd = 1.2)
  slope_b = rnorm(length(ids), sd = 0.25)
  
  long[, marker_a :=
         3 + intercept_a[id] + (0.4 + slope_a[id]) * fuptime +
         rnorm(.N, sd = 0.3)
  ]
  
  long[, marker_b :=
         6 + intercept_b[id] + (0.2 + slope_b[id]) * fuptime +
         rnorm(.N, sd = 0.3)
  ]
  
  # Subject 24 has fewer than two valid marker_a measurements.
  long[id == 24 & fuptime > 0, marker_a := NA_real_]
  
  features = c("marker_a", "marker_b")
  
  curves = setNames(
    lapply(features, function(feature) {
      tf::tfd(
        long,
        id = "id",
        arg = "fuptime",
        value = feature
      )
    }),
    features
  )
  
  for (feature in features) {
    idx = match(as.character(baseline$id), names(curves[[feature]]))
    stopifnot(!anyNA(idx))
    
    curves[[feature]] = curves[[feature]][idx]
    names(curves[[feature]]) = as.character(baseline$id)
  }
  
  task_data = baseline[, .(id, time, event, baselineAge)]
  
  for (feature in features) {
    task_data[[feature]] = curves[[feature]]
  }
  
  task = TaskSurv$new(
    id = "toy_random_effect_tfd",
    backend = task_data,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  list(task = task, features = features)
}


test_that("PipeOpRandomEffect adds effects and preserves task rows", {
  dat = make_random_effect_tfd_case()
  
  op = po("random_effect_tfd", min_points = 2L)
  
  trained = suppressMessages(
    suppressWarnings(op$train(list(dat$task))[[1L]])
  )
  
  re_cols = unlist(lapply(dat$features, function(feature) {
    paste0(feature, c("_random_intercept", "_random_slope"))
  }))
  
  expect_equal(trained$nrow, dat$task$nrow)
  expect_true(all(re_cols %in% trained$feature_names))
  expect_identical(trained$col_roles$group, "id")
  expect_setequal(trained$target_names, dat$task$target_names)
  
  trained_ids = as.character(trained$data(cols = "id")[["id"]])
  effects = as.data.frame(trained$data(cols = re_cols))
  
  # Subject 24 has too few marker_a points, so both effects are NA.
  row_24 = trained_ids == "24"
  
  expect_true(all(is.na(effects[row_24, c(
    "marker_a_random_intercept",
    "marker_a_random_slope"
  )])))
  
  # Subject 24 has enough marker_b points, so those effects are available.
  expect_true(all(is.finite(as.matrix(
    effects[row_24, c(
      "marker_b_random_intercept",
      "marker_b_random_slope"
    ), drop = FALSE]
  ))))
  
  # Effects are available for the other subjects.
  expect_true(all(is.finite(as.matrix(
    effects[!row_24, , drop = FALSE]
  ))))
})


test_that("PipeOpRandomEffect predicts effects using its fitted parameters", {
  dat = make_random_effect_tfd_case()
  
  op = po("random_effect_tfd", min_points = 2L)
  
  trained = suppressMessages(
    suppressWarnings(op$train(list(dat$task))[[1L]])
  )
  
  predicted = suppressMessages(
    suppressWarnings(op$predict(list(dat$task))[[1L]])
  )
  
  re_cols = unlist(lapply(dat$features, function(feature) {
    paste0(feature, c("_random_intercept", "_random_slope"))
  }))
  
  expect_equal(predicted$nrow, dat$task$nrow)
  expect_equal(
    as.character(predicted$data(cols = "id")[["id"]]),
    as.character(trained$data(cols = "id")[["id"]])
  )
  expect_true(all(re_cols %in% predicted$feature_names))
  
  predicted_ids = as.character(predicted$data(cols = "id")[["id"]])
  effects = as.data.frame(predicted$data(cols = re_cols))
  
  row_24 = predicted_ids == "24"
  
  expect_true(all(is.na(effects[row_24, c(
    "marker_a_random_intercept",
    "marker_a_random_slope"
  )])))
  
  expect_true(all(is.finite(as.matrix(
    effects[row_24, c(
      "marker_b_random_intercept",
      "marker_b_random_slope"
    ), drop = FALSE]
  ))))
  
  expect_true(all(is.finite(as.matrix(
    effects[!row_24, , drop = FALSE]
  ))))
})


test_that("PipeOpRandomEffect errors if no subject meets min_points", {
  dat = make_random_effect_tfd_case()
  op = po("random_effect_tfd", min_points = 6L)
  
  expect_error(
    op$train(list(dat$task)),
    "has no subject with at least 6 valid measurements"
  )
})


test_that("PipeOpRandomEffect errors when the task has no group column", {
  dat = make_random_effect_tfd_case()
  dat$task$col_roles$group = character()
  
  op = po("random_effect_tfd")
  
  expect_error(
    op$train(list(dat$task)),
    "No group column set on task"
  )
})


test_that("PipeOpRandomEffect preserves non-consecutive subject IDs", {
  dat = make_random_effect_tfd_case()
  
  task_data = copy(as.data.table(dat$task$data()))
  new_ids = 100L + 3L * seq_len(dat$task$nrow)
  task_data[, id := new_ids]
  
  task = TaskSurv$new(
    id = "toy_random_effect_non_consecutive_ids",
    backend = task_data,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  op = po("random_effect_tfd", min_points = 2L)
  
  trained = suppressMessages(
    suppressWarnings(op$train(list(task))[[1L]])
  )
  
  predicted = suppressMessages(
    suppressWarnings(op$predict(list(task))[[1L]])
  )
  
  expected_ids = as.character(new_ids)
  
  expect_identical(
    as.character(trained$data(cols = "id")[["id"]]),
    expected_ids
  )
  expect_identical(
    as.character(predicted$data(cols = "id")[["id"]]),
    expected_ids
  )
  
  re_cols = unlist(lapply(dat$features, function(feature) {
    paste0(feature, c("_random_intercept", "_random_slope"))
  }))
  
  trained_effects = as.data.frame(trained$data(cols = re_cols))
  predicted_effects = as.data.frame(predicted$data(cols = re_cols))
  
  # The last subject has fewer than min_points for marker_a.
  incomplete_id = expected_ids[[length(expected_ids)]]
  incomplete_row = expected_ids == incomplete_id
  
  expect_true(all(is.na(trained_effects[incomplete_row, c(
    "marker_a_random_intercept",
    "marker_a_random_slope"
  )])))
  
  expect_true(all(is.na(predicted_effects[incomplete_row, c(
    "marker_a_random_intercept",
    "marker_a_random_slope"
  )])))
  
  # Effects are present for eligible subjects and for marker_b of the last subject.
  expect_true(all(is.finite(as.matrix(
    trained_effects[!incomplete_row, , drop = FALSE]
  ))))
  
  expect_true(all(is.finite(as.matrix(
    predicted_effects[!incomplete_row, , drop = FALSE]
  ))))
  
  expect_true(all(is.finite(as.matrix(
    trained_effects[incomplete_row, c(
      "marker_b_random_intercept",
      "marker_b_random_slope"
    ), drop = FALSE]
  ))))
  
  expect_true(all(is.finite(as.matrix(
    predicted_effects[incomplete_row, c(
      "marker_b_random_intercept",
      "marker_b_random_slope"
    ), drop = FALSE]
  ))))
})
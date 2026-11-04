library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)


make_tfd_landmark_task = function(empty_serbilir_curve = FALSE) {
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
  
  if (empty_serbilir_curve) {
    # Subject 3 has no serBilir measurements.
    long[id == 3, serBilir := NA_real_]
  } else {
    # Subject 3 has only one valid serBilir measurement by time 3.
    long[id == 3 & fuptime == 2, serBilir := NA_real_]
  }
  
  features = c("serBilir", "albumin")
  
  curves = suppressWarnings(
    setNames(
      lapply(features, function(feature) {
        tfd(
          long,
          id = "id",
          arg = "fuptime",
          value = feature
        )
      }),
      features
    )
  )
  
  idx = match(as.character(baseline$id), names(curves[[1L]]))
  stopifnot(!anyNA(idx))
  
  curves = lapply(curves, function(x) {
    x = x[idx]
    names(x) = as.character(baseline$id)
    x
  })
  
  backend = copy(baseline)
  
  for (feature in features) {
    backend[[feature]] = curves[[feature]]
  }
  
  task = TaskSurv$new(
    id = "toy_landmark_tfd",
    backend = backend,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  task
}


test_that("PipeOpLandmark filters the risk set and rebases survival time", {
  task = make_tfd_landmark_task()
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  expect_warning(
    { result = op$train(list(task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  result = result[[1L]]
  result_data = result$data(cols = c("id", "time", "event"))
  
  # IDs 1 and 2 have time <= 3 and must be removed.
  expect_equal(as.character(result_data$id), c("3", "4", "5"))
  
  # Remaining survival times must be shifted by the landmark time.
  expect_equal(result_data$time, c(2, 5, 7))
  
  # Event indicators must be unchanged.
  expect_equal(result_data$event, c(1, 0, 1))
  
  # TFD measurements after the landmark must be excluded.
  for (feature in c("serBilir", "albumin")) {
    curve = result$data(cols = feature)[[feature]]
    names(curve) = as.character(result_data$id)
    
    tab = as.data.frame(curve, unnest = TRUE)
    
    expect_true(all(tab$arg <= 3))
  }
  
  # Predict must apply the trained transformation consistently.
  expect_warning(
    { predicted = op$predict(list(task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  predicted = predicted[[1L]]
  predicted_data = predicted$data(cols = c("id", "time", "event"))
  
  expect_equal(predicted_data, result_data)
})


test_that("PipeOpLandmark applies min_points according to drop_empty", {
  task = make_tfd_landmark_task()
  
  op_keep = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 2L,
    drop_empty = FALSE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  expect_warning(
    { result_keep = op_keep$train(list(task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  result_keep = result_keep[[1L]]
  keep_data = result_keep$data(cols = "id")
  
  # Subject 3 remains despite having only one serBilir measurement.
  expect_equal(as.character(keep_data$id), c("3", "4", "5"))
  
  curve = result_keep$data(cols = "serBilir")[["serBilir"]]
  names(curve) = as.character(keep_data$id)
  tab = as.data.frame(curve, unnest = TRUE)
  
  expect_equal(
    sum(as.character(tab$id) == "3"),
    1L
  )
  
  op_drop = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 2L,
    drop_empty = TRUE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  expect_warning(
    { result_drop = op_drop$train(list(task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  result_drop = result_drop[[1L]]
  drop_data = result_drop$data(cols = "id")
  
  # Subject 3 fails min_points for serBilir and is removed.
  expect_equal(as.character(drop_data$id), c("4", "5"))
})


test_that("PipeOpLandmark preserves empty curves with drop_empty FALSE", {
  task = make_tfd_landmark_task(empty_serbilir_curve = TRUE)
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  #result = op$train(list(task))[[1L]]
  result = suppressWarnings(
    op$train(list(task))[[1L]]
  )
  result_ids = as.character(result$data(cols = "id")[["id"]])
  
  # Subject 3 remains in the at-risk task despite having an empty curve.
  expect_equal(result_ids, c("3", "4", "5"))
  
  curve = result$data(cols = "serBilir")[["serBilir"]]
  
  # The TFD vector must retain one entry for each task row.
  expect_length(curve, length(result_ids))
  
  names(curve) = result_ids
  tab = as.data.frame(curve, unnest = TRUE)
  
  # The empty subject has no un-nested measurement rows.
  expect_false("3" %in% as.character(tab$id))
})


test_that("PipeOpLandmark removes empty curves with drop_empty TRUE", {
  task = make_tfd_landmark_task(empty_serbilir_curve = TRUE)
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = TRUE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  expect_warning(
    { result = op$train(list(task)) },
    "Subjects were filtered inside the landmark pipeline"
  )
  result = result[[1L]]
  result_ids = as.character(result$data(cols = "id")[["id"]])
  
  # Subject 3 has an empty serBilir curve and must be removed.
  expect_equal(result_ids, c("4", "5"))
})


test_that("PipeOpLandmark predicts new rows using the trained landmark time", {
  task = make_tfd_landmark_task()
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  suppressWarnings(op$train(list(task)))
  
  task_test = task$clone(deep = TRUE)
  task_test$filter(c(4L, 5L))
  
  predicted = suppressWarnings(
    op$predict(list(task_test))[[1L]]
  )
  
  expect_equal(
    as.character(predicted$data(cols = "id")[["id"]]),
    c("4", "5")
  )
  expect_equal(predicted$data(cols = "time")[["time"]], c(5, 7))
  expect_equal(predicted$target_names, task$target_names)
  
  for (feature in c("serBilir", "albumin")) {
    curve = predicted$data(cols = feature)[[feature]]
    tab = as.data.frame(curve, unnest = TRUE)
    
    expect_true(all(tab$arg <= 3))
  }
})


test_that("PipeOpLandmark preserves task roles and TFD features", {
  task = make_tfd_landmark_task()
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE,
    cohort_action = "filter"
  )
  
  result = suppressWarnings(
    op$train(list(task))[[1L]]
  )
  
  expect_identical(result$col_roles$group, "id")
  expect_setequal(result$target_names, task$target_names)
  expect_setequal(
    result$feature_names,
    c("baselineAge", "serBilir", "albumin")
  )
  expect_equal(result$nrow, 3L)
})


test_that("PipeOpLandmark errors when no subject is at risk", {
  task = make_tfd_landmark_task()
  
  op = po(
    "landmark_tfd",
    landmark_time = 10,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE
  )
  
  expect_error(
    op$train(list(task)),
    "Landmark cohort validation failed"
  )
})


test_that("PipeOpLandmark errors when the task has no group column", {
  task = make_tfd_landmark_task()
  task$col_roles$group = character()
  
  op = po(
    "landmark_tfd",
    landmark_time = 3,
    min_points = 1L,
    drop_empty = FALSE,
    process_tfd = TRUE
  )
  
  expect_error(
    op$train(list(task)),
    "No group column set on task"
  )
})

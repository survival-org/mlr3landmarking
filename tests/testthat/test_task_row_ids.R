library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)

make_row_id_regression_case = function() {
  set.seed(41)
  ids = seq_len(40L)
  baseline = data.table(
    id = ids,
    time = 12 + runif(length(ids), 1, 8),
    event = rep(c(0, 1), length.out = length(ids)),
    baseline_x = rnorm(length(ids))
  )
  long = CJ(id = ids, fuptime = 0:4)
  subject_intercept = rnorm(length(ids), sd = 0.4)
  subject_slope = rnorm(length(ids), sd = 0.1)
  long[, marker := 2 + subject_intercept[id] +
        (0.2 + subject_slope[id]) * fuptime + rnorm(.N, sd = 0.1)]
  class(long) = c("Long", class(long))

  task_long = TaskSurv$new(
    "row_id_long",
    baseline,
    time = "time",
    event = "event"
  )
  task_long$col_roles$group = "id"
  task_long$col_roles$feature = setdiff(task_long$col_roles$feature, "id")

  curve = tf::tfd(long, id = "id", arg = "fuptime", value = "marker")
  idx = match(as.character(ids), names(curve))
  curve = curve[idx]
  names(curve) = as.character(ids)
  task_data = data.table::copy(baseline)
  task_data[["marker"]] = curve
  task_tfd = TaskSurv$new(
    "row_id_tfd",
    task_data,
    time = "time",
    event = "event"
  )
  task_tfd$col_roles$group = "id"
  task_tfd$col_roles$feature = setdiff(task_tfd$col_roles$feature, "id")

  list(task_long = task_long, task_tfd = task_tfd, long = long)
}

subset_row_id_case = function(task, long) {
  row_ids = seq(1L, 39L, by = 2L)
  task_subset = task$clone(deep = TRUE)
  task_subset$filter(row_ids)
  subject_ids = as.character(task_subset$data(cols = "id")[["id"]])
  long_subset = data.table::copy(long[as.character(id) %in% subject_ids])
  class(long_subset) = c("Long", class(long_subset))
  list(task = task_subset, long = long_subset, row_ids = row_ids)
}

test_that("Long summary and FPCA PipeOps preserve nonconsecutive task row IDs", {
  dat = make_row_id_regression_case()
  sub = subset_row_id_case(dat$task_long, dat$long)
  operators = list(
    po("last_value_long", feature_cols = "marker", min_points = 2L),
    po("mean_value_long", feature_cols = "marker", min_points = 2L),
    po("random_effect_long", feature_cols = "marker", min_points = 2L),
    po(
      "functional_pca_long",
      feature_cols = "marker",
      min_points = 2L,
      interpol = TRUE,
      grid = "minmax",
      n_components = 2L
    )
  )

  for (op in operators) {
    result = suppressWarnings(op$train(list(sub$task, sub$long))[[1L]])
    expect_identical(result$row_ids, sub$row_ids, info = op$id)
  }
})

test_that("TFD summary and FPCA PipeOps preserve nonconsecutive task row IDs", {
  dat = make_row_id_regression_case()
  sub = subset_row_id_case(dat$task_tfd, dat$long)
  operators = list(
    po("last_value_tfd", min_points = 2L),
    po("mean_value_tfd", min_points = 2L),
    po("random_effect_tfd", min_points = 2L),
    po(
      "functional_pca_tfd",
      min_points = 2L,
      interpol = TRUE,
      grid = "minmax",
      n_components = 2L
    )
  )

  for (op in operators) {
    result = suppressWarnings(op$train(list(sub$task))[[1L]])
    expect_identical(result$row_ids, sub$row_ids, info = op$id)
  }
})

test_that("Landmark PipeOps retain original row IDs while filtering and rebasing", {
  dat = make_row_id_regression_case()
  sub_long = subset_row_id_case(dat$task_long, dat$long)
  sub_tfd = subset_row_id_case(dat$task_tfd, dat$long)

  op_long = po(
    "landmark_long",
    landmark_time = 2,
    long = sub_long$long,
    long_features = "marker",
    min_points = 2L,
    drop_empty = TRUE
  )
  out_long = op_long$train(list(sub_long$task))[[1L]]

  op_tfd = po(
    "landmark_tfd",
    landmark_time = 2,
    min_points = 2L,
    drop_empty = TRUE,
    process_tfd = TRUE
  )
  out_tfd = op_tfd$train(list(sub_tfd$task))[[1L]]

  expect_identical(out_long$row_ids, sub_long$row_ids)
  expect_identical(out_tfd$row_ids, sub_tfd$row_ids)
  expect_equal(
    out_long$data(cols = "time")[["time"]],
    sub_long$task$data(cols = "time")[["time"]] - 2
  )
  expect_equal(
    out_tfd$data(cols = "time")[["time"]],
    sub_tfd$task$data(cols = "time")[["time"]] - 2
  )
})

test_that("Landmark pipelines return predictions with requested task row IDs", {
  dat = make_row_id_regression_case()
  train_ids = seq(1L, 29L, by = 2L)
  test_ids = seq(31L, 39L, by = 2L)

  pipeline_long = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.kaplan")
    ),
    long = dat$long,
    landmark_time = 2,
    long_features = "marker",
    summary_op = po("last_value_long", feature_cols = "marker"),
    min_points = 2L,
    drop_empty = TRUE,
    graph_learner = TRUE
  )
  pipeline_tfd = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.kaplan")
    ),
    landmark_time = 2,
    summary_op = po("last_value_tfd"),
    min_points = 2L,
    drop_empty = TRUE,
    graph_learner = TRUE
  )

  suppressWarnings(pipeline_long$train(dat$task_long, row_ids = train_ids))
  prediction_long = suppressWarnings(
    pipeline_long$predict(dat$task_long, row_ids = test_ids)
  )
  suppressWarnings(pipeline_tfd$train(dat$task_tfd, row_ids = train_ids))
  prediction_tfd = suppressWarnings(
    pipeline_tfd$predict(dat$task_tfd, row_ids = test_ids)
  )

  expect_identical(prediction_long$row_ids, test_ids)
  expect_identical(prediction_tfd$row_ids, test_ids)
})

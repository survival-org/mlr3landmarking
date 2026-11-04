library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)

make_functional_pca_tfd_case = function(offset = 0, sparse_feature = FALSE) {
  set.seed(9)
  ids = 1:30
  long = CJ(id = ids, fuptime = 0:4)
  subject_level = rnorm(length(ids), sd = 0.5)
  subject_slope = rnorm(length(ids), sd = 0.2)
  long[, marker_a := 2 + subject_level[id] + (0.3 + subject_slope[id]) * fuptime + rnorm(.N, sd = 0.05) + offset]
  long[, marker_b := 5 - subject_level[id] + (0.2 - subject_slope[id]) * fuptime + rnorm(.N, sd = 0.05)]
  if (sparse_feature) long[id == 30 & fuptime > 0, marker_a := NA_real_]

  curves = lapply(c("marker_a", "marker_b"), function(feature) {
    tf::tfd(long, id = "id", arg = "fuptime", value = feature)
  })
  names(curves) = c("marker_a", "marker_b")
  for (nm in names(curves)) names(curves[[nm]]) = as.character(ids)

  dt = data.table(
    id = ids,
    baseline_x = rnorm(length(ids)),
    time = 8 + ids / 2,
    event = rep(c(0, 1), length.out = length(ids))
  )
  for (nm in names(curves)) dt[[nm]] = curves[[nm]]

  task = TaskSurv$new("toy_functional_pca_tfd", dt, time = "time", event = "event")
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  task
}

assert_finite_functional_pca_tfd_columns = function(task, cols) {
  x = as.data.frame(task$data(cols = cols))
  all(vapply(x, function(column) all(is.finite(column)), logical(1)))
}


test_that("TFD FPCA interpolates curves and returns finite scores", {
  task = make_functional_pca_tfd_case()
  op = po(
    "functional_pca_tfd",
    interpol = TRUE,
    grid = "minmax",
    n_components = 2L
  )

  trained = op$train(list(task))[[1L]]
  pc_cols = grep("_pc_[0-9]+$", trained$feature_names, value = TRUE)

  expect_equal(trained$nrow, task$nrow)
  expect_true(length(pc_cols) >= 2L)
  expect_true(assert_finite_functional_pca_tfd_columns(trained, pc_cols))
  expect_true("baseline_x" %in% trained$feature_names)
  expect_true(inherits(op$state$models[["marker_a"]]$interpol_op, "PipeOp"))
  expect_true(inherits(op$state$models[["marker_b"]]$interpol_op, "PipeOp"))
})


test_that("TFD FPCA reuses interpolation and FPCA at prediction", {
  task_train = make_functional_pca_tfd_case()
  task_test = make_functional_pca_tfd_case(offset = 0.2)
  op = po("functional_pca_tfd", interpol = TRUE, grid = "union", n_components = 2L)

  op$train(list(task_train))
  predicted = op$predict(list(task_test))[[1L]]
  pc_cols = grep("_pc_[0-9]+$", predicted$feature_names, value = TRUE)

  expect_equal(predicted$nrow, task_test$nrow)
  expect_true(length(pc_cols) >= 2L)
  expect_true(assert_finite_functional_pca_tfd_columns(predicted, pc_cols))
  expect_true(inherits(op$state$models[["marker_a"]]$interpol_op, "PipeOp"))
  expect_true(inherits(op$state$models[["marker_b"]]$interpol_op, "PipeOp"))
})


test_that("TFD FPCA can skip interpolation for regular TFD features", {
  task = make_functional_pca_tfd_case()
  feature_types = task$feature_types[id %in% c("marker_a", "marker_b"), type]
  skip_if_not(all(feature_types == "tfd_reg"))

  op = po("functional_pca_tfd", interpol = FALSE, n_components = 2L)
  trained = op$train(list(task))[[1L]]
  pc_cols = grep("_pc_[0-9]+$", trained$feature_names, value = TRUE)

  expect_true(length(pc_cols) >= 2L)
  expect_true(assert_finite_functional_pca_tfd_columns(trained, pc_cols))
  expect_true(all(vapply(
    op$state$models,
    function(model) is.null(model$interpol_op),
    logical(1)
  )))
})


test_that("TFD FPCA applies min_points independently to each feature", {
  task = make_functional_pca_tfd_case(sparse_feature = TRUE)
  op = po("functional_pca_tfd", min_points = 2L, interpol = TRUE, grid = "minmax", n_components = 2L)

  trained = op$train(list(task))[[1L]]
  pc_cols_a = grep("^marker_a_pc_[0-9]+$", trained$feature_names, value = TRUE)
  pc_cols_b = grep("^marker_b_pc_[0-9]+$", trained$feature_names, value = TRUE)
  result = as.data.table(trained$data(cols = c("id", pc_cols_a, pc_cols_b)))

  expect_true(length(pc_cols_a) >= 1L)
  expect_true(length(pc_cols_b) >= 1L)
  expect_true(all(is.na(as.matrix(result[id == 30, ..pc_cols_a]))))
  expect_true(all(is.finite(as.matrix(result[id == 30, ..pc_cols_b]))))
})
test_that("TFD FPCA deep-clones fitted interpolation and FPCA operators", {
  task = make_functional_pca_tfd_case()
  op = po(
    "functional_pca_tfd",
    interpol = TRUE,
    grid = "minmax",
    n_components = 2L
  )
  op$train(list(task))

  cl = op$clone(deep = TRUE)
  expect_false(identical(
    cl$state$models[["marker_a"]]$interpol_op,
    op$state$models[["marker_a"]]$interpol_op
  ))
  expect_false(identical(
    cl$state$models[["marker_a"]]$fpca_op,
    op$state$models[["marker_a"]]$fpca_op
  ))

  original_components = op$state$models[["marker_a"]]$fpca_op$param_set$values$n_components
  cl$state$models[["marker_a"]]$fpca_op$param_set$values$n_components = original_components + 1L
  expect_equal(
    op$state$models[["marker_a"]]$fpca_op$param_set$values$n_components,
    original_components
  )
})
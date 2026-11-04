library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)

make_functional_pca_long_case = function() {
  set.seed(9)
  ids = 1:30
  long = CJ(id = ids, fuptime = 0:4)
  subject_level = rnorm(length(ids), sd = 0.5)
  subject_slope = rnorm(length(ids), sd = 0.2)
  long[, marker_a := 2 + subject_level[id] + (0.3 + subject_slope[id]) * fuptime + rnorm(.N, sd = 0.05)]
  long[, marker_b := 5 - subject_level[id] + (0.2 - subject_slope[id]) * fuptime + rnorm(.N, sd = 0.05)]
  long[id == 30 & fuptime > 0, marker_a := NA_real_]

  baseline = data.table(
    id = ids,
    baseline_x = rnorm(length(ids)),
    time = 8 + ids / 2,
    event = rep(c(0, 1), length.out = length(ids))
  )
  task = TaskSurv$new("toy_functional_pca_long", baseline, time = "time", event = "event")
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  class(long) = c("Long", class(long))

  list(task = task, long = long)
}

assert_finite_functional_pca_long_columns = function(task, cols) {
  x = as.data.frame(task$data(cols = cols))
  all(vapply(x, function(column) all(is.finite(column)), logical(1)))
}


test_that("Long FPCA interpolates curves and retains ineligible rows with missing scores", {
  dat = make_functional_pca_long_case()
  op = po(
    "functional_pca_long",
    long_id_col = "id",
    long_time_col = "fuptime",
    feature_cols = c("marker_a", "marker_b"),
    min_points = 2L,
    interpol = TRUE,
    grid = "minmax",
    n_components = 2L
  )

  trained = op$train(list(dat$task, dat$long))[[1L]]
  pc_cols = grep("_pc_[0-9]+$", trained$feature_names, value = TRUE)
  result = as.data.table(trained$data(cols = c("id", pc_cols)))

  expect_equal(trained$nrow, dat$task$nrow)
  expect_true(length(pc_cols) >= 2L)
  eligible_scores = result[as.character(id) != "30", ..pc_cols]
  expect_true(all(vapply(as.data.frame(eligible_scores), function(x) all(is.finite(x)), logical(1))))
  pc_cols_a = grep("^marker_a_pc_[0-9]+$", pc_cols, value = TRUE)
  pc_cols_b = grep("^marker_b_pc_[0-9]+$", pc_cols, value = TRUE)
  expect_true(all(is.na(as.matrix(result[as.character(id) == "30", ..pc_cols_a]))))
  expect_true(all(is.finite(as.matrix(result[as.character(id) == "30", ..pc_cols_b]))))
  expect_true("baseline_x" %in% trained$feature_names)
})


test_that("Long FPCA reuses its fitted interpolation and FPCA at prediction", {
  train_dat = make_functional_pca_long_case()
  test_dat = make_functional_pca_long_case()
  test_dat$long[, marker_a := marker_a + 0.2]

  op = po(
    "functional_pca_long",
    long_id_col = "id",
    long_time_col = "fuptime",
    feature_cols = c("marker_a", "marker_b"),
    min_points = 2L,
    interpol = TRUE,
    grid = "union",
    n_components = 2L
  )
  op$train(list(train_dat$task, train_dat$long))
  predicted = op$predict(list(test_dat$task, test_dat$long))[[1L]]
  pc_cols = grep("_pc_[0-9]+$", predicted$feature_names, value = TRUE)

  expect_equal(predicted$nrow, test_dat$task$nrow)
  expect_true(length(pc_cols) >= 2L)
  predicted_data = as.data.table(predicted$data(cols = c("id", pc_cols)))
  eligible_scores = predicted_data[as.character(id) != "30", ..pc_cols]
  expect_true(all(vapply(as.data.frame(eligible_scores), function(x) all(is.finite(x)), logical(1))))
  pc_cols_a = grep("^marker_a_pc_[0-9]+$", pc_cols, value = TRUE)
  pc_cols_b = grep("^marker_b_pc_[0-9]+$", pc_cols, value = TRUE)
  expect_true(all(is.na(as.matrix(predicted_data[as.character(id) == "30", ..pc_cols_a]))))
  expect_true(all(is.finite(as.matrix(predicted_data[as.character(id) == "30", ..pc_cols_b]))))
})

test_that("Long FPCA deep-clones its fitted TFD operator", {
  dat = make_functional_pca_long_case()
  op = po(
    "functional_pca_long",
    long_id_col = "id",
    long_time_col = "fuptime",
    feature_cols = c("marker_a", "marker_b"),
    min_points = 2L,
    interpol = TRUE,
    grid = "minmax",
    n_components = 2L
  )
  op$train(list(dat$task, dat$long))

  cl = op$clone(deep = TRUE)
  expect_false(identical(cl$state$fpca, op$state$fpca))
  expect_false(identical(
    cl$state$fpca$state$models[["marker_a"]]$fpca_op,
    op$state$fpca$state$models[["marker_a"]]$fpca_op
  ))

  original_min_points = op$state$fpca$state$min_points
  cl$state$fpca$state$min_points = original_min_points + 1L
  expect_equal(op$state$fpca$state$min_points, original_min_points)
})
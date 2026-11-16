library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)


make_pipeline_long_task = function() {
  set.seed(1)
  
  ids = 1:60
  times = 0:4
  
  baseline = data.table(
    id = ids,
    time = runif(length(ids), min = 4, max = 14),
    event = rep(c(1, 0), length.out = length(ids)),
    baselineAge = rnorm(length(ids), mean = 55, sd = 10)
  )
  
  # These subjects do not remain at risk until landmark time 2.
  baseline[id %in% c(7L, 50L), time := 1.5]
  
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
  
  # Subjects 48 and 60 have fewer than two valid marker_a measurements.
  long[id %in% c(48L, 60L) & fuptime > 0, marker_a := NA_real_]
  
  task = TaskSurv$new(
    id = "toy_pipeline_landmark_long",
    backend = baseline,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  list(
    task = task,
    long = long,
    features = c("marker_a", "marker_b")
  )
}


test_that("Long pipeline without a summary operator needs no long table", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = NULL,
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = NULL,
    drop_empty = TRUE,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("Long pipeline with random effects and imputation trains and predicts", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = dat$features,
    summary_op = po(
      "random_effect_long",
      long_id_col = "id",
      long_time_col = "fuptime",
      feature_cols = dat$features
    ),
    min_points = 2L,
    drop_empty = FALSE,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed by landmarking; subject 60 remains with imputed effects.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("Long pipeline with drop_empty TRUE removes subjects below min_points", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = dat$features,
    summary_op = po(
      "random_effect_long",
      long_id_col = "id",
      long_time_col = "fuptime",
      feature_cols = dat$features
    ),
    min_points = 2L,
    drop_empty = TRUE,
    graph_learner = TRUE
  )
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is before the landmark; subject 60 fails min_points.
  expect_equal(length(prediction$row_ids), length(test_rows) - 2L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("Long pipeline returns a Graph when graph_learner is FALSE", {
  graph = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = NULL,
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = NULL,
    graph_learner = FALSE
  )
  
  expect_true(inherits(graph, "Graph"))
})


test_that("Long pipeline passes min_points to the summary operator", {
  dat = make_pipeline_long_task()
  
  graph = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_features = dat$features,
    summary_op = po(
      "random_effect_long",
      feature_cols = dat$features,
      min_points = 1L
    ),
    min_points = 2L,
    graph_learner = FALSE
  )
  
  expect_equal(
    graph$pipeops[["proba.random_effect_long"]]$param_set$values$min_points,
    2L
  )
})


test_that("Long pipeline rejects a summary operator with incompatible channels", {
  dat = make_pipeline_long_task()
  
  expect_error(
    pipeline_landmark_surv_long(
      learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
      long = dat$long,
      landmark_time = 2,
      summary_op = po("random_effect_tfd")
    ),
    "must have 'task' and 'long' inputs"
  )
})



test_that("Long pipeline supports the last-value summary operator", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = dat$features,
    summary_op = po(
      "last_value_long",
      long_id_col = "id",
      long_time_col = "fuptime",
      feature_cols = dat$features
    ),
    min_points = 2L,
    drop_empty = FALSE,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("Long pipeline supports the mean-value summary operator", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = dat$features,
    summary_op = po(
      "mean_value_long",
      long_id_col = "id",
      long_time_col = "fuptime",
      feature_cols = dat$features
    ),
    min_points = 2L,
    drop_empty = FALSE,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})

test_that("Long pipeline supports functional PCA as a summary operator", {
  dat = make_pipeline_long_task()
  train_rows = 1:48
  test_rows = 49:60

  pipeline = pipeline_landmark_surv_long(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    long = dat$long,
    landmark_time = 2,
    cohort_action = "filter",
    long_id_col = "id",
    long_time_col = "fuptime",
    long_features = dat$features,
    summary_op = po(
      "functional_pca_long",
      long_id_col = "id",
      long_time_col = "fuptime",
      feature_cols = dat$features,
      min_points = 2L,
      interpol = TRUE,
      grid = "minmax",
      n_components = 2L
    ),
    min_points = 2L,
    drop_empty = FALSE,
    graph_learner = TRUE
  )

  suppressMessages(
    suppressWarnings(
      pipeline$train(dat$task, row_ids = train_rows)
    )
  )

  fpca = pipeline$graph_model$pipeops[["proba.functional_pca_long"]]
  expect_setequal(names(fpca$state$fpca$state$models), dat$features)

  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(dat$task, row_ids = test_rows)
    )
  )

  expect_s3_class(prediction, "PredictionSurv")
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})
test_that("Long pipeline reports cohort exclusions during prediction", {
  dat = make_pipeline_long_task()
  train_rows = setdiff(1:45, 7L)
  test_rows = c(7L, 48L, 49L)

  make_pipeline = function(cohort_action) {
    pipeline_landmark_surv_long(
      learner = lrn("surv.coxph"),
      long = dat$long,
      landmark_time = 2,
      long_features = dat$features,
      min_points = 2L,
      drop_empty = TRUE,
      cohort_action = cohort_action,
      summary_op = po(
        "last_value_long",
        feature_cols = dat$features
      ),
      graph_learner = TRUE
    )
  }

  pipeline_error = make_pipeline("error")
  pipeline_error$train(dat$task, row_ids = train_rows)
  error = tryCatch(
    pipeline_error$predict(dat$task, row_ids = test_rows),
    error = identity
  )

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "ids: '7'")
  expect_match(conditionMessage(error), "feature 'marker_a' ids: '48'")

  pipeline_filter = make_pipeline("filter")
  pipeline_filter$train(dat$task, row_ids = train_rows)
  cohort_warning = NULL
  prediction = withCallingHandlers(
    pipeline_filter$predict(dat$task, row_ids = test_rows),
    warning = function(w) {
      if (inherits(w, "mlr3landmarking_cohort_warning")) {
        cohort_warning <<- w
      }
      invokeRestart("muffleWarning")
    }
  )

  expect_s3_class(cohort_warning, "mlr3landmarking_cohort_warning")
  warning_message = conditionMessage(cohort_warning)
  expect_match(warning_message, "ids: '7'")
  expect_match(warning_message, "feature 'marker_a' ids: '48'")
  expect_identical(prediction$row_ids, 49L)
})

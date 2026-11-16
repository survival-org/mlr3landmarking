library(testthat)
library(mlr3)
library(mlr3proba)
library(mlr3pipelines)
library(data.table)
library(tf)


make_pipeline_tfd_task = function() {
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
    id = "toy_pipeline_landmark_tfd",
    backend = task_data,
    time = "time",
    event = "event"
  )
  
  task$col_roles$group = "id"
  task$col_roles$feature = setdiff(task$col_roles$feature, "id")
  
  task
}


test_that("TFD pipeline without a summary operator trains and predicts on held-out rows", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = NULL,
    drop_empty = TRUE,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("TFD pipeline with random effects and imputation trains and predicts", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po("random_effect_tfd"),
    drop_empty = FALSE,
    min_points = 2L,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed by landmarking; subject 60 remains with imputed effects.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("TFD pipeline with drop_empty TRUE removes subjects below min_points", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po("random_effect_tfd"),
    drop_empty = TRUE,
    min_points = 2L,
    graph_learner = TRUE
  )
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is before the landmark and subject 60 fails min_points.
  expect_equal(length(prediction$row_ids), length(test_rows) - 2L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("TFD pipeline returns a Graph when graph_learner is FALSE", {
  graph = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = NULL,
    graph_learner = FALSE
  )
  
  expect_true(inherits(graph, "Graph"))
})


test_that("TFD pipeline passes min_points to the summary operator", {
  graph = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po("random_effect_tfd", min_points = 1L),
    min_points = 2L,
    graph_learner = FALSE
  )
  
  expect_equal(
    graph$pipeops[["proba.random_effect_tfd"]]$param_set$values$min_points,
    2L
  )
})


test_that("TFD pipeline rejects summary operators with incompatible channels", {
  expect_error(
    pipeline_landmark_surv_tfd(
      learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
      landmark_time = 2,
      summary_op = po("random_effect_long")
    ),
    "must have exactly one 'input' and one 'output' channel"
  )
})



test_that("TFD pipeline supports the last-value summary operator", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po("last_value_tfd"),
    drop_empty = FALSE,
    min_points = 2L,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})


test_that("TFD pipeline supports the mean-value summary operator", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60
  
  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po("mean_value_tfd"),
    drop_empty = FALSE,
    min_points = 2L,
    graph_learner = TRUE
  )
  
  expect_true(inherits(pipeline, "GraphLearner"))
  
  suppressMessages(
    suppressWarnings(
      pipeline$train(task, row_ids = train_rows)
    )
  )
  
  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )
  
  # Subject 50 is removed because its survival time is before the landmark.
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})

test_that("TFD pipeline supports functional PCA as a summary operator", {
  task = make_pipeline_tfd_task()
  train_rows = 1:48
  test_rows = 49:60

  pipeline = pipeline_landmark_surv_tfd(
    learner = as_learner(
      po("imputemean") %>>% po("scale") %>>% lrn("surv.coxph")
    ),
    landmark_time = 2,
    cohort_action = "filter",
    summary_op = po(
      "functional_pca_tfd",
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
      pipeline$train(task, row_ids = train_rows)
    )
  )

  fpca = pipeline$graph_model$pipeops[["proba.functional_pca_tfd"]]
  expect_setequal(names(fpca$state$models), c("marker_a", "marker_b"))

  prediction = suppressMessages(
    suppressWarnings(
      pipeline$predict(task, row_ids = test_rows)
    )
  )

  expect_s3_class(prediction, "PredictionSurv")
  expect_equal(length(prediction$row_ids), length(test_rows) - 1L)
  score = prediction$score(msr("surv.cindex"))
  expect_true(is.finite(as.numeric(score[[1L]])))
})
test_that("TFD pipeline reports cohort exclusions during prediction", {
  task = make_pipeline_tfd_task()
  train_rows = setdiff(1:45, 7L)
  test_rows = c(7L, 48L, 49L)

  make_pipeline = function(cohort_action) {
    pipeline_landmark_surv_tfd(
      learner = lrn("surv.coxph"),
      landmark_time = 2,
      min_points = 2L,
      drop_empty = TRUE,
      cohort_action = cohort_action,
      summary_op = po("last_value_tfd"),
      graph_learner = TRUE
    )
  }

  pipeline_error = make_pipeline("error")
  pipeline_error$train(task, row_ids = train_rows)
  error = tryCatch(
    pipeline_error$predict(task, row_ids = test_rows),
    error = identity
  )

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "ids: '7'")
  expect_match(conditionMessage(error), "feature 'marker_a' ids: '48'")

  pipeline_filter = make_pipeline("filter")
  pipeline_filter$train(task, row_ids = train_rows)
  cohort_warning = NULL
  prediction = withCallingHandlers(
    pipeline_filter$predict(task, row_ids = test_rows),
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

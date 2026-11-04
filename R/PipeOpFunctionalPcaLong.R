#' @title Functional Principal Components from Longitudinal Data
#'
#' @name mlr_pipeops_functional_pca_long
#' @aliases PipeOpFunctionalPcaLong
#' @description
#' Converts a separate Long table to functional curves and extracts
#' functional principal component scores, optionally interpolating first.
#'
#' @details
#' The operator expects a survival task with one group ID and a Long table
#' containing subject IDs, measurement times, and numeric longitudinal
#' features. If `feature_cols` is `NULL`, all numeric columns except the ID
#' and time columns are selected. IDs are aligned to the task's group column.
#'
#' A separate univariate FPCA model is fitted for each selected feature.
#' Subjects with fewer than `min_points` valid measurements for one feature
#' receive missing scores for that feature; scores for other features are
#' calculated independently. Training stops with a feature-specific error if
#' no subject meets `min_points` for a selected feature.
#'
#' The operator internally converts the Long measurements to TFD curves and
#' delegates interpolation and FPCA to the TFD implementation. `interpol`,
#' `grid`, and `n_components` have the same meaning as for
#' `functional_pca_tfd`. Interpolation uses linear interpolation without
#' extrapolation by default, and the result must be regular for FPCA. If
#' `interpol` is `FALSE`, the generated curves must already have regular TFD
#' type. The operator itself does not perform landmarking; in a landmark
#' pipeline, `landmark_long` should precede it so the Long input contains only
#' measurements available by the landmark.
#'
#' @section Parameters:
#' \describe{
#' \item{long_id_col (character(1))}{Subject ID column in Long. Default is
#' `"id"`.}
#' \item{long_time_col (character(1))}{Measurement-time column in Long.
#' Default is `"fuptime"`.}
#' \item{feature_cols (character)}{Longitudinal features to summarize. If
#' `NULL`, numeric columns other than the ID and time columns are selected.}
#' \item{min_points (integer(1))}{Minimum valid measurements per subject
#' and feature. Default is 2.}
#' \item{interpol (logical(1))}{Whether to interpolate each feature before
#' FPCA. Default is TRUE.}
#' \item{grid (character(1) or numeric vector)}{Grid passed to
#' `fda.interpol` when `interpol` is TRUE: `"union"`, `"intersect"`,
#' `"minmax"`, or a numeric sequence of at least two finite, strictly
#' increasing values. Default is `"minmax"`.}
#' \item{n_components (integer(1))}{Number of component scores extracted
#' separately for each feature. Default is 2.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.functional_pca_long.
#'
#' @section Input and Output Channels:
#' The `task` input accepts a TaskSurv and `long` accepts a Long table. The
#' `output` channel returns the task with numeric component-score columns;
#' other task features, targets, IDs, and rows are retained.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#'
#' set.seed(1)
#' ids = 1:24
#' long = CJ(id = ids, fuptime = 0:4)
#' subject = rnorm(length(ids))
#' long[, marker_a := 2 + subject[id] + 0.25 * fuptime + rnorm(.N, sd = 0.1)]
#' long[, marker_b := 4 - subject[id] + 0.15 * fuptime + rnorm(.N, sd = 0.1)]
#' features = c("marker_a", "marker_b")
#' baseline = data.table(
#'   id = ids,
#'   time = runif(length(ids), min = 6, max = 12),
#'   event = rep(c(0, 1), length.out = length(ids)),
#'   baseline_x = rnorm(length(ids))
#' )
#' task = TaskSurv$new("toy_fpca_long", baseline, time = "time", event = "event")
#' task$col_roles$group = "id"
#' task$col_roles$feature = setdiff(task$col_roles$feature, "id")
#' class(long) = c("Long", class(long))
#'
#' fpca = po("functional_pca_long", long_id_col = "id",
#'   long_time_col = "fuptime", feature_cols = features,
#'   min_points = 2L, interpol = TRUE, grid = "minmax", n_components = 2L)
#' task_fpca = fpca$train(list(task, long))[[1L]]
#' task_fpca$feature_names
#'
#' # In a pipeline, landmark_long supplies the task and landmark-filtered Long table.
#' pipeline = pipeline_landmark_surv_long(
#'   learner = lrn("surv.coxph"),
#'   long = long,
#'   landmark_time = 2,
#'   long_id_col = "id",
#'   long_time_col = "fuptime",
#'   long_features = features,
#'   summary_op = po("functional_pca_long", long_id_col = "id",
#'     long_time_col = "fuptime", feature_cols = features,
#'     min_points = 2L, interpol = TRUE, grid = "minmax"),
#'   min_points = 2L,
#'   drop_empty = TRUE,
#'   graph_learner = TRUE
#' )
#' split = partition(task, ratio = 0.75)
#' pipeline$train(task, row_ids = split$train)
#' prediction = pipeline$predict(task, row_ids = split$test)
#' prediction
#'
#' @export
PipeOpFunctionalPcaLong = R6::R6Class(
  "PipeOpFunctionalPcaLong",
  inherit = mlr3pipelines::PipeOp,
  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (character(1)) Unique identifier of the PipeOp.
    initialize = function(id = "proba.functional_pca_long") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          long_id_col = paradox::p_uty(init = "id", tags = c("train", "predict")),
          long_time_col = paradox::p_uty(init = "fuptime", tags = c("train", "predict")),
          feature_cols = paradox::p_uty(tags = c("train", "predict")),
          min_points = paradox::p_int(lower = 1, init = 2, tags = c("train", "predict")),
          interpol = paradox::p_lgl(init = TRUE, tags = c("train", "predict")),
          grid = paradox::p_uty(init = "minmax", tags = "train"),
          n_components = paradox::p_int(lower = 1, init = 2, tags = "train")
        ),
        input = data.table::data.table(
          name = c("task", "long"),
          train = c("Task", "Long"),
          predict = c("Task", "Long")
        ),
        output = data.table::data.table(name = "output", train = "Task", predict = "Task"),
        packages = c("mlr3", "mlr3proba", "mlr3pipelines", "mlr3fda", "data.table", "tf", "checkmate")
      )
    }
  ),
  private = list(
    deep_clone = function(name, value) {
      if (name == "state" && !is.null(value$fpca)) {
        value$fpca = value$fpca$clone(deep = TRUE)
      }
      value
    },

    .train = function(inputs) {
      task = inputs[[1L]]
      long = data.table::as.data.table(inputs[[2L]])
      pv = self$param_set$values
      id_col = private$.get_id_col(task)
      features = private$.get_feature_cols(long, pv)
      prep = private$.prepare(task, long, id_col, features, pv)

      fpca = mlr3pipelines::po(
        "functional_pca_tfd",
        min_points = pv$min_points,
        interpol = pv$interpol,
        grid = pv$grid,
        n_components = pv$n_components
      )
      fit_task = private$.make_tfd_task(task, prep, id_col, features)
      fitted = fpca$train(list(fit_task))[[1L]]
      pc_cols = setdiff(fitted$feature_names, task$feature_names)
      if (!length(pc_cols)) stop("FPCA did not produce component features.", call. = FALSE)

      self$state = list(
        id_col = id_col,
        long_id_col = pv$long_id_col,
        long_time_col = pv$long_time_col,
        feature_cols = features,
        min_points = pv$min_points,
        interpol = pv$interpol,
        grid = pv$grid,
        n_components = pv$n_components,
        fpca = fpca,
        pc_cols = pc_cols
      )
      list(private$.assemble(task, fitted, pc_cols, id_col))
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      long = data.table::as.data.table(inputs[[2L]])
      st = self$state
      if (is.null(st$fpca)) stop("PipeOpFunctionalPcaLong was not trained.", call. = FALSE)

      pv = list(
        long_id_col = st$long_id_col,
        long_time_col = st$long_time_col,
        min_points = st$min_points
      )
      prep = private$.prepare(task, long, st$id_col, st$feature_cols, pv)
      fit_task = private$.make_tfd_task(task, prep, st$id_col, st$feature_cols)
      fitted = st$fpca$predict(list(fit_task))[[1L]]
      list(private$.assemble(task, fitted, st$pc_cols, st$id_col))
    },

    .prepare = function(task, long, id_col, features, pv) {
      ids = as.character(task$data(cols = id_col)[[id_col]])
      if (anyDuplicated(ids)) stop("Task group IDs must be unique.", call. = FALSE)

      tab = data.table::data.table(
        id = as.character(long[[pv$long_id_col]]),
        arg = as.numeric(long[[pv$long_time_col]])
      )
      for (nm in features) tab[, (nm) := as.numeric(long[[nm]])]
      tab = tab[!is.na(id) & is.finite(arg)]
      list(tab = tab, ids = ids)
    },

    .make_tfd_task = function(task, prep, id_col, features) {
      keep_cols = unique(c(id_col, task$feature_names, task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      ids = as.character(dt[[id_col]])

      for (nm in features) {
        curve_values = lapply(ids, function(subject_id) {
          obs = prep$tab[id == subject_id & is.finite(get(nm))]
          as.numeric(obs[[nm]])
        })
        curve_args = lapply(ids, function(subject_id) {
          obs = prep$tab[id == subject_id & is.finite(get(nm))]
          as.numeric(obs$arg)
        })
        names(curve_values) = ids
        names(curve_args) = ids

        curve = tf::tfd(curve_values, arg = curve_args)
        names(curve) = ids
        dt[[nm]] = curve
      }

      backend = mlr3::as_data_backend(dt)
      out = mlr3proba::TaskSurv$new(
        id = task$id,
        backend = backend,
        time = task$target_names[1L],
        event = task$target_names[2L]
      )
      out$col_roles$group = id_col
      out$col_roles$feature = setdiff(out$col_roles$feature, id_col)
      out
    },

    .assemble = function(task, scores, pc_cols, id_col) {
      keep_cols = unique(c(id_col, task$feature_names, task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig = dt[[id_col]]
      ids = as.character(id_orig)

      if (is.null(scores)) {
        for (nm in pc_cols) dt[[nm]] = NA_real_
      } else {
        score_data = data.table::as.data.table(scores$data(cols = c(id_col, pc_cols)))
        score_ids = as.character(score_data[[id_col]])
        for (nm in pc_cols) dt[[nm]] = score_data[[nm]][match(ids, score_ids)]
      }

      if (is.factor(id_orig)) dt[, (id_col) := factor(get(id_col), levels = levels(id_orig))]
      backend = mlr3::as_data_backend(dt)
      out = mlr3proba::TaskSurv$new(
        id = task$id,
        backend = backend,
        time = task$target_names[1L],
        event = task$target_names[2L]
      )
      out$col_roles$group = id_col
      out$col_roles$feature = setdiff(out$col_roles$feature, id_col)
      out
    },

    .get_feature_cols = function(long, pv) {
      features = pv$feature_cols
      if (is.null(features)) {
        features = names(long)[vapply(long, is.numeric, logical(1))]
        features = setdiff(features, c(pv$long_id_col, pv$long_time_col))
      }
      checkmate::assert_character(features, min.len = 1L)
      missing = setdiff(c(pv$long_id_col, pv$long_time_col, features), names(long))
      if (length(missing)) stop("Long table is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
      features
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) != 1L) stop("Task must have exactly one group column.", call. = FALSE)
      id_col[[1L]]
    }
  )
)

register_pipeop("functional_pca_long", PipeOpFunctionalPcaLong)

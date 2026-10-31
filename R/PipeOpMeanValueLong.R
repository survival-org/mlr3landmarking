#' @title Mean-Value Feature Extraction from a Longitudinal Table
#'
#' @name mlr_pipeops_mean_value_long
#' @aliases PipeOpMeanValueLong
#' @description
#' Adds the mean of valid longitudinal observations for each subject and
#' selected feature to a survival task.
#'
#' @details
#' The Long input is expected to have been filtered by a landmarking PipeOp.
#' Missing and non-finite times and values are ignored. Subjects with fewer
#' than min_points valid observations receive NA for that feature and remain
#' in the task.
#'
#' @section Parameters:
#' \describe{
#' \item{long_id_col (character(1))}{Subject ID column in Long. Default is id.}
#' \item{long_time_col (character(1))}{Measurement-time column in Long.
#' Default is fuptime.}
#' \item{feature_cols (character)}{Features to summarize. If NULL, numeric
#' columns except ID and time are selected automatically.}
#' \item{min_points (integer(1))}{Minimum valid observations required per
#' subject and feature. Default is 1.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.mean_value_long.
#'
#' @section Input and Output Channels:
#' The inputs are task, accepting a TaskSurv, and long, accepting a Long
#' table. The output channel output returns the TaskSurv with mean-value
#' features added.
#'
#' @export
PipeOpMeanValueLong = R6::R6Class(
  "PipeOpMeanValueLong",
  inherit = mlr3pipelines::PipeOp,

  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (character(1)) Unique identifier of the PipeOp.
    initialize = function(id = "proba.mean_value_long") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          long_id_col = paradox::p_uty(
            init = "id",
            tags = c("train", "predict")
          ),
          long_time_col = paradox::p_uty(
            init = "fuptime",
            tags = c("train", "predict")
          ),
          feature_cols = paradox::p_uty(
            tags = c("train", "predict")
          ),
          min_points = paradox::p_int(
            lower = 1,
            init = 1,
            tags = c("train", "predict")
          )
        ),
        input = data.table::data.table(
          name = c("task", "long"),
          train = c("Task", "Long"),
          predict = c("Task", "Long")
        ),
        output = data.table::data.table(
          name = "output",
          train = "Task",
          predict = "Task"
        ),
        packages = c("mlr3", "mlr3proba", "data.table", "checkmate")
      )
    }
  ),

  private = list(
    .train = function(inputs) {
      task = inputs[[1L]]
      long = data.table::as.data.table(inputs[[2L]])
      pv = self$param_set$values

      checkmate::assert_string(pv$long_id_col)
      checkmate::assert_string(pv$long_time_col)
      checkmate::assert_int(pv$min_points, lower = 1L)

      id_col = private$.get_id_col(task)
      feature_cols = private$.get_feature_cols(
        long,
        pv$long_id_col,
        pv$long_time_col,
        pv$feature_cols
      )

      self$state = list(
        id_col = id_col,
        long_id_col = pv$long_id_col,
        long_time_col = pv$long_time_col,
        feature_cols = feature_cols,
        min_points = pv$min_points
      )

      list(private$.transform(task, long, self$state))
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      long = data.table::as.data.table(inputs[[2L]])
      st = self$state

      if (is.null(st$feature_cols)) {
        stop("PipeOpMeanValueLong was not trained.", call. = FALSE)
      }

      list(private$.transform(task, long, st))
    },

    .transform = function(task, long, st) {
      required_cols = c(st$long_id_col, st$long_time_col, st$feature_cols)
      missing_cols = setdiff(required_cols, names(long))

      if (length(missing_cols)) {
        stop(
          "Long table is missing required columns: ",
          paste(missing_cols, collapse = ", "),
          call. = FALSE
        )
      }

      keep_cols = unique(c(st$id_col, task$feature_names, task$target_names))
      dt_task = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig = dt_task[[st$id_col]]
      dt_task[, (st$id_col) := as.character(get(st$id_col))]

      id_col = st$id_col
      dt_summary = unique(dt_task[, ..id_col])

      for (nm in st$feature_cols) {
        tab = data.table::data.table(
          id = as.character(long[[st$long_id_col]]),
          arg = as.numeric(long[[st$long_time_col]]),
          value = as.numeric(long[[nm]])
        )
        tab = tab[
          !is.na(id) & is.finite(arg) & is.finite(value)
        ]

        feature_summary = tab[, .(
          n = .N,
          value = mean(value)
        ), by = "id"]

        min_points = st$min_points
        feature_summary[n < min_points, value := NA_real_]

        feature_name = paste0(nm, "_mean_value")
        data.table::setnames(
          feature_summary,
          old = c("id", "value"),
          new = c(st$id_col, feature_name)
        )

        if (feature_name %in% names(dt_task)) {
          stop(
            sprintf("Output feature '%s' already exists in the task.", feature_name),
            call. = FALSE
          )
        }

        dt_summary = feature_summary[dt_summary, on = st$id_col]
      }

      dt_new = dt_summary[dt_task, on = st$id_col]

      if (is.factor(id_orig)) {
        dt_new[, (st$id_col) := factor(
          get(st$id_col),
          levels = levels(id_orig)
        )]
      }

      backend = mlr3::as_data_backend(dt_new)
      new_task = mlr3proba::TaskSurv$new(
        id = task$id,
        backend = backend,
        time = task$target_names[1L],
        event = task$target_names[2L]
      )
      new_task$col_roles$group = st$id_col
      new_task$col_roles$feature = setdiff(
        new_task$col_roles$feature,
        st$id_col
      )

      new_task
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group

      if (length(id_col) != 1L) {
        stop("Task must have exactly one group column.", call. = FALSE)
      }

      id_col[[1L]]
    },

    .get_feature_cols = function(long, id_col, time_col, feature_cols) {
      if (is.null(feature_cols)) {
        numeric_cols = names(long)[
          vapply(long, is.numeric, logical(1))
        ]
        feature_cols = setdiff(numeric_cols, c(id_col, time_col))
      }

      checkmate::assert_character(feature_cols, min.len = 1L)
      missing_cols = setdiff(feature_cols, names(long))

      if (length(missing_cols)) {
        stop(
          "Unknown longitudinal features: ",
          paste(missing_cols, collapse = ", "),
          call. = FALSE
        )
      }

      feature_cols
    }
  )
)

register_pipeop("mean_value_long", PipeOpMeanValueLong)
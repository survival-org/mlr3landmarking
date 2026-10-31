#' @title Last-Value Feature Extraction from a Longitudinal Table
#'
#' @name mlr_pipeops_last_value_long
#' @aliases PipeOpLastValueLong
#' @description
#' Adds the last valid observation up to the landmark as a feature to a
#' survival task. Longitudinal measurements are supplied through a separate
#' Long input.
#'
#' @details
#' For each subject and selected feature, the PipeOp takes the observation
#' with the greatest measurement time. Measurements with missing or
#' non-finite times or values are ignored. Subjects with fewer than
#' `min_points` valid observations receive `NA` for that feature and remain
#' in the task.
#'
#' The Long input is expected to have been filtered by a landmarking PipeOp,
#' so it should contain only measurements at or before the landmark.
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
#' @param id PipeOp identifier. Defaults to proba.last_value_long.
#'
#' @section Input and Output Channels:
#' The inputs are `task`, accepting a TaskSurv, and `long`, accepting a Long
#' table. The output channel `output` returns the TaskSurv with the last-value
#' features added.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#'
#' ids = 1:10
#' task = TaskSurv$new(
#'   "toy_last_value",
#'   data.table(
#'     id = ids,
#'     baseline_x = seq_len(length(ids)),
#'     time = 10 + ids,
#'     status = rep(c(0, 1), length.out = length(ids))
#'   ),
#'   time = "time",
#'   event = "status"
#' )
#' task$col_roles$group = "id"
#'
#' long = data.table(
#'   id = rep(ids, each = 3),
#'   fuptime = rep(0:2, times = length(ids)),
#'   marker = rep(c(1.1, 1.4, 1.8), times = length(ids))
#' )
#' class(long) = c("Long", class(long))
#'
#' op = po(
#'   "last_value_long",
#'   long_id_col = "id",
#'   long_time_col = "fuptime",
#'   feature_cols = "marker",
#'   min_points = 2L
#' )
#' result = op$train(list(task, long))
#' head(result[[1L]]$data())
#'
#' @export
PipeOpLastValueLong = R6::R6Class(
  "PipeOpLastValueLong",
  inherit = mlr3pipelines::PipeOp,
  
  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (`character(1)`) Unique identifier of the PipeOp.
    initialize = function(id = "proba.last_value_long") {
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
      checkmate::assert_int(pv$min_points, lower = 1)
      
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
        stop("PipeOpLastValueLong was not trained.", call. = FALSE)
      }
      
      list(private$.transform(task, long, st))
    },
    
    .transform = function(task, long, st) {
      required_cols = c(
        st$long_id_col,
        st$long_time_col,
        st$feature_cols
      )
      missing_cols = setdiff(required_cols, names(long))
      
      if (length(missing_cols)) {
        stop(
          "Long table is missing required columns: ",
          paste(missing_cols, collapse = ", "),
          call. = FALSE
        )
      }
      
      keep_cols = unique(c(
        st$id_col,
        task$feature_names,
        task$target_names
      ))
      dt_task = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig = dt_task[[st$id_col]]
      dt_task[, (st$id_col) := as.character(get(st$id_col))]
      
      # Start with every task ID so subjects without usable measurements remain.
      id_col = st$id_col
      dt_summary = unique(dt_task[, ..id_col])
      
      for (nm in st$feature_cols) {
        tab = data.table::data.table(
          id = as.character(long[[st$long_id_col]]),
          arg = as.numeric(long[[st$long_time_col]]),
          value = as.numeric(long[[nm]]),
          source_row = seq_len(nrow(long))
        )
        
        tab = tab[
          !is.na(id) &
            is.finite(arg) &
            is.finite(value)
        ]
        
        # Order ties by their original row position; the last row at the
        # latest measurement time is selected.
        data.table::setorderv(tab, c("id", "arg", "source_row"))
        
        last_value = tab[, {
          if (.N < st$min_points) {
            .(value = NA_real_)
          } else {
            .(value = value[.N])
          }
        }, by = "id"]
        
        feature_name = paste0(nm, "_last_value")
        data.table::setnames(
          last_value,
          old = c("id", "value"),
          new = c(st$id_col, feature_name)
        )
        
        if (feature_name %in% names(dt_task)) {
          stop(
            sprintf("Output feature '%s' already exists in the task.", feature_name),
            call. = FALSE
          )
        }
        
        # Left join preserves task IDs that had no valid longitudinal data.
        dt_summary = last_value[dt_summary, on = st$id_col]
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

register_pipeop("last_value_long", PipeOpLastValueLong)
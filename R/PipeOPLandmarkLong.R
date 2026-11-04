#' @title Landmarking of a Survival Task with a Longitudinal Table
#'
#' @name mlr_pipeops_landmark_long
#' @aliases PipeOpLandmarkLong
#' @description
#' Filters a survival task and a separate longitudinal table at a fixed
#' landmark time. The PipeOp removes subjects who are no longer at risk,
#' rebases their survival times, and returns a filtered Long table on a
#' second output channel.
#'
#' @details
#' The input task must have exactly one subject identifier in
#' task$col_roles$group. The first and second targets are interpreted as
#' survival time and event. Longitudinal rows are retained only for at-risk
#' subjects and measurements at or before the landmark.
#'
#' If drop_empty is TRUE, subjects must have at least min_points non-missing
#' observations for every selected feature. If drop_empty is FALSE, subjects
#' remain in the task when at least one filtered Long row exists overall;
#' missing measurements are not fabricated. The PipeOp stops if the filtered
#' Long table has no rows at all, regardless of drop_empty.
#'
#' By default, the PipeOp errors if it would remove subjects from the landmark
#' cohort. Use \code{prepare_landmark_cohort()} before resampling. Set
#' \code{cohort_action = "filter"} to retain the previous filtering behavior
#' with a warning.
#'
#' @section Parameters:
#' \describe{
#' \item{landmark_time (numeric(1))}{Non-negative landmark time. Subjects with
#' survival time less than or equal to it are removed; remaining times are
#' rebased by subtracting it.}
#' \item{drop_empty (logical(1))}{Whether to remove subjects failing
#' min_points for one or more selected features when
#' \code{cohort_action = "filter"}. Default is TRUE.}
#' \item{min_points (integer(1))}{Minimum non-missing measurements per subject
#' and feature, counted up to and including the landmark. Default is 1.}
#' \item{long (data.frame or data.table)}{Longitudinal data containing the
#' configured ID, time, and feature columns.}
#' \item{long_id_col (character(1))}{Subject ID column in long. Default is id.}
#' \item{long_time_col (character(1))}{Measurement-time column in long.
#' Default is fuptime.}
#' \item{long_features (character)}{Feature columns to retain. If NULL,
#' numeric columns except ID and time are detected automatically.}
#' \item{cohort_action (character(1))}{Action when subjects would be removed
#' from the landmark cohort. \code{error} stops with their IDs; \code{filter}
#' removes them and warns. Default is \code{error}.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.landmark_long.
#'
#' @section Input and Output Channels:
#' The input channel input accepts a Task. The output channels are task, a
#' rebased TaskSurv, and long, a filtered data.table with class Long.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#'
#' set.seed(1)
#' ids = 1:20
#' task = TaskSurv$new(
#'   "toy_long",
#'   data.table(
#'     id = ids,
#'     baseline_x = rnorm(length(ids)),
#'     time = seq(5, 24, length.out = length(ids)),
#'     status = rep(c(0, 1), length.out = length(ids))
#'   ),
#'   time = "time",
#'   event = "status"
#' )
#' task$col_roles$group = "id"
#'
#' long = data.table(
#'   id = rep(ids, each = 4),
#'   fuptime = rep(0:3, times = length(ids))
#' )
#' long[, marker := 2 + id * 0.03 + 0.15 * fuptime + rnorm(.N, sd = 0.1)]
#'
#' op = po("landmark_long", landmark_time = 2, long = long,
#'   long_features = "marker", min_points = 2L, drop_empty = TRUE)
#' result = op$train(list(task))
#' result$task$nrow
#' head(result$long)
#'
#' @export
PipeOpLandmarkLong = R6::R6Class(
  "PipeOpLandmarkLong",
  inherit = mlr3pipelines::PipeOp,

  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (`character(1)`) Unique identifier of the PipeOp.
    initialize = function(id = "proba.landmark_long") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          landmark_time = paradox::p_dbl(lower = 0, tags = c("train","predict")),
          drop_empty    = paradox::p_lgl(init = TRUE, tags = c("train","predict")),
          min_points    = paradox::p_int(lower = 1, init = 1, tags = c("train","predict")),
          long          = paradox::p_uty(tags = c("train","predict")),
          long_id_col   = paradox::p_uty(init = "id",      tags = c("train","predict")),
          long_time_col = paradox::p_uty(init = "fuptime", tags = c("train","predict")),
          long_features = paradox::p_uty(tags = c("train","predict")),
          cohort_action = paradox::p_fct(
            levels = c("error", "filter"), init = "error",
            tags = c("train", "predict")
          )
        ),
        input  = data.table::data.table(
          name   = "input",
          train  = "Task",
          predict= "Task"
        ),
        # Expose the rebased Task and filtered Long table on separate channels.
        output = data.table::data.table(
          name   = c("task","long"),
          train  = c("Task","Long"),
          predict= c("Task","Long")
        ),
        packages = c("mlr3","mlr3proba","data.table","checkmate")
      )
    }
  ),

  private = list(

    .train = function(inputs) {
      task = inputs[[1L]]
      pv   = self$param_set$values

      checkmate::assert_string(pv$long_id_col)
      checkmate::assert_string(pv$long_time_col)
      checkmate::assert_number(pv$landmark_time, lower = 0, finite = TRUE)
      if (!is.null(pv$min_points)) checkmate::assert_int(pv$min_points, lower = 1)

      idcol      = private$.get_id_col(task)
      long_full  = private$.get_long(pv$long)
      long_feats = private$.get_long_features(pv$long_features, long_full, pv$long_id_col, pv$long_time_col)

      res = private$.apply_landmark(task, idcol, long_full, long_feats, pv)

      # Store the selected longitudinal features so prediction uses the training schema.
      self$state = list(
        id_col        = idcol,
        long_id_col   = pv$long_id_col,
        long_time_col = pv$long_time_col,
        long_features = long_feats,
        landmark_time = pv$landmark_time,
        drop_empty    = pv$drop_empty,
        min_points    = pv$min_points,
        cohort_action = pv$cohort_action
      )
      list(res$task_out, res$long_out)
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st   = self$state
      if (is.null(st$landmark_time)) stop("PipeOpLandmarkLong was not trained.")

      pv = self$param_set$values
      long_full = private$.get_long(pv$long)  # allow new long at predict

      # Reuse the training-time feature selection at prediction.
      pv2 = list(
        landmark_time = st$landmark_time,
        drop_empty    = st$drop_empty,
        min_points    = st$min_points,
        long_id_col   = st$long_id_col,
        long_time_col = st$long_time_col,
        cohort_action = st$cohort_action
      )

      res = private$.apply_landmark(task, st$id_col, long_full, st$long_features, pv2)
      list(res$task_out, res$long_out)
    },

    .apply_landmark = function(task, idcol, long_full, long_feats, pv) {
      keep_cols = unique(c(idcol, task$feature_names, task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      time_name  = task$target_names[1L]
      event_name = task$target_names[2L]

      ids_all = as.character(dt[[idcol]])
      at_risk = !is.na(dt[[time_name]]) & dt[[time_name]] > pv$landmark_time
      ids_not_at_risk = ids_all[!at_risk]
      if (!any(at_risk)) {
        .handle_landmark_cohort_exclusions(
          pv$cohort_action, pv$landmark_time,
          ids_not_at_risk = ids_not_at_risk
        )
        stop(
          "No subjects remain at risk at the landmark time. Excluded IDs: ",
          .format_landmark_ids(ids_not_at_risk),
          call. = FALSE
        )
      }
      dt = dt[at_risk]

      ord_ids = as.character(dt[[idcol]])

      
      L = data.table::as.data.table(long_full)
      if (!all(c(pv$long_id_col, pv$long_time_col) %in% names(L)))
        stop("long_id_col/long_time_col not found in 'long'.")

      miss_feats = setdiff(long_feats, names(L))
      if (length(miss_feats)) stop("Missing long_features in 'long': ", paste(miss_feats, collapse = ", "))

      # Keep measurements for retained subjects that were recorded by the landmark.
      L[, (pv$long_id_col) := as.character(get(pv$long_id_col))]
      L = L[get(pv$long_id_col) %in% ord_ids]
      L = L[!is.na(get(pv$long_time_col)) & get(pv$long_time_col) <= pv$landmark_time]
      if (nrow(L) == 0L && !isTRUE(pv$drop_empty)) {
        stop("No rows remain in 'long' after filtering ids/time.", call. = FALSE)
      }

      # Eligibility requires min_points for every selected feature.
      ids_keep = ord_ids
      below_by_feature = list()
      for (nm in long_feats) {
        cnt  = L[!is.na(get(nm)), .N, by = list(get(pv$long_id_col))]
        data.table::setnames(cnt, "get", pv$long_id_col) # rename the auto "get" back to id col
        have = cnt[N >= pv$min_points, get(pv$long_id_col)]
        below_by_feature[[nm]] = setdiff(ord_ids, as.character(have))
        ids_keep = intersect(ids_keep, as.character(have))
      }

      if (!isTRUE(pv$drop_empty)) below_by_feature = list()
      .handle_landmark_cohort_exclusions(
        pv$cohort_action,
        pv$landmark_time,
        ids_not_at_risk = ids_not_at_risk,
        below_by_feature = below_by_feature,
        min_points = pv$min_points
      )

      if (isTRUE(pv$drop_empty)) {
        if (!length(ids_keep)) {
          stop(
            "No subjects meet min_points for every selected feature. Excluded IDs: ",
            .format_landmark_ids(ord_ids),
            call. = FALSE
          )
        }
        dt = dt[as.character(get(idcol)) %in% ids_keep]
        L  = L[get(pv$long_id_col) %in% ids_keep]
      }

      # Express remaining follow-up relative to the landmark.
      dt[, (time_name) := get(time_name) - pv$landmark_time]

      # Recreate TaskSurv with the rebased target and updated backend.
      backend = mlr3::as_data_backend(dt)
      task_out = mlr3proba::TaskSurv$new(
        id      = task$id,
        backend = backend,
        time    = time_name,
        event   = event_name
      )
      task_out$col_roles$group   = idcol
      task_out$col_roles$feature = setdiff(task_out$col_roles$feature, idcol)

      # Mark the second output as Long for downstream PipeOp channel checks.
      cols = c(pv$long_id_col, pv$long_time_col, long_feats)
      long_out = L[, ..cols]
      data.table::setorderv(long_out, c(pv$long_id_col, pv$long_time_col))
      class(long_out) = c("Long", class(long_out))

      list(task_out = task_out, long_out = long_out)
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) == 0L) stop("No group column set on task.")
      if (length(id_col) != 1L) stop("Need exactly one group column.")
      id_col[[1L]]
    },

    .get_long = function(long) {
      if (is.null(long)) stop("Parameter 'long' is NULL. Provide your long table via param 'long'.")
      if (!inherits(long, c("data.frame","data.table")))
        stop("Parameter 'long' must be a data.frame/data.table.")
      data.table::as.data.table(long)
    },

    .get_long_features = function(long_features, long, id_col, time_col) {
      if (is.null(long_features)) {
        num = names(long)[vapply(long, is.numeric, FUN.VALUE = logical(1))]
        num = setdiff(num, c(id_col, time_col))
        if (!length(num)) stop("Could not auto-detect numeric long features. Set 'long_features'.")
        return(num)
      }
      checkmate::assert_character(long_features, min.chars = 1)
      long_features
    }
  )
)

register_pipeop("landmark_long", PipeOpLandmarkLong)



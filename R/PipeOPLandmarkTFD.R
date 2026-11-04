#' @title Landmarking of a Survival Task with Functional Data
#'
#' @name mlr_pipeops_landmark_tfd
#' @aliases PipeOpLandmark
#' @description
#' Creates a landmark survival task from a TaskSurv containing functional data
#' features. Subjects whose observed survival time is not greater than
#' landmark_time are removed, and remaining survival times are rebased
#' relative to the landmark.
#'
#' When process_tfd is TRUE, tfd_irreg and tfd_reg features are restricted to
#' observations at or before the landmark and reconstructed in task row order.
#' When process_tfd is FALSE, functional processing is skipped and task
#' features are passed through unchanged.
#'
#' By default, the PipeOp errors if it would remove subjects from the landmark
#' cohort. Use \code{prepare_landmark_cohort()} before resampling. Set
#' \code{cohort_action = "filter"} to retain the previous filtering behavior
#' with a warning.
#'
#' @details
#' The task must have exactly one subject identifier in task$col_roles$group.
#' The first survival target is interpreted as time and the second as event.
#' With process_tfd = TRUE, min_points is applied feature-wise. If drop_empty
#' is TRUE, only subjects meeting min_points for every functional feature
#' remain. If drop_empty is FALSE, subjects remain and empty curves are
#' represented as missing functional entries.
#'
#' @section Parameters:
#' \describe{
#' \item{landmark_time (numeric(1))}{Non-negative landmark time. Subjects with
#' survival time less than or equal to this value are removed.}
#' \item{drop_empty (logical(1))}{Whether to remove subjects that fail
#' min_points for any functional feature. Used when process_tfd is TRUE and
#' cohort_action is \code{filter}.}
#' \item{process_tfd (logical(1))}{Whether to truncate and reconstruct TFD
#' feature columns. If FALSE, only risk-set filtering and survival-time
#' rebasing are performed.}
#' \item{min_points (integer(1))}{Minimum valid observations per subject and
#' functional feature when process_tfd is TRUE.}
#' \item{cohort_action (character(1))}{Action when subjects would be removed
#' from the landmark cohort. \code{error} stops with their IDs; \code{filter}
#' removes them and warns. Default is \code{error}.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.landmark_tfd.
#'
#' @section Input and Output Channels:
#' The input channel input accepts a Task. The output channel output returns a
#' TaskSurv.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#' library(tf)
#'
#' set.seed(1)
#' ids = 1:20
#' long = data.table(
#'   id = rep(ids, each = 4),
#'   fuptime = rep(0:3, times = length(ids))
#' )
#' long[, marker := 2 + id * 0.03 + 0.15 * fuptime + rnorm(.N, sd = 0.1)]
#' curves = tf::tfd(long, id = "id", arg = "fuptime", value = "marker")
#' names(curves) = as.character(ids)
#'
#' task_data = data.table(
#'   id = ids,
#'   baseline_x = rnorm(length(ids)),
#'   time = seq(5, 24, length.out = length(ids)),
#'   status = rep(c(0, 1), length.out = length(ids))
#' )
#' task_data[["marker"]] = curves
#' task = TaskSurv$new("toy_tfd", task_data, time = "time", event = "status")
#' task$col_roles$group = "id"
#'
#' op = po("landmark_tfd", landmark_time = 2, process_tfd = TRUE,
#'   min_points = 2L, drop_empty = TRUE)
#' landmarked_task = op$train(list(task))[[1L]]
#' landmarked_task$data(rows = 1L, cols = c("time", "marker"))
#'
#' @export
PipeOpLandmark = R6::R6Class(
  "PipeOpLandmark",
  inherit = mlr3pipelines::PipeOp,

  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (`character(1)`) Unique identifier of the PipeOp.
    initialize = function(id = "proba.landmark_tfd") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          landmark_time = paradox::p_dbl(lower = 0, tags = c("train", "predict")),
          drop_empty    = paradox::p_lgl(init = TRUE, tags = c("train", "predict")),
          process_tfd = paradox::p_lgl(init = TRUE, tags = c("train", "predict")),
          min_points = paradox::p_int(lower = 1, init = 1, tags = c("train", "predict")),
          cohort_action = paradox::p_fct(
            levels = c("error", "filter"), init = "error",
            tags = c("train", "predict")
          )
        ),
        input  = data.table::data.table(name = "input",  train = "Task", predict = "Task"),
        output = data.table::data.table(name = "output", train = "Task", predict = "Task"),
        packages = c("mlr3", "mlr3proba", "mlr3fda", "data.table", "tf", "checkmate")
      )
    }
  ),

  private = list(

    .train = function(inputs) {
      task = inputs[[1L]]
      lm_t = self$param_set$values$landmark_time
      checkmate::assert_number(lm_t, lower = 0, finite = TRUE)
      cohort_action = self$param_set$values$cohort_action

      idcol = private$.get_id_col(task)
      funs  = private$.tfd_cols(task)

      new_task = private$.landmark_transform(task, lm_t, idcol, funs, cohort_action)

      self$state = list(
        landmark_time = lm_t,
        id_col        = idcol,
        fun_cols      = funs,
        cohort_action = cohort_action
      )
      list(new_task)
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st   = self$state
      if (is.null(st$landmark_time)) stop("PipeOpLandmark was not trained.")
      new_task = private$.landmark_transform(
        task, st$landmark_time, st$id_col, st$fun_cols, st$cohort_action
      )
      list(new_task)
    },

    .landmark_transform = function(task, lm_t, idcol, fun_cols, cohort_action) {
      process_tfd = self$param_set$values$process_tfd
      
      if (!process_tfd) {
        keep_cols = unique(c(idcol, task$feature_names, task$target_names))
        dt = data.table::as.data.table(task$data(cols = keep_cols))
        
        time_name = task$target_names[1L]
        event_name = task$target_names[2L]

        ids_all = as.character(dt[[idcol]])
        at_risk = !is.na(dt[[time_name]]) & dt[[time_name]] > lm_t
        ids_not_at_risk = ids_all[!at_risk]
        .handle_landmark_cohort_exclusions(
          cohort_action, lm_t, ids_not_at_risk = ids_not_at_risk
        )
        dt = dt[at_risk]
        if (nrow(dt) == 0L) {
          stop(
            "No subjects remain at risk at the landmark time. Excluded IDs: ",
            .format_landmark_ids(ids_not_at_risk),
            call. = FALSE
          )
        }
        
        dt[, (time_name) := get(time_name) - lm_t]
        
        backend = mlr3::as_data_backend(dt)
        new_task = mlr3proba::TaskSurv$new(
          id = task$id,
          backend = backend,
          time = time_name,
          event = event_name
        )
        new_task$col_roles$group = idcol
        new_task$col_roles$feature =
          setdiff(new_task$col_roles$feature, idcol)
        
        return(new_task)
      }
      
      if (length(fun_cols) == 0L) stop("No functional (tfd_*) columns found.")

      drop_empty = self$param_set$values$drop_empty

      # Include the group ID, targets, and features needed to rebuild the task.
      keep_cols = unique(c(idcol, task$feature_names, task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))

      time_name  = task$target_names[1L]
      event_name = task$target_names[2L]

      # Keep only subjects whose observed follow-up extends beyond the landmark.
      ids_all = as.character(dt[[idcol]])
      at_risk = !is.na(dt[[time_name]]) & dt[[time_name]] > lm_t
      ids_not_at_risk = ids_all[!at_risk]
      if (!any(at_risk)) {
        .handle_landmark_cohort_exclusions(
          cohort_action, lm_t, ids_not_at_risk = ids_not_at_risk
        )
        stop(
          "No subjects remain at risk at the landmark time. Excluded IDs: ",
          .format_landmark_ids(ids_not_at_risk),
          call. = FALSE
        )
      }
      dt = dt[at_risk]

      ids_keep_fun = as.character(dt[[idcol]])
      ids_at_risk = ids_keep_fun
      below_by_feature = list()
      tabs_trunc = setNames(vector("list", length(fun_cols)), fun_cols)

      for (nm in fun_cols) {
        x   = dt[[nm]]

        # Align each curve with its subject using the current task row order.
        names(x) = as.character(dt[[idcol]])

        tab = as.data.frame(x, unnest = TRUE)

        # Keep valid measurements recorded at or before the landmark.
        tab = tab[!is.na(tab$arg) & !is.na(tab$value) & tab$arg <= lm_t, , drop = FALSE]

        
        # Round floating-point times before checking for duplicate measurements.
        tab$arg = round(tab$arg, 6)

        # Keep the first value for each subject/time pair; TFD curves require unique time points.
        
        is_dup = duplicated(tab[, c("id", "arg")])
        if (any(is_dup)) {
          warning(sprintf("Removed %d duplicate time points for feature %s (e.g. ID %s at t=%s)",
                          sum(is_dup), nm, tab$id[which(is_dup)[1]], tab$arg[which(is_dup)[1]]))
          tab = tab[!is_dup, , drop = FALSE]
        }
        

        min_points = self$param_set$values$min_points
        counts = table(as.character(tab$id))
        ids_with_data = names(counts[counts >= min_points])
        below_by_feature[[nm]] = setdiff(ids_at_risk, ids_with_data)
        ids_keep_fun = intersect(ids_keep_fun, ids_with_data)
        
        tabs_trunc[[nm]] = tab
      }

      if (!drop_empty) below_by_feature = list()
      .handle_landmark_cohort_exclusions(
        cohort_action,
        lm_t,
        ids_not_at_risk = ids_not_at_risk,
        below_by_feature = below_by_feature,
        min_points = self$param_set$values$min_points
      )

      # When requested, retain only subjects meeting min_points for every TFD feature.
      if (drop_empty) {
        dt = dt[as.character(get(idcol)) %in% ids_keep_fun]
        if (nrow(dt) == 0L) {
          stop(
            "No subjects meet min_points for every functional feature. Excluded IDs: ",
            .format_landmark_ids(ids_at_risk),
            call. = FALSE
          )
        }
      }

      # Rebuild every TFD column in the same order as the retained task rows.
      ord_ids = as.character(dt[[idcol]])
      
      for (nm in fun_cols) {
        tab = tabs_trunc[[nm]]
        tab$id = as.character(tab$id)
        
        # Keep one curve entry per task row so curve and subject IDs stay aligned.
        curve_values = lapply(ord_ids, function(subject_id) {
          obs = tab[tab$id == subject_id, , drop = FALSE]
          
          if (nrow(obs) == 0L) {
            return(NULL)
          }
          
          as.numeric(obs$value)
        })
        
        # numeric(0) preserves the empty argument grid for subjects without retained measurements.
        curve_args = lapply(ord_ids, function(subject_id) {
          obs = tab[tab$id == subject_id, , drop = FALSE]
          
          if (nrow(obs) == 0L) {
            return(numeric(0))
          }
          
          as.numeric(obs$arg)
        })
        
        names(curve_values) = ord_ids
        names(curve_args) = ord_ids
        
        col = tf::tfd(curve_values, arg = curve_args)
        names(col) = ord_ids
        
        dt[[nm]] = col
      }

      # Express remaining follow-up relative to the landmark.
      dt[, (time_name) := get(time_name) - lm_t]

      
      backend = mlr3::as_data_backend(dt)
      new_task = mlr3proba::TaskSurv$new(
        id      = task$id,
        backend = backend,
        time    = time_name,
        event   = event_name
      )
      new_task$col_roles$group   = idcol
      new_task$col_roles$feature = setdiff(new_task$col_roles$feature, idcol)

      new_task
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) == 0L) stop("No group column set on task.")
      if (length(id_col) != 1L) stop("Need exactly one group column.")
      id_col[[1L]]
    },

    .tfd_cols = function(task, types = c("tfd_irreg", "tfd_reg")) {
      ft = task$feature_types
      ft[type %in% types, id]
    }
  )
)
register_pipeop("landmark_tfd", PipeOpLandmark)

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
#' min_points for any functional feature. Used when process_tfd is TRUE.}
#' \item{process_tfd (logical(1))}{Whether to truncate and reconstruct TFD
#' feature columns. If FALSE, only risk-set filtering and survival-time
#' rebasing are performed.}
#' \item{min_points (integer(1))}{Minimum valid observations per subject and
#' functional feature when process_tfd is TRUE.}
#' \item{strict (logical(1))}{Currently has no effect.}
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
          min_points = paradox::p_int(lower = 1, init = 1, tags = c("train", "predict"))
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

      idcol = private$.get_id_col(task)
      funs  = private$.tfd_cols(task)

      new_task = private$.landmark_transform(task, lm_t, idcol, funs)

      self$state = list(
        landmark_time = lm_t,
        id_col        = idcol,
        fun_cols      = funs
      )
      list(new_task)
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st   = self$state
      if (is.null(st$landmark_time)) stop("PipeOpLandmark was not trained.")
      new_task = private$.landmark_transform(task, st$landmark_time, st$id_col, st$fun_cols)
      list(new_task)
    },

    .landmark_transform = function(task, lm_t, idcol, fun_cols) {
      process_tfd = self$param_set$values$process_tfd
      
      if (!process_tfd) {
        keep_cols = unique(c(idcol, task$feature_names, task$target_names))
        dt = data.table::as.data.table(task$data(cols = keep_cols))
        
        time_name = task$target_names[1L]
        event_name = task$target_names[2L]
        
        # Nur Personen behalten, die am Landmark-Zeitpunkt noch at risk sind
        dt = dt[get(time_name) > lm_t]
        if (nrow(dt) == 0L) {
          stop("No subjects remain at risk at landmark_time = ", lm_t, ".")
        }
        
        # Überlebenszeit ab dem Landmark-Zeitpunkt ausdrücken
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

      # pull required columns
      keep_cols = unique(c(idcol, task$feature_names, task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))

      time_name  = task$target_names[1L]
      event_name = task$target_names[2L]

      # 1) Filter at-risk
      dt = dt[get(time_name) > lm_t]
      if (nrow(dt) == 0L) stop("No subjects remain at risk at landmark_time = ", lm_t, ".")

      ids_keep_fun = as.character(dt[[idcol]])
      tabs_trunc = setNames(vector("list", length(fun_cols)), fun_cols)

      for (nm in fun_cols) {
        x   = dt[[nm]]

        # Ensure x names match the ID column to prevent ID misalignment
        # This is a crucial safety step if row order changed
        if (is.null(names(x))) names(x) = as.character(dt[[idcol]])

        tab = as.data.frame(x, unnest = TRUE)

        # 2) Strict Filter: Remove NAs and truncate time
        tab = tab[!is.na(tab$arg) & !is.na(tab$value) & tab$arg <= lm_t, , drop = FALSE]

        # --- NEW STEP 2.5: SANITIZE ARGUMENTS ---
        # 1. Round to 6 decimal places to fix floating point jitter
        tab$arg = round(tab$arg, 6)

        # 2. Check for duplicates. If a subject has two values at t=0.5, keep the first one.
        # This prevents the "(Almost) non-unique" error.
        is_dup = duplicated(tab[, c("id", "arg")])
        if (any(is_dup)) {
          warning(sprintf("Removed %d duplicate time points for feature %s (e.g. ID %s at t=%s)",
                          sum(is_dup), nm, tab$id[which(is_dup)[1]], tab$arg[which(is_dup)[1]]))
          tab = tab[!is_dup, , drop = FALSE]
        }
        # ----------------------------------------

        min_points = self$param_set$values$min_points
        counts = table(as.character(tab$id))
        ids_with_data = names(counts[counts >= min_points])
        ids_keep_fun = intersect(ids_keep_fun, ids_with_data)
        
        tabs_trunc[[nm]] = tab
      }

      # 3) Drop empty subjects
      if (drop_empty) {
        dt = dt[as.character(get(idcol)) %in% ids_keep_fun]
        if (nrow(dt) == 0L) stop("No subjects have pre-landmark data.")
      }

      # 4) Rebuild TFD columns, preserving one entry per task ID.
      ord_ids = as.character(dt[[idcol]])
      
      for (nm in fun_cols) {
        tab = tabs_trunc[[nm]]
        tab$id = as.character(tab$id)
        
        curve_values = lapply(ord_ids, function(subject_id) {
          obs = tab[tab$id == subject_id, , drop = FALSE]
          
          if (nrow(obs) == 0L) {
            return(NULL)
          }
          
          as.numeric(obs$value)
        })
        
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

      # 5) Rebase Time
      dt[, (time_name) := get(time_name) - lm_t]

      # 6) Finalize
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

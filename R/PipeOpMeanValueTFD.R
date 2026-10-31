#' @title Mean-Value Feature Extraction from Functional Data
#'
#' @name mlr_pipeops_mean_value_tfd
#' @aliases PipeOpMeanValueTFD
#' @description
#' Adds the mean of valid observations from each functional feature to a
#' survival task.
#'
#' @details
#' For each subject and TFD feature, the PipeOp computes the arithmetic mean
#' of finite evaluations. Curves with fewer than min_points finite
#' argument-value pairs receive NA; task rows are retained. The task should
#' already be landmarked when measurements after a landmark must be excluded.
#'
#' @section Parameters:
#' \describe{
#' \item{min_points (integer(1))}{Minimum finite curve observations required
#' for a subject to receive a mean-value feature. Default is 1.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.mean_value_tfd.
#'
#' @section Input and Output Channels:
#' The input channel input accepts a TaskSurv with a group ID and at least one
#' tfd_irreg or tfd_reg feature. The output channel output returns the task
#' with one numeric feature suffixed by _mean_value for each TFD column.
#'
#' @export
PipeOpMeanValueTFD = R6::R6Class(
  "PipeOpMeanValueTFD",
  inherit = mlr3pipelines::PipeOp,

  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (character(1)) Unique identifier of the PipeOp.
    initialize = function(id = "proba.mean_value_tfd") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          min_points = paradox::p_int(
            lower = 1,
            init = 1,
            tags = c("train", "predict")
          )
        ),
        input = data.table::data.table(
          name = "input",
          train = "Task",
          predict = "Task"
        ),
        output = data.table::data.table(
          name = "output",
          train = "Task",
          predict = "Task"
        ),
        packages = c("mlr3", "mlr3proba", "data.table", "tf", "checkmate")
      )
    }
  ),

  private = list(
    .train = function(inputs) {
      task = inputs[[1L]]
      id_col = private$.get_id_col(task)
      fun_cols = private$.tfd_cols(task)
      min_points = self$param_set$values$min_points

      checkmate::assert_int(min_points, lower = 1L)
      if (!length(fun_cols)) {
        stop("No functional (tfd_*) columns found.", call. = FALSE)
      }

      output_cols = paste0(fun_cols, "_mean_value")
      collisions = intersect(output_cols, task$feature_names)
      if (length(collisions)) {
        stop(
          "Output feature(s) already exist in the task: ",
          paste(collisions, collapse = ", "),
          call. = FALSE
        )
      }

      self$state = list(
        id_col = id_col,
        fun_cols = fun_cols,
        min_points = min_points
      )

      list(private$.transform(task, self$state))
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st = self$state

      if (is.null(st$fun_cols)) {
        stop("PipeOpMeanValueTFD was not trained.", call. = FALSE)
      }

      list(private$.transform(task, st))
    },

    .transform = function(task, st) {
      missing_cols = setdiff(st$fun_cols, task$feature_names)
      if (length(missing_cols)) {
        stop(
          "Task is missing trained functional feature(s): ",
          paste(missing_cols, collapse = ", "),
          call. = FALSE
        )
      }

      keep_cols = unique(c(
        st$id_col,
        setdiff(task$feature_names, st$fun_cols),
        task$target_names
      ))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig = dt[[st$id_col]]
      curves = task$data(cols = st$fun_cols)

      for (nm in st$fun_cols) {
        curve = curves[[nm]]
        if (length(curve) != nrow(dt)) {
          stop(
            sprintf("Feature '%s': number of curves does not match task rows.", nm),
            call. = FALSE
          )
        }

        task_ids = as.character(dt[[st$id_col]])
        names(curve) = task_ids
        tab = data.table::as.data.table(
          as.data.frame(curve, unnest = TRUE)
        )

        if (!all(c("id", "arg", "value") %in% names(tab))) {
          stop(
            sprintf("Feature '%s': could not unnest TFD curves.", nm),
            call. = FALSE
          )
        }

        tab[, id := as.character(id)]
        tab[, arg := as.numeric(arg)]
        tab[, value := as.numeric(value)]
        tab = tab[is.finite(arg) & is.finite(value)]

        summaries = tab[, .(
          n = .N,
          value = mean(value)
        ), by = "id"]

        min_points = st$min_points
        summaries[n < min_points, value := NA_real_]

        mean_values = summaries$value[
          match(task_ids, summaries$id)
        ]
        dt[[paste0(nm, "_mean_value")]] = mean_values
      }

      if (is.factor(id_orig)) {
        dt[, (st$id_col) := factor(
          get(st$id_col),
          levels = levels(id_orig)
        )]
      }

      backend = mlr3::as_data_backend(dt)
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

    .tfd_cols = function(task, types = c("tfd_irreg", "tfd_reg")) {
      feature_types = task$feature_types
      feature_types[type %in% types, id]
    }
  )
)

register_pipeop("mean_value_tfd", PipeOpMeanValueTFD)
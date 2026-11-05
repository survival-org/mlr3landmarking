# General Helper Functions

.update_task_preserving_row_ids = function(task, data, row_ids = task$row_ids,
                                            drop_features = character()) {
  data = data.table::as.data.table(data.table::copy(data))
  if (nrow(data) != length(row_ids)) {
    stop("The number of update rows must match the supplied task row IDs.", call. = FALSE)
  }

  task_out = task$clone(deep = TRUE)
  task_out$filter(row_ids)

  drop_features = intersect(drop_features, task_out$feature_names)
  if (length(drop_features)) {
    task_out$select(setdiff(task_out$feature_names, drop_features))
  }

  primary_key = task_out$backend$primary_key
  if (primary_key %in% names(data)) {
    stop(sprintf("Update data must not contain the task primary key '%s'.", primary_key), call. = FALSE)
  }
  data[[primary_key]] = row_ids
  task_out$cbind(data)
  task_out
}

## create GraphLearner
create_grlrn = function(gr, graph_learner = FALSE) {
  if (graph_learner) {
    mlr3::as_learner(gr)
  } else {
    gr
  }
}


.assert_long_summary_op = function(op) {
  checkmate::assert_r6(op, classes = "PipeOp")
  
  valid_input_names =
    identical(sort(op$input$name), c("long", "task"))
  
  valid_output_name =
    identical(op$output$name, "output")
  
  if (!valid_input_names || !valid_output_name) {
    stop(
      sprintf(
        "PipeOp '%s' must have 'task' and 'long' inputs and one 'output' channel.",
        op$id
      ),
      call. = FALSE
    )
  }
  
  input = op$input[match(c("task", "long"), op$input$name)]
  
  valid_input_types =
    identical(input$train, c("Task", "Long")) &&
    identical(input$predict, c("Task", "Long"))
  
  valid_output_types =
    identical(op$output$train, "Task") &&
    identical(op$output$predict, "Task")
  
  if (!valid_input_types || !valid_output_types) {
    stop(
      sprintf(
        "PipeOp '%s' must accept Task and Long inputs and return a Task.",
        op$id
      ),
      call. = FALSE
    )
  }
  
  invisible(op)
}


.assert_task_to_task_op = function(op) {
  checkmate::assert_r6(op, classes = "PipeOp")
  
  valid_channels =
    identical(op$input$name, "input") &&
    identical(op$output$name, "output")
  
  if (!valid_channels) {
    stop(
      sprintf(
        "PipeOp '%s' must have exactly one 'input' and one 'output' channel.",
        op$id
      ),
      call. = FALSE
    )
  }
  
  valid_types =
    identical(op$input$train, "Task") &&
    identical(op$input$predict, "Task") &&
    identical(op$output$train, "Task") &&
    identical(op$output$predict, "Task")
  
  if (!valid_types) {
    stop(
      sprintf(
        "PipeOp '%s' must accept and return a Task during training and prediction.",
        op$id
      ),
      call. = FALSE
    )
  }
  
  invisible(op)
}

.format_landmark_ids = function(ids) {
  paste(sprintf("'%s'", unique(as.character(ids))), collapse = ", ")
}

.handle_landmark_cohort_exclusions = function(action, landmark_time,
    ids_not_at_risk = character(), below_by_feature = list(), min_points = NULL) {
  below_by_feature = Filter(function(ids) length(ids) > 0L, below_by_feature)
  if (!length(ids_not_at_risk) && !length(below_by_feature)) {
    return(invisible(NULL))
  }

  format_ids = .format_landmark_ids

  details = character()
  if (length(ids_not_at_risk)) {
    details = c(details, sprintf(
      "Not at risk at landmark_time = %s (missing time or time <= landmark_time) ids: %s",
      format(landmark_time), format_ids(ids_not_at_risk)
    ))
  }
  if (length(below_by_feature)) {
    for (feature in names(below_by_feature)) {
      ids = below_by_feature[[feature]]
      if (length(ids)) {
        details = c(details, sprintf(
          "Fewer than min_points = %s valid measurements for feature '%s' ids: %s",
          min_points, feature, format_ids(ids)
        ))
      }
    }
  }

  if (identical(action, "error")) {
    message = paste(
      "Landmark cohort validation failed.",
      paste0("- ", details, collapse = "\n"),
      "Prepare the cohort before partitioning with prepare_landmark_cohort(task, pipeline),",
      "or set cohort_action = 'filter' to filter these subjects with a warning.",
      sep = "\n"
    )
    stop(message, call. = FALSE)
  }

  message = paste(
    "Subjects were filtered inside the landmark pipeline.",
    paste0("- ", details, collapse = "\n"),
    "This prediction covers only the remaining subjects. Use",
    "prepare_landmark_cohort(task, pipeline) before partitioning to fix the cohort first.",
    sep = "\n"
  )
  condition = structure(
    list(message = message, call = NULL),
    class = c("mlr3landmarking_cohort_warning", "warning", "condition")
  )
  warning(condition)
  invisible(NULL)
}

#' Prepare a Task for Landmark Resampling
#'
#' Selects the landmark cohort configured in a landmark pipeline before the
#' task is split for resampling. The returned task retains the original
#' survival times and longitudinal data; landmark-time rebasing and summary
#' computation are still performed by the pipeline.
#'
#' @param task A TaskSurv with one subject identifier in its group role.
#' @param pipeline An untrained landmark Graph or GraphLearner created by
#'   `pipeline_landmark_surv_long()` or `pipeline_landmark_surv_tfd()`.
#'
#' @return A cloned TaskSurv containing only subjects eligible for the
#'   configured landmark cohort.
#' @export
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
#'   "cohort_example",
#'   data.table(
#'     id = ids,
#'     time = runif(length(ids), 1, 10),
#'     event = rep(c(1, 0), length.out = length(ids)),
#'     x = rnorm(length(ids))
#'   ),
#'   time = "time",
#'   event = "event"
#' )
#' task$col_roles$group = "id"
#' pipeline = pipeline_landmark_surv_tfd(
#'   learner = lrn("surv.coxph"),
#'   landmark_time = 2,
#'   summary_op = NULL,
#'   graph_learner = TRUE
#' )
#' task_cohort = prepare_landmark_cohort(task, pipeline)
#' split = partition(task_cohort, ratio = 0.8)
prepare_landmark_cohort = function(task, pipeline) {
  checkmate::assert_r6(task, classes = "Task")

  if (inherits(pipeline, "GraphLearner")) {
    graph = pipeline$graph
  } else if (inherits(pipeline, "Graph")) {
    graph = pipeline
  } else {
    stop("'pipeline' must be a Graph or GraphLearner landmark pipeline.", call. = FALSE)
  }

  landmark_ops = Filter(function(op) {
    inherits(op, "PipeOpLandmark") || inherits(op, "PipeOpLandmarkLong")
  }, graph$pipeops)
  if (length(landmark_ops) != 1L) {
    stop("'pipeline' must contain exactly one supported landmark PipeOp.", call. = FALSE)
  }

  id_col = task$col_roles$group
  if (length(id_col) != 1L) {
    stop("'task' must have exactly one subject identifier in col_roles$group.", call. = FALSE)
  }
  task_ids = as.character(task$data(cols = id_col)[[id_col]])
  if (anyNA(task_ids) || anyDuplicated(task_ids)) {
    stop("The subject identifier must be non-missing and unique within 'task'.", call. = FALSE)
  }

  landmark_op = landmark_ops[[1L]]$clone(deep = TRUE)
  if (!("cohort_action" %in% landmark_op$param_set$ids())) {
    stop("The landmark PipeOp does not support cohort preparation; rebuild the pipeline with the current package version.", call. = FALSE)
  }
  landmark_op$param_set$values$cohort_action = "filter"

  result = withCallingHandlers(
    landmark_op$train(list(task)),
    mlr3landmarking_cohort_warning = function(w) invokeRestart("muffleWarning")
  )
  selected_task = result[[1L]]
  selected_ids = as.character(selected_task$data(cols = id_col)[[id_col]])
  keep_rows = task$row_ids[task_ids %in% selected_ids]

  task_cohort = task$clone(deep = TRUE)
  task_cohort$filter(keep_rows)
  task_cohort
}

.assert_task_to_task_graph = function(graph) {
  checkmate::assert_r6(graph, classes = "Graph")

  input = graph$input
  output = graph$output
  valid_input =
    nrow(input) == 1L &&
    input$train[[1L]] == "Task" &&
    input$predict[[1L]] == "Task"
  valid_output =
    nrow(output) == 1L &&
    output$train[[1L]] == "Task" &&
    output$predict[[1L]] == "Task"

  if (!valid_input || !valid_output) {
    stop(
      "The optional `ops` graph must have exactly one Task input and one Task output.",
      call. = FALSE
    )
  }

  invisible(graph)
}

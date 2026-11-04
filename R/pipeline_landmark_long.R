#' @importFrom mlr3pipelines Graph
#' @importFrom mlr3pipelines po
#'
#' @title Landmark Survival Pipeline with Longitudinal Data
#'
#' @name mlr_graphs_landmark_surv_long
#' @aliases pipeline_landmark_surv_long
#' @description
#' Builds a graph or GraphLearner that applies landmarking to a survival task
#' and optionally summarizes a separate longitudinal table before fitting a
#' survival learner. Optional summaries include random effects, mean values,
#' last values, and functional PCA; none is mandatory.
#'
#' The graph is registered as landmark_surv_long.
#'
#' @details
#' The task must be a survival task with exactly one subject identifier in
#' task$col_roles$group. Subjects with observed survival time less than or
#' equal to landmark_time are excluded; remaining times are rebased by
#' subtracting landmark_time.
#'
#' If summary_op is NULL, longitudinal data are not used and long is ignored.
#' If summary_op is supplied, long must be a data.frame or data.table and the
#' operator must accept task and long input channels and return a Task. The
#' landmark_long operator filters measurements to times at or before the
#' landmark. With the default \code{cohort_action = "error"}, use
#' \code{prepare_landmark_cohort(task, pipeline)} before resampling to select
#' subjects at risk and, when \code{drop_empty = TRUE}, subjects meeting
#' \code{min_points}. The pipeline then checks this assumption. Set
#' \code{cohort_action = "filter"} to filter subjects inside the pipeline with
#' a warning. If summary_op has a min_points parameter, the pipeline sets it
#' to min_points.
#'
#' Every operator in ops must accept one Task on input and return one Task on
#' output. These operators run in order after summary_op, or directly after
#' landmarking when summary_op is NULL.
#'
#' @param learner Survival learner supporting task type surv.
#' @param long Longitudinal data.frame or data.table. Required when summary_op
#' is supplied; ignored when summary_op is NULL. Default is NULL.
#' @param landmark_time Non-negative landmark time. Default is 0.
#' @param long_id_col Subject identifier column in long. Default is id.
#' @param long_time_col Measurement-time column in long. Default is fuptime.
#' @param min_points Minimum non-missing measurements required per subject
#' and feature by the landmark and, when supported, by summary_op. Default is 1.
#' @param drop_empty If TRUE, subjects failing min_points for any selected
#' feature are ineligible. Used for filtering with cohort_action = "filter".
#' Default is TRUE.
#' @param cohort_action Action when landmarking would exclude subjects.
#' \code{"error"} stops and reports the affected IDs. \code{"filter"} filters
#' them and warns. Default is \code{"error"}.
#' @param long_features Feature columns used by landmark_long. If NULL,
#' numeric columns other than ID and time are detected automatically.
#' @param summary_op Optional PipeOp with task and long inputs and one Task
#' output. NULL disables longitudinal summarization. Default is NULL.
#' @param ops List of optional task-to-task PipeOps applied after landmarking
#' or summary_op. Default is list().
#' @param graph_learner If TRUE, return a GraphLearner; otherwise return a
#' Graph. Default is FALSE.
#'
#' @return A Graph or GraphLearner, depending on graph_learner.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#'
#' set.seed(1)
#' ids = 1:50
#' task = TaskSurv$new(
#'   "toy_pipeline_long",
#'   data.table(
#'     id = ids,
#'     baseline_x = rnorm(length(ids)),
#'     time = runif(length(ids), 5, 15),
#'     status = rbinom(length(ids), 1, 0.6)
#'   ),
#'   time = "time",
#'   event = "status"
#' )
#' task$col_roles$group = "id"
#' long = data.table(
#'   id = rep(ids, each = 5),
#'   fuptime = rep(0:4, times = length(ids))
#' )
#' person_intercept = rnorm(length(ids), sd = 0.6)
#' person_slope = rnorm(length(ids), sd = 0.15)
#' long[, marker := 2 + 0.1 * fuptime + person_intercept[id] +
#'   person_slope[id] * fuptime + rnorm(.N, sd = 0.2)]
#'
#' pipeline = pipeline_landmark_surv_long(
#'   learner = lrn("surv.coxph"),
#'   long = long,
#'   landmark_time = 2,
#'   long_features = "marker",
#'   summary_op = po("random_effect_long", feature_cols = "marker"),
#'   min_points = 3L,
#'   drop_empty = TRUE,
#'   ops = list(po("scale")),
#'   graph_learner = TRUE
#' )
#' split = partition(task, ratio = 0.8)
#' pipeline$train(task, row_ids = split$train)
#' prediction = pipeline$predict(task, row_ids = split$test)
#' prediction$row_ids
#'
#' @export
pipeline_landmark_surv_long = function(
    learner,
    long = NULL,
    landmark_time = 0,
    long_id_col   = "id",
    long_time_col = "fuptime",
    min_points    = 1,
    drop_empty    = TRUE,
    cohort_action = "error",
    long_features = NULL,
    summary_op    = NULL,
    ops           = list(),
    graph_learner = FALSE
) {
  assert_learner(learner, task_type = "surv")
  learner = learner$clone(deep = TRUE)

  po_lr = po("learner", learner, id = learner$id)
  
  gr = Graph$new()
  
  if (is.null(summary_op)) {
    # Without a summary operator, landmark the task directly and ignore the long table.
    po_lm = po(
      "landmark_tfd",
      landmark_time = landmark_time,
      process_tfd = FALSE,
      cohort_action = cohort_action
    )
    
    gr$add_pipeop(po_lm)
    previous = po_lm$id
  } else {
    # A longitudinal summary operator needs both the task and Long table.
    checkmate::assert_data_frame(long, null.ok = FALSE)
    
    .assert_long_summary_op(summary_op)
    
    summary_op = summary_op$clone(deep = TRUE)
    if ("min_points" %in% summary_op$param_set$ids()) {
      summary_op$param_set$values$min_points = min_points
    }
    
    po_lm = po(
      "landmark_long",
      landmark_time = landmark_time,
      long = long,
      long_id_col = long_id_col,
      long_time_col = long_time_col,
      min_points = min_points,
      drop_empty = drop_empty,
      long_features = long_features,
      cohort_action = cohort_action
    )
    
    gr$add_pipeop(po_lm)
    gr$add_pipeop(summary_op)
    
    # Connect both landmark outputs required by the summary operator.
    gr$add_edge(
      po_lm$id, summary_op$id,
      src_channel = "task",
      dst_channel = "task"
    )
    gr$add_edge(
      po_lm$id, summary_op$id,
      src_channel = "long",
      dst_channel = "long"
    )
    
    previous = summary_op$id
  }
  
  # Validate optional task-to-task operators before adding them to the graph.
  checkmate::assert_list(ops)
  for (op in ops) {
    .assert_task_to_task_op(op)
  }
  
  for (op in ops) {
    gr$add_pipeop(op)
    gr$add_edge(
      previous, op$id,
      src_channel = "output",
      dst_channel = "input"
    )
    previous = op$id
  }
  
  gr$add_pipeop(po_lr)
  gr$add_edge(
    previous, po_lr$id,
    src_channel = "output",
    dst_channel = "input"
  )

  create_grlrn(gr, graph_learner)
}


register_graph("landmark_surv_long", pipeline_landmark_surv_long)


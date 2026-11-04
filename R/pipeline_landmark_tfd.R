#' @importFrom mlr3pipelines Graph
#' @importFrom mlr3pipelines po
#'
#' @title Landmark Survival Pipeline with Functional Data
#'
#' @name mlr_graphs_landmark_surv_tfd
#' @aliases pipeline_landmark_surv_tfd
#' @description
#' Builds a graph or GraphLearner that applies landmarking to a survival task
#' containing functional data and optionally summarizes its TFD features
#' before fitting a survival learner. Optional summaries include random effects, mean values, last values, and functional PCA.
#'
#' The graph is registered as landmark_surv_tfd.
#'
#' @details
#' The task must be a survival task with exactly one subject identifier in
#' task$col_roles$group. Subjects with observed survival time less than or
#' equal to landmark_time are excluded; remaining times are rebased by
#' subtracting landmark_time.
#'
#' If summary_op is NULL, tfd_irreg and tfd_reg features are removed after
#' landmarking and longitudinal measurement requirements do not affect subject
#' selection. If summary_op is supplied, curves are truncated at the landmark.
#' With the default \code{cohort_action = "error"}, use
#' \code{prepare_landmark_cohort(task, pipeline)} before resampling to select
#' subjects at risk and, when \code{drop_empty = TRUE}, subjects meeting
#' \code{min_points}. The pipeline then checks this assumption. Set
#' \code{cohort_action = "filter"} to filter subjects inside the pipeline with
#' a warning. If summary_op has a min_points parameter, the pipeline sets it
#' to min_points.
#'
#' Every operator in ops must accept one Task on input and return one Task on
#' output. These operators run in order after summary_op, or after TFD-feature
#' removal when summary_op is NULL.
#'
#' @param learner Survival learner supporting task type surv.
#' @param landmark_time Non-negative landmark time. Default is 0.
#' @param summary_op Optional task-to-task PipeOp applied after landmarking.
#' It must accept and return a Task. If NULL, TFD features are removed.
#' Default is NULL.
#' @param drop_empty If TRUE, subjects below min_points are ineligible when TFD
#' processing is enabled. Used for filtering with cohort_action = "filter";
#' has no effect when summary_op is NULL. Default is TRUE.
#' @param min_points Minimum valid measurements required per subject and TFD
#' feature up to and including the landmark. Used when summary_op is supplied.
#' Default is 1.
#' @param cohort_action Action when landmarking would exclude subjects.
#' \code{"error"} stops and reports the affected IDs. \code{"filter"} filters
#' them and warns. Default is \code{"error"}.
#' @param ops List of optional task-to-task PipeOps applied after summary_op
#' or after TFD-feature removal. Default is list().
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
#' library(tf)
#'
#' set.seed(1)
#' ids = 1:50
#' long = data.table(
#'   id = rep(ids, each = 5),
#'   fuptime = rep(0:4, times = length(ids))
#' )
#' person_intercept = rnorm(length(ids), sd = 0.6)
#' person_slope = rnorm(length(ids), sd = 0.15)
#' long[, marker := 2 + 0.1 * fuptime + person_intercept[id] +
#'   person_slope[id] * fuptime + rnorm(.N, sd = 0.2)]
#' curves = tf::tfd(long, id = "id", arg = "fuptime", value = "marker")
#' names(curves) = as.character(ids)
#'
#' task_data = data.table(
#'   id = ids,
#'   baseline_x = rnorm(length(ids)),
#'   time = runif(length(ids), 5, 15),
#'   status = rbinom(length(ids), 1, 0.6)
#' )
#' task_data[["marker"]] = curves
#' task = TaskSurv$new("toy_pipeline_tfd", task_data,
#'   time = "time", event = "status")
#' task$col_roles$group = "id"
#'
#' pipeline = pipeline_landmark_surv_tfd(
#'   learner = lrn("surv.coxph"),
#'   landmark_time = 2,
#'   summary_op = po("random_effect_tfd", min_points = 3L),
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
pipeline_landmark_surv_tfd = function(
    learner,
    landmark_time = 0,
    summary_op = NULL,
    drop_empty    = TRUE,
    min_points = 1L,
    cohort_action = "error",
    ops = list(),
    graph_learner = FALSE
){
  assert_learner(learner, task_type = "surv")
  learner = learner$clone(deep = TRUE)
  
  po_lm = po(
    "landmark_tfd",
    landmark_time = landmark_time,
    drop_empty = drop_empty,
    min_points = min_points,
    process_tfd = !is.null(summary_op),
    cohort_action = cohort_action
  )
  
  po_lr = po("learner", learner, id = learner$id)
  
  gr = Graph$new()$add_pipeop(po_lm)
  previous = po_lm
  
  if (!is.null(summary_op)) {
    .assert_task_to_task_op(summary_op)
    
    summary_op = summary_op$clone(deep = TRUE)
    if ("min_points" %in% summary_op$param_set$ids()) {
      summary_op$param_set$values$min_points = min_points
    }
    
    # Fit the summary operator on the task after landmarking.
    gr$add_pipeop(summary_op)
    gr$add_edge(
      po_lm$id, summary_op$id,
      src_channel = "output",
      dst_channel = "input"
    )
    previous = summary_op
  } else {
    po_drop_tfd = po(
      "select",
      id = "drop_tfd",
      selector = mlr3pipelines::selector_invert(
        mlr3pipelines::selector_type(c("tfd_irreg", "tfd_reg"))
      )
    )
    
    gr$add_pipeop(po_drop_tfd)
    gr$add_edge(
      po_lm$id, po_drop_tfd$id,
      src_channel = "output",
      dst_channel = "input"
    )
    previous = po_drop_tfd
  }
  
  
  # Validate optional task-to-task operators before adding them to the graph.
  checkmate::assert_list(ops)
  for (op in ops) {
    .assert_task_to_task_op(op)
  }
  
  for (op in ops) {
    gr$add_pipeop(op)
    gr$add_edge(
      previous$id, op$id,
      src_channel = "output",
      dst_channel = "input"
    )
    previous = op
  }
  
  gr$add_pipeop(po_lr)
  gr$add_edge(
      previous$id, po_lr$id,
      src_channel = "output",
      dst_channel = "input"
    )
  
  create_grlrn(gr, graph_learner)
}

register_graph("landmark_surv_tfd", pipeline_landmark_surv_tfd)

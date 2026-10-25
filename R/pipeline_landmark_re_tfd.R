#' @title Survival Pipeline: Landmarking + Random Effects from tfd Data
#' 
#' @description
#' Creates an mlr3pipelines graph, optionally wrapped as a GraphLearner,
#' that applies landmarking to a survival task containing functional data
#' and then trains a survival learner. An optional summary operator can
#' transform the landmarked task before it is passed to the learner.
#'
#' @param learner ([`mlr3::Learner`])
#'   Survival learner to be wrapped. A deep clone is created internally.
#' @param landmark_time (`numeric(1)`)
#'   Landmark time passed to the landmarking operator. Default: `0`.
#' @param summary_op (`mlr3pipelines::PipeOp` or `NULL`)
#'   Optional task-to-task operator applied after landmarking. If `NULL`,
#'   functional data features of types `tfd_irreg` and `tfd_reg` are removed
#'   before the learner is applied. Default: `NULL`.
#' @param drop_empty (`logical(1)`)
#'   Whether to drop empty observations during landmarking. Default: `TRUE`.
#' @param min_points (`integer(1)`)
#'   Minimum number of valid, non-missing measurements per TFD feature
#'   required up to and including the landmark time. Used to determine
#'   which subjects are dropped when `drop_empty = TRUE`. Default: `1`.
#' @param ops (`list`)
#'   Optional list of additional task-to-task PipeOps inserted after the
#'   summary operator, or after removal of functional data features when
#'   `summary_op` is `NULL`, and before the learner. Default: `list()`.
#' @param graph_learner (`logical(1)`)
#'   If `TRUE`, wrap the resulting graph in a GraphLearner using
#'   `create_grlrn()`. Default: `FALSE`.
#'
#' @return A Graph or GraphLearner, depending on `graph_learner`.
#' @export
pipeline_landmark_randomeffects_surv_tfd = function(
    learner,
    landmark_time = 0,
    summary_op = NULL,
    drop_empty    = TRUE,
    min_points = 1L,
    ops = list(),
    graph_learner = FALSE
){
  assert_learner(learner, task_type = "surv")
  learner = learner$clone(deep = TRUE)
  
  po_lm = po(
    "landmark",
    landmark_time = landmark_time,
    drop_empty = drop_empty,
    min_points = min_points,
    process_tfd = !is.null(summary_op)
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
    
    # Pass the landmarked task to the summary operator.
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
  
  
  #check if optional pipe operators are given as a list and are actual PipeOp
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

register_graph("landmark_randomeffects_surv_tfd", pipeline_landmark_randomeffects_surv_tfd)
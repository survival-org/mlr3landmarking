#' @title Survival Pipeline: Landmarking + Random Effects from tfd Data
#' 
#' @export
pipeline_landmark_randomeffects_surv_tfd = function(
    learner,
    landmark_time = 0,
    summary_op = NULL,
    drop_empty    = TRUE,
    ops = list(),
    graph_learner = FALSE
){
  assert_learner(learner, task_type = "surv")
  learner <- learner$clone(deep = TRUE)
  
  po_lm <- po(
    "landmark",
    landmark_time = landmark_time,
    drop_empty = drop_empty,
    process_tfd = !is.null(summary_op)
  )
  
  po_lr <- po("learner", learner, id = learner$id)
  
  gr <- Graph$new()$add_pipeop(po_lm)
  previous <- po_lm
  
  if (!is.null(summary_op)) {
    .assert_task_to_task_op(summary_op)
    
    # Pass the landmarked task to the summary operator.
    gr$add_pipeop(summary_op)
    gr$add_edge(
      po_lm$id, summary_op$id,
      src_channel = "output",
      dst_channel = "input"
    )
    previous <- summary_op
  } else {
    po_drop_tfd <- po(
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
    previous <- po_drop_tfd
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
    previous <- op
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
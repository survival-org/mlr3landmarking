#' @title Survival Pipeline: Landmarking + Random Effects from tfd Data
#' 
#' @export
pipeline_landmark_randomeffects_surv_tfd = function(
    learner,
    landmark_time = 0,
    drop_empty    = TRUE,
    graph_learner = FALSE
){
  assert_learner(learner, task_type = "surv")
  learner <- learner$clone(deep = TRUE)
  
  po_lm <- po(
    "landmark",
    landmark_time = landmark_time,
    drop_empty = drop_empty
  )
  
  po_re <- po("random_effect")
  
  po_lr <- po("learner", learner, id = learner$id)
  
  gr <- Graph$new()$
    add_pipeop(po_lm)$
    add_pipeop(po_re)$
    add_pipeop(po_lr)$
    add_edge(
      po_lm$id, po_re$id,
      src_channel = "output",
      dst_channel = "input"
    )$
    add_edge(
      po_re$id, po_lr$id,
      src_channel = "output",
      dst_channel = "input"
    )
  
  create_grlrn(gr, graph_learner)
}

register_graph("landmark_randomeffects_surv_tfd", pipeline_landmark_randomeffects_surv_tfd)
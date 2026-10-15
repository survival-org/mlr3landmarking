# General Helper Functions

## create GraphLearner
create_grlrn <- function(gr, graph_learner = FALSE) {
  if (graph_learner) {
    mlr3::as_learner(gr)
  } else {
    gr
  }
}
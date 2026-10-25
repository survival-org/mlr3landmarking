# General Helper Functions

## create GraphLearner
create_grlrn <- function(gr, graph_learner = FALSE) {
  if (graph_learner) {
    mlr3::as_learner(gr)
  } else {
    gr
  }
}


.assert_long_summary_op <- function(op) {
  checkmate::assert_r6(op, classes = "PipeOp")
  
  valid_input_names <-
    identical(sort(op$input$name), c("long", "task"))
  
  valid_output_name <-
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
  
  input <- op$input[match(c("task", "long"), op$input$name)]
  
  valid_input_types <-
    identical(input$train, c("Task", "Long")) &&
    identical(input$predict, c("Task", "Long"))
  
  valid_output_types <-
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


.assert_task_to_task_op <- function(op) {
  checkmate::assert_r6(op, classes = "PipeOp")
  
  valid_channels <-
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
  
  valid_types <-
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
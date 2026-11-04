#' @title Functional Principal Components from TFD Features
#'
#' @name mlr_pipeops_functional_pca_tfd
#' @aliases PipeOpFunctionalPcaTFD
#' @description
#' Converts functional TFD features into numeric functional principal
#' component scores, optionally interpolating curves to a common grid first.
#'
#' @details
#' The operator fits a separate univariate FPCA model for each functional
#' feature. For each feature, subjects with fewer than `min_points` finite
#' argument-value pairs are excluded from that feature's model and receive
#' missing component scores for that feature; scores for other features are
#' calculated independently. Training stops with a feature-specific error if
#' no subject meets `min_points` for a feature.
#'
#' When `interpol` is `TRUE` (the default), each feature is interpolated to a
#' common grid before FPCA. The fitted interpolation transformation is reused
#' during prediction. `fda.interpol` uses linear interpolation without
#' extrapolation by default. The interpolated curves must be regular; if the
#' selected grid leaves curves incomplete, the operator reports an error.
#' `"minmax"` is often suitable when subjects have different observation
#' windows because it restricts the grid to their shared time range.
#'
#' When `interpol` is `FALSE`, the input columns must already have regular
#' TFD type (`tfd_reg`). The `grid` parameter is ignored in this case. The
#' operator does not perform landmarking itself; in a landmark pipeline, pass
#' it after the landmarking PipeOp so only measurements available by the
#' landmark are analyzed.
#'
#' @section Parameters:
#' \describe{
#' \item{min_points (integer(1))}{Minimum number of finite argument-value
#' pairs required per subject and feature. Default is 2.}
#' \item{interpol (logical(1))}{Whether to interpolate each feature before
#' FPCA. Default is TRUE.}
#' \item{grid (character(1) or numeric vector)}{Grid passed to
#' `fda.interpol` when `interpol` is TRUE. Character values are `"union"`
#' (all observed argument values), `"intersect"` (shared argument values),
#' or `"minmax"` (the common observed time range). A numeric grid must have
#' at least two finite, strictly increasing values. Default is `"minmax"`.}
#' \item{n_components (integer(1))}{Number of component scores extracted
#' separately for each feature. Default is 2.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.functional_pca_tfd.
#'
#' @section Input and Output Channels:
#' The input channel `input` accepts a TaskSurv with exactly one group column
#' and at least one `tfd_irreg` or `tfd_reg` feature. The output channel
#' `output` returns the task with its TFD columns replaced by numeric
#' component-score columns. Other features, target columns, group IDs, and
#' task rows are retained.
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
#' ids = 1:24
#' long = CJ(id = ids, fuptime = 0:4)
#' subject = rnorm(length(ids))
#' long[, marker_a := 2 + subject[id] + 0.25 * fuptime + rnorm(.N, sd = 0.1)]
#' long[, marker_b := 4 - subject[id] + 0.15 * fuptime + rnorm(.N, sd = 0.1)]
#' features = c("marker_a", "marker_b")
#' curves = setNames(lapply(features, function(nm) {
#'   tf::tfd(long, id = "id", arg = "fuptime", value = nm)
#' }), features)
#' for (nm in features) names(curves[[nm]]) = as.character(ids)
#'
#' task_data = data.table(
#'   id = ids,
#'   time = runif(length(ids), min = 6, max = 12),
#'   event = rep(c(0, 1), length.out = length(ids)),
#'   baseline_x = rnorm(length(ids))
#' )
#' for (nm in features) task_data[[nm]] = curves[[nm]]
#' task = TaskSurv$new("toy_fpca_tfd", task_data, time = "time", event = "event")
#' task$col_roles$group = "id"
#' task$col_roles$feature = setdiff(task$col_roles$feature, "id")
#'
#' fpca = po("functional_pca_tfd", interpol = TRUE,
#'   grid = "minmax", n_components = 2L)
#' task_fpca = fpca$train(list(task))[[1L]]
#' task_fpca$feature_names
#'
#' # The same operator can be supplied as the TFD pipeline's summary_op.
#' pipeline = pipeline_landmark_surv_tfd(
#'   learner = lrn("surv.coxph"),
#'   landmark_time = 2,
#'   summary_op = po("functional_pca_tfd", interpol = TRUE,
#'     grid = "minmax", n_components = 2L),
#'   min_points = 2L,
#'   drop_empty = TRUE,
#'   graph_learner = TRUE
#' )
#' split = partition(task, ratio = 0.75)
#' pipeline$train(task, row_ids = split$train)
#' prediction = pipeline$predict(task, row_ids = split$test)
#' prediction
#'
#' @export
PipeOpFunctionalPcaTFD = R6::R6Class(
  "PipeOpFunctionalPcaTFD",
  inherit = mlr3pipelines::PipeOp,
  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (character(1)) Unique identifier of the PipeOp.
    initialize = function(id = "proba.functional_pca_tfd") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          min_points = paradox::p_int(lower = 1, init = 2, tags = c("train", "predict")),
          interpol = paradox::p_lgl(init = TRUE, tags = c("train", "predict")),
          grid = paradox::p_uty(init = "minmax", tags = "train"),
          n_components = paradox::p_int(lower = 1, init = 2, tags = "train")
        ),
        input = data.table::data.table(name = "input", train = "Task", predict = "Task"),
        output = data.table::data.table(name = "output", train = "Task", predict = "Task"),
        packages = c("mlr3", "mlr3proba", "mlr3pipelines", "mlr3fda", "data.table", "tf")
      )
    }
  ),
  private = list(
    deep_clone = function(name, value) {
      if (name == "state" && !is.null(value$models)) {
        value$models = lapply(value$models, function(model) {
          if (!is.null(model$interpol_op)) {
            model$interpol_op = model$interpol_op$clone(deep = TRUE)
          }
          if (!is.null(model$fpca_op)) {
            model$fpca_op = model$fpca_op$clone(deep = TRUE)
          }
          model
        })
      }
      value
    },

    .train = function(inputs) {
      task = inputs[[1L]]
      id_col = private$.get_id_col(task)
      fun_cols = private$.tfd_cols(task)
      if (!length(fun_cols)) stop("No functional (tfd_*) columns found.", call. = FALSE)

      pv = self$param_set$values
      checkmate::assert_int(pv$min_points, lower = 1L)
      checkmate::assert_int(pv$n_components, lower = 1L)
      checkmate::assert_flag(pv$interpol)
      if (pv$interpol) private$.check_grid(pv$grid)
      if (!pv$interpol) private$.check_regular(task, fun_cols)

      prep = private$.prepare(task, id_col, fun_cols, pv$min_points)
      models = setNames(vector("list", length(fun_cols)), fun_cols)
      scores = setNames(vector("list", length(fun_cols)), fun_cols)

      for (nm in fun_cols) {
        rows = prep$eligible_rows[[nm]]
        if (!length(rows)) {
          stop(sprintf("Feature '%s' has no subject meeting min_points.", nm), call. = FALSE)
        }

        fit_task = private$.feature_task(task, rows, id_col, fun_cols, nm)
        interpol_op = NULL
        if (pv$interpol) {
          interpol_op = mlr3pipelines::po("fda.interpol", grid = pv$grid)
          fit_task = interpol_op$train(list(fit_task))[[1L]]
          private$.check_regular(fit_task, nm)
        }

        fpca_op = mlr3pipelines::po("fda.fpca", n_components = pv$n_components)
        fitted = fpca_op$train(list(fit_task))[[1L]]
        scalar_cols = setdiff(fit_task$feature_names, nm)
        pc_cols = setdiff(fitted$feature_names, scalar_cols)
        if (!length(pc_cols)) stop(sprintf("FPCA produced no component features for '%s'.", nm), call. = FALSE)

        models[[nm]] = list(interpol_op = interpol_op, fpca_op = fpca_op, pc_cols = pc_cols)
        scores[[nm]] = data.table::as.data.table(fitted$data(cols = c(id_col, pc_cols)))
      }

      all_pc_cols = unlist(lapply(models, `[[`, "pc_cols"), use.names = FALSE)
      self$state = list(
        id_col = id_col,
        fun_cols = fun_cols,
        min_points = pv$min_points,
        interpol = pv$interpol,
        models = models,
        pc_cols = all_pc_cols
      )
      list(private$.assemble(task, scores, models, fun_cols, id_col))
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st = self$state
      if (is.null(st$models)) stop("PipeOpFunctionalPcaTFD was not trained.", call. = FALSE)
      if (!st$interpol) private$.check_regular(task, st$fun_cols)

      prep = private$.prepare(task, st$id_col, st$fun_cols, st$min_points)
      scores = setNames(vector("list", length(st$fun_cols)), st$fun_cols)

      for (nm in st$fun_cols) {
        rows = prep$eligible_rows[[nm]]
        if (!length(rows)) next

        feature_task = private$.feature_task(task, rows, st$id_col, st$fun_cols, nm)
        model = st$models[[nm]]
        if (st$interpol) {
          feature_task = model$interpol_op$predict(list(feature_task))[[1L]]
          private$.check_regular(feature_task, nm)
        }
        predicted = model$fpca_op$predict(list(feature_task))[[1L]]
        scores[[nm]] = data.table::as.data.table(
          predicted$data(cols = c(st$id_col, model$pc_cols))
        )
      }

      list(private$.assemble(task, scores, st$models, st$fun_cols, st$id_col))
    },

    .prepare = function(task, id_col, fun_cols, min_points) {
      ids = as.character(task$data(cols = id_col)[[id_col]])
      if (anyDuplicated(ids)) stop("Task group IDs must be unique.", call. = FALSE)
      curves = task$data(cols = fun_cols)
      eligible_rows = setNames(vector("list", length(fun_cols)), fun_cols)

      for (nm in fun_cols) {
        x = curves[[nm]]
        if (length(x) != length(ids)) stop(sprintf("Feature '%s' does not match task rows.", nm), call. = FALSE)
        names(x) = ids
        tab = data.table::as.data.table(as.data.frame(x, unnest = TRUE))
        if (!all(c("id", "arg", "value") %in% names(tab))) {
          stop(sprintf("Could not unnest TFD feature '%s'.", nm), call. = FALSE)
        }
        tab[, id := as.character(id)]
        tab[, arg := as.numeric(arg)]
        tab[, value := as.numeric(value)]
        tab = tab[is.finite(arg) & is.finite(value)]
        counts = tab[, .N, by = "id"]
        ids_with_data = counts[N >= min_points, id]
        eligible_rows[[nm]] = which(ids %in% ids_with_data)
      }

      list(eligible_rows = eligible_rows)
    },

    .feature_task = function(task, rows, id_col, fun_cols, feature) {
      keep_cols = unique(c(
        id_col,
        setdiff(task$feature_names, fun_cols),
        feature,
        task$target_names
      ))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      dt = dt[rows]
      backend = mlr3::as_data_backend(dt)
      out = mlr3proba::TaskSurv$new(
        id = task$id,
        backend = backend,
        time = task$target_names[1L],
        event = task$target_names[2L]
      )
      out$col_roles$group = id_col
      out$col_roles$feature = setdiff(out$col_roles$feature, id_col)
      out
    },

    .check_grid = function(grid) {
      if (is.character(grid)) {
        checkmate::assert_choice(grid, c("union", "intersect", "minmax"))
      } else {
        checkmate::assert_numeric(grid, min.len = 2L, any.missing = FALSE)
        if (!all(is.finite(grid)) || any(diff(grid) <= 0)) {
          stop("A numeric grid must contain finite, strictly increasing values.", call. = FALSE)
        }
      }
      invisible(NULL)
    },

    .check_regular = function(task, fun_cols) {
      types = task$feature_types[id %in% fun_cols, type]
      if (length(types) != length(fun_cols) || any(types != "tfd_reg")) {
        stop("FPCA requires regular TFD features. Enable interpol or provide regular TFD columns.", call. = FALSE)
      }
      invisible(NULL)
    },

    .assemble = function(task, scores, models, fun_cols, id_col) {
      pc_cols = unlist(lapply(models, `[[`, "pc_cols"), use.names = FALSE)
      keep_cols = unique(c(id_col, setdiff(task$feature_names, fun_cols), task$target_names))
      dt = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig = dt[[id_col]]
      ids = as.character(id_orig)
      for (nm in pc_cols) dt[[nm]] = NA_real_

      for (feature in fun_cols) {
        score_data = scores[[feature]]
        if (is.null(score_data)) next
        model = models[[feature]]
        score_ids = as.character(score_data[[id_col]])
        for (nm in model$pc_cols) {
          dt[[nm]] = score_data[[nm]][match(ids, score_ids)]
        }
      }

      if (is.factor(id_orig)) dt[, (id_col) := factor(get(id_col), levels = levels(id_orig))]
      backend = mlr3::as_data_backend(dt)
      out = mlr3proba::TaskSurv$new(
        id = task$id,
        backend = backend,
        time = task$target_names[1L],
        event = task$target_names[2L]
      )
      out$col_roles$group = id_col
      out$col_roles$feature = setdiff(out$col_roles$feature, id_col)
      out
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) != 1L) stop("Task must have exactly one group column.", call. = FALSE)
      id_col[[1L]]
    },

    .tfd_cols = function(task) {
      ft = task$feature_types
      ft[type %in% c("tfd_irreg", "tfd_reg"), id]
    }
  )
)

register_pipeop("functional_pca_tfd", PipeOpFunctionalPcaTFD)

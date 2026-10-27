#' @title Random-Effects Feature Extraction from Functional Data
#'
#' @name mlr_pipeops_random_effect_tfd
#' @aliases PipeOpRandomEffect
#' @description
#' Estimates subject-specific random intercepts and slopes from functional
#' data features and appends them to a survival task.
#'
#' @details
#' The task must contain at least one feature of type tfd_irreg or tfd_reg and
#' exactly one subject identifier in task$col_roles$group. For each functional
#' feature, training fits the mixed model
#' \deqn{y \sim t + (1 + t \mid id)}
#' Two numeric task features are created per curve: its random intercept and
#' random slope. Subjects with fewer than min_points valid observations
#' receive missing effects. Training stops for a feature when no subject
#' meets min_points. At prediction time, subject effects are estimated from
#' the new curves using population parameters learned during training.
#'
#' @section Parameters:
#' \describe{
#' \item{min_points (integer(1))}{Minimum valid curve observations required
#' for a subject to receive random effects. Default is 1.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.random_effect_tfd.
#'
#' @section Input and Output Channels:
#' The input channel input accepts a TaskSurv with one group column and TFD
#' features. The output channel output returns the task with two random-effect
#' features for every processed TFD feature.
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
#' ids = 1:30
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
#'   time = seq(5, 34, length.out = length(ids)),
#'   status = rep(c(0, 1), length.out = length(ids))
#' )
#' task_data[["marker"]] = curves
#' task = TaskSurv$new("toy_re_tfd", task_data, time = "time", event = "status")
#' task$col_roles$group = "id"
#'
#' op = po("random_effect_tfd", min_points = 3L)
#' task_with_effects = op$train(list(task))[[1L]]
#' task_with_effects$feature_names
#' head(task_with_effects$data())
#'
#' @export
PipeOpRandomEffect = R6::R6Class(
  "PipeOpRandomEffect",
  inherit = mlr3pipelines::PipeOp,
  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (`character(1)`) Unique identifier of the PipeOp.
    initialize = function(id = "proba.random_effect_tfd") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          min_points = paradox::p_int(lower = 1, init = 1, tags = c("train", "predict"))
        ),
        input  = data.table::data.table(name = "input",  train = "Task", predict = "Task"),
        output = data.table::data.table(name = "output", train = "Task", predict = "Task"),
        packages = c("mlr3", "mlr3proba", "lme4", "data.table")
      )
    }
  ),
  private = list(
    .train = function(inputs) {
      task = inputs[[1L]]
      id_col = private$.get_id_col(task)
      
      pv = self$param_set$values
      min_points = pv$min_points
      
      fun_cols = private$.tfd_cols(task)
      if (length(fun_cols) == 0L) {
        stop("No functional (tfd_*) columns found.")
      }
      
      prep = private$.prep_tables(task, id_col, fun_cols)
      params = setNames(vector("list", length(fun_cols)), fun_cols)
      dt_re = prep$dt_re
      
      for (nm in fun_cols) {
        tab = private$.tfd_tab(prep$dt_fun, nm, prep$id_by_row)
        
        # IDs outside the task are an error.
        # Missing IDs are allowed because they may have too few measurements.
        private$.check_ids(prep$task_ids, tab, nm)
        
        counts = table(as.character(tab$id))
        eligible_ids = names(counts[counts >= min_points])
        
        tab_fit = tab[
          as.character(tab$id) %in% eligible_ids,
          ,
          drop = FALSE
        ]
        
        if (!length(eligible_ids)) {
          stop(sprintf(
            "Feature '%s' has no subject with at least %d valid measurements.",
            nm,
            min_points
          ), call. = FALSE)
        }
        
        mod = lme4::lmer(
          value ~ arg + (1 + arg | id),
          data = tab_fit
        )
        
        feats = private$.extract_train_feats(mod, id_col)
        
    
        dt_re = private$.join_feats(dt_re, feats, id_col, nm)
        
        params[[nm]] = private$.extract_lmm_params(mod)
      }
      
      new_task = private$.finalize_task(
        task = task,
        dt_re = dt_re,
        dt_keep = prep$dt_keep,
        id_col = id_col,
        id_orig = prep$id_orig
      )
      
      self$state = list(
        params = params,
        fun_cols = fun_cols,
        id_col = id_col,
        min_points = min_points
      )
      
      list(new_task)
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      st = self$state
      
      if (is.null(st$params)) {
        stop("PipeOpRandomEffect was not trained.")
      }
      
      min_points = st$min_points
      id_col = st$id_col
      fun_cols = st$fun_cols
      
      prep = private$.prep_tables(task, id_col, fun_cols)
      dt_re = prep$dt_re
      
      for (nm in fun_cols) {
        tab = private$.tfd_tab(prep$dt_fun, nm, prep$id_by_row)
        private$.check_ids(prep$task_ids, tab, nm)
        
        counts = table(as.character(tab$id))
        eligible_ids = names(counts[counts >= min_points])
        
        tab_predict = tab[
          as.character(tab$id) %in% eligible_ids,
          ,
          drop = FALSE
        ]
        
        if (length(eligible_ids)) {
          feats = private$.prc_predict_feats(
            st$params[[nm]],
            tab_predict,
            id_col
          )
        } else {
          # No ID meets min_points; effects remain NA for all subjects.
          feats = data.table::data.table(
            id = character(),
            random_intercept = numeric(),
            random_slope = numeric()
          )
          data.table::setnames(feats, "id", id_col)
        }
        
        dt_re = private$.join_feats(dt_re, feats, id_col, nm)
      }
      
      new_task = private$.finalize_task(
        task = task,
        dt_re = dt_re,
        dt_keep = prep$dt_keep,
        id_col = id_col,
        id_orig = prep$id_orig
      )
      
      list(new_task)
    },
    .prep_tables = function(task, id_col, fun_cols) {
      dt_fun = task$data(cols = fun_cols)

      keep_cols = unique(c(id_col, setdiff(task$feature_names, fun_cols), task$target_names))
      dt_keep = data.table::as.data.table(task$data(cols = keep_cols))

      id_orig = dt_keep[[id_col]]
      id_by_row = as.character(id_orig)
      dt_keep[, (id_col) := as.character(get(id_col))]
      task_ids = unique(dt_keep[[id_col]])

      # unique ids only -> prevents cartesian explosion if task ever has repeated ids
      dt_re = unique(dt_keep[, ..id_col])

      list(
        dt_fun   = dt_fun,
        dt_keep  = dt_keep,
        id_orig  = id_orig,
        id_by_row = id_by_row,
        task_ids = task_ids,
        dt_re    = dt_re
      )
    },
    .tfd_tab = function(dt_fun, nm, id_by_row) {
      x = dt_fun[[nm]]
      names(x) = id_by_row
      tab = as.data.frame(x, unnest = TRUE)
      stats::na.omit(tab)
    },
    .check_ids = function(task_ids, tab, nm) {
      tab_ids = unique(as.character(tab$id))
      extra_ids = setdiff(tab_ids, as.character(task_ids))
      
      if (length(extra_ids)) {
        stop(sprintf(
          "'%s': found %d id(s) in tfd not present in task, e.g. %s",
          nm,
          length(extra_ids),
          paste(head(extra_ids, 5), collapse = ", ")
        ))
      }
      
      invisible(TRUE)
    },
    .extract_train_feats = function(mod, id_col) {
      data.table::as.data.table(lme4::ranef(mod)$id, keep.rownames = id_col)
    },
    .extract_lmm_params = function(mod) {
      list(
        beta   = as.numeric(lme4::fixef(mod)),
        D      = as.matrix(lme4::VarCorr(mod)$id),
        sigma2 = lme4::getME(mod, "sigma")^2
      )
    },
    .prc_predict_feats = function(params, tab, id_col) {
      beta = params$beta
      D = params$D
      sigma2 = params$sigma2

      ids = unique(as.character(tab$id))

      u_hat = matrix(
        NA_real_, nrow = length(ids), ncol = 2L,
        dimnames = list(ids, c("random_intercept", "random_slope"))
      )

      for (j in seq_along(ids)) {
        id_j = ids[j]
        dat_j = tab[as.character(tab$id) == id_j, ]

        y = dat_j$value
        arg = dat_j$arg

        X = cbind(1, arg)
        Z = X
        residual = y - X %*% beta
        V = Z %*% D %*% t(Z) + sigma2 * diag(nrow(Z))

        u_hat[j, ] = as.numeric(D %*% t(Z) %*% solve(V, residual))
      }

      feats = data.table::as.data.table(u_hat)
      feats[, (id_col) := rownames(u_hat)]
      feats
    },
    .join_feats = function(dt_re, feats, id_col, nm) {
      feats[, (id_col) := as.character(get(id_col))]

      re_cols = sprintf("%s_%s", nm, c("random_intercept", "random_slope"))


      # i don't think this is necessary anymore
      if (all(c("(Intercept)", "arg") %in% names(feats))) {
        data.table::setnames(feats, c(id_col, "(Intercept)", "arg"), c(id_col, re_cols))
      } else {
        data.table::setnames(feats, c("random_intercept", "random_slope"), re_cols)
      }

      dt_re = feats[dt_re, on = id_col]
      dt_re
    },
    .finalize_task = function(task, dt_re, dt_keep, id_col, id_orig) {
      dt_new = dt_re[dt_keep, on = id_col]
      stopifnot(nrow(dt_new) == task$nrow)

      if (is.factor(id_orig)) {
        dt_new[, (id_col) := factor(get(id_col), levels = levels(id_orig))]
      }

      backend = mlr3::as_data_backend(dt_new)
      new_task = mlr3proba::TaskSurv$new(
        id      = task$id,
        backend = backend,
        time    = task$target_names[1L],
        event   = task$target_names[2L]
      )

      new_task$col_roles$group = id_col
      new_task$col_roles$feature = setdiff(new_task$col_roles$feature, id_col)

      new_task
    },
    .tfd_cols = function(task, types = c("tfd_irreg", "tfd_reg")) {
      ft = task$feature_types
      ft[type %in% types, id]
    },
    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) == 0L) stop("No group column set on task.")
      if (length(id_col) != 1L) stop("Need exactly one group column.")
      id_col[[1L]]
    }
  )
)

register_pipeop("random_effect_tfd", PipeOpRandomEffect)


# https://chatgpt.com/c/6909faa8-6ad8-8328-b931-673bf45e6766


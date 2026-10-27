#' @title Random-Effects Feature Extraction from a Longitudinal Table
#'
#' @name mlr_pipeops_random_effect_long
#' @aliases PipeOpRandomEffectLong
#' @description
#' Fits a linear mixed model for each selected longitudinal feature and adds
#' subject-specific random intercept and slope features to a survival task.
#' Measurements are supplied through a separate Long input.
#'
#' @details
#' The task must have exactly one subject identifier in
#' task$col_roles$group. The Long input must contain the configured subject
#' ID, time, and feature columns. For each feature y, training uses
#' \deqn{y \sim t + (1 + t \mid id)}
#'
#' Training uses only subjects with at least min_points valid measurements
#' for a feature. Subjects below that threshold remain in the task with
#' missing effects, provided at least one subject qualifies for every modeled
#' feature. Training stops if no subject qualifies for a feature. At
#' prediction time, stored population parameters are used to estimate effects
#' from the new Long measurements.
#'
#' @section Parameters:
#' \describe{
#' \item{long_id_col (character(1))}{Subject ID column in Long. Default is id.}
#' \item{long_time_col (character(1))}{Measurement-time column in Long.
#' Default is fuptime.}
#' \item{feature_cols (character)}{Features to model. If NULL, numeric columns
#' except ID and time are selected automatically.}
#' \item{min_points (integer(1))}{Minimum valid observations per subject and
#' feature. Default is 1.}
#' }
#'
#' @param id PipeOp identifier. Defaults to proba.random_effect_long.
#'
#' @section Input and Output Channels:
#' The input channels are task, accepting a TaskSurv, and long, accepting a
#' Long table. The output channel output returns the augmented TaskSurv.
#'
#' @section Training and prediction:
#' The fitted state stores fixed-effect coefficients, random-effect
#' covariance, residual variance, selected features, and ID/time column names
#' for prediction.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(mlr3pipelines)
#' library(mlr3landmarking)
#' library(data.table)
#'
#' set.seed(1)
#' ids = 1:30
#' task = TaskSurv$new(
#'   "toy_re_long",
#'   data.table(
#'     id = ids,
#'     baseline_x = rnorm(length(ids)),
#'     time = seq(5, 34, length.out = length(ids)),
#'     status = rep(c(0, 1), length.out = length(ids))
#'   ),
#'   time = "time",
#'   event = "status"
#' )
#' task$col_roles$group = "id"
#'
#' long = data.table(
#'   id = rep(ids, each = 5),
#'   fuptime = rep(0:4, times = length(ids))
#' )
#' person_intercept = rnorm(length(ids), sd = 0.6)
#' person_slope = rnorm(length(ids), sd = 0.15)
#' long[, marker := 2 + 0.1 * fuptime + person_intercept[id] +
#'   person_slope[id] * fuptime + rnorm(.N, sd = 0.2)]
#' class(long) = c("Long", class(long))
#'
#' op = po("random_effect_long", long_id_col = "id",
#'   long_time_col = "fuptime", feature_cols = "marker",
#'   min_points = 3L)
#' task_with_effects = op$train(list(task, long))[[1L]]
#' task_with_effects$feature_names
#' head(task_with_effects$data())
#'
#' @export
PipeOpRandomEffectLong = R6::R6Class(
  "PipeOpRandomEffectLong",
  inherit = mlr3pipelines::PipeOp,

  public = list(
    #' @description Initialize the PipeOp.
    #' @param id (`character(1)`) Unique identifier of the PipeOp.
    initialize = function(id = "proba.random_effect_long") {
      super$initialize(
        id = id,
        param_set = paradox::ps(
          long_id_col    = paradox::p_uty(init = "id",      tags = c("train","predict")),
          long_time_col  = paradox::p_uty(init = "fuptime", tags = c("train","predict")),
          feature_cols   = paradox::p_uty(tags = c("train","predict")),
          min_points = paradox::p_int(lower = 1, init = 1, tags = c("train", "predict"))
        ),
        # Receive the survival task and longitudinal measurements on separate channels.
        input = data.table::data.table(
          name   = c("task","long"),
          train  = c("Task","Long"),
          predict= c("Task","Long")
        ),
        # Return the task augmented with subject-level random-effect features.
        output = data.table::data.table(
          name   = "output",
          train  = "Task",
          predict= "Task"
        ),
        packages = c("mlr3","mlr3proba","data.table","lme4","checkmate")
      )
    }
  ),

  private = list(

    .train = function(inputs) {
      task = inputs[[1L]]
      long = inputs[[2L]]        # inherits "Long" (is a data.table under the hood)
      long = data.table::as.data.table(long)

      pv = self$param_set$values
      checkmate::assert_string(pv$long_id_col)
      checkmate::assert_string(pv$long_time_col)
      min_points = pv$min_points

      id_col    = private$.get_id_col(task)
      feat_cols = private$.get_feature_cols(long, pv$long_id_col, pv$long_time_col, pv$feature_cols)

      keep_cols = unique(c(id_col, task$feature_names, task$target_names))
      dt_keep   = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig   = dt_keep[[id_col]]
      dt_keep[, (id_col) := as.character(get(id_col))]

      dt_re = unique(dt_keep[, ..id_col])
      params = setNames(vector("list", length(feat_cols)), feat_cols)

      for (nm in feat_cols) {
        tab = private$.mk_tab(long, pv$long_id_col, pv$long_time_col, nm)
        
        counts = tab[, .N, by = "id"]
        eligible_ids = counts[N >= min_points, id]
        tab_fit = tab[id %in% eligible_ids]
        
        if (!length(eligible_ids)) {
          stop(sprintf(
            "Feature '%s' has no subject with at least %d valid measurements.",
            nm,
            min_points
          ), call. = FALSE)
        }
        
        mod = lme4::lmer(value ~ arg + (1 + arg | id), data = tab_fit)
        
        feats = private$.ranefs_to_dt(mod, id_col, nm)
        
        # Keep all task IDs; subjects below min_points receive missing random effects.
        dt_re = feats[dt_re, on = id_col]
        
        params[[nm]] = private$.extract_lmm_params(mod)
      }

      new_task = private$.finalize_task(task, dt_re, dt_keep, id_col, id_orig)

      self$state = list(
        params        = params,
        feature_cols  = feat_cols,
        id_col        = id_col,
        long_id_col   = pv$long_id_col,
        long_time_col = pv$long_time_col,
        min_points    = min_points
      )
      list(new_task)
    },

    .predict = function(inputs) {
      task = inputs[[1L]]
      long = inputs[[2L]]
      long = data.table::as.data.table(long)
      
      st   = self$state
      if (is.null(st$params)) stop("PipeOpRandomEffectLong was not trained.")
      min_points = st$min_points

      id_col    = st$id_col
      feat_cols = st$feature_cols

      keep_cols = unique(c(id_col, task$feature_names, task$target_names))
      dt_keep   = data.table::as.data.table(task$data(cols = keep_cols))
      id_orig   = dt_keep[[id_col]]
      dt_keep[, (id_col) := as.character(get(id_col))]

      dt_re = unique(dt_keep[, ..id_col])

      for (nm in feat_cols) {
        tab = private$.mk_tab(long, st$long_id_col, st$long_time_col, nm)
        
        counts = tab[, .N, by = "id"]
        eligible_ids = counts[N >= min_points, id]
        tab_predict = tab[id %in% eligible_ids]
        
        if (length(eligible_ids)) {
          feats = private$.prc_predict_feats(
            st$params[[nm]],
            tab_predict,
            id_col
          )
        } else {
          feats = data.table::data.table(
            id = character(),
            random_intercept = numeric(),
            random_slope = numeric()
          )
          data.table::setnames(feats, "id", id_col)
        }
        
        re_cols = sprintf(
          "%s_%s",
          nm,
          c("random_intercept", "random_slope")
        )
        data.table::setnames(
          feats,
          old = c("random_intercept", "random_slope"),
          new = re_cols
        )
        
        # Keep all task IDs; unmatched subjects retain missing effects.
        dt_re = feats[dt_re, on = id_col]
      }

      new_task = private$.finalize_task(task, dt_re, dt_keep, id_col, id_orig)
      list(new_task)
    },

    
    .mk_tab = function(long, id_col, time_col, feature_name) {
      if (!all(c(id_col, time_col, feature_name) %in% names(long)))
        stop(sprintf("Long table is missing required columns for '%s'.", feature_name))
      tab = data.table::data.table(
        id    = as.character(long[[id_col]]),
        arg   = as.numeric(long[[time_col]]),
        value = as.numeric(long[[feature_name]])
      )
      tab = tab[!is.na(id) & !is.na(arg) & !is.na(value)]
      tab
    },


    .ranefs_to_dt = function(mod, id_col, nm) {
      re = lme4::ranef(mod)$id
      dt = data.table::as.data.table(re, keep.rownames = id_col)
      data.table::set(dt, j = id_col, value = as.character(dt[[id_col]]))
      re_cols = sprintf("%s_%s", nm, c("random_intercept","random_slope"))
      data.table::setnames(dt, old = c("(Intercept)","arg"), new = re_cols)
      dt
    },

    .extract_lmm_params = function(mod) {
      list(
        beta   = as.numeric(lme4::fixef(mod)),
        D      = as.matrix(lme4::VarCorr(mod)$id),
        sigma2 = lme4::getME(mod, "sigma")^2
      )
    },

    .prc_predict_feats = function(params, tab, id_col) {
      beta   = params$beta
      D      = params$D
      sigma2 = params$sigma2
      ids = unique(tab$id)

      u_hat = matrix(NA_real_, nrow = length(ids), ncol = 2L,
                      dimnames = list(ids, c("random_intercept","random_slope")))
      for (j in seq_along(ids)) {
        dj = tab[tab$id == ids[j]]
        X  = cbind(1, dj$arg)
        Z  = X
        r  = dj$value - as.numeric(X %*% beta)
        V  = Z %*% D %*% t(Z) + sigma2 * diag(nrow(Z))
        u_hat[j,] = as.numeric(D %*% t(Z) %*% solve(V, r))
      }
      feats = data.table::as.data.table(u_hat)
      feats[, (id_col) := rownames(u_hat)]
      feats[]
    },

    .finalize_task = function(task, dt_re, dt_keep, id_col, id_orig) {
      dt_new = dt_re[dt_keep, on = id_col]
      stopifnot(nrow(dt_new) == nrow(dt_keep))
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
      new_task$col_roles$group   = id_col
      new_task$col_roles$feature = setdiff(new_task$col_roles$feature, id_col)
      new_task
    },

    .get_id_col = function(task) {
      id_col = task$col_roles$group
      if (length(id_col) == 0L) stop("No group column set on task.")
      if (length(id_col) != 1L) stop("Need exactly one group column.")
      id_col[[1L]]
    },

    .get_feature_cols = function(long, id_col, time_col, feature_cols) {
      if (!is.null(feature_cols)) {
        checkmate::assert_character(feature_cols, min.chars = 1)
        return(feature_cols)
      }
      num = names(long)[vapply(long, is.numeric, FUN.VALUE = logical(1))]
      num = setdiff(num, c(id_col, time_col))
      if (!length(num)) stop("Could not auto-detect numeric feature columns in 'long'. Set 'feature_cols'.")
      num
    }
  )
)

register_pipeop("random_effect_long", PipeOpRandomEffectLong)

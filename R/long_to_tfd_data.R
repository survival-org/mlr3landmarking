#' Add TFD features to baseline data from a longitudinal table
#'
#' Converts selected columns from a long-format measurement table into
#' irregular functional columns and adds them to a copy of the baseline data.
#' The function does not create an mlr3 task; the returned table can be used to
#' create a `TaskSurv` or another suitable task explicitly.
#'
#' @param baseline A data.frame or data.table with one row per subject.
#' @param long A data.frame or data.table with repeated measurements.
#' @param baseline_id_col Name of the subject-ID column in `baseline`.
#' @param long_id_col Name of the subject-ID column in `long`.
#' @param long_time_col Name of the measurement-time column in `long`.
#' @param features Character vector of longitudinal measurement columns to
#'   convert. If `NULL`, all numeric columns other than the long ID and time
#'   columns are used.
#'
#' @details
#' The returned table retains every row from `baseline` in its original order.
#' Longitudinal rows whose IDs do not occur in `baseline` are ignored. Missing
#' or non-finite measurement times and values are omitted from the curves.
#' Subjects with no valid measurements for an otherwise usable feature are
#' retained with an empty TFD curve. Duplicate valid measurement times for the
#' same subject and feature are rejected. Feature names must not already occur
#' in `baseline`.
#'
#' @return A copy of `baseline` as a data.table, with one irregular TFD column
#'   added for each selected longitudinal feature.
#'
#' @examples
#' library(mlr3)
#' library(mlr3proba)
#' library(data.table)
#' library(mlr3landmarking)
#'
#' baseline = data.table(
#'   id = 1:3,
#'   follow_up = c(8, 10, 12),
#'   event = c(1, 0, 1),
#'   age = c(54, 61, 48)
#' )
#' long = data.table(
#'   id = rep(1:3, each = 3),
#'   month = rep(0:2, times = 3),
#'   marker = c(2.1, 2.4, 2.8, 3.0, 2.9, 3.4, 1.8, 2.0, 2.2)
#' )
#' task_data = long_to_tfd_data(
#'   baseline = baseline,
#'   long = long,
#'   long_time_col = "month",
#'   features = "marker"
#' )
#' task = TaskSurv$new(
#'   id = "toy_tfd",
#'   backend = task_data,
#'   time = "follow_up",
#'   event = "event"
#' )
#' task$col_roles$group = "id"
#' task$col_roles$feature = setdiff(task$col_roles$feature, "id")
#' task$feature_names
#'
#' @export
long_to_tfd_data = function(
    baseline,
    long,
    baseline_id_col = "id",
    long_id_col = "id",
    long_time_col = "fuptime",
    features = NULL
) {
  checkmate::assert_data_frame(baseline, min.rows = 1L)
  checkmate::assert_data_frame(long)
  checkmate::assert_string(baseline_id_col)
  checkmate::assert_string(long_id_col)
  checkmate::assert_string(long_time_col)

  missing_baseline = setdiff(baseline_id_col, names(baseline))
  if (length(missing_baseline)) {
    stop(sprintf("Missing baseline subject-ID column '%s'.", baseline_id_col),
      call. = FALSE)
  }

  required_long = c(long_id_col, long_time_col)
  missing_long = setdiff(required_long, names(long))
  if (length(missing_long)) {
    stop(sprintf(
      "Missing required longitudinal column(s): %s.",
      paste(sprintf("'%s'", missing_long), collapse = ", ")
    ), call. = FALSE)
  }

  if (anyDuplicated(names(baseline)) || anyDuplicated(names(long))) {
    stop("Baseline and longitudinal column names must be unique.", call. = FALSE)
  }

  baseline_dt = data.table::as.data.table(data.table::copy(baseline))
  long_dt = data.table::as.data.table(data.table::copy(long))
  baseline_ids = as.character(baseline_dt[[baseline_id_col]])
  long_ids = as.character(long_dt[[long_id_col]])

  if (anyNA(baseline_ids) || any(!nzchar(baseline_ids))) {
    stop("Baseline subject IDs must be non-missing and non-empty.", call. = FALSE)
  }
  if (anyDuplicated(baseline_ids)) {
    stop("Baseline must contain exactly one row per subject ID.", call. = FALSE)
  }

  if (is.null(features)) {
    features = names(long_dt)[vapply(long_dt, is.numeric, logical(1))]
    features = setdiff(features, c(long_id_col, long_time_col))
  }
  checkmate::assert_character(
    features,
    min.len = 1L,
    any.missing = FALSE,
    unique = TRUE
  )

  missing_features = setdiff(features, names(long_dt))
  if (length(missing_features)) {
    stop(sprintf(
      "Unknown longitudinal feature column(s): %s.",
      paste(sprintf("'%s'", missing_features), collapse = ", ")
    ), call. = FALSE)
  }
  if (any(features %in% c(long_id_col, long_time_col))) {
    stop("Longitudinal features must not include the ID or measurement-time column.",
      call. = FALSE)
  }
  if (any(features %in% names(baseline_dt))) {
    stop("Longitudinal feature names must not already exist in baseline data.",
      call. = FALSE)
  }
  non_numeric = features[!vapply(long_dt[, features, with = FALSE], is.numeric, logical(1))]
  if (length(non_numeric)) {
    stop(sprintf(
      "Longitudinal feature column(s) must be numeric: %s.",
      paste(sprintf("'%s'", non_numeric), collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.numeric(long_dt[[long_time_col]])) {
    stop("The longitudinal measurement-time column must be numeric.",
      call. = FALSE)
  }

  for (feature in features) {
    curve_values = vector("list", length(baseline_ids))
    curve_args = vector("list", length(baseline_ids))
    n_valid = 0L

    for (i in seq_along(baseline_ids)) {
      obs = long_dt[which(long_ids == baseline_ids[[i]])]
      if (!nrow(obs)) {
        curve_values[[i]] = numeric()
        curve_args[[i]] = numeric()
        next
      }

      arg = obs[[long_time_col]]
      value = obs[[feature]]
      valid = is.finite(arg) & is.finite(value)
      arg = arg[valid]
      value = value[valid]

      if (anyDuplicated(arg)) {
        stop(sprintf(
          "Feature '%s' has duplicate valid measurement times for subject ID '%s'.",
          feature,
          baseline_ids[[i]]
        ), call. = FALSE)
      }

      order_idx = order(arg)
      curve_args[[i]] = as.numeric(arg[order_idx])
      curve_values[[i]] = as.numeric(value[order_idx])
      n_valid = n_valid + length(order_idx)
    }

    if (!n_valid) {
      stop(sprintf(
        "Feature '%s' has no valid measurements for any baseline subject.",
        feature
      ), call. = FALSE)
    }

    names(curve_args) = baseline_ids
    names(curve_values) = baseline_ids
    curve = tf::tfd(curve_values, arg = curve_args)
    names(curve) = baseline_ids
    baseline_dt[[feature]] = curve
  }

  baseline_dt
}


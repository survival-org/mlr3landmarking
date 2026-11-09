library(testthat)
library(data.table)
library(tf)

make_long_to_tfd_data = function() {
  baseline = data.table(
    subject = c("s3", "s1", "s2"),
    follow_up = c(9, 7, 11),
    event = c(1, 0, 1),
    age = c(50, 61, 43)
  )
  long = data.table(
    patient = c("s1", "s1", "s2", "s2", "s3", "s3"),
    day = c(2, 0, 0, 1, 1, 0),
    marker = c(2.2, 2.0, 3.0, 3.4, 1.8, 1.6),
    second_marker = c(12, 10, 20, 22, 8, 7),
    category = c("a", "a", "b", "b", "a", "a")
  )
  list(baseline = baseline, long = long)
}

test_that("long_to_tfd_data adds selected TFD columns in baseline ID order", {
  dat = make_long_to_tfd_data()
  result = long_to_tfd_data(
    baseline = dat$baseline,
    long = dat$long,
    baseline_id_col = "subject",
    long_id_col = "patient",
    long_time_col = "day",
    features = "marker"
  )

  expect_s3_class(result, "data.table")
  expect_identical(result$subject, dat$baseline$subject)
  expect_equal(nrow(result), nrow(dat$baseline))
  expect_true(inherits(result$marker, "tfd_irreg"))
  expect_identical(names(result$marker), dat$baseline$subject)

  args = tf::tf_arg(result$marker)
  values = tf::tf_evaluations(result$marker)
  expect_equal(args[[1L]], c(0, 1))
  expect_equal(values[[1L]], c(1.6, 1.8))
  expect_equal(args[[2L]], c(0, 2))
  expect_equal(values[[2L]], c(2.0, 2.2))
  expect_equal(args[[3L]], c(0, 1))
  expect_equal(values[[3L]], c(3.0, 3.4))

  expect_false("marker" %in% names(dat$baseline))
})

test_that("long_to_tfd_data detects numeric features and retains subjects with empty curves", {
  dat = make_long_to_tfd_data()
  dat$long = dat$long[patient != "s2"]
  dat$long = rbind(
    dat$long,
    data.table(patient = "outside", day = 0, marker = 99,
      second_marker = 999, category = "x")
  )

  result = suppressWarnings(long_to_tfd_data(
    baseline = dat$baseline,
    long = dat$long,
    baseline_id_col = "subject",
    long_id_col = "patient",
    long_time_col = "day"
  ))

  expect_identical(result$subject, dat$baseline$subject)
  expect_true(all(c("marker", "second_marker") %in% names(result)))
  expect_false("category" %in% names(result))
  expect_length(result$marker, nrow(dat$baseline))
  expect_identical(names(result$marker), dat$baseline$subject)
  expect_true(is.na(tf::tf_evaluations(result$marker)[[3L]]) ||
    length(tf::tf_evaluations(result$marker)[[3L]]) == 0L)
})

test_that("long_to_tfd_data omits missing measurements but keeps the subject", {
  dat = make_long_to_tfd_data()
  dat$long[patient == "s1" & day == 2, marker := NA_real_]
  dat$long[patient == "s2" & day == 0, day := NA_real_]

  result = long_to_tfd_data(
    baseline = dat$baseline,
    long = dat$long,
    baseline_id_col = "subject",
    long_id_col = "patient",
    long_time_col = "day",
    features = "marker"
  )

  expect_identical(result$subject, dat$baseline$subject)
  args = tf::tf_arg(result$marker)
  values = tf::tf_evaluations(result$marker)
  expect_equal(args[[1L]], c(0, 1))
  expect_equal(values[[1L]], c(1.6, 1.8))
  expect_equal(args[[2L]], 0)
  expect_equal(values[[2L]], 2.0)
  expect_equal(args[[3L]], 1)
  expect_equal(values[[3L]], 3.4)
})

test_that("long_to_tfd_data rejects duplicate valid subject measurement times", {
  dat = make_long_to_tfd_data()
  dat$long = rbind(dat$long, dat$long[patient == "s1" & day == 0])

  expect_error(
    long_to_tfd_data(
      baseline = dat$baseline,
      long = dat$long,
      baseline_id_col = "subject",
      long_id_col = "patient",
      long_time_col = "day",
      features = "marker"
    ),
    "duplicate valid measurement times"
  )
})

test_that("long_to_tfd_data reports invalid feature and ID columns", {
  dat = make_long_to_tfd_data()

  expect_error(
    long_to_tfd_data(
      baseline = dat$baseline,
      long = dat$long,
      baseline_id_col = "missing_id",
      long_id_col = "patient",
      long_time_col = "day",
      features = "marker"
    ),
    "Missing baseline subject-ID column"
  )
  expect_error(
    long_to_tfd_data(
      baseline = dat$baseline,
      long = dat$long,
      baseline_id_col = "subject",
      long_id_col = "patient",
      long_time_col = "day",
      features = "missing_feature"
    ),
    "Unknown longitudinal feature"
  )
  expect_error(
    long_to_tfd_data(
      baseline = dat$baseline,
      long = dat$long,
      baseline_id_col = "subject",
      long_id_col = "patient",
      long_time_col = "day",
      features = "category"
    ),
    "must be numeric"
  )
})

test_that("long_to_tfd_data errors when a feature has no valid measurements", {
  dat = make_long_to_tfd_data()
  dat$long[, marker := NA_real_]

  expect_error(
    long_to_tfd_data(
      baseline = dat$baseline,
      long = dat$long,
      baseline_id_col = "subject",
      long_id_col = "patient",
      long_time_col = "day",
      features = "marker"
    ),
    "has no valid measurements for any baseline subject"
  )
})

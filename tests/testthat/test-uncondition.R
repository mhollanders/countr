test_that("augmented designs use compatible predictor coding", {
  X <- matrix(c(1, 4, 2, 8), ncol = 1)
  X_cat <- matrix(c(1L, 2L, 3L, 2L), ncol = 1)
  X_ord <- matrix(c(1L, 2L, 3L, 3L), ncol = 1)

  design <- make_augmented_design(X, X_cat, X_ord, C = 3L)

  expect_equal(
    design$X,
    cbind(
      X,
      c(1, 0, 0, 0) - c(0, 0, 1, 0),
      c(0, 1, 0, 1) - c(0, 0, 1, 0),
      X_ord - 1L
    )
  )
  expect_equal(design$X %*% design$X_plus, diag(4), tolerance = 1e-10)
})

test_that("pseudo-inverse handles empty and rank-deficient designs", {
  empty <- matrix(numeric(), nrow = 3, ncol = 0)
  expect_equal(dim(pseudo_inverse_svd(empty)), c(0L, 3L))

  X <- cbind(1:4, 2 * 1:4)
  X_plus <- pseudo_inverse_svd(X)
  expect_equal(X %*% X_plus %*% X, X, tolerance = 1e-10)
})

test_that("site encoders average augmented designs within sites", {
  site <- factor(rep(c("a", "b"), each = 2))
  season <- factor(rep(c(1, 2), 2))
  data <- data.frame(
    .locationID = site,
    .season = season,
    .survey = as.Date("2026-01-01") + 0:3
  )
  predictors <- data.frame(
    .locationID = site,
    .season = season,
    continuous = c(1, 5, 3, 7),
    categorical = factor(c("a", "b", "c", "a")),
    ordinal = ordered(c(0, 1, 2, 1), levels = 0:2)
  )

  enc <- encode_predictors(
    predictors,
    data,
    mode = "site",
    scale_predictors = FALSE
  )

  expect_equal(enc$X_ord[, 1], c(1, 2, 3, 2))
  expect_equal(
    unname(enc$X_mean),
    matrix(c(3, 0.5, 0.5, 0.5, 5, 0, -0.5, 1.5), nrow = 2, byrow = TRUE)
  )
  expect_equal(
    enc$X_mean %*% enc$X_plus %*% enc$X_mean,
    enc$X_mean,
    tolerance = 1e-10
  )
})

test_that("survey encoders average augmented designs within surveys", {
  date <- rep(as.Date("2026-01-01") + 0:1, each = 2)
  data <- data.frame(
    .locationID = factor(rep(c("a", "b"), 2)),
    .season = factor(1),
    .survey = date
  )
  predictors <- data.frame(
    .locationID = data$.locationID,
    .date = date,
    continuous = c(1, 3, 5, 7),
    categorical = factor(c("a", "b", "c", "a")),
    ordinal = ordered(c(0, 1, 2, 1), levels = 0:2)
  )
  reference_dates <- data.frame(
    .season = factor(1),
    .start = min(date),
    .end = max(date)
  )

  enc <- encode_predictors(
    predictors,
    data,
    mode = "survey",
    reference_dates = reference_dates,
    survey_length = 1,
    scale_predictors = FALSE
  )

  expect_equal(unname(enc$X_mean[, 1]), c(2, 6))
  expect_equal(ncol(enc$X_mean), 4L)
  expect_equal(dim(enc$X_plus), c(4L, 2L))
  expect_equal(
    enc$X_mean %*% enc$X_plus %*% enc$X_mean,
    enc$X_mean,
    tolerance = 1e-10
  )
})

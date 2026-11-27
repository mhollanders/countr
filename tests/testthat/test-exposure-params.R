make_exposure_lag_data <- function() {
  data <- list(
    P_exp = 1L,
    E = 2L,
    E_p = 2L,
    p_e = c(1L, 1L),
    e_f_l = rbind(c(1L, 3L), c(2L, 3L)),
    I2_e = c(2L, 1L),
    i2_e = c(1L, 2L, 1L),
    L_p = 3L,
    ell_p = c(0, 1, 2),
    ell_idx = cbind(c(1L, 2L, 3L), c(0L, 1L, 2L)),
    X_exp = cbind(c(1, 0), c(0, 2))
  )
  attr(data, "exposures") <- data.frame(.exposureType = factor("a"))
  data
}

make_exposure_distance_data <- function() {
  data <- list(
    P_exp = 2L,
    E_p = c(1L, 1L),
    p_e = c(1L, 2L),
    I2_e = c(1L, 1L),
    i2_e = c(1L, 2L),
    E_spatial = c(1L, 1L),
    I = 2L,
    dist = matrix(c(0, 5, 5, 0), nrow = 2L)
  )
  attr(data, "exposures") <- data.frame(.exposureType = factor(c("a", "b")))
  data
}

test_that("NULL max_lag leaves exposure data unchanged", {
  data <- make_exposure_lag_data()

  expect_identical(truncate_exposure_lags(data, NULL), data)
})

test_that("zero max_lag retains same-survey effects", {
  result <- truncate_exposure_lags(make_exposure_lag_data(), 0)

  expect_equal(result$e_f_l, rbind(c(1L, 1L), c(2L, 2L)))
  expect_equal(result$E, 2L)
  expect_equal(result$X_exp, make_exposure_lag_data()$X_exp)
})

test_that("max_lag truncates inclusively and realigns dropped events", {
  data <- make_exposure_lag_data()
  data$ell_idx[2:3, 2L] <- 3L
  result <- truncate_exposure_lags(data, 1)

  expect_equal(result$E, 1L)
  expect_equal(result$E_p, 1L)
  expect_equal(result$p_e, 1L)
  expect_equal(result$e_f_l, matrix(c(1L, 2L), nrow = 1L))
  expect_equal(result$I2_e, 2L)
  expect_equal(result$i2_e, c(1L, 2L))
  expect_equal(result$ell_idx, data$ell_idx[, 1L, drop = FALSE])
  expect_equal(result$X_exp, data$X_exp[, 1L, drop = FALSE])
})

test_that("named max_lag applies by type with NULL defaults", {
  data <- make_exposure_lag_data()
  data$P_exp <- 2L
  data$E_p <- c(1L, 1L)
  data$p_e <- c(1L, 2L)
  data$L_p <- c(3L, 3L)
  data$ell_p <- c(0, 1, 2, 0, 1, 2)
  attr(data, "exposures") <- data.frame(.exposureType = factor(c("a", "b")))

  result <- truncate_exposure_lags(data, list(a = 0))

  expect_equal(result$E, 2L)
  expect_equal(result$E_p, c(1L, 1L))
  expect_equal(result$e_f_l, rbind(c(1L, 1L), c(2L, 3L)))
})

test_that("distance filtering applies only to spatial exposure types", {
  data <- make_exposure_distance_data()
  data$E_spatial <- c(1L, 0L)

  result <- prepare_exposure_distances(data, 0)

  expect_equal(result$I_spat, 2L)
  expect_equal(result$I_e, c(1L, 0L))
  expect_equal(result$i_e, 1L)
})

test_that("named max_dist applies by type with NULL defaults", {
  result <- prepare_exposure_distances(
    make_exposure_distance_data(),
    list(a = 0)
  )

  expect_equal(result$I_spat, 4L)
  expect_equal(result$I_e, c(1L, 0L, 1L, 1L))
  expect_equal(result$i_e, c(1L, 2L, 2L))
})

test_that("exposure limits must be non-negative numeric scalars", {
  expect_snapshot(
    check_exposure_scalar(-1, "max_lag"),
    error = TRUE
  )
  expect_snapshot(
    check_exposure_scalar(Inf, "max_dist"),
    error = TRUE
  )
  expect_snapshot(
    check_exposure_scalar(c(1, 2), "max_lag"),
    error = TRUE
  )
  expect_snapshot(
    check_exposure_scalar("1", "max_dist"),
    error = TRUE
  )
})

test_that("named exposure limits are validated", {
  data <- make_exposure_distance_data()

  expect_snapshot(
    truncate_exposure_lags(data, list(1)),
    error = TRUE
  )
  expect_snapshot(
    prepare_exposure_distances(data, list(unknown = 1)),
    error = TRUE
  )
  data$E_spatial <- c(1L, 0L)
  expect_snapshot(
    prepare_exposure_distances(data, list(b = 1)),
    error = TRUE
  )
})

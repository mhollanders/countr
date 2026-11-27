test_that("fixed windows bound event duration and retain maximum counts", {
  observations <- tibble::tibble(
    locationID = "site a",
    scientificName = "species a",
    eventStart = as.POSIXct("2024-01-01 00:00:00", tz = "UTC") +
      seq(0, 3600, by = 300),
    count = seq_len(13)
  )

  result <- window_observations(observations, window_minutes = 10)

  expect_equal(nrow(result), 7L)
  expect_equal(result$count, c(2L, 4L, 6L, 8L, 10L, 12L, 13L))
  expect_equal(attr(result, "window_minutes"), 10)
})

test_that("window ties use the earliest observation and groups are independent", {
  observations <- tibble::tibble(
    locationID = rep(c("site a", "site b"), each = 2),
    scientificName = "species a",
    eventStart = as.POSIXct("2024-01-01 00:00:00", tz = "UTC") +
      c(0, 300, 0, 1800),
    count = c(2, 2, 1, 4)
  )

  result <- window_observations(observations, window_minutes = 10)

  expect_equal(nrow(result), 3L)
  expect_equal(result$eventStart[1], observations$eventStart[1])
  expect_equal(result$count, c(2, 1, 4))
})

test_that("zero windows and invalid inputs are handled", {
  observations <- tibble::tibble(
    locationID = "site a",
    scientificName = "species a",
    eventStart = as.POSIXct("2024-01-01", tz = "UTC"),
    count = 1L
  )

  expect_identical(
    window_observations(observations, window_minutes = 0),
    structure(observations, window_minutes = 0)
  )
  expect_error(
    window_observations(observations, window_minutes = -1),
    "non-negative"
  )
  expect_error(
    window_observations(observations, window_minutes = NA_real_),
    "non-negative"
  )
  expect_error(
    window_observations(dplyr::mutate(observations, count = 1.5)),
    "integerish"
  )
})

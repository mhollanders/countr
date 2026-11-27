make_test_deployments <- function() {
  tibble::tibble(
    locationID = c("site a", "site b"),
    deploymentStart = as.Date("2024-01-01"),
    deploymentEnd = as.Date("2024-01-02"),
    longitude = 0,
    latitude = 0
  )
}

make_test_observations <- function() {
  tibble::tibble(
    locationID = c("site a", "site b"),
    scientificName = "species a",
    eventStart = as.POSIXct("2024-01-01 12:00:00", tz = "UTC"),
    count = 1L
  )
}

test_that("make_data windows observations and removes out-of-deployment events", {
  observations <- tibble::tibble(
    locationID = c(rep("site a", 5), "site b"),
    scientificName = "species a",
    eventStart = as.POSIXct("2024-01-01 12:00:00", tz = "UTC") +
      c(-86400, 0, 300, 1200, 1860, 0),
    count = c(100, 1, 3, 2, 4, 1)
  )

  expect_message(
    result <- make_data(
      make_test_deployments(),
      observations,
      window_minutes = 10,
      verbose = FALSE
    ),
    "1 event outside the deployment window"
  )

  expect_equal(sum(result$y), 10)
  expect_equal(attr(result, "window_minutes"), 10)
  expect_match(attr(result, "utm_crs"), "^\\+proj=utm")
})

test_that("make_data assigns morning events according to day_start", {
  observations <- tibble::tibble(
    locationID = c(rep("site a", 3), "site b"),
    scientificName = "species a",
    eventStart = as.POSIXct(
      c(
        "2024-01-01 06:00:00",
        "2024-01-02 06:00:00",
        "2024-01-03 06:00:00",
        "2024-01-01 12:00:00"
      ),
      tz = "UTC"
    ),
    count = 1L
  )
  midday <- suppressMessages(make_data(
    make_test_deployments(),
    observations,
    day_start = "midday",
    window_minutes = 0,
    verbose = FALSE
  ))
  midnight <- suppressMessages(make_data(
    make_test_deployments(),
    observations,
    day_start = "midnight",
    window_minutes = 0,
    verbose = FALSE
  ))

  midday_observations <- attr(midday, "observations") |>
    dplyr::filter(.locationID == "site a", .y > 0)
  midnight_observations <- attr(midnight, "observations") |>
    dplyr::filter(.locationID == "site a", .y > 0)
  expect_equal(
    midday_observations$.survey,
    as.Date(c("2024-01-01", "2024-01-02"))
  )
  expect_equal(midday_observations$.y, c(2L, 1L))
  expect_equal(
    midnight_observations$.survey,
    as.Date(c("2024-01-01", "2024-01-02"))
  )
  expect_equal(midnight_observations$.y, c(1L, 1L))
})

test_that("make_data requires deployment coordinates", {
  deployments <- dplyr::select(make_test_deployments(), -longitude, -latitude)

  expect_snapshot(
    make_data(deployments, make_test_observations(), verbose = FALSE),
    error = TRUE
  )
})

test_that("make_data handles site and survey predictors without attached dplyr", {
  site_predictors <- tibble::tibble(
    locationID = c("site a", "site b"),
    elevation = c(100, 200)
  )
  survey_predictors <- tidyr::expand_grid(
    locationID = c("site a", "site b"),
    date = as.Date(c("2024-01-01", "2024-01-02"))
  ) |>
    dplyr::mutate(temperature = dplyr::row_number())
  result <- suppressMessages(make_data(
    make_test_deployments(),
    make_test_observations(),
    occupancy_site_predictors = site_predictors,
    survey_predictors = survey_predictors,
    window_minutes = 0,
    verbose = FALSE
  ))

  expect_equal(result$P, c(1L, 0L, 1L))
})

test_that("make_data computes all pairwise exposure distances", {
  deployments <- make_test_deployments() |>
    dplyr::mutate(longitude = c(0, 0.01))
  exposures <- tibble::tibble(
    exposureID = c("exposure a", "exposure b"),
    date = as.Date("2024-01-01"),
    longitude = c(0.02, 0.03),
    latitude = 0,
    exposureQty = 1
  )

  result <- suppressMessages(make_data(
    deployments,
    make_test_observations(),
    exposures = exposures,
    window_minutes = 0,
    verbose = FALSE
  ))

  expect_equal(dim(result$dist), c(2L, 2L))
  expect_equal(dim(result$X_exp), c(2L, 1L))
})

test_that("make_data rejects non-integerish counts", {
  observations <- dplyr::mutate(make_test_observations(), count = c(1.5, 1))

  expect_snapshot(
    make_data(make_test_deployments(), observations, verbose = FALSE),
    error = TRUE
  )
})

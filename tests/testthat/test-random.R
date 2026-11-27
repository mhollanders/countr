test_that("empty random list uses single-season defaults", {
  expect_identical(
    make_random(list(), K = 1, dyn = FALSE),
    make_random(list(site = gp(), survey = gp()), K = 1, dyn = FALSE)
  )
})

test_that("empty random list uses dynamic defaults", {
  expect_identical(
    make_random(list(), K = 2, dyn = TRUE),
    make_random(
      list(
        site_occ = gp(),
        season_occ = gp(),
        site = gp(),
        season = "none",
        survey = gp()
      ),
      K = 2,
      dyn = TRUE
    )
  )
})

test_that("partial random list preserves defaults and applies overrides", {
  result <- make_random(list(site = "mvn"), K = 1, dyn = FALSE)

  expect_identical(result$site$random, 1L)
  expect_identical(result$site$kernel, 0L)
  expect_identical(
    result$survey,
    make_random(list(), K = 1, dyn = FALSE)$survey
  )
})

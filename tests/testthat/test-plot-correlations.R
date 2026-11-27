make_correlation_fixture <- function() {
  variables <- c(
    "psi_beta_s_O",
    "psi_iota_O",
    "psi_nu_O",
    "beta_s_O",
    "gamma_s_O",
    "iota_O",
    "nu_O",
    "kappa_O",
    "epsilon_O"
  )
  values <- purrr::map(seq_along(variables), \(i) {
    constant_rvar(array(seq_len(4) / (10 * i), c(1, 2, 2)))
  }) |>
    purrr::set_names(variables)
  fit <- do.call(posterior::draws_rvars, values)
  class(fit) <- c("countr_fit", class(fit))
  attr(fit, "stan_data") <- list(
    S = 2L,
    P = rep(1L, 3),
    P_cat = rep(0L, 3),
    P_ord = rep(0L, 3),
    random = rep(1L, 5),
    OD = 1L
  )
  attr(fit, "countr_data") <- structure(
    list(),
    class = "countr_data",
    observations = tibble::tibble(
      .scientificName = factor(c("species a", "species b"))
    )
  )
  fit
}

test_that("all correlations retain components and species alignment", {
  fit <- make_correlation_fixture()
  result <- plot_correlations(fit)$data

  expect_equal(nrow(result), 18L)
  expect_false(any(result$species1 == result$species2))
  expect_equal(
    levels(result$.variable),
    c(
      "Occupancy: Site Predictors",
      "Occupancy: Site Effects",
      "Occupancy: Season Effects",
      "Detection: Site Predictors",
      "Detection: Survey Predictors",
      "Detection: Site Effects",
      "Detection: Season Effects",
      "Detection: Survey Effects",
      "Detection: OLRE"
    )
  )
  site_predictors <- dplyr::filter(
    result,
    .variable == "Detection: Site Predictors"
  )
  expect_equal(
    as.numeric(posterior::draws_of(site_predictors$.value)),
    c(0.075, 0.05)
  )
})

test_that("species filtering and missing component errors are preserved", {
  fit <- make_correlation_fixture()
  result <- plot_correlations(fit, species = "species a")$data

  expect_equal(nrow(result), 0L)
  expect_error(plot_correlations(fit, species = "unknown"), "not found")

  attr(fit, "stan_data")$P[] <- 0L
  attr(fit, "stan_data")$random[] <- 0L
  attr(fit, "stan_data")$OD <- 0L
  expect_error(
    plot_correlations(fit),
    "No predictors or random effects"
  )
})

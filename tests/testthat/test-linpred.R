make_linpred_fixture <- function(regional = TRUE, dynamic = FALSE) {
  sites <- factor(c("site a", "site b"))
  regions <- factor(c("north", "south"))
  species <- factor(c("species a", "species b"))
  season <- factor("2024")
  surveys <- as.Date(c("2024-01-01", "2024-01-08"))
  deployments <- tibble::tibble(
    .locationID = sites,
    .region = regions,
    .season = season,
    .latitude = c(50, 51),
    .longitude = c(4, 5)
  )
  observation_sites <- tidyr::expand_grid(
    .locationID = sites,
    .survey = surveys
  ) |>
    dplyr::left_join(deployments, by = ".locationID")
  observations <- tidyr::expand_grid(
    observation_sites,
    .scientificName = species
  ) |>
    dplyr::mutate(.y = 0L, .Delta = rep(c(0.5, 0.25), times = 4))

  R <- if (regional) 2L else 1L
  values <- list(
    alpha = array(seq_len(2 * R * 2), c(2, R, 2)),
    z = array(c(1, 0, 0, 1), c(2, 2)),
    psi_beta = array(seq_len(R * 2), c(R, 1, 2)),
    beta = array(seq_len(R * 2), c(R, 1, 2)),
    gamma = array(seq_len(R * 2), c(R, 1, 2)),
    psi_beta_cat = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    beta_cat = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    gamma_cat = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    psi_beta_ord_realised = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    beta_ord_realised = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    gamma_ord_realised = array(seq_len(R * 2 * 2), c(R, 1, 2, 2)),
    psi_iota = array(1:4, c(2, 2)),
    psi_nu = array(seq_len(R * 2), c(R, 1, 2)),
    iota = array(5:8, c(2, 2)),
    nu = array(seq_len(R * 2), c(R, 1, 2)),
    kappa = array(seq_len(R * 2 * 2), c(R, 2, 2)),
    dlm = array(seq_len(4 * 2), c(4, 2)),
    epsilon = array(seq_len(4 * 2) / 10, c(4, 2))
  )
  if (dynamic) {
    values$alpha[1, , ] <- 0
  }
  data <- list(
    i_k = 1:2,
    k_i = c(1L, 1L),
    region = 1:2,
    j2 = 1:2,
    j_ik = rep(1:2, 2),
    X1 = matrix(c(1, 2), 2, 1),
    X2 = matrix(c(3, 4), 2, 1),
    X3 = matrix(1:4, 4, 1),
    X_cat1 = matrix(c(1L, 2L), 2, 1),
    X_cat2 = matrix(c(2L, 1L), 2, 1),
    X_cat3 = matrix(c(1L, 2L, 1L, 2L), 4, 1),
    X_ord1 = matrix(c(1L, 2L), 2, 1),
    X_ord2 = matrix(c(2L, 1L), 2, 1),
    X_ord3 = matrix(c(1L, 2L, 2L, 1L), 4, 1),
    P = rep(1L, 3),
    P_cat = rep(1L, 3),
    P_ord = rep(1L, 3)
  )
  stan_data <- c(
    data,
    list(
      random = rep(1L, 5),
      dyn = as.integer(dynamic),
      P_exp = 1L,
      OD = 1L
    )
  )
  countr_data <- structure(
    data,
    class = "countr_data",
    deployments = deployments,
    observations = observations
  )
  fit <- do.call(posterior::draws_rvars, purrr::map(values, constant_rvar))
  class(fit) <- c("countr_fit", class(fit))
  attr(fit, "stan_data") <- stan_data
  attr(fit, "countr_data") <- countr_data
  attr(fit, "linpred_cache") <- new.env(parent = emptyenv())
  list(fit = fit, values = values, stan_data = stan_data)
}

expected_occupancy <- function(fixture, rows) {
  with(
    fixture,
    vapply(
      seq_len(nrow(rows)),
      function(i) {
        r <- as.integer(rows$.region[i])
        rr <- if (dim(values$alpha)[2] == 1L) 1L else r
        ik <- as.integer(rows$.locationID[i])
        s <- as.integer(rows$.scientificName[i])
        values$alpha[1, rr, s] +
          stan_data$X1[ik] * values$psi_beta[rr, 1, s] +
          values$psi_beta_cat[rr, 1, stan_data$X_cat1[ik], s] +
          values$psi_beta_ord_realised[rr, 1, stan_data$X_ord1[ik], s] +
          values$psi_iota[ik, s] +
          values$psi_nu[rr, 1, s]
      },
      numeric(1)
    )
  )
}

expected_detection <- function(fixture, rows) {
  rows <- rows |>
    dplyr::mutate(n = dplyr::row_number(), .by = .scientificName) |>
    dplyr::mutate(
      ik = as.integer(.locationID),
      i = as.integer(.locationID),
      k = as.integer(.season),
      r = as.integer(.region),
      j = dplyr::dense_rank(.survey),
      s = as.integer(.scientificName)
    )
  with(
    fixture,
    vapply(
      seq_len(nrow(rows)),
      function(i) {
        rr <- if (dim(values$alpha)[2] == 1L) 1L else rows$r[i]
        n <- rows$n[i]
        ik <- rows$ik[i]
        s <- rows$s[i]
        stan_data$X3[n] *
          values$gamma[rr, 1, s] +
          values$gamma_cat[rr, 1, stan_data$X_cat3[n], s] +
          values$gamma_ord_realised[rr, 1, stan_data$X_ord3[n], s] +
          values$kappa[rr, rows$j[i], s] +
          values$epsilon[n, s] +
          values$alpha[2, rr, s] +
          stan_data$X2[ik] * values$beta[rr, 1, s] +
          values$beta_cat[rr, 1, stan_data$X_cat2[ik], s] +
          values$beta_ord_realised[rr, 1, stan_data$X_ord2[ik], s] +
          values$iota[rows$i[i], s] +
          values$nu[rr, rows$k[i], s] +
          values$dlm[n, s]
      },
      numeric(1)
    )
  )
}

test_that("occupancy linpred reconstructs metadata and every component", {
  fixture <- make_linpred_fixture()
  result <- linpred_occupancy(fixture$fit)

  expect_equal(nrow(result), 4L)
  expect_false(any(vapply(result, is.integer, logical(1))))
  expect_true(all(c(".longitude", ".latitude") %in% names(result)))
  expect_false(any(grepl("\\.[xy]$", names(result))))
  expect_equal(as.numeric(posterior::draws_of(result$z)), c(1, 0, 0, 1))
  expect_equal(
    as.numeric(posterior::draws_of(result$eta)),
    expected_occupancy(fixture, result)
  )
  expect_equal(
    tail(names(result), 8L),
    c(
      "z",
      "alpha",
      "psi_betaX",
      "psi_betaX_cat",
      "psi_betaX_ord",
      "psi_iota",
      "psi_nu",
      "eta"
    )
  )
})

test_that("detection linpred reconstructs the full observation-level predictor", {
  fixture <- make_linpred_fixture()
  result <- linpred_detection(fixture$fit)

  expect_equal(nrow(result), 8L)
  expect_false(any(vapply(result, is.integer, logical(1))))
  expect_equal(
    as.numeric(posterior::draws_of(result$log_mu)),
    expected_detection(fixture, result)
  )
  expect_equal(
    tail(names(result), 14L),
    c(
      "z",
      "alpha",
      "betaX",
      "betaX_cat",
      "betaX_ord",
      "gammaX",
      "gammaX_cat",
      "gammaX_ord",
      "dlm",
      "iota",
      "nu",
      "kappa",
      "epsilon",
      "log_mu"
    )
  )
})

test_that("shared coefficients recycle across regions", {
  fixture <- make_linpred_fixture(regional = FALSE)
  occupancy <- linpred_occupancy(fixture$fit)
  detection <- linpred_detection(fixture$fit)

  expect_equal(
    as.numeric(posterior::draws_of(occupancy$eta)),
    expected_occupancy(fixture, occupancy)
  )
  expect_equal(
    as.numeric(posterior::draws_of(detection$log_mu)),
    expected_detection(fixture, detection)
  )
})

# test_that("include changes only the selected total and reuses the cache", {
#   fixture <- make_linpred_fixture()
#   full <- linpred_detection(fixture$fit)
#   reduced <- linpred_detection(
#     fixture$fit,
#     include = list(predictors = FALSE, survey = FALSE)
#   )

#   expect_identical(linpred_detection(fixture$fit), full)
#   expect_equal(ls(attr(fixture$fit, "linpred_cache")), "detection:full")
#   excluded <- c(
#     "betaX",
#     "betaX_cat",
#     "betaX_ord",
#     "gammaX",
#     "gammaX_cat",
#     "gammaX_ord",
#     "kappa"
#   )
#   expect_false(any(excluded %in% names(reduced)))
#   cached <- linpred_cache_get(fixture$fit, "detection:full")
#   expect_identical(full$betaX, cached$betaX)
#   expected <- full$log_mu -
#     full$betaX -
#     full$betaX_cat -
#     full$betaX_ord -
#     full$gammaX -
#     full$gammaX_cat -
#     full$gammaX_ord -
#     full$kappa
#   expect_equal(
#     posterior::draws_of(reduced$log_mu),
#     posterior::draws_of(expected)
#   )
# })

test_that("posterior subsampling retains aligned components", {
  fixture <- make_linpred_fixture()
  values <- purrr::map(
    fixture$fit[posterior::variables(fixture$fit)],
    function(x) {
      x <- posterior::as_rvar(x)
      draws <- posterior::draws_of(x)
      posterior::rvar(array(rep(draws, 4L), c(4L, dim(x))))
    }
  )
  fit <- do.call(posterior::draws_rvars, values)
  class(fit) <- c("countr_fit", class(fit))
  attr(fit, "stan_data") <- fixture$stan_data
  attr(fit, "countr_data") <- attr(fixture$fit, "countr_data")
  attr(fit, "linpred_cache") <- new.env(parent = emptyenv())

  result <- linpred_detection(fit, ndraws = 2L, seed = 91L)
  expect_equal(posterior::ndraws(result$log_mu), 2L)
  expect_equal(posterior::ndraws(result$z), 2L)
  expect_equal(
    posterior::draws_of(result$log_mu),
    posterior::draws_of(
      result$gammaX +
        result$gammaX_cat +
        result$gammaX_ord +
        result$kappa +
        result$epsilon +
        result$alpha +
        result$betaX +
        result$betaX_cat +
        result$betaX_ord +
        result$iota +
        result$nu +
        result$dlm
    )
  )
})

# test_that("excluded occupancy components are removed from the returned table", {
#   fixture <- make_linpred_fixture()
#   full <- linpred_occupancy(fixture$fit)
#   reduced <- linpred_occupancy(
#     fixture$fit,
#     include = list(site = FALSE, season = FALSE)
#   )

#   expect_false(any(c("psi_iota", "psi_nu") %in% names(reduced)))
#   expect_equal(
#     posterior::draws_of(reduced$eta),
#     posterior::draws_of(full$eta - full$psi_iota - full$psi_nu)
#   )
#   cached <- linpred_cache_get(fixture$fit, "occupancy:full")
#   expect_true(all(c("psi_iota", "psi_nu") %in% names(cached)))
# })

test_that("plot_sites averages the full predictor over surveys and all sites", {
  fixture <- make_linpred_fixture()
  attr(fixture$fit, "stan_data")$K <- 1L
  attr(fixture$fit, "stan_data")$S <- 2L
  attr(attr(fixture$fit, "countr_data"), "survey_length") <- 1

  result <- plot_sites(fixture$fit, map = FALSE, back_transform = FALSE)$data
  expected <- linpred_detection(fixture$fit) |>
    dplyr::summarise(
      log_mu = posterior::rvar_mean(log_mu),
      .by = c(.locationID, .season, .scientificName)
    )

  expect_equal(
    posterior::draws_of(result$log_mu),
    posterior::draws_of(expected$log_mu)
  )
  expect_equal(result$occupied, c(TRUE, FALSE, FALSE, TRUE))
  expect_true(all(is.finite(as.numeric(posterior::draws_of(result$log_mu)))))
  expect_true(all(c("gammaX", "kappa", "epsilon") %in% names(result)))
})

test_that("plot_surveys averages the full predictor over all sites", {
  fixture <- make_linpred_fixture(regional = FALSE)
  attr(fixture$fit, "stan_data")$K <- 1L
  attr(fixture$fit, "stan_data")$S <- 2L
  attr(attr(fixture$fit, "countr_data"), "survey_length") <- 1

  result <- plot_surveys(
    fixture$fit,
    back_transform = FALSE,
    geom = "pointinterval"
  )$data
  expected <- linpred_detection(fixture$fit) |>
    dplyr::summarise(
      log_mu = posterior::rvar_mean(log_mu),
      .by = c(.season, .survey, .scientificName)
    )

  expect_equal(
    posterior::draws_of(result$log_mu),
    posterior::draws_of(expected$log_mu)
  )
  expect_true(all(c("betaX", "iota", "kappa", "epsilon") %in% names(result)))
  expect_no_error(
    plot_surveys(
      fixture$fit,
      by_region = TRUE,
      back_transform = FALSE,
      geom = "pointinterval"
    )
  )
})

test_that("plot_seasons averages full detection and occupancy predictors", {
  fixture <- make_linpred_fixture(regional = FALSE)
  attr(fixture$fit, "stan_data")$K <- 2L
  attr(fixture$fit, "stan_data")$S <- 2L
  attr(attr(fixture$fit, "countr_data"), "survey_length") <- 1
  attr(attr(fixture$fit, "countr_data"), "reference_dates") <- tibble::tibble(
    .season = factor("2024"),
    .start = as.Date("2024-01-01")
  )

  detection <- plot_seasons(fixture$fit, back_transform = FALSE)$data
  expected_detection <- linpred_detection(fixture$fit) |>
    dplyr::summarise(
      log_mu = posterior::rvar_mean(log_mu),
      .by = c(.season, .scientificName)
    )
  expect_equal(
    posterior::draws_of(detection$log_mu),
    posterior::draws_of(expected_detection$log_mu)
  )
  expect_no_error(
    plot_seasons(fixture$fit, by_region = TRUE, back_transform = FALSE)
  )

  occupancy <- plot_seasons(
    fixture$fit,
    submodel = "occupancy",
    back_transform = FALSE
  )$data
  expected_occupancy <- linpred_occupancy(fixture$fit) |>
    dplyr::summarise(
      eta = posterior::rvar_mean(eta),
      .by = c(.season, .scientificName)
    )
  expect_equal(
    posterior::draws_of(occupancy$eta),
    posterior::draws_of(expected_occupancy$eta)
  )
})

test_that("neither submodel is available for single-season fits", {
  fixture <- make_linpred_fixture()
  attr(fixture$fit, "stan_data")$K <- 1L

  for (submodel in c("detection", "occupancy")) {
    expect_error(
      plot_seasons(fixture$fit, submodel = submodel),
      "single season models"
    )
  }
})

test_that("dynamic occupancy plots zero-centred site suitability", {
  fixture <- make_linpred_fixture(regional = FALSE, dynamic = TRUE)
  attr(fixture$fit, "stan_data")$K <- 2L
  attr(fixture$fit, "stan_data")$S <- 2L
  attr(attr(fixture$fit, "countr_data"), "survey_length") <- 1
  attr(attr(fixture$fit, "countr_data"), "reference_dates") <- tibble::tibble(
    .season = factor("2024"),
    .start = as.Date("2024-01-01")
  )

  result <- plot_seasons(fixture$fit, submodel = "occupancy")
  expected <- linpred_occupancy(fixture$fit) |>
    dplyr::summarise(
      eta = posterior::rvar_mean(eta),
      .by = c(.season, .scientificName)
    )

  expect_equal(
    posterior::draws_of(result$data$pred),
    posterior::draws_of(expected$eta)
  )
  expect_equal(result$labels$y, "Zero-centred Site Suitability")
})

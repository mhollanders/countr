coefficient_values <- function(p) {
  as.numeric(posterior::draws_of(p$data$coefficient))
}

mock_coefficient_fit <- function(draws, type, S = 2L, R = 1L) {
  stan_data <- list(
    S = S,
    R = R,
    random = rep(1L, 5),
    P_r = rep(0L, 3),
    P_cat_r = rep(0L, 3),
    P_ord_r = rep(0L, 3),
    X2 = matrix(
      numeric(),
      nrow = 0,
      ncol = 2,
      dimnames = list(NULL, c("temperature", "moisture"))
    )
  )
  countr_data <- structure(
    list(
      P = rep(0L, 3),
      P_cat = rep(0L, 3),
      P_ord = rep(0L, 3)
    ),
    class = "countr_data",
    species = c("species a", "species b")[seq_len(S)],
    regions = c("north", "south")[seq_len(R)],
    levels = list(
      X2 = list(
        cat = list(habitat = c("forest", "grassland", "wetland")),
        ord = list(quality = c("low", "medium", "high"))
      )
    )
  )
  countr_data[[switch(
    type,
    continuous = "P",
    categorical = "P_cat",
    ordinal = "P_ord"
  )]][2] <- if (type == "continuous") 2L else 1L
  attr(draws, "stan_data") <- stan_data
  attr(draws, "countr_data") <- countr_data
  class(draws) <- c("countr_fit", class(draws))
  draws
}

test_that("unconditional categorical coefficients add species deviations", {
  fit <- posterior::draws_rvars(
    beta_cat_bar2 = constant_rvar(matrix(c(1, 2, -3), 3, 1)),
    beta_cat_s2 = constant_rvar(array(
      c(0.1, -0.2, 0.1, -0.1, 0.2, -0.1),
      c(1, 3, 2)
    ))
  ) |>
    mock_coefficient_fit("categorical")

  p <- plot_coefficients(fit, type = "categorical", unconditional = TRUE)
  expect_s3_class(p, "ggplot")
  expect_equal(
    coefficient_values(p),
    c(1.1, 0.9, 1.8, 2.2, -2.9, -3.1)
  )
  expect_equal(
    levels(p$data$category),
    c("forest", "grassland", "wetland")
  )

  p_mean <- plot_coefficients(
    fit,
    type = "categorical",
    level = "mean",
    unconditional = TRUE
  )
  expect_equal(coefficient_values(p_mean), c(1, 2, -3))
  expect_false("species" %in% names(p_mean$data))
})

test_that("ordinal plots use overall or realised category coefficients", {
  fit <- posterior::draws_rvars(
    beta_ord_bar2 = constant_rvar(2),
    beta_ord_s2 = constant_rvar(matrix(c(0.5, -0.5), 1, 2)),
    beta_ord_cs = constant_rvar(matrix(c(0.25, 0.75), 2, 1))
  ) |>
    mock_coefficient_fit("ordinal")

  p <- plot_coefficients(fit, type = "ordinal", unconditional = TRUE)
  expect_equal(coefficient_values(p), c(2.5, 1.5))
  expect_equal(p$data$predictor, factor(rep("quality", 2)))

  p_categories <- plot_coefficients(
    fit,
    type = "ordinal",
    unconditional = TRUE,
    ordinal_categories = TRUE
  )
  expect_equal(coefficient_values(p_categories), c(0.625, 1.875, 0.375, 1.125))
  expect_equal(
    levels(p_categories$data$category),
    c("medium", "high")
  )
})

test_that("continuous coefficients retain filtering and mean levels", {
  fit <- posterior::draws_rvars(
    beta_bar = constant_rvar(c(1, 2)),
    beta_s = constant_rvar(matrix(c(0.5, -0.25, -0.5, 0.25), 2, 2))
  ) |>
    mock_coefficient_fit("continuous")

  p <- plot_coefficients(fit, species = "species b")
  expect_equal(coefficient_values(p), c(0.5, 2.25))
  expect_equal(
    levels(p$data$predictor),
    c("temperature", "moisture")
  )
  expect_equal(unique(p$data$species), factor("species b"))

  p_mean <- plot_coefficients(fit, level = "mean")
  expect_equal(coefficient_values(p_mean), c(1, 2))
})

test_that("regional categorical means average zero-sum species effects", {
  fit <- posterior::draws_rvars(
    beta_cat = constant_rvar(array(
      c(
        1,
        2,
        -3,
        2,
        0,
        -2,
        2,
        1,
        -3,
        4,
        -2,
        -2
      ),
      c(2, 1, 3, 2)
    ))
  ) |>
    mock_coefficient_fit("categorical", R = 2L)
  attr(fit, "stan_data")$P_cat_r[2] <- 1L

  p <- plot_coefficients(
    fit,
    type = "categorical",
    level = "mean",
    by_region = TRUE
  )
  expect_equal(coefficient_values(p), c(1.5, 1.5, -3, 3, -1, -2))
  expect_equal(levels(p$data$region), c("north", "south"))
})

test_that("single-species coefficients use mean parameters", {
  fit <- posterior::draws_rvars(
    beta_ord_bar2 = constant_rvar(2)
  ) |>
    mock_coefficient_fit("ordinal", S = 1L)

  p <- plot_coefficients(fit, type = "ordinal", unconditional = TRUE)
  expect_equal(coefficient_values(p), 2)
})

test_that("unconditional coefficients reject regional plots", {
  fit <- posterior::draws_rvars(
    beta_cat_bar2 = constant_rvar(matrix(c(1, 2, -3), 3, 1)),
    beta_cat_s2 = constant_rvar(array(0, c(1, 3, 2)))
  ) |>
    mock_coefficient_fit("categorical")
  attr(fit, "stan_data")$P_cat_r[2] <- 1L

  expect_error(
    plot_coefficients(
      fit,
      type = "categorical",
      unconditional = TRUE,
      by_region = TRUE
    ),
    "not available by region"
  )
})

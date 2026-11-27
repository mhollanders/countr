test_that("continuous predictor effects preserve row and species alignment", {
  fit <- posterior::draws_rvars(
    beta = constant_rvar(array(c(1, 2, 10, 20), c(1, 2, 2)))
  )
  stan_data <- list(
    P = c(0L, 2L, 0L),
    P_cat = rep(0L, 3),
    P_ord = rep(0L, 3),
    X2 = matrix(c(1, 2, 3, 4), 2, 2)
  )
  draws <- tidyr::expand_grid(ik = 1:2, r = 1L, s = 1:2) |>
    dplyr::mutate(log_mu = 0)

  effect <- add_predictor_effects(
    draws,
    fit,
    stan_data,
    idx = 2L,
    row = "ik",
    pred = "log_mu"
  )

  expect_equal(as.numeric(posterior::draws_of(effect$betaX)), c(7, 70, 10, 100))
})

test_that("regional predictor effects join on the realised region", {
  fit <- posterior::draws_rvars(
    beta = constant_rvar(array(c(1, 2, 10, 20), c(2, 1, 2)))
  )
  stan_data <- list(
    P = c(0L, 1L, 0L),
    P_cat = rep(0L, 3),
    P_ord = rep(0L, 3),
    X2 = matrix(c(2, 3), 2, 1)
  )
  draws <- tibble::tibble(ik = 1:2, r = 1:2, s = 1:2, log_mu = 0)

  effect <- add_predictor_effects(
    draws,
    fit,
    stan_data,
    idx = 2L,
    row = "ik",
    pred = "log_mu"
  )

  expect_equal(as.numeric(posterior::draws_of(effect$betaX)), c(2, 60))
})

test_that("categorical and ordinal effects use Stan category indices", {
  fit <- posterior::draws_rvars(
    beta_cat = constant_rvar(array(c(1, 2, 10, 20), c(1, 1, 2, 2))),
    beta_ord_realised = constant_rvar(array(c(0, 3, 0, 30), c(1, 1, 2, 2)))
  )
  stan_data <- list(
    P = rep(0L, 3),
    P_cat = c(0L, 1L, 0L),
    P_ord = c(0L, 1L, 0L),
    P_r = rep(0L, 3),
    P_cat_r = rep(0L, 3),
    P_ord_r = rep(0L, 3),
    X_cat2 = matrix(1:2, 2, 1),
    X_ord2 = matrix(1:2, 2, 1)
  )
  draws <- tidyr::expand_grid(ik = 1:2, r = 1L, s = 1:2) |>
    dplyr::mutate(log_mu = 0)

  draws <- add_predictor_effects(
    draws,
    fit,
    stan_data,
    idx = 2L,
    row = "ik",
    pred = "log_mu"
  )

  expect_equal(
    as.numeric(posterior::draws_of(draws$betaX_cat)),
    c(1, 10, 2, 20)
  )
  expect_equal(as.numeric(posterior::draws_of(draws$betaX_ord)), c(0, 0, 3, 30))
  expect_equal(as.numeric(posterior::draws_of(draws$log_mu)), c(1, 10, 5, 50))
})

test_that("shared coefficients recycle across realised regions", {
  fit <- posterior::draws_rvars(
    beta = constant_rvar(array(c(1, 2, 10, 20), c(1, 2, 2)))
  )
  stan_data <- list(
    P = c(0L, 2L, 0L),
    P_cat = rep(0L, 3),
    P_ord = rep(0L, 3),
    X2 = matrix(c(1, 2, 3, 4), 2, 2)
  )
  draws <- tibble::tibble(
    ik = c(1L, 1L, 2L, 2L),
    r = c(1L, 1L, 2L, 2L),
    s = rep(1:2, 2L),
    log_mu = 0
  )

  effect <- add_predictor_effects(
    draws,
    fit,
    stan_data,
    idx = 2L,
    row = "ik",
    pred = "log_mu"
  )

  expect_equal(as.numeric(posterior::draws_of(effect$betaX)), c(7, 70, 10, 100))
})

test_that("categorical indexing handles multiple regions and predictors", {
  values <- array(seq_len(2 * 2 * 3 * 2), c(2, 2, 3, 2))
  fit <- posterior::draws_rvars(beta_cat = constant_rvar(values))
  stan_data <- list(
    P = rep(0L, 3),
    P_cat = c(0L, 2L, 0L),
    P_ord = rep(0L, 3),
    X_cat2 = matrix(c(1L, 2L, 3L, 1L, 3L, 1L, 2L, 3L), 4, 2)
  )
  rows <- tidyr::expand_grid(ik = 1:4, s = 1:2) |>
    dplyr::mutate(r = rep(c(1L, 1L, 2L, 2L), each = 2L), log_mu = 0)

  effect <- add_predictor_effects(
    rows,
    fit,
    stan_data,
    idx = 2L,
    row = "ik",
    pred = "log_mu"
  )

  expected <- vapply(
    seq_len(nrow(rows)),
    function(i) {
      sum(vapply(
        1:2,
        function(p) {
          values[rows$r[i], p, stan_data$X_cat2[rows$ik[i], p], rows$s[i]]
        },
        numeric(1)
      ))
    },
    numeric(1)
  )
  expect_equal(as.numeric(posterior::draws_of(effect$betaX_cat)), expected)
})

test_that("models without predictors return their input unchanged", {
  fit <- NULL
  stan_data <- list(P = rep(0L, 3), P_cat = rep(0L, 3), P_ord = rep(0L, 3))
  draws <- tibble::tibble(ik = 1L, r = 1L, s = 1L, log_mu = 0)

  expect_identical(
    add_predictor_effects(draws, fit, stan_data, 2L, "ik", "log_mu"),
    draws
  )
})

test_that("indices preserve requested order and validate unknown names", {
  expect_equal(indices(c("b", "a"), c("a", "b")), c(2L, 1L))
  expect_equal(indices(NULL, c("a", "b")), 1:2)
  expect_error(indices("c", c("a", "b")), "not found")
})

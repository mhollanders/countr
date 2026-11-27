# exponentiated quadratic GP kernel
gp_exp_quad_cov <- function(x, tau, ell, jitter = TRUE) {
  K <- tau^2 * exp(-0.5 * (x / ell)^2)
  if (jitter) {
    K <- K + diag(1e-9, nrow(K))
  }
  K
}

#' Predict occupancy and/or detection rates
#'
#' Predict occupancy and/or detection rates over a user-specified new dataset.
#' Dataset must include site coordinates and some predictors used in the model.
#' When `submodel = "detection"`, marginal predictions are of `psi * mu`, where
#' `psi` are predicted occupancy probabilities and `mu` are predicted detection
#' rates. When `submodel = "occupancy"`, marginal predictions of `psi` are
#' plotted. Predictions include region-level effect, fixed effect coefficients,
#' and random (GP) site effects.
#'
#' @param fit A fitted model object from [countr()].
#' @param sites A dataframe with sites to predict. Must contain
#'   columns `longitude`, `latitude`, and optionally `region` if multiple
#'   regions were included. Additional columns correspond to site-level
#'   predictors supplied to [make_data()].
#' @param submodel `character`. Submodel to produce predictions for. One of
#'   `"detection"` (default) or `"occupancy"`. See details.
#' @param full_posterior `logical`. If `TRUE` (default), makes predictions using
#'   all posterior draws, with posterior medians plotted. If `FALSE`, makes
#'   predictions using posterior medians of parameters, which is considerably
#'   faster.
#' @param plot_sites `logical`. If `TRUE`, overlays occupancy and detection
#'   rates of fitted sites using [plot_sites()]. Default: `FALSE`.
#' @param scale `logical`. If `TRUE` (default), scales supplied predictors with
#'   scaling parameters stored in `attr(attr(fit, "countr_data"), "scaling")`.
#'   If `FALSE`, no scaling of predictors is performed.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param palette `character`. Colour palette to be passed to
#'   [ggplot2::scale_fill_brewer()].Default: `"YlGn"`.
#' @param ... Additional arguments passed to [ggplot2::geom_point()] in
#'   [plot_sites()] when `plot_sites = TRUE`.
#'
#' @return A `ggplot` object with countr-specific attributes attached:
#'   \describe{
#'     \item{`plot_data`}{The tibble used to produce the plot.}
#'   }
#'
#' @seealso [countr()], [make_data()], [plot_sites()]
#' @export
#' @keywords internal
predict <- function(
  fit,
  sites = NULL,
  submodel = c("detection", "occupancy"),
  full_posterior = FALSE,
  plot_sites = FALSE,
  scale = TRUE,
  species = NULL,
  palette = "YlGn",
  ndraws = NULL,
  seed = NULL,
  ...
) {
  if (!inherits(fit, "countr_fit")) {
    cli::cli_abort(
      "{.arg fit} must be a {.cls countr_fit} object from {.fun countr}."
    )
  }
  stan_data <- attr(fit, "stan_data")
  countr_data <- attr(fit, "countr_data")
  if (!inherits(countr_data, "countr_data")) {
    cli::cli_abort(
      "{.arg data} from {.arg fit} must be a {.cls countr_data} object
      from {.fun make_data}."
    )
  }
  submodel <- match.arg(submodel, c("detection", "occupancy"))

  # species and region indices
  species_lvl <- attr(countr_data, "species")
  species_idx <- indices(species, species_lvl)
  species_lvl <- species_lvl[species_idx]
  S <- length(species_lvl)
  MS <- S > 1
  region_lvl <- attr(countr_data, "regions")

  # random seed
  if (!is.null(ndraws)) {
    if (!rlang::is_integerish(ndraws) || ndraws < 0) {
      cli::cli_abort(
        "{.arg ndraws} must be a positive integer."
      )
    } else if (is.null(seed)) {
      seed <- sample.int(.Machine$integer.max, 1)
    }
  } else {
    ndraws <- posterior::ndraws(fit$draws("psi_bar"))
  }

  # check predictors
  if (is.null(sites)) {
    cli::cli_abort(
      "{.arg sites} must be provided."
    )
  } else {
    check_missing(sites)
    check_cols_exist(sites, longitude, latitude)
    if (stan_data$R == 1) {
      sites <- dplyr::mutate(sites, region = factor(region_lvl))
    } else {
      check_cols_exist(sites, region)
      sites <- dplyr::mutate(
        sites,
        region = factor(region, levels = region_lvl)
      ) |>
        dplyr::arrange(region)
    }
    region_idx <- indices(unique(sites$region), region_lvl)
    MR <- length(region_idx) > 1
    check_mixed_predictors(sites)

    # check predictor names and levels
    P <- stan_data$P
    P_cat <- stan_data$P_cat
    P_ord <- stan_data$P_ord
    if (sum(c(P_ord, P_cat))) {
      levels <- attr(countr_data, "levels")
    }
    if (P[1]) {
      psi_beta_idx <- predictor_indices(sites, stan_data$X1, "occupancy")
    }
    if (P_ord[1] || P_cat[1]) {
      check_levels(sites, with(levels$X1, c(cat, ord)), "occupancy")
    }
    if (P_ord[1]) {
      psi_beta_ord_idx <- predictor_indices(
        sites,
        stan_data$X_ord1,
        "occupancy"
      )
    }
    if (P_cat[1]) {
      psi_beta_cat_idx <- predictor_indices(
        sites,
        stan_data$X_cat1,
        "occupancy"
      )
    }
    if (submodel == "detection") {
      if (P[2]) {
        beta_idx <- predictor_indices(sites, stan_data$X2, "detection")
      }
      if (P_ord[2] || P_cat[2]) {
        check_levels(sites, with(levels$X2, c(cat, ord)), "detection")
      }
      if (P_ord[2]) {
        beta_ord_idx <- predictor_indices(
          sites,
          stan_data$X_ord2,
          "detection"
        )
      }
      if (P_cat[2]) {
        beta_cat_idx <- predictor_indices(
          sites,
          stan_data$X_cat2,
          "detection"
        )
      }
    }

    # scale predictors
    scaling <- attr(countr_data, "scaling")
    if (scale && !is.null(scaling)) {
      scaling <- if (submodel == "detection") {
        dplyr::full_join(scaling$X1, scaling$X2) |>
          suppressMessages()
      } else {
        scaling$X1
      }

      sites <- sites |>
        dplyr::mutate(dplyr::across(
          dplyr::any_of(colnames(scaling)),
          ~ (. - scaling[[1, dplyr::cur_column()]]) /
            scaling[[2, dplyr::cur_column()]]
        ))
    }
  }

  # initialise draws
  draws <- dplyr::left_join(
    dplyr::select(sites, longitude, latitude, region),
    tidybayes::spread_rvars(
      fit,
      alpha[d, r, s],
      ndraws = ndraws,
      seed = seed
    ) |>
      dplyr::filter(s %in% species_idx) |>
      dplyr::mutate(
        region = factor(r, labels = region_lvl),
        species = factor(s, labels = species_lvl),
        alpha = if (!full_posterior) median(alpha) else alpha,
        .before = alpha
      ) |>
      tidyr::pivot_wider(names_from = d, values_from = alpha) |>
      dplyr::rename(psi_alpha = `1`, mu_alpha = `2`) |>
      dplyr::mutate(logit_psi = psi_alpha, .after = psi_alpha) |>
      dplyr::mutate(log_mu = mu_alpha, .after = mu_alpha) |>
      select(-c(r, s)),
    relationship = "many-to-many",
    by = "region"
  )
  # if (stan_data$dyn) {
  #   draws <- dplyr::cross_join(
  #     draws,
  #     tidybayes::spread_rvars(fit, alpha_bar[d], ndraws = ndraws, seed = seed) |>
  #       dplyr::filter(d == 1) |>
  #       dplyr::select(-d)
  #   ) |>
  #     dplyr::mutate(logit_psi = logit_psi + alpha_bar) |>
  #     dplyr::relocate(alpha_bar, .before = psi_alpha)
  # }
  if (submodel == "occupancy") {
    draws <- dplyr::select(draws, -dplyr::contains("mu"))
  } else if (stan_data$OD == 3) {
    draws <- dplyr::left_join(
      draws,
      tidybayes::spread_rvars(fit, theta[s], ndraws = ndraws, seed = seed) |>
        dplyr::mutate(species = factor(s, labels = species_lvl)) |>
        dplyr::select(-s),
      by = "species"
    ) |>
      dplyr::relocate(theta, .after = log_mu)
  }

  # occupancy linear predictor
  if (P[1]) {
    # coefficients (potentially subsampled or summarised)
    psi_beta <- as_draws_rvars(fit$draws("psi_beta"))$psi_beta[,
      psi_beta_idx$idx,
      species_idx
    ]
    if (!full_posterior) {
      psi_beta <- median(psi_beta)
    } else if (!is.null(ndraws)) {
      psi_beta <- tidybayes:::sample_draws_from_rvars_(
        psi_beta,
        ndraws = ndraws,
        seed = seed
      )$x
    }

    # linear predictor
    betaX <- sites |>
      tidyr::nest(.by = region) |>
      dplyr::mutate(
        betaX = purrr::map2(
          data,
          region,
          ~ {
            X <- dplyr::select(.x, dplyr::any_of(psi_beta_idx$names)) |>
              as.matrix()
            betaX <- X %*% psi_beta[as.integer(.y), , , drop = TRUE]
            tibble::as_tibble(betaX) |>
              purrr::set_names(species_lvl)
          }
        )
      ) |>
      tidyr::unnest(c(data, betaX)) |>
      tidyr::pivot_longer(
        dplyr::any_of(species_lvl),
        names_to = "species",
        values_to = "psi_betaX"
      ) |>
      dplyr::select(region, longitude, latitude, species, psi_betaX)

    draws <- dplyr::left_join(
      draws,
      betaX,
      by = c("longitude", "latitude", "region", "species")
    ) |>
      dplyr::relocate(psi_betaX, .before = logit_psi) |>
      dplyr::mutate(logit_psi = logit_psi + psi_betaX)
  }

  if (P_ord[1]) {
    # coefficients (potentially subsampled or summarised)
    # psi_beta <- as_draws_rvars(fit$draws(
    #   "psi_beta_ord_realised"
    # ))$psi_beta_ord_realised[, psi_beta_ord_idx$idx, , species_idx]
    #
    # if (!full_posterior) {
    #   psi_beta <- median(psi_beta)
    # } else if (!is.null(ndraws)) {
    #   psi_beta <- tidybayes:::sample_draws_from_rvars_(
    #     psi_beta,
    #     ndraws = ndraws,
    #     seed = seed
    #   )$x
    # }
    #
    # X <- sites |>
    #   dplyr::select(where(is.ordered)) |>
    #   dplyr::mutate(dplyr::across(dplyr::where(is.ordered), as.integer)) |>
    #   as.matrix()
    # I <- nrow(X)
    # P <- ncol(X)
    #
    # idx <- cbind(
    #   r = rep(as.integer(sites$region), times = P),
    #   p = rep(seq_len(P), each = I),
    #   o = c(X),
    #   s = species_idx
    # )

    psi_beta <- tidybayes::spread_rvars(
      fit,
      psi_beta_ord_realised[r, p, o, s],
      ndraws = ndraws,
      seed = seed
    ) |>
      dplyr::filter(p %in% psi_beta_ord_idx$idx, s %in% species_idx)
    if (!full_posterior) {
      psi_beta <- dplyr::mutate(
        psi_beta,
        psi_beta_ord_realised = median(psi_beta_ord_realised)
      )
    }

    betaX_ord <- dplyr::left_join(
      sites |>
        dplyr::select(region, dplyr::where(is.ordered)) |>
        dplyr::mutate(
          dplyr::across(dplyr::where(is.ordered), as.integer),
          i = dplyr::row_number()
        ) |>
        tidyr::pivot_longer(-c(region, i), names_to = "p", values_to = "o") |>
        dplyr::mutate(
          p = factor(p, levels = psi_beta_ord_idx$names) |> as.integer()
        ),
      psi_beta |>
        dplyr::mutate(
          region = factor(r, labels = region_lvl),
          species = factor(s, labels = species_lvl)
        ) |>
        dplyr::select(-c(r, s)),
      by = c("region", "p", "o")
    ) |>
      dplyr::summarise(
        psi_betaX_ord = if (full_posterior) {
          posterior::rvar_sum(psi_beta_ord_realised)
        } else {
          sum(psi_beta_ord_realised)
        },
        .by = c(i, species)
      )

    draws <- dplyr::mutate(
      draws,
      psi_betaX_ord = betaX_ord$psi_betaX_ord,
      logit_psi = logit_psi + psi_betaX_ord,
      .before = logit_psi
    )
  }

  # random site effects
  if (stan_data$random[4]) {
    if (stan_data$kernel[4]) {
      # GP parameters
      params <- fit$draws(c(
        c("psi_iota_bar_t", "psi_iota_ell", "psi_iota_bar"),
        if (MS) c("psi_iota_s_t", "psi_iota_O_L", "psi_iota_s")
      )) |>
        posterior::as_draws_rvars()
      if (!full_posterior) {
        params <- purrr::map(params, median)
      } else if (!is.null(ndraws)) {
        params <- tidybayes:::sample_draws_from_rvars_(
          params,
          ndraws = ndraws,
          seed = seed
        )
      }
      if (MS) {
        params$psi_iota_s_t <- params$psi_iota_s_t[species_idx]
        params$psi_iota_O_U <- t(params$psi_iota_O_L[species_idx, species_idx])
        params$psi_iota_s <- params$psi_iota_s[, species_idx]
      }

      psi_iota <- sites |>
        tidyr::nest(.by = region) |>
        dplyr::mutate(
          gp = purrr::map2(
            data,
            region,
            ~ {
              # get sites
              r <- as.integer(.y)
              idx <- which(stan_data$region == r)
              psi_iota_bar <- params$psi_iota_bar[idx]
              if (MS) {
                psi_iota_s <- params$psi_iota_s[idx, ]
              }
              XY <- stan_data$XY[idx, ]
              XY2 <- .x |>
                coords_to_utm(
                  longitude,
                  latitude,
                  utm_crs = attr(countr_data, "utm_crs")
                ) |>
                dplyr::select(X, Y) |>
                as.matrix()
              I <- nrow(XY2)

              # covariance matrices
              K <- gp_exp_quad_cov(
                raster::pointDistance(XY, lonlat = FALSE),
                1,
                params$psi_iota_ell
              )
              K2 <- gp_exp_quad_cov(
                raster::pointDistance(XY2, lonlat = FALSE),
                1,
                params$psi_iota_ell
              )
              K3 <- gp_exp_quad_cov(
                raster::pointDistance(XY, XY2, lonlat = FALSE),
                1,
                params$psi_iota_ell,
                jitter = FALSE
              )
              L <- t(chol(K))

              # conditioning
              psi_iota <- if (full_posterior) {
                L_draws <- posterior::draws_of(L)
                psi_iota_bar_draws <- posterior::draws_of(psi_iota_bar)
                K3_draws <- posterior::draws_of(K3)

                w <- purrr::map(
                  1:ndraws,
                  ~ forwardsolve(L_draws[., , ], psi_iota_bar_draws[., ])
                ) |>
                  abind::abind(along = 0) |>
                  posterior::rvar()
                v <- purrr::map(
                  1:ndraws,
                  ~ forwardsolve(L_draws[., , ], K3_draws[., , ])
                ) |>
                  abind::abind(along = 0) |>
                  posterior::rvar()

                mu <- t(v) %*% w
                K4 <- K2 - t(v) %*% v
                L4 <- t(chol(K4 + diag(1e-9, I)))

                psi_iota_bar <- mu +
                  L4 %*%
                    posterior::rvar_rng(
                      rnorm,
                      n = I,
                      mean = 0,
                      sd = params$psi_iota_bar_t
                    )
                if (MS) {
                  psi_iota_s_draws <- posterior::draws_of(psi_iota_s)
                  w <- purrr::map(
                    1:ndraws,
                    ~ forwardsolve(L_draws[., , ], psi_iota_s_draws[., ])
                  ) |>
                    abind::abind(along = 0) |>
                    posterior::rvar()

                  mu <- t(v) %*% w
                  # iota_s <- mu + L4 %*%
                } else {
                  psi_iota_bar
                }
              } else {
                w <- forwardsolve(L, psi_iota_bar)
                v_t <- t(forwardsolve(L, K3))
                psi_iota_bar <- v_t %*% w
                if (MS) {
                  w <- forwardsolve(L, psi_iota_s)
                  psi_iota_s <- v_t %*%
                    w %*%
                    diag(params$psi_iota_s_t) %*%
                    params$psi_iota_O_U
                } else {
                  psi_iota_bar
                }
              }

              tibble::as_tibble(psi_iota) |>
                purrr::set_names(species_lvl)
            }
          )
        ) |>
        tidyr::unnest(c(data, gp)) |>
        tidyr::pivot_longer(
          dplyr::any_of(species_lvl),
          names_to = "species",
          values_to = "psi_iota"
        ) |>
        dplyr::select(region, longitude, latitude, species, psi_iota)

      draws <- dplyr::left_join(
        draws,
        psi_iota,
        by = c("longitude", "latitude", "region", "species")
      ) |>
        dplyr::relocate(psi_iota, .before = logit_psi) |>
        dplyr::mutate(logit_psi = logit_psi + psi_iota)
    } else {
      draws <- dplyr::mutate(
        draws,
        iota = if (full_posterior) {
          posterior::rvar_rng(
            rnorm,
            n = nrow(sites),
            mean = 0,
            sd = tidybayes::spread_rvars(
              fit,
              iota_bar_t[d],
              ndraws = ndraws,
              seed = seed
            ) |>
              dplyr::pull(iota_bar_t)
          )
        } else {
          0
        }
      )
    }
  }

  # detection linear predictor
  if (submodel == "detection") {
    if (P[2]) {
      # predictors
      X2_preds <- dimnames(stan_data$X2)[[3]]
      detection_predictors <- dplyr::select(
        sites,
        region,
        dplyr::any_of(X2_preds)
      )
      idx <- match(names(detection_predictors[, -1]), X2_preds)

      # coefficients
      beta <- as_draws_rvars(fit$draws("beta"))$beta[,
        beta_idx$idx,
        species_idx
      ]
      if (!full_posterior) {
        beta <- median(beta)
      } else if (!is.null(ndraws)) {
        beta <- tidybayes:::sample_draws_from_rvars_(
          beta,
          ndraws = ndraws,
          seed = seed
        )$x
      }

      gamma
      gamma
      X_ord <- matrix(sample(c(1L, 2L, 3L), 30, replace = T), 10, 3)
      X_ord

      gamma[,, 1, drop = TRUE][X_ord]

      # linear predictor
      betaX <- sites |>
        tidyr::nest(.by = region) |>
        dplyr::mutate(
          betaX = purrr::map2(
            data,
            region,
            ~ {
              X <- dplyr::select(.x, dplyr::any_of(beta_idx$names)) |>
                as.matrix()
              betaX <- X %*% beta[as.integer(.y), , , drop = TRUE]
              tibble::as_tibble(betaX) |>
                purrr::set_names(species_lvl)
            }
          )
        ) |>
        tidyr::unnest(c(data, betaX)) |>
        tidyr::pivot_longer(
          dplyr::any_of(species_lvl),
          names_to = "species",
          values_to = "betaX"
        ) |>
        dplyr::select(region, longitude, latitude, species, betaX)

      # join
      draws <- dplyr::left_join(
        draws,
        betaX,
        by = c("longitude", "latitude", "region", "species")
      ) |>
        dplyr::relocate(betaX, .before = log_mu) |>
        dplyr::mutate(log_mu = log_mu + betaX)
    }

    if (stan_data$random[1]) {
      if (stan_data$kernel[1]) {
        # GP parameters
        params <- fit$draws(c(
          c("iota_bar_t", "iota_ell", "iota_bar"),
          if (MS) c("iota_s_t", "iota_O_L", "iota_s")
        )) |>
          posterior::as_draws_rvars()
        if (!full_posterior) {
          params <- purrr::map(params, median)
        } else if (!is.null(ndraws)) {
          params <- tidybayes:::sample_draws_from_rvars_(
            params,
            ndraws = ndraws,
            seed = seed
          )
        }
        if (MS) {
          params$iota_s_t <- params$iota_s_t[species_idx]
          params$iota_O_U <- t(params$iota_O_L[species_idx, species_idx])
          params$iota_s <- params$iota_s[, species_idx]
        }

        iota <- sites |>
          tidyr::nest(.by = region) |>
          dplyr::mutate(
            gp = purrr::map2(
              data,
              region,
              ~ {
                # get sites
                r <- as.integer(.y)
                idx <- which(stan_data$region == r)
                iota_bar <- params$iota_bar[idx]
                if (MS) {
                  iota_s <- params$iota_s[idx, ]
                }
                XY <- stan_data$XY[idx, ]
                XY2 <- .x |>
                  coords_to_utm(
                    longitude,
                    latitude,
                    utm_crs = attr(countr_data, "utm_crs")
                  ) |>
                  dplyr::select(X, Y) |>
                  as.matrix()
                I <- nrow(XY2)

                # covariance matrices
                K <- gp_exp_quad_cov(
                  raster::pointDistance(XY, lonlat = FALSE),
                  1,
                  params$iota_ell
                )
                K2 <- gp_exp_quad_cov(
                  raster::pointDistance(XY2, lonlat = FALSE),
                  1,
                  params$iota_ell
                )
                K3 <- gp_exp_quad_cov(
                  raster::pointDistance(XY, XY2, lonlat = FALSE),
                  1,
                  params$iota_ell,
                  jitter = FALSE
                )
                L <- t(chol(K))

                # conditioning
                iota <- if (full_posterior) {
                  L_draws <- posterior::draws_of(L)
                  iota_bar_draws <- posterior::draws_of(iota_bar)
                  K3_draws <- posterior::draws_of(K3)

                  w <- purrr::map(
                    1:ndraws,
                    ~ forwardsolve(L_draws[., , ], iota_bar_draws[., ])
                  ) |>
                    abind::abind(along = 0) |>
                    posterior::rvar()
                  v <- purrr::map(
                    1:ndraws,
                    ~ forwardsolve(L_draws[., , ], K3_draws[., , ])
                  ) |>
                    abind::abind(along = 0) |>
                    posterior::rvar()

                  mu <- t(v) %*% w
                  K4 <- K2 - t(v) %*% v
                  L4 <- t(chol(K4 + diag(1e-9, I)))

                  iota_bar <- mu +
                    L4 %*%
                      posterior::rvar_rng(
                        rnorm,
                        n = I,
                        mean = 0,
                        sd = params$iota_bar_t
                      )
                  if (MS) {
                    iota_s_draws <- posterior::draws_of(iota_s)
                    w <- purrr::map(
                      1:ndraws,
                      ~ forwardsolve(L_draws[., , ], iota_s_draws[., ])
                    ) |>
                      abind::abind(along = 0) |>
                      posterior::rvar()

                    mu <- t(v) %*% w
                    # iota_s <- mu + L4 %*%
                  } else {
                    iota_bar
                  }
                } else {
                  w <- forwardsolve(L, iota_bar)
                  v_t <- t(forwardsolve(L, K3))
                  iota_bar <- v_t %*% w
                  if (MS) {
                    w <- forwardsolve(L, iota_s)
                    iota_s <- v_t %*%
                      w %*%
                      diag(params$iota_s_t) %*%
                      params$iota_O_U
                  } else {
                    iota_bar
                  }
                }

                tibble::as_tibble(iota) |>
                  purrr::set_names(species_lvl)
              }
            )
          ) |>
          tidyr::unnest(c(data, gp)) |>
          tidyr::pivot_longer(
            dplyr::any_of(species_lvl),
            names_to = "species",
            values_to = "iota"
          ) |>
          dplyr::select(region, longitude, latitude, species, iota)

        draws <- dplyr::left_join(
          draws,
          iota,
          by = c("longitude", "latitude", "region", "species")
        ) |>
          dplyr::relocate(iota, .before = log_mu) |>
          dplyr::mutate(log_mu = log_mu + iota)
      } else {
        draws <- dplyr::mutate(
          draws,
          iota = if (full_posterior) {
            posterior::rvar_rng(
              rnorm,
              n = nrow(sites),
              mean = 0,
              sd = tidybayes::spread_rvars(
                fit,
                iota_bar_t[d],
                ndraws = ndraws,
                seed = seed
              ) |>
                dplyr::pull(iota_bar_t)
            )
          } else {
            0
          }
        )
      }
    }
  }

  # transform
  draws <- draws |>
    dplyr::mutate(psi = inv_logit(logit_psi), .after = logit_psi)
  if (submodel == "detection") {
    draws <- dplyr::mutate(
      draws,
      mu = if (stan_data$OD == 3) exp(log_mu - log(1 - theta)) else exp(log_mu),
      .after = log_mu
    )
  }
  if (full_posterior) {
    draws <- dplyr::mutate(
      draws,
      z = posterior::rvar_rng(rbinom, n = dplyr::n(), size = 1, prob = psi),
      .after = psi
    )
  }

  # plot labels
  mu_lab <- paste0(
    "Detection rate\nper ",
    attr(countr_data, "survey_length"),
    "-day survey"
  )

  # plot
  p <- ggplot2::ggplot(draws) +
    ggplot2::aes(x = longitude, y = latitude) +
    ggplot2::geom_tile(ggplot2::aes(
      fill = if (full_posterior) {
        if (submodel == "occupancy") median(psi) else median(psi * mu)
      } else {
        if (submodel == "occupancy") psi else psi * mu
      }
    )) +
    ggplot2::coord_quickmap() +
    ggplot2::scale_fill_distiller(
      palette = "YlGn",
      direction = 1,
      transform = if (submodel == "detection") {
        scales::asinh_trans()
      } else {
        "identity"
      }
    ) +
    ggplot2::labs(
      x = "Longitude",
      y = "Latitude",
      fill = if (submodel == "occupancy") "Occupancy Probability" else mu_lab
    )
  attr(p, "plot_data") <- draws

  # add fitted sites
  if (plot_sites) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(
          colour = occupied,
          shape = occupied,
          size = dplyr::if_else(occupied == TRUE, median(pred), 0)
        ),
        data = dplyr::left_join(
          attr(
            plot_sites(fit, regions = region_lvl[region_idx]),
            "plot_data"
          ),
          attr(countr_data, "deployments") |>
            dplyr::select(locationID, longitude, latitude),
          by = c("site" = "locationID")
        ),
        ...
      ) +
      ggplot2::scale_colour_manual(values = c("#333333", "red4")) +
      ggplot2::scale_shape_manual(values = c(16, 4)) +
      ggplot2::labs(colour = "Occupied", shape = "Occupied", size = mu_lab)
  }

  # return
  if (MS || MR) {
    p + facet_wrap(~ if (MS) species else region, scales = "free")
  } else {
    p
  }
}

predictor_indices <- function(sites, X, submodel) {
  obs <- dimnames(X)[[3]]
  supplied <- dplyr::select(sites, region, dplyr::any_of(obs))
  missing <- setdiff(obs, colnames(supplied))
  if (length(missing)) {
    cli::cli_warn(
      "The following {submodel} predictors are missing: {.val {missing}}. Beware
      the predictions do not correspond to the fitted model."
    )
  }
  dplyr::select(supplied, -region)
  list(idx = match(names(dplyr::select(supplied, -region)), obs), names = obs)
}

check_levels <- function(sites, levels, submodel = "occupancy") {
  for (p in names(levels)) {
    lvls <- levels(sites[[p]])
    unseen <- setdiff(lvls, levels[[p]])
    if (length(unseen)) {
      cli::cli_abort(
        "Predictor {p} has new levels in the prediction data: {.val {unseen}}.
        Ensure only levels in the fitted model are included."
      )
    }
  }
}

match_predictors <- function(sites, X, label = "predictors") {
  obs <- dimnames(X)[[3]]
  supplied <- dplyr::select(sites, region, dplyr::any_of(obs))
  missing <- setdiff(obs, colnames(supplied))
  if (length(missing)) {
    cli::cli_warn(
      "The following {label} are missing: {.val {missing}}. Beware the
      predictions do not correspond to the fitted model."
    )
  }
  idx <- match(names(dplyr::select(supplied, -region)), obs)
  list(data = supplied, idx = idx, missing = missing)
}

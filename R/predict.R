gp_correlation <- function(distance, ell, kernel = 1L) {
  if (!is.numeric(ell) || length(ell) != 1L || !is.finite(ell) || ell <= 0) {
    cli::cli_abort("The GP length scale must be a positive finite number.")
  }
  z <- distance / ell
  switch(
    as.character(kernel),
    `1` = exp(-0.5 * z^2),
    `2` = (1 + sqrt(3) * z) * exp(-sqrt(3) * z),
    `3` = (1 + sqrt(5) * z + 5 * z^2 / 3) * exp(-sqrt(5) * z),
    cli::cli_abort("Unknown GP kernel code {.val {kernel}}.")
  )
}

gp_distance <- function(x, y = x) {
  sqrt(outer(x[, 1L], y[, 1L], `-`)^2 + outer(x[, 2L], y[, 2L], `-`)^2)
}

gp_constrained_covariance <- function(X, Xnew, ell, kernel) {
  C <- gp_correlation(gp_distance(X), ell, kernel)
  C12 <- gp_correlation(gp_distance(X, Xnew), ell, kernel)
  C22 <- gp_correlation(gp_distance(Xnew), ell, kernel)
  one <- rep(1, nrow(X))
  denom <- drop(crossprod(one, C %*% one))
  A <- diag(nrow(X)) - tcrossprod(C %*% one, one) / denom
  list(fitted = A %*% C %*% t(A), cross = A %*% C12, new = C22)
}

gp_condition <- function(fitted, X, Xnew, ell, kernel, sample = FALSE) {
  covariance <- gp_constrained_covariance(X, Xnew, ell, kernel)
  if (nrow(X) == 1L) {
    mean <- rep(0, nrow(Xnew))
    conditional <- covariance$new
  } else {
    eig <- eigen(
      (covariance$fitted + t(covariance$fitted)) / 2,
      symmetric = TRUE
    )
    keep <- eig$values > max(eig$values) * 1e-10
    inverse <- eig$vectors[, keep, drop = FALSE] %*%
      (t(eig$vectors[, keep, drop = FALSE]) / eig$values[keep])
    mean <- drop(t(covariance$cross) %*% inverse %*% fitted)
    conditional <- covariance$new -
      t(covariance$cross) %*% inverse %*% covariance$cross
  }
  conditional <- (conditional + t(conditional)) / 2
  if (!sample) {
    return(mean)
  }
  eig <- eigen(conditional, symmetric = TRUE)
  tolerance <- max(1, max(abs(eig$values))) * 1e-8
  if (min(eig$values) < -tolerance) {
    cli::cli_abort(
      "The conditional GP covariance is not positive semidefinite."
    )
  }
  root <- eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), nrow(eig$vectors))
  drop(mean + root %*% stats::rnorm(nrow(Xnew)))
}

predict_validate_sites <- function(sites, stan_data, countr_data) {
  if (is.null(sites) || !is.data.frame(sites)) {
    cli::cli_abort("{.arg sites} must be a data frame.")
  }
  check_cols_exist(sites, longitude, latitude)
  if (!nrow(sites)) {
    cli::cli_abort("{.arg sites} must contain at least one row.")
  }
  if (anyNA(sites)) {
    cli::cli_abort("{.arg sites} must not contain missing values.")
  }
  if (!is.numeric(sites$longitude) || !is.numeric(sites$latitude)) {
    cli::cli_abort("{.arg longitude} and {.arg latitude} must be numeric.")
  }
  regions <- attr(countr_data, "regions", exact = TRUE)
  sites$.source_row <- seq_len(nrow(sites))
  if (stan_data$R == 1L) {
    sites$region <- factor(regions[1L], levels = regions)
  } else {
    check_cols_exist(sites, region)
    unknown <- setdiff(unique(as.character(sites$region)), regions)
    if (length(unknown)) {
      cli::cli_abort("Unknown region{?s}: {.val {unknown}}.")
    }
    sites$region <- factor(sites$region, levels = regions)
  }
  sites
}

predict_matrix_names <- function(x) {
  nms <- colnames(x)
  if (is.null(nms) && length(dim(x)) >= 3L) {
    nms <- dimnames(x)[[3L]]
  }
  nms %||% character()
}

predict_encode <- function(sites, stan_data, countr_data, idx, label, scale) {
  all_levels <- attr(countr_data, "levels", exact = TRUE) %||% list()
  level_info <- all_levels[[paste0("X", idx)]] %||%
    list(cat = list(), ord = list())
  all_scaling <- attr(countr_data, "scaling", exact = TRUE) %||% list()
  scaling <- all_scaling[[paste0("X", idx)]] %||% list()
  types <- list(
    continuous = list(key = "X", levels = NULL),
    categorical = list(key = "X_cat", levels = level_info$cat %||% list()),
    ordinal = list(key = "X_ord", levels = level_info$ord %||% list())
  )
  result <- list()
  missing <- character()
  for (type in names(types)) {
    key <- paste0(types[[type]]$key, idx)
    fitted_names <- predict_matrix_names(stan_data[[key]])
    supplied <- intersect(fitted_names, names(sites))
    missing <- c(missing, setdiff(fitted_names, supplied))
    X <- matrix(
      if (type == "continuous") 0 else 1L,
      nrow(sites),
      length(supplied)
    )
    colnames(X) <- supplied
    for (j in seq_along(supplied)) {
      name <- supplied[j]
      value <- sites[[name]]
      if (type == "continuous") {
        if (!is.numeric(value)) {
          cli::cli_abort(
            "Continuous predictor {.field {name}} must be numeric."
          )
        }
        if (scale && !is.null(scaling[[name]])) {
          value <- (value - scaling[[name]][[1L]]) / scaling[[name]][[2L]]
        }
        X[, j] <- value
      } else {
        if (type == "ordinal" && !is.ordered(value)) {
          cli::cli_abort(
            "Ordinal predictor {.field {name}} must be an ordered factor."
          )
        }
        if (type == "categorical" && (!is.factor(value) || is.ordered(value))) {
          cli::cli_abort(
            "Categorical predictor {.field {name}} must be an unordered factor."
          )
        }
        expected <- types[[type]]$levels[[name]]
        unseen <- setdiff(unique(as.character(value)), expected)
        if (length(unseen)) {
          cli::cli_abort(
            "Predictor {.field {name}} has unseen level{?s}: {.val {unseen}}."
          )
        }
        X[, j] <- match(as.character(value), expected)
      }
    }
    result[[type]] <- list(
      X = X,
      index = match(supplied, fitted_names),
      supplied = supplied
    )
  }
  if (length(missing)) {
    cli::cli_warn(
      "The following fitted {label} predictor{?s} {?is/are} absent and will contribute zero: {.val {unique(missing)}}."
    )
  }
  result
}

predict_effects <- function(rows, encoded, draws, prefix) {
  specs <- list(
    continuous = list(coef = prefix, name = paste0(prefix, "X")),
    categorical = list(
      coef = paste0(prefix, "_cat"),
      name = paste0(prefix, "X_cat")
    ),
    ordinal = list(
      coef = paste0(prefix, "_ord_realised"),
      name = paste0(prefix, "X_ord")
    )
  )
  for (type in names(specs)) {
    enc <- encoded[[type]]
    if (!length(enc$supplied)) {
      next
    }
    coefficient <- draws[[specs[[type]]$coef]]
    if (is.null(coefficient)) {
      next
    }
    coefficient <- coefficient[, enc$index, , drop = FALSE]
    if (type == "continuous") {
      rows[[specs[[type]]$name]] <- continuous_predictor_effect(
        rows,
        enc$X[rows$.row, , drop = FALSE],
        coefficient
      )
    } else {
      effect <- posterior::rvar(array(
        0,
        c(posterior::ndraws(coefficient), nrow(rows))
      ))
      for (i in seq_len(nrow(rows))) {
        rr <- if (dim(coefficient)[1L] == 1L) 1L else rows$r[i]
        effect[i] <- Reduce(
          `+`,
          lapply(seq_len(ncol(enc$X)), function(p) {
            coefficient[rr, p, enc$X[rows$.row[i], p], rows$s[i]]
          })
        )
      }
      rows[[specs[[type]]$name]] <- effect
    }
  }
  rows
}

predict_median_draws <- function(draws) {
  purrr::map(draws, function(x) {
    posterior::rvar(array(stats::median(x), c(1L, dim(x))))
  })
}

predict_site_gp <- function(
  rows,
  selected_draws,
  stan_data,
  countr_data,
  slot,
  variable,
  ell_variable,
  uncertainty
) {
  if (!stan_data$random[slot]) {
    return(NULL)
  }
  if (!stan_data$kernel[slot]) {
    cli::cli_warn(
      "Non-GP site effects cannot be extended exactly to new sites; using zero."
    )
    return(rep(0, nrow(rows)))
  }
  fitted <- selected_draws[[variable]]
  ell <- selected_draws[[ell_variable]]
  if (is.null(fitted) || is.null(ell)) {
    cli::cli_abort(
      "The fit does not contain the generated GP quantities needed for prediction."
    )
  }
  XYnew <- coords_to_utm(
    dplyr::distinct(rows, .row, longitude, latitude),
    longitude,
    latitude,
    utm_crs = attr(countr_data, "utm_crs", exact = TRUE)
  ) |>
    dplyr::arrange(.row) |>
    dplyr::select(X, Y) |>
    as.matrix()
  n_draws <- if (uncertainty == "none") 1L else posterior::ndraws(fitted)
  output <- matrix(0, n_draws, nrow(rows))
  fitted_values <- posterior::draws_of(fitted)
  ell_values <- posterior::draws_of(ell)
  if (uncertainty != "full") {
    fitted_values <- array(stats::median(fitted), dim = c(1L, dim(fitted)))
    ell_values <- array(stats::median(ell), dim = c(1L, dim(ell)))
  }
  kernel <- stan_data$kernel[slot]
  for (d in seq_len(n_draws)) {
    gp_d <- if (uncertainty == "full") d else 1L
    ell_d <- as.numeric(ell_values[gp_d, 1L])
    for (r in unique(rows$r)) {
      fitted_idx <- which(stan_data$region == r)
      new_idx <- which(rows$r == r)
      new_sites <- unique(rows$.row[new_idx])
      for (s in unique(rows$s[new_idx])) {
        values <- fitted_values[gp_d, fitted_idx, s]
        prediction <- gp_condition(
          values,
          stan_data$XY[fitted_idx, , drop = FALSE],
          XYnew[new_sites, , drop = FALSE],
          ell_d,
          kernel,
          sample = uncertainty != "none"
        )
        target <- new_idx[rows$s[new_idx] == s]
        output[d, target] <- prediction[match(rows$.row[target], new_sites)]
      }
    }
  }
  if (uncertainty == "none") drop(output) else posterior::rvar(output)
}

#' Spatial site-level predictions
#'
#' Predict occupancy probability or occupancy-marginalized expected detection
#' count/rate (`psi * mu`) at new sites. The interface includes occupancy-site
#' and detection-site predictors and site Gaussian processes only. Survey-level
#' predictors, dates, offsets, exposures, seasonal/survey effects, and OLRE are
#' intentionally excluded.
#'
#' @param fit A fitted model object from [countr()].
#' @param sites A data frame containing `longitude`, `latitude`, `region` for
#'   multi-region fits, and any available fitted site-level predictors.
#' @param submodel `character` `"detection"` (default) or `"occupancy"`.
#' @param uncertainty `"full"` uses (potentially thinned) posterior draws of all
#'   parameters and samples the conditional GP; `"predictors"` uses posterior
#'   medians for GP parameters only; and `"none"` uses posterior medians for all
#'   parameters.
#' @param plot_sites Overlay summaries for fitted sites from [plot_sites()].
#' @param scale Scale supplied continuous predictors using the fitted scaling.
#' @param species Species to predict. Default: `NULL`, which includes all
#'   species.
#' @param palette Brewer palette passed to [ggplot2::scale_colour_distiller()].
#'   Default: `"YlGn"`.
#' @param ndraws Positive number of aligned draws for posterior uncertainty modes.
#' @param seed Seed used for draw selection and conditional-GP simulation.
#' @param ... Arguments passed to the fitted-site [ggplot2::geom_point()] layer
#'   when `plot_sites = TRUE`. Supplying `size` replaces the default mapping of
#'   point size to fitted detection rate.
#'
#' @details Missing fitted predictors produce a warning and contribute zero.
#' GP predictions condition on the realised, within-region sum-to-zero site
#' effects generated by Stan. For one-site fitted regions this implies a fitted
#' effect of zero and an unconditional new-site process.
#'
#' @return A `ggplot` whose `data` contains additive components and transformed
#' predictions. The legacy `plot_data` attribute contains the same data.
#' @seealso [countr()], [make_data()], [plot_sites()]
# #' @export
predict <- function(
  fit,
  sites = NULL,
  submodel = c("detection", "occupancy"),
  uncertainty = c("full", "predictors", "none"),
  plot_sites = FALSE,
  scale = TRUE,
  species = NULL,
  palette = "YlGn",
  ndraws = NULL,
  seed = NULL,
  ...
) {
  submodel <- match.arg(submodel)
  uncertainty <- match.arg(uncertainty)
  context <- linpred_context(fit, submodel, ndraws, seed)
  stan_data <- context$stan_data
  countr_data <- context$countr_data
  sites <- predict_validate_sites(sites, stan_data, countr_data)

  species_levels <- attr(countr_data, "species", exact = TRUE)
  species_index <- indices(species, species_levels)
  species_selected <- species_levels[species_index]
  rows <- tidyr::crossing(.row = seq_len(nrow(sites)), s = species_index) |>
    dplyr::left_join(
      dplyr::transmute(
        sites,
        .row = .source_row,
        r = as.integer(region),
        region,
        longitude,
        latitude
      ),
      by = ".row"
    ) |>
    dplyr::mutate(
      species = factor(species_levels[s], levels = species_selected)
    ) |>
    dplyr::arrange(.row, match(s, species_index))

  variables <- unique(c(
    "alpha",
    linpred_coefficients(stan_data, 1L),
    if (submodel == "detection") linpred_coefficients(stan_data, 2L),
    if (stan_data$random[1] && stan_data$kernel[1]) {
      c("psi_iota", "psi_iota_ell")
    },
    if (submodel == "detection" && stan_data$random[3] && stan_data$kernel[3]) {
      c("iota", "iota_ell")
    }
  ))
  draws <- linpred_draws(fit, variables, context$ndraws, context$seed)
  predictor_draws <- if (uncertainty == "none") {
    predict_median_draws(draws)
  } else {
    draws
  }

  alpha <- predictor_draws$alpha
  alpha_region <- if (dim(alpha)[2L] == 1L) rep(1L, nrow(rows)) else rows$r
  rows$alpha <- alpha[cbind(1L, alpha_region, rows$s)]
  rows$logit_psi <- rows$alpha
  occupancy <- predict_encode(
    sites,
    stan_data,
    countr_data,
    1L,
    "occupancy",
    scale
  )
  rows <- predict_effects(rows, occupancy, predictor_draws, "psi_beta")
  occupancy_names <- intersect(
    c("psi_betaX", "psi_betaX_cat", "psi_betaX_ord"),
    names(rows)
  )
  if (length(occupancy_names)) {
    rows$logit_psi <- rows$logit_psi + Reduce(`+`, rows[occupancy_names])
  }

  psi_iota <- predict_site_gp(
    rows,
    draws,
    stan_data,
    countr_data,
    1L,
    "psi_iota",
    "psi_iota_ell",
    uncertainty
  )
  if (!is.null(psi_iota)) {
    rows$psi_iota <- psi_iota
    rows$logit_psi <- rows$logit_psi + psi_iota
  }
  if (submodel == "detection") {
    rows$alpha <- alpha[cbind(2L, alpha_region, rows$s)]
    rows$log_mu <- rows$alpha
    detection <- predict_encode(
      sites,
      stan_data,
      countr_data,
      2L,
      "detection-site",
      scale
    )
    rows <- predict_effects(rows, detection, predictor_draws, "beta")
    detection_names <- intersect(
      c("betaX", "betaX_cat", "betaX_ord"),
      names(rows)
    )
    if (length(detection_names)) {
      rows$log_mu <- rows$log_mu + Reduce(`+`, rows[detection_names])
    }
    iota <- predict_site_gp(
      rows,
      draws,
      stan_data,
      countr_data,
      3L,
      "iota",
      "iota_ell",
      uncertainty
    )
    if (!is.null(iota)) {
      rows$iota <- iota
      rows$log_mu <- rows$log_mu + iota
    }
  }

  rows <- dplyr::select(rows, -.row, -r, -s)
  components <- if (submodel == "occupancy") {
    c("alpha", occupancy_names, "psi_iota")
  } else {
    c("alpha", detection_names, "iota")
  }
  prediction <- if (submodel == "occupancy") "logit_psi" else "log_mu"
  rows <- dplyr::relocate(
    rows,
    dplyr::any_of(components),
    .before = dplyr::all_of(prediction)
  )
  detection_label <- paste0(
    "Occupancy-marginalized\nexpected count per ",
    attr(countr_data, "survey_length", exact = TRUE) %||% 1,
    "-day survey"
  )
  plot_prediction <- if (submodel == "occupancy") {
    inv_logit(rows$logit_psi)
  } else {
    inv_logit(rows$logit_psi) * exp(rows$log_mu)
  }
  plot_prediction <- if (posterior::is_rvar(plot_prediction)) {
    median(plot_prediction)
  } else {
    plot_prediction
  }
  p <- ggplot2::ggplot(
    rows,
    ggplot2::aes(x = longitude, y = latitude)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(colour = plot_prediction),
      shape = 15,
      size = 0.4,
      stroke = 0
    ) +
    ggplot2::coord_quickmap() +
    ggplot2::scale_colour_distiller(
      palette = palette,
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
      colour = if (submodel == "occupancy") {
        "Occupancy probability"
      } else {
        detection_label
      }
    )

  if (plot_sites) {
    point_args <- rlang::list2(...)
    overlay <- plot_sites(
      fit,
      regions = unique(as.character(sites$region)),
      species = species_selected,
      ndraws = context$ndraws,
      seed = context$seed
    )$data
    point_mapping <- ggplot2::aes(
      x = .longitude,
      y = .latitude,
      colour = occupied,
      shape = occupied
    )
    if (!"size" %in% names(point_args)) {
      point_mapping <- ggplot2::aes_modify(
        point_mapping,
        ggplot2::aes(size = dplyr::if_else(occupied, median(exp(log_mu)), 0.1))
      )
    }
    p <- p +
      ggplot2::geom_point(
        mapping = point_mapping,
        data = overlay,
        inherit.aes = FALSE,
        !!!point_args
      ) +
      ggplot2::scale_colour_manual(values = c("red4", "#333333")) +
      ggplot2::scale_shape_manual(values = c(4, 16)) +
      ggplot2::labs(
        colour = "Occupied",
        shape = "Occupied",
        size = "Fitted detection rate"
      )
  }
  if (dplyr::n_distinct(rows$region) > 1L && length(species_selected) > 1L) {
    p <- p + ggplot2::facet_grid(region ~ species, scales = "free")
  } else if (dplyr::n_distinct(rows$region) > 1L) {
    p <- p + ggplot2::facet_wrap(~region, scales = "free")
  } else if (length(species_selected) > 1L) {
    p <- p + ggplot2::facet_wrap(~species, scales = "free")
  }
  p$data <- rows
  attr(p, "plot_data") <- rows
  p
}

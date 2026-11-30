#' Plot predictor coefficients
#'
#' Plots coefficients of continuous, categorical, or ordinal predictors on
#' occupancy or detection submodels.
#'
#' countr accommodates three types of predictors: continuous, categorical,
#' and ordinal (ordered categorical). Categorical predictors are modeled as
#' zero-sum Gaussians, and coefficients are plotted for each level in each
#' predictor. Ordinal predictors are modeled with a simplex decomposition of the
#' category differences. Ordinal coefficients can be plotted as the overall
#' effect (coefficient when the ordinal predictor has the maximum value) or
#' plotted for each level.
#'
#' @param fit A fitted model object from [countr()].
#' @param submodel `character`. Predictors of submodel to plot. One of
#'   `"detection"` (default) or `"occupancy"`.
#' @param component `character`. Whether to plot `"site"` (default) or `"survey"`
#'   predictors. If `"survey"`, `submodel` must be `"detection"`.
#' @param type `character`. Type of predictors to plot. One of `"continuous"`
#'   (default), `"categorical"`, or `"ordinal"`.
#' @param level `character`. For multi-species models, whether to plot
#'   species-specific (`"species"`, default) or mean coefficients (`"mean"`).
#' @param by_region `logical`. If `TRUE`, plots coefficients by region. Requires
#'   region-level coefficients for the selected predictor type via
#'   `region_params` in [countr()], and cannot be combined with
#'   `unconditional = TRUE`. With `level = "mean"`, averages species-specific
#'   coefficients within regions. Default: `FALSE`.
#' @param unconditional `logical`. If `TRUE`, plot the unconditional regression
#'   coefficients, e.g., \eqn{\boldsymbol{\beta} +
#'   (\boldsymbol{X}^\prime \boldsymbol{X})^{-1} \boldsymbol{X}^\prime
#'   \boldsymbol{\iota}}, which attribute variance shared between the fixed and
#'   random effects back to the covariates. If `FALSE` (default), plot the
#'   conditional coefficients \eqn{\boldsymbol{\beta}}.
#' @param ordinal_categories `logical`. If `FALSE` (default), plots coefficients
#'   associated with maximum category (full effect). If `TRUE`, plots realised
#'   coefficient associated with each ordered category, where the first
#'   is used as the reference.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted when `by_region = TRUE`. Must be one of
#'   `attr(countr_data, "regions")`.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_sites()], [plot_surveys()],
#'   [plot_seasons()], [plot_correlations()], [plot_partitions()], [plot_realised()]
#' @export
plot_coefficients <- function(
  fit,
  submodel = c("detection", "occupancy"),
  component = c("site", "survey"),
  type = c("continuous", "categorical", "ordinal"),
  level = c("species", "mean"),
  by_region = FALSE,
  unconditional = FALSE,
  ordinal_categories = FALSE,
  species = NULL,
  regions = NULL,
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

  submodel <- match.arg(submodel)
  component <- match.arg(component)
  type <- match.arg(type)
  level <- match.arg(level)
  survey <- component == "survey"
  if (survey && submodel == "occupancy") {
    cli::cli_abort("Occupancy does not have survey-level predictors.")
  }

  idx <- if (submodel == "occupancy") {
    1L
  } else if (survey) {
    3L
  } else {
    2L
  }
  type_suffix <- c(
    continuous = "",
    categorical = "_cat",
    ordinal = "_ord"
  )[[type]]
  where <- if (!survey) paste("for", submodel)
  P <- countr_data[[paste0("P", type_suffix)]][idx]
  P_r <- stan_data[[paste0("P", type_suffix, "_r")]][idx]
  if (!P) {
    cli::cli_abort(
      "No {type} {component} predictors were found {where} in {.arg fit}."
    )
  }
  if (by_region && !P_r) {
    cli::cli_abort(
      "No region-level {component} predictors were found {where} in {.arg fit}.
      Set {.arg by_region = FALSE}."
    )
  }

  random_idx <- c(1L, 3L, 5L)[idx]
  if (unconditional && !stan_data$random[random_idx]) {
    effect <- if (survey) {
      "random survey effects"
    } else {
      paste("random site effects on", submodel)
    }
    cli::cli_abort(
      "{.arg unconditional = TRUE} is only available when {effect} were included."
    )
  }
  if (unconditional && by_region) {
    cli::cli_abort(
      "Unconditional coefficients are not available by region.
      Set {.arg by_region = FALSE}."
    )
  }

  S_lvl <- attr(countr_data, "species")
  region_lvl <- attr(countr_data, "regions")
  S_idx <- indices(species, S_lvl)
  region_idx <- indices(regions, region_lvl)
  S <- length(S_idx)

  prefix <- if (submodel == "occupancy") "psi_"
  param <- paste0(prefix, if (survey) "gamma" else "beta", type_suffix)
  suffix <- if (unconditional) "2" else ""
  mean_level <- level == "mean" || stan_data$S == 1
  beta_bar <- rlang::sym(paste0(param, "_bar", suffix))
  beta_s <- rlang::sym(paste0(param, "_s", suffix))
  beta <- rlang::sym(paste0(param, suffix))
  X_name <- paste0("X", idx)

  if (type == "continuous") {
    predictor_lvl <- colnames(stan_data[[X_name]])
    if (by_region) {
      draws <- tidybayes::spread_rvars(fit, (!!beta)[r, p, s]) |>
        dplyr::filter(r %in% region_idx)
      if (mean_level) {
        draws <- dplyr::summarise(
          draws,
          coefficient = posterior::rvar_mean(!!beta),
          .by = c(r, p)
        )
      } else {
        draws <- draws |>
          dplyr::filter(s %in% S_idx) |>
          dplyr::rename(coefficient = !!beta)
      }
    } else if (mean_level) {
      draws <- tidybayes::spread_rvars(fit, (!!beta_bar)[p]) |>
        dplyr::rename(coefficient = !!beta_bar)
    } else {
      draws <- tidybayes::spread_rvars(
        fit,
        (!!beta_bar)[p],
        (!!beta_s)[p, s]
      ) |>
        dplyr::filter(s %in% S_idx) |>
        dplyr::mutate(coefficient = !!beta_bar + !!beta_s) |>
        dplyr::select(-c(!!beta_bar, !!beta_s))
    }
    draws <- dplyr::mutate(
      draws,
      predictor = factor(p, labels = predictor_lvl)
    )
  } else {
    predictor_type <- if (type == "categorical") "cat" else "ord"
    predictor_lvl <- attr(countr_data, "levels")[[X_name]][[predictor_type]]
    lvls_df <- tibble::enframe(
      predictor_lvl,
      name = "predictor",
      value = "levels"
    ) |>
      dplyr::mutate(p = dplyr::row_number()) |>
      tidyr::unnest_longer(levels, values_to = "category")
    if (type == "categorical") {
      lvls_df <- dplyr::mutate(
        lvls_df,
        c = dplyr::row_number(),
        .by = predictor
      )
    } else {
      lvls_df <- lvls_df |>
        dplyr::slice(-1, .by = predictor) |>
        dplyr::mutate(o = dplyr::row_number(), .by = predictor)
    }

    ordinal_draws <- type == "ordinal" && ordinal_categories
    cs <- rlang::sym(paste0(param, "_cs"))
    if (by_region) {
      if (ordinal_draws) {
        draws <- tidybayes::spread_rvars(
          fit,
          (!!beta)[r, p, s],
          (!!cs)[o, p]
        )
      } else if (type == "categorical") {
        draws <- tidybayes::spread_rvars(fit, (!!beta)[r, p, c, s])
      } else {
        draws <- tidybayes::spread_rvars(fit, (!!beta)[r, p, s])
      }
      draws <- draws |>
        dplyr::filter(r %in% region_idx) |>
        dplyr::rename(coefficient = !!beta)
    } else if (mean_level) {
      if (ordinal_draws) {
        draws <- tidybayes::spread_rvars(
          fit,
          (!!beta_bar)[p],
          (!!cs)[o, p]
        )
      } else if (type == "categorical") {
        draws <- tidybayes::spread_rvars(fit, (!!beta_bar)[c, p])
      } else {
        draws <- tidybayes::spread_rvars(fit, (!!beta_bar)[p])
      }
      draws <- dplyr::rename(draws, coefficient = !!beta_bar)
    } else {
      if (ordinal_draws) {
        draws <- tidybayes::spread_rvars(
          fit,
          (!!beta_bar)[p],
          (!!beta_s)[p, s],
          (!!cs)[o, p]
        )
      } else if (type == "categorical") {
        draws <- tidybayes::spread_rvars(
          fit,
          (!!beta_bar)[c, p],
          (!!beta_s)[p, c, s]
        )
      } else {
        draws <- tidybayes::spread_rvars(
          fit,
          (!!beta_bar)[p],
          (!!beta_s)[p, s]
        )
      }
      draws <- draws |>
        dplyr::filter(s %in% S_idx) |>
        dplyr::mutate(coefficient = !!beta_bar + !!beta_s) |>
        dplyr::select(-c(!!beta_bar, !!beta_s))
    }

    if (type == "categorical") {
      draws <- dplyr::right_join(
        draws,
        lvls_df,
        by = dplyr::join_by(p, c)
      )
    } else if (ordinal_draws) {
      draws <- draws |>
        dplyr::right_join(
          lvls_df,
          by = dplyr::join_by(p, o),
          relationship = "many-to-many"
        ) |>
        dplyr::mutate(coefficient = coefficient * !!cs) |>
        dplyr::select(-!!cs)
    } else {
      draws <- dplyr::left_join(
        draws,
        dplyr::distinct(lvls_df, p, predictor),
        by = "p"
      )
    }

    if (by_region && mean_level) {
      groups <- c(
        "r",
        "p",
        "predictor",
        if (type == "categorical" || ordinal_draws) "category"
      )
      draws <- dplyr::summarise(
        draws,
        coefficient = posterior::rvar_mean(coefficient),
        .by = dplyr::all_of(groups)
      )
    } else if (!mean_level) {
      draws <- dplyr::filter(draws, s %in% S_idx)
    }
    draws <- dplyr::mutate(
      draws,
      predictor = factor(predictor, levels = names(predictor_lvl))
    )
    if (type == "categorical" || ordinal_draws) {
      draws <- dplyr::mutate(
        draws,
        category = factor(
          category,
          levels = predictor_lvl[[as.character(predictor)[1]]] |>
            (\(x) if (ordinal_draws) x[-1] else x)()
        ),
        .by = predictor
      )
    }
  }

  if ("s" %in% names(draws)) {
    draws <- draws |>
      dplyr::mutate(
        species = factor(S_lvl[s], levels = S_lvl[S_idx])
      ) |>
      dplyr::select(-s)
  }
  if ("r" %in% names(draws)) {
    draws <- draws |>
      dplyr::mutate(
        region = factor(region_lvl[r], levels = region_lvl[region_idx])
      ) |>
      dplyr::select(-r)
  }
  draws <- draws |>
    dplyr::select(-dplyr::any_of(c("p", "c", "o"))) |>
    dplyr::relocate(
      dplyr::any_of(c("species", "region", "predictor", "category")),
      .before = coefficient
    )

  categories <- type == "categorical" ||
    (type == "ordinal" && ordinal_categories)
  p <- ggplot2::ggplot(draws) +
    ggplot2::aes(
      xdist = coefficient,
      y = forcats::fct_rev(if (categories) category else predictor)
    ) +
    my_vline() +
    ggdist::stat_pointinterval(...) +
    ggplot2::labs(
      x = paste(if (unconditional) "Unconditional", "Coefficient"),
      y = if (categories) "Category" else "Predictor"
    )

  show_species <- level == "species" && S > 1
  if (categories) {
    row_facets <- c(
      if (show_species) "species",
      if (by_region) "region"
    )
    if (length(row_facets)) {
      p <- p +
        ggh4x::facet_grid2(
          reformulate(
            "predictor",
            response = paste(row_facets, collapse = " + ")
          ),
          scales = "free_y",
          independent = "y"
        )
    } else {
      p <- p + ggplot2::facet_wrap(~predictor, scales = "free_y")
    }
  } else if (show_species && by_region) {
    p <- p + ggplot2::facet_grid(species ~ region)
  } else if (show_species) {
    p <- p + ggplot2::facet_wrap(~species)
  } else if (by_region) {
    p <- p + ggplot2::facet_wrap(~region)
  }
  p
}

#' Plot interspecific correlations
#'
#' Plot pairwise species correlations for all available occupancy and detection
#' components. Occupancy correlations cover site-level predictors and site and
#' season effects. Detection correlations cover site- and survey-level
#' predictors, site, season, and survey effects, and Poisson OLREs when present.
#'
#' @param fit A fitted model object from [countr()].
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_sites()], [plot_surveys()], [plot_partitions()],
#'   [plot_realised()]
#' @export
plot_correlations <- function(
  fit,
  species = NULL,
  ...
) {
  if (!inherits(fit, "countr_fit")) {
    cli::cli_abort(
      "{.arg fit} must be a {.cls countr_fit} object from {.fun countr}."
    )
  }
  stan_data <- attr(fit, "stan_data")
  if (stan_data$S == 1) {
    cli::cli_abort(
      "No interspecific correlations exist in single species models."
    )
  }
  countr_data <- attr(fit, "countr_data")
  if (!inherits(countr_data, "countr_data")) {
    cli::cli_abort(
      "{.arg data} from {.arg fit} must be a {.cls countr_data} object
      from {.fun make_data}."
    )
  }
  S_lvl <- levels(attr(countr_data, "observations")$.scientificName)
  S_idx <- indices(species, S_lvl)

  draws <- tidyr::expand_grid(s = S_idx, ss = S_idx) |>
    dplyr::mutate(
      species1 = factor(S_lvl[s], levels = S_lvl[S_idx]),
      species2 = factor(S_lvl[ss], levels = S_lvl[S_idx])
    )

  P <- with(stan_data, P + P_cat + P_ord)
  components <- tibble::tibble(
    variable = c(
      "psi_beta_s_O",
      "psi_iota_O",
      "psi_nu_O",
      "beta_s_O",
      "gamma_s_O",
      "iota_O",
      "nu_O",
      "kappa_O",
      "epsilon_O"
    ),
    label = c(
      "Occupancy: Site Predictors",
      "Occupancy: Site Effects",
      "Occupancy: Season Effects",
      "Detection: Site Predictors",
      "Detection: Survey Predictors",
      "Detection: Site Effects",
      "Detection: Season Effects",
      "Detection: Survey Effects",
      "Detection: OLRE"
    ),
    available = c(
      P[1] > 0,
      as.logical(stan_data$random[1:2]),
      P[2:3] > 0,
      as.logical(stan_data$random[3:5]),
      stan_data$OD == 1
    )
  ) |>
    dplyr::filter(available)
  if (!nrow(components)) {
    cli::cli_abort(
      "No predictors or random effects were found in {.arg fit}."
    )
  }
  fit_draws <- if (inherits(fit, "draws_rvars")) {
    fit
  } else {
    posterior::as_draws_rvars(stanli::as_draws_array(fit))
  }
  for (variable in components$variable) {
    draws[[variable]] <- fit_draws[[variable]][cbind(1L, draws$s, draws$ss)]
  }

  # pivot and label
  draws <- dplyr::select(draws, -c(s, ss)) |>
    tidyr::pivot_longer(
      -contains("species"),
      names_to = ".variable",
      values_to = ".value"
    ) |>
    dplyr::mutate(
      .variable = factor(
        .variable,
        levels = components$variable,
        labels = components$label
      )
    ) |>
    dplyr::filter(species1 != species2)

  # plot
  ggplot2::ggplot(draws) +
    ggplot2::aes(xdist = .value, y = forcats::fct_rev(species1)) +
    ggplot2::facet_grid(species2 ~ .variable) +
    my_vline() +
    ggdist::stat_pointinterval(...) +
    ggplot2::scale_x_continuous(
      breaks = seq(-0.5, 0.5, 0.5),
      limits = c(-1, 1),
      expand = c(0, 0)
    ) +
    ggplot2::labs(x = "Correlation", y = "Species")
}

#' Plot intercepts
#'
#' Plot species-specific intercepts for occupancy and detection, by default
#' back-transformed to the original scale.
#'
#' @param fit A fitted model object from [countr()].
#' @param back_transform `logical`. If `TRUE` (default), intercepts are
#'   back-transformed to the natural scale via `inv_logit()` for occupancy and
#'   `exp()` for detection rates. If `FALSE`, values are left on the scale of
#'   the link functions (logit for occupancy and log for detection).
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted. Must be one of `attr(countr_data, "regions")`.
#'
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_coefficients()], [plot_sites()], [plot_surveys()],
#'   [plot_seasons()], [plot_correlations()], [plot_partitions()], [plot_realised()]
#' @export
plot_intercepts <- function(
  fit,
  back_transform = TRUE,
  species = NULL,
  regions = NULL,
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

  draws <- attr(countr_data, "observations") |>
    dplyr::distinct(.region, .scientificName) |>
    dplyr::mutate(r = as.integer(.region), s = as.integer(.scientificName))
  if (!is.null(species)) {
    indices(species, levels(draws$.scientificName))
    draws <- dplyr::filter(draws, .scientificName %in% species)
  }
  if (!is.null(regions)) {
    indices(regions, levels(draws$.region))
    draws <- dplyr::filter(draws, .region %in% regions)
  }
  draws <- dplyr::left_join(
    draws,
    tidybayes::spread_rvars(fit, alpha[d, r, s]) |>
      dplyr::select(-if (!stan_data$A_r) "r"),
    by = c("s", if (stan_data$A_r) "r")
  )
  if (stan_data$dyn) {
    draws <- dplyr::left_join(
      draws,
      tidybayes::spread_rvars(fit, alpha_bar[d], lambda[d, s]) |>
        dplyr::filter(d == 1),
      by = c("d", "s")
    )
  }

  # transform, and label
  occ_prefix <- if (stan_data$dyn) "Initial"
  draws <- draws |>
    dplyr::mutate(
      intercept = if (stan_data$dyn) {
        dplyr::if_else(d == 1, alpha_bar + lambda * alpha, alpha)
      } else {
        alpha
      },
      intercept = if (back_transform) {
        dplyr::if_else(d == 1, inv_logit(intercept), exp(intercept))
      } else {
        intercept
      }
    ) |>
    dplyr::mutate(
      submodel = factor(
        d,
        labels = if (back_transform) {
          c(paste(occ_prefix, "Occupancy Probability"), "Detection Rate")
        } else {
          c(paste(occ_prefix, "Occupancy Log Odds"), "Log Detection Rate")
        }
      ),
      .before = d
    ) |>
    dplyr::select(-c(d, r, s))

  # plot
  p <- ggplot2::ggplot(draws) +
    ggplot2::aes(xdist = intercept) +
    ggdist::stat_pointinterval(...) +
    ggplot2::labs(x = "Estimate")
  if (stan_data$S > 1) {
    p <- p +
      ggplot2::aes(y = forcats::fct_rev(.scientificName)) +
      ggplot2::labs(y = "Species")
    p <- if (stan_data$R > 1) {
      p + ggplot2::facet_grid(.region ~ submodel, scales = "free_x")
    } else {
      p + ggplot2::facet_wrap(~submodel, nrow = 1, scales = "free_x")
    }
  } else {
    p <- if (stan_data$R > 1) {
      p +
        ggplot2::facet_wrap(~submodel, nrow = 1, scales = "free_x") +
        ggplot2::aes(y = forcats::fct_rev(.region)) +
        ggplot2::labs(y = "Region")
    } else {
      p +
        ggplot2::aes(y = forcats::fct_rev(submodel)) +
        ggplot2::labs(y = "Submodel")
    }
  }
  p
}

#' Plot variance partitions
#'
#' Plot variance partitions of the different model components for occupancy
#' and detection submodels.
#'
#' The model partitions linear-predictor variation across available intercept,
#' predictor, regional, site, season, survey, and OLRE components using simplex
#' decompositions. Where applicable, separate partitions represent component
#' means and species-level deviations.
#'
#' @param fit A fitted model object from [countr()].
#' @param scales `logical`. If `FALSE` (default), plots variance simplex
#'   partitions \eqn{\boldsymbol{\phi}}. If `TRUE`, converts the partitions to
#'   component scales using the model's linear-predictor variance terms. Useful
#'   for sparse simplexes, where few components account for most variation.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_sites()], [plot_surveys()], [plot_seasons()], [plot_correlations()],
#'   [plot_realised()]
#' @export
plot_partitions <- function(
  fit,
  scales = FALSE,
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

  S <- stan_data$S
  MS <- S > 1
  A_r <- stan_data$A_r
  random <- stan_data$random
  OLRE <- stan_data$OD == 1
  P_sum <- with(stan_data, P + P_cat + P_ord)
  P_r_sum <- with(stan_data, P_r + P_cat_r + P_ord_r)
  P_r <- stan_data$P_r
  P_cat_r <- stan_data$P_cat_r
  P_ord_r <- stan_data$P_ord_r
  P_r_idx <- stan_data$P_r_idx
  P_cat_r_idx <- stan_data$P_cat_r_idx
  P_ord_r_idx <- stan_data$P_ord_r_idx

  # partitions and labels
  suffix <- if (MS) paste0(" (", c("mean", "species"), ")")
  psi_V <- MS +
    (1 + MS) *
      (A_r + P_sum[1] + P_r_sum[1] + sum(random[1:2]) + stan_data$K_r[1])
  mu_V <- MS +
    (1 + MS) *
      (A_r +
        sum(P_sum[2:3]) +
        sum(P_r_sum[2:3]) +
        sum(random[3:5]) +
        stan_data$J_r +
        stan_data$K_r[2] +
        OLRE)
  if (psi_V == 1 && mu_V == 1) {
    cli::cli_abort(
      "The model was fit without any predictors or random effects and contains
      only random intercepts, so the variance partitions are 1."
    )
  } else {
    if (psi_V > 1) {
      V_lbl <- if (MS) "intercept: species"
      if (A_r) {
        V_lbl <- c(V_lbl, paste0("intercept: region", suffix))
      }
      if (P_sum[1]) {
        X_lbl <- list(
          colnames(stan_data$X1),
          if (P_r[1]) {
            paste0(
              colnames(stan_data$X1)[P_r_idx[1, 1:P_r[1]]],
              ": region"
            )
          },
          colnames(stan_data$X_cat1),
          if (P_cat_r[1]) {
            paste0(
              colnames(stan_data$X_cat1)[P_cat_r_idx[1, 1:P_cat_r[1]]],
              ": region"
            )
          },
          colnames(stan_data$X_ord1),
          if (P_ord_r[1]) {
            paste0(
              colnames(stan_data$X_ord1)[P_ord_r_idx[1, 1:P_ord_r[1]]],
              ": region"
            )
          }
        ) |>
          sapply(\(x) {
            if (!is.null(x)) {
              paste0(
                "site: ",
                rep(x, ifelse(MS, 2, 1)),
                rep(suffix, each = length(x))
              )
            }
          }) |>
          unlist()
        V_lbl <- c(V_lbl, X_lbl)
      }
      if (random[1]) {
        V_lbl <- c(V_lbl, paste0("random: site", suffix))
      }
      if (random[2]) {
        V_lbl <- c(V_lbl, paste0("random: season", suffix))
        if (stan_data$K_r[1]) {
          V_lbl <- c(V_lbl, paste0("random: season: region", suffix))
        }
      }
      psi_phi <- tidybayes::spread_rvars(
        fit,
        psi_R2,
        psi_W,
        psi_pseudovar,
        psi_phi[v]
      ) |>
        dplyr::mutate(
          v = factor(v, labels = V_lbl),
          submodel = "Occupancy",
          .before = 1
        ) |>
        dplyr::rename(component = v) |>
        dplyr::rename_with(~ sub("^psi_", "", .))
    } else if (psi_V == 1) {
      cli::cli_warn(
        "The model was fit without any predictors for occupancy and contains
        only random intercepts, so the variance partition is 1 and not plotted."
      )
      psi_phi <- NULL
    } else {
      psi_phi <- NULL
    }
    if (mu_V > 1) {
      V_lbl <- if (MS) "intercept: species"
      if (A_r) {
        V_lbl <- c(V_lbl, paste0("intercept: region", suffix))
      }
      if (P_sum[2]) {
        X_lbl <- list(
          colnames(stan_data$X2),
          if (P_r[2]) {
            paste0(
              colnames(stan_data$X2)[P_r_idx[2, 1:P_r[2]]],
              ": region"
            )
          },
          colnames(stan_data$X_cat2),
          if (P_cat_r[2]) {
            paste0(
              colnames(stan_data$X_cat2)[P_cat_r_idx[2, 1:P_cat_r[2]]],
              ": region"
            )
          },
          colnames(stan_data$X_ord2),
          if (P_ord_r[2]) {
            paste0(
              colnames(stan_data$X_ord2)[P_ord_r_idx[2, 1:P_ord_r[2]]],
              ": region"
            )
          }
        ) |>
          sapply(\(x) {
            if (!is.null(x)) {
              paste0(
                "site: ",
                rep(x, ifelse(MS, 2, 1)),
                rep(suffix, each = length(x))
              )
            }
          }) |>
          unlist()
        V_lbl <- c(V_lbl, X_lbl)
      }
      if (P_sum[3]) {
        X_lbl <- list(
          colnames(stan_data$X3),
          if (P_r[3]) {
            paste0(
              colnames(stan_data$X3)[P_r_idx[3, 1:P_r[3]]],
              ": region"
            )
          },
          colnames(stan_data$X_cat3),
          if (P_cat_r[3]) {
            paste0(
              colnames(stan_data$X_cat3)[P_cat_r_idx[3, 1:P_cat_r[3]]],
              ": region"
            )
          },
          colnames(stan_data$X_ord3),
          if (P_ord_r[3]) {
            paste0(
              colnames(stan_data$X_ord3)[P_ord_r_idx[3, 1:P_ord_r[3]]],
              ": region"
            )
          }
        ) |>
          sapply(\(x) {
            if (!is.null(x)) {
              paste0(
                "survey: ",
                rep(x, ifelse(MS, 2, 1)),
                rep(suffix, each = length(x))
              )
            }
          }) |>
          unlist()
        V_lbl <- c(V_lbl, X_lbl)
      }
      if (random[3]) {
        V_lbl <- c(V_lbl, paste0("random: site", suffix))
      }
      if (random[4]) {
        V_lbl <- c(V_lbl, paste0("random: season", suffix))
        if (stan_data$K_r[2]) {
          V_lbl <- c(V_lbl, paste0("random: season: region", suffix))
        }
      }
      if (random[5]) {
        V_lbl <- c(V_lbl, paste0("random: survey", suffix))
        if (stan_data$J_r) {
          V_lbl <- c(V_lbl, paste0("random: survey: region", suffix))
        }
      }
      if (OLRE) {
        V_lbl <- c(V_lbl, paste0("random: OLRE", suffix))
      }
      mu_phi <- tidybayes::spread_rvars(
        fit,
        mu_R2,
        mu_W,
        mu_pseudovar,
        mu_phi[v]
      ) |>
        dplyr::mutate(
          v = factor(v, labels = V_lbl),
          submodel = "Detection",
          .before = 1
        ) |>
        dplyr::rename(component = v) |>
        dplyr::rename_with(~ sub("^mu_", "", .))
    } else if (mu_V == 1) {
      cli::cli_warn(
        "The model was fit without any predictors for detection and contains
        only random intercepts, so the variance partition is 1 and not plotted."
      )
      mu_phi <- NULL
    } else {
      mu_phi <- NULL
    }
  }

  # join psi and mu and produce scales
  draws <- dplyr::bind_rows(psi_phi, mu_phi) |>
    dplyr::mutate(
      submodel = factor(submodel, levels = c("Occupancy", "Detection")),
      tau = sqrt(W * pseudovar * phi)
    )

  # plot
  ggplot2::ggplot(draws) +
    ggplot2::aes(
      xdist = if (scales) tau else phi,
      y = forcats::fct_rev(component)
    ) +
    ggplot2::facet_wrap(~submodel, nrow = 1, scales = "free") +
    ggh4x::facetted_pos_scales(
      y = list(
        Occupancy = ggplot2::scale_y_discrete(
          limits = rev(levels(psi_phi$component))
        ),
        Detection = ggplot2::scale_y_discrete(
          limits = rev(levels(mu_phi$component))
        )
      )
    ) +
    ggdist::stat_pointinterval(...) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(
      x = if (scales) "Scale" else "Variance Partition",
      y = "Component"
    )
}

#' Plot realised occupancy proportions
#'
#' Plots species-level proportions of occupied sites by season,
#' \eqn{\frac{\sum_{i = 1}^I z_{iks}}{I}}, potentially by region.
#'
#' @param fit A fitted model object from [countr()].
#' @param by_region `logical`. Whether to plot by region, if multiple regions
#' were included.
#' @param sites `character`. Vector of sites to use. If `NULL` (default), all
#'   sites are used. Must be one of `attr(countr_data, "sites")`.
#' @param regions `character`. Vector of regions to use. If `NULL` (default),
#'   all regions are used. Must be one of `attr(countr_data, "regions")`.
#' @param seasons `character`. Vector of seasons to use. If `NULL` (default),
#'   all seasons are used. Must be one of `attr(countr_data, "seasons")`.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_sites()], [plot_surveys()], [plot_seasons()], [plot_correlations()],
#'   [plot_partitions()]
#'
#' @export
plot_realised <- function(
  fit,
  by_region = FALSE,
  sites = NULL,
  regions = NULL,
  seasons = NULL,
  species = NULL,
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

  draws <- dplyr::left_join(
    dplyr::mutate(attr(countr_data, "deployments"), ik = dplyr::row_number()),
    dplyr::mutate(
      tidybayes::spread_rvars(fit, z[ik, s]),
      .scientificName = factor(
        s,
        labels = levels(attr(countr_data, "observations")$.scientificName)
      )
    ) |>
      dplyr::select(-s),
    by = "ik"
  )
  if (!is.null(regions)) {
    indices(regions, levels(draws$.region))
    draws <- dplyr::filter(draws, .region %in% regions)
  }
  if (!is.null(sites)) {
    indices(sites, levels(draws$.locationID))
    draws <- dplyr::filter(draws, .locationID %in% sites)
  }
  if (!is.null(seasons)) {
    indices(seasons, levels(draws$.season))
    draws <- dplyr::filter(draws, .season %in% seasons)
  }
  if (!is.null(species)) {
    indices(species, levels(draws$.scientificName))
    draws <- dplyr::filter(draws, .scientificName %in% species)
  }
  draws <- dplyr::mutate(
    draws,
    I = dplyr::n_distinct(.locationID),
    .by = c(.season, if (by_region) ".region")
  ) |>
    dplyr::summarise(
      .start = min(.deploymentStart),
      .realised = posterior::rvar_sum(z) /
        if (by_region) unique(I) else sum(unique(I)),
      .by = c(if (by_region) ".region", .season, .scientificName)
    )

  p <- ggplot2::ggplot(draws) +
    ggplot2::aes(.start, ydist = .realised) +
    ggdist::stat_pointinterval(...) +
    ggplot2::scale_y_continuous(
      breaks = seq(0.2, 0.8, 0.2),
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    ggplot2::labs(x = "Season", y = "Realised Occupancy")
  if (by_region) {
    p + ggplot2::facet_grid(.scientificName ~ .region)
  } else {
    p + ggplot2::facet_wrap(~.scientificName)
  }
}

#' Plot seasonal occupancy or detection rates
#'
#' Plots species-level predicted marginal occupancy probabilities or detection
#' rates by season.
#'
#' The complete linear predictor is averaged over all observations within each
#' season, occupied or not, on the link scale. Detection predictions include
#' survey-level components. Seasonal predictions are unavailable for
#' single-season models. Occupancy predictions show probabilities for static
#' models and zero-centred site suitability on the `eta` scale for dynamic models.
#'
#' @param fit A fitted model object from [countr()].
#' @param submodel `character`. Predictions of submodel to plot. One of
#'   `"detection"` (default) or `"occupancy"`.
#' @param include A named `list` of logicals specifying model components to
#'   include in predictions, if included in the model. Elements include
#'   `intercepts`, `predictors`, `site`, and `season`. Detection predictions
#'   also support `exposures`, `survey`, and `OLRE`. Default: `TRUE` for all.
#' @param back_transform `logical`. Only used when
#'   `include = list(intercepts = TRUE)`. If `TRUE` (default), predictions are
#'   back-transformed via `inv_logit()` for static occupancy or `exp()` for
#'   detection. If `FALSE`, values remain on the link scale. Ignored for dynamic
#'   occupancy, which always plots zero-centred site suitability.
#' @param by_region `logical`. If `TRUE`, plots predictions by region. If
#'   `FALSE` (default), averages over regions.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param sites `character`. Vector of sites to plot. If `NULL` (default), all
#'   sites are plotted. Must be one of `attr(countr_data, "sites")`.
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted. Must be one of `attr(countr_data, "regions")`.
#' @param seasons `character`. Vector of seasons to plot. If `NULL` (default),
#'   all seasons are plotted. Must be one of `attr(countr_data, "seasons")`.
#' @param ndraws Positive integerish. Number of draws to use for plotting,
#'   subsampled from the posterior. Default: `NULL` (uses all draws).
#' @param seed Positive numeric. Seed used when `ndraws` is not `NULL`. If
#'   `NULL` (default), a random seed is generated when subsampling.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()].
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_sites()], [plot_surveys()], [plot_correlations()],
#'   [plot_partitions()], [plot_realised()]
#'
#' @export
plot_seasons <- function(
  fit,
  submodel = c("detection", "occupancy"),
  include = list(),
  back_transform = TRUE,
  by_region = FALSE,
  species = NULL,
  sites = NULL,
  regions = NULL,
  seasons = NULL,
  ndraws = NULL,
  seed = NULL,
  ...
) {
  stan_data <- attr(fit, "stan_data")
  countr_data <- attr(fit, "countr_data")
  submodel <- match.arg(submodel, c("detection", "occupancy"))
  if (stan_data$K == 1) {
    cli::cli_abort(
      "{.fun plot_seasons} not applicable for single season models."
    )
  }
  survey_length <- attr(countr_data, "survey_length")
  suitability <- submodel == "occupancy" && stan_data$dyn
  transform <- back_transform && !suitability && !isFALSE(include$intercepts)
  if (!suitability && isFALSE(include$intercepts) && back_transform) {
    cli::cli_warn(
      "{.arg back_transform = TRUE} has no effect when
      {.arg include = list(intercepts = FALSE)}."
    )
  }

  linpred <- if (submodel == "occupancy") {
    linpred_occupancy
  } else {
    linpred_detection
  }
  if (submodel == "detection") {
    include <- c(include, list(offset = FALSE))
  }
  draws <- linpred(fit, include = include, ndraws = ndraws, seed = seed)

  if (!is.null(species)) {
    indices(species, levels(draws$.scientificName))
    draws <- dplyr::filter(draws, .scientificName %in% species)
  }
  if (!is.null(sites)) {
    indices(sites, levels(draws$.locationID))
    draws <- dplyr::filter(draws, .locationID %in% sites)
  }
  if (!is.null(regions)) {
    indices(regions, levels(draws$.region))
    draws <- dplyr::filter(draws, .region %in% regions)
  }
  if (!is.null(seasons)) {
    indices(seasons, levels(draws$.season))
    draws <- dplyr::filter(draws, .season %in% seasons)
  }

  season_keys <- c(
    ".season",
    ".scientificName",
    if (by_region) ".region"
  )
  draws <- draws |>
    dplyr::summarise(
      dplyr::across(dplyr::where(posterior::is_rvar), posterior::rvar_mean),
      .by = dplyr::all_of(season_keys)
    ) |>
    dplyr::rename(
      season = .season,
      species = .scientificName,
      region = dplyr::any_of(".region")
    ) |>
    dplyr::left_join(
      attr(countr_data, "reference_dates") |>
        dplyr::select(.season, .start),
      by = dplyr::join_by(season == .season)
    ) |>
    dplyr::relocate(.start, .after = season)

  MS <- dplyr::n_distinct(draws$species) > 1
  pred <- rlang::sym(if (submodel == "occupancy") "eta" else "log_mu")

  # transform
  draws <- dplyr::mutate(
    draws,
    pred = if (transform) {
      if (submodel == "occupancy") inv_logit(!!pred) else exp(!!pred)
    } else {
      !!pred
    }
  )

  # axis label
  y_lab <- if (suitability) {
    "Zero-centred Site Suitability"
  } else if (submodel == "occupancy") {
    paste0("Occupancy ", if (transform) "Probability" else "Log Odds")
  } else {
    paste0(
      "Detection rate per ",
      survey_length,
      "-day survey",
      if (!transform) " (log)"
    )
  }

  # plot
  p <- ggplot2::ggplot(draws) +
    ggplot2::aes(.start, ydist = pred) +
    ggdist::stat_pointinterval(...) +
    ggplot2::labs(x = "Season", y = y_lab)
  p <- if (submodel == "occupancy" && transform) {
    p +
      ggplot2::scale_y_continuous(
        breaks = seq(0.2, 0.8, 0.2),
        limits = c(0, 1),
        expand = c(0, 0)
      )
  } else {
    p + ggplot2::scale_y_continuous(expand = c(0, 0))
  }
  if (MS) {
    if (by_region) {
      p +
        ggplot2::facet_grid(region ~ species)
    } else {
      p + ggplot2::facet_wrap(~species, scales = "free_y")
    }
  } else if (by_region) {
    p +
      ggplot2::facet_wrap(~region)
  } else {
    p
  }
}

#' Plot site detection rates and occupancy status
#'
#' Plots species-level occupancy and detection rates. The complete detection
#' linear predictor, including survey-level components, is averaged over surveys
#' on the log scale within each site, season, and species.
#'
#' If `map = TRUE` and site coordinates are present in the fitted object,
#' effects are displayed as points sized by the magnitude of the detection rate
#' on a map; otherwise site effects are plotted as point-intervals. When
#' `latent = TRUE` was set in [countr()], sites with median posterior
#' occupancy of 0 are shown as red crosses. Occupancy does not affect the
#' predicted detection rates, and unoccupied sites are included in the plot.
#'
#' @param fit A fitted model object from [countr()].
#' @param map `logical`. If `TRUE` (default), plot site effects summarised with
#'   posterior medians on a map using longitude and latitude. Requires site
#'   coordinates to have been supplied to [make_data()]. If `FALSE`, or if coordinates
#'   are present, site effects are plotted with
#'   [ggdist::stat_pointinterval()].
#' @param include A named `list` of logicals specifying model components to
#'   include in predictions, if included in the model. Elements include
#'   `intercepts` (species-level log detection rates), `predictors` (site and
#'   survey predictors), `exposures`, `site` (random site effects), `season`
#'   (random season effects), `survey` (random survey effects), and `OLRE`.
#'   Default: `TRUE` for all.
#' @param back_transform `logical`. Only used when
#'   `include = list(intercepts = TRUE)`. If `TRUE` (default), log detection
#'   rates are back-transformed to the natural scale via `exp()`. If `FALSE`,
#'   values are left on the log scale.
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted. Must be one of `attr(countr_data, "regions")`.
#' @param sites `character`. Vector of sites to plot. If `NULL` (default), all
#'   sites are plotted. Must be one of `attr(countr_data, "sites")`.
#' @param seasons `character`. Vector of seasons to plot. If `NULL` (default),
#'   all seasons are plotted. Must be one of `attr(countr_data, "seasons")`.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param ndraws Positive integerish. Number of draws to use for plotting,
#'   subsampled from the posterior. Default: `NULL` (uses all draws).
#' @param seed Positive numeric. Seed used when `ndraws` is not `NULL`. If
#'   `NULL` (default), a random seed is generated when subsampling.
#' @param ... Additional arguments passed to [ggplot2::geom_point()] when
#'   `map = TRUE` and  [ggdist::stat_pointinterval()] when `map = FALSE`.
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_surveys()], [plot_seasons()], [plot_correlations()], [plot_partitions()],
#'   [plot_realised()]
#'
#' @export
plot_sites <- function(
  fit,
  map = TRUE,
  include = list(),
  back_transform = TRUE,
  regions = NULL,
  sites = NULL,
  seasons = NULL,
  species = NULL,
  ndraws = NULL,
  seed = NULL,
  ...
) {
  countr_data <- attr(fit, "countr_data")
  stan_data <- attr(fit, "stan_data")
  include <- c(include, list(offset = FALSE))
  if (isFALSE(include$intercepts) && back_transform) {
    cli::cli_warn(
      "{.arg back_transform = TRUE} has no effect when
      {.arg include = list(intercepts = FALSE)}. Plotting log detection rates."
    )
    back_transform <- FALSE
  }

  site_keys <- c(
    ".region",
    ".locationID",
    ".longitude",
    ".latitude",
    ".season",
    ".scientificName"
  )
  predictions <- linpred_detection(
    fit,
    include = include,
    ndraws = ndraws,
    seed = seed
  ) |>
    dplyr::summarise(
      dplyr::across(dplyr::where(posterior::is_rvar), posterior::rvar_mean),
      .by = dplyr::all_of(site_keys)
    ) |>
    dplyr::mutate(occupied = median(z) == 1, .after = z)
  if (map && anyNA(predictions[c(".longitude", ".latitude")])) {
    map <- FALSE
  }

  if (!is.null(regions)) {
    indices(regions, levels(predictions$.region))
    predictions <- dplyr::filter(predictions, .region %in% regions)
  }
  if (!is.null(sites)) {
    indices(sites, levels(predictions$.locationID))
    predictions <- dplyr::filter(predictions, .locationID %in% sites)
  }
  if (!is.null(seasons)) {
    indices(seasons, levels(predictions$.season))
    predictions <- dplyr::filter(predictions, .season %in% seasons)
  }
  if (!is.null(species)) {
    indices(species, levels(predictions$.scientificName))
    predictions <- dplyr::filter(predictions, .scientificName %in% species)
  }

  mu_lab <- paste0(
    "Detection rate per ",
    if (map) "\n",
    attr(countr_data, "survey_length"),
    "-day survey",
    if (!back_transform) " (log)"
  )
  all_occ <- dplyr::n_distinct(predictions$occupied) == 1

  p <- ggplot2::ggplot(predictions)
  if (dplyr::n_distinct(predictions$occupied) == 2) {
    p <- p +
      ggplot2::aes(colour = occupied, shape = occupied) +
      ggplot2::scale_colour_manual(values = c("red4", "#333333")) +
      ggplot2::scale_shape_manual(values = c(4, 16)) +
      ggplot2::labs(colour = "Occupied", shape = "Occupied")
  }

  p <- if (map) {
    p +
      ggplot2::aes(
        x = .longitude,
        y = .latitude,
        size = dplyr::if_else(
          occupied,
          median(if (back_transform) exp(log_mu) else log_mu),
          0.1
        )
      ) +
      ggplot2::geom_point(...) +
      ggplot2::labs(x = "Longitude", y = "Latitude", size = mu_lab) +
      ggplot2::coord_quickmap()
  } else {
    p +
      ggplot2::aes(
        xdist = dplyr::if_else(
          occupied,
          if (back_transform) exp(log_mu) else log_mu,
          0
        ),
        y = forcats::fct_rev(.locationID)
      ) +
      ggdist::stat_pointinterval(...) +
      ggplot2::labs(x = mu_lab, y = "Site")
  }
  if (stan_data$K > 1) {
    if (stan_data$S > 1) {
      p + ggplot2::facet_grid(.scientificName ~ .season)
    } else {
      p + ggplot2::facet_wrap(~.season, scales = if (!map) "free_y")
    }
  } else if (stan_data$S > 1) {
    p +
      ggplot2::facet_wrap(
        ~.scientificName,
        scales = if (!map && back_transform) "free_x"
      )
  } else {
    p
  }
}

#' Plot temporal detection rates
#'
#' Plots predicted species-level temporal detection rates. The complete detection
#' linear predictor is averaged over all sites, occupied or not, on the log scale
#' within each survey, season, and species. Only survey dates with more than one
#' site are included, and offsets are ignored.
#'
#' @param fit A fitted model object from [countr()].
#' @param include A named `list` of logicals specifying model components to
#'   include in predictions, if included in the model. Elements include
#'   `intercepts` (species-level log detection rates), `predictors` (site and
#'   survey predictors), `exposures`, `site` (random site effects), `season`
#'   (random season effects), `survey` (random survey effects), and `OLRE`.
#'   Default: `TRUE` for all.
#' @param back_transform `logical`. Only used when
#'   `include = list(intercepts = TRUE)`. If `TRUE` (default), log detection
#'   rates are back-transformed to the natural scale via `exp()`. If `FALSE`,
#'   values are left on the log scale.
#' @param by_region `logical`. If `TRUE`, plots predictions by region. If
#'   `FALSE` (default), averages over regions.
#' @param raw `logical`. If `TRUE`, plots observed offset-weighted detections
#'   alongside predictions, summed over surveys and averaged across site-seasons
#'   with at least one detection. Default: `FALSE`.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted. Must be one of `attr(countr_data, "species")`.
#' @param surveys `character`. Vector of survey dates to plot. If `NULL`
#'   (default), all surveys are plotted. Must be dates in
#'   `attr(countr_data, "surveys")$.survey`.
#' @param seasons `character`. Vector of seasons to plot. If `NULL` (default),
#'   all seasons are plotted. Must be one of `attr(countr_data, "seasons")`.
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted. Must be one of `attr(countr_data, "regions")`.
#' @param ndraws Positive integer. Number of posterior draws to use for
#'   plotting. Default: `NULL` (uses all draws).
#' @param seed Positive numeric. Seed used when `ndraws` is not `NULL`. If
#'   `NULL` (default), a random seed is generated when subsampling.
#' @param geom `character`. Whether to plot predictions as `"lineribbon"`
#'   with [ggdist::stat_lineribbon()] or `"pointinterval"` with
#'   [ggdist::stat_pointinterval()]. Default: `"pointinterval"`.
#' @param palette `character`. Colour palette to be passed to
#'   [ggplot2::scale_fill_brewer()] when `geom = "lineribbon"`.
#'   Default: `"YlGn"`.
#' @param ... Additional arguments passed to [ggdist::stat_pointinterval()] or
#'   [ggdist::stat_lineribbon()], such as `.width` and `point_interval`.
#'
#' @return A `ggplot` object. The tibble used to produce the plot is available
#'   in its `data` element.
#'
#' @seealso [countr()], [plot_intercepts()], [plot_coefficients()],
#'   [plot_sites()], [plot_seasons()], [plot_correlations()], [plot_partitions()],
#'   [plot_realised()]
#' @export
plot_surveys <- function(
  fit,
  include = list(),
  back_transform = TRUE,
  by_region = FALSE,
  raw = FALSE,
  species = NULL,
  surveys = NULL,
  seasons = NULL,
  regions = NULL,
  ndraws = NULL,
  seed = NULL,
  geom = c("pointinterval", "lineribbon"),
  palette = "YlGn",
  ...
) {
  stan_data <- attr(fit, "stan_data")
  countr_data <- attr(fit, "countr_data")
  include <- c(include, list(offset = FALSE))
  transform <- back_transform && !isFALSE(include$intercepts)
  if (isFALSE(include$intercepts) && back_transform) {
    cli::cli_warn(
      "{.arg back_transform = TRUE} has no effect when
      {.arg include = list(intercepts = FALSE)}. Plotting log detection rates."
    )
  }
  predictions <- linpred_detection(
    fit,
    include = include,
    ndraws = ndraws,
    seed = seed
  ) |>
    dplyr::filter(dplyr::dense_rank(.survey) %in% stan_data$j2)

  if (!is.null(species)) {
    indices(species, levels(predictions$.scientificName))
    predictions <- dplyr::filter(predictions, .scientificName %in% species)
  }
  if (!is.null(regions)) {
    indices(regions, levels(predictions$.region))
    predictions <- dplyr::filter(predictions, .region %in% regions)
  }
  if (!is.null(seasons)) {
    indices(seasons, levels(predictions$.season))
    predictions <- dplyr::filter(predictions, .season %in% seasons)
  }
  if (!is.null(surveys)) {
    indices(surveys, attr(countr_data, "surveys")$.survey)
    predictions <- dplyr::filter(predictions, .survey %in% surveys)
  }

  survey_keys <- c(
    ".season",
    ".survey",
    ".scientificName",
    if (by_region) ".region"
  )
  predictions <- dplyr::summarise(
    predictions,
    dplyr::across(dplyr::where(posterior::is_rvar), posterior::rvar_mean),
    .by = dplyr::all_of(survey_keys)
  )
  if (raw) {
    raw_data <- attr(countr_data, "observations") |>
      dplyr::mutate(
        z_naive = sum(.y) > 0,
        .by = c(.locationID, .season, .scientificName)
      ) |>
      dplyr::summarise(
        log_yDelta = log(sum(ifelse(z_naive, .y * .Delta, 0)) / sum(z_naive)),
        .by = dplyr::all_of(survey_keys)
      )
    predictions <- dplyr::left_join(
      predictions,
      raw_data,
      by = survey_keys
    )
  }

  # transform and plot
  p <- ggplot2::ggplot(predictions) +
    ggplot2::aes(x = .survey) +
    ggplot2::scale_x_date(expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(
      x = "Date",
      y = paste0(
        "Detection rate per ",
        attr(countr_data, "survey_length"),
        "-day survey",
        if (!transform) " (log)"
      )
    )
  if (raw) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(y = if (transform) exp(log_yDelta) else log_yDelta),
        shape = 16,
        colour = "red4",
        alpha = 0.8
      )
  }
  geom <- match.arg(geom, c("pointinterval", "lineribbon"))
  p <- if (geom == "pointinterval") {
    p +
      ggdist::stat_pointinterval(
        ggplot2::aes(ydist = if (transform) exp(log_mu) else log_mu),
        ...
      )
  } else {
    p +
      ggdist::stat_lineribbon(
        ggplot2::aes(
          ydist = if (transform) exp(log_mu) else log_mu,
          group = .season
        ),
        ...
      ) +
      ggplot2::scale_fill_brewer(palette = palette)
  }
  if (stan_data$K > 1) {
    if (stan_data$S > 1) {
      p +
        ggplot2::facet_grid(
          .scientificName ~ (if (by_region) .region else .season),
          scales = if (transform) "free" else "free_x"
        )
    } else if (by_region) {
      p + ggplot2::facet_grid(.region ~ .season, scales = "free_x")
    } else {
      p + ggplot2::facet_wrap(~.season, scales = "free_x")
    }
  } else if (stan_data$S > 1) {
    if (by_region) {
      p +
        ggplot2::facet_grid(
          .region ~ .scientificName,
          scales = if (transform) "free_y"
        )
    } else {
      p +
        ggplot2::facet_wrap(~.scientificName, scales = if (transform) "free_y")
    }
  } else if (by_region) {
    p + ggplot2::facet_wrap(~.region)
  } else {
    p
  }
}

#' Produce indices based on supplied character vector of names
#'
#' @param names Character vector of names. Default: `NULL`
#' @param levels Levels of original data
#' @return A vector of integers corresponding to names to retain
#' @noRd
indices <- function(names = NULL, levels) {
  if (is.null(names)) {
    return(seq_along(levels))
  }
  idx <- match(names, levels)
  if (anyNA(idx)) {
    arg_name <- deparse(substitute(names))
    unknown <- unique(names[is.na(idx)])
    cli::cli_abort(
      "The following {arg_name} were not found in the model: \\
      {.val {unknown}}."
    )
  }
  idx
}

#' countr ggplot2 theme
#'
#' A clean ggplot2 theme used by countr plotting functions.
#'
#' @param base_size Base font size in pts. Default: `11`.
#' @param base_family Base font family. Default: `""`.
#'
#' @return A `ggplot2` theme object.
#' @importFrom ggplot2 %+replace%
#' @noRd
theme_countr <- function(base_size = 11, base_family = "") {
  my_black <- "#333333"
  half_line <- base_size / 2
  base_line_size <- base_size / 22

  ggplot2::theme_bw(base_size = base_size, base_family = base_family) %+replace%
    ggplot2::theme(
      # axes
      axis.text = ggplot2::element_text(
        colour = my_black,
        size = ggplot2::rel(0.9)
      ),
      axis.title = ggplot2::element_text(colour = my_black),
      axis.ticks = ggplot2::element_line(
        colour = my_black,
        linewidth = base_line_size
      ),

      # legend
      legend.key = ggplot2::element_rect(fill = "white", colour = NA),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.9)),

      # panel
      panel.border = ggplot2::element_rect(
        fill = NA,
        colour = my_black,
        linewidth = base_line_size
      ),
      panel.grid = ggplot2::element_blank(),

      # facet strips
      strip.background = ggplot2::element_rect(
        fill = my_black,
        colour = my_black
      ),
      strip.text = ggplot2::element_text(
        colour = "white",
        size = ggplot2::rel(1),
        margin = ggplot2::margin(
          0.8 * half_line,
          0.8 * half_line,
          0.8 * half_line,
          0.8 * half_line
        )
      ),
      complete = TRUE
    ) +
    ggplot2::theme(text = ggplot2::element_text(colour = my_black))
}

#' Inverse logit function
#'
#' @param x Logit
#' @return Probability
#' @noRd
inv_logit <- function(x) 1 / (1 + exp(-x))

#' Plot a red dashed vertical zero line
#'
#' @return A `ggplot2::geom_vline()` layer
#' @noRd
my_vline <- function() {
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "red4")
}

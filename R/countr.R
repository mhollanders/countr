#' Fit the countr model
#'
#' Fits the countr model to data prepared by [make_data()] in Stan. Requires
#' stanli >= 0.30.1. Automatically determines number of species in the supplied
#' data and whether a single or multiseason model is required.
#'
#' @param data A `countr_data` object produced by [make_data()].
#' @param prior An `countr_priors` object produced by [set_priors()]. If
#'   omitted, default priors are used.
#' @param stan_file `character`. Path to a custom Stan file. If `NULL`
#'   (default), uses the built-in countr model. Intended for advanced users who
#'   have modified the Stan programs; note that custom models will likely
#'   require corresponding changes to the output of [make_data()].
#' @param random A named `list` specifying random effect structures for site and
#'   survey effects on detection. For multiseason models, optionally accepts
#'   season effects on detection (`season`) and site (`site_occ`) and season
#'   (`season_occ`) effects on occupancy. Default: `list()`; omitted elements
#'   use the following defaults:
#'   * `site` and `survey`: [gp()].
#'   * `season`: `"none"`.
#'   * `site_occ` and `season_occ`: [gp()] for dynamic models and
#'     `"none"` otherwise.
#'
#'   Each element must be one of:
#'   * [gp()], which fits a (multispecies) Gaussian process.
#'   * `"mvn"`, which fits an unstructured (multispecies) normal.
#'   * `"none"`, which omits random effects entirely.
#' @param region_params A named `list` specifying whether to model region-level
#'   parameters. Default: `list()`; omitted elements use the defaults below.
#'   Supported elements are:
#'   * `intercepts` `logical`. If `TRUE` (default), models random zero-sum
#'     intercepts on both occupancy and detection, hierarchically for multiple
#'     species if included.
#'   * `occupancy_site_predictors` `character`. Vector of occupancy predictors
#'     to model as random zero-sum coefficients. Default: `NULL`.
#'   * `detection_site_predictors` `character`. Vector of detection predictors
#'     to model as random zero-sum coefficients. Default: `NULL`.
#'   * `survey_predictors` `character`. Vector of survey predictors to model as
#'     random zero-sum coefficients. Default: `NULL`.
#'   * `survey` `logical`. If `TRUE`, models region-level random survey effects
#'     hierarchically across regions, using a mean function with zero-sum
#'     region-level offsets (per species). Default: `FALSE`.
#'   * `season` `logical`. If `TRUE`, models random season effects on detection
#'     hierarchically across regions, using a mean function with region-level
#'     offsets (per species). Default: `FALSE`.
#'   * `season_occ` `logical`. If `TRUE`, models random season effects on
#'     occupancy hierarchically across regions. Default: `FALSE`.
#'   * `overdispersion` `logical`. If `TRUE`, uses region-level overdispersion
#'     parameters for negative binomial or geometric Poisson models. Default:
#'     `FALSE`.
#' @param exposure_params A named `list` controlling exposure effects. Default:
#'   `list()`; omitted elements use the following defaults:
#'   * `delay` `logical` or named `list` indicating whether each exposure type
#'     has a delayed peak. A single value applies to all types; list names must
#'     match the exposure types. Default: `FALSE`.
#'   * `max_dist` Non-negative numeric scalar or named `list` giving the maximum
#'     distance in km at which each spatial exposure type affects a site. A
#'     single value applies to all spatial types; list names must match the
#'     exposure types. Default: `NULL`, which uses the largest observed
#'     site-exposure distance for each type.
#'   * `max_lag` Non-negative numeric scalar or named `list` giving the maximum
#'     exposure lag in survey periods for each exposure type. A single value
#'     applies to all types; list names must match the exposure types. The
#'     boundary is inclusive and `0` retains only same-survey effects. Default:
#'     `NULL` (no lag truncation).
#' @param overdispersion Overdispersion model for the observation process. One
#'   of `"nb"` (negative binomial, default), `"gp"` (geometric Poisson),
#'   `"none"` (Poisson), or [olre()] for observation-level random effects.
#'   [olre()] defaults to an unstructured random effect (`olre("mvn")`); pass a
#'   [gp()] object to `olre()` (e.g. `olre(gp())`) for a Gaussian-process
#'   structured effect.
#' @param variance_decomposition `character`. Prior for variance partitions.
#'   One of `"logistic-normal"` (default) or `"dirichlet"`.
#' @param ppc `character`. Posterior predictive checks to compute. One of `"y"`
#'   (default), `"Q"`, or `"none"`. `"y"` returns the full
#'   `[N, S]` prediction array (`yrep`); `"Q"` returns only the `[IK, S]`
#'   aggregated counts for each deployment (`Qrep`). For large datasets,
#'   `"Q"` or `"none"` can substantially reduce memory usage and sampling time.
#' @param loo_draws Non-negative integer. Number of Monte Carlo draws used to
#'   marginalise site-level random effects in the pointwise log-likelihood.
#'   Default: `100`, which replaces the conditional values in `log_lik` with
#'   Monte Carlo estimates computed as the log mean likelihood across
#'   independent random-effect draws (`log_mean_exp`, not the mean of the
#'   log-likelihoods). Set to `0` to return the conditional log-likelihood
#'   without Monte Carlo integration. Only used when site-level random effects
#'   are included. Larger values improve Monte Carlo precision at additional
#'   computational cost.
#' @param sampler `character`. HMC sampler. One of `"nuts"` (default) or
#'   `"walnuts"`.
#' @param center `logical`. If `TRUE`, uses centered parameterisations for model
#'   effects. Default: `FALSE` (non-centered parameterisations).
#' @param threads Positive integer. Number of threads for within-chain
#'   parallelisation via `reduce_sum()`. Default: `1` (no parallelisation).
#'   The total number of threads used is `threads * chains`, so for optimal
#'   performance set `threads = floor(available_cores / chains)`. For example,
#'   8 cores with 4 chains gives `threads = 2`.
#' @param grainsize Positive integer. Chunk size for within-chain
#'   parallelisation when `threads > 1`. For data with multiple regions, chunks
#'   are number of regions; otherwise it is number of sites in each slice.
#'   Default: `1`, which lets Stan automatically determine the optimal chunk
#'   size. Increase if you have many sites or regions and want to reduce
#'   parallelisation overhead. See the
#'   \href{https://mc-stan.org/docs/stan-users-guide/parallelization.html#reduce-sum-grainsize}{Stan
#'   User's Guide} for details on tuning grainsize.
#' @param ... Additional arguments passed to [stanli::sample_model()] when
#'   `sampler = "nuts"` or [stanli::sample_walnuts()] when
#'   `sampler = "walnuts"`.
#'
#' @return A `countr_fit` object, which extends the fitted `stanli` object with
#'   countr-specific attributes:
#'   \describe{
#'     \item{`stan_data`}{The full Stan data list passed to the model,
#'       including prior hyperparameters.}
#'     \item{`countr_data`}{The original `countr_data` object from
#'       [make_data()].}
#'   }
#' @seealso [make_data()], [set_priors()], [gp()], [olre()], and
#'   [pp_check.countr_fit()]. The statistical model is described in
#'   `vignette("model")`.
#' @export
countr <- function(
  data,
  prior = set_priors(verbose = FALSE),
  stan_file = NULL,
  random = list(),
  region_params = list(),
  exposure_params = list(),
  overdispersion = c("nb", "gp", olre(), "none"),
  variance_decomposition = c("logistic-normal", "dirichlet"),
  ppc = c("y", "Q", "none"),
  sampler = c("nuts", "walnuts"),
  center = FALSE,
  loo_draws = 100L,
  threads = 1L,
  grainsize = 1L,
  ...
) {
  # input checks
  if (!inherits(data, "countr_data")) {
    cli::cli_warn(
      "{.arg data} is not a {.cls countr_data} object from {.fun make_data}."
    )
  }
  if (!inherits(prior, "countr_priors")) {
    cli::cli_warn(
      "{.arg prior} is not a {.cls countr_priors} object from
      {.fun set_priors}."
    )
  }

  # match arguments
  is_olre <- inherits(overdispersion, "olre")
  if (!is_olre) {
    # the default vector mixes strings with an olre() object, so resolve its
    # first (default) element before matching
    if (is.list(overdispersion)) {
      overdispersion <- overdispersion[[1L]]
    }
    overdispersion <- match.arg(overdispersion, c("nb", "gp", "none"))
  }
  variance_decomposition <- match.arg(variance_decomposition)
  ppc <- match.arg(ppc)

  # dynamic indicator
  dyn <- any(data$tau > 0)

  # check random survey effects
  if (data$J == 1) {
    if (!identical(random$survey, "none")) {
      random$survey <- "none"
      cli::cli_warn(
        "Random survey effects are omitted for single survey models."
      )
    }
  }

  # prepare random effects
  random <- make_random(random, data$K, dyn)

  # spatial checks
  if (all(data$XY == 0)) {
    spatial <- intersect(c("site", "site_occ"), names(random))
    spatial_misuse <- names(purrr::keep(random[spatial], ~ inherits(., "gp")))
    if (length(spatial_misuse)) {
      cli::cli_warn(
        'No site coordinates found in {.arg data}. Setting {.arg random = "mvn"}
        for element{?s} {.val {spatial_misuse}}. Supply {.arg latitude} and
        {.arg longitude} in {.fun make_data} to enable the spatial GP{?s}.'
      )
      random$site$kernel <- 0
      if (data$K > 1) {
        random$site_occ$kernel <- 0
      }
    }
  }

  # add period
  default_period <- round(365 / attr(data, "survey_length"), 1)
  if (with(random$survey, kernel && periodic && period == 0)) {
    random$survey$period <- default_period
  }

  # site effects
  site_effects <- any(purrr::map_lgl(
    random[intersect(c("site", "site_occ"), names(random))],
    ~ .$random == 1
  ))
  site_gp <- any(purrr::map_lgl(
    random[intersect(c("site", "site_occ"), names(random))],
    ~ .$kernel > 0
  ))

  # regions effects
  region_defaults <- list(
    intercepts = TRUE,
    occupancy_site_predictors = NULL,
    detection_site_predictors = NULL,
    survey_predictors = NULL,
    survey = FALSE,
    season = FALSE,
    season_occ = FALSE,
    overdispersion = FALSE
  )
  region_params <- utils::modifyList(region_defaults, region_params)

  A_r <- J_r <- OD_r <- 0L
  K_r <- c(0L, 0L)
  P_r <- P_cat_r <- P_ord_r <- rep(0L, 3)
  P_r_idx <- P_cat_r_idx <- P_ord_r_idx <- matrix(0L, 3, 0)

  if (data$R == 1) {
    if (!identical(region_params, region_defaults)) {
      cli::cli_abort(
        "{.arg region_params} only applicable when multiple regions are
        included."
      )
    }
  } else {
    A_r <- as.integer(region_params$intercepts)
    if (random$survey$random) {
      J_r <- as.integer(region_params$survey)
    } else if (region_params$survey) {
      cli::cli_abort(
        'Set {.arg region_params = list(survey = FALSE)} when
        {.arg random = list(survey = "none")}.'
      )
    }
    if (!is_olre && overdispersion %in% c("nb", "gp")) {
      OD_r <- as.integer(region_params$overdispersion)
    } else if (region_params$overdispersion) {
      cli::cli_abort(
        'Set {.arg region_params = list(overdispersion = FALSE)} unless
        {.arg overdispersion} is {.val nb} or {.val gp}.'
      )
    }
    if (random$season_occ$random) {
      K_r[1] <- as.integer(region_params$season_occ)
    } else if (region_params$season_occ) {
      cli::cli_abort(
        'Set {.arg region_params = list(season_occ = FALSE)} when
        {.arg random = list(season_occ = "none")}.'
      )
    }
    if (random$season$random) {
      K_r[2] <- as.integer(region_params$season)
    } else if (region_params$season) {
      cli::cli_abort(
        'Set {.arg region_params = list(season = FALSE)} when
        {.arg random = list(season = "none")}.'
      )
    }

    # validate predictor names and return indices per predictor type
    idx_list <- purrr::imap(
      list(
        occupancy_site_predictors = "1",
        detection_site_predictors = "2",
        survey_predictors = "3"
      ),
      \(suffix, param) {
        predictors <- region_params[[param]]
        if (!is.null(predictors)) {
          pred_names <- purrr::map(
            data[paste0(c("X", "X_cat", "X_ord"), suffix)],
            colnames
          )

          unknown <- setdiff(predictors, unlist(pred_names))
          if (length(unknown)) {
            cli::cli_abort(
              "The following {.arg {param}} supplied for {.arg region_params}
              do not exist: {.val {unknown}}."
            )
          }

          purrr::map(pred_names, ~ which(.x %in% predictors))
        }
      }
    )

    results <- purrr::imap(
      list(P_r = 1L, P_cat_r = 2L, P_ord_r = 3L),
      \(slot, name) {
        rows <- purrr::map(
          idx_list,
          \(x) if (is.null(x)) integer(0) else x[[slot]]
        )
        ncols <- max(lengths(rows))
        idx <- matrix(0L, nrow = 3, ncol = ncols)
        for (i in seq_along(rows)) {
          idx[i, seq_along(rows[[i]])] <- rows[[i]]
        }
        list(P = lengths(rows), idx = idx)
      }
    )

    P_r <- results$P_r$P
    P_cat_r <- results$P_cat_r$P
    P_ord_r <- results$P_ord_r$P
    P_r_idx <- results$P_r$idx
    P_cat_r_idx <- results$P_cat_r$idx
    P_ord_r_idx <- results$P_ord_r$idx
  }

  # exposure parameters
  exposure_defaults <- list(delay = FALSE, max_dist = NULL, max_lag = NULL)
  exposure_params <- utils::modifyList(exposure_defaults, exposure_params)

  if (
    is.logical(exposure_params$delay) &&
      length(exposure_params$delay) == 1L &&
      !is.na(exposure_params$delay)
  ) {
    data$E_delay <- rep(as.integer(exposure_params$delay), data$P_exp)
  } else {
    if (!is.list(exposure_params$delay)) {
      cli::cli_abort(
        "{.arg exposure_params$delay} must be {.cls logical} or a named {.cls list}."
      )
    } else {
      valid_values <- vapply(
        exposure_params$delay,
        \(x) is.logical(x) && length(x) == 1L && !is.na(x),
        logical(1L)
      )
      if (
        is.null(names(exposure_params$delay)) ||
          any(!nzchar(names(exposure_params$delay))) ||
          anyDuplicated(names(exposure_params$delay)) ||
          !all(valid_values)
      ) {
        cli::cli_abort(
          "{.arg exposure_params$delay} must be a logical scalar or a named list of logical scalars."
        )
      }
      types <- levels(attr(data, "exposures")$.exposureType)
      defaults <- setNames(rep(FALSE, data$P_exp), types)
      unknown <- setdiff(names(exposure_params$delay), types)
      if (length(unknown)) {
        cli::cli_abort(
          "The following {.arg exposureType} supplied for {.arg delay}
          do not exist: {.val {unknown}}."
        )
      }
      exposure_params$delay <- utils::modifyList(
        as.list(defaults),
        exposure_params$delay
      )
      data$E_delay <- as.integer(unlist(exposure_params$delay))
    }
  }

  if (data$P_exp) {
    data <- truncate_exposure_lags(data, exposure_params$max_lag)
  }
  exposure_distances <- prepare_exposure_distances(
    data,
    exposure_params$max_dist
  )

  # scalar argument checks
  if (!rlang::is_integerish(loo_draws) || loo_draws < 0) {
    cli::cli_abort("{.arg loo_draws} must be a non-negative integer.")
  } else if (!site_effects && loo_draws != 100L) {
    cli::cli_warn(
      "{.arg loo_draws} only used when site effects or OLREs are included."
    )
  }

  if (!rlang::is_integerish(threads) || threads < 1) {
    cli::cli_abort("{.arg threads} must be a positive integer.")
  } else if (!rlang::is_integerish(grainsize) || grainsize < 0) {
    cli::cli_abort("{.arg grainsize} must be a positive integer.")
  } else if (data$R > 1 && random$site$kernel && grainsize > data$R) {
    cli::cli_abort(
      "{.arg grainsize} should be less than the number of regions."
    )
  } else if (grainsize > data$I) {
    cli::cli_abort(
      "{.arg grainsize} should be less than the number of sites."
    )
  }
  sampler <- match.arg(sampler, c("nuts", "walnuts"))

  # build Stan data list
  stan_data <- c(
    unclass(data),
    list(
      A_r = A_r,
      P_r = P_r,
      P_r_idx = P_r_idx,
      P_cat_r = P_cat_r,
      P_cat_r_idx = P_cat_r_idx,
      P_ord_r = P_ord_r,
      P_ord_r_idx = P_ord_r_idx,
      J_r = J_r,
      OD_r = OD_r,
      K_r = K_r,
      I_spat = exposure_distances$I_spat,
      I_e = exposure_distances$I_e,
      i_e = exposure_distances$i_e
    ),
    list(
      random = purrr::map_int(random, ~ .$random),
      kernel = c(
        purrr::map_int(random, ~ .$kernel),
        if (is_olre) overdispersion$kernel else 0L
      ),
      period = random$survey$period,
      OD = if (is_olre) {
        1L
      } else {
        switch(
          overdispersion,
          "none" = 0L,
          "nb" = 2L,
          "gp" = 3L
        )
      },
      dirichlet = as.integer(variance_decomposition == "dirichlet"),
      PPC = switch(ppc, "none" = 0L, "y" = 1L, "Q" = 2L),
      dyn = as.integer(dyn),
      grainsize = if (threads > 1L) as.integer(grainsize) else 0L,
      D = as.integer(loo_draws),
      nc = as.integer(!center)
    ),
    unclass(prior)
  )

  # GP labels
  kernel_label <- \(k) c("exp. quad.", "Matern 3/2", "Matern 5/2")[k]
  fmt_effect <- \(x, role = NULL) {
    if (inherits(x, "gp")) {
      paste0(
        "GP (",
        paste(c(role, kernel_label(x$kernel)), collapse = ", "),
        ")"
      )
    } else {
      paste0(
        if (x$random) "MVN" else "None",
        if (!is.null(role)) paste0(" (", role, ")")
      )
    }
  }
  od_label <- if (is_olre) {
    paste0(
      "OLRE (",
      if (overdispersion$kernel > 0) {
        paste0("GP, ", kernel_label(overdispersion$kernel))
      } else {
        "unstructured"
      },
      ")"
    )
  } else {
    switch(
      overdispersion,
      "none" = "None (Poisson)",
      "nb" = "Negative Binomial",
      "gp" = "Geometric Poisson"
    )
  }

  # log model components
  cli::cli_inform(c(
    "Components: ",
    " " = "Site effects: {fmt_effect(random$site, if (data$K > 1) 'detection')}\\
          {if (data$K > 1) paste0(', ', fmt_effect(random$site_occ, 'occupancy'))}",
    " " = "Survey effects: {fmt_effect(random$survey)}\\
          {if (inherits(random$survey, 'gp') && random$survey$periodic) ', periodic kernel: yes'}",
    if (with(random$survey, kernel && periodic && period == default_period)) {
      c(
        " " = "\u00a0\u00a0Period not specified. Defaulting to period = \
           {default_period} (annual cycle with \
           {attr(data, 'survey_length')}-day surveys)"
      )
    },
    if (data$K > 1) {
      c(
        " " = "Season effects: {fmt_effect(random$season, 'detection')},
           {fmt_effect(random$season_occ, 'occupancy')}"
      )
    },
    " " = "Overdispersion: {od_label}",
    " " = "Variance decomposition: {switch(variance_decomposition,
                                         'dirichlet' = 'Dirichlet',
                                         'logistic-normal' = 'Logistic-normal')}",
    " " = "Posterior predictions: {switch(ppc, 'y' = 'y', 'Q' = 'Q only', 'none' = 'none')}",
    if (site_effects) {
      c(" " = "LOO Monte Carlo draws: {loo_draws}")
    },
    " " = "Sampler: {switch(sampler, 'nuts' = 'NUTS', 'walnuts' = 'WALNUTS')}"
  ))

  sampler_fn <- switch(
    sampler,
    nuts = stanli::sample_model,
    walnuts = stanli::sample_walnuts
  )
  fit <- stanli::stanli_model(
    file = stan_file %||% system.file("stan/countr.stan", package = "countr"),
    data = stan_data,
    threads_per_chain = threads,
    # include_paths = system.file("stan", package = "countr"),
    parallel_blas = TRUE
  ) |>
    sampler_fn(...)

  class(fit) <- c("countr_fit", class(fit))
  attr(fit, "stan_data") <- stan_data
  attr(fit, "countr_data") <- data
  attr(fit, "linpred_cache") <- new.env(parent = emptyenv())
  cli::cli_inform(c(
    "i" = 'Done. Stan data (including priors) and countr data stored as
          attributes. Access with {.code attr(fit, "stan_data")} and
          {.code attr(fit, "countr_data")}.'
  ))
  fit
}

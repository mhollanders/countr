#' Prepare data for the countr model
#'
#' Transforms raw deployment and observation data into a named list suitable
#' for passing to [countr()]. Follows the
#' [camtrapDP](https://tdwg.github.io/camtrap-dp/) data format by default.
#' Site coordinates are automatically projected from WGS84 longitude/latitude
#' to UTM (km), with the zone auto-detected from the mean longitude.
#'
#' @param deployments A dataframe of deployment information, one row per
#'   site (and potentially season). Must contain columns `locationID`,
#'   `deploymentStart`, and `deploymentEnd` (or equivalents specified via the
#'   corresponding arguments). Must also contain `longitude` and `latitude`
#'   columns for spatial effects and exposure distances. If multiple seasons,
#'   must also contain column `season`.
#' @param observations A dataframe of observation records. Must contain
#'   columns `locationID`, `eventStart`, `scientificName`, and `count`
#'   (or equivalents specified via the corresponding arguments).
#' @param failures Optional dataframe of deployment failure periods. Must contain
#'   columns `locationID`, `failureStart`, and `failureEnd`, with each row
#'   corresponding to one failure period at a `locationID` from `failureStart`
#'   to `failureEnd` (inclusive). See [find_failures()].
#' @param locationID <[`data-masking`][rlang::args_data_masking]> Column
#'   name for sites. Retains levels if supplied as factor.  Default:
#'   `locationID`.
#' @param deploymentStart <[`data-masking`][rlang::args_data_masking]> `Date`.
#'   Column name for deployment start dates in `deployments`. Default:
#'   `deploymentStart`.
#' @param deploymentEnd <[`data-masking`][rlang::args_data_masking]> `Date.`
#'   Column name for deployment end dates in `deployments`. Default:
#'   `deploymentEnd`.
#' @param longitude <[`data-masking`][rlang::args_data_masking]> `numeric`.
#'   Column name for WGS84 longitude in `deployments` (and `exposures` if
#'   included). Default: `longitude`.
#' @param latitude <[`data-masking`][rlang::args_data_masking]> `numeric`.
#'   Column name for WGS84 latitude in `deployments` (and `exposures` if
#'   included). Default: `latitude`.
#' @param region <[`data-masking`][rlang::args_data_masking]> Optional column in
#'   `deployments` specifying region, defined as a group of sites (e.g., grids).
#'   Facilitates region-level parameter estimation and faster model fits when
#'   spatial site effects are included in [countr()]. If the column is not
#'   present in `deployments`, all observations are treated as a single region.
#'   Default: `region`.
#' @param season <[`data-masking`][rlang::args_data_masking]> Optional column
#'   specifying season in `deployments`. The column must be a factor to ensure
#'   correct ordering. If the column is not present, a single season is assumed.
#'   Default: `season`. See [find_seasons()].
#' @param eventStart <[`data-masking`][rlang::args_data_masking]> `POSIXt`.
#'   Column name for observation timestamps in `observations`. Default:
#'   `eventStart`.
#' @param scientificName <[`data-masking`][rlang::args_data_masking]> Column
#'   name for species names in `observations`. Retains levels if supplied as
#'   factor. Default: `scientificName`.
#' @param count <[`data-masking`][rlang::args_data_masking]> `integerish`.
#'   Column name for number of individuals per observation record. Default:
#'   `count`.
#' @param failureStart <[`data-masking`][rlang::args_data_masking]> `Date`.
#'   Column name for failure start dates in `failures`. Default:
#'   `failureStart`.
#' @param failureEnd <[`data-masking`][rlang::args_data_masking]> `Date`. Column
#'   name for failure end dates (inclusive) in `failures`. Default:
#'   `failureEnd`.
#' @param survey_length Positive integer. Defines the length of each survey
#'   period in days. Observations are aggregated within each survey period by
#'   summing `count`, and recording effort (`Delta`) is computed as the fraction
#'   of the survey length the site was active. For example, `survey_length = 7`
#'   aggregates to weekly survey periods, with `Delta` ranging from 0 (failed
#'   all week) to 1 (active all week). Longer periods reduce the number of
#'   surveys `J` but increase the counts per survey, trading off temporal
#'   resolution against model complexity and the closure assumption within a
#'   survey period. Default: `1L`.
#' @param window_minutes Non-negative numeric. Observations are grouped into
#'   fixed-duration windows (per site and species), retaining the record with
#'   the highest `count` from each window via [window_observations()]. Set to
#'   `0` to disable windowing. Default: `30`.
#' @param day_start Whether survey days start at `"midnight"` or `"midday"`.
#'    Default: `"midday"`.
#' @param occupancy_site_predictors Optional dataframe of site-level
#'   covariates for the occupancy submodel. Must contain a `locationID` column
#'   with the same entries as `deployments`. Predictor columns must be `numeric`
#'   (continuous), `factor` (unordered categorical), or `ordered factor`
#'   (ordinal). If multiple seasons, must also contain a `season` column and
#'   values must be supplied for each season.
#' @param detection_site_predictors Optional dataframe of site-level
#'   covariates for the detection submodel. Same column-type rules as
#'   `occupancy_site_predictors`. If identical to
#'   `occupancy_site_predictors`, the same matrices are reused.
#' @param survey_predictors Optional dataframe of site-by-survey level
#'   covariates, with one row per site and date. Must contain `locationID`
#'   and `date` columns. Predictor columns follow the same type rules as the
#'   site-level predictor dataframes. Must cover the full deployment period for
#'   each `locationID`.
#' @param date <[`data-masking`][rlang::args_data_masking]> Column name for
#'   dates in `survey_predictors` and `exposures`. Default: `date`.
#' @param summary_functions An optional named list mapping continuous survey
#'   predictor column names to summary functions, used when aggregating survey
#'   predictors over `survey_length`-length periods. Each value can be a
#'   function name as a string (e.g. `"sum"`) or a function object (e.g. `sum`).
#'   Numeric predictors not named in `summary_functions` are summarised with
#'   `mean`; categorical and ordinal predictors are summarised with the
#'   modal value. Default: `NULL`.
#' @param scale_predictors Logical. If `TRUE`, continuous predictors are scaled
#'   to zero mean and unit scale. Survey predictors are scaled using parameters
#'   derived from site-averaged values per survey period array, so that spatial
#'   variation across sites does not inflate the scaling. Scaling parameters
#'   (means and SDs) are stored as an attribute. Default: `TRUE`.
#' @param exposures A dataframe of exposures which are modeled with gamma decay
#'   distributed lag functions. Must contain columns `exposureID`, `date`,
#'   `longitude`, and `latitude` (or equivalents specified via the corresponding
#'   arguments). Optionally, allows `exposureType` and `exposureQty`.
#' @param exposureID <[`data-masking`][rlang::args_data_masking]> Column
#'   name of exposures sites. Retains levels if supplied as factor. Default:
#'   `exposureID`.
#' @param exposureType <[`data-masking`][rlang::args_data_masking]> Optional
#'   column name distinguishing between types of exposures in `exposures`.
#'   Default: `exposureType`.
#' @param exposureQty <[`data-masking`][rlang::args_data_masking]>
#'   Optional column name for magnitude (quantity) of exposure in `exposures`.
#'   If not supplied, defaults to 1. Default: `exposureQty`.
#' @param verbose Logical. If `TRUE` (default), prints data.
#'
#' @return A named list of class `"countr_data"` containing all inputs
#'   required by the countr Stan model, except for model specification
#'   arguments which are added by [countr()]. The list contains the dimension
#'   scalars (`N`, `I`, `IK`, `J`, `K`, `R`, `S`), response counts (`y`, `Q`),
#'   recording effort (`Delta`), site coordinates (`XY`), and the encoded
#'   design matrices and indices for all predictors. Field names and shapes
#'   match the data block of `countr.stan`; see the Stan program for the full
#'   specification.
#'   The object also carries the following attributes, accessible via
#'   [attr()]:
#'   \describe{
#'     \item{`deployments`}{The processed `deployments`.}
#'     \item{`failures`}{The processed `failures`, or `NULL`.}
#'     \item{`observations`}{The process `observations`.}
#'     \item{`exposures`}{The aggregated `exposures`, or `NULL`.}
#'     \item{`sites`}{Character vector of site identifiers.}
#'     \item{`regions`}{Character vector of region identifiers.}
#'     \item{`surveys`}{One-column tibble of survey start dates.}
#'     \item{`seasons`}{Character vector of season identifiers.}
#'     \item{`species`}{Character vector of species names.}
#'     \item{`utm_crs`}{Character. PROJ string of the UTM coordinate reference
#'       system used to transform site and exposure coordinates.}
#'     \item{`scaling`}{List of means and standard deviations used to standardise
#'       continuous predictors, or `NULL` if `scale_predictors = FALSE`.}
#'     \item{`levels`}{Named list of category levels for categorical and ordinal
#'       predictors.}
#'     \item{`reference_dates`}{Earliest deployment start and latest deployment
#'       end per season.}
#'     \item{`survey_length`}{Survey length in days.}
#'     \item{`window_minutes`}{Observation window width in minutes.}
#'     \item{`day_start`}{Start time used to assign observations to survey days.}
#'   }
#'
#' @seealso [countr()], [plot_deployments()], [plot_observations()],
#'   [thin_observations()], [window_observations()], [find_failures()],
#'   [find_seasons()]
#'   The model is described in detail in `vignette("model")`.
#' @export
make_data <- function(
  deployments,
  observations,
  failures = NULL,
  locationID = locationID,
  deploymentStart = deploymentStart,
  deploymentEnd = deploymentEnd,
  longitude = longitude,
  latitude = latitude,
  region = region,
  season = season,
  eventStart = eventStart,
  scientificName = scientificName,
  count = count,
  failureStart = failureStart,
  failureEnd = failureEnd,
  survey_length = 1L,
  window_minutes = 30,
  day_start = c("midday", "midnight"),
  occupancy_site_predictors = NULL,
  detection_site_predictors = NULL,
  survey_predictors = NULL,
  date = date,
  summary_functions = NULL,
  scale_predictors = TRUE,
  exposures = NULL,
  exposureID = exposureID,
  exposureType = exposureType,
  exposureQty = exposureQty,
  verbose = TRUE
) {
  # deployments
  .deployments <- make_deployments(
    deployments,
    {{ locationID }},
    {{ deploymentStart }},
    {{ deploymentEnd }},
    {{ region }},
    {{ season }},
    {{ longitude }},
    {{ latitude }}
  )
  .utm_crs <- attr(.deployments, "utm_crs")

  # levels and dimensions
  K_lvl <- levels(.deployments$.season)
  K <- length(K_lvl)
  I_lvl <- levels(.deployments$.locationID)
  I <- length(I_lvl)
  if (I == 1L) {
    cli::cli_abort("countr requires more than one site (`locationID`).")
  }
  R_lvl <- levels(.deployments$.region)
  R <- length(R_lvl)

  # reference dates and season intervals
  .ref_date <- min(.deployments$.deploymentStart)
  .reference_dates <- .deployments |>
    dplyr::summarise(
      .start = min(.deploymentStart),
      .end = max(.deploymentEnd),
      .by = .season
    ) |>
    dplyr::arrange(.season)
  .seasons <- dplyr::mutate(
    .reference_dates,
    .interval = as.numeric(difftime(
      .start,
      dplyr::lag(.start, default = .start[1]),
      units = "days"
    )) /
      365.25
  ) |>
    dplyr::pull(.interval) |>
    cumsum() |>
    array(K)
  .tau <- dplyr::mutate(
    .deployments,
    .tau = difftime(
      .deploymentStart,
      dplyr::lag(.deploymentEnd),
      units = "days"
    ) |>
      as.numeric() /
      365.25,
    .by = .locationID
  ) |>
    tidyr::drop_na() |>
    dplyr::pull(.tau)

  # expand deployments to dates and incorporate failures
  .failures <- make_failures(
    failures,
    .deployments,
    {{ locationID }},
    {{ failureStart }},
    {{ failureEnd }}
  )
  .daily_grid <- make_daily_grid(.deployments, .failures)

  # aggregate surveys and initialise data
  if (!rlang::is_integerish(survey_length) || survey_length < 1) {
    cli::cli_abort("{.arg survey_length} must be a positive integer.")
  }
  data <- dplyr::mutate(
    .daily_grid,
    .survey = aggregate_by_days(.date, .ref_date, survey_length)
  ) |>
    dplyr::summarise(
      .Delta = sum(.Delta) / survey_length,
      .by = c(.locationID, .region, .season, .survey)
    ) |>
    dplyr::filter(.Delta > 0)

  # site, season, and survey indices
  site_indices <- dplyr::count(data, .locationID, .season, name = "J")
  IK <- nrow(site_indices)
  K_i <- dplyr::count(site_indices, .locationID, name = "K_i") |>
    dplyr::pull(K_i)
  I_k <- dplyr::count(site_indices, .season, name = "I_k") |> dplyr::pull(I_k)
  J_ik <- site_indices$J
  J_k <- dplyr::distinct(data, .season, .survey) |>
    dplyr::count(.season, name = "J_k") |>
    dplyr::pull(J_k) |>
    array(K)
  J <- sum(J_k)
  i_k <- dplyr::mutate(site_indices, i = as.integer(.locationID)) |>
    dplyr::pull(i)
  k_i <- dplyr::mutate(site_indices, k = as.integer(.season)) |> dplyr::pull(k)

  survey_indices <- dplyr::mutate(data, j = dplyr::dense_rank(.survey))
  j_ik <- survey_indices$j

  kappa_indices <- dplyr::count(survey_indices, .season, .survey, j) # |> dplyr::filter(n > 1)
  J2_k <- dplyr::count(kappa_indices, .season) |> dplyr::pull(n) |> array(K)
  J2 <- sum(J2_k)
  j2 <- kappa_indices$j
  .surveys <- dplyr::distinct(kappa_indices, .survey) |>
    dplyr::arrange(.survey) |>
    dplyr::pull(.survey) |>
    as.double()

  # region indices
  .region <- dplyr::distinct(
    .deployments,
    .locationID,
    r = as.integer(.region)
  ) |>
    dplyr::pull(r)
  I_r <- dplyr::distinct(.deployments, .locationID, .region) |>
    dplyr::count(.region) |>
    dplyr::pull(n) |>
    array(R)
  region_indices <- dplyr::count(
    data,
    .season,
    .survey,
    r = as.integer(.region)
  ) |>
    # dplyr::filter(n > 1) |>
    dplyr::select(-n)
  R_k <- dplyr::distinct(region_indices, .season, r) |>
    dplyr::count(.season) |>
    dplyr::pull(n) |>
    array(K)
  R_kj <- dplyr::count(region_indices, .season, .survey) |> dplyr::pull(n)
  r_k <- dplyr::distinct(region_indices, .season, r) |> dplyr::pull(r)
  r_k <- array(r_k, length(r_k))
  r_kj <- dplyr::arrange(region_indices, .survey, r) |> dplyr::pull(r)
  r_kj <- array(r_kj, length(r_kj))

  # observations
  day_start <- match.arg(day_start, c("midday", "midnight"))
  .observations <- make_observations(
    observations,
    .deployments,
    {{ locationID }},
    {{ eventStart }},
    {{ scientificName }},
    {{ count }}
  )
  S_lvl <- levels(.observations$.scientificName)
  S <- length(S_lvl)

  # remove observations outside deployment period
  n_before <- nrow(.observations)
  .observations <- dplyr::inner_join(
    dplyr::mutate(
      .observations,
      .date = lubridate::as_date(.eventStart)
    ),
    dplyr::select(
      .deployments,
      .locationID,
      .season,
      .deploymentStart,
      .deploymentEnd
    ) |>
      # A midday deployment's final recording day can run into the next morning.
      dplyr::mutate(
        .deploymentEnd = .deploymentEnd +
          if (day_start == "midday") 1L else 0L
      ),
    by = dplyr::join_by(
      .locationID,
      dplyr::between(
        .date,
        .deploymentStart,
        .deploymentEnd
      )
    ),
    relationship = "many-to-many"
  )
  n_after <- nrow(.observations)
  n_removed <- n_before - n_after
  if (n_removed) {
    cli::cli_inform(
      "{n_removed} event{?s} outside the deployment window {?was/were} removed
      ({n_after} remaining)..."
    )
  } else {
    cli::cli_inform("No events outside the deployment window...")
  }

  # modify date for midday (unless deployment date)
  if (day_start == "midday") {
    .observations <- dplyr::mutate(
      .observations,
      .date = dplyr::if_else(
        .date != .deploymentStart,
        lubridate::as_date(.eventStart - lubridate::hours(12)),
        .date
      )
    )
  }

  # window observations
  .observations_windowed <- window_observations(
    .observations,
    .locationID,
    .scientificName,
    .eventStart,
    .count,
    window_minutes
  )

  # aggregate and complete data
  .observations_aggregated <- dplyr::mutate(
    .observations_windowed,
    .survey = aggregate_by_days(.date, .ref_date, survey_length),
  ) |>
    dplyr::summarise(
      .y = sum(as.integer(.count)),
      .by = c(.locationID, .survey, .scientificName)
    )
  data <- tidyr::expand_grid(data, .scientificName = factor(S_lvl, S_lvl)) |>
    dplyr::left_join(
      .observations_aggregated,
      by = c(".locationID", ".survey", ".scientificName")
    ) |>
    dplyr::mutate(.y = tidyr::replace_na(.y, 0L))
  y <- tidyr::pivot_wider(
    data,
    names_from = .scientificName,
    values_from = .y
  ) |>
    dplyr::select(dplyr::all_of(S_lvl)) |>
    as.matrix() |>
    unname()
  Q <- dplyr::summarise(
    data,
    Q = sum(.y),
    .by = c(.locationID, .season, .scientificName)
  ) |>
    tidyr::pivot_wider(names_from = .scientificName, values_from = Q) |>
    dplyr::select(dplyr::all_of(S_lvl)) |>
    as.matrix() |>
    unname()

  # site coordinates
  XY <- dplyr::distinct(.deployments, .locationID, X, Y) |>
    dplyr::select(X, Y) |>
    as.matrix() |>
    unname()

  # site predictors
  .occupancy_site_predictors <- make_site_predictors(
    occupancy_site_predictors,
    .deployments,
    {{ locationID }},
    {{ season }}
  )
  enc1 <- encode_predictors(
    .occupancy_site_predictors,
    data,
    "site",
    scale_predictors = scale_predictors
  )

  if (isTRUE(all.equal(occupancy_site_predictors, detection_site_predictors))) {
    enc2 <- enc1
  } else {
    .detection_site_predictors <- make_site_predictors(
      detection_site_predictors,
      .deployments,
      {{ locationID }},
      {{ season }}
    )
    enc2 <- encode_predictors(
      .detection_site_predictors,
      data,
      "site",
      scale_predictors = scale_predictors
    )
  }
  # survey predictors
  survey_predictors <- make_survey_predictors(
    survey_predictors,
    .daily_grid,
    {{ locationID }},
    {{ date }}
  )
  enc3 <- encode_predictors(
    survey_predictors,
    data,
    "survey",
    .reference_dates,
    summary_functions,
    survey_length,
    scale_predictors
  )
  enc3$X_mean <- enc3$X_mean[j2, , drop = FALSE]
  enc3$X_plus <- pseudo_inverse_svd(enc3$X_mean)

  # predictor dimensions
  P <- purrr::map_int(list(enc1$X, enc2$X, enc3$X), ncol)
  P_cat <- purrr::map_int(list(enc1$X_cat, enc2$X_cat, enc3$X_cat), ncol)
  C <- cat_levels(list(enc1$X_cat, enc2$X_cat, enc3$X_cat))
  P_ord <- purrr::map_int(list(enc1$X_ord, enc2$X_ord, enc3$X_ord), ncol)
  O <- pmax(cat_levels(list(enc1$X_ord, enc2$X_ord, enc3$X_ord)) - 1, 0)
  C_sum <- rowSums(C)
  P_aug <- P + C_sum - P_cat + P_ord

  # exposures
  .exposures <- make_exposures(
    exposures,
    {{ exposureID }},
    {{ date }},
    {{ exposureType }},
    {{ exposureQty }},
    {{ longitude }},
    {{ latitude }}
  )
  if (is.null(.exposures)) {
    P_exp <- I2 <- E <- 0
    I2_p <- i2_p <- E_p <- p_e <- I2_e <- i2_e <- L_p <- ell_p <- E_delay <- E_spatial <- numeric()
    e_f_l <- matrix(0, 0L, 2L)
    ell_idx <- matrix(0L, J, 0L)
    XY2 <- matrix(0, I2, 0L)
    dist <- matrix(0, I, 0L)
    X_exp <- matrix(0, 0L, 0L)
  } else {
    # remove
    n_before <- nrow(.exposures)
    .exposures <- dplyr::filter(.exposures, .date <= max(data$.survey))
    n_after <- nrow(.exposures)
    if (n_after < n_before) {
      cli::cli_inform(
        "{n_before - n_after} exposure event{?s} after last survey removed."
      )
    }
    .exposures$.exposureID <- factor(.exposures$.exposureID)
    .exposures_aggregated <- dplyr::mutate(
      .exposures,
      .survey = aggregate_by_days(.date, .ref_date, survey_length),
      .after = .date
    ) |>
      dplyr::summarise(
        .exposureQty = sum(.exposureQty),
        .by = c(.exposureType, .survey, .exposureID, .longitude, .latitude)
      )

    # indices
    P_exp <- nlevels(.exposures_aggregated$.exposureType)
    I2 <- nlevels(.exposures_aggregated$.exposureID)
    site_indices <- dplyr::distinct(
      .exposures_aggregated,
      .exposureType,
      .exposureID
    )
    I2_p <- dplyr::count(site_indices, .exposureType) |> dplyr::pull(n)
    i2_p <- as.integer(site_indices$.exposureID)
    event_indices <- dplyr::distinct(
      .exposures_aggregated,
      .survey,
      .exposureType
    )
    E <- nrow(event_indices)
    E_p <- dplyr::count(event_indices, .exposureType) |> dplyr::pull(n)
    p_e <- as.integer(event_indices$.exposureType)
    j <- as.integer(sort(unique(data$.survey)))
    j_ <- as.integer(event_indices$.survey)
    I2_e <- dplyr::count(.exposures_aggregated, .exposureType, .survey) |>
      dplyr::pull(n)
    i2_e <- as.integer(.exposures_aggregated$.exposureID)

    # lags; index into unique
    ell <- outer(j, j_, "-") / survey_length
    ell[ell < 0] <- 0
    e_f_l <- cbind(purrr::map_dbl(j_, ~ sum(j < .) + 1), rep(nrow(ell), E))
    ell_p <- purrr::map(1:P_exp, ~ unique(c(ell[, p_e == .])))
    L_p <- sapply(ell_p, length)
    ell_idx <- matrix(0L, nrow(ell), ncol(ell))
    for (e in 1:E) {
      ell_idx[e_f_l[e, 1]:e_f_l[e, 2], e] <- match(
        ell[e_f_l[e, 1]:e_f_l[e, 2], e],
        ell_p[[p_e[e]]]
      )
    }
    ell_p <- unlist(ell_p)

    # distance matrix
    XY2 <- dplyr::distinct(
      .exposures_aggregated,
      .exposureID,
      .longitude,
      .latitude
    ) |>
      coords_to_utm(.longitude, .latitude, utm_crs = .utm_crs) |>
      dplyr::select(X, Y) |>
      as.matrix()
    dist <- raster::pointDistance(XY, XY2, lonlat = FALSE, allpairs = TRUE)
    X_exp <- tidyr::unite(
      .exposures_aggregated,
      .event,
      .exposureType,
      .survey
    ) |>
      dplyr::select(.exposureID, .event, .exposureQty) |>
      tidyr::pivot_wider(
        names_from = .event,
        values_from = .exposureQty,
        values_fill = 0
      ) |>
      dplyr::select(-.exposureID) |>
      as.matrix() |>
      unname()
  }

  # return
  stan_data <-
    structure(
      c(
        list(
          N = nrow(y),
          I = I,
          K = K,
          IK = IK,
          J = J,
          S = S,
          XY = XY,
          seasons = .seasons,
          tau = .tau,
          Delta = dplyr::distinct(data, .locationID, .survey, .Delta)$.Delta,
          y = y,
          Q = Q,
          J2 = J2,
          surveys = .surveys / survey_length,
          I_k = I_k,
          K_i = K_i,
          J_k = J_k,
          J2_k = J2_k,
          J_ik = J_ik,
          i_k = i_k,
          k_i = k_i,
          j2 = j2,
          j_ik = j_ik,
          R = R,
          I_r = I_r,
          region = .region,
          R_k = R_k,
          R_kj = R_kj,
          r_k = r_k,
          r_kj = r_kj,
          P = P,
          P_aug = P_aug,
          X1 = enc1$X,
          X2 = enc2$X,
          X3 = enc3$X,
          X1_mean = enc1$X_mean,
          X2_mean = enc2$X_mean,
          X3_mean = enc3$X_mean,
          X1_plus = enc1$X_plus,
          X2_plus = enc2$X_plus,
          X3_plus = enc3$X_plus,
          P_cat = P_cat,
          C_max = apply(C, 1, max) |> pmax(0L) |> suppressWarnings(),
          C_sum = C_sum,
          C = C,
          X_cat1 = enc1$X_cat,
          X_cat2 = enc2$X_cat,
          X_cat3 = enc3$X_cat,
          P_ord = P_ord,
          O_max = apply(O, 1, max) |> pmax(0L) |> suppressWarnings(),
          O_sum = rowSums(O),
          O = O,
          X_ord1 = enc1$X_ord,
          X_ord2 = enc2$X_ord,
          X_ord3 = enc3$X_ord,
          P_exp = P_exp,
          I2 = I2,
          E = E,
          I2_p = I2_p,
          i2_p = i2_p,
          E_p = E_p,
          p_e = p_e,
          e_f_l = e_f_l,
          I2_e = I2_e,
          i2_e = i2_e,
          L_p = L_p,
          ell_p = ell_p,
          ell_idx = ell_idx,
          XY2 = XY2,
          dist = dist,
          X_exp = X_exp,
          E_delay = rep(0L, P_exp),
          E_spatial = as.integer(I2_p > 1)
        )
      ),
      class = "countr_data",
      deployments = .deployments,
      failures = .failures,
      observations = data,
      utm_crs = .utm_crs,
      scaling = if (scale_predictors) {
        list(
          X1 = enc1$scale_params,
          X2 = enc2$scale_params,
          X3 = enc3$scale_params
        )
      },
      levels = list(
        X1 = if (P_cat[1] || P_ord[1]) enc_levels(enc1),
        X2 = if (P_cat[2] || P_ord[2]) enc_levels(enc2),
        X3 = if (P_cat[3] || P_ord[3]) enc_levels(enc3)
      ),
      exposures = if (P_exp) .exposures_aggregated,
      species = S_lvl,
      regions = R_lvl,
      sites = I_lvl,
      seasons = K_lvl,
      surveys = dplyr::distinct(data, .survey),
      reference_dates = .reference_dates,
      survey_length = survey_length,
      window_minutes = window_minutes,
      day_start = day_start
    )
  if (verbose) {
    print(stan_data)
  }
  invisible(stan_data)
}

#' Print method for countr_data objects
#'
#' @param x A `countr_data` object.
#' @param ... Ignored.
#' @keywords internal
#' @export
print.countr_data <- function(x, ...) {
  cli::cli_h1("countr data")
  P <- sapply(1:3, \(p) x$P[p] + x$P_cat[p] + x$P_ord[p])
  data <- attr(x, "observations")
  survey_length <- attr(x, "survey_length")
  window_minutes <- attr(x, "window_minutes")

  cli::cli_dl(c(
    "Sites (I)" = "{x$I}",
    if (x$K > 1) {
      c(
        "Seasons (K)" = "{x$K}",
        "Surveys (J)" = "{paste(x$J_k, collapse = ', ')}"
      )
    } else {
      c("Surveys (J)" = "{x$J}")
    }
  ))
  if (x$K > 1) {
    cli::cli_text("Survey spans:")
    cli::cli_div(theme = list(dl = list("margin-left" = 2)))
    cli::cli_dl(
      purrr::map_chr(
        levels(data$.season),
        ~ {
          s <- dplyr::filter(data, .season == .)
          paste(
            as.character(min(s$.survey)),
            "to",
            as.character(max(s$.survey))
          )
        }
      ) |>
        purrr::set_names(paste0("  ", levels(data$.season)))
    )
    cli::cli_end()
  } else {
    cli::cli_text(
      "Survey span: {as.character(min(data$.survey))} to
      {as.character(max(data$.survey))}"
    )
  }

  cli::cli_dl(c(
    if (x$R > 1) {
      c("Regions (R)" = "{x$R}")
    },
    "Species (S)" = "{x$S}",
    "Detections" = "{sum(x$y)}",
    "Survey length" = "{survey_length} day{?s}",
    if (!is.null(window_minutes)) {
      c(
        "Windowing" = "{ifelse(window_minutes > 0,
                             paste(window_minutes, 'minutes'), 'none')}"
      )
    },
    "Day start" = "{attr(x, 'day_start')}",
    "Occupancy predictors" = P[1]
  ))

  if (P[1]) {
    cli::cli_bullets(c(
      " " = "Continuous: {x$P[1]}",
      " " = "Categorical: {x$P_cat[1]}",
      " " = "Ordinal: {x$P_ord[1]}"
    ))
  }
  cli::cli_dl(c(
    "Detection site predictors" = P[2]
  ))
  if (P[2]) {
    cli::cli_bullets(c(
      " " = "Continuous: {x$P[2]}",
      " " = "Categorical: {x$P_cat[2]}",
      " " = "Ordinal: {x$P_ord[2]}"
    ))
  }
  cli::cli_dl(c(
    "Survey predictors" = P[3]
  ))
  if (P[3]) {
    cli::cli_bullets(c(
      " " = "Continuous: {x$P[3]}",
      " " = "Categorical: {x$P_cat[3]}",
      " " = "Ordinal: {x$P_ord[3]}"
    ))
  }
  cli::cli_dl(c(
    "Exposures" = x$P_exp
  ))
  if (x$P_exp > 1) {
    cli::cli_bullets(c(
      " " = "{levels(attr(x, 'exposures')$.exposureType)}"
    ))
  }
  invisible(x)
}

#' Prepare deployments dataframe
#' @noRd
make_deployments <- function(
  deployments,
  locationID,
  deploymentStart,
  deploymentEnd,
  region,
  season,
  longitude,
  latitude
) {
  # checks
  if (!nrow(deployments)) {
    cli::cli_abort("No deployments were supplied.")
  }
  check_cols_exist(
    deployments,
    {{ locationID }},
    {{ deploymentStart }},
    {{ deploymentEnd }},
    {{ longitude }},
    {{ latitude }}
  )
  check_cols_class(
    deployments,
    "Date",
    {{ deploymentStart }},
    {{ deploymentEnd }}
  )
  check_dates(
    deployments,
    {{ locationID }},
    {{ deploymentStart }},
    {{ deploymentEnd }}
  )

  # rename
  deployments <- dplyr::rename(
    deployments,
    .locationID = {{ locationID }},
    .deploymentStart = {{ deploymentStart }},
    .deploymentEnd = {{ deploymentEnd }},
    .longitude = {{ longitude }},
    .latitude = {{ latitude }}
  )

  # regions
  if (!rlang::has_name(deployments, rlang::as_name(rlang::enquo(region)))) {
    deployments$.region <- factor(1L)
  } else {
    deployments <- dplyr::rename(deployments, .region = {{ region }})
    if (!is.factor(deployments$.region)) {
      deployments$.region <- factor(deployments$.region)
    }
  }

  # seasons
  if (!rlang::has_name(deployments, rlang::as_name(rlang::enquo(season)))) {
    deployments$.season <- factor(1L)
    check_cols_duplicates(deployments, .locationID)
  } else if (!is.factor(dplyr::pull(deployments, {{ season }}))) {
    cli::cli_abort(
      "{.arg season} must be a factor to ensure correct ordering."
    )
  } else {
    deployments <- dplyr::rename(deployments, .season = {{ season }}) |>
      dplyr::relocate(.season, .after = .region)
    check_empty_levels(deployments, .season)
    if (nlevels(deployments$.season) == 1) {
      cli::cli_warn(
        "{.arg season} has one level. Proceeding with single season model."
      )
    } else {
      check_deployment_times(
        deployments,
        .locationID,
        .deploymentStart,
        .deploymentEnd
      )
    }
  }

  # sites
  if (is.factor(deployments$.locationID)) {
    check_empty_levels(deployments, .locationID)
  } else {
    deployments$.locationID <- factor(deployments$.locationID)
  }
  deployments <- dplyr::mutate(
    deployments,
    .locationID = forcats::fct_reorder(.locationID, as.integer(.region))
  )
  check_missing(deployments)

  deployments <- dplyr::select(
    deployments,
    .locationID,
    .region,
    .season,
    .deploymentStart,
    .deploymentEnd,
    .longitude,
    .latitude
  ) |>
    dplyr::arrange(.locationID, .season)

  # coordinates
  wrong_coords <- deployments |>
    dplyr::distinct(.locationID, .longitude, .latitude) |>
    dplyr::add_count(.locationID) |>
    dplyr::filter(n > 1) |>
    dplyr::pull(.locationID)
  n_wrong <- length(wrong_coords)
  if (n_wrong) {
    cli::cli_abort(
      "The following {n_wrong} `.locationID` {?has/have} different
        {.arg longitude} or {.arg latitude} across seasons:
        {.val {wrong_coords}}."
    )
  }
  deployments |>
    coords_to_utm(.longitude, .latitude) |>
    tibble::as_tibble()
}

#' Prepare failures dataframe
#' @noRd
make_failures <- function(
  failures,
  .deployments,
  locationID,
  failureStart,
  failureEnd
) {
  if (!is.null(failures)) {
    check_missing(failures)
    check_cols_exist(
      failures,
      {{ locationID }},
      {{ failureStart }},
      {{ failureEnd }}
    )
    .failures <- dplyr::rename(
      failures,
      .locationID = {{ locationID }},
      .failureStart = {{ failureStart }},
      .failureEnd = {{ failureEnd }}
    ) |>
      dplyr::select(.locationID, .failureStart, .failureEnd)
    .failures <- align_factor(
      .failures,
      .locationID,
      levels(.deployments$.locationID)
    )
    check_cols_class(.failures, "Date", .failureStart, .failureEnd)
    check_dates(.failures, .locationID, .failureStart, .failureEnd)
    .failures
  }
}

#' Produce daily grid with failure dates
#' @noRd
make_daily_grid <- function(.deployments, .failures) {
  # expand deployment dates
  .daily_grid <- .deployments |>
    dplyr::mutate(
      .date = purrr::map2(
        .deploymentStart,
        .deploymentEnd,
        ~ seq.Date(.x, .y, by = "day")
      ),
      .by = c(.locationID, .season)
    ) |>
    tidyr::unnest(.date) |>
    dplyr::mutate(.Delta = 1L)

  # join failures
  if (!is.null(.failures)) {
    .failure_dates <- .failures |>
      dplyr::mutate(
        .date = purrr::map2(
          .failureStart,
          .failureEnd,
          ~ seq.Date(.x, .y, by = "day")
        ),
        .failure = 1L
      ) |>
      tidyr::unnest(.date) |>
      dplyr::select(.locationID, .date, .failure)

    .daily_grid <- dplyr::left_join(
      .daily_grid,
      .failure_dates,
      by = c(".locationID", ".date")
    ) |>
      dplyr::mutate(
        .Delta = dplyr::replace_when(.Delta, .failure == 1L ~ 0L)
      ) |>
      dplyr::select(-.failure) |>
      dplyr::filter(.Delta == 1L)
  }
  .daily_grid
}

#' Prepare observations dataframe
#' @noRd
make_observations <- function(
  observations,
  deployments,
  locationID,
  eventStart,
  scientificName,
  count
) {
  # checks
  if (!nrow(observations)) {
    cli::cli_abort("No observations were supplied.")
  }
  check_cols_exist(
    observations,
    {{ locationID }},
    {{ eventStart }},
    {{ scientificName }},
    {{ count }}
  )
  .observations <- dplyr::rename(
    observations,
    .locationID = {{ locationID }},
    .eventStart = {{ eventStart }},
    .scientificName = {{ scientificName }},
    .count = {{ count }}
  )
  I_lvl <- levels(deployments$.locationID)
  .observations <- align_factor(.observations, .locationID, I_lvl)
  check_cols_class(.observations, "POSIXt", .eventStart)
  if (!rlang::is_integerish(.observations$.count)) {
    cli::cli_abort("Observation counts must be integerish.")
  }
  check_empty_levels(.observations, .locationID, strict = FALSE)
  if (is.factor(.observations$.scientificName)) {
    check_empty_levels(.observations, .scientificName)
  } else {
    .observations$.scientificName <- factor(.observations$.scientificName)
  }
  .observations <- .observations |>
    dplyr::select(.locationID, .eventStart, .scientificName, .count) |>
    dplyr::arrange(.locationID, .eventStart)
  check_missing(.observations)
  tibble::as_tibble(.observations)
}

#' Prepare site predictors dataframe
#' @noRd
make_site_predictors <- function(predictors, deployments, locationID, season) {
  # checks
  if (!is.null(predictors)) {
    check_missing(predictors)
    check_cols_exist(predictors, {{ locationID }})
    predictors <- dplyr::rename(predictors, .locationID = {{ locationID }})
    I_lvl <- levels(deployments$.locationID)
    predictors <- align_factor(
      dplyr::filter(predictors, .locationID %in% I_lvl),
      .locationID,
      I_lvl,
      strict = TRUE
    )
    K_lvl <- levels(deployments$.season)
    if (length(K_lvl) == 1) {
      predictors$.season <- factor(1L, labels = K_lvl)
      check_cols_duplicates(predictors, .locationID)
    } else {
      check_cols_exist(predictors, {{ season }})
      predictors <- dplyr::rename(predictors, .season = {{ season }}) |>
        align_factor(.season, K_lvl)
    }
    check_site_predictors_coverage(
      predictors,
      deployments,
      .locationID,
      .season,
      verbose = FALSE
    )
    check_mixed_predictors(predictors, .locationID)
    dplyr::right_join(
      dplyr::arrange(predictors, .locationID, .season),
      dplyr::select(deployments, .locationID, .season),
      by = c(".locationID", ".season")
    )
  }
}

#' Prepare survey predictors dataframe
#' @noRd
make_survey_predictors <- function(
  predictors,
  .daily_grid,
  locationID,
  date
) {
  if (!is.null(predictors)) {
    check_missing(predictors)
    check_cols_exist(predictors, {{ locationID }}, {{ date }})
    predictors <- dplyr::rename(
      predictors,
      .locationID = {{ locationID }},
      .date = {{ date }}
    )
    I_lvl <- levels(.daily_grid$.locationID)
    predictors <- align_factor(
      dplyr::filter(predictors, .locationID %in% I_lvl),
      .locationID,
      I_lvl,
      strict = TRUE
    )
    pred_names <- dplyr::select(predictors, -c(.locationID, .date)) |>
      colnames()
    predictors <- dplyr::left_join(
      .daily_grid,
      predictors,
      by = c(".locationID", ".date")
    ) |>
      dplyr::select(.locationID, .date, dplyr::all_of(pred_names)) |>
      tidyr::drop_na()
    if (nrow(predictors) != nrow(.daily_grid)) {
      cli::cli_abort(
        "{.arg survey_predictors} does not cover the full deployment period. 
        Ensure there are no missing values for any dates and sites."
      )
    }
    dplyr::arrange(predictors, .locationID, .date)
  }
}

#' Prepare exposures dataframe
#' @noRd
make_exposures <- function(
  exposures,
  exposureID,
  date,
  exposureType,
  exposureQty,
  longitude,
  latitude
) {
  # checks
  if (!is.null(exposures)) {
    if (!nrow(exposures)) {
      cli::cli_abort("No exposures were supplied.")
    }
    check_missing(exposures)
    check_cols_exist(
      exposures,
      {{ exposureID }},
      {{ date }},
      {{ longitude }},
      {{ latitude }}
    )
    .exposures <- dplyr::rename(
      exposures,
      .exposureID = {{ exposureID }},
      .date = {{ date }},
      .longitude = {{ longitude }},
      .latitude = {{ latitude }}
    )
    if (
      rlang::has_name(.exposures, rlang::as_name(rlang::enquo(exposureType)))
    ) {
      .exposures <- dplyr::rename(
        .exposures,
        .exposureType = {{ exposureType }}
      )
      if (is.factor(.exposures$.exposureType)) {
        check_empty_levels(.exposures, .exposureType)
      } else {
        .exposures$.exposureType <- factor(.exposures$.exposureType)
      }
    } else {
      .exposures$.exposureType <- factor(1L)
    }

    if (
      rlang::has_name(.exposures, rlang::as_name(rlang::enquo(exposureQty)))
    ) {
      .exposures <- dplyr::rename(.exposures, .exposureQty = {{ exposureQty }})
      if (min(.exposures$.exposureQty) < 0) {
        cli::cli_abort("{.arg exposureQty} must be non-negative.")
      }
    } else {
      .exposures$.exposureQty <- 1
    }
    dplyr::select(
      .exposures,
      dplyr::any_of(c(
        ".exposureID",
        ".date",
        ".exposureType",
        ".exposureQty",
        ".longitude",
        ".latitude"
      ))
    ) |>
      dplyr::arrange(.exposureType, .date, .exposureID)
  }
}

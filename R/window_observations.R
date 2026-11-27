#' Aggregate observations in fixed-duration windows
#'
#' Groups observations into windows anchored at the first observation in each
#' window, separately for each site and species. A new window starts when an
#' observation is at least `window_minutes` after the current window's first
#' observation. The observation with the highest count is retained from each
#' window, with ties resolved in favour of the earliest observation.
#'
#' @param observations A dataframe of observation records. Must contain
#'   `locationID`, `eventStart`, `scientificName`, and `count` columns (or
#'   equivalents specified via the corresponding arguments).
#' @param locationID <[`data-masking`][rlang::args_data_masking]> Column name
#'   for sites. Default: `locationID`.
#' @param scientificName <[`data-masking`][rlang::args_data_masking]> Column
#'   name for species names. Default: `scientificName`.
#' @param eventStart <[`data-masking`][rlang::args_data_masking]> `POSIXt`
#'   column of observation timestamps. Default: `eventStart`.
#' @param count <[`data-masking`][rlang::args_data_masking]> Integerish column
#'   giving the number of individuals per observation. Default: `count`.
#' @param window_minutes Non-negative numeric scalar giving the maximum window
#'   duration in minutes. Default: `30`.
#'
#' @return A dataframe with one observation per site, species, and window,
#'   sorted by `locationID`, `scientificName`, and `eventStart`, or the original
#'   dataframe if `window_minutes = 0`. The window width is stored in the
#'   `window_minutes` attribute.
#' @seealso [thin_observations()], [make_data()]
#' @export
window_observations <- function(
  observations,
  locationID = locationID,
  scientificName = scientificName,
  eventStart = eventStart,
  count = count,
  window_minutes = 30
) {
  if (
    !is.numeric(window_minutes) ||
      length(window_minutes) != 1L ||
      is.na(window_minutes) ||
      !is.finite(window_minutes) ||
      window_minutes < 0
  ) {
    cli::cli_abort("{.arg window_minutes} must be a non-negative number.")
  }
  if (window_minutes == 0) {
    attr(observations, "window_minutes") <- window_minutes
    return(observations)
  }
  check_cols_exist(
    observations,
    {{ locationID }},
    {{ scientificName }},
    {{ eventStart }},
    {{ count }}
  )
  check_cols_class(observations, "POSIXt", {{ eventStart }})
  if (anyNA(dplyr::pull(observations, {{ eventStart }}))) {
    cli::cli_abort("Observation timestamps must not be missing.")
  }
  counts <- dplyr::pull(observations, {{ count }})
  if (anyNA(counts) || !rlang::is_integerish(counts)) {
    cli::cli_abort("Observation counts must be non-missing and integerish.")
  }

  n_before <- nrow(observations)
  observations <- observations |>
    dplyr::arrange(
      {{ locationID }},
      {{ scientificName }},
      {{ eventStart }}
    ) |>
    dplyr::mutate(
      window = assign_windows({{ eventStart }}, window_minutes),
      .by = c({{ locationID }}, {{ scientificName }})
    ) |>
    dplyr::slice_max(
      {{ count }},
      with_ties = FALSE,
      by = c({{ locationID }}, {{ scientificName }}, window)
    ) |>
    dplyr::select(-window)
  n_removed <- n_before - nrow(observations)
  cli::cli_inform(
    "{n_removed} event{?s} removed by fixed {window_minutes}-minute windows
    ({nrow(observations)} remaining)."
  )
  attr(observations, "window_minutes") <- window_minutes
  observations
}

#' Assign timestamps to fixed-duration windows
#' @noRd
assign_windows <- function(times, window_minutes) {
  windows <- integer(length(times))
  if (!length(times)) {
    return(windows)
  }
  windows[1] <- 1L
  if (length(times) == 1L) {
    return(windows)
  }
  start <- times[1]
  for (i in seq.int(2L, length(times))) {
    windows[i] <- windows[i - 1L]
    if (difftime(times[i], start, units = "mins") >= window_minutes) {
      windows[i] <- windows[i] + 1L
      start <- times[i]
    }
  }
  windows
}

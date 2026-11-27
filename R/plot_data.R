#' Plot deployment dates
#'
#' Plot deployment dates for each site across multiple seasons.
#'
#' @param data An `countr_data` object from [make_data()].
#' @param regions `character`. Vector of regions to plot. If `NULL` (default),
#'   all regions are plotted.
#' @param ... Additional arguments passed to [ggplot2::geom_rect()].
#' @return A `ggplot` object.
#' @seealso [make_data()] [plot_observations()]
#' @export
plot_deployments <- function(data, regions = NULL, ...) {
  if (!inherits(data, "countr_data")) {
    cli::cli_abort(
      "{.arg data} must be an {.cls countr_data} object from {.fun make_data}."
    )
  }
  .deployments <- attr(data, "deployments")
  .failures <- attr(data, "failures")
  if (!is.null(regions)) {
    .deployments <- dplyr::filter(.deployments, .region %in% regions)
  }
  p <- .deployments |>
    ggplot2::ggplot() +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = .deploymentStart,
        xmax = .deploymentEnd,
        y = forcats::fct_rev(.locationID),
        height = 0.8
      ),
      ...
    ) +
    ggplot2::scale_x_date(limits = c(min(.deployments$.deploymentStart), NA)) +
    ggplot2::labs(x = "Deployment", y = "Site")
  if (!is.null(.failures)) {
    dplyr::right_join(.failures, .deployments, by = ".locationID")
    if (!is.null(regions)) {
      .failures <- dplyr::filter(.failures, .region %in% regions)
    }
    p +
      ggplot2::geom_rect(
        ggplot2::aes(
          xmin = .failureStart,
          xmax = .failureEnd,
          y = forcats::fct_rev(.locationID),
          height = 1
        ),
        data = .failures,
        fill = "white"
      )
  } else {
    p
  }
}

#' Plot observations
#'
#' Plot species observations of the data used in the countr model, aggregated to
#' the chosen survey length.
#'
#' @param data An `countr_data` object from [make_data()].
#' @param by `character`. One of "site" or "survey" (default). If "sites",
#'   aggregates detections by site (and season); if "surveys",
#'   aggregates detections by survey.
#' @param species `character`. Vector of species to plot. If `NULL` (default),
#'   all species are plotted.
#' @param regions `character`. Vector of regions to use. If `NULL` (default),
#'   all regions are used.
#' @param ... Additional arguments passed to [ggplot2::geom_point()].
#' @return A `ggplot` object.
#' @seealso [make_data()] [plot_deployments()]
#' @export
plot_observations <- function(
  data,
  by = c("site", "survey"),
  species = NULL,
  regions = NULL,
  ...
) {
  if (!inherits(data, "countr_data")) {
    cli::cli_abort(
      "{.arg data} must be an {.cls countr_data} object from {.fun make_data}."
    )
  }
  .observations <- attr(data, "observations")
  if (!is.null(species)) {
    .observations <- dplyr::filter(.observations, .scientificName %in% species)
  }
  if (!is.null(regions)) {
    .observations <- dplyr::filter(.observations, .region %in% regions)
  }
  by <- match.arg(by, c("site", "survey"))
  if (by == "site") {
    p <- dplyr::summarise(
      .observations,
      .y = sum(.y),
      .by = c(.locationID, .region, .season, .scientificName)
    ) |>
      dplyr::left_join(
        attr(data, "deployments") |>
          dplyr::distinct(.locationID, .longitude, .latitude),
        by = ".locationID"
      ) |>
      ggplot2::ggplot() +
      ggplot2::aes(.longitude, .latitude, size = .y) +
      ggplot2::geom_point(...) +
      ggplot2::labs(x = "Longitude", y = "Latitude", size = "Detections") +
      ggplot2::coord_quickmap()
    if (any(p$data$.y == 0)) {
      p <- p +
        ggplot2::aes(shape = .y > 0, colour = .y > 0) +
        ggplot2::scale_colour_manual(values = c("red4", "#333333")) +
        ggplot2::scale_shape_manual(values = c(4, 16)) +
        ggplot2::labs(colour = "Detected", shape = "Detected")
    }
    if (data$S > 1) {
      if (data$K > 1) {
        p + ggplot2::facet_grid(.scientificName ~ .season)
      } else {
        p + ggplot2::facet_wrap(~.scientificName)
      }
    } else {
      if (data$K > 1) {
        p + ggplot2::facet_wrap(~.season)
      } else {
        p
      }
    }
  } else {
    p <- ggplot2::ggplot(.observations) +
      ggplot2::aes(.survey, .y) +
      ggplot2::facet_wrap(~.scientificName) +
      ggplot2::geom_point(stat = "summary", fun = sum, ...) +
      ggplot2::labs(x = "Survey", y = "Aggregated Count")
    if (data$R > 1) {
      p + ggplot2::facet_grid(.region ~ .scientificName)
    } else {
      p + ggplot2::facet_wrap(~.scientificName)
    }
  }
}

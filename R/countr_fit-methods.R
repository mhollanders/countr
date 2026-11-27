#' Posterior predictive checks using rootograms for `countr_fit` objects
#'
#' Perform visual posterior predictive checks with rootograms using the
#' \pkg{bayesplot} package. See [bayesplot::PPC-discrete] for details.
#'
#' @param object A fitted model object from [countr()].
#' @param level Character. One of `"Q"` or `"y"`. If `"Q"` (default), uses the
#'   aggregated counts per site and species as data. If `"y"`, uses the raw
#'   (survey-level) counts as input.
#' @param group Character. Whether to group by `".scientificName"` (default),
#'   `".region"`, or `".season"`.
#' @param ndraws Positive integer. Number of draws to use. If `NULL` (default),
#'   uses all draws.
#' @param ... Additional arguments to be passed to
#'   [bayesplot::ppc_rootogram_grouped()].
#' @return A ggplot object with posterior predictive grouped rootograms which
#'   can be modified using the \pkg{ggplot2} package.
#' @importFrom bayesplot pp_check
#' @aliases pp_check
#' @export pp_check
#' @export
pp_check.countr_fit <- function(
  object,
  level = c("y", "Q"),
  group = c("scientificName", "region", "season", "locationID"),
  ndraws = NULL,
  ...
) {
  # checks and observed data
  fit <- object
  stan_data <- attr(fit, "stan_data")
  if (!stan_data$PPC) {
    cli::cli_abort(
      "Model was fit without posterior predictions."
    )
  }
  draws <- attr(attr(fit, "countr_data"), "observations")
  level <- match.arg(level, c("y", "Q"))
  group <- match.arg(
    group,
    c("scientificName", "region", "season", "locationID")
  )
  if (!is.null(ndraws)) {
    if (!rlang::is_integerish(ndraws) || ndraws <= 0) {
      cli::cli_abort(
        "{.arg ndraws} must be a positive integer less than the number of
        draws."
      )
    }
  }
  if (level == "Q") {
    draws <- if (stan_data$PPC == 2) {
      dplyr::bind_cols(
        dplyr::summarise(
          draws,
          .Q = sum(.y),
          .by = c(.locationID, .region, .season, .scientificName)
        ),
        tidybayes::spread_rvars(fit, yrep[ik, s], ndraws = ndraws) |>
          dplyr::select(yrep)
      )
    } else {
      draws <- dplyr::bind_cols(
        draws,
        tidybayes::spread_rvars(fit, yrep[ik, s], ndraws = ndraws)
      ) |>
        dplyr::summarise(
          .Q = sum(.y),
          yrep = posterior::rvar_sum(yrep),
          .by = c(.locationID, .region, .season, .scientificName)
        )
    }
  } else if (stan_data$PPC != 1) {
    cli::cli_abort(
      'Model was fit without posterior predictions for `y`. Refit the model
      using with {.arg ppc = "y"}.'
    )
  } else {
    draws <- dplyr::bind_cols(
      draws,
      tidybayes::spread_rvars(fit, yrep[n, s], ndraws = ndraws) |>
        dplyr::select(yrep)
    )
  }
  bayesplot::ppc_rootogram_grouped(
    draws[[ifelse(level == "y", ".y", ".Q")]],
    posterior::as_draws_matrix(draws[["yrep"]]),
    group = draws[[paste0(".", group)]],
    ...
  )
}

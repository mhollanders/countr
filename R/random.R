#' Specify Gaussian process in countr models
#'
#' Specify Gaussian process (GP) random effects in countr models with a choice
#' of kernel.
#'
#' @param kernel `character`. The type of GP kernel to use. Must be one of
#'   `"exp_quad"` (exponentiatated quadratic), `"matern32"` (Matérn 3/2), or
#'   `"matern52"` (Matérn 5/2).
#' @param periodic `logical`. If `TRUE`, a periodic kernel is added to the
#'   kernel for survey effects. Default: `FALSE`.
#' @param period Positive numeric. Period length in survey units (i.e. number
#'   of survey periods per cycle). Only used when `periodic = TRUE`. Defaults to
#'   `365 / survey_length`, corresponding to an annual cycle. For example, with
#'   `survey_length = 7` the default is `period = 52.1`. Override if your data
#'   span a different temporal cycle.
#'
#' @return A `gp` object (a named list with class `"gp"`) for use in the
#'   `random` argument of [countr()]. Contains the following elements:
#'   \describe{
#'     \item{`random`}{Integer. Always `1L`, indicating a random effect.}
#'     \item{`kernel`}{Integer. Kernel index (1 = exponentiated quadratic,
#'       2 = Matérn 3/2, 3 = Matérn 5/2).}
#'     \item{`periodic`}{Integer. Whether a periodic kernel component is
#'       included (0 or 1).}
#'     \item{`period`}{Numeric. Period length in survey units, or `0` if not
#'       periodic.}
#'   }
#'
#' @seealso [countr()], [set_priors()]
#' @export
#' @keywords internal
gp <- function(
  kernel = c("exp_quad_cov", "matern32", "matern52"),
  periodic = FALSE,
  period = NULL
) {
  kernel_choices <- c("exp_quad_cov", "matern32", "matern52")
  kernel <- match.arg(kernel)
  if (!is.logical(periodic)) {
    cli::cli_abort("{.arg periodic} must be TRUE or FALSE.")
  }
  if (periodic) {
    if (!is.null(period) && (!is.numeric(period) || period <= 0)) {
      cli::cli_abort("{.arg period} must be a positive number.")
    }
  } else if (!is.null(period)) {
    cli::cli_abort("{.arg period} requires {.arg periodic = TRUE}.")
  }
  structure(
    list(
      random = 1L,
      kernel = which(kernel_choices == kernel),
      periodic = as.integer(periodic),
      period = period %||% 0
    ),
    class = "gp"
  )
}

#' Organise random effects for use in [countr()]
#'
#' Specify Gaussian process (GP) random effects in countr models, with a choice
#' of kernel and whether to estimate species-level length-scales.
#'
#' @param random A named list of random effects.
#' @param K Number of seasons
#' @param dyn  Indicator of dynamic occupancy
#' @keywords internal
make_random <- function(random, K, dyn) {
  # check invalid list items
  invalid <- names(purrr::discard(
    random,
    ~ inherits(., "gp") || identical(., "mvn") || identical(., "none")
  ))
  if (length(invalid)) {
    cli::cli_abort(
      "Invalid {.arg random} element{?s} {.val {invalid}}: must be {.fn gp}, 
      {.val mvn}, or {.val none}."
    )
  }

  # default list
  random_defaults <- list(
    site_occ = if (dyn) gp() else "none",
    season_occ = if (dyn) gp() else "none",
    site = gp(),
    season = "none",
    survey = gp()
  )

  # validate multiseason
  if (K == 1) {
    wrong <- purrr::keep(names(random), ~ . %in% c("season", "season_occ"))
    if (length(wrong)) {
      cli::cli_abort(
        "{.arg random} element{?s} {.val {wrong}} not applicable in single season models."
      )
    }
  }

  # check names and modify input
  unknown <- setdiff(names(random), names(random_defaults))
  if (length(unknown)) {
    cli::cli_abort(
      "Unknown element{?s} in {.arg random}: {.val {unknown}}."
    )
  }
  random <- utils::modifyList(random_defaults, random)

  # check invalid periodic kernel
  periodic_misuse <- setdiff(
    names(purrr::keep(random, ~ inherits(., "gp") && .$periodic == 1)),
    "survey"
  )
  if (length(periodic_misuse)) {
    cli::cli_abort(
      "{.arg periodic} can only be used for survey effects, not {.val {periodic_misuse}}."
    )
  }

  # overwrite "mvn" and "none" option and return
  purrr::map_if(
    random,
    ~ !inherits(., "gp"),
    ~ list(
      random = ifelse(identical(., "mvn"), 1L, 0L),
      kernel = 0L,
      period = 0L
    )
  )
}

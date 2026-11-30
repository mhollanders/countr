#' Specify observation-level random effects in countr models
#'
#' Specify observation-level random effects (OLREs) for the `overdispersion`
#' argument of [countr()], either unstructured or structured by a Gaussian
#' process.
#'
#' @param type Either `"mvn"` for an unstructured observation-level random
#'   effect with LKJ correlation across species (default), or a [gp()] object to
#'   model the observation-level effect with a Gaussian process.
#'
#' @return An `olre` object for use in the `overdispersion` argument of
#'   [countr()].
#'
#' @seealso [countr()], [gp()]
#' @export
#' @keywords internal
olre <- function(type = "mvn") {
  if (inherits(type, "gp")) {
    return(structure(
      list(
        overdispersion = 1L,
        kernel = type$kernel,
        periodic = type$periodic,
        period = type$period
      ),
      class = c("olre", "overdispersion")
    ))
  }
  if (!(is.character(type) && length(type) == 1L && identical(type, "mvn"))) {
    cli::cli_abort('{.arg type} must be "mvn" or a {.fn gp} object.')
  }
  structure(
    list(overdispersion = 1L, kernel = 0L, periodic = 0L, period = 0),
    class = c("olre", "overdispersion")
  )
}

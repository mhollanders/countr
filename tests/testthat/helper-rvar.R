constant_rvar <- function(x) {
  dims <- dim(x)
  if (is.null(dims)) {
    dims <- length(x)
  }
  posterior::rvar(array(x, dim = c(1, dims)))
}

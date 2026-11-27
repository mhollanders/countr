check_exposure_scalar <- function(x, arg) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x) ||
      x < 0
  ) {
    cli::cli_abort("{.arg {arg}} must be a non-negative number.")
  }
  x
}

resolve_exposure_param <- function(x, data, arg, spatial_only = FALSE) {
  types <- levels(attr(data, "exposures")$.exposureType)
  if (is.null(x) || !is.list(x)) {
    if (!is.null(x)) {
      x <- check_exposure_scalar(x, arg)
    }
    return(setNames(rep(list(x), data$P_exp), types))
  }

  valid_values <- vapply(
    x,
    \(value) {
      is.null(value) ||
        (is.numeric(value) &&
          length(value) == 1L &&
          !is.na(value) &&
          is.finite(value) &&
          value >= 0)
    },
    logical(1L)
  )
  full_arg <- paste0("exposure_params$", arg)
  if (
    is.null(names(x)) ||
      any(!nzchar(names(x))) ||
      anyDuplicated(names(x)) ||
      !all(valid_values)
  ) {
    cli::cli_abort(
      "{.arg {full_arg}} must be a non-negative numeric scalar, {.code NULL},
      or a named list of such values."
    )
  }

  unknown <- setdiff(names(x), types)
  if (length(unknown)) {
    cli::cli_abort(
      "The following {.arg exposureType} supplied for {.arg {arg}}
      do not exist: {.val {unknown}}."
    )
  }
  if (spatial_only) {
    non_spatial <- names(x)[
      !as.logical(data$E_spatial[match(names(x), types)])
    ]
    if (length(non_spatial)) {
      cli::cli_abort(
        "{.arg {full_arg}} is only applicable to spatial exposure types,
        not {.val {non_spatial}}."
      )
    }
  }

  defaults <- setNames(rep(list(NULL), data$P_exp), types)
  utils::modifyList(defaults, x)
}

prepare_exposure_distances <- function(data, max_dist) {
  max_dist <- resolve_exposure_param(
    max_dist,
    data,
    "max_dist",
    spatial_only = TRUE
  )
  event_types <- rep(data$p_e, data$I2_e)
  I_e <- integer()
  i_e <- list()
  e_idx <- 1L
  i2e_idx <- 0L
  idx <- 1L
  for (p in seq_len(data$P_exp)) {
    if (data$E_spatial[p] && data$E_p[p] && is.null(max_dist[[p]])) {
      exposure_sites <- data$i2_e[event_types == p]
      max_dist[[p]] <- max(data$dist[, exposure_sites, drop = FALSE])
    }
    for (e in seq_len(data$E_p[p])) {
      I2_ee <- data$I2_e[e_idx]
      if (data$E_spatial[p]) {
        i2_ee <- data$i2_e[i2e_idx + seq_len(I2_ee)]
        for (i in seq_len(data$I)) {
          keep <- i2_ee[data$dist[i, i2_ee] <= max_dist[[p]]]
          I_e[idx] <- length(keep)
          i_e[[idx]] <- keep
          idx <- idx + 1L
        }
      }
      e_idx <- e_idx + 1L
      i2e_idx <- i2e_idx + I2_ee
    }
  }
  list(
    I_spat = length(I_e),
    I_e = as.integer(I_e),
    i_e = as.integer(unlist(i_e))
  )
}

truncate_exposure_lags <- function(data, max_lag) {
  if (!data$P_exp) {
    return(data)
  }
  max_lag <- resolve_exposure_param(max_lag, data, "max_lag")
  if (all(vapply(max_lag, is.null, logical(1L)))) {
    return(data)
  }
  lag_offsets <- c(0L, cumsum(data$L_p))
  keep <- logical(data$E)

  for (e in seq_len(data$E)) {
    type <- data$p_e[e]
    if (is.null(max_lag[[type]])) {
      keep[e] <- TRUE
      next
    }
    first <- data$e_f_l[e, 1L]
    rows <- first:data$e_f_l[e, 2L]
    indices <- data$ell_idx[rows, e]
    lags <- data$ell_p[lag_offsets[type] + indices]
    n_keep <- sum(lags <= max_lag[[type]])
    keep[e] <- n_keep > 0L
    if (keep[e]) {
      data$e_f_l[e, 2L] <- first + n_keep - 1L
    }
  }

  event_sites <- rep(seq_len(data$E), data$I2_e)
  data$E <- sum(keep)
  data$E_p <- tabulate(data$p_e[keep], nbins = data$P_exp)
  data$p_e <- data$p_e[keep]
  data$e_f_l <- data$e_f_l[keep, , drop = FALSE]
  data$I2_e <- data$I2_e[keep]
  data$i2_e <- data$i2_e[event_sites %in% which(keep)]
  data$ell_idx <- data$ell_idx[, keep, drop = FALSE]
  data$X_exp <- data$X_exp[, keep, drop = FALSE]
  data
}

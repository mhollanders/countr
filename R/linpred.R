#' Reconstruct model linear predictors and their additive components
#' @noRd
linpred_occupancy <- function(
  fit,
  include = list(),
  ndraws = NULL,
  seed = NULL
) {
  context <- linpred_context(fit, "occupancy", ndraws, seed)
  include <- linpred_include(
    include,
    list(intercepts = TRUE, predictors = TRUE, site = TRUE, season = TRUE)
  )
  if (context$stan_data$dyn == 1L) {
    cli::cli_abort(
      "Occupancy linear predictors are not yet implemented for dynamic models."
    )
  }

  cached <- linpred_cache_get(fit, context$key)
  if (is.null(cached)) {
    data <- linpred_metadata(context$countr_data, context$stan_data) |>
      dplyr::distinct(ik, s, .keep_all = TRUE) |>
      dplyr::select(-n)
    variables <- linpred_variables(context$stan_data, "occupancy")
    draws <- linpred_draws(fit, variables, context$ndraws, context$seed)
    data$z <- linpred_take(draws, "z", cbind(data$ik, data$s))
    data$alpha <- linpred_take(
      draws,
      "alpha",
      cbind(1L, linpred_shared_region(draws, "alpha", data, 2L), data$s)
    )
    data$eta <- data$alpha
    data <- add_predictor_effects(
      data,
      draws,
      context$stan_data,
      idx = 1L,
      row = "ik",
      pred = "eta"
    )
    if (context$stan_data$random[1]) {
      data$psi_iota <- linpred_take(draws, "psi_iota", cbind(data$i, data$s))
      data$eta <- data$eta + data$psi_iota
    }
    if (context$stan_data$random[2]) {
      data$psi_nu <- linpred_take(
        draws,
        "psi_nu",
        cbind(
          linpred_shared_region(draws, "psi_nu", data),
          data$k,
          data$s
        )
      )
      data$eta <- data$eta + data$psi_nu
    }
    components <- c(
      "z",
      "alpha",
      "psi_betaX",
      "psi_betaX_cat",
      "psi_betaX_ord",
      "psi_iota",
      "psi_nu"
    )
    data <- dplyr::relocate(data, dplyr::any_of(components), .before = eta) |>
      dplyr::select(-dplyr::where(is.integer))
    cached <- linpred_cache_set(fit, context$key, data)
  }

  linpred_apply_include(
    cached,
    "eta",
    list(
      intercepts = "alpha",
      predictors = c("psi_betaX", "psi_betaX_cat", "psi_betaX_ord"),
      site = "psi_iota",
      season = "psi_nu"
    ),
    include
  )
}

#' @noRd
linpred_detection <- function(
  fit,
  include = list(),
  ndraws = NULL,
  seed = NULL
) {
  context <- linpred_context(fit, "detection", ndraws, seed)
  include <- linpred_include(
    include,
    list(
      intercepts = TRUE,
      predictors = TRUE,
      exposures = TRUE,
      site = TRUE,
      season = TRUE,
      survey = TRUE,
      OLRE = TRUE,
      offset = TRUE
    )
  )

  cached <- linpred_cache_get(fit, context$key)
  if (is.null(cached)) {
    data <- linpred_metadata(context$countr_data, context$stan_data)
    variables <- linpred_variables(context$stan_data, "detection")
    draws <- linpred_draws(fit, variables, context$ndraws, context$seed)
    data$z <- linpred_take(draws, "z", cbind(data$ik, data$s))
    data$alpha <- linpred_take(
      draws,
      "alpha",
      cbind(2L, linpred_shared_region(draws, "alpha", data, 2L), data$s)
    )
    data$log_mu <- data$alpha
    data <- add_predictor_effects(
      data,
      draws,
      context$stan_data,
      idx = 2L,
      row = "ik",
      pred = "log_mu"
    )
    data <- add_predictor_effects(
      data,
      draws,
      context$stan_data,
      idx = 3L,
      row = "n",
      pred = "log_mu"
    )
    if (context$stan_data$P_exp > 0L) {
      data$dlm <- linpred_take(draws, "dlm", cbind(data$n, data$s))
      data$log_mu <- data$log_mu + data$dlm
    }
    if (context$stan_data$random[3]) {
      data$iota <- linpred_take(draws, "iota", cbind(data$i, data$s))
      data$log_mu <- data$log_mu + data$iota
    }
    if (context$stan_data$random[4]) {
      data$nu <- linpred_take(
        draws,
        "nu",
        cbind(linpred_shared_region(draws, "nu", data), data$k, data$s)
      )
      data$log_mu <- data$log_mu + data$nu
    }
    if (context$stan_data$random[5]) {
      data$kappa <- linpred_take(
        draws,
        "kappa",
        cbind(linpred_shared_region(draws, "kappa", data), data$j, data$s)
      )
      data$log_mu <- data$log_mu + data$kappa
    }
    if (context$stan_data$OD == 1L) {
      data$epsilon <- linpred_take(draws, "epsilon", cbind(data$n, data$s))
      data$log_mu <- data$log_mu + data$epsilon
    }
    components <- c(
      "z",
      "alpha",
      "betaX",
      "betaX_cat",
      "betaX_ord",
      "gammaX",
      "gammaX_cat",
      "gammaX_ord",
      "dlm",
      "iota",
      "nu",
      "kappa",
      "epsilon"
    )
    data <- dplyr::relocate(
      data,
      dplyr::any_of(components),
      .before = log_mu
    ) |>
      dplyr::select(-dplyr::where(is.integer))
    cached <- linpred_cache_set(fit, context$key, data)
  }

  linpred_apply_include(
    cached,
    "log_mu",
    list(
      intercepts = "alpha",
      predictors = c(
        "betaX",
        "betaX_cat",
        "betaX_ord",
        "gammaX",
        "gammaX_cat",
        "gammaX_ord"
      ),
      exposures = "dlm",
      site = "iota",
      season = "nu",
      survey = "kappa",
      OLRE = "epsilon",
      offset = "log_Delta"
    ),
    include
  )
}

linpred_context <- function(fit, submodel, ndraws, seed) {
  if (!inherits(fit, "countr_fit")) {
    cli::cli_abort("{.arg fit} must be a {.cls countr_fit} object.")
  }
  stan_data <- attr(fit, "stan_data", exact = TRUE)
  countr_data <- attr(fit, "countr_data", exact = TRUE)
  if (!inherits(countr_data, "countr_data")) {
    cli::cli_abort("The fit must contain valid {.cls countr_data} attributes.")
  }
  if (!is.null(ndraws)) {
    if (!rlang::is_integerish(ndraws, n = 1, finite = TRUE) || ndraws < 1) {
      cli::cli_abort("{.arg ndraws} must be a positive integer.")
    }
    seed <- seed %||% sample.int(.Machine$integer.max, 1)
  }
  list(
    stan_data = stan_data,
    countr_data = countr_data,
    ndraws = ndraws,
    seed = seed,
    key = if (is.null(ndraws)) {
      paste(submodel, "full", sep = ":")
    } else {
      paste(submodel, ndraws, seed, sep = ":")
    }
  )
}

linpred_include <- function(include, defaults) {
  unknown <- setdiff(names(include), names(defaults))
  if (length(unknown)) {
    cli::cli_abort("Unknown element{?s} in {.arg include}: {.val {unknown}}.")
  }
  utils::modifyList(defaults, include)
}

linpred_apply_include <- function(data, total, components, include) {
  excluded <- unlist(components[!unlist(include)], use.names = FALSE)
  excluded <- intersect(excluded, names(data))
  for (component in excluded) {
    data[[total]] <- data[[total]] - data[[component]]
  }
  data <- dplyr::select(data, -dplyr::any_of(excluded))
  dplyr::relocate(data, dplyr::all_of(total), .after = dplyr::last_col())
}

linpred_metadata <- function(countr_data, stan_data) {
  observations <- attr(countr_data, "observations", exact = TRUE)
  deployments <- attr(countr_data, "deployments", exact = TRUE)
  if (is.null(observations) || is.null(deployments)) {
    cli::cli_abort(
      "The fit must contain observation and deployment metadata attributes."
    )
  }
  site_keys <- deployments |>
    dplyr::distinct(.locationID, .season, .longitude, .latitude) |>
    dplyr::mutate(ik = dplyr::row_number())
  data <- observations |>
    # drop site coordinates so the join below re-adds the canonical ones
    dplyr::select(-dplyr::any_of(c(".longitude", ".latitude"))) |>
    dplyr::mutate(
      n = dplyr::row_number(),
      .by = .scientificName
    ) |>
    dplyr::left_join(
      site_keys,
      by = c(".locationID", ".season"),
      relationship = "many-to-one"
    ) |>
    dplyr::mutate(
      i = as.integer(.locationID),
      k = as.integer(.season),
      r = as.integer(.region),
      j = dplyr::dense_rank(.survey),
      s = as.integer(.scientificName)
    )

  # valid <- !is.na(data$ik) &
  #   data$i == stan_data$i_k[data$ik] &
  #   data$k == stan_data$k_i[data$ik] &
  #   data$r == stan_data$region[data$i] &
  #   data$j == stan_data$j_ik[data$n]
  # if (!all(valid)) {
  #   cli::cli_abort("Observation metadata do not align with the Stan indices.")
  # }
  data
}

linpred_coefficients <- function(stan_data, idx) {
  param <- c("psi_beta", "beta", "gamma")[idx]
  c(
    if (stan_data$P[idx] > 0L) param,
    if (stan_data$P_cat[idx] > 0L) paste0(param, "_cat"),
    if (stan_data$P_ord[idx] > 0L) paste0(param, "_ord_realised")
  )
}

linpred_variables <- function(stan_data, submodel) {
  occupancy <- submodel == "occupancy"
  coefficients <- if (occupancy) {
    linpred_coefficients(stan_data, 1L)
  } else {
    c(linpred_coefficients(stan_data, 2L), linpred_coefficients(stan_data, 3L))
  }
  c(
    "z",
    "alpha",
    coefficients,
    if (occupancy) {
      c(
        if (stan_data$random[1]) "psi_iota",
        if (stan_data$random[2]) "psi_nu"
      )
    } else {
      c(
        if (stan_data$P_exp > 0L) "dlm",
        if (stan_data$random[3]) "iota",
        if (stan_data$random[4]) "nu",
        if (stan_data$random[5]) "kappa",
        if (stan_data$OD == 1L) "epsilon"
      )
    }
  )
}

linpred_resample <- function(draws, ndraws, seed) {
  draws <- posterior::as_draws_rvars(draws)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  draws <- posterior::merge_chains(draws)
  posterior::resample_draws(draws, ndraws = ndraws)
}

linpred_draws <- function(fit, variables, ndraws, seed) {
  draws <- if (inherits(fit, "draws")) {
    posterior::subset_draws(fit, variable = variables)
  } else {
    stanli::as_draws_array(fit) |> posterior::subset_draws(variables)
  }
  draws <- posterior::as_draws_rvars(draws)
  if (!is.null(ndraws)) {
    draws <- linpred_resample(draws, ndraws, seed)
  }
  draws
}

linpred_take <- function(draws, variable, index) {
  draws[[variable]][index]
}

linpred_shared_region <- function(draws, variable, data, dimension = 1L) {
  if (dim(draws[[variable]])[dimension] == 1L) {
    rep(1L, nrow(data))
  } else {
    data$r
  }
}

linpred_cache <- function(fit) {
  cache <- attr(fit, "linpred_cache", exact = TRUE)
  if (is.null(cache)) {
    cache <- new.env(parent = emptyenv())
    attr(fit, "linpred_cache") <- cache
  }
  cache
}

linpred_cache_get <- function(fit, key) {
  cache <- linpred_cache(fit)
  if (exists(key, envir = cache, inherits = FALSE)) {
    get(key, envir = cache, inherits = FALSE)
  } else {
    NULL
  }
}

linpred_cache_set <- function(fit, key, data) {
  assign(key, data, envir = linpred_cache(fit))
  data
}

continuous_predictor_effect <- function(rows, X, coef_rvar) {
  regional <- dim(coef_rvar)[1L] > 1L
  design_rows <- !duplicated(rows[c(".row", "r")])
  design <- rows[design_rows, c(".row", "r")]
  X <- X[design_rows, , drop = FALSE]
  n <- nrow(design)
  S <- dim(coef_rvar)[3L]

  # A region's design matrix is multiplied by all species' coefficients at once.
  groups <- if (regional) {
    split(seq_len(n), design$r)
  } else {
    list(seq_len(n))
  }
  effect <- posterior::rvar(array(0, c(posterior::ndraws(coef_rvar), n, S)))
  for (g in groups) {
    rr <- if (regional) design$r[g[1L]] else 1L
    b <- coef_rvar[rr, , , drop = TRUE]
    dim(b) <- c(ncol(X), S)
    effect[g, ] <- X[g, , drop = FALSE] %*% b
  }

  design_key <- paste(design$.row, design$r)
  row_key <- paste(rows$.row, rows$r)
  effect[cbind(match(row_key, design_key), rows$s)]
}

add_predictor_effects <- function(
  data,
  coef_draws,
  stan_data,
  idx,
  row,
  pred
) {
  specs <- tibble::tibble(
    type = c("continuous", "categorical", "ordinal"),
    suffix = c("", "_cat", "_ord"),
    x_prefix = c("X", "X_cat", "X_ord"),
    n = c(stan_data$P[idx], stan_data$P_cat[idx], stan_data$P_ord[idx])
  )
  specs <- specs[specs$n > 0, , drop = FALSE]
  if (!nrow(specs)) {
    return(data)
  }
  specs$coefficient <- linpred_coefficients(stan_data, idx)
  specs$effect_name <- paste0(
    c("psi_beta", "beta", "gamma")[idx],
    "X",
    specs$suffix
  )
  rows <- dplyr::distinct(data, .row = .data[[row]], r, s)
  n <- nrow(rows)

  for (j in seq_len(nrow(specs))) {
    coef_rvar <- coef_draws[[specs$coefficient[j]]]
    X <- stan_data[[paste0(specs$x_prefix[j], idx)]]
    X <- X[rows$.row, , drop = FALSE]

    if (specs$type[j] == "continuous") {
      rows[[specs$effect_name[j]]] <- continuous_predictor_effect(
        rows,
        X,
        coef_rvar
      )
      next
    }

    P <- ncol(X)
    regional <- dim(coef_rvar)[1L] > 1L
    groups <- if (regional) {
      split(seq_len(n), rows[c("r", "s")], drop = TRUE)
    } else {
      split(seq_len(n), rows$s)
    }

    effect <- posterior::rvar(array(0, c(posterior::ndraws(coef_rvar), n)))
    for (g in groups) {
      rr <- if (regional) rows$r[g[1L]] else 1L
      ss <- rows$s[g[1L]]
      block <- Reduce(
        `+`,
        lapply(seq_len(P), function(p) {
          coef_rvar[cbind(rr, p, X[g, p], ss)]
        })
      )
      effect[g] <- block
    }
    rows[[specs$effect_name[j]]] <- effect
  }

  data <- data |>
    dplyr::left_join(
      dplyr::rename(rows, !!row := .row),
      by = c(row, "r", "s")
    )
  data[[pred]] <- data[[pred]] +
    Reduce(`+`, data[specs$effect_name])
  data
}

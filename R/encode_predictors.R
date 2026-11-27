#' Encode a predictor dataframe for the countr Stan model
#'
#' Splits a predictor dataframe into separate matrices/arrays for continuous,
#' categorical, and ordinal predictors, optionally scaling continuous
#' predictors, and extracts factor levels for use in the Stan model and for
#' post-processing.
#'
#' @param df A dataframe of predictors including the deployment ID column,
#'   and for survey mode a date column. If `NULL`, returns `NULL` immediately.
#' @param mode Character. Either `"site"` (returns `[I, P]` matrices) or
#'   `"survey"` (returns `[I, P, J]` arrays).
#' @param locationID <[`data-masking`][rlang::args_data_masking]> Name of the
#'   site column. Default: `locationID`.
#' @param season <[`data-masking`][rlang::args_data_masking]> Name of the season
#'   column. Default: `season`.
#' @param date `Date`. <[`data-masking`][rlang::args_data_masking]> Name of the
#'   date column. Default: `NULL`.
#' @param site_lvl `character`. Vector of site factor levels.
#' @param season_lvl `character`. Vector of season factor levels.
#' @param reference_dates A dataframe of dates defining the start of the first
#'   survey period per season. Default: `NULL`.
#' @param surveys A dataframe of survey dates and indexes per season. Default:
#'   `NULL`
#' @param summary_functions An optional named list mapping continuous survey
#'   predictor column names to summary functions, used when aggregating survey
#'   predictors over `survey_length`-length periods. Each value can be a
#'   function name as a string (e.g. `"sum"`) or a function object (e.g. `sum`).
#'   Numeric predictors not named in `summary_functions` are summarised with
#'   `mean`; categorical and ordinal
#' @param survey_length Positive integer. Number of days per survey period. Only
#'   used when `mode = "survey"`.
#' @param scale_predictors Logical. If `TRUE` (default), continuous predictors
#'   are scaled to zero mean and unit variance. When `mode = "survey"`, scaling
#'   parameters are derived from the site-averaged values per survey period
#'   rather than the raw site-by-survey values.
#'
#' @return A named list or `NULL` if `df` is `NULL`:
#'   \describe{
#'     \item{`X`}{Continuous predictor matrix `[I, P]` or array `[I, P, J]`.}
#'     \item{`X_mean`}{Augmented design matrix averaged within sites or surveys,
#'       with categorical treatment-to-last-level contrasts.}
#'     \item{`X_plus`}{Moore-Penrose pseudo-inverse of `X_mean`.}
#'     \item{`X_cat`}{Categorical integer matrix `[I, P_cat]` or array
#'       `[I, P_cat, J]`.}
#'     \item{`X_ord`}{Ordinal integer matrix `[I, P_ord]` or array
#'       `[I, P_ord, J]`.}
#'     \item{`C`}{Named list of factor levels per categorical predictor.}
#'     \item{`O`}{Named list of factor levels per ordinal predictor.}
#'     \item{`scale_params`}{Named list of `list(mean, sd)` per continuous
#'       predictor, or `NULL`.}
#'   }
#' @noRd
encode_predictors <- function(
  predictors,
  data,
  mode = c("site", "survey"),
  reference_dates = NULL,
  summary_functions = NULL,
  survey_length,
  scale_predictors = TRUE
) {
  mode <- match.arg(mode)

  # produce empty matrix
  I_lvl <- levels(data$.locationID)
  I <- length(I_lvl)
  J_lvl <- unique(data$.survey)
  J <- length(J_lvl)
  K_lvl <- levels(data$.season)
  K <- length(K_lvl)
  IK <- dplyr::distinct(data, .locationID, .season) |> nrow()
  N <- nrow(data)
  empty_matrix <- matrix(0, ifelse(mode == "site", IK, N), 0L)
  empty_mean <- matrix(0, ifelse(mode == "site", I, J), 0L)

  # return empties
  if (is.null(predictors)) {
    list(
      X = empty_matrix,
      X_mean = empty_mean,
      X_plus = matrix(0, 0L, nrow(empty_mean)),
      X_cat = empty_matrix,
      X_ord = empty_matrix
    )
  } else {
    # classify
    preds <- dplyr::select(
      predictors,
      -c(.locationID, ifelse(mode == "site", ".season", ".date"))
    )
    pred_names <- colnames(preds)
    types <- classify_predictors(preds)
    cont_cols <- types$numeric
    cat_cols <- types$categorical
    ord_cols <- types$ordinal
    fct_cols <- c(cat_cols, ord_cols)

    P <- length(cont_cols)
    P_cat <- length(cat_cols)
    C <- lapply(preds[cat_cols], levels)
    P_ord <- length(ord_cols)
    O <- lapply(preds[ord_cols], levels)

    # check factors and convert to integers
    single_cat <- names(C)[sapply(C, length) < 2]
    if (length(single_cat)) {
      cli::cli_abort(
        "The following categorical predictor{?s} {?has/have} fewer than 2
        levels: {.val {single_cat}}. Remove {?it/them} before passing to
        {.fun make_data}."
      )
    }

    double_ord <- names(O)[sapply(O, length) < 3]
    if (length(double_ord)) {
      cli::cli_abort(
        "The following ordinal predictor{?s} {?has/have} fewer than 3 levels:
        {.val {double_ord}}. Should be supplied as categorical instead?"
      )
    }
    check_empty_levels(preds, !!!rlang::syms(fct_cols))

    predictors <- dplyr::mutate(
      predictors,
      dplyr::across(dplyr::all_of(fct_cols), as.integer),
    )

    # survey aggregation
    if (mode == "survey") {
      # check summary functions
      if (!is.null(summary_functions)) {
        unknown <- setdiff(names(summary_functions), pred_names)
        if (length(unknown)) {
          cli::cli_abort(
            "The following predictors in {.arg summary_functions} were not
            found in {.arg survey_predictors}: {.val {unknown}}."
          )
        }

        invalid_fns <- names(purrr::discard(
          summary_functions,
          ~ is.function(.) || exists(as.character(.), mode = "function")
        ))
        if (length(invalid_fns)) {
          cli::cli_abort(
            "The following entries in {.arg summary_functions} have invalid 
            functions: {.val {invalid_fns}}."
          )
        }

        overrides <- intersect(names(summary_functions), fct_cols)
        if (length(overrides)) {
          cli::cli_warn(
            "Ignoring {.arg summary_functions} entries for non-numeric
            predictor{?s} {.val {overrides}}. Factor and ordinal predictors
            always use modal aggregation."
          )
        }
      }

      # produce final summary functions
      summary_fns <- purrr::set_names(pred_names) |>
        purrr::map(
          ~ {
            if (
              . %in%
                cont_cols &&
                !is.null(summary_functions) &&
                . %in% names(summary_functions)
            ) {
              match.fun(summary_functions[[.]])
            } else if (. %in% cont_cols) {
              mean
            } else {
              int_mode
            }
          }
        )

      # aggregate and summarise
      predictors <- dplyr::left_join(
        predictors,
        reference_dates,
        by = dplyr::join_by(between(.date, .start, .end))
      ) |>
        dplyr::mutate(
          .survey = aggregate_by_days(.date, .start, survey_length),
          .by = ".season"
        ) |>
        dplyr::summarise(
          dplyr::across(
            dplyr::all_of(pred_names),
            ~ summary_fns[[dplyr::cur_column()]](.)
          ),
          .by = c(.locationID, .survey)
        )

      # join survey indices
      # df <- dplyr::left_join(df, surveys, by = ".survey")
    }

    # scale continuous predictors
    scale_params <- NULL
    if (scale_predictors && P) {
      if (mode == "site") {
        # average over seasons for scaling
        site_means <- dplyr::summarise(
          predictors,
          dplyr::across(dplyr::all_of(cont_cols), mean),
          .by = .locationID
        )
        scale_params <- scaling_parameters(site_means, cont_cols)
        predictors <- dplyr::mutate(
          predictors,
          dplyr::across(
            dplyr::all_of(cont_cols),
            ~ (. - scale_params[[dplyr::cur_column()]][1]) /
              scale_params[[dplyr::cur_column()]][2]
          )
        )
      } else {
        # average over surveys for scaling
        survey_means <- dplyr::summarise(
          predictors,
          dplyr::across(dplyr::all_of(cont_cols), mean),
          .by = .survey
        )
        scale_params <- scaling_parameters(survey_means, cont_cols)
        predictors <- dplyr::mutate(
          predictors,
          dplyr::across(
            dplyr::all_of(cont_cols),
            ~ (. - scale_params[[dplyr::cur_column()]][1]) /
              scale_params[[dplyr::cur_column()]][2]
          )
        )
      }
    }
    X <- dplyr::select(predictors, dplyr::all_of(cont_cols)) |> as.matrix()
    X_cat <- dplyr::select(predictors, dplyr::all_of(cat_cols)) |> as.matrix()
    X_ord <- dplyr::select(predictors, dplyr::all_of(ord_cols)) |> as.matrix()
    X_aug <- augment_design_matrix(X, X_cat, X_ord, lengths(C))
    X_mean <- average_design_matrix(
      X_aug,
      if (mode == "site") predictors$.locationID else predictors$.survey
    )
    list(
      X = X,
      X_mean = X_mean,
      X_plus = pseudo_inverse_svd(X_mean),
      X_cat = X_cat,
      X_ord = X_ord,
      C = C,
      O = O,
      scale_params = scale_params
    )
  }
}

#' Extract factor levels from an encoder output
#'
#' @param enc Output of `encode_predictors()` or `NULL`.
#' @return A named list with elements `cat` and `ord`, each a named list of
#'   character vectors.
#' @noRd
enc_levels <- function(enc) {
  if (is.null(enc)) {
    NULL
  }
  list(
    cat = if (!rlang::is_empty(enc$C)) enc$C,
    ord = if (!rlang::is_empty(enc$O)) enc$O
  )
}

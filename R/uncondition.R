make_augmented_design <- function(X, X_cat, X_ord, C) {
  X <- augment_design_matrix(X, X_cat, X_ord, C)
  list(X = X, X_plus = pseudo_inverse_svd(X))
}

augment_design_matrix <- function(X, X_cat, X_ord, C) {
  X <- as.matrix(X)
  X_cat <- as.matrix(X_cat)
  X_ord <- as.matrix(X_ord)
  n <- nrow(X)
  P <- ncol(X)
  P_cat <- ncol(X_cat)
  P_ord <- ncol(X_ord)

  if (nrow(X_cat) != n || nrow(X_ord) != n) {
    cli::cli_abort("All predictor matrices must have the same number of rows.")
  }
  if (length(C) != P_cat || any(C < 2)) {
    cli::cli_abort(
      "{.arg C} must contain at least two levels for each categorical predictor."
    )
  }

  P_aug <- P + sum(C - 1) + P_ord
  X_aug <- matrix(0, nrow = n, ncol = P_aug)
  if (P) {
    X_aug[, seq_len(P)] <- X
  }

  idx <- P
  for (p in seq_len(P_cat)) {
    C_p <- C[p]
    for (c in seq_len(C_p - 1)) {
      X_aug[, idx + c] <- as.integer(X_cat[, p] == c) -
        as.integer(X_cat[, p] == C_p)
    }
    idx <- idx + C_p - 1
  }
  if (P_ord) {
    X_aug[, idx + seq_len(P_ord)] <- X_ord - 1
  }

  X_aug
}

average_design_matrix <- function(X, group) {
  X <- as.matrix(X)
  group <- factor(group, levels = unique(group))
  if (!ncol(X)) {
    return(matrix(numeric(), nrow = nlevels(group), ncol = 0))
  }
  counts <- tabulate(as.integer(group), nlevels(group))
  rowsum(X, group, reorder = FALSE) / counts
}

pseudo_inverse_svd <- function(X) {
  X <- as.matrix(X)
  if (!ncol(X)) {
    return(matrix(numeric(), nrow = 0, ncol = nrow(X)))
  }

  decomposition <- svd(X)
  tolerance <- max(dim(X)) * max(decomposition$d) * .Machine$double.eps
  keep <- decomposition$d > tolerance
  if (!any(keep)) {
    return(matrix(0, nrow = ncol(X), ncol = nrow(X)))
  }

  decomposition$v[, keep, drop = FALSE] %*%
    sweep(
      t(decomposition$u[, keep, drop = FALSE]),
      1,
      decomposition$d[keep],
      "/"
    )
}

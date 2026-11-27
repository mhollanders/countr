# exposure limits must be non-negative numeric scalars

    Code
      check_exposure_scalar(-1, "max_lag")
    Condition
      Error in `check_exposure_scalar()`:
      ! `max_lag` must be a non-negative number.

---

    Code
      check_exposure_scalar(Inf, "max_dist")
    Condition
      Error in `check_exposure_scalar()`:
      ! `max_dist` must be a non-negative number.

---

    Code
      check_exposure_scalar(c(1, 2), "max_lag")
    Condition
      Error in `check_exposure_scalar()`:
      ! `max_lag` must be a non-negative number.

---

    Code
      check_exposure_scalar("1", "max_dist")
    Condition
      Error in `check_exposure_scalar()`:
      ! `max_dist` must be a non-negative number.

# named exposure limits are validated

    Code
      truncate_exposure_lags(data, list(1))
    Condition
      Error in `resolve_exposure_param()`:
      ! `exposure_params$max_lag` must be a non-negative numeric scalar, `NULL`, or a named list of such values.

---

    Code
      prepare_exposure_distances(data, list(unknown = 1))
    Condition
      Error in `resolve_exposure_param()`:
      ! The following `exposureType` supplied for `max_dist` do not exist: "unknown".

---

    Code
      prepare_exposure_distances(data, list(b = 1))
    Condition
      Error in `resolve_exposure_param()`:
      ! `exposure_params$max_dist` is only applicable to spatial exposure types, not "b".


# make_data requires deployment coordinates

    Code
      make_data(deployments, make_test_observations(), verbose = FALSE)
    Condition
      Error in `check_cols_exist()`:
      ! The following columns were not found in `deployments`: "longitude" and "latitude".

# make_data rejects non-integerish counts

    Code
      make_data(make_test_deployments(), observations, verbose = FALSE)
    Condition
      Error in `make_observations()`:
      ! Observation counts must be integerish.


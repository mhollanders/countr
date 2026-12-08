test_that("exposure species-scale priors are configurable", {
  priors <- set_priors(
    delta_tau = 1,
    tau_temp_tau = 2,
    omega_tau = 3,
    ell_star_tau = 4,
    tau_spat_tau = 5,
    verbose = FALSE
  )

  expect_equal(priors$delta_tau_exponential, 1)
  expect_equal(priors$tau_temp_tau_exponential, 2)
  expect_equal(priors$omega_tau_exponential, 3)
  expect_equal(priors$ell_star_tau_exponential, 4)
  expect_equal(priors$tau_spat_tau_exponential, 5)
})

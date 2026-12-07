# Agent guidance for countr

## Project overview

`countr` is an R package for Bayesian occupancy models for automated recording-unit and other remote-sensor data. The Stan models support single or multiple species, regions, seasons, and static or dynamic occupancy.

## Architecture

- `inst/stan/countr.stan` is the main Stan program. It includes `coefficients.stanfunctions`, `random.stanfunctions`, `partial.stanfunctions`, `geometric_poisson.stanfunctions`, and `util.stanfunctions`.
- The model has occupancy and detection submodels. Predictor design sets are occupancy site (1), detection site (2), and detection survey (3); each supports continuous, categorical, and ordinal predictors.
- `R/make_data.R` builds most Stan data. `R/countr.R` adds random-effect and regional flags, `R/random.R` configures random and kernel effects, `R/set_priors.R` defines prior hyperparameters, and `R/exposure-params.R` prepares spatial filtering and distributed-lag truncation.
- `partial.stanfunctions` implements the likelihood used by `reduce_sum()`. Its calculations must remain aligned with the serial likelihood in `countr.stan`.

## Model invariants

- Random and kernel flags are ordered `site_occ`, `season_occ`, `site`, `season`, `survey`.
- Hierarchical effects use centred or non-centred sum-to-zero constructions. Region-level effects use sum-to-zero regional and species deviations.
- Overdispersion codes are Poisson (`OD == 0`), observation-level random effects (`OD == 1`), negative binomial (`OD == 2`), and geometric Poisson (`OD == 3`). NB and GP share a positive `sigma`: NB uses `phi = 1 / sigma^2`; GP uses `theta = sigma^2 / (2 + sigma^2)`. OLRE uses `epsilon`.
- Generated quantities include exposure effects, unconditional coefficients, `log_lik`, dynamic `log_lik_ik`, latent occupancy, and posterior predictions. Optional Monte Carlo integration applies to site effects in `log_lik` and `log_lik_ik`; do not describe it as OLRE marginalisation.
- Changes to dimensions or indexing must be checked across R data construction, Stan declarations, serial and threaded likelihoods, generated quantities, and prediction code.

## Development workflow

- Add focused `testthat` coverage for R-side changes and run the relevant test file before broader checks.
- Run the complete package tests with `devtools::test()` and package checks with `devtools::check()` when warranted.
- Regenerate documentation with `devtools::document()` after changing roxygen comments or exported interfaces.
- Package tests currently do not fit the Stan model. For Stan changes, inspect all mirrored code paths and use a targeted compile or diagnostic fit where feasible.
- Cached Stan build configuration disables range checks. Re-enable range checks for diagnostic runs when possible.

## Change discipline

Prefer small, focused changes. Do not silently change model parameterisations, estimands, prior meanings, or indexing conventions. Treat successful compilation as necessary but insufficient: verify the statistical meaning and array shapes. Keep user documentation, roxygen documentation, and prediction behavior consistent with model changes.

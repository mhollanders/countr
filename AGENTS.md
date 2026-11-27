# countr project memory

## Model map

- `inst/stan/countr.stan` is the main Stan program. It includes five helper files: `coefficients.stanfunctions`, `random.stanfunctions`, `partial.stanfunctions`, `geometric_poisson.stanfunctions`, and `util.stanfunctions`.
- The model has occupancy and detection submodels, with three predictor design sets: occupancy site (1), detection site (2), and detection survey (3). Each supports continuous, categorical, and ordinal predictors. It supports single/multiple species, regions, seasons, and static/dynamic occupancy.
- Hierarchical effects use centred or non-centred, sum-to-zero constructions. Random site, season, and survey effects can be Gaussian processes, unstructured multivariate normals, or omitted. Region-level effects use sum-to-zero regional and species deviations.
- Overdispersion options are negative binomial (`NB`, Stan `OD == 2`), geometric Poisson (`GP`, `OD == 3`), observation-level random effects (`OLRE`, `OD == 1`), and Poisson (`OD == 0`). NB and GP now share a positive `sigma` construction: NB uses `phi = 1 / sigma^2`; GP uses `theta = sigma^2 / (2 + sigma^2)`. OLRE uses `epsilon`.
- Exposure effects use distributed-lag constructions. `R/exposure-params.R` prepares spatial filtering and lag truncation.
- `partial.stanfunctions` duplicates the likelihood for `reduce_sum()` over sites or regions. Its calculations must remain aligned with the serial likelihood in `countr.stan`.
- Generated quantities include exposure effects, unconditional coefficients, `log_lik`, dynamic `log_lik_ik`, latent occupancy, posterior predictions, and optional Monte Carlo integration of site effects into `log_lik`/`log_lik_ik`. The former `log_lik2` output and regional unconditional coefficient arrays were removed.
- `R/make_data.R` builds most Stan data. `R/countr.R` adds random-effect and regional flags. `R/random.R` orders random/kernel flags as `site_occ`, `season_occ`, `site`, `season`, `survey`. `R/set_priors.R` defines prior hyperparameters.
- Cached build configuration disables Stan range checks, so diagnostic runs should re-enable them where possible. The package tests currently do not fit the Stan model.

## Candidate-bug ledger: verified status (2026-11-24)

The 2026-11-20 review was targeted, not a proof of whole-model correctness. The current source was checked again on 2026-11-24. No source files were changed during either review.

### Verified fixed or accepted design decisions

- Original items 1-14 are fixed. Items 13 and 14 were rechecked on 2026-11-24: regional predictor LKJ priors now sit outside `if (MS)`, and threaded regional exposure effects use `i - i_sm1`.
- Original item 15's season-loop counters advance after every season. The remaining `R = max(r_k)` construction is accepted under the user's intended-data invariant that region `R` occurs among the eligible region-season cells.
- Original item 16 is accepted under the intended-data invariant that every region contains more than one site.
- Original item 17 is accepted under the intended-data invariant for eligible surveys per season.
- Original item 18 is no longer applicable: generated quantities no longer contain the guarded second-column reads.
- Original item 19 is fixed: `uncondition()` sizes categorical species arrays with `MS * P_cat`.
- Original item 20 is fixed by removing the regional `psi_beta2`, `beta2`, and `gamma2` arrays; remaining unconditional outputs are global mean/species terms.
- Original item 21 is resolved by design: `log_lik2` was removed and Monte Carlo output replaces `log_lik`. The estimand integrates species-specific `[i, s]` site deviations conditional on their shared across-species mean site effect; the shared mean is not itself an `[i, s]` parameter. OLRE marginalisation is not claimed.

### Smaller adjacent issues still present

- `R/predict.R:230` still indexes the matrix `theta` with only `theta[s]`; regional GP prediction needs deliberate row/column indexing.
- `R/countr.R:377-380` warning still says `loo_draws` applies to OLREs, although MC activation and documentation now cover site effects only.
- `R/countr.R:77-79` and `man/countr.Rd` still document the removed `latent` argument; `R/plot_fit.R` and related documentation still condition on `stan_data$latent`/`latent = TRUE`.
- `README.md:144,157` and `slides/slides.qmd:353` still refer to removed `log_lik2` output.
- `R/set_priors.R` no longer has the old incorrect InvGamma label for `theta`; the current overdispersion labels use `sigma_bar` and `sigma_W`.

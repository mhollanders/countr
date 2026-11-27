# countr

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/mhollanders/countr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mhollanders/countr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

countr fits Bayesian multispecies occupancy models with count 
observation models to remote sensor data like those derived from camera traps 
and passive acoustic monitoring. The approach differs from 
standard occupancy models in that the focus is on quantifying detection rates, 
rather than treating detection as a nuisance parameter to correct for. The 
[countr model](https://mhollanders.github.io/countr/articles/model.html) 
implements hierarchical species-level random effects with spatial and temporal 
Gaussian processes, variance decomposition via global-local shrinkage priors, 
automatically implements single season or dynamic models structures, and is 
built on [Stan](https://mc-stan.org/) via 
[stanli](https://github.com/seantalts/stanli).

## Why countr?

To fit traditional occupancy models with binary observation models, data derived
from remote sensors is usually collapsed to detection/non-detection events. Models that do
use the counts, like $N$-mixture models for estimating abundance, rely on 
assumptions that are usually violated with these data. countr models the counts 
without imposing strict assumptions, while still accounting for species absences
at the site level through occupancy modeling. 

## Installation

Install countr from GitHub:
```r
# install.packages("remotes")
remotes::install_github("mhollanders/countr")
```

countr requires stanli >= 0.32.0. If you have not used stanli before, run:
```r
install.packages("stanli", repos = "https://seantalts.r-universe.dev")
stanli::stanli_install()
```

## Getting started

### 1. Prepare data

`make_data()` accepts deployment and observation data frames following the
[camtrapDP](https://tdwg.github.io/camtrap-dp/) format:
```r
data <- make_data(
  deployments = deployments,
  observations = observations,
  failures = failures,  # also accepts failure dates per site
  survey_length = 14, # aggregate to 2-weekly survey periods
  window_minutes = 30,  # use 30-minute windows, retaining highest count
  detection_site_predictors = site_predictors,
  survey_predictors = survey_predictors 
)
data
#> ── countr data ─────────────────────────────────────────────────────
#> Sites (I): 30
#> Surveys (J): 228
#> Survey span: 2019-11-06 to 2024-03-13
#> Regions (R): 3
#> Species (S): 8
#> Detections: 3829
#> Survey length: 7 days
#> Windowing: 30 minutes
#> Day start: midday
#> Occupancy predictors: 0
#> Detection site predictors: 0
#> Survey predictors: 0
#> Exposures: 0
```

### 2. Fit a model

```r
# set some priors for hyperparameters (unspecified use defaults)
priors <- set_priors(
  psi_bar = c(1, 2),  # Beta(1, 2) for mean occupancy
  psi_R2 = c(2, 3)   # Beta(2, 3) for logit occupancy R2
)
#> ── countr priors ───────────────────────────────────────────────────────────
#> psi_bar: Beta(1, 2)
#> mu_bar: Gamma(1, 1)
#> q_bar: Gamma(1, 3)
#> psi_R2: Beta(2, 3)
#> mu_R2: Beta(2, 2)
#> psi_theta: Gamma(1, 1)
#> ...

# fit the model
fit <- countr(data, prior = priors, init_radius = 0.1)
```

By default this fits a model with spatial and temporal Gaussian processes,
logistic-normal variance decomposition, and negative binomial observation model, 
using NUTS(https://mc-stan.org/docs/reference-manual/mcmc.html) with 4 chains. 
See `?countr` and `?set_priors` to customise the model structure and priors.

### 3. Check some output

```r
# site occupancy and detection rates
plot_sites(fit)
```

![](man/figures/sites.png)

```r
# temporal detection trends
plot_surveys(
  fit, 
  species = c("Fox", "Malleefowl", "Tammar Wallaby"),
  geom = "lineribbon",
  linewidth = 0.5,
  show.legend = FALSE
)
```

![](man/figures/surveys.png)

Key design choices in countr are (multispecies) random site and survey effects
implemented as hierarchical multivariate Gaussian processes. Interspecific 
correlations are estimated for responses to predictors and random effects to 
explore species interactions.

```r
# variance partitions
plot_partitions(fit)
```

![](man/figures/partitions.png)

[R2D2M2](https://projecteuclid.org/journals/electronic-journal-of-statistics/volume-17/issue-1/Intuitive-joint-priors-for-Bayesian-linear-multilevel-models--The/10.1214/23-EJS2136.full) 
priors are used to handle model complexity through
variance decomposition of the occupancy and detection linear predictors.

### 4. Interrogate

```r
# use PSIS-LOO-CV on the site-by-species level log likelihood
loo(fit)

# posterior predictive checking with rootograms of site-by-species counts
pp_check(fit)

# check prior sensitivity using power-scaling
draws <- stanli::as_draws_array(fit)
posterior::subset_draws(draws, c("log_lik", "lprior", "psi_bar", "mu_bar")) |> 
  priorsense::powerscale_plot_dens()
```

The model stores marginal site-by-species log likelihoods (`log_lik`), the log
prior density (`lprior`), and posterior predictions for the full detection
history (`yrep`) or aggregated site-by-species counts (`Qrep`). Site-level random
effects are Monte Carlo marginalised out reduce high Pareto *k* values.

## Learn more

- `vignette("model")`
- `?make_data`, `?countr`, `?set_priors`

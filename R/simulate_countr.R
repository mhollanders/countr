simulate_countr <- function(
  I = 100,
  J = 52,
  S = 10,
  R = 5,
  K = 1,
  occupancy_site_predictors = list(
    continuous = 0L,
    categorical = 0L,
    ordinal = 0L
  ),
  detection_site_predictors = list(
    continuous = 0L,
    categorical = 0L,
    ordinal = 0L
  ),
  survey_predictors = list(continuous = 0L, categorical = 0L, ordinal = 0L),
  random = list(
    site = gp(),
    survey = gp()
  ),
  project = list(site = TRUE, survey = TRUE),
  prior = set_priors(verbose = FALSE)
) {
  # checks
  if (!inherits(prior, "countr_priors")) {
    cli::cli_abort("{.arg prior} must be an {.cls countr_priors} object.")
  }
  if (K == 1 && random$site_occ != "none" && season_occ != "none") {
    cli::cli_abort(
      "There can be no random effects for occpuancy in single \\
    season models"
    )
  }

  # levels
  site_lvl <- paste("Site", 1:I)
  survey_lvl <- seq.Date(as.Date("1994-05-07"), by = "week", length.out = J)
  species_lvl <- paste("Species", 1:S)
  region_lvl <- paste("Season", 1:R)
  season_lvl <- paste("Season", 1:K)

  # validate random effects
  random_effects <- make_random(random, K)
  random <- purrr::map_int(random_effects, ~ .$random)
  project <- as.integer(unlist(project))
  SS <- purrr::map_int(random_effects, ~ .$species_length_scales)
  kernel <- purrr::map_int(random_effects, ~ .$kernel)

  # make spatial
  XY <- if (random_effects$site$kernel || random_effects$site_occ$kernel) {
    matrix(runif(I * 2, 0, 10), I, 2)
  } else {
    matrix(0, I, 2)
  }
  dimnames(XY) <- list(site_lvl, c("X", "Y"))

  site_effects <- any(purrr::map_lgl(
    random[intersect(c("site", "site_occ"), names(random))],
    ~ .$random == 1
  ))

  # variance partitions
  psi_V <- sum(unlist(occupancy_site_predictors))

  # intercepts
  psi_bar <- rbeta(1, prior$psi_bar_beta[1], prior$psi_bar_beta[2])
  mu_bar <- rgamma(1, prior$mu_bar_gamma[1], prior$mu_bar_gamma[2])

  #
}

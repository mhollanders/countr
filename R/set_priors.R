#' Set priors for the countr model
#'
#' Constructs and validates a named list of prior hyperparameters for use with
#' [countr()]. Any unspecified priors use the defaults listed below.
#'
#' @param psi_bar Numeric vector of length 2. `c(a, b)` for a Beta(a, b) prior
#'   on the back-transformed occupancy intercept. Default: `c(1, 1)`.
#' @param q_bar Numeric vector of length 2. `c(shape, rate)` for
#'   Gamma(shape, rate) priors on the back-transformed annual colonisation and
#'   emigration rate intercepts for multiseason models. Default: `c(1, 3)`.
#' @param mu_bar Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the back-transformed detection intercept.
#'   Default: `c(1, 1)`.
#' @param psi_R2 Numeric vector of length 2. `c(a, b)` for a Beta(a, b) prior
#'   on $R^2^$ of occupancy log odds. Uses  `psi_bar / (1 - psi_bar)` as
#'   pseudo-variance (see Piironen and Vehtari 2017, sec. 3.5).
#'   Default: `c(2, 2)`.
#' @param mu_R2 Numeric vector of length 2. `c(a, b)` for a Beta(a, b) prior
#'   on $R^2^$ of log detection nrates. Uses  `(1 / mu_bar)` as  pseudo-variance
#'   (see Piironen and Vehtari 2017, sec. 3.5). Default: `c(2, 2)`.
#' @param psi_theta Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the occupancy variance partition sparsity
#'   parameter. Default: `c(1, 1)`.
#' @param mu_theta Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the detection variance partition sparsity
#'   parameter. Default: `c(1, 1)`.
#' @param delta Numeric vector of length 2. `c(mean, sd)` for a Normal(mean, sd)
#'   prior on mean exposure effects. Default: `c(0, 1)`.
#' @param tau_temp Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the mean lifetime (`1 / rate`) of exponential
#'   temporal decay of exposures, in units of the chosen `survey_length`.
#'   Default: `c(1, 0.01)`.
#' @param omega Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the inverse square root of the shape of gamma
#'   temporal decay of exposures. Default: `c(1, 1)`.
#' @param ell_star Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the mode of gamma temporal decay of exposures,
#'   in units of the chosen `survey_length`. Default: `c(1, 0.01)`.
#' @param tau_spat Numeric vector of length 2. `c(shape, rate)` for a
#'   Gamma(shape, rate) prior on the mean lifetime (`1 / rate`) of exponential
#'   spatial decay of exposures, in km. Default: `c(1, 1)`.
#' @param delta_tau Positive scalar. Exponential prior rate for the scale (SD)
#'   of species-level exposure effects. Default: `2`.
#' @param tau_temp_tau Positive scalar. Exponential prior rate for the scale
#'   (SD) of species-level temporal exponential decay parameters on the
#'   bisoftplus scale. Default: `2`.
#' @param omega_tau Positive scalar. Exponential prior rate for the scale (SD)
#'   of species-level temporal gamma decay shape parameters on the bisoftplus
#'   scale. Default: `2`.
#' @param ell_star_tau Positive scalar. Exponential prior rate for the scale
#'   (SD) of species-level temporal gamma decay mode parameters on the
#'   bisoftplus scale. Default: `2`.
#' @param tau_spat_tau Positive scalar. Exponential prior rate for the scale
#'   (SD) of species-level spatial decay parameters on the bisoftplus scale.
#'   Default: `2`.
#' @param iota_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the detection spatial GP length scale.
#'   Default: `c(1, 1)`.
#' @param kappa_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the temporal GP length scale. Default:
#'   `c(1, 1)`.
#' @param kappa_ell_periodic Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the periodic temporal GP length scale.
#'   Default: `c(1, 1)`.
#' @param kappa_phi Numeric vector of length 2. `c(alpha[1], alpha[2])` for a
#'   Dirichlet(alpha) prior on the temporal GP variance partitions of the
#'   Matern and periodic kernels. Default: `c(1, 1)`.
#' @param nu_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the detection season GP length scale.
#'   Default: `c(1, 1)`.
#' @param psi_iota_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the occupancy spatial GP length scale.
#'   Default: `c(1, 1)`.
#' @param psi_nu_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the occupancy season GP length scale.
#'   Default: `c(1, 1)`.
#' @param epsilon_ell Numeric vector of length 2. `c(alpha, beta)` for an
#'   InvGamma(alpha, beta) prior on the OLRE length scale. Default: `c(1, 1)`.
#' @param sigma_bar Positive scalar. Rate parameter for the approximate
#'   penalised-complexity prior on baseline overdispersion. For negative
#'   binomial models, an Exponential(`sigma_bar`) prior is placed
#'   directly on `sigma_bar = 1 / sqrt(phi)`. For geometric Poisson models,
#'   the same exponential prior is placed on the overdispersion odds
#'   `omega = theta / (1 - theta) = sigma_bar^2 / 2`, equivalently a
#'   Rayleigh(`1 / sqrt(sigma_bar)`) prior on `sigma_bar`.
#'   Default: `1`.
#' @param sigma_W Positive scalar. Exponential prior rate on the variance of
#'   species/region-level hierarchical overdispersion parameters. Default: `1`.
#' @param alpha_O Positive scalar. LKJ prior on the \eqn{[2, 2]} occupancy
#'   log odds/log detection rate correlation matrix. Default: `1`.
#' @param psi_beta_s_O Positive scalar. LKJ prior on the \eqn{[S, S]}
#'   correlation matrix of species-specific occupancy site coefficients. Only
#'   used when site predictors are supplied for occupancy in [make_data()].
#'   Default: `1`.
#' @param psi_beta_r_O Positive scalar. LKJ prior on the \eqn{[R, R]}
#'   correlation matrix of region-specific occupancy site coefficients. Only
#'   used when region-specific site predictors are specified for occupancy in
#'   [countr()]. Default: `1`.
#' @param beta_s_O Positive scalar. LKJ prior on the \eqn{[S, S]}
#'   correlation matrix of species-specific detection site coefficients. Only
#'   used when site predictors are supplied for detection in [make_data()].
#'   Default: `1`.
#' @param beta_r_O Positive scalar. LKJ prior on the \eqn{[R, R]}
#'   correlation matrix of region-specific detection site coefficients. Only
#'   used when region-specific site predictors are specified for detection in
#'   [countr()]. Default: `1`.
#' @param gamma_s_O Positive scalar. LKJ prior on the \eqn{[S, S]} correlation
#'   matrix of species-specific survey coefficients. Only used when survey
#'   predictors are supplied. Default: `1`.
#' @param gamma_r_O Positive scalar. LKJ prior on the \eqn{[R, R]}
#'   correlation matrix of region-specific survey coefficients. Only used when
#'   region-specific survey predictors are specified in [countr()]. Default: `1`.
#' @param iota_O Positive scalar. LKJ prior on the \eqn{[S, S]} correlation
#'   matrix of species-specific site effects on detection. Default: `1`.
#' @param kappa_O Positive scalar. LKJ prior on the \eqn{[S, S]} correlation
#'   matrix of species-specific survey effects. Default: `1`.
#' @param nu_O Positive scalar. LKJ prior on the \eqn{[S, S]} correlation
#'   matrix of species-specific season effects on detection. Default: `1`.
#' @param psi_iota_O Positive scalar. LKJ prior on the \eqn{[S, S]}
#'   correlation matrix of species-specific season effects on detection.
#'   Default: `1`.
#' @param psi_nu_O Positive scalar. LKJ prior on the \eqn{[S, S]} correlation
#'   matrix of species-specific season effects on occupancy. Default: `1`.
#' @param epsilon_O Positive scalar. LKJ prior on the \eqn{[S, S]}
#'   correlation matrix of species-specific OLRE residuals. Default: `1`.
#' @param verbose Logical. If `TRUE` (default), prints list of priors.
#'
#' @return An `countr_priors` object (a named list) for use with [countr()].
#'
#' @seealso [countr()]
#' @export
set_priors <- function(
  psi_bar = c(1, 1),
  q_bar = c(1, 3),
  mu_bar = c(1, 1),
  psi_R2 = c(2, 2),
  mu_R2 = c(2, 2),
  psi_theta = c(1, 1),
  mu_theta = c(1, 1),
  delta = c(0, 1),
  tau_temp = c(1, 0.01),
  omega = c(1, 1),
  ell_star = c(1, 0.01),
  tau_spat = c(1, 1),
  delta_tau = 2,
  tau_temp_tau = 2,
  omega_tau = 2,
  ell_star_tau = 2,
  tau_spat_tau = 2,
  iota_ell = c(1, 1),
  kappa_ell = c(1, 1),
  kappa_ell_periodic = c(1, 1),
  kappa_phi = c(1, 1),
  nu_ell = c(1, 1),
  psi_iota_ell = c(1, 1),
  psi_nu_ell = c(1, 1),
  epsilon_ell = c(1, 1),
  sigma_bar = 1,
  sigma_W = 1,
  alpha_O = 1,
  psi_beta_s_O = 1,
  psi_beta_r_O = 1,
  beta_s_O = 1,
  beta_r_O = 1,
  gamma_s_O = 1,
  gamma_r_O = 1,
  iota_O = 1,
  kappa_O = 1,
  nu_O = 1,
  psi_iota_O = 1,
  psi_nu_O = 1,
  epsilon_O = 1,
  verbose = TRUE
) {
  # length checks
  expected_lengths <- list(
    psi_bar = 2L,
    q_bar = 2L,
    mu_bar = 2L,
    psi_R2 = 2L,
    mu_R2 = 2L,
    psi_theta = 2L,
    mu_theta = 2L,
    delta = 2L,
    tau_temp = 2L,
    omega = 2L,
    ell_star = 2L,
    tau_spat = 2L,
    delta_tau = 1L,
    tau_temp_tau = 1L,
    omega_tau = 1L,
    ell_star_tau = 1L,
    tau_spat_tau = 1L,
    iota_ell = 2L,
    kappa_ell = 2L,
    kappa_ell_periodic = 2L,
    kappa_phi = 2L,
    nu_ell = 2L,
    psi_iota_ell = 2L,
    psi_nu_ell = 2L,
    epsilon_ell = 2L,
    sigma_bar = 1L,
    sigma_W = 1L,
    alpha_O = 1L,
    psi_beta_s_O = 1L,
    psi_beta_r_O = 1L,
    beta_s_O = 1L,
    beta_r_O = 1L,
    gamma_s_O = 1L,
    gamma_r_O = 1L,
    iota_O = 1L,
    kappa_O = 1L,
    nu_O = 1L,
    psi_iota_O = 1L,
    psi_nu_O = 1L,
    epsilon_O = 1L
  )

  # length and positivity
  args <- mget(names(expected_lengths))
  purrr::iwalk(expected_lengths, \(expected_len, nm) {
    if (length(args[[nm]]) != expected_len) {
      cli::cli_abort(
        "{.arg {nm}} must have length {expected_len}, not {length(args[[nm]])}."
      )
    }
    if (any(args[[nm]] < 0)) {
      cli::cli_abort("All values in {.arg {nm}} must not be negative.")
    }
  })

  # set priors
  priors <- structure(
    list(
      psi_bar_beta = psi_bar,
      q_bar_gamma = q_bar,
      mu_bar_gamma = mu_bar,
      psi_R2_beta = psi_R2,
      mu_R2_beta = mu_R2,
      psi_theta_gamma = psi_theta,
      mu_theta_gamma = mu_theta,
      delta_normal = delta,
      tau_temp_gamma = tau_temp,
      omega_gamma = omega,
      ell_star_gamma = ell_star,
      tau_spat_gamma = tau_spat,
      delta_tau_exponential = delta_tau,
      tau_temp_tau_exponential = tau_temp_tau,
      omega_tau_exponential = omega_tau,
      ell_star_tau_exponential = ell_star_tau,
      tau_spat_tau_exponential = tau_spat_tau,
      iota_ell_inv_gamma = iota_ell,
      kappa_ell_inv_gamma = kappa_ell,
      kappa_ell_periodic_inv_gamma = kappa_ell_periodic,
      kappa_phi_dirichlet = kappa_phi,
      nu_ell_inv_gamma = nu_ell,
      psi_iota_ell_inv_gamma = psi_iota_ell,
      psi_nu_ell_inv_gamma = psi_nu_ell,
      epsilon_ell_inv_gamma = epsilon_ell,
      sigma_bar_lambda = sigma_bar,
      sigma_W_exponential = sigma_W,
      alpha_O_LKJ = alpha_O,
      psi_beta_s_O_LKJ = psi_beta_s_O,
      psi_beta_r_O_LKJ = psi_beta_r_O,
      beta_s_O_LKJ = beta_s_O,
      beta_r_O_LKJ = beta_r_O,
      gamma_s_O_LKJ = gamma_s_O,
      gamma_r_O_LKJ = gamma_r_O,
      iota_O_LKJ = iota_O,
      kappa_O_LKJ = kappa_O,
      nu_O_LKJ = nu_O,
      psi_iota_O_LKJ = psi_iota_O,
      psi_nu_O_LKJ = psi_nu_O,
      epsilon_O_LKJ = epsilon_O
    ),
    class = "countr_priors"
  )
  if (verbose) {
    print(priors)
  }
  invisible(priors)
}

#' Automatically determine inverse gamma hyperparameters, used for Gaussian
#' process length scales in countr models.
#'
#' Finds inverse gamma shape (alpha) and rate (beta) parameters such that
#' \code{tail_prob} prior probability mass falls below \code{bounds[1]} and
#' \code{tail_prob} falls above \code{bounds[2]}, placing
#' \code{1 - 2 * tail_prob} of the mass within the bounds.
#'
#' @param bounds Numeric vector of length 2. Lower and upper bounds on the
#'   length scale. For a spatial GP, the bounds could be the minimum and maximum
#'   distance between sites
#'
#'   For a periodic kernel with a fixed annual cycle, the lower
#'   bound should be the minimum temporal spacing between observations (e.g.
#'   \code{1/52} for weekly data) and the upper bound should be the period
#'   (e.g. \code{1} for an annual cycle).
#' @param tail_prob Numeric scalar in (0, 0.5). The probability mass to place
#'   in each tail. For example, \code{0.05} places 5% of the prior below
#'   \code{bounds[1]} and 5% above \code{bounds[2]}.
#' @return Numeric vector of length 2, \code{c(alpha, beta)}, giving the shape
#'   and rate of the fitted inverse gamma prior.
#' @keywords internal
auto_inv_gamma <- function(bounds, tail_prob) {
  # checks
  if (tail_prob < 0 | tail_prob > 1) {
    cli::cli_abort(
      "{.arg tails} must be between 0 and 1."
    )
  }
  if (any(bounds < 0)) {
    cli::cli_abort(
      "{.arg bounds} must be greater than 0."
    )
  }

  # inverse gamma CDF
  pinvgamma <- function(q, alpha, beta) {
    stats::pgamma(1 / q, alpha, beta, lower.tail = FALSE)
  }

  # initial values
  mid <- sqrt(bounds[1] * bounds[2])
  alpha0 <- 3
  beta0 <- mid * (alpha0 + 1)
  init <- log(c(alpha0, beta0))

  fit <- stats::optim(
    init,
    \(params) {
      alpha <- exp(params[1])
      beta <- exp(params[2])
      r1 <- pinvgamma(bounds[1], alpha, beta) - tail_prob
      r2 <- 1 - pinvgamma(bounds[2], alpha, beta) - tail_prob
      r1^2 + r2^2
    },
    method = "Nelder-Mead"
  )
  fit$par
}

#' Print method for countr_priors objects
#'
#' @param x A `countr_priors` object.
#' @param ... Ignored.
#' @keywords internal
#' @export
print.countr_priors <- function(x, ...) {
  cli::cli_h1("countr priors")
  cli::cli_dl(
    c(
      "psi_bar" = "Beta({x$psi_bar_beta[1]}, {x$psi_bar_beta[2]})",
      "q_bar" = "Gamma({x$q_bar_gamma[1]}, {x$q_bar_gamma[2]})",
      "mu_bar" = "Gamma({x$mu_bar_gamma[1]}, {x$mu_bar_gamma[2]})",
      "psi_R2" = "Beta({x$psi_R2_beta[1]}, {x$psi_R2_beta[2]})",
      "mu_R2" = "Beta({x$mu_R2_beta[1]}, {x$mu_R2_beta[2]})",
      "psi_theta" = "Gamma({x$psi_theta_gamma[1]}, {x$psi_theta_gamma[2]})",
      "mu_theta" = "Gamma({x$mu_theta_gamma[1]}, {x$mu_theta_gamma[2]})",
      "delta" = "Normal({x$delta_normal[1]}, {x$delta_normal[2]})",
      "tau_temp" = "Gamma({x$tau_temp_gamma[1]}, {x$tau_temp_gamma[2]})",
      "omega" = "Gamma({x$omega_gamma[1]}, {x$omega_gamma[2]})",
      "ell_star" = "Gamma({x$ell_star_gamma[1]}, {x$ell_star_gamma[2]})",
      "tau_spat" = "Gamma({x$tau_spat_gamma[1]}, {x$tau_spat_gamma[2]})",
      "delta_tau" = "Exponential({x$delta_tau_exponential})",
      "tau_temp_tau" = "Exponential({x$tau_temp_tau_exponential})",
      "omega_tau" = "Exponential({x$omega_tau_exponential})",
      "ell_star_tau" = "Exponential({x$ell_star_tau_exponential})",
      "tau_spat_tau" = "Exponential({x$tau_spat_tau_exponential})",
      "psi_iota_ell" = "InvGamma({x$psi_iota_ell_inv_gamma[1]},
                                 {x$psi_iota_ell_inv_gamma[2]})",
      "psi_nu_ell" = "InvGamma({x$psi_nu_ell_inv_gamma[1]},
                               {x$psi_nu_ell_inv_gamma[2]})",
      "iota_ell" = "InvGamma({x$iota_ell_inv_gamma[1]},
                             {x$iota_ell_inv_gamma[2]})",
      "nu_ell" = "InvGamma({x$nu_ell_inv_gamma[1]}, {x$nu_ell_inv_gamma[2]})",
      "kappa_ell" = "InvGamma({x$kappa_ell_inv_gamma[1]},
                              {x$kappa_ell_inv_gamma[2]})",
      "kappa_ell (periodic)" = "InvGamma({x$kappa_ell_periodic_inv_gamma[1]},
                                         {x$kappa_ell_periodic_inv_gamma[2]})",
      "kappa_phi" = "Dirichlet({x$kappa_phi_dirichlet[1]}, {x$kappa_phi_dirichlet[2]})",
      "epsilon_ell" = "InvGamma({x$epsilon_ell_inv_gamma[1]},
                              {x$epsilon_ell_inv_gamma[2]})",
      "sigma_bar" = "Exponential({x$sigma_bar_lambda}) or Rayleigh({1/x$sigma_bar_lambda})",
      "sigma_W" = "Exponential({x$sigma_W_exponential})",
      "alpha_O" = "LKJ({x$alpha_O_LKJ})",
      "psi_beta_s_O" = "LKJ({x$psi_beta_s_O_LKJ})",
      "psi_beta_r_O" = "LKJ({x$psi_beta_r_O_LKJ})",
      "beta_s_O" = "LKJ({x$beta_s_O_LKJ})",
      "beta_r_O" = "LKJ({x$beta_r_O_LKJ})",
      "gamma_s_O" = "LKJ({x$gamma_s_O_LKJ})",
      "gamma_r_O" = "LKJ({x$gamma_r_O_LKJ})",
      "psi_iota_O" = "LKJ({x$psi_iota_O_LKJ})",
      "psi_nu_O" = "LKJ({x$psi_nu_O_LKJ})",
      "iota_O" = "LKJ({x$iota_O_LKJ})",
      "nu_O" = "LKJ({x$nu_O_LKJ})",
      "kappa_O" = "LKJ({x$kappa_O_LKJ})",
      "epsilon_O" = "LKJ({x$epsilon_O_LKJ})"
    )
  )
}

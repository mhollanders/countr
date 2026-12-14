# make_predict_fixture <- function(draws = 1L, kernel = 0L) {
#   regions <- c("north", "south")
#   species <- c("species a", "species b")
#   values <- list(
#     alpha = array(rep(seq_len(8), each = draws), c(draws, 2, 2, 2)),
#     psi_beta = array(rep(1:4, each = draws), c(draws, 2, 1, 2)),
#     beta = array(rep(5:8, each = draws), c(draws, 2, 1, 2)),
#     psi_beta_cat = array(rep(1:8, each = draws), c(draws, 2, 1, 2, 2)),
#     beta_cat = array(rep(9:16, each = draws), c(draws, 2, 1, 2, 2)),
#     psi_beta_ord_realised = array(
#       rep(1:12, each = draws),
#       c(draws, 2, 1, 3, 2)
#     ),
#     beta_ord_realised = array(rep(13:24, each = draws), c(draws, 2, 1, 3, 2))
#   )
#   if (kernel) {
#     values$psi_iota <- array(
#       rep(c(-1, 1, -2, 2, -3, 3, -4, 4), each = draws),
#       c(draws, 4, 2)
#     )
#     values$iota <- values$psi_iota
#     values$psi_iota_ell <- array(rep(2, draws), c(draws, 1))
#     values$iota_ell <- array(rep(2, draws), c(draws, 1))
#   }
#   fit <- do.call(
#     posterior::draws_rvars,
#     lapply(values, function(x) posterior::rvar(x, nchains = 1L))
#   )
#   class(fit) <- c("countr_fit", class(fit))
#   matrix_named <- function(x, name) {
#     structure(matrix(x, 4, 1), dimnames = list(NULL, name))
#   }
#   stan_data <- list(
#     R = 2L,
#     P = c(1L, 1L, 0L),
#     P_cat = c(1L, 1L, 0L),
#     P_ord = c(1L, 1L, 0L),
#     random = c(as.integer(kernel > 0), 0L, as.integer(kernel > 0), 0L, 0L),
#     kernel = c(kernel, 0L, kernel, 0L, 0L),
#     region = c(1L, 1L, 2L, 2L),
#     XY = cbind(c(0, 1, 10, 11), 0),
#     X1 = matrix_named(1:4, "occ_cont"),
#     X2 = matrix_named(1:4, "det_cont"),
#     X_cat1 = matrix_named(c(1L, 2L, 1L, 2L), "occ_cat"),
#     X_cat2 = matrix_named(c(1L, 2L, 1L, 2L), "det_cat"),
#     X_ord1 = matrix_named(c(1L, 2L, 3L, 1L), "occ_ord"),
#     X_ord2 = matrix_named(c(1L, 2L, 3L, 1L), "det_ord")
#   )
#   countr_data <- structure(
#     stan_data,
#     class = "countr_data",
#     regions = regions,
#     species = species,
#     scaling = list(
#       X1 = list(occ_cont = list(10, 2)),
#       X2 = list(det_cont = list(20, 5))
#     ),
#     levels = list(
#       X1 = list(
#         cat = list(occ_cat = c("a", "b")),
#         ord = list(occ_ord = c("low", "mid", "high"))
#       ),
#       X2 = list(
#         cat = list(det_cat = c("x", "y")),
#         ord = list(det_ord = c("one", "two", "three"))
#       )
#     ),
#     utm_crs = "+proj=utm +zone=31 +north +datum=WGS84 +units=km",
#     survey_length = 1
#   )
#   attr(fit, "stan_data") <- stan_data
#   attr(fit, "countr_data") <- countr_data
#   list(fit = fit, values = values)
# }

# predict_sites <- function() {
#   tibble::tibble(
#     longitude = c(4, 5),
#     latitude = c(50, 51),
#     region = c("south", "north"),
#     occ_cont = c(12, 14),
#     det_cont = c(25, 30),
#     occ_cat = factor(c("b", "a"), levels = c("a", "b")),
#     det_cat = factor(c("x", "y"), levels = c("x", "y")),
#     occ_ord = ordered(c("high", "mid"), levels = c("low", "mid", "high")),
#     det_ord = ordered(c("two", "three"), levels = c("one", "two", "three"))
#   )
# }

# test_that("site prediction supports all predictor types and preserves order", {
#   fixture <- make_predict_fixture()
#   p <- predict(
#     fixture$fit,
#     predict_sites(),
#     submodel = "detection",
#     uncertainty = "none"
#   )
#   expect_s3_class(p, "ggplot")
#   expect_identical(p$data, attr(p, "plot_data"))
#   expect_equal(as.character(p$data$region), rep(c("south", "north"), each = 2))
#   expect_true(all(
#     c(
#       "psi_betaX",
#       "psi_betaX_cat",
#       "psi_betaX_ord",
#       "betaX",
#       "betaX_cat",
#       "betaX_ord"
#     ) %in%
#       names(p$data)
#   ))
#   expect_equal(
#     names(p$data)[match("alpha", names(p$data)):match("log_mu", names(p$data))],
#     c("alpha", "betaX", "betaX_cat", "betaX_ord", "log_mu")
#   )
#   expect_equal(
#     intersect(c("psi", "mu", "pred", "plot_pred"), names(p$data)),
#     character()
#   )
#   expected <- inv_logit(p$data$logit_psi) * exp(p$data$log_mu)
#   expected <- median(expected)
#   expect_equal(
#     ggplot2::layer_data(p, 1)$colour,
#     p$scales$get_scales("colour")$map(expected)
#   )
# })

# test_that("prediction validates omitted and invalid predictors", {
#   fixture <- make_predict_fixture()
#   sites <- dplyr::select(predict_sites(), -occ_cat)
#   expect_warning(predict(fixture$fit, sites, uncertainty = "none"), "absent")
#   bad <- predict_sites()
#   bad$occ_ord <- factor(bad$occ_ord)
#   expect_error(
#     predict(fixture$fit, bad, uncertainty = "none"),
#     "ordered factor"
#   )
#   bad <- predict_sites()
#   bad$region[1] <- "elsewhere"
#   expect_error(
#     predict(fixture$fit, bad, uncertainty = "none"),
#     "Unknown region"
#   )
#   expect_error(
#     predict(fixture$fit, predict_sites(), ndraws = 0L),
#     "positive integer"
#   )
# })

# test_that("all Stan GP kernels and constrained moments are supported", {
#   X <- cbind(c(0, 1, 3), 0)
#   Xnew <- cbind(c(0.5, 2), 0)
#   for (kernel in 1:3) {
#     covariance <- gp_constrained_covariance(X, Xnew, ell = 2, kernel = kernel)
#     expect_equal(drop(colSums(covariance$fitted)), rep(0, 3), tolerance = 1e-10)
#     expect_equal(drop(colSums(covariance$cross)), rep(0, 2), tolerance = 1e-10)
#     expect_true(all(is.finite(gp_condition(c(-1, 0, 1), X, Xnew, 2, kernel))))
#   }
#   expect_equal(gp_condition(0, X[1, , drop = FALSE], Xnew, 2, 1), c(0, 0))
# })

# test_that("uncertainty modes are deterministic or reproducible as specified", {
#   fixture <- make_predict_fixture(draws = 3L, kernel = 1L)
#   sites <- predict_sites()
#   none1 <- predict(fixture$fit, sites, uncertainty = "none", seed = 1)$data
#   none2 <- predict(fixture$fit, sites, uncertainty = "none", seed = 2)$data
#   expect_equal(none1$logit_psi, none2$logit_psi)
#   pred1 <- predict(
#     fixture$fit,
#     sites,
#     uncertainty = "predictors",
#     ndraws = 2L,
#     seed = 91
#   )$data
#   pred2 <- predict(
#     fixture$fit,
#     sites,
#     uncertainty = "predictors",
#     ndraws = 2L,
#     seed = 91
#   )$data
#   expect_equal(
#     posterior::draws_of(pred1$logit_psi),
#     posterior::draws_of(pred2$logit_psi)
#   )
#   expect_equal(posterior::ndraws(pred1$logit_psi), 2L)
# })

# test_that("palette and region-species facets are applied", {
#   fixture <- make_predict_fixture()
#   p <- predict(
#     fixture$fit,
#     predict_sites(),
#     uncertainty = "none",
#     palette = "Blues"
#   )
#   expect_s3_class(p$facet, "FacetGrid")
#   expect_identical(p$facet$params$free$x, TRUE)
#   expect_identical(p$facet$params$free$y, TRUE)
#   expect_equal(
#     p$scales$scales[[1]]$palette(c(0, 1)),
#     RColorBrewer::brewer.pal(7, "Blues")[c(1, 7)]
#   )
#   expect_match(p$labels$colour, "Occupancy-marginalized")
# })

# test_that("fixed overlay size replaces the default size mapping", {
#   fixture <- make_predict_fixture()
#   expect_no_error(
#     p <- predict(
#       fixture$fit,
#       predict_sites(),
#       uncertainty = "none",
#       plot_sites = TRUE,
#       size = 2
#     )
#   )
#   expect_equal(p$layers[[2]]$aes_params$size, 2)
#   expect_false("size" %in% names(p$layers[[2]]$mapping))
# })

# test_that("predictions use square points in geographic coordinates", {
#   fixture <- make_predict_fixture()
#   p <- predict(
#     fixture$fit,
#     predict_sites(),
#     uncertainty = "none"
#   )
#   expect_s3_class(p$layers[[1]]$geom, "GeomPoint")
#   expect_identical(p$layers[[1]]$aes_params$shape, 15)
#   expect_s3_class(p$coordinates, "CoordQuickmap")
#   expect_equal(p$labels$x, "Longitude")
#   expect_equal(p$labels$y, "Latitude")
#   expect_identical(p$data, attr(p, "plot_data"))
#   expect_true(all(c("longitude", "latitude") %in% names(p$data)))
# })

# Directions for the tail, and directions plus s for the body ------------------------
#
# fit_angles() sets up one of three ways to simulate new directions (tail) or new
# (direction, s) pairs (body); sample_angles() draws from it.

#' Set up a model for directions (tail) or directions plus s (body)
#'
#' W: unit vectors, one per row. s: scaled radius R / u for the body, NULL for the tail.
#' method: "smoothed" (resample and nudge), "resampling" or "GAN".
#' kappa, h: nudge sizes for smoothed resampling (vMF concentration on the directions,
#' normal sd on s). NULL (the default) chooses them from the data by leave-one-out
#' cross-validation (cv_nudge_sizes()); a number fixes them.
#' gan.steps: total GAN training steps; epochs are worked out from the data size, so
#' smaller data sets get more epochs. Other GAN settings can be passed through `...`
#' (latent.dim, n.hidden, n.units, lr, ema.decay).
#' @noRd
fit_angles <- function(W, s = NULL, method = c("smoothed", "resampling", "GAN"),
                       kappa = NULL, h = NULL,
                       gan.steps = if (is.null(s)) 3e4 else 7.5e4, batch.size = 256,
                       verbose = FALSE, ...) {
  method <- match.arg(method)
  W <- as.matrix(W)
  fit <- list(method = method, W = W, s = s, with.s = !is.null(s))

  if (method == "smoothed") {
    sizes <- if (is.null(kappa) || (fit$with.s && is.null(h))) cv_nudge_sizes(W, s) else list()
    fit$kappa <- if (is.null(kappa)) sizes$kappa else kappa
    if (fit$with.s) fit$h <- if (is.null(h)) sizes$h else h
    if (verbose) cat("    nudge sizes: kappa =", signif(fit$kappa, 3),
                     if (fit$with.s) paste("| h =", signif(fit$h, 3)), "\n")
  }

  if (method == "GAN") {
    data <- if (fit$with.s) cbind(W, s) else W
    n.epochs <- ceiling(gan.steps / ceiling(nrow(data) / batch.size))
    if (verbose) cat("GAN (", ifelse(fit$with.s, "body", "tail"), "):", n.epochs, "epochs\n")
    fit$generator <- train_gan(data, with.s = fit$with.s, n.epochs = n.epochs, batch.size = batch.size,
                               report.every = if (verbose) max(1, n.epochs %/% 10) else 0, ...)
  }

  fit
}

#' Draw n new directions (tail) or n rows of directions plus s (body)
#'
#' fit: from fit_angles(). Returns a matrix: columns w1, ..., wd, plus s for the body.
#' @noRd
sample_angles <- function(fit, n) {
  if (fit$method == "GAN") return(gan_sample(fit$generator, n))

  idx <- sample(nrow(fit$W), n, replace = TRUE)
  W <- fit$W[idx, , drop = FALSE]
  s <- if (fit$with.s) fit$s[idx] else NULL

  if (fit$method == "smoothed") {
    W <- rvmf_jitter(W, fit$kappa)
    if (fit$with.s) s <- jitter_s(s, fit$h)
  }

  if (fit$with.s) cbind(W, s = s) else W
}

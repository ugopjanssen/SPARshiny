# Fitting the whole model and simulating from it ----------------------------------------

#' GPD quantiles for many points at once (internal helper)
#'
#' u: threshold, nu: reparametrised scale (sigma = nu / (1 + xi)), xi: shape, all vectors.
#' Same numbers as evd::qgpd row by row, but vectorised over the shape too.
#' @noRd
qgpd_vec <- function(p, u, nu, xi) {
  sigma <- nu / (1 + xi)
  ifelse(abs(xi) < 1e-8,
         u - sigma * log(1 - p),
         u + sigma / xi * ((1 - p)^(-xi) - 1))
}

#' Fit a deep SPAR model
#'
#' Fits the threshold u(w), the GPD for the exceedances, and a model for the tail
#' directions and for the body, in that order.
#'
#' @param X Matrix or data frame: one row per time step, one column per variable,
#'   already centred and on comparable scales.
#' @param tau Threshold quantile level: about (1 - tau) of points are treated as extreme.
#' @param n_y Observations per year (52 for weekly data), used for the hold-out blocks and
#'   return periods.
#' @param holdout Which rows to hold out for checking the fit (rows must be in time order):
#'   "block" (10 percent of years in a row, at a random start), "last" (the last
#'   10 percent), "random" (10 percent of rows at random, scattered), "years" (10 percent
#'   of years at random) or "none" (fit on everything).
#' @param holdout.frac Share of the data to hold out.
#' @param tail.method,body.method How to simulate new tail directions and body points:
#'   "smoothed" (resample and nudge), "resampling" or "GAN".
#' @param nn.nunits Neurons in each hidden layer of the threshold and GPD networks.
#' @param gan.args Optional list of GAN settings passed to the GAN fits
#'   (e.g. list(gan.steps = 5e4, n.units = 32)).
#' @param smooth.args Optional list to fix the nudge sizes of smoothed resampling instead
#'   of choosing them by cross-validation: tail.kappa, body.kappa and body.h
#'   (e.g. list(tail.kappa = 500)). Anything left out is chosen from the data.
#' @param verbose Print progress?
#' @param progress Optional function(step, message), called at the start of each of the
#'   4 steps (used by the app's progress bar).
#' @return An object of class "spar_fit".
#' @export
fit_spar <- function(X, tau = 0.8, n_y = 52,
                     holdout = c("block", "last", "random", "years", "none"), holdout.frac = 0.1,
                     tail.method = c("smoothed", "resampling", "GAN"),
                     body.method = c("smoothed", "resampling", "GAN"),
                     nn.nunits = c(16, 16, 16), gan.args = list(), smooth.args = list(), verbose = TRUE,
                     progress = NULL) {

  tail.method <- match.arg(tail.method)
  body.method <- match.arg(body.method)
  holdout <- match.arg(holdout)

  dat <- prepare_data(X)

  # Hold out some years for checking the fit; the model only sees the rest
  test <- if (holdout == "random") {                       # scattered rows, chosen at random
    sort(sample(nrow(dat$X), round(holdout.frac * nrow(dat$X))))
  } else {
    holdout_split(nrow(dat$X), n_y = n_y, type = holdout, frac = holdout.frac)
  }
  X.test <- if (length(test) > 0) dat$X[test, , drop = FALSE] else NULL
  if (length(test) > 0) dat <- prepare_data(dat$X[-test, , drop = FALSE])
  if (verbose && length(test) > 0) cat("Held out", length(test), "rows (", holdout, ") for checking\n")

  if (!is.null(progress)) progress(1, "Fitting the threshold")
  if (verbose) cat("1/4 Fitting the threshold...\n")
  threshold <- fit_threshold(dat$R, dat$W, tau = tau, nn.nunits = nn.nunits)
  u <- as.vector(nn_predict(threshold, dat$W))
  if (verbose) cat("    share of points above the threshold:", round(mean(dat$R > u), 3),
                   "(target", 1 - tau, ")\n")

  if (!is.null(progress)) progress(2, "Fitting the GPD")
  if (verbose) cat("2/4 Fitting the GPD...\n")
  gpd <- fit_gpd(dat$R, dat$W, u, nn.nunits = nn.nunits)

  tail <- which(dat$R > u)
  body <- which(dat$R <= u)

  if (!is.null(progress)) progress(3, paste("Tail directions:", tail.method))
  if (verbose) cat("3/4 Tail directions:", tail.method, "\n")
  tail.fit <- do.call(fit_angles, c(list(W = dat$W[tail, , drop = FALSE], method = tail.method,
                                         kappa = smooth.args$tail.kappa, verbose = verbose), gan.args))

  if (!is.null(progress)) progress(4, paste("Body:", body.method))
  if (verbose) cat("4/4 Body:", body.method, "\n")
  body.fit <- do.call(fit_angles, c(list(W = dat$W[body, , drop = FALSE], s = dat$R[body] / u[body],
                                         method = body.method, kappa = smooth.args$body.kappa,
                                         h = smooth.args$body.h, verbose = verbose),
                                    gan.args))

  fit <- list(X = dat$X, X.test = X.test, R = dat$R, W = dat$W, u = u,
              threshold = threshold, gpd = gpd, tail = tail.fit, body = body.fit,
              settings = list(tau = tau, tau.hat = mean(dat$R <= u), n_y = n_y, holdout = holdout,
                              tail.method = tail.method,
                              body.method = body.method, nn.nunits = nn.nunits))
  class(fit) <- "spar_fit"
  if (verbose) cat("Done.\n")
  fit
}

#' Simulate new data from a fitted deep SPAR model
#'
#' @param fit A "spar_fit" object from fit_spar().
#' @param n Number of points to simulate. A share (1 - tau.hat) of them are tail points,
#'   where tau.hat is the share of the fitting data below the fitted threshold (the
#'   empirical counterpart of tau, since the threshold is never estimated exactly).
#' @return A matrix with one row per simulated point and the same columns as the data.
#'   attr(, "tail") is TRUE for tail points and FALSE for body points.
#' @export
simulate_spar <- function(fit, n = 1e6) {
  tau.hat <- if (is.null(fit$settings$tau.hat)) mean(fit$R <= fit$u) else fit$settings$tau.hat
  n.tail <- round(n * (1 - tau.hat))
  n.body <- n - n.tail
  d <- ncol(fit$W)

  # Body: draw (W, s), then x = s * u(W) * W
  b <- sample_angles(fit$body, n.body)
  W.b <- b[, 1:d, drop = FALSE]
  X.body <- b[, d + 1] * as.vector(nn_predict(fit$threshold, W.b)) * W.b

  # Tail: draw W, then R from the fitted GPD at each W
  W.t <- sample_angles(fit$tail, n.tail)
  u.t <- as.vector(nn_predict(fit$threshold, W.t))
  pars <- nn_predict(fit$gpd, W.t)
  R.t <- qgpd_vec(stats::runif(n.tail), u.t, pars[, 1], pars[, 2])
  X.tail <- R.t * W.t

  X.sim <- rbind(X.body, X.tail)
  colnames(X.sim) <- colnames(fit$X)
  rownames(X.sim) <- NULL
  attr(X.sim, "tail") <- rep(c(FALSE, TRUE), c(n.body, n.tail))
  X.sim
}

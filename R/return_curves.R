# Return curves ------------------------------------------------------------------------------
#
# The p-probability return curve of a pair (X, Y) is the set of points (x, y) with
#   Pr(X > x, Y > y) = p        (upper tail; Pr(X < x, Y < y) = p for the lower tail)
# (Murphy-Barltrop et al., 2023; R package ReturnCurves). Estimated empirically from a large
# simulation of the fitted model, adapted from Callum Murphy-Barltrop's rainfall_return_curves.R:
#   1. For each angle theta in [0, pi/2] (a grid containing pi/4), measured from the
#      componentwise minima (x0, y0), find the radius r with
#        Pr(X > x0 + r cos(theta), Y > y0 + r sin(theta)) = p.
#      Both inequalities hold exactly when r < M = min((X - x0) / cos(theta), (Y - y0) / sin(theta)),
#      so r is the empirical (1 - p) quantile of M (between the k-th and (k+1)-th largest, k = n p).
#   2. Make the curve valid, as in ReturnCurves::rc_exp: the end points are the marginal (1 - p)
#      quantiles, every point is capped at x <= x_p, y <= y_p, and from theta = pi/4 outwards
#      x must not decrease and y must not increase as theta decreases.
# The lower tail is the same calculation on (-X, -Y), mapped back.

#' Midway between the k-th and (k+1)-th largest values of v, k = round(n p), for several p (internal)
#' @noRd
rc_upper_quantile <- function(v, ps) {
  n <- length(v)
  k <- round(n * ps)
  if (any(k < 1)) stop("Too few simulated points for this return period: simulate more points")
  pos <- sort(unique(c(n - k + 1, n - k)))
  s <- sort(v, partial = pos)                     # only the positions we need are sorted: fast
  (s[n - k + 1] + s[n - k]) / 2
}

#' Make a return curve valid, as in ReturnCurves::rc_exp (angles ordered from 0 to pi/2) (internal)
#' @noRd
rc_make_valid <- function(x, y, xp, yp, x0, y0) {
  n <- length(x)
  mid <- (n + 1) / 2
  x <- pmin(pmax(x, x0), xp)
  y <- pmin(pmax(y, y0), yp)
  x[1] <- xp; y[1] <- y0                          # theta = 0
  x[n] <- x0; y[n] <- yp                          # theta = pi/2
  for (k in (mid - 1):1) { x[k] <- max(x[k], x[k + 1]); y[k] <- min(y[k], y[k + 1]) }
  for (k in (mid + 1):n) { x[k] <- min(x[k], x[k - 1]); y[k] <- max(y[k], y[k - 1]) }
  cbind(x = x, y = y)
}

#' Return curves for one pair of variables
#'
#' @param X A matrix with (at least) the two columns in pair, e.g. a simulation from the fitted
#'   model in original units, or the data.
#' @param pair Two column names (or numbers).
#' @param periods Return periods in years.
#' @param n_y Observations per year, so p = 1 / (n_y * period) per time step.
#' @param upper TRUE for Pr(X > x, Y > y) = p, FALSE for Pr(X < x, Y < y) = p.
#' @param n_theta Number of angles (even, so pi/4 is included).
#' @return A list with one two-column matrix (x, y) per return period, named "T1", "T10", ...
#' @export
return_curves <- function(X, pair = c(1, 2), periods = c(1, 10, 100), n_y = 52, upper = TRUE,
                          n_theta = 200) {
  stopifnot(n_theta %% 2 == 0)
  sgn <- if (upper) 1 else -1                     # lower tail: work with -X, -Y and map back
  xv <- sgn * X[, pair[1]]
  yv <- sgn * X[, pair[2]]
  ps <- 1 / (n_y * periods)
  theta <- seq(0, pi / 2, length.out = n_theta + 1)
  x0 <- min(xv); y0 <- min(yv)
  dx <- xv - x0; dy <- yv - y0
  r <- matrix(NA, length(theta), length(ps))
  for (t in 2:(length(theta) - 1)) {
    M <- pmin(dx / cos(theta[t]), dy / sin(theta[t]))
    r[t, ] <- rc_upper_quantile(M, ps)
  }
  xp <- x0 + rc_upper_quantile(dx, ps)
  yp <- y0 + rc_upper_quantile(dy, ps)
  curves <- lapply(seq_along(ps), function(i) {
    cv <- rc_make_valid(x0 + r[, i] * cos(theta), y0 + r[, i] * sin(theta), xp[i], yp[i], x0, y0)
    sgn * cv
  })
  names(curves) <- paste0("T", periods)
  curves
}

#' Plot return curves from the model over the data, for one pair of variables
#'
#' @param X.obs The data (original units).
#' @param X.sim A large simulation from the fitted model (original units).
#' @param pair Two column names.
#' @param periods Return periods in years for the model curves.
#' @param n_y Observations per year.
#' @param upper Upper or lower tail.
#' @param file NULL to draw on screen, or a PNG file name.
#' @param log.axes Log scale on both axes? Only used when the data and the curves are all
#'   above 0 (e.g. raw rainfall).
#' @export
plot_return_curves <- function(X.obs, X.sim, pair, periods = c(1, 10, 100), n_y = 52,
                               upper = TRUE, file = NULL, log.axes = FALSE) {
  lg <- if (log.axes && all(X.obs[, pair] > 0)) "xy" else ""      # log axes only for data above 0
  if (lg == "xy") {
    # On log axes, find the curves on the log scale and map them back: same curves (Pr(X > x, Y > y)
    # does not change under log), but the points are spread evenly on the plot. Simulated values far
    # below the data (e.g. 1e-300) are raised to a tenth of the data's minimum first.
    lo <- apply(X.obs[, pair], 2, min) / 10
    S <- log(sweep(X.sim[, pair], 2, lo, pmax))
    model <- lapply(return_curves(S, 1:2, periods, n_y, upper), exp)
    data1 <- exp(return_curves(log(X.obs[, pair]), 1:2, 1, n_y, upper)[[1]])
  } else {
    model <- return_curves(X.sim, pair, periods, n_y, upper)
    data1 <- return_curves(X.obs, pair, 1, n_y, upper)[[1]]        # check: the data's own 1-year curve
  }
  cols <- c("#007AFF", "#34C759", "#FF9500", "#AF52DE")[seq_along(periods)]

  open_png(file, 2600, 2400)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  old.par <- par(mar = c(5, 5.5, 3.5, 1), mgp = c(4, 0.6, 0))   # room for long axis numbers
  if (is.null(file)) on.exit(par(old.par), add = TRUE)
  xo <- X.obs[, pair[1]]
  yo <- X.obs[, pair[2]]
  if (upper) {                                    # whole data range, plus the curves
    xlim <- range(xo, unlist(lapply(model, function(m) m[, 1])))
    ylim <- range(yo, unlist(lapply(model, function(m) m[, 2])))
  } else {                                        # lower tail: zoom on the corner where the curves bend
    m1 <- model[[which.min(periods)]]             # the shortest return period, closest to the data
    xp1 <- m1[1, 1]                               # its marginal levels: the curve's two end points
    yp1 <- m1[nrow(m1), 2]
    xlo <- min(xo, sapply(model, function(m) min(m[, 1])))
    ylo <- min(yo, sapply(model, function(m) min(m[, 2])))
    xlim <- c(xlo, xp1 + 1.5 * (xp1 - xlo))
    ylim <- c(ylo, yp1 + 1.5 * (yp1 - ylo))
  }
  if (lg == "xy") {
    xlim[1] <- max(xlim[1], min(xo) / 2)
    ylim[1] <- max(ylim[1], min(yo) / 2)
    if (!upper) {                                 # lower tail on log axes: zoom by factors, not distances
      xlim[2] <- exp(log(xp1) + 1.5 * (log(xp1) - log(xlim[1])))
      ylim[2] <- exp(log(yp1) + 1.5 * (log(yp1) - log(ylim[1])))
    }
  }
  plot(xo, yo, pch = 16, cex = 0.4, col = col_obs(0.5), xlim = xlim, ylim = ylim,
       xlab = pair[1], ylab = pair[2], log = lg,
       main = paste(pair[1], "and", pair[2], if (upper) "(upper tail)" else "(lower tail)"),
       cex.lab = 1.2, cex.main = 1.2)
  suppressWarnings({                                # on log axes, points at or below 0 are left out
    for (i in seq_along(model)) lines(model[[i]], col = cols[i], lwd = 3)
    lines(data1, col = "#1C1C1E", lwd = 2, lty = 2)
  })
  legend("topright", c(paste("Model, 1 in", periods, ifelse(periods == 1, "year", "years")),
                       "Data, 1 in 1 year"),
         col = c(cols, "#1C1C1E"), lwd = c(rep(3, length(periods)), 2), lty = c(rep(1, length(periods)), 2),
         bg = "white", box.col = NA)
  invisible(model)
}

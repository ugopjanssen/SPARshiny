# Diagnostic plots ---------------------------------------------------------------------
#
# Each function takes observed data and generated (or simulated) data, so the same plot
# works for training or test data, and for any simulation method.
# file = NULL draws on screen (RStudio, Shiny); file = "name.png" saves a PNG instead.
# labels: names for the two data sets, used in titles (e.g. c("Test", "GAN")).

#' Open a PNG if a file name is given (internal helper)
#' @noRd
open_png <- function(file, width, height) {
  if (!is.null(file)) png(filename = file, width = width, height = height, res = 400)
}

#' Colours used in every plot: grey for the data, blue for the model, red for y = x
#' @noRd
col_obs <- function(alpha = 1) grDevices::adjustcolor("#8E8E93", alpha)
col_sim <- function(alpha = 1) grDevices::adjustcolor("#007AFF", alpha)
col_line <- "#FF3B30"

#' Variable names for plot labels: the column names, or V1, V2, ... if there are none
#' @noRd
var_names <- function(X) {
  nm <- colnames(X)
  if (is.null(nm)) paste0("V", seq_len(ncol(X))) else nm
}

#' Body matrix, mirror version
#'
#' Diagonal: QQ plot of each X_i (generated against observed). Upper: observed points.
#' Lower: generated points, same axes as the upper partner (or mirrored if same.axes = FALSE).
#' @noRd
plot_body_mirror <- function(X.obs, X.gen, file = NULL, n.plot = 3000,
                             labels = c("Observed", "Generated"), same.axes = TRUE) {
  d <- ncol(X.obs)
  nm <- var_names(X.obs)
  n.plot <- min(n.plot, nrow(X.obs), nrow(X.gen))
  obs.plot <- X.obs[sample(nrow(X.obs), n.plot), ]
  gen.plot <- X.gen[sample(nrow(X.gen), n.plot), ]
  var.lims <- lapply(1:d, function(k) range(obs.plot[, k], gen.plot[, k]))

  open_png(file, 5000, 5000)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  layout(matrix(1:(d * d), nrow = d, ncol = d))
  old.par <- par(mar = c(4, 4.5, 2, 1), oma = c(1, 1, 4, 1))
  if (is.null(file)) on.exit({ par(old.par); layout(1) }, add = TRUE)

  for (j in 1:d) {        # column
    for (i in 1:d) {      # row
      if (i == j) {
        ps <- (1:999) / 1000
        gen.quants <- quantile(X.gen[, i], ps)
        obs.quants <- quantile(X.obs[, i], ps)
        plot(gen.quants, obs.quants, pch = 16, col = "black", cex = 0.8,
             xlim = range(gen.quants, obs.quants), ylim = range(gen.quants, obs.quants),
             xlab = ifelse(i == 1, labels[2], ""), ylab = ifelse(i == 1, labels[1], ""),
             main = nm[i], cex.lab = 1.3)
        abline(a = 0, b = 1, lwd = 3, col = col_line)
        points(gen.quants, obs.quants, pch = 16, col = "black", cex = 0.8)
      } else {
        if (j > i) {
          pts <- obs.plot
          col.pts <- col_obs(0.5)
          a <- j
          b <- i
        } else {
          pts <- gen.plot
          col.pts <- col_sim(0.4)
          a <- if (same.axes) i else j
          b <- if (same.axes) j else i
        }
        plot(pts[, a], pts[, b], pch = 16, cex = 0.4, col = col.pts,
             xlim = var.lims[[a]], ylim = var.lims[[b]],
             xlab = nm[a], ylab = nm[b], cex.lab = 1.3)
      }
    }
  }

  mtext(paste0("Top right: ", labels[1], " (grey)     Bottom left: ", labels[2], " (blue)"),
        side = 3, outer = TRUE, line = 1, cex = 1.1)
  invisible(NULL)
}

#' Angular components against s: top row observed, bottom row generated
#' @noRd
plot_body_ws <- function(W.obs, s.obs, W.gen, s.gen, file = NULL, n.plot = 3000,
                         labels = c("Observed", "Generated")) {
  d <- ncol(W.obs)
  n.plot <- min(n.plot, nrow(W.obs), nrow(W.gen))
  i.obs <- sample(nrow(W.obs), n.plot)
  i.gen <- sample(nrow(W.gen), n.plot)

  open_png(file, 1500 * (d - 1), 3000)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  old.par <- par(mfrow = c(2, d - 1), mar = c(4, 4.5, 2, 1), oma = c(1, 1, 3, 1))
  if (is.null(file)) on.exit(par(old.par), add = TRUE)

  for (row in 1:2) {
    for (i in 2:d) {
      if (row == 1) {
        w <- W.obs[i.obs, i]
        s <- s.obs[i.obs]
        col.pts <- col_obs(0.5)
      } else {
        w <- W.gen[i.gen, i]
        s <- s.gen[i.gen]
        col.pts <- col_sim(0.4)
      }
      plot(w, s, pch = 16, cex = 0.4, col = col.pts, xlim = c(-1, 1), ylim = c(0, 1),
           xlab = bquote(w[.(i)]), ylab = "s", main = labels[row], cex.lab = 1.3)
    }
  }

  mtext(paste0("Direction against s: ", labels[1], " (top), ", labels[2], " (bottom)"),
        side = 3, outer = TRUE, line = 1, cex = 1.1)
  invisible(NULL)
}

#' GPD QQ plot on the exponential scale, with 95% bounds
#'
#' R, W: radii and unit vectors of the data to check; u: the fitted threshold at each W;
#' GPD.model: the fitted GPD network. For an out-of-sample check, pass test data with the
#' threshold and GPD fitted on the training data.
#' @noRd
plot_gpd_qq <- function(R, W, u, GPD.model, file = NULL, main = "GPD QQ plot") {
  R <- as.vector(R)
  u <- as.vector(u)
  exc <- which(R > u)

  pred.GPD.exc <- nn_predict(GPD.model, W[exc, , drop = FALSE])
  obs.quants <- qexp(apply(cbind(u[exc], pred.GPD.exc[, 1:2], R[exc]), 1,
                           function(x) pgpd(x[4], loc = x[1], scale = x[2] / (1 + x[3]), x[3])))

  # Exceedances beyond the fitted upper end point (negative shape) are left out but counted
  n.beyond <- sum(!is.finite(obs.quants))
  obs.quants <- obs.quants[is.finite(obs.quants)]
  if (n.beyond > 0) main <- paste0(main, "\n(", n.beyond, " exceedances beyond the fitted upper end point)")

  n_p <- length(obs.quants)
  ps <- (1:n_p) / (n_p + 1)
  theor.quants <- qexp(ps)
  lower.bound <- qexp(qbeta(0.025, 1:n_p, rev(1:n_p)))
  upper.bound <- qexp(qbeta(0.975, 1:n_p, rev(1:n_p)))

  open_png(file, 2500, 2500)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  old.par <- par(mgp = c(2.8, 0.7, 0))
  if (is.null(file)) on.exit(par(old.par), add = TRUE)

  lims <- range(obs.quants, theor.quants, lower.bound, upper.bound)
  plot(theor.quants, sort(obs.quants), pch = 16, col = col_obs(), cex.lab = 1.6, cex.axis = 1.3,
       cex.main = 1.8, xlim = lims, ylim = lims, ylab = "SPAR", xlab = "Theoretical", main = main)
  polygon(c(rev(lower.bound), upper.bound), c(rev(sort(obs.quants)), sort(obs.quants)),
          col = "#E5E5EA", border = NA)
  abline(a = 0, b = 1, lwd = 3, col = col_line)
  points(theor.quants, sort(obs.quants), pch = 16, col = "#1C1C1E", cex = 1.1)
  invisible(NULL)
}

#' Tail matrix
#'
#' Diagonal: QQ plot of each X_i. Upper: scatterplot, simulated (green) with observed
#' (grey) on top. Lower: chi(q) for each pair. X.obs, X.sim: tail points (R > u).
#' @noRd
plot_tail_matrix <- function(X.obs, X.sim, file = NULL, labels = c("Observed", "Simulated"),
                             u_vec = seq(0.8, 0.99, by = 0.01)) {
  p <- ncol(X.obs)
  nm <- var_names(X.obs)

  open_png(file, 5000, 5000)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  layout(matrix(1:(p * p), nrow = p, ncol = p))
  old.par <- par(mar = c(4, 4.5, 2, 1), oma = c(1, 1, 4, 1))
  if (is.null(file)) on.exit({ par(old.par); layout(1) }, add = TRUE)

  for (j in 1:p) {        # column
    for (i in 1:p) {      # row
      if (i == j) {
        m <- min(nrow(X.sim), nrow(X.obs))
        ps <- (1:m) / (m + 1)
        sim.quants <- quantile(X.sim[, i], ps)
        obs.quants <- quantile(X.obs[, i], ps)
        plot(sim.quants, obs.quants, pch = 16, col = col_obs(), cex.lab = 1.3, cex.main = 1.3,
             xlim = range(obs.quants, sim.quants), ylim = range(obs.quants, sim.quants),
             xlab = ifelse(i == 1, labels[2], ""), ylab = ifelse(i == 1, labels[1], ""),
             main = nm[i])
        abline(a = 0, b = 1, lwd = 3, col = col_line)
        points(sim.quants, obs.quants, pch = 16, col = "black", cex = 1.3)
      } else if (j > i) {
        n.show <- min(nrow(X.obs), nrow(X.sim))
        plot(X.sim[1:n.show, j], X.sim[1:n.show, i], pch = 16, col = col_sim(0.35), cex = 0.7,
             xlab = nm[j], ylab = nm[i], cex.lab = 1.3)
        points(X.obs[, j], X.obs[, i], pch = 16, col = col_obs(0.8), cex = 0.7)
      } else {
        chi.sim <- sapply(u_vec, tail_dep, x = X.sim[, j], y = X.sim[, i])
        chi.obs <- sapply(u_vec, tail_dep, x = X.obs[, j], y = X.obs[, i])
        plot(u_vec, chi.obs, type = "l", lwd = 2, col = col_obs(), ylim = c(0, 1),
             xlab = expression(q), ylab = expression(chi(q)), cex.lab = 1.3)
        lines(u_vec, chi.sim, lwd = 2, col = col_sim())
        abline(h = c(0, 1), lwd = 1, lty = 2)
      }
    }
  }

  mtext(paste0("Tail: ", labels[1], " (grey) and ", labels[2], " (blue)"),
        side = 3, outer = TRUE, line = 1, cex = 1.1)
  invisible(NULL)
}

#' Return levels: observed (points) against one or more simulations (curves)
#'
#' sims: a named list, e.g. list(Resampling = X1, GAN = X2). n_y: observations per year.
#' @noRd
plot_return_levels <- function(X.obs, sims, file = NULL, upper = TRUE, n_y = 52,
                               label.obs = "Observed", cols = c("#007AFF", "#FF9500", "#34C759")) {
  p <- ncol(X.obs)
  nm <- var_names(X.obs)
  n.row <- ceiling(p / 2)
  n.col <- min(p, 2)

  fix_RPs <- exp(seq(log(1), log(1000), length.out = 3000))
  fix_probs <- 1 / (fix_RPs * n_y)
  probs <- if (upper) 1 - fix_probs else fix_probs

  open_png(file, 1400 * n.col, 1400 * n.row)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  old.par <- par(mfrow = c(n.row, n.col), mar = c(5.5, 5.5, 4, 2), mgp = c(4, 0.7, 0))   # room for long axis numbers
  if (is.null(file)) on.exit(par(old.par), add = TRUE)

  for (i in 1:p) {
    emp_probs <- rank(X.obs[, i]) / (nrow(X.obs) + 1)
    if (upper) emp_probs <- 1 - emp_probs
    emp_RPs <- 1 / (n_y * emp_probs)
    emp_RLs <- X.obs[emp_RPs >= 1, i]
    emp_RPs <- emp_RPs[emp_RPs >= 1]

    model_RLs <- lapply(sims, function(X.s) quantile(X.s[, i], probs))

    plot(fix_RPs, model_RLs[[1]], log = "x", type = "n", xaxt = "n",
         ylim = range(emp_RLs, unlist(model_RLs)), xlab = "Return period (years)", ylab = "Return level",
         main = paste(nm[i], ifelse(upper, "(upper tail)", "(lower tail)")), cex.lab = 1.3, cex.main = 1.3)
    for (k in seq_along(sims)) lines(fix_RPs, model_RLs[[k]], lwd = 3, col = cols[k], lty = k)
    points(emp_RPs, emp_RLs, pch = 16, col = "#1C1C1E", cex = 1)
    axis(1, at = c(1, 10, 100, 1000), labels = c(1, 10, 100, 1000))

    if (i == 1) legend(ifelse(upper, "topleft", "topright"), c(label.obs, names(sims)),
                       col = c("black", cols[seq_along(sims)]), pch = c(16, rep(NA, length(sims))),
                       lwd = c(NA, rep(3, length(sims))), lty = c(NA, seq_along(sims)), bty = "n")
  }
  invisible(NULL)
}

#' Threshold, GPD scale and GPD shape across directions
#'
#' With 2 variables: each against the angle of the direction, w = (cos theta, sin theta).
#' With more: histograms over the directions of the fitting data.
#' @noRd
plot_gpd_params <- function(fit, file = NULL) {
  W <- fit$W
  u <- as.vector(fit$u)
  pars <- nn_predict(fit$gpd, W)
  xi <- pars[, 2]
  sigma <- pars[, 1] / (1 + xi)                     # GPD scale from the network's nu
  vals <- list(u, sigma, xi)
  titles <- expression("Threshold " * u(w), "GPD scale " * sigma(w), "GPD shape " * xi(w))

  open_png(file, 4500, 1500)
  if (!is.null(file)) on.exit(dev.off(), add = TRUE)
  old.par <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  if (is.null(file)) on.exit(par(old.par), add = TRUE)

  if (ncol(W) == 2) {
    theta <- atan2(W[, 2], W[, 1])                  # angle of each direction, from -pi to pi
    o <- order(theta)
    for (k in 1:3) {
      plot(theta[o], vals[[k]][o], type = "l", lwd = 3, col = col_sim(), xaxt = "n",
           xlab = expression("Direction angle " * theta), ylab = "", main = titles[k],
           cex.lab = 1.3, cex.main = 1.3)
      axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi), labels = expression(-pi, -pi / 2, 0, pi / 2, pi))
      if (k == 3) abline(h = 0, lty = 2)
    }
  } else {
    for (k in 1:3) {
      hist(vals[[k]], breaks = 50, col = col_sim(), border = "white", main = titles[k],
           xlab = "Estimated value", ylab = "", cex.lab = 1.3, cex.main = 1.3)
      if (k == 3) abline(v = 0, lty = 2)
    }
  }
  invisible(NULL)
}

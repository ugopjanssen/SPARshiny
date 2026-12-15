# SPARshiny against Heffernan-Tawn conditional extremes -------------------------------------
#
# Uses the Heffernan-Tawn code in ht.R (Callum Murphy-Barltrop's). The scatter plots are on
# the original scale of the data: Heffernan-Tawn simulations go back through from_laplace()
# and both models through unpreprocess_spar() if the data were preprocessed. chi(q) only
# depends on ranks, so it is computed on Laplace margins. Replaces the texmex-based
# comparison in compare.R for the app; compare.R is kept for the earlier research scripts.

#' Compare a SPARshiny fit with Heffernan-Tawn conditional extremes
#'
#' Fits one Heffernan-Tawn model per conditioning variable to the data SPARshiny was fitted
#' to, and simulates from both models.
#' @param fit A fit from fit_spar(). If it carries preprocessing settings (fit$pp), the
#'   original-scale simulations are converted back to the original units.
#' @param q Quantile of the conditioning variable above which Heffernan-Tawn is fitted.
#' @param n.sim Points to simulate from each model.
#' @param ht Optional: an earlier ht_fit() on the same data, to skip refitting.
#' @return A list: data, spar and ht (one simulation per conditioning variable) on Laplace
#'   margins, the same three on the original scale in orig, plus fits and q.
#' @export
compare_ht <- function(fit, q = 0.9, n.sim = 1e5, ht = NULL) {
  if (is.null(ht)) ht <- ht_fit(fit$X, q = q)
  if (is.null(ht$margins)) {                                 # an ht_fit() from before margins existed
    ht$margins <- fit_margins(fit$X, q = ht$q)
    names(ht$margins) <- colnames(ht$L)
  }
  sp <- simulate_spar(fit, n.sim)
  colnames(sp) <- colnames(ht$L)
  hs <- ht_simulate(ht, n.sim)
  to_orig <- function(X) if (is.null(fit$pp)) X else unpreprocess_spar(X, fit$pp)
  list(data = ht$L, spar = to_laplace(sp), ht = hs,           # Laplace margins, for chi(q)
       orig = list(data = to_orig(fit$X), spar = to_orig(sp),  # original scale, for the scatter
                   ht = lapply(hs, function(s) to_orig(from_laplace(s, ht$margins)))),
       fits = ht$fits, q = ht$q, ht.fit = ht)
}

#' Heffernan-Tawn parameter estimates as a table: one row per (conditioning, other) pair
#' @param cmp The result of compare_ht().
#' @export
ht_table <- function(cmp) {
  nm <- colnames(cmp$data)
  do.call(rbind, lapply(seq_along(cmp$fits), function(j) {
    est <- cmp$fits[[j]]$HT_parameter_estimates
    data.frame(`Conditioning on` = nm[j], Other = nm[-j], alpha = est[1, ], beta = est[2, ],
               check.names = FALSE)
  }))
}

#' Plots comparing SPARshiny with Heffernan-Tawn, for one pair of variables
#'
#' which = "scatter": three panels on the original scale of the data, as in Callum's
#'   SPAR_vs_cond_extremes_simulation.pdf.
#'   Heffernan-Tawn conditioned on the first variable (only above its threshold), then on the
#'   second, then SPARshiny's full simulation (body and tail). Grey: data above the threshold
#'   (or all data for SPARshiny); dark: data below; red line: the conditioning threshold
#'   (the q quantile of that variable).
#' which = "chi": chi(q) = Pr(Y above its q quantile | X above its q quantile) for the data,
#'   SPARshiny, and each Heffernan-Tawn model. The two Heffernan-Tawn curves should agree,
#'   since chi is the same whichever variable you condition on.
#' @param cmp The result of compare_ht().
#' @param pair Two column names (or numbers).
#' @param which "scatter" or "chi".
#' @param file NULL to draw on screen, or a PNG file name.
#' @param n.plot Points per panel in the scatter.
#' @param log.axes Log scale on both axes of the scatter? Only used when the plotted
#'   values are all above 0 (e.g. raw rainfall); helps when most points sit in a corner.
#' @export
plot_compare_ht <- function(cmp, pair = c(1, 2), which = c("scatter", "chi"), file = NULL,
                            n.plot = 1e4, log.axes = FALSE) {
  which <- match.arg(which)
  nm <- colnames(cmp$data)
  if (is.numeric(pair)) pair <- nm[pair]
  a <- pair[1]
  b <- pair[2]
  D <- cmp$data

  if (which == "scatter") {
    open_png(file, 4500, 1600)
    if (!is.null(file)) on.exit(dev.off(), add = TRUE)
    old.par <- par(mfrow = c(1, 3), mar = c(5.5, 5.5, 3, 1), mgp = c(4, 0.6, 0))   # room for long axis numbers
    if (is.null(file)) on.exit(par(old.par), add = TRUE)

    O <- cmp$orig                                            # everything on the original scale
    D <- O$data
    sp <- O$spar[sample(nrow(O$spar), min(n.plot, nrow(O$spar))), ]
    lg <- if (log.axes && all(D[, pair] > 0)) "xy" else ""         # log axes only for data above 0
    if (lg == "xy") sp <- sp[sp[, a] > 0 & sp[, b] > 0, , drop = FALSE]
    xlim <- range(D[, a], sp[, a])
    ylim <- range(D[, b], sp[, b])

    for (cond in c(a, b)) {                                  # Heffernan-Tawn, conditioned on a, then b
      s <- O$ht[[cond]]
      s <- s[sample(nrow(s), min(n.plot, nrow(s))), ]
      u <- stats::quantile(D[, cond], cmp$q, names = FALSE, type = 6)
      above <- D[, cond] > u
      if (lg == "xy") s <- s[s[, a] > 0 & s[, b] > 0, , drop = FALSE]   # log axes need values above 0
      plot(s[, a], s[, b], pch = 16, cex = 0.5, col = col_sim(0.15), xlim = xlim, ylim = ylim,
           xlab = a, ylab = b, main = paste("Heffernan-Tawn, conditional on", cond),
           cex.lab = 1.3, cex.main = 1.3, log = lg)
      points(D[above, a], D[above, b], pch = 16, cex = 0.5, col = col_obs(0.9))
      points(D[!above, a], D[!above, b], pch = 16, cex = 0.4, col = grDevices::adjustcolor("#1C1C1E", 0.5))
      if (cond == a) abline(v = u, lwd = 3, col = col_line) else abline(h = u, lwd = 3, col = col_line)
    }

    plot(sp[, a], sp[, b], pch = 16, cex = 0.5, col = col_sim(0.15), xlim = xlim, ylim = ylim,
         xlab = a, ylab = b, main = "SPARshiny (body and tail)", cex.lab = 1.3, cex.main = 1.3, log = lg)
    points(D[, a], D[, b], pch = 16, cex = 0.35, col = col_obs(0.6))
    legend("topleft", c("Data", "Model simulations"), pch = 16, col = c(col_obs(), col_sim()),
           bg = "white", box.col = NA)
  } else {
    u_vec <- seq(cmp$q, 0.995, by = 0.0025)
    chi.data <- ht_chi(D, a, b, u_vec)
    chi.spar <- ht_chi(cmp$spar, a, b, u_vec)
    chi.a <- ht_chi(cmp$ht[[a]], a, b, u_vec)                # conditioning on a
    chi.b <- ht_chi(cmp$ht[[b]], b, a, u_vec)                # conditioning on b

    open_png(file, 2400, 2000)
    if (!is.null(file)) on.exit(dev.off(), add = TRUE)
    old.par <- par(mar = c(5, 5.5, 3, 1), mgp = c(3.5, 0.6, 0))
    if (is.null(file)) on.exit(par(old.par), add = TRUE)
    cols <- c(col_obs(), col_sim(), "#FF9500", "#FF9500")
    plot(u_vec, chi.data, type = "l", lwd = 3, col = cols[1], ylim = c(0, 1),
         xlab = "q (quantile level)", ylab = expression(chi(q)), main = paste(a, "and", b),
         cex.lab = 1.3, cex.main = 1.3)
    lines(u_vec, chi.spar, lwd = 3, col = cols[2])
    lines(u_vec, chi.a, lwd = 3, col = cols[3], lty = 1)
    lines(u_vec, chi.b, lwd = 3, col = cols[4], lty = 2)
    abline(h = c(0, 1), lty = 3)
    legend("topright", c("Data", "SPARshiny", paste0("Heffernan-Tawn | ", a), paste0("Heffernan-Tawn | ", b)),
           col = cols, lwd = 3, lty = c(1, 1, 1, 2), bty = "n")
  }
  invisible(NULL)
}

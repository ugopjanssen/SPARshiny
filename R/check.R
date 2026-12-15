# Hold-out split and checking the fit ---------------------------------------------------

#' Rows to hold out for checking the fit
#'
#' n: number of rows (in time order); n_y: rows per year. "block": frac of the years
#' in a row, starting at a random year. "last": the last frac of rows. "years": frac
#' of the years, picked at random. "none": nothing held out.
#' @noRd
holdout_split <- function(n, n_y = 52, type = c("block", "last", "years", "none"), frac = 0.1) {
  type <- match.arg(type)
  if (type == "none") return(integer(0))
  if (type == "last") return((n - round(frac * n) + 1):n)

  year.id <- ceiling(seq_len(n) / n_y)
  all.years <- unique(year.id)
  n.test.years <- max(1, round(frac * length(all.years)))
  if (type == "years") {
    test.years <- sample(all.years, n.test.years)
  } else {
    start <- sample(1:(length(all.years) - n.test.years + 1), 1)
    test.years <- all.years[start:(start + n.test.years - 1)]
  }
  which(year.id %in% test.years)
}

#' Split points into tail and body using a fitted threshold (internal helper)
#' @noRd
split_parts <- function(fit, X) {
  R <- sqrt(rowSums(X^2))
  W <- X / R
  u <- as.vector(nn_predict(fit$threshold, W))
  tail <- R > u
  list(R = R, W = W, u = u, tail = tail,
       body.parts = cbind(W[!tail, , drop = FALSE], s = R[!tail] / u[!tail]))
}

#' Check a fitted deep SPAR model
#'
#' Simulates from the model and compares the simulation with the held-out data (or the
#' fitting data), using the scores from the split study: KS per column (with its bar),
#' chi error per pair of variables, and MMD for the tail directions and for the body.
#'
#' @param fit A "spar_fit" object from fit_spar().
#' @param data "test" (the held-out rows) or "train" (the data the model was fitted to).
#' @param n.sim Number of points to simulate.
#' @return An object of class "spar_check" with the scores ($ks, $chi, $mmd);
#'   draw its plots with plot_check().
#' @export
check_spar <- function(fit, data = c("test", "train"), n.sim = 1e6) {
  data <- match.arg(data)
  X.obs <- if (data == "test") fit$X.test else fit$X
  if (is.null(X.obs)) stop("No held-out data: fit with holdout = \"block\", \"last\" or \"years\"")

  X.sim <- simulate_spar(fit, n.sim)
  obs <- split_parts(fit, X.obs)
  sim <- split_parts(fit, X.sim)
  d <- ncol(X.obs)
  sub <- sample(nrow(X.sim), min(2e5, nrow(X.sim)))   # subsample for the KS tests, for speed

  ks <- rbind(
    data.frame(part = "tail", column = colnames(obs$W),
               ks = ks_by_column(sim$W[sim$tail, , drop = FALSE], obs$W[obs$tail, , drop = FALSE]),
               bar = ks_bar(sum(obs$tail), sum(sim$tail))),
    data.frame(part = "body", column = colnames(obs$body.parts),
               ks = ks_by_column(sim$body.parts, obs$body.parts),
               bar = ks_bar(sum(!obs$tail), sum(!sim$tail))),
    data.frame(part = "overall", column = colnames(X.obs),
               ks = ks_by_column(X.sim[sub, , drop = FALSE], X.obs),
               bar = ks_bar(nrow(X.obs), length(sub))),
    make.row.names = FALSE)

  mmd.tail <- mmd_sphere(obs$W[obs$tail, , drop = FALSE], sim$W[sim$tail, , drop = FALSE])
  mmd.body <- mmd_sphere(obs$body.parts[, 1:d], sim$body.parts[, 1:d],
                         s.A = obs$body.parts[, d + 1], s.B = sim$body.parts[, d + 1])
  mmd <- data.frame(part = c("tail", "body"), rbind(mmd.tail, mmd.body), row.names = NULL)

  chk <- list(fit = fit, data = data, X.obs = X.obs, X.sim = X.sim, obs = obs, sim = sim,
              ks = ks, chi = chi_error(X.sim, X.obs), mmd = mmd)
  class(chk) <- "spar_check"
  chk
}

#' Diagnostic plots for a checked deep SPAR model
#'
#' @param chk A "spar_check" object from check_spar().
#' @param which "gpd_qq" (size of the extremes), "body", "tail" or "overall".
#' @param file NULL to draw on screen, or a file name to save a PNG.
#' @details If the fit carries preprocessing settings (fit$pp, set by the app or by
#'   fit$pp <- preprocess_spar(...)), the body, tail and overall plots are drawn in the
#'   original units. The GPD QQ plot is on the exponential scale either way.
#' @export
plot_check <- function(chk, which = c("gpd_qq", "body", "tail", "overall"), file = NULL) {
  which <- match.arg(which)
  lab.obs <- ifelse(chk$data == "test", "Test", "Training")
  lab.sim <- "Simulated"
  labels <- c(lab.obs, lab.sim)
  o <- chk$obs
  s <- chk$sim

# Back to the original units for the body, tail and overall plots, if the data were preprocessed
  to_orig <- function(X) if (is.null(chk$fit$pp)) X else unpreprocess_spar(X, chk$fit$pp)
  X.obs <- to_orig(chk$X.obs)
  X.sim <- to_orig(chk$X.sim)

  switch(which,
         gpd_qq  = plot_gpd_qq(o$R, o$W, o$u, chk$fit$gpd, file = file,
                               main = paste0("GPD QQ plot (", tolower(lab.obs), " data)")),
         body    = plot_body_mirror(X.obs[!o$tail, , drop = FALSE], X.sim[!s$tail, , drop = FALSE],
                                    file = file, labels = labels),
         tail    = plot_tail_matrix(X.obs[o$tail, , drop = FALSE], X.sim[s$tail, , drop = FALSE],
                                    file = file, labels = labels),
         overall = plot_body_mirror(X.obs, X.sim, file = file, labels = labels))
}

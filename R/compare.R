# Comparing deepSPAR with Heffernan-Tawn conditional extremes (texmex) --------------------

#' Fit Heffernan-Tawn conditional extremes models (one per variable) with texmex
#'
#' The marginal GPDs are fitted once (texmex::migpd), then one dependence model per
#' conditioning variable (texmex::mexDependence). texmex's constrained fitting is very slow
#' on large data sets, so it is off by default.
#'
#' @param X Matrix or data frame of data.
#' @param tau Quantile level for both the marginal GPD thresholds and the dependence thresholds.
#' @param constrain Use the Keef, Papastathopoulos and Tawn constraints? Much slower.
#' @return A texmex "mexList", one conditional model per variable.
#' @export
fit_ht <- function(X, tau = 0.8, constrain = FALSE) {
  if (!requireNamespace("texmex", quietly = TRUE)) {
    stop("The comparison needs the texmex package: install.packages(\"texmex\")")
  }
  df <- as.data.frame(X)
  marg <- texmex::migpd(df, mqu = tau)
  res <- lapply(seq_len(ncol(df)), function(i) {
    texmex::mexDependence(marg, which = i, dqu = tau, constrain = constrain)
  })
  names(res) <- names(df)
  oldClass(res) <- "mexList"
  res
}

#' Simulate from fitted Heffernan-Tawn models
#'
#' Same algorithm as texmex::mexMonteCarlo(): resample the data, and replace each row whose
#' largest variable (on the Laplace scale) is above its dependence threshold by a draw from
#' the conditional model for that variable. Written with vectorised transforms, because
#' texmex's own back-transform compares every simulated value with every data point and is
#' far too slow for large data sets.
#'
#' @param ht A "mexList" from fit_ht().
#' @param n Number of points to simulate.
#' @return A matrix with one row per simulated point, on the original scale.
#' @export
simulate_ht <- function(ht, n = 1e5) {
  marg <- ht[[1]]$margins
  data <- as.matrix(marg$data)
  d <- ncol(data)
  N <- nrow(data)
  sorted <- apply(data, 2, sort)
  sig <- sapply(marg$models, function(m) exp(m$coefficients[1]))
  xi <- sapply(marg$models, function(m) m$coefficients[2])
  mth <- marg$mth
  mqu <- marg$mqu

  # Original scale -> Laplace: data's own distribution below the threshold, GPD above
  to_lap <- function(x, j) {
    u <- findInterval(x, sorted[, j]) / (N + 1)
    above <- x > mth[j]
    u[above] <- 1 - (1 - mqu[j]) * pmax(1 + xi[j] * (x[above] - mth[j]) / sig[j], 0)^(-1 / xi[j])
    u <- pmin(pmax(u, 1 / (N + 1)), 1 - 1e-12)
    ifelse(u < 0.5, log(2 * u), -log(2 * (1 - u)))
  }

  # Laplace -> original scale
  from_lap <- function(y, j) {
    u <- ifelse(y < 0, exp(y) / 2, 1 - exp(-y) / 2)
    x <- sorted[pmin(pmax(round(u * (N + 1)), 1), N), j]
    above <- u > mqu[j]
    x[above] <- mth[j] + sig[j] / xi[j] * (((1 - u[above]) / (1 - mqu[j]))^(-xi[j]) - 1)
    x
  }

  # 1. Resample the data and find which variable is largest on the Laplace scale
  X <- data[sample(N, n, replace = TRUE), , drop = FALSE]
  L <- sapply(seq_len(d), function(j) to_lap(X[, j], j))
  wmax <- max.col(L, ties.method = "first")
  dth <- sapply(ht, function(m) m$dependence$dth)
  replace <- L[cbind(seq_len(n), wmax)] >= dth[wmax]

  # 2. Replace those rows with draws from the conditional model for the largest variable
  for (i in seq_len(d)) {
    rows <- which(replace & wmax == i)
    k <- length(rows)
    if (k == 0) next
    co <- ht[[i]]$dependence$coefficients
    Z <- ht[[i]]$dependence$Z
    others <- setdiff(seq_len(d), i)
    out <- matrix(NA_real_, 0, d)
    while (nrow(out) < k) {
      m <- 2 * k
      x <- dth[i] + stats::rexp(m)                         # conditioning variable above threshold
      z <- Z[sample(nrow(Z), m, replace = TRUE), , drop = FALSE]
      Y <- sapply(seq_along(others), function(j) {
        a <- co[1, j]
        b <- co[2, j]
        loc <- if (a < 1e-5 && b < 0) co[3, j] - co[4, j] * log(x) else a * x
        loc + x^b * z[, j]                                 # Y = a x + x^b Z
      })
      Y <- matrix(Y, nrow = m)
      keep <- x > apply(Y, 1, max)                         # conditioning variable stays largest
      L.new <- matrix(NA_real_, m, d)
      L.new[, i] <- x
      L.new[, others] <- Y
      out <- rbind(out, L.new[keep, , drop = FALSE])
    }
    out <- out[seq_len(k), , drop = FALSE]
    X[rows, ] <- sapply(seq_len(d), function(j) from_lap(out[, j], j))   # 3. back to original scale
  }

  colnames(X) <- colnames(data)
  rownames(X) <- NULL
  X
}

#' Compare deepSPAR with Heffernan-Tawn conditional extremes
#'
#' Fits Heffernan-Tawn to the same fitting rows as the deepSPAR fit (same threshold level),
#' simulates from both, and scores both against the same data: chi error per pair, KS per
#' variable, and MMD for the tail directions and the body (tail and body split by the
#' deepSPAR threshold for both, so they are scored on the same footing).
#'
#' @param fit A "spar_fit" from fit_spar().
#' @param data "test" (the held-out rows) or "train" (the fitting rows).
#' @param n.sim Points to simulate from each model.
#' @param ht Optional Heffernan-Tawn fit from fit_ht() on fit$X, to reuse instead of refitting.
#' @return An object of class "spar_compare"; $scores holds the table, plot_compare() draws it.
#' @export
compare_spar_ht <- function(fit, data = c("test", "train"), n.sim = 1e5, ht = NULL) {
  data <- match.arg(data)
  X.obs <- if (data == "test") fit$X.test else fit$X
  if (is.null(X.obs)) stop("No held-out data: fit with holdout = \"block\", \"last\" or \"years\"")

  if (is.null(ht)) ht <- fit_ht(fit$X, tau = fit$settings$tau)
  X.ht <- simulate_ht(ht, n.sim)
  X.sp <- simulate_spar(fit, n.sim)
  colnames(X.ht) <- colnames(X.sp) <- colnames(X.obs)

  obs <- split_parts(fit, X.obs)
  sp <- split_parts(fit, X.sp)
  hp <- split_parts(fit, X.ht)
  d <- ncol(X.obs)

  chi.sp <- chi_error(X.sp, X.obs)
  chi.ht <- chi_error(X.ht, X.obs)

  # MMD: kappa and h set from the deepSPAR comparison and reused, so both are on one scale
  m.sp.t <- mmd_sphere(obs$W[obs$tail, , drop = FALSE], sp$W[sp$tail, , drop = FALSE])
  m.ht.t <- mmd_sphere(obs$W[obs$tail, , drop = FALSE], hp$W[hp$tail, , drop = FALSE],
                       kappa = m.sp.t[["kappa"]])
  m.sp.b <- mmd_sphere(obs$body.parts[, 1:d], sp$body.parts[, 1:d],
                       s.A = obs$body.parts[, d + 1], s.B = sp$body.parts[, d + 1])
  m.ht.b <- mmd_sphere(obs$body.parts[, 1:d], hp$body.parts[, 1:d],
                       s.A = obs$body.parts[, d + 1], s.B = hp$body.parts[, d + 1],
                       kappa = m.sp.b[["kappa"]], h = m.sp.b[["h"]])

  scores <- data.frame(
    score = c(rep("chi error", nrow(chi.sp)), rep("KS", d), "MMD", "MMD"),
    what = c(chi.sp$pair, colnames(X.obs), "tail directions", "body"),
    deepSPAR = c(chi.sp$chi.error, unname(ks_by_column(X.sp, X.obs)), m.sp.t[["mmd"]], m.sp.b[["mmd"]]),
    HT = c(chi.ht$chi.error, unname(ks_by_column(X.ht, X.obs)), m.ht.t[["mmd"]], m.ht.b[["mmd"]])
  )
  scores$better <- ifelse(scores$deepSPAR < scores$HT, "deepSPAR", "Conditional extremes")

  cmp <- list(fit = fit, ht = ht, data = data, X.obs = X.obs, X.spar = X.sp, X.ht = X.ht,
              scores = scores)
  class(cmp) <- "spar_compare"
  cmp
}

#' Side-by-side plots: data, deepSPAR and Heffernan-Tawn
#'
#' @param cmp A "spar_compare" from compare_spar_ht().
#' @param which "scatter" (one pair, three panels), "chi" (chi(q) for one pair) or
#'   "return_levels" (every variable, high values).
#' @param pair Two variable names, for "scatter" and "chi". Default: the first two.
#' @param file NULL to draw on screen, or a file name to save a PNG.
#' @export
plot_compare <- function(cmp, which = c("scatter", "chi", "return_levels"), pair = NULL, file = NULL) {
  which <- match.arg(which)
  nm <- var_names(cmp$X.obs)
  if (is.null(pair)) pair <- nm[1:2]
  a <- pair[1]
  b <- pair[2]
  col.ht <- "#FF9500"
  lab.obs <- ifelse(cmp$data == "test", "Test data", "Fitting data")

  if (which == "scatter") {
    open_png(file, 4500, 1600)
    if (!is.null(file)) on.exit(dev.off(), add = TRUE)
    old.par <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
    if (is.null(file)) on.exit(par(old.par), add = TRUE)
    n.show <- nrow(cmp$X.obs)        # same number of points in every panel
    pick <- function(X) X[sample(nrow(X), min(n.show, nrow(X))), , drop = FALSE]
    sets <- list(cmp$X.obs, pick(cmp$X.spar), pick(cmp$X.ht))
    titles <- c(lab.obs, "deepSPAR", "Conditional extremes")
    cols <- c(col_obs(0.5), col_sim(0.4), grDevices::adjustcolor(col.ht, 0.4))
    xl <- range(sapply(sets, function(s) range(s[, a])))
    yl <- range(sapply(sets, function(s) range(s[, b])))
    for (k in 1:3) {
      plot(sets[[k]][, a], sets[[k]][, b], pch = 16, cex = 0.4, col = cols[k],
           xlim = xl, ylim = yl, xlab = a, ylab = b, main = titles[k])
    }
  }

  if (which == "chi") {
    open_png(file, 2500, 2000)
    if (!is.null(file)) on.exit(dev.off(), add = TRUE)
    u_vec <- seq(0.8, 0.99, by = 0.01)
    sub <- function(X) X[sample(nrow(X), min(2e5, nrow(X))), , drop = FALSE]
    S <- sub(cmp$X.spar)
    H <- sub(cmp$X.ht)
    chi.o <- sapply(u_vec, tail_dep, x = cmp$X.obs[, a], y = cmp$X.obs[, b])
    chi.s <- sapply(u_vec, tail_dep, x = S[, a], y = S[, b])
    chi.h <- sapply(u_vec, tail_dep, x = H[, a], y = H[, b])
    plot(u_vec, chi.o, type = "l", lwd = 3, col = col_obs(), ylim = c(0, 1),
         xlab = "q (quantile level)", ylab = "chi(q)", main = paste(a, "and", b))
    lines(u_vec, chi.s, lwd = 3, col = col_sim())
    lines(u_vec, chi.h, lwd = 3, col = col.ht)
    abline(h = c(0, 1), lty = 2)
    legend("topright", c(lab.obs, "deepSPAR", "Conditional extremes"),
           col = c(col_obs(), col_sim(), col.ht), lwd = 3, bty = "n")
  }

  if (which == "return_levels") {
    plot_return_levels(rbind(cmp$fit$X, cmp$fit$X.test),
                       list(deepSPAR = cmp$X.spar, "Conditional extremes" = cmp$X.ht),
                       file = file, n_y = cmp$fit$settings$n_y, label.obs = "Data",
                       cols = c(col_sim(), col.ht))
  }
  invisible(NULL)
}

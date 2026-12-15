# Scores for comparing simulated data with observed (or held-out) data ---------------

#' KS "bar": differences below this are within chance, assuming independent points
#'
#' n, m: sizes of the two data sets. Too strict for time-dependent data such as
#' held-out blocks of years, so use it to compare methods rather than as a pass mark.
#' @noRd
ks_bar <- function(n, m) {
  1.36 * sqrt(1 / n + 1 / m)
}

#' Chi error for each pair of variables
#'
#' For each pair, compares chi(q) of the simulated and observed data over u_vec and
#' returns the average absolute difference (smaller is better). n.sub limits how many
#' simulated rows are used, to keep it quick.
#' @noRd
chi_error <- function(X.sim, X.obs, u_vec = seq(0.8, 0.99, by = 0.01), n.sub = 2e5) {
  sub <- if (nrow(X.sim) > n.sub) sample(nrow(X.sim), n.sub) else seq_len(nrow(X.sim))
  pairs <- utils::combn(ncol(X.obs), 2)
  err <- apply(pairs, 2, function(pr) {
    chi.s <- sapply(u_vec, tail_dep, x = X.sim[sub, pr[1]], y = X.sim[sub, pr[2]])
    chi.o <- sapply(u_vec, tail_dep, x = X.obs[, pr[1]], y = X.obs[, pr[2]])
    mean(abs(chi.s - chi.o))
  })
  nm <- colnames(X.obs)
  if (is.null(nm)) nm <- paste0("X", seq_len(ncol(X.obs)))
  data.frame(pair = apply(pairs, 2, function(pr) paste(nm[pr], collapse = "-")),
             chi.error = err)
}

#' MMD between two sets of points on the sphere (and optionally s)
#'
#' Kernel exp(kappa * (w.w' - 1)), times exp(-(s - s')^2 / (2 h^2)) with s.
#' kappa and h come from the median heuristic unless given; pass the same values
#' when comparing several methods against the same data. The bar is the 95% point of
#' a permutation test. Returns the MMD, the bar, the p-value, kappa and h.
#' @noRd
mmd_sphere <- function(W.A, W.B, s.A = NULL, s.B = NULL, n.sub = 2000, n.perm = 200,
                       kappa = NULL, h = NULL) {

  # Random subsamples of equal size
  m <- min(n.sub, nrow(W.A), nrow(W.B))
  i.A <- sample(nrow(W.A), m)
  i.B <- sample(nrow(W.B), m)
  W <- rbind(W.A[i.A, , drop = FALSE], W.B[i.B, , drop = FALSE])

  # Kernel on the sphere, from the dot product of every pair of points
  dots <- pmin(tcrossprod(W), 1)
  if (is.null(kappa)) kappa <- 1 / stats::median(1 - dots[upper.tri(dots)])
  K <- exp(kappa * (dots - 1))

  # Optional kernel on s
  if (!is.null(s.A)) {
    s <- c(s.A[i.A], s.B[i.B])
    s.diff <- outer(s, s, "-")
    if (is.null(h)) h <- stats::median(abs(s.diff[upper.tri(s.diff)]))
    K <- K * exp(-s.diff^2 / (2 * h^2))
  }

  # MMD for a given labelling: weight +1/m for set A and -1/m for set B
  mmd_from_labels <- function(lab) {
    v <- ifelse(lab, 1 / m, -1 / m)
    sqrt(max(0, sum(v * (K %*% v))))
  }

  labels <- rep(c(TRUE, FALSE), each = m)
  mmd.obs <- mmd_from_labels(labels)
  mmd.perm <- replicate(n.perm, mmd_from_labels(sample(labels)))

  c(mmd = mmd.obs,
    bar = unname(stats::quantile(mmd.perm, 0.95)),
    p.value = mean(mmd.perm >= mmd.obs),
    kappa = kappa,
    h = if (is.null(h)) NA else h)
}

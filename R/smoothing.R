# Smoothed resampling ----------------------------------------------------------------
#
# Smoothed resampling = pick an observed point as usual, then nudge it slightly.
# Directions on the sphere get a von Mises-Fisher (vMF) nudge; the body's scaled
# radius s gets a normal nudge that bounces back inside [0, 1]. This is the same as
# sampling from a kernel density estimate.

#' vMF nudge: move each unit vector (row of mu) slightly, at random
#'
#' Wood's (1994) algorithm, vectorised over all rows. Large kappa = small nudge.
#' @noRd
rvmf_jitter <- function(mu, kappa) {

  n <- nrow(mu)
  p <- ncol(mu)

  # Step 1: the component along mu, w = cos(angle moved), by rejection sampling
  b  <- (-2 * kappa + sqrt(4 * kappa^2 + (p - 1)^2)) / (p - 1)
  x0 <- (1 - b) / (1 + b)
  cc <- kappa * x0 + (p - 1) * log(1 - x0^2)

  w <- numeric(n)
  todo <- seq_len(n)
  while (length(todo) > 0) {
    z <- stats::rbeta(length(todo), (p - 1) / 2, (p - 1) / 2)
    w.try <- (1 - (1 + b) * z) / (1 - (1 - b) * z)
    ok <- kappa * w.try + (p - 1) * log(1 - x0 * w.try) - cc >= log(stats::runif(length(todo)))
    w[todo[ok]] <- w.try[ok]
    todo <- todo[!ok]
  }

  # Step 2: a random direction at right angles to mu
  v <- matrix(stats::rnorm(n * p), n, p)
  v <- v - rowSums(v * mu) * mu
  v <- v / sqrt(rowSums(v^2))

  # Combine: move away from mu by the sampled angle, in the random direction
  w * mu + sqrt(1 - w^2) * v
}

#' Normal nudge on s, bounced back inside [0, 1]
#' @noRd
jitter_s <- function(s, h) {
  s.new <- s + stats::rnorm(length(s), 0, h)
  s.new <- abs(s.new)                              # bounce back at 0
  ifelse(s.new > 1, 2 - s.new, s.new)              # and at 1
}

#' Choose the nudge sizes by leave-one-out likelihood cross-validation
#'
#' Smoothed resampling samples from a kernel density estimate (KDE): a vMF kernel with
#' concentration kappa on the directions and, for the body, a normal kernel with sd h on
#' s, reflected at 0 and 1. kappa and h are chosen to maximise the leave-one-out log
#' likelihood: how well the KDE built from all other points predicts each point. Only
#' the points themselves are used, not the number of years or observations per year.
#'
#' Each evaluation compares every pair of points, so the search runs on `reps` random
#' subsamples of at most `m` points, and the estimates are averaged on the log scale
#' (one subsample alone is noisy). The result is moved to n, the number of points passed in
#' (the tail points, or the body points; not the full sample size), with the standard kernel
#' rate for the dimension (q = d - 1 for the directions on the sphere, q = d for directions
#' plus s): kappa grows as n^(2/(q+4)), h shrinks as n^(-1/(q+4)).
#'
#' W: unit vectors, one per row. s: scaled radius in [0, 1] for the body, NULL for the tail.
#' Returns a list with kappa (and h for the body).
#' @noRd
cv_nudge_sizes <- function(W, s = NULL, m = if (is.null(s)) 1500 else 800,
                           reps = if (is.null(s)) 2 else 3, tol = 0.02,
                           kappa.range = c(0.1, 1e5), h.range = c(1e-4, 1)) {
  W <- as.matrix(W)
  n <- nrow(W)
  d <- ncol(W)
  if (n < 5) stop("Smoothed resampling needs at least 5 points to choose the nudge size")
  if (n <= m) reps <- 1                             # all points fit in one go: nothing to average
  q <- if (is.null(s)) d - 1 else d                 # dimension of what is smoothed

  # Log of the vMF normalising constant, stable for large kappa
  log_c <- function(kappa) (d / 2 - 1) * log(kappa) - (d / 2) * log(2 * pi) -
    (log(besselI(kappa, d / 2 - 1, expon.scaled = TRUE)) + kappa)

  # Row-wise log(sum(exp(L))) without underflow
  lse_rows <- function(L) {
    mx <- L[cbind(seq_len(nrow(L)), max.col(L, ties.method = "first"))]
    mx + log(rowSums(exp(L - mx)))
  }

  one_subsample <- function() {
    idx <- if (n > m) sample(n, m) else seq_len(n)
    k <- length(idx)
    G1 <- tcrossprod(W[idx, , drop = FALSE]) - 1    # cos(angle between points) - 1, in [-2, 0]
    diag(G1) <- -Inf                                # leave each point out of its own estimate

    # Leave-one-out log likelihood; the vMF kernel is exp(log_c + kappa + kappa * G1)
    loo <- function(kappa, log.ks = 0)
      sum(lse_rows(kappa * G1 + log.ks)) + k * (log_c(kappa) + kappa) - k * log(k - 1)
    best <- function(f, range) exp(stats::optimize(f, log(range), maximum = TRUE, tol = tol)$maximum)

    if (is.null(s)) return(c(kappa = best(function(lk) loo(exp(lk)), kappa.range)))

    # Body: the s kernel, reflected at 0 and 1:
    #   log(kernel) = -(a - b)^2 / (2h^2) + log(1 + exp(-2ab / h^2) + exp(-2(1 - a)(1 - b) / h^2)) + const.
    # The reflections only add to pairs that are both near 0 or both near 1 (within 8h);
    # anywhere else the pair's kernel is negligible, so they are only computed there.
    sm <- s[idx]
    D <- outer(sm, sm, "-")^2 / 2
    log_ks <- function(h) {
      out <- -D / h^2 - log(h) - 0.5 * log(2 * pi)
      if (8 * h >= 0.5) {                           # wide kernel: reflections everywhere
        out <- out + log1p(exp(-2 * outer(sm, sm) / h^2) + exp(-2 * outer(1 - sm, 1 - sm) / h^2))
      } else {
        lo <- which(sm < 8 * h)
        hi <- which(sm > 1 - 8 * h)
        out[lo, lo] <- out[lo, lo] + log1p(exp(-2 * outer(sm[lo], sm[lo]) / h^2))
        out[hi, hi] <- out[hi, hi] + log1p(exp(-2 * outer(1 - sm[hi], 1 - sm[hi]) / h^2))
      }
      out
    }

    # Coordinate search: kappa for a starting h, then h, then kappa again. The later
    # searches only look within a factor of 10 (h) or 4 (kappa) of the previous value.
    h0 <- stats::sd(sm) * k^(-1 / 5)               # starting h: a simple normal rule
    lks <- log_ks(h0)
    kappa <- best(function(lk) loo(exp(lk), lks), kappa.range)
    h <- best(function(lh) loo(kappa, log_ks(exp(lh))), pmin(pmax(h0 * c(0.1, 10), h.range[1]), h.range[2]))
    lks <- log_ks(h)
    kappa <- best(function(lk) loo(exp(lk), lks), pmin(pmax(kappa * c(0.25, 4), kappa.range[1]), kappa.range[2]))
    c(kappa = kappa, h = h)
  }

  est <- exp(rowMeans(log(do.call(cbind, lapply(seq_len(reps), function(i) one_subsample())))))
  k <- min(n, m)
  out <- list(kappa = unname(est["kappa"]) * (n / k)^(2 / (q + 4)))
  if (!is.null(s)) out$h <- min(unname(est["h"]) * (n / k)^(-1 / (q + 4)), 1)
  out
}

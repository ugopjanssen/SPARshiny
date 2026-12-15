# Preprocessing ------------------------------------------------------------------------
#
# Before fitting, each variable is put on a comparable scale and the data are centred
# (appendix of Murphy-Barltrop et al., 2026, Water Resources Research):
#   positive variables:          z = log(exp(x / sigma + c) - 1)   (inverse softplus)
#   real-valued variables:       z = x / sigma
# with sigma the variable's standard deviation, and c = 0.005 for a positive variable with
# exact zeros (so the log of 0 is never taken), c = 0 otherwise. Then all z are shifted so
# the joint geometric median sits at the origin. unpreprocess_spar() undoes both steps,
# setting positive variables that come out below 0 to 0.

#' Geometric median (Weiszfeld's algorithm)
#'
#' The point with the smallest total Euclidean distance to all rows of X.
#' @param X A numeric matrix, one row per observation.
#' @param tol Stop when the estimate moves less than this.
#' @param max.iter Maximum number of iterations.
#' @return A vector with one value per column.
#' @export
geometric_median <- function(X, tol = 1e-8, max.iter = 1000) {
  X <- as.matrix(X)
  m <- apply(X, 2, stats::median)                   # start at the median of each column
  for (it in seq_len(max.iter)) {
    dist <- pmax(sqrt(rowSums(sweep(X, 2, m)^2)), 1e-12)   # distance of each row to m
    m.new <- colSums(X / dist) / sum(1 / dist)      # average weighted by 1 / distance
    if (sqrt(sum((m.new - m)^2)) < tol) return(m.new)
    m <- m.new
  }
  m
}

#' softplus and its inverse, written to avoid overflow (internal)
#' @noRd
softplus <- function(z) pmax(z, 0) + log1p(exp(-abs(z)))       # log(1 + exp(z))
#' @noRd
inv_softplus <- function(a) a + log(-expm1(-a))                  # log(exp(a) - 1), a > 0

#' Put the variables on a common scale and centre them
#'
#' @param X A numeric matrix or data frame, one column per variable.
#' @param positive TRUE/FALSE per column: is the variable positive (0 or above)? By
#'   default, a column counts as positive if all its values are 0 or above.
#' @param zero.shift Added to x / sigma for positive variables that contain exact zeros,
#'   so the transformation never takes the log of 0. Positive variables without zeros
#'   are not shifted.
#' @return A list with Z (the transformed data) and what is needed to go back:
#'   sigma, positive, shift (per column) and centre.
#' @export
preprocess_spar <- function(X, positive = NULL, zero.shift = 0.005) {
  X <- as.matrix(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  if (is.null(positive)) positive <- apply(X >= 0, 2, all)
  positive <- stats::setNames(rep_len(as.logical(positive), ncol(X)), colnames(X))
  if (any(positive & apply(X < 0, 2, any)))
    stop("A column marked as positive has values below 0")

  sigma <- apply(X, 2, stats::sd)
  shift <- stats::setNames(ifelse(positive & apply(X == 0, 2, any), zero.shift, 0), colnames(X))
  Z <- sweep(X, 2, sigma, "/")                      # 1. divide by the standard deviation
  Z <- sweep(Z, 2, shift, "+")                      #    positive variables with zeros: + zero.shift
  Z[, positive] <- inv_softplus(Z[, positive])      # 2. positive variables: log(exp(.) - 1)
  centre <- geometric_median(Z)
  Z <- sweep(Z, 2, centre)                          # 3. geometric median to the origin
  list(Z = Z, sigma = sigma, positive = positive, shift = shift, centre = centre)
}

#' Undo preprocess_spar(): back to the original units
#'
#' Positive variables are never below 0: values that would come out below 0 after
#' removing the zero shift are set to 0.
#' @param Z A matrix on the preprocessed scale (e.g. simulated from a fit).
#' @param pp The list returned by preprocess_spar().
#' @return A matrix in the original units.
#' @export
unpreprocess_spar <- function(Z, pp) {
  shift <- if (is.null(pp$shift)) 0 * pp$sigma else pp$shift   # fits saved before the shift existed
  X <- sweep(as.matrix(Z), 2, pp$centre, "+")       # 3. undo the centring
  X[, pp$positive] <- softplus(X[, pp$positive])    # 2. undo log(exp(.) - 1)
  X <- sweep(X, 2, shift, "-")                      #    and the zero shift
  P <- X[, pp$positive, drop = FALSE]
  P[P < 1e-10] <- 0                                  #    positive variables stay at 0 or above (and
  X[, pp$positive] <- P                              #    rounding error does not turn zeros into 1e-17)
  X <- sweep(X, 2, pp$sigma, "*")                   # 1. undo the division
  colnames(X) <- names(pp$sigma)
  X
}

# Small helpers: losses, prediction, chi and probabilities ---------------------------

#' Quantile regression (tilted / pinball) loss
#'
#' y_true, y_pred: torch tensors of the same shape; tau: quantile level, e.g. 0.8.
#' @noRd
tilted_loss <- function(y_true, y_pred, tau) {
  error <- y_true - y_pred
  torch_mean(torch_maximum(tau * error, (tau - 1) * error))
}

#' GPD negative log-likelihood, summed over observations
#'
#' Reparametrisation of Pasche and Engelke (2023): nu = sigma * (1 + xi).
#' y: threshold exceedances (R - u); nu, xi: torch tensors of the same shape as y.
#' @noRd
GPD_loss <- function(y, nu, xi) {
  ll1 <- (1 / xi + 1) * torch_log1p(xi * (xi + 1) * y / nu)
  ll2 <- torch_log(nu) - torch_log1p(xi)
  torch_sum(ll1 + ll2)
}

#' Evaluate a fitted network on R matrices; returns an R matrix
#' @noRd
nn_predict <- function(model, ...) {
  model$eval()
  inputs <- lapply(list(...), function(x) torch_tensor(as.matrix(x), dtype = torch_float()))
  with_no_grad({
    out <- do.call(model, inputs)
  })
  if (is.list(out)) {
    return(do.call(cbind, lapply(out, as.matrix)))
  }
  as.matrix(out)
}

#' Length of a vector (used for the radius R = ||X||)
#' @noRd
l2_norm <- function(x) {
  sqrt(sum(x^2))
}

#' Empirical chi at quantile level u: how often y is extreme given x is extreme
#'
#' Near 0: extremes happen separately. Near 1: extremes happen together.
#' @noRd
tail_dep <- function(u, x, y) {
  qx <- stats::quantile(x, u, na.rm = TRUE)
  qy <- stats::quantile(y, u, na.rm = TRUE)
  mean(x > qx & y > qy, na.rm = TRUE) / (1 - u)
}

#' Share of rows where every variable exceeds its value in u_vec
#' @noRd
survivor_prob <- function(u_vec, sim_data) {
  mean(apply(sim_data > matrix(u_vec, nrow = nrow(sim_data), ncol = ncol(sim_data), byrow = TRUE), 1, all))
}

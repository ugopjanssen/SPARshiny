# Preparing the data and fitting the threshold u(w) ----------------------------------

#' Split data into radius R and direction W
#'
#' X: a matrix or data frame, one row per time step, one column per variable, already
#' centred and on comparable scales. Rows with missing values are dropped (with a warning).
#' Returns a list with X, R (length of each row) and W (each row divided by its length).
#' @noRd
prepare_data <- function(X) {
  X <- as.matrix(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  ok <- stats::complete.cases(X)
  if (any(!ok)) {
    warning(sum(!ok), " rows with missing values were dropped")
    X <- X[ok, , drop = FALSE]
  }
  R <- sqrt(rowSums(X^2))
  W <- X / R
  list(X = X, R = R, W = W)
}

#' Fit the threshold network u(w) by quantile regression
#'
#' R, W: from prepare_data(). tau: quantile level, so about (1 - tau) of points end up
#' above the threshold. A random valid.frac of rows is used for early stopping: training
#' stops after `patience` epochs without improvement, keeping the best weights.
#' Returns the fitted network; use nn_predict(model, W) to get u at each direction.
#' @noRd
fit_threshold <- function(R, W, tau = 0.8, nn.nunits = c(16, 16, 16),
                          n.epochs = 500, batch.size = 1024, patience = 5, lr = 0.001,
                          valid.frac = 0.1, verbose = FALSE) {

  n <- nrow(W)
  d <- ncol(W)

  # Random validation set for early stopping
  valid.inds <- sample(n, round(valid.frac * n))
  W.train.t <- torch_tensor(W[-valid.inds, , drop = FALSE], dtype = torch_float())
  R.train.t <- torch_tensor(matrix(R[-valid.inds], ncol = 1), dtype = torch_float())
  W.valid.t <- torch_tensor(W[valid.inds, , drop = FALSE], dtype = torch_float())
  R.valid.t <- torch_tensor(matrix(R[valid.inds], ncol = 1), dtype = torch_float())
  n.train <- n - length(valid.inds)

  model <- quant_net(d, nn.nunits)
  optimizer <- optim_adam(model$parameters, lr = lr)

  best.valid.loss <- Inf
  best.state <- NULL
  epochs.no.improve <- 0

  for (epoch in 1:n.epochs) {

    # Training: shuffle, split into mini-batches, update the weights on each batch
    model$train()
    batches <- split(sample(n.train), ceiling(seq_len(n.train) / batch.size))
    for (b in batches) {
      optimizer$zero_grad()
      loss <- tilted_loss(R.train.t[b, , drop = FALSE], model(W.train.t[b, , drop = FALSE]), tau = tau)
      loss$backward()
      optimizer$step()
    }

    # Validation loss, without tracking gradients
    model$eval()
    with_no_grad({
      valid.loss <- tilted_loss(R.valid.t, model(W.valid.t), tau = tau)$item()
    })

    # Early stopping: keep the best weights; stop after `patience` epochs without improvement
    if (valid.loss < best.valid.loss) {
      best.valid.loss <- valid.loss
      best.state <- lapply(model$state_dict(), function(p) p$clone())
      epochs.no.improve <- 0
    } else {
      epochs.no.improve <- epochs.no.improve + 1
    }
    if (verbose) cat("Threshold: epoch", epoch, "- validation loss:", round(valid.loss, 5), "\n")
    if (epochs.no.improve >= patience) {
      if (verbose) cat("Threshold: early stopping at epoch", epoch, "\n")
      break
    }
  }

  model$load_state_dict(best.state)
  model
}

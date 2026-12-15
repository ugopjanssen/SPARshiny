# Fitting the GPD for threshold exceedances R - u(w) ---------------------------------

#' One training pass of the GPD network at a fixed learning rate (internal helper)
#'
#' Full-batch Adam; stops after `patience` epochs without improvement (a NaN loss counts
#' as no improvement). Returns the validation loss and a copy of the weights at every epoch.
#' @noRd
gpd_stage <- function(model, W.t, R.t, W.v, R.v, lr, n.epochs, patience, verbose, label) {
  optimizer <- optim_adam(model$parameters, lr = lr)
  val.losses <- numeric(0)
  states <- list()
  best.so.far <- Inf
  epochs.no.improve <- 0

  for (epoch in 1:n.epochs) {
    model$train()
    optimizer$zero_grad()
    pred <- model(W.t)
    loss <- GPD_loss(R.t, pred[[1]], pred[[2]])
    loss$backward()
    optimizer$step()

    model$eval()
    with_no_grad({
      pred.v <- model(W.v)
      val.losses[epoch] <- GPD_loss(R.v, pred.v[[1]], pred.v[[2]])$item()
    })
    states[[epoch]] <- lapply(model$state_dict(), function(p) p$clone())

    if (!is.na(val.losses[epoch]) && val.losses[epoch] < best.so.far) {
      best.so.far <- val.losses[epoch]
      epochs.no.improve <- 0
    } else {
      epochs.no.improve <- epochs.no.improve + 1
    }
    if (epochs.no.improve >= patience) break
  }
  if (verbose) cat("GPD:", label, "- learning rate", lr, "- stopped after", epoch, "epochs\n")
  list(val.losses = val.losses, states = states)
}

#' Fit the GPD network for the exceedances above the threshold
#'
#' R, W: from prepare_data(); u: the fitted threshold at each W (nn_predict(qr, W)).
#' Only points with R > u are used. A random valid.frac of them is held back for early
#' stopping. After a first pass at lr.vec[1], each smaller learning rate gets a chance to
#' improve the fit, keeping new weights only if the validation loss goes down.
#' init_shape: starting value for the shape xi at every direction.
#' Returns the fitted network; nn_predict(model, W) gives nu and xi at each direction.
#' @noRd
fit_gpd <- function(R, W, u, nn.nunits = c(16, 16, 16), init_shape = 0.01,
                    lr.vec = c(0.001, 5e-04, 0.00025, 1e-04, 5e-05),
                    n.epochs = 750, patience = 5,
                    n.epochs.refine = 200, patience.refine = 10,
                    valid.frac = 0.1, verbose = FALSE) {

  # Exceedances only, split into training and validation
  y <- as.vector(R) - as.vector(u)
  exc <- which(y > 0)
  valid <- exc[sample(length(exc), round(valid.frac * length(exc)))]
  train <- setdiff(exc, valid)

  W.t <- torch_tensor(W[train, , drop = FALSE], dtype = torch_float())
  R.t <- torch_tensor(matrix(y[train], ncol = 1), dtype = torch_float())
  W.v <- torch_tensor(W[valid, , drop = FALSE], dtype = torch_float())
  R.v <- torch_tensor(matrix(y[valid], ncol = 1), dtype = torch_float())

  model <- gpd_net(ncol(W), nn.nunits, init_bias = tan(pi * init_shape))

  # First pass: keep the weights from the epoch with the lowest validation loss. (The
  # original Keras code kept the epoch before it by mistake; fixed here.)
  res <- gpd_stage(model, W.t, R.t, W.v, R.v, lr.vec[1], n.epochs, patience, verbose, "first pass")
  if (all(is.na(res$val.losses))) stop("GPD fit failed: every validation loss was NaN")
  keep <- which.min(res$val.losses)
  best.state <- res$states[[keep]]
  best.valid.loss <- res$val.losses[keep]
  model$load_state_dict(best.state)

  # Refining passes with smaller learning rates
  for (k in seq_along(lr.vec)[-1]) {
    res <- gpd_stage(model, W.t, R.t, W.v, R.v, lr.vec[k], n.epochs.refine, patience.refine,
                     verbose, "refining")
    improved <- any(!is.na(res$val.losses)) && min(res$val.losses, na.rm = TRUE) <= best.valid.loss
    if (improved) {
      opt <- which.min(res$val.losses)
      best.state <- res$states[[opt]]
      best.valid.loss <- res$val.losses[opt]
    }
    model$load_state_dict(best.state)
    if (verbose) cat("  ", ifelse(improved, paste("improved, best validation loss now", round(best.valid.loss, 4)),
                                  "no improvement, kept previous weights"), "\n")
  }

  model
}

# Saving and loading fitted models ---------------------------------------------------
#
# Torch networks live outside R's memory, so saveRDS() alone would lose them. save_spar()
# copies each network's weights into plain R arrays first; load_spar() rebuilds the
# networks and puts the weights back.

#' Network weights as plain R arrays (internal helper)
#' @noRd
net_to_list <- function(net) {
  lapply(net$state_dict(), function(p) as_array(p$cpu()))
}

#' Put saved weights back into a freshly built network (internal helper)
#' @noRd
list_to_net <- function(net, weights) {
  net$load_state_dict(lapply(weights, function(a) torch_tensor(a, dtype = torch_float())))
  net$eval()
  net
}

#' Save a fitted deep SPAR model to a file
#'
#' @param fit A "spar_fit" object from fit_spar().
#' @param file File name, e.g. "my_fit.rds".
#' @export
save_spar <- function(fit, file) {
  obj <- unclass(fit)
  obj$threshold <- net_to_list(fit$threshold)
  obj$gpd <- net_to_list(fit$gpd)
  for (part in c("tail", "body")) {
    g <- fit[[part]]$generator
    if (!is.null(g)) {
      obj[[part]]$generator <- list(weights = net_to_list(g), latent.dim = g$latent_dim,
                                    n.hidden = g$n_hidden, n.units = g$final$weight$size(2),
                                    d = g$d, with.s = g$with_s)
    }
  }
  saveRDS(obj, file)
  invisible(file)
}

#' Load a fitted deep SPAR model saved with save_spar()
#'
#' @param file File name used in save_spar().
#' @return A "spar_fit" object, ready for simulate_spar() and check_spar().
#' @export
load_spar <- function(file) {
  obj <- readRDS(file)
  d <- ncol(obj$W)
  nn.nunits <- obj$settings$nn.nunits

  obj$threshold <- list_to_net(quant_net(d, nn.nunits), obj$threshold)
  obj$gpd <- list_to_net(gpd_net(d, nn.nunits, init_bias = 0), obj$gpd)
  for (part in c("tail", "body")) {
    g <- obj[[part]]$generator
    if (!is.null(g)) {
      net <- gan_generator_circle(g$latent.dim, g$n.hidden, g$n.units, d = g$d, with.s = g$with.s)
      obj[[part]]$generator <- list_to_net(net, g$weights)
    }
  }
  class(obj) <- "spar_fit"
  obj
}

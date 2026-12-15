# Neural network definitions for SPARshiny -----------------------------------------
#
# The four networks used by the package: the threshold (quantile regression) network,
# the GPD network, and the GAN generator and discriminator on the sphere.
# These are internal: users call fit_spar() and never build them directly.

# Link function for shape parameter

#' Link for the GPD shape: maps any number into (-0.5, 0.5)
#' @noRd
gpd.shape.custom_activation <- function(x) {
  torch_atan(x) / pi
}

#' Threshold network: direction w -> threshold u(w)
#' @noRd
quant_net <- nn_module(
  "quant_net",

  initialize = function(d, nn.nunits) {
    sizes <- c(d, nn.nunits)
    self$n_hidden <- length(nn.nunits)

    # Hidden layers: d -> 16 -> 16 -> 16
    self$hidden <- nn_module_list(lapply(1:self$n_hidden, function(i)
      nn_linear(sizes[i], sizes[i + 1])))

    # Final layer: 16 -> 1
    self$final <- nn_linear(nn.nunits[self$n_hidden], 1)

    # Match Keras' default starting weights (Glorot uniform, zero biases)
    for (i in 1:self$n_hidden) {
      nn_init_xavier_uniform_(self$hidden[[i]]$weight)
      nn_init_zeros_(self$hidden[[i]]$bias)
    }
    nn_init_xavier_uniform_(self$final$weight)
    nn_init_zeros_(self$final$bias)
  },

  forward = function(w) {
    x <- w
    for (i in 1:self$n_hidden) {
      x <- nnf_relu(self$hidden[[i]](x))
    }
    torch_exp(self$final(x))
  }
)

#' GPD network: direction w -> scale nu(w) and shape xi(w)
#' @noRd
gpd_net <- nn_module(
  "gpd_net",

  initialize = function(d, nn.nunits, init_bias) {
    L <- length(nn.nunits)
    self$n_shared <- L - 1                                  # 0 shared layers when L = 1
    sizes <- c(d, nn.nunits[seq_len(L - 1)])
    in.size <- sizes[L]                                     # size going into the branches (d if no shared layers)

    # Shared hidden layers (hard parameter sharing): d -> 16 -> 16
    self$shared <- nn_module_list(lapply(seq_len(self$n_shared), function(i)
      nn_linear(sizes[i], sizes[i + 1])))

    # Separate branches for the scale and shape parameters: 16 -> 16 -> 1
    self$scale_pre   <- nn_linear(in.size, nn.nunits[L])
    self$scale_final <- nn_linear(nn.nunits[L], 1)
    self$shape_pre   <- nn_linear(in.size, nn.nunits[L])
    self$shape_final <- nn_linear(nn.nunits[L], 1)

    # Hidden layers: Keras' default starting weights (Glorot uniform, zero biases)
    for (i in seq_len(self$n_shared)) {
      nn_init_xavier_uniform_(self$shared[[i]]$weight)
      nn_init_zeros_(self$shared[[i]]$bias)
    }
    nn_init_xavier_uniform_(self$scale_pre$weight)
    nn_init_zeros_(self$scale_pre$bias)
    nn_init_xavier_uniform_(self$shape_pre$weight)
    nn_init_zeros_(self$shape_pre$bias)

    # Final layers: zero weights, so every angle starts at a valid GPD with nu = 1 and xi = init_shape
    nn_init_zeros_(self$scale_final$weight)
    nn_init_zeros_(self$scale_final$bias)
    nn_init_zeros_(self$shape_final$weight)
    nn_init_constant_(self$shape_final$bias, init_bias)
  },

  forward = function(w) {
    x <- w
    for (i in seq_len(self$n_shared)) {
      x <- nnf_relu(self$shared[[i]](x))
    }
    nu <- torch_exp(self$scale_final(nnf_relu(self$scale_pre(x))))
    xi <- gpd.shape.custom_activation(self$shape_final(nnf_relu(self$shape_pre(x))))
    list(nu, xi)
  }
)

# GAN networks on the sphere ---------------------------------------------------------
# Directions are generated as points on the unit sphere in d dimensions (in 2D, the unit
# circle): the generator outputs d numbers and divides them by their length. A sphere has
# no edge, so every direction can be reached, and the same code works for any d.
# with.s = TRUE adds a scaled radius s in (0, 1), for the joint body.

# Generator: random noise -> point on the sphere (and s)

#' GAN generator: random noise -> point on the sphere (and s for the body)
#' @noRd
gan_generator_circle <- nn_module(
  "gan_generator_circle",

  initialize = function(latent.dim, n.hidden, n.units, d = 2, with.s = FALSE) {
    sizes <- c(latent.dim, rep(n.units, n.hidden))
    self$n_hidden <- n.hidden
    self$d <- d
    self$with_s <- with.s
    self$latent_dim <- latent.dim
    self$hidden <- nn_module_list(lapply(1:n.hidden, function(i)
      nn_linear(sizes[i], sizes[i + 1])))
    self$final <- nn_linear(n.units, d + as.integer(with.s))
  },

  forward = function(z) {
    x <- z
    for (i in 1:self$n_hidden) {
      x <- nnf_relu(self$hidden[[i]](x))
    }
    out <- self$final(x)

    # Divide the first d outputs by their length, so they lie on the unit sphere
    v <- out[, 1:self$d]
    w <- v / torch_sqrt(torch_sum(v^2, dim = 2, keepdim = TRUE) + 1e-8)

    if (self$with_s) {
      torch_cat(list(w, torch_sigmoid(out[, self$d + 1, drop = FALSE])), dim = 2)
    } else {
      w
    }
  }
)

# Discriminator: point on the sphere (and s) -> probability that it is real

#' GAN discriminator: point on the sphere (and s) -> probability it is real
#' @noRd
gan_discriminator_circle <- nn_module(
  "gan_discriminator_circle",

  initialize = function(n.hidden, n.units, d = 2, with.s = FALSE) {
    sizes <- c(d + as.integer(with.s), rep(n.units, n.hidden))
    self$n_hidden <- n.hidden
    self$d <- d
    self$with_s <- with.s
    self$hidden <- nn_module_list(lapply(1:n.hidden, function(i)
      nn_linear(sizes[i], sizes[i + 1])))
    self$final <- nn_linear(n.units, 1)
  },

  forward = function(x) {
    h <- x
    if (self$with_s) {
      h <- torch_cat(list(x[, 1:self$d], 2 * x[, self$d + 1, drop = FALSE] - 1), dim = 2)   # rescale s to (-1, 1)
    }
    for (i in 1:self$n_hidden) {
      h <- nnf_leaky_relu(self$hidden[[i]](h), negative_slope = 0.2)
    }
    torch_sigmoid(self$final(h))
  }
)

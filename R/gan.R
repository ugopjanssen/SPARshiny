# GANs on the sphere: training and sampling ------------------------------------------
#
# Train a GAN on directions W (tail), or on directions plus scaled radius s (body),
# and draw new points from the trained generator. Networks are in networks.R.

#' Draw n points from a trained generator
#'
#' Returns a matrix with columns w1, ..., wd (a point on the sphere), plus s for
#' the body. Drawn in chunks to limit memory use.
#' @noRd
gan_sample <- function(generator, n, chunk = 5e5) {
  generator$eval()
  out <- matrix(NA, nrow = n, ncol = generator$d + as.integer(generator$with_s))
  for (st in seq(1, n, by = chunk)) {
    idx <- st:min(st + chunk - 1, n)
    with_no_grad({
      out[idx, ] <- as_array(generator(torch_randn(length(idx), generator$latent_dim)))
    })
  }
  out
}

#' KS distance between generated and observed data, one per column (smaller is better)
#' @noRd
ks_by_column <- function(gen, obs) {
  sapply(1:ncol(obs), function(j) suppressWarnings(stats::ks.test(gen[, j], obs[, j])$statistic))
}

#' Train a GAN on the rows of a data matrix
#'
#' data: unit vectors W (one per row), plus a last column s if with.s = TRUE.
#' Returns the running average of the generator's weights, which is the version we keep.
#' report.every = 0 trains silently; otherwise prints a progress line every so many epochs.
#' @noRd
train_gan <- function(data, with.s = FALSE, n.epochs = 300, report.every = 0,
                      latent.dim = 4, n.hidden = 3, n.units = 64,
                      lr = 3e-4, batch.size = 256, ema.decay = 0.999) {

  d.out <- ncol(data) - as.integer(with.s)   # dimension of the directions

  generator <- gan_generator_circle(latent.dim, n.hidden, n.units, d = d.out, with.s = with.s)
  discriminator <- gan_discriminator_circle(n.hidden, n.units, d = d.out, with.s = with.s)

  generator.ema <- gan_generator_circle(latent.dim, n.hidden, n.units, d = d.out, with.s = with.s)
  generator.ema$load_state_dict(generator$state_dict())

  opt.G <- optim_adam(generator$parameters, lr = lr, betas = c(0.5, 0.999))
  opt.D <- optim_adam(discriminator$parameters, lr = lr, betas = c(0.5, 0.999))

  train.t <- torch_tensor(data, dtype = torch_float())
  n.train <- nrow(data)

  for (epoch in 1:n.epochs) {

    generator$train()
    batches <- split(sample(n.train), ceiling(seq_len(n.train) / batch.size))

    for (b in batches) {
      real <- train.t[b, , drop = FALSE]
      nb <- length(b)
      ones <- torch_ones(nb, 1)
      zeros <- torch_zeros(nb, 1)

      # 1. Discriminator step: learn to label real data 1 and generated data 0
      fake <- generator(torch_randn(nb, latent.dim))
      opt.D$zero_grad()
      d.loss <- nnf_binary_cross_entropy(discriminator(real), ones) +
        nnf_binary_cross_entropy(discriminator(fake$detach()), zeros)
      d.loss$backward()
      opt.D$step()

      # 2. Generator step: learn to make the discriminator label generated data as real
      opt.G$zero_grad()
      g.loss <- nnf_binary_cross_entropy(discriminator(generator(torch_randn(nb, latent.dim))), ones)
      g.loss$backward()
      opt.G$step()

      # 3. Update the running average of the generator's weights
      with_no_grad({
        p.ema <- generator.ema$parameters
        p <- generator$parameters
        for (k in seq_along(p)) {
          p.ema[[k]]$mul_(ema.decay)$add_(p[[k]], alpha = 1 - ema.decay)
        }
      })
    }

    # Progress check: KS distance for each column (each coordinate of W, and s)
    if (report.every > 0 && epoch %% report.every == 0) {
      ks.ema <- ks_by_column(gan_sample(generator.ema, 1e5), data)
      cat("Epoch", epoch, "- D loss:", round(d.loss$item(), 3), "- G loss:", round(g.loss$item(), 3),
          "- KS (each column):", paste(round(ks.ema, 4), collapse = ", "), "\n")
    }
  }

  generator.ema
}

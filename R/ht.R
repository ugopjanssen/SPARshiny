# Heffernan-Tawn conditional extremes -----------------------------------------------------
#
# The fitting and simulation functions below are Callum Murphy-Barltrop's code
# (https://github.com/callumbarltrop/SPAR, cond_extremes_functions.R and master_functions.R),
# copied with only formatting changes. That code is adapted from the texmex package
# (Southworth, Heffernan and Metcalfe; https://CRAN.R-project.org/package=texmex): the
# method, including the constrained fit, is texmex's, not original to SPARshiny. The ht_* wrappers at the bottom are new: they put
# the data on Laplace margins, fit one model per conditioning variable, simulate from each,
# and compute chi(q).
#
# The model (Heffernan and Tawn, 2004), on standard Laplace margins: for a conditioning
# variable X above a high threshold u, and any other variable Y,
#   Y = alpha * X + X^beta * Z,   X - u ~ Exp(1),   Z independent of X,
# with -1 <= alpha <= 1 and beta < 1. Z is estimated from the residuals of the data.

# Laplace margins (from master_functions.R) ----------------------------------------------

#' Standard Laplace quantile function: uniform -> Laplace
#' @noRd
Laplace_inverse <- function(u) {
  x <- c()
  x[u <= 0.5] <- log(2 * u[u <= 0.5])
  x[u > 0.5] <- -log(2 * (1 - u[u > 0.5]))
  x
}

#' Standard Laplace distribution function: Laplace -> uniform
#' @noRd
Laplace_cdf <- function(x) {
  u <- c()
  u[x < 0] <- exp(x[x < 0]) / 2
  u[x >= 0] <- 1 - exp(-x[x >= 0]) / 2
  u
}

# Fitting (from cond_extremes_functions.R) -----------------------------------------------

# Link functions keep alpha in (-1, 1) and beta below 1, which speeds up the fitting
#' @noRd
inv_link_func <- function(y, a, b) log((y - a) / (b - y))
#' @noRd
link_func <- function(x, a, b) (a + b * exp(x)) / (1 + exp(x))
#' @noRd
inv_link_func_2 <- function(y) log(1 - y)
#' @noRd
link_func_2 <- function(x) 1 - exp(x)

#' Negative log-likelihood of the Heffernan-Tawn model for one pair (internal)
#' @noRd
HeffTawnNegLL <- function(cond_site, other_site, par) {
  alpha <- link_func(par[1], -1, 1)
  beta <- link_func_2(par[2])
  sig <- exp(par[3])
  mu <- par[4]
  negloglik <- -sum(stats::dnorm(other_site, alpha * cond_site + mu * cond_site^beta,
                                 sig * cond_site^beta, log = TRUE))
  if (is.finite(negloglik)) negloglik else 1e10
}

#' Estimate (alpha, beta) for one pair, from several starting values (internal)
#' @noRd
HT_fit_wrapper <- function(other_data, cond_data,
                           start_values = list(c(1/2, 1/2), c(0.01, 0.01), c(-0.5, 0.2),
                                               c(0.9, 0.1), c(0.1, 0.5)),
                           max_restarts = 50) {
  fits <- lapply(start_values, function(start) {
    optim_current <- stats::optim(fn = HeffTawnNegLL, cond_site = cond_data, other_site = other_data,
                                  par = c(inv_link_func(start[1], -1, 1), inv_link_func_2(start[2]), log(1/2), 1/2),
                                  method = "BFGS", control = list(maxit = 100000))
    for (i in 1:max_restarts) {       # restart until the optimum is stable
      optim_new <- stats::optim(fn = HeffTawnNegLL, cond_site = cond_data, other_site = other_data,
                                par = optim_current$par, method = "Nelder-Mead",
                                control = list(maxit = 100000))
      converged <- abs(optim_new$value - optim_current$value) < 1e-10
      optim_current <- optim_new
      if (converged) break
    }
    if (!converged) warning("HT_fit_wrapper: objective did not stabilise within max_restarts restarts")
    optim_current
  })
  best <- fits[[which.min(sapply(fits, function(f) f$value))]]
  c(link_func(best$par[1], -1, 1), link_func_2(best$par[2]))
}

#' Fit the Heffernan-Tawn model conditioning on one variable (internal)
#' @noRd
heff_tawn_function <- function(data_laplace, cond_var, q_HT) {
  u <- Laplace_inverse(q_HT)
  data_laplace <- data_laplace[data_laplace[, cond_var] > u, ]
  non_cond_var <- (1:ncol(data_laplace))[-cond_var]
  para_estimates <- apply(as.matrix(data_laplace[, non_cond_var]), 2, HT_fit_wrapper,
                          cond_data = data_laplace[, cond_var])
  list(cond_var = cond_var, cond_data_laplace = data_laplace, u_cond_var = u,
       HT_parameter_estimates = para_estimates)
}

#' Simulate from a fitted Heffernan-Tawn model, above its threshold (internal)
#' @noRd
heff_tawn_simulation <- function(fit, nsim) {
  non_cond_var <- (1:ncol(fit$cond_data_laplace))[-fit$cond_var]
  non_cond_data <- as.matrix(fit$cond_data_laplace[, non_cond_var])
  cond_data <- as.matrix(fit$cond_data_laplace[, fit$cond_var])
  z <- sapply(1:ncol(non_cond_data), function(i)            # residuals Z = (Y - alpha X) / X^beta
    (non_cond_data[, i] - cond_data * fit$HT_parameter_estimates[1, i]) /
      cond_data^fit$HT_parameter_estimates[2, i])
  z_sim <- as.matrix(as.matrix(z)[sample(1:NROW(z), nsim, replace = TRUE), ])
  x_sim <- as.matrix(stats::rexp(nsim) + fit$u_cond_var)
  y_sim <- sapply(1:ncol(z_sim), function(i)
    z_sim[, i] * x_sim^fit$HT_parameter_estimates[2, i] + x_sim * fit$HT_parameter_estimates[1, i])
  sim_data <- matrix(NA, ncol = ncol(fit$cond_data_laplace), nrow = nsim)
  sim_data[, fit$cond_var] <- x_sim
  sim_data[, non_cond_var] <- y_sim
  sim_data
}

# Constrained fitting (from cond_extremes_functions_constrained.R) ------------------------
#
# Callum Murphy-Barltrop's constrained version, with the extra constraints of Keef,
# Papastathopoulos and Tawn (2013): the fitted conditional quantiles must not cross those of
# perfect positive or negative dependence above v. Copied with only stats:: prefixes added.
# Used by ht_fit(constrain = TRUE); slower (about 3-8 times in our tests).

#Checks whether (a,b) = (alpha,beta) satisfy the Keef et al. constraints.
#z, zpos and zneg are the (min, max) of Z = (Y - aX)/X^b, Y - X and Y + X respectively.
#Logic follows texmex::ConstraintsAreSatisfied. NA values (e.g. from b = 0 or fractional powers
#of negative numbers) mean we have strayed outside the valid region, so we return FALSE.
HT_constraints_satisfied = function(a,b,z,zpos,zneg,v){

  #Positive dependence constraint. Either the "e" case (inequality holds at the boundary v) or the
  #"o" case (the quantile curves touch at some x > v, so an extra condition is needed) must hold
  C1e = a <= min(1, 1 - b*min(z)*v^(b-1), 1 - v^(b-1)*min(z) + min(zpos)/v) &
    a <= min(1, 1 - b*max(z)*v^(b-1), 1 - v^(b-1)*max(z) + max(zpos)/v)

  C1o = a <= 1 &
    a > 1 - b*min(z)*v^(b-1) &
    a > 1 - b*max(z)*v^(b-1) &
    (1 - 1/b)*(b*min(z))^(1/(1-b))*(1-a)^(-b/(1-b)) + min(zpos) > 0 &
    (1 - 1/b)*(b*max(z))^(1/(1-b))*(1-a)^(-b/(1-b)) + max(zpos) > 0

  #Negative dependence constraint (the mirror image of the above)
  C2e = -a <= min(1, 1 + b*v^(b-1)*min(z), 1 + v^(b-1)*min(z) - min(zneg)/v) &
    -a <= min(1, 1 + b*v^(b-1)*max(z), 1 + v^(b-1)*max(z) - max(zneg)/v)

  C2o = -a <= 1 &
    -a > 1 + b*v^(b-1)*min(z) &
    -a > 1 + b*v^(b-1)*max(z) &
    (1 - 1/b)*(-b*min(z))^(1/(1-b))*(1+a)^(-b/(1-b)) - min(zneg) > 0 &
    (1 - 1/b)*(-b*max(z))^(1/(1-b))*(1+a)^(-b/(1-b)) - max(zneg) > 0

  if(any(is.na(c(C1e,C1o,C2e,C2o)))){
    return(FALSE)
  }

  return((C1e | C1o) & (C2e | C2o))
}

#Convenience wrapper: do the parameters (alpha,beta) satisfy the constraints for this pair of variables?
#Useful for checking whether fits from the unconstrained heff_tawn_function() are valid.
HT_check_constraints = function(alpha,beta,cond_site,other_site,v=10){
  z = (other_site - alpha*cond_site)/(cond_site^beta)
  return(HT_constraints_satisfied(a=alpha,b=beta,z=range(z),zpos=range(other_site - cond_site),zneg=range(other_site + cond_site),v=v))
}

#Profile negative log-likelihood for (alpha,beta). mu and sigma are replaced by the mean and sd of Z.
#Returns a large value outside the parameter space, or if constrain=TRUE and the Keef et al. constraints fail.
HT_profile_negLL = function(par,cond_site,other_site,constrain=TRUE,v=10){

  alpha = par[1]
  beta = par[2]

  big_number = 1e10

  if(alpha <= -1 | alpha >= 1 | beta >= 1){ #alpha in (-1,1), beta < 1. Same parameter space as the unconstrained code
    return(big_number)
  }

  z = (other_site - alpha*cond_site)/(cond_site^beta)
  mu = mean(z)
  sig = stats::sd(z)

  if(!is.finite(sig) | sig < 1e-10){
    return(big_number)
  }

  negloglik = -sum(stats::dnorm(other_site,alpha*cond_site + mu*(cond_site^beta),sig*(cond_site^beta),log=T))

  if(!is.finite(negloglik)){
    return(big_number)
  }

  if(constrain){
    if(!HT_constraints_satisfied(a=alpha,b=beta,z=range(z),zpos=range(other_site - cond_site),zneg=range(other_site + cond_site),v=v)){
      return(big_number)
    }
  }

  return(negloglik)
}

#Fits (alpha,beta) for one pair of variables. The constrained likelihood surface has sharp edges, so
#we run Nelder-Mead from several starting values and keep the best. Each run is restarted from its own
#solution until the objective is stable (as in HT_fit_wrapper in cond_extremes_functions.R), with a cap
#on the number of restarts so the loop cannot run forever.
HT_fit_wrapper_constrained = function(other_data,cond_data,constrain=TRUE,v=10,
                                      start_values=list(c(0.01,0.01),c(0.5,0.2),c(-0.5,0.2),c(0.9,0.1),c(0.1,0.5)),
                                      max_restarts=50,grid_starts=3){

  #The feasible region under the constraints can be a thin ridge (e.g. under asymptotic dependence) that
  #none of the fixed starting values hit. We therefore also evaluate the objective on a coarse grid and add
  #the grid_starts best feasible grid points as extra starting values. Set grid_starts=0 to switch this off.
  if(grid_starts > 0){
    grid = as.matrix(expand.grid(alpha=seq(-0.99,0.99,length.out=40),beta=seq(-1,0.95,length.out=40)))
    grid_vals = apply(grid,1,HT_profile_negLL,cond_site=cond_data,other_site=other_data,constrain=constrain,v=v)
    feasible = which(grid_vals < 1e10)
    if(length(feasible) > 0){
      best_grid = feasible[order(grid_vals[feasible])][1:min(grid_starts,length(feasible))]
      start_values = c(start_values,lapply(best_grid,function(i){as.numeric(grid[i,])}))
    }
  }

  fits = lapply(start_values,function(start){

    if(HT_profile_negLL(start,cond_site=cond_data,other_site=other_data,constrain=constrain,v=v) >= 1e10){
      return(NULL) #starting value is infeasible, skip it
    }

    optim_current = stats::optim(fn=HT_profile_negLL,par=start,cond_site=cond_data,other_site=other_data,constrain=constrain,v=v,method="Nelder-Mead",control=list(maxit=100000))

    for(i in 1:max_restarts){
      optim_new = stats::optim(fn=HT_profile_negLL,par=optim_current$par,cond_site=cond_data,other_site=other_data,constrain=constrain,v=v,method="Nelder-Mead",control=list(maxit=100000))
      converged = abs(optim_new$value - optim_current$value) < 1e-10
      optim_current = optim_new
      if(converged) break
    }
    return(optim_current)
  })

  fits = fits[!sapply(fits,is.null)]

  if(length(fits)==0){
    warning("No feasible starting values found; returning NA estimates")
    return(c(alpha=NA,beta=NA,mu=NA,sigma=NA,negLL=NA))
  }

  best = fits[[which.min(sapply(fits,function(f){f$value}))]]

  alpha = best$par[1]
  beta = best$par[2]
  z = (other_data - alpha*cond_data)/(cond_data^beta)

  return(c(alpha=alpha,beta=beta,mu=mean(z),sigma=stats::sd(z),negLL=best$value))
}

#Fits the (optionally constrained) Heffernan-Tawn model to data_laplace, conditioning on cond_var above quantile q_HT.
#Arguments match heff_tawn_function() in cond_extremes_functions.R, plus:
#  constrain - logical, impose the Keef et al. (2013) constraints? Defaults to TRUE
#  v         - value above which the constraints must hold (on the Laplace scale). Defaults to 10 as in texmex
#The output has the same structure as heff_tawn_function(). HT_parameter_estimates is a matrix with
#rows alpha, beta, mu, sigma, negLL and one column per non-conditioning variable. Rows 1-2 are alpha and beta,
#exactly as before, so heff_tawn_simulation() can be used for simulation.
heff_tawn_function_constrained = function(data_laplace,cond_var,q_HT,constrain=TRUE,v=10){

  if(!(cond_var %in% 1:ncol(data_laplace))){
    stop("cond_var must be between 1 and ncol(data_laplace)")
  }

  u = Laplace_inverse(q_HT) #obtain quantile value from Laplace distribution

  data_laplace = data_laplace[data_laplace[,cond_var] > u, ] #Extract rows where conditioning variable exceeds threshold

  if(constrain & v < max(data_laplace[,cond_var])){
    warning("v is smaller than the largest conditioning value; consider increasing v")
  }

  non_cond_var = (1:ncol(data_laplace))[-cond_var]
  para_estimates = apply(as.matrix(data_laplace[,non_cond_var]),2,HT_fit_wrapper_constrained,cond_data=data_laplace[,cond_var],constrain=constrain,v=v)

  return(list(cond_var=cond_var, cond_data_laplace=data_laplace, u_cond_var=u, HT_parameter_estimates=para_estimates, constrain=constrain, v=v))
}

# Wrappers for SPARshiny ---------------------------------------------------------------------

#' Put each column on standard Laplace margins, using its ranks
#'
#' @param X A numeric matrix.
#' @return A matrix of the same size on standard Laplace margins.
#' @export
to_laplace <- function(X) {
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  X <- as.matrix(X)
  L <- apply(X, 2, function(x) Laplace_inverse(rank(x, ties.method = "random") / (length(x) + 1)))
  colnames(L) <- colnames(X)
  L
}

#' Fit Heffernan-Tawn conditional extremes, once per conditioning variable
#'
#' The data are moved to Laplace margins with to_laplace(), then one model is fitted
#' conditioning on each variable in turn, above its q quantile.
#' @param X A numeric matrix, one column per variable.
#' @param q Quantile of the conditioning variable above which each model is fitted.
#' @param constrain Impose the Keef et al. (2013) constraints? Slower; FALSE by default.
#' @param v Value (on the Laplace scale) above which the constraints must hold. By default
#'   the larger of 10 and the largest value in the data, rounded up.
#' @return A list: fits (one per variable), L (the data on Laplace margins), q, and the
#'   marginal models used by from_laplace() to go back to the data scale.
#' @export
ht_fit <- function(X, q = 0.9, constrain = FALSE, v = NULL) {
  L <- to_laplace(X)
  if (is.null(v)) v <- max(10, ceiling(max(L)))             # the constraints must hold beyond every data point
  fits <- lapply(seq_len(ncol(L)), function(j) {
    if (constrain) heff_tawn_function_constrained(L, cond_var = j, q_HT = q, constrain = TRUE, v = v)
    else heff_tawn_function(L, cond_var = j, q_HT = q)
  })
  names(fits) <- colnames(L)
  margins <- fit_margins(X, q = q)                         # to go back to the data scale
  names(margins) <- colnames(L)
  list(fits = fits, L = L, q = q, margins = margins, constrain = constrain, v = if (constrain) v)
}

#' Simulate from each Heffernan-Tawn model in an ht_fit()
#'
#' @param ht The result of ht_fit().
#' @param n Points to simulate per model (all above that model's threshold).
#' @return A list with one matrix per conditioning variable, on Laplace margins.
#' @export
ht_simulate <- function(ht, n = 1e5) {
  lapply(ht$fits, function(f) {
    s <- heff_tawn_simulation(f, n)
    colnames(s) <- colnames(ht$L)
    s
  })
}

#' chi(q) implied by one Heffernan-Tawn model: Pr(Y above its q quantile | X above its q quantile)
#'
#' On Laplace margins both quantiles are Laplace_inverse(u). Only valid for u >= q.
#' @param sim A matrix from ht_simulate(), conditioned on column `cond`.
#' @param cond, other Column names (or numbers) of the conditioning and the other variable.
#' @param u_vec Quantile levels.
#' @noRd
ht_chi <- function(sim, cond, other, u_vec) {
  sapply(u_vec, function(u) {
    x <- Laplace_inverse(u)
    above <- sim[, cond] > x
    mean(sim[above, other] > x)
  })
}

# Back to the data scale ------------------------------------------------------------------
#
# Heffernan-Tawn simulates on Laplace margins. To go back, each variable gets the usual
# semi-parametric marginal model (Heffernan and Tawn, 2004): the empirical distribution
# below its q quantile, and a GPD fitted to the exceedances above it, so that simulated
# values can go beyond the largest observation.

#' Fit the marginal models used to go back from Laplace margins (internal)
#' @noRd
fit_margins <- function(X, q = 0.9) {
  X <- as.matrix(X)
  lapply(seq_len(ncol(X)), function(j) {
    x <- X[, j]
    thr <- stats::quantile(x, q, names = FALSE, type = 6)
    est <- evd::fpot(x, thr, model = "gpd", std.err = FALSE)$estimate
    list(x = sort(x), q = q, thr = thr, scale = est[["scale"]], shape = est[["shape"]])
  })
}

#' From Laplace margins back to the data scale, column by column
#'
#' Below the q quantile: the empirical distribution of the data. Above it: the GPD fitted
#' to that variable's exceedances.
#' @param L A matrix on standard Laplace margins, e.g. from ht_simulate().
#' @param margins The margins element of an ht_fit().
#' @return A matrix on the scale of the data given to ht_fit().
#' @export
from_laplace <- function(L, margins) {
  X <- sapply(seq_along(margins), function(j) {
    m <- margins[[j]]
    p <- Laplace_cdf(L[, j])
    x <- stats::quantile(m$x, pmin(p, m$q), names = FALSE, type = 6)   # empirical part
    hi <- p > m$q
    pe <- (p[hi] - m$q) / (1 - m$q)                                    # GPD part, above the threshold
    x[hi] <- if (abs(m$shape) < 1e-8) m$thr - m$scale * log(1 - pe) else
      m$thr + m$scale / m$shape * ((1 - pe)^(-m$shape) - 1)
    x
  })
  X <- matrix(X, ncol = length(margins))
  colnames(X) <- colnames(L)
  X
}


library(MCMCpack)
library(pbapply)
source("utils.R")

"sampleRate" <- function(model) {
  return(rgamma(1, shape = model$RATE_SHAPE, scale = model$RATE_SCALE))
}


"updateRate" <- function(model, G, Gt, rate0) {
  # aug: augmentation factor
  N_H <- nrow(G) + nrow(Gt)
  rate1 <- rgamma(1, shape = model$RATE_SHAPE + N_H, scale = 1.0/(1.0/model$RATE_SCALE + 1.0))
  log_acc <- log(1.0 - exp(-rate0)) - log(1.0 - exp(-rate1))
  
  if(log(runif(1)) < log_acc){
    return(rate1)
  } else {
    return(rate0)
  }
}


"sampleW" <- function(model, size) { 
  return(rgamma(size, shape = model$W_SHAPE))
}


#' Updating weights (W, G[,ncol(G)]) of events in G given data labels Z.
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param Z Vector of length N of integers in {1, ..., N_G}.
#' 
#' @return G with newly updated weights. Matrix of shape (N_G, dimS+2)

"updateW" <- function(model, G, Z) {
  G <- to2d(G)
  N_G <- nrow(G)
  
  if (length(Z) > 0) {
    nk = integer(N_G)
    nk[1:max(Z)] = as.integer(table(factor(Z, levels = 1:max(Z)))) # count number of existence of each label in Z.
    G[, ncol(G)] <- rdirichlet(1, nk + model$W_SHAPE) * rgamma(1, shape = model$W_SHAPE * N_G)
  }
  
  return(G)
}


#' Generate N events from mu (the measure on the product space of s (theta), t and w).
#' @param size Integer; Number of events to be generated.
#' 
#' @return events. Matrix of shape (size, dimS+2)

"sampleEvents" <- function(model, size) {
  if(size == 0) {
    return(matrix(nrow = 0, ncol = model$dimS + 2))
  }
  
  S_ <- sampleS(model, size=size)
  T_ <- runif(size)
  W_ <- sampleW(model, size)
  
  return(cbind(S_, T_, W_))
}


#' Generate Poisson events on the product space given the Poisson rate.
#' @param rate Numeric; Poisson rate.
#' @param positive Logical; If true, number of events N is sampled conditioning on N > 0.
#'
#' @return events. Matrix of shape (N, dimS+2)

"samplePoissonEvents" <- function(model, rate, positive=FALSE) {
  N = rpois(1,rate)
  if(positive) {
    while(N == 0){
      N = rpois(1,rate)
    }
  }
  
  return(sampleEvents(model, size=N))
}


#' Generating Z from the generative model given events G.
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param N Integer; number of observations. Default = 1
#' 
#' @return sampled Z

"sampleZ" <- function(G, N=1) {
  G <- to2d(G)
  W <- G[ ,ncol(G)]
  Z <- sample(nrow(G), size = N, prob = W/sum(W), replace = TRUE)
  
  return(Z)
}


#' Updating Z given locations and weights in G and the data X.
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#'
#' @return updated Z

"updateZ" <- function(model, G, X, ...) {
  G <- to2d(G)
  X <- to2d(X)
  
  if(nrow(G) == 0) { 
    stop("oops, |G| cannot be 0.") 
  }
  
  if(nrow(G) == 1) {
    return(rep(1, nrow(X))) # all X belongs to G[1,]
  }
  
  wpx <- wpX(model, G, X, ...) # w * p(x|s, cov) for (w, s) in G and x in X
  p <- t(wpx) / rowSums(t(wpx))
  
  # simulate Z[i] given p
  u <- runif(nrow(X)) # random uniform
  Z <- apply(t(apply(p, 1, cumsum)) > u, 1, function(x) which.max(x)) # pick the cluster when cumsum first exceeds u
  
  return(Z)
}


#' @param G
#' @param Z
#' @param N
#' 
#' @return 

"sampleX" <- function(model, G, Z=NULL, N=NULL) {
  G = to2d(G)
  
  if(is.null(Z)) {
    Z = sampleZ(G, N)
  }
  
  X = matrix(nrow = length(Z), ncol = model$dimX)
  nk = as.integer(table(factor(Z, levels = 1:max(Z)))) # number of existence of [1, ..., N_G] in Z.
  
  for(k in unique(Z)) {
    Xg = sampleXk(model, s=G[k,1:(ncol(G)-2)], nk=nk[k], k=k)
    X[Z==k, ] = Xg
  }
  
  return(X)
}


#' The matrix of w*p(x|s, paras) for (w,s) in G and x in X.
#' Note that w is the unnormalized weights in G.
#' 
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param X Matrix of shape (N, dimX) or Vector of length N when dim_x = 1
#' @param ... additional arguments passed to wpX_k()
#' 
#' @return w*p(x|s, paras) for (w,s), Matrix of shape (N_G, N)

"wpX" <- function(model, G, X, ...) {
  G = to2d(G)
  X = to2d(X,col_vec = TRUE)
  N_G = nrow(G)
  N = nrow(X)
  wpX = matrix(0, nrow = N_G, ncol = N)
  for(k in 1:N_G) {
    wpX[k,] = wpX_k(model, g=G[k,], X=X, k=k, ...)
  }
  
  return(wpX)
}


#' The log likelihood of x given G, x in X
#'
#' @param X Matrix of shape (N, dim_x) or Vector of length N when dim_x = 1.
#' Not required if wpx is provided.
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2); 
#' will be ignored if wpx is provided.
#' @param wpX Matrix; matrix of (unnormalized) weighted likelihood w*p(x|s,...)
#' for (w,s) in G and x in X. if None, will be calculated from X, G
#' (and additional parameters).
#'
#' @return ln p(x|G), x in X

"lnpXs" <- function(model, X, G, wpX=NULL, ...) {
  G = to2d(G)
  X = to2d(X,col_vec = TRUE)
  if(is.null(wpX)) {
    wpX = wpX(model, G, X, ...)
  }
  res = log(colSums(wpX)) - log(sum(G[ ,ncol(G)])) # normalized (sum over events in G)
  
  return(res)
}


#' The log likelihood of X given G (and Z if Z is provided)
#' 
#' @param X Matrix of shape (N, dim_x) or Vector of length N when dim_x = 1.
#' Not required if wpx is provided.
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2); 
#' will be ignored if wpx is provided.
#' @param wpX Matrix; matrix of (unnormalized) weighted likelihood w*p(x|s,...) for
#' (w,s) in G and x in X. if None, will be calculated from X, G (and additional parameters).
#'
#' @return ln p(X|G) = sum(ln p(x|G), x in X)

"lnpX" <- function(model, X, G, wpX = NULL, ...) {
  return(sum(lnpXs(model, X=X, G=G, wpX=wpX, ...)))
}


#' Posterior Density Grid (optional)

"post_density_grid" <- function(model, Gs, parms = NULL, delta = 0.05,
                                limits = NULL, show_pbar = TRUE) {
  
  if (model$dimS > 2) { stop("dim(S) > 2 is not supported.") }
  
  if (length(Gs) == 0) { stop("No posterior samples in Gs.") }
  
  if (infer_parm(model) && (is.null(parms) || length(parms) == 0)) {
    stop("Non-locational parameters (parms) not provided.")
  }
  
  if (is.null(limits)) { limits <- model$limits }
  
  if (is.null(limits)) { stop("Grid limits not specified.") }
  
  if (length(limits) == 1) { limits <- c(-limits, limits) }
  
  grid <- seq(limits[1], limits[2] - delta, by = delta)
  
  if (model$dimS == 1) {
    dens <- matrix(0, nrow = length(grid), ncol = length(Gs))
    grid <- to2d(grid, col_vec = TRUE)
  } else if (model$dimS == 2) {
    
    if (length(limits) == 2) {
      x_vals <- grid; y_vals <- grid;
      grid <- expand.grid(x = x_vals, y = y_vals)
    } else if (length(limits) == 4) {
      x_vals <- grid
      y_vals <- seq(limits[3], limits[4] - delta, by = delta)
      grid <- expand.grid(x = x_vals, y = y_vals)
    } else {
      stop("limits not recognized.")
    }
    
    dens <- array(0, dim = c(length(x_vals), length(y_vals), length(Gs)))
  }
  
  for (k in seq_along(Gs)) {
    Cov <- if (infer_parm(model)) parms[[k]] else NULL
    dens_k <- density_grid(model = model, grid = grid, G = Gs[[k]], Cov = Cov)
    
    if (model$dimS == 1) {
      dens[, k] <- dens_k
    } else if (model$dimS == 2) {
      dens[,,k] <- matrix(dens_k, nrow = length(x_vals), ncol = length(y_vals))
    }
  }
  
  return(list(grid = grid, dens = dens))
}


"post_density_grid_BiVonMises" <- function(model, Gs, parms = NULL, delta = 0.05, 
                                           limits = NULL, show_pbar = TRUE) {
  if(model$dimS > 2) {
    stop("dim(S) > 2 is not supported.")
  }
  
  if(length(Gs) == 0) {
    stop("No posterior samples in Gs.")
  }
  
  if(infer_parm(model) && (is.null(parms) || length(parms) == 0)) {
    stop("Non-locational parameters (parms) not provided.")
  }
  
  if(is.null(limits)) {
    limits = model$limits
  }
  
  if(is.null(limits)) {
    stop("Plot limits not specified")
  }
  
  if(!is.list(limits) && !is.vector(limits)) {
    limits <- c(-limits, limits)
  }
  
  grid = seq(limits[1], limits[2] - delta, by = delta)
  
  if(model$dimS == 1) {
    dens = array(0, dim = c(dim(grid),length(Gs)))
  } else { # model$dimS == 2:
    if(length(limits) == 2) {
      x_vals = y_vals = grid;
      grid <- expand.grid(x = x_vals, y = y_vals)
    } else if(length(limits) == 4) {
      x_vals = grid; y_vals = seq(limits[3], limits[4] - delta, by = delta);
      grid <- expand.grid(x = x_vals, y = y_vals)
    } else {
      stop("limits not recognized.")
    }
    dens = array(0, dim = c(length(x_vals),length(y_vals),length(Gs)))
  }
  
  for(k in seq(length(Gs))) {
    Kappa = if (infer_parm(model)) parms[[k]] else NULL
    dens[,,k] = matrix(density_grid(model = model, grid = grid, G = Gs[[k]], Kappa = Kappa),
                       nrow = length(x_vals), ncol = length(y_vals))
  }
  
  return(list(grid = grid, dens = dens))
}
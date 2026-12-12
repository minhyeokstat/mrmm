
library(mvtnorm)
library(MCMCpack)
library(abind)
# source("thin.R")
# source("model/models.R")

"Gaussian" <- function(dim, cov=NULL, infer_cov = TRUE, DEFAULT_COV = NULL,
                       LOC_MEAN = NULL, LOC_COV = NULL, COV_DF = NULL,
                       COV_SCALE = NULL, RATE_SHAPE = NULL, RATE_SCALE = NULL, W_SHAPE = NULL) {
  
  if(infer_cov && !is.null(cov)) {
    infer_cov = FALSE
  }
  
  if(!infer_cov && is.null(cov)) {
    cov = if(is.null(DEFAULT_COV)) diag(dim) else DEFAULT_COV
  }
  
  out <- list()
  out$DEFAULT_COV = if(is.null(DEFAULT_COV)) diag(dim) else DEFAULT_COV  # default within cluster cov
  out$LOC_MEAN    = if(is.null(LOC_MEAN)) numeric(dim) else LOC_MEAN     # mean of Gaussian prior on S
  out$LOC_COV     = if(is.null(LOC_COV)) 10 * diag(dim) else LOC_COV     # covariance of Gaussian prior on S
  out$COV_DF      = if(is.null(COV_DF)) dim else COV_DF                  # df of invWishart prior on cov
  out$COV_SCALE   = if(is.null(COV_SCALE)) diag(dim) else COV_SCALE      # scale of invWishart prior on cov
  out$dim         = dim
  out$dimS        = dim
  out$dimX        = dim
  out$infer_cov   = infer_cov
  out$cov         = cov
  out$RATE_SHAPE  = ifelse(is.null(RATE_SHAPE), 1.0, RATE_SHAPE)          # shape of gamma prior on rate
  out$RATE_SCALE  = ifelse(is.null(RATE_SCALE), 1.0 / 0.1, RATE_SCALE)    # scale of gamma prior on rate
  out$W_SHAPE     = ifelse(is.null(W_SHAPE), 1.0, W_SHAPE)                # shape of gamma prior on weights (scale = 1.0)
  
  return(out)
}


#' Metric and parameters for the space

"pdist" <- function(model, S1, S2) {
  if(ncol(S1) != model$dimS || ncol(S2) != model$dimS) {
    stop("Dimension of the model doesn't match the data.")
  }
  
  distances <- proxy::dist(S1, S2, method = "euclidean")
  
  return(distances)
}


#' Events

"sampleS" <- function(model, size) {
  S = rmvnorm(size, mean = model$LOC_MEAN, sigma = model$LOC_COV)
  if(model$dimS == 1 || size == 1){
    S = matrix(S, nrow = size)
  }
  
  return(S)
}


#' proposing location (s) of g given data assigned to it, Xg.
#' Returns g with proposed s

"proposeSk" <- function(model, s, Xk, k=NULL, Cov=NULL) {
  ln_ratio = 0
  nk = nrow(Xk)
  
  if(nk == 0) {
    return(list(sampleS(model, size=1), ln_ratio))
  } else {
    cov = if(infer_parm(model)) Cov[,,k] else model$cov
    cov0_inv = solve(model$LOC_COV)
    cov_inv = solve(cov)
    Xg_bar = colMeans(Xk)
    post_cov = solve(cov0_inv + nk * cov_inv)
    post_mean = post_cov %*% (cov0_inv %*% model$LOC_MEAN + nk * (cov_inv %*% Xg_bar))
    return(list(rmvnorm(1, mean=post_mean, sigma=post_cov), ln_ratio))
  }
}


#' Generating X from the generative model given cluster g, size, and cluster 
#' label k if inferring additional parameters.
#' @param s Vector of length (dimS+2)
#' @param nk
#' @param k
#' @param Cov Array of shape (dimX, dimX, N_G); cov for each cluster, default is None
#' 
#' @return sampled Xg; Matrix of shape (size, dimX)

"sampleXk" <- function(model, s, nk, k=NULL, Cov=NULL) {
  Xg = rmvnorm(nk, mean = s, sigma = if (infer_parm(model)) Cov[,,k] else model$cov)
  if(nk == 1) {
    Xg = to2d(Xg)
  }
  if(model$dimX == 1) {
    Xg = matrix(Xg, ncol=1)
  }
  
  return(Xg)
}


#' Calculate the (unnormalized) weighted likelihood of x|g, cov for each x in X
#' @param g
#' @param X
#' @param k
#' @param Cov cov for each cluster, Array of shape (d, d, N_G); will be ignored if wpx is provided.
#'
#' @return

"wpX_k" <- function(model, g, X, k=NULL, Cov=NULL) {
  return(g[length(g)] * dmvnorm(X, mean=g[1:(length(g)-2)], sigma = if(infer_parm(model)) to2d(Cov[,,k]) else model$cov))
}


#---------------------------------------------------------
#' Additional Parameters

"infer_parm" <- function(model) {
  return(model$infer_cov)
}


"imputeParm" <- function(model, G, Gt, Ft, Cov=NULL) {
  if (infer_parm(model)) {
    Cov_new <- abind(
      Cov,
      sampleCov(model, size = nrow(Gt)),
      sampleCov(model, size = nrow(Ft)), along = 3
    )
    return(Cov_new)
  } else {
    return(NULL)
  }
}


"subsetParm" <- function(model, indices, Cov=NULL) {
  if(infer_parm(model)) {
    return(Cov[, , indices, drop=FALSE])
  } else {
    return(NULL)
  }
}


"sampleParm" <- function(model, G) {
  G = to2d(G)
  
  if(infer_parm(model)) {
    return(to3d(sampleCov(model, size=nrow(G))))
  } else {
    return(NULL)
  }
}


"updateParm" <- function(model, G, X, Z, ...) {
  if(infer_parm(model)) {
    return(to3d(updateCov(model, G=G, X=X, Z=Z)))
  } else {
    return(NULL)
  }
}


#' Generating Cov corresponding to events in G (or given number of events N_G)
#' 
#' @param size Integer; number of events. Default = 1
#' @return sampled Cov, Array of shape (dimX, dimX, N_G)

"sampleCov" <- function(model, size=1) {
  if (size != 0) {
    return(to3d(replicate(size, riwish(model$COV_DF, model$COV_SCALE))))
  } else {
    return(NULL)
  }
}


#' Update Cov
#' 
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2) when N_G = 1
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#' @param Z Vector of length N of int in {1,...,N_G}.
#' 
#' @return updated Cov

"updateCov" <- function(model, G, X, Z) {
  G = to2d(G)
  X = to2d(X)
  
  Cov = array(0, dim = c(model$dimX, model$dimX, nrow(G)))
  for(k in seq(nrow(G))) {
    g = G[k,]
    nk = sum(Z == k)
    if(nk == 0) {
      df = model$COV_DF
      scale = model$COV_SCALE
    } else {
      Xg_c = sweep(X[Z==k,,drop=FALSE], 2, g[1:(length(g)-2)], '-')
      df = model$COV_DF + nrow(Xg_c)
      scale = model$COV_SCALE + t(Xg_c)%*%Xg_c
    }
    
    Cov[,,k] = riwish(df, scale)
  }
  
  return(Cov)
}


#' Posterior Density Grid (optional)

"limits" <- function(model) {
  return(c(-max(model$LOC_COV), max(model$LOC_COV)))
}


"density_grid" <- function(model, grid, G, Cov=NULL) {
  dens = NULL
  for(k in seq(nrow(G))) {
    g = G[k,]
    cov = if(infer_parm(model)) to2d(Cov[,,k]) else model$cov
    dens = rbind(dens, g[length(g)] * dmvnorm(grid, mean = g[1:(length(g)-2)], sigma = cov))
  }
  
  return(colSums(dens) / sum(G[,ncol(G)]))
}


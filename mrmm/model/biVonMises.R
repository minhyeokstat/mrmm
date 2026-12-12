

library(circular)
library(matrixStats)

# source("thin.R")
# source("model/models.R")


"BiVonMises" <- function(kappa=NULL, infer_kappa=TRUE, DEFAULT_KAPPA=NULL, LOC_MEAN=NULL,
                         LOC_KAPPA=NULL, KAPPA_SHAPE=NULL, KAPPA_SCALE=NULL, RATE_SHAPE=NULL,
                         RATE_SCALE=NULL, W_SHAPE=NULL) {
  # range: [-pi, pi) x [-pi, pi)
  
  out <- list()
  out$LOC_MEAN      = if (is.null(LOC_MEAN)) numeric(2) else LOC_MEAN        # mean angle of the prior vM on S
  out$LOC_KAPPA     = if (is.null(LOC_KAPPA)) rep(0.01, 2) else LOC_KAPPA    # kappa of the prior vM on S
  out$KAPPA_SHAPE   = if (is.null(KAPPA_SHAPE)) 10 else KAPPA_SHAPE          # a for Bessel Exp prior on kappa
  out$KAPPA_SCALE   = if (is.null(KAPPA_SCALE)) 1 else KAPPA_SCALE           # b for Bessel Exp prior on kappa
  out$DEFAULT_KAPPA = if (is.null(DEFAULT_KAPPA)) rep(10, 2) else DEFAULT_KAPPA
  
  if (infer_kappa && !is.null(kappa)) { infer_kappa = FALSE }
  if (is.null(kappa) && !infer_kappa) { kappa = out$DEFAULT_KAPPA }
  if (!is.null(kappa) && !is.vector(kappa)) { kappa = as.vector(kappa) }
  
  out$limits      = c(-pi,pi)
  out$dimS        = 2
  out$dimX        = 2
  out$infer_kappa = infer_kappa
  out$kappa       = kappa
  out$RATE_SHAPE  = if (is.null(RATE_SHAPE)) 1.0 else RATE_SHAPE          # shape of gamma prior on rate
  out$RATE_SCALE  = if (is.null(RATE_SCALE)) 1.0 / 0.1 else RATE_SCALE    # scale of gamma prior on rate
  out$W_SHAPE     = if (is.null(W_SHAPE)) 1.0 else W_SHAPE                # shape of gamma prior on weights (scale = 1.)
  
  return(out)
}


#-------------------------------------------------------------------------------
#' Metric and parameters for the space

"pdist" <- function(model, S1, S2) {
  if(ncol(S1) != model$dimS || ncol(S2) != model$dimS) {
    stop("Dimension of the model (2-d) doesn't match the data.")
  }
  
  "cir_dist2" <- function(s1, s2) { # 1-dim squared distance between directions
    d2 = proxy::dist(matrix(s1,ncol=1),matrix(s2,ncol=1),method="euclidean")^2
    idx = which(d2 > pi^2, arr.ind = TRUE)
    d2[idx] = (s1[idx[,1]] - s2[idx[,2]] - 2.0 * sign(s1[idx[,1]]) * pi)^2
    
    return(d2)
  }
  
  d2_1 = cir_dist2(S1[, 1], S2[, 1])
  d2_2 = cir_dist2(S1[, 2], S2[, 2])
  
  return(sqrt(d2_1 + d2_2))
}


#-------------------------------------------------------------------------------
#' Events

"sampleS" <- function(model, size) {
  mu = model$LOC_MEAN + pi; kappa = model$LOC_KAPPA;
  S = sapply(seq(model$dimS), function(i) 
    as.vector(rvonmises(size, mu = circular(mu[i], units="radians"), kappa = kappa[i]))) - pi
  if (size == 1) { S = to2d(S) }
  
  return(S)
}


"proposeSk" <- function(model, s, Xk, k=NULL, Kappa=NULL) {
  ln_ratio = 0.0
  
  if(nrow(Xk) == 0) {
    return(list(sampleS(model, size=1), ln_ratio))
  } else {
    kappa = if (infer_parm(model)) Kappa[k,] else model$kappa
    cos_n = kappa * colSums(cos(Xk))
    sin_n = kappa * colSums(sin(Xk))
    kappa_n = sqrt(cos_n^2 + sin_n^2)
    mu_n = atan(sin_n / cos_n) + (cos_n < 0.0) * (sign(sin_n) * pi) + pi # recover mu from cos & sin
    S = sapply(seq(model$dimS), function(i) 
      as.vector(rvonmises(1, mu = circular(mu_n[i], units="radians"), kappa = kappa_n[i]))) - pi
    
    return(list(to2d(S), ln_ratio))
  }
}


#-------------------------------------------------------------------------------
#' Data

"sampleXk" <- function(model, s, nk, k=NULL, Kappa=NULL) {
  mu = s + pi;
  kappa = if (infer_parm(model)) Kappa[k,] else model$kappa
  Xg = sapply(seq(model$dimX), function(i) 
    as.vector(rvonmises(nk, mu = circular(mu[i], units="radians"), kappa = kappa[i]))) - pi
  if (nk == 1) { Xg = to2d(Xg) }
  
  return(Xg)
}


"wpX_k" <- function(model, g, X, k=NULL, Kappa=NULL) {
  # pdf = 1.0/(2.0 * pi * iv(0, kappa)) * exp(kappa * cos(X-g[:-2]))
  X = X + pi
  mu = g[1:(length(g)-2)] + pi
  kappa = if (infer_parm(model)) Kappa[k,] else model$kappa
  dens = rowProds(sapply(seq(model$dimX), function(i) {
    dvonmises(X[,i], mu = circular(mu[i], units = "radians"), kappa = kappa[i])
  }))
  
  return(g[length(g)] * dens)
}


#-------------------------------------------------------------------------------
#' Additional Parameters

"infer_parm" <- function(model) {
  return(model$infer_kappa)
}


"imputeParm" <- function(model, G, Gt, Ft, Kappa=NULL) {
  if (infer_parm(model)) {
    Kappa_new = rbind(
      Kappa,
      sampleKappa(model, size = nrow(Gt)),
      sampleKappa(model, size = nrow(Ft))
    )
    return(Kappa_new)
  } else {
    return(NULL)
  }
}


"subsetParm" <- function(model, indices, Kappa=NULL) {
  if (infer_parm(model)) {
    return(Kappa[indices, , drop=FALSE])
  } else {
    return(NULL)
  }
}


"sampleParm" <- function(model, G) {
  G = to2d(G)
  
  if (infer_parm(model)) {
    return(sampleKappa(model, size=nrow(G)))
  } else {
    return(NULL)
  }
}


"updateParm" <- function(model, G, X, Z, ...) {
  if (infer_parm(model)) {
    return(updateKappa(model, G=G, X=X, Z=Z,...))
  } else {
    return(NULL)
  }
}


#' Generating Kappas corresponding to events
#' 
#' @param size Integer; number of events. Default = 1
#' @return sampled Kappa, Array of shape (dimX, dimX, N_G)

"sampleKappa" <- function(model, size=1) {
  Kappas = sapply(seq(model$dimX), function(i) 
    rgamma(size, shape=model$KAPPA_SHAPE, scale=model$KAPPA_SCALE))
  if (size == 1) { Kappas = to2d(Kappas) }
  
  Kappas = if (size >= 1) Kappas else NULL
  
  return(Kappas)
}


#' Update Kappa using rejection sampling
#' 
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2) when N_G = 1
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#' @param Z Vector of length N of int in {1,...,N_G}.
#' @param Kappa
#' 
#' @return updated Kappa

"updateKappa" <- function(model, G, X, Z, Kappa) {
  G = to2d(G)
  X = to2d(X)
  
  for (k in seq(nrow(G))) {
    g = G[k, ]
    nk = sum(Z == k)
    kappa = as.vector(sampleKappa(model, size=1)) # proposed kappa
    
    if (nk == 0) {
      accept = rep(TRUE, model$dimX)
    } else {
      Xg = X[Z==k,,drop=FALSE] + pi
      mu = g[1:(length(g)-2)] + pi
      lnp1 = sapply(seq(model$dimX), function(i) {
        sum(dvonmises(Xg[,i], mu = circular(mu[i], units="radians"), kappa=kappa[i], log=TRUE))
      })
      lnp0 = sapply(seq(model$dimX), function(i) {
        sum(dvonmises(Xg[,i], mu = circular(mu[i], units="radians"), kappa=Kappa[k,i], log=TRUE))
      })
      accept = ((log(runif(model$dimX)) - (lnp1 - lnp0)) < 0.0)
    }
    Kappa[k, accept] = kappa[accept]
  }
  
  return(Kappa)
}


#' Posterior Density Grid (optional)

"limits" <- function(model) {
  return(c(-pi, pi))
}


"density_grid" <- function(model, grid, G, Kappa=NULL) {
  dens = NULL
  grid = grid + pi
  for(k in seq(nrow(G))) {
    g = G[k,]
    mu = g[1:(length(g)-2)] + pi
    kappa = if(infer_parm(model)) Kappa[k,] else model$kappa
    density = rowProds(sapply(seq(ncol(grid)), function(i) {
      dvonmises(grid[,i], mu = circular(mu[i], units = "radians"), kappa = kappa[i])
    }))
    
    dens = rbind(dens, g[length(g)] * density)
  }
  
  return(colSums(dens) / sum(G[,ncol(G)]))
}


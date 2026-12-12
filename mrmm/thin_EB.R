
source("utils.R")
library(ggplot2)
library(tidyr)
library(dplyr)
library(viridis)
library(RColorBrewer)
library(patchwork)
library(rarefun)

"eta.kde" <- function(X) {
  dists <- proxy::dist(X, X, method = "euclidean")
  pair_dist <- dists[upper.tri(dists)]
  fit_kde <- density(pair_dist)
  local_minima <- which(diff(sign(diff(fit_kde$y))) > 0) + 1
  eta_EBs <- fit_kde$x[local_minima]
  eta_EB <- min(eta_EBs)
  
  return(list(eta = eta_EB, etas = eta_EBs))
}


"cir_dist2" <- function(s1, s2) { # 1-dim squared distance between directions
  d2 = proxy::dist(matrix(s1,ncol=1),matrix(s2,ncol=1),method="euclidean")^2
  idx = which(d2 > pi^2, arr.ind = TRUE)
  d2[idx] = (s1[idx[,1]] - s2[idx[,2]] - 2.0 * sign(s1[idx[,1]]) * pi)^2
  
  return(d2)
}


"eta.kde.torus" <- function(X) {
  d2_1 = cir_dist2(X[, 1], X[, 1])
  d2_2 = cir_dist2(X[, 2], X[, 2])
  dists = sqrt(d2_1 + d2_2)
  pair_dist <- dists[upper.tri(dists)]
  fit_kde <- density(pair_dist)
  local_minima <- which(diff(sign(diff(fit_kde$y))) > 0) + 1
  eta_EBs <- fit_kde$x[local_minima]
  eta_EB <- min(eta_EBs)
  
  return(list(eta = eta_EB, etas = eta_EBs))
}


"eta.kmeans" <- function(X, Cmax=10, alpha=0.5, eps=0.05) {
  X = to2d(X, col_vec=T)
  cutoff = nrow(X)*eps
  out = lapply(2:Cmax, function(c) kmeans(X, centers=c, nstart=100))
  
  min_dists <- NULL
  for (i in 1:(Cmax-1)) {
    center <- out[[i]]$centers
    size <- out[[i]]$size
    theta <- center[size>cutoff, ]
    dists <- proxy::dist(theta, theta, method = "euclidean")
    pair_dist <- dists[upper.tri(dists)]
    min_dists <- c(min_dists, min(pair_dist))
  }
  # idx <- which.min(diff(min_dists))
  # eta <- alpha*(min_dists[idx])+(1-alpha)*(min_dists[idx+1])
  
  idx <- kneedle(x=1:(Cmax-1), y=min_dists, decreasing=TRUE, concave=FALSE,
    sensitivity=1)[1]
  eta <- alpha*(min_dists[idx-1])+(1-alpha)*(min_dists[idx])
  
  return(list(eta=eta, min_dists=min_dists))
}


"eta.kmeans.torus" <- function(X, Cmax=10, alpha=0.5, eps=0.05) {
  X <- as.matrix(X)
  X <- (X + pi) %% (2*pi)
  
  cutoff <- nrow(X)*eps
  out <- lapply(2:Cmax, function(c)
    ClusTorus::kmeans.torus(X, centers=c, nstart=10))
  
  min_dists <- NULL
  for (i in 1:(Cmax-1)) {
    center <- out[[i]]$centers
    size <- out[[i]]$size
    theta <- center[size > cutoff, , drop=FALSE]
    
    if (nrow(theta) < 2) {
      min_dists <- c(min_dists, NA_real_)
      next
    }
    
    dists <- as.matrix(ClusTorus::ang.pdist(theta))
    pair_dist <- dists[upper.tri(dists)]
    min_dists <- c(min_dists, min(pair_dist))
  }
  
  drops <- -diff(min_dists)
  drops[!is.finite(drops)] <- -Inf
  
  if (!any(is.finite(drops))) {
    stop("No valid distance-drop candidates.")
  }
  
  # idx <- which.max(drops)
  # eta <- alpha*min_dists[idx] + (1-alpha)*min_dists[idx+1]
  
  idx <- kneedle(x=1:(Cmax-1), y=min_dists, decreasing=TRUE, concave=FALSE,
                 sensitivity=1)[1]
  eta <- alpha*(min_dists[idx-1])+(1-alpha)*(min_dists[idx])
  
  return(list(eta=eta, min_dists=min_dists))
}



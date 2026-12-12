
source("model/models.R")
source("utils.R")

#' Cluster assignment is acquired by minimizing the Binder loss
#' see 
#' - Lau, John W., and Peter J. Green. "Bayesian model-based clustering 
#' procedures." Journal of Computational and Graphical Statistics 16.3 (2007) : 
#' 526-558.
#' - BINDER, D. A. (1978). Bayesian cluster analysis. Biometrika, 65(1), 31-38.
#' doi:10.1093/biomet/65.1.31
#' 
#' @param Zs List; posterior samples of cluster assignments
#' @param it0 Integer; number of iterations used to estimate rho, default to be the first 
#' half.
#' @param K Numeric; a/(a+b). See (4.1) in Lau and Green, 2007.
#' 
#' @return Zh, estimated cluster assignment
#' 

"partition" <- function(Zs, it0 = NULL, K=0.5) {
  
  if (is.null(it0)) {
    it0 <- length(Zs) %/% 2
  }
  
  Cs <- lapply(Zs, function(Z) {
    outer(Z, Z, FUN = "==")
  })
  
  rho <- Reduce("+", Cs[1:it0]) / it0
  loss <- numeric(length(Zs) - it0)
  
  for (i in seq(it0+1, length(Zs))) {
    mat <- Cs[[i]] * (rho - K)
    loss[i-it0] <- sum(mat[upper.tri(mat)])
  }
  
  return(Zs[[which.max(loss) + it0]])
}






#' Compute the posterior mean likelihood of X given posterior samples Gs.
#' 
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#' @param Gs List; list of G which is Matrix of shape (N_G, dimS+2) or Vector of length dimS+2
#' @param model model
#' @param parms List; list of non-locational parameters
#' 
#' @return the posterior mean likelihood.

"lnpX_mean" <- function(X, Gs, model=Model, parms = NULL) {
  X = to2d(X, col_vec=TRUE)
  lnpXs = numeric(length(Gs))
  for(it in 1:length(Gs)) {
    lnpXs[it] = lnpX(model=model, X=X, G=Gs[[it]], wpX=NULL, if (is.null(parms)) NULL else parms[[it]])
  }
  m = max(lnpXs)
  res = log(sum(exp(lnpXs - m))) + m - log(length(Gs))
  
  return(res)
}


#' Estimate the log pseudo marginal likelihood (LPML) of X given
#' posterior samples.
#' To compute with one MCMC chain, see
#' - Lewis, Paul O., et al. "Posterior predictive Bayesian phylogenetic
#' model selection." Systematic biology 63.3 (2014): 309-321.
#' 
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#' @param Gs List; list of G which is Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param Zs List;
#' @param model model
#' @param parms List;
#' 
#' @return estimated LPML.

"LPML" <- function(X, Gs, model=Model, Zs = NULL, parms = NULL) {
  if(infer_parm(model) && is.null(parms)) {
    stop("model parameters are not provided.")
  }
  
  lnpXs = matrix(0, nrow=length(Gs), ncol=nrow(to2d(X,col_vec = TRUE)))
  for(it in 1:length(Gs)) {
    G = Gs[[it]]
    Z = if(is.null(Zs)) NULL else Zs[[it]]
    lnpXs[it,] = lnpXs(model=model, X=X, G=G, wpX=NULL, if (is.null(parms)) NULL else parms[[it]])
  }
  
  # log conditional predictive ordinates
  m = apply(lnpXs, 2, min)
  lnCPO = log(length(Gs)) + m - log(colSums(exp(t(m - t(lnpXs))))) # need revising
  
  return(sum(lnCPO))
}



















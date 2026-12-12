
#' Thinning Kernel
#' 
#' @param pdist Function; Pairwise distances (mrmm.model.pdist)
#' @param kernel Character; Thinning kernel
#' @param thin (or eta) Numeric; Thinning parameter
#' @param lengthscale Numeric; The lengthscale parameter for squared-exponential kernel.
#' Ignored if THIN is specified.
#' @param radius Numeric; The thinning radius for either hardcore or probabilistic kernel.
#' Ignored if THIN is specified.
#' @param prob Numeric; The thinning probability, serves as part of the thinning parameters 
#' in probabilistic kernel.
#' @param SHAPE, SCALE (RATE) Numeric; The shape, scale (or rate) of the Gamma prior for
#' the thinning parameter.

"Thin" <- function(pdist, kernel = "hardcore", thin = NULL, eta = NULL,
                   lengthscale = NULL, radius = NULL, prob = 1.0,
                   SHAPE = 4.0, SCALE = 2.0, RATE = NULL) {
  
  if (!(kernel %in% c("hardcore", "probabilistic", "squared-exponential"))) {
    stop("Kernel not recognized")
  }
  
  if (kernel == "probabilistic") {
    if(!(prob > 0.0 && prob < 1.0)) {
      stop("Invalid thinning probability for probabilistic thinning")
    }
  }
  
  # eta as alias for thin
  if (!is.null(thin) && !is.null(eta)) {
    if(thin != eta) {
      stop("Conflict in setting THIN and ETA differently, only one is needed")
    }
  } else if (!is.null(eta)) {
    thin <- eta
  }
  
  out <- list()
  out$pdist  = pdist
  out$kernel = kernel
  out$thin   = if(is.null(thin)) { if(kernel == "squared-exponential") lengthscale else radius } else { thin }
  out$prob   = if(kernel == "hardcore") 1.0 else prob
  out$shape  = SHAPE
  out$scale  = if(is.null(RATE)) SCALE else 1.0 / RATE
  
  return(out)
}


#' Evaluate the thinning kernel between locations S1 and S2

"K" <- function(thin, model, S1, S2) {
  if (is.null(thin$thin)) {
    stop("Thinning parameter not specified.")
  }
  
  if (thin$kernel == "squared-exponential") {
    if (thin$thin == 0.0) {
      return(matrix(0, nrow = length(S1), ncol = length(S2)))
    } else {
      return(exp(-thin$pdist(model, S1, S2)^2 / (2 * thin$thin)))
    }
  } else {
    return((thin$pdist(model, S1, S2) < thin$thin) * 1.0 * thin$prob)
  }
}


#' Compute difference in log prior density (or log density ratio) of
#' new_eta and current_eta
#' @param new Numeric; proposed thinning parameter eta
#' @param curr Numeric; current thinning parameter 
#'
#' @return difference in log densities

"delta_lnp" <- function(thin, new, curr = NULL) {
  if (is.null(curr)) { curr <- thin$thin }
  
  return((thin$shape - 1.0) * (log(new) - log(curr)) - ((new - curr) / thin$scale))
}


#' Sample thinning parameters from the prior
#' @param inplace Logical;
#'
#' @return sampled thinning parameter

"sample_eta" <- function(thin, inplace = FALSE) {
  # prior random number generator of eta
  eta <- rgamma(1, shape = thin$shape, scale = thin$scale)
  if (inplace) { thin$thin <- eta }
  
  return(list(eta = eta, thin = thin))
}


#' Propose eta
#' @param m Numeric; The minimum separation
#' @param M Numeric; The maximum separation
#' @param inplace Logical;
#'
#' @return proposed thinning parameter eta, change of prior ln p(eta)

"propose_eta" <- function(thin, m = 0.0, M = NULL, inplace = TRUE) {
  m <- ifelse(m < 0.0, 0.0, m)
  
  if (is.null(M) || M <= m) {
    # if the min and max separation are not provided, propose from the prior
    temp = sample_eta(thin, inplace=inplace)
    return(list(eta = temp$eta, delta_lnp = 0.0, thin = temp$thin))
  } else {
    if (thin$kernel == "hardcore") {
      # propose uniformly between min & max separation
      res.eta <- runif(1, min = m, max = M)
      res.delta_lnp <- delta_lnp(thin, res.eta)
    } else {
      # propose with a gamma distribution with specified mean & std
      mean <- (m + 2 * M) / 3
      std <- M - m
      shape <- mean^2 / std
      scale <- std / mean
      # convert to shape and scale parm of proposal gamma distr.
      res.eta <- rgamma(1, shape = shape, scale = scale)
      res.delta_lnp <- ((shape - 1.0) * (log(thin$thin) - log(res.eta)) - ((thin$thin - res.eta) / scale) + 
                          delta_lnp(thin, res.eta))
    }
    
    if (inplace) { thin$thin <- res.eta }
    
    return(list(eta = res.eta, delta_lnp = res.delta_lnp, thin = thin))
  }
}


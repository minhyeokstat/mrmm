
source("model/models.R")
source("thin.R")
source("utils.R")

#-------------------------------------------------------------------------------
#' SHADOWING EFFECTS & MATERN

#' Computing pairwise kernel values (thinning prob.) between event(s) in G1 and G2.
#' 
#' @param G1 Matrix of shape (N_G1, dimS+2) or Vector of length (dimS+2)
#' @param G2 Matrix of shape (N_G2, dimS+2) or Vector of length (dimS+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return thinning kernel, the same shape & type with dist

"kernelMat" <- function(G1, G2, thin = Thin, model = Model) {
  G1 = to2d(G1)
  G2 = to2d(G2)
  
  S1 = G1[, 1:(ncol(G1)-2), drop=FALSE]
  S2 = G2[, 1:(ncol(G2)-2), drop=FALSE]
  
  return(K(thin, model, S1, S2))
}


#' Computing the pairwise shadow effect of events in G on events in Gt.
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return Shadow(gt, g), gt in Gt, g in G: Matrix of shape (N_Gt, N_G),
#' the probability of gt being shadowed by g.

"shadowMat" <- function(Gt, G, thin = Thin, model = Model) {
  Gt = to2d(Gt)
  G = to2d(G)
  kernel = kernelMat(Gt, G, thin, model)
  
  tGt = Gt[, ncol(Gt)-1]
  tG = G[, ncol(G)-1] # time tags
  if_after = outer(tGt, tG, FUN = ">") * 1 # if events in Gt happens after events in G
  
  return(if_after * kernel)
}


#' min separation between events in G (max value for thinning radius when hardcore)

"minSep" <- function(G, model = Model, MAX=NULL) {
  if(nrow(G) <= 1) { 
    return(MAX) 
  } else {
    distmat <- pdist(model, G[, 1:(ncol(G)-2), drop=FALSE], G[, 1:(ncol(G)-2), drop=FALSE])
    diag(distmat) <- Inf
    return(min(distmat))
  }
}


#' max separation between events in G and the corresponding events thinned by 
#' them in Gt (min value for thinning radius when hardcore) 

"maxSep" <- function(G, Gt, thin = Thin, model = Model) {
  if(nrow(Gt) < 1) { 
    return(0.0) 
  } else {
    s = shadowMat(Gt, G, thin, model) * pdist(model, Gt[, 1:(ncol(Gt)-2), drop=FALSE],
                                       G[, 1:(ncol(G)-2), drop=FALSE])
    return(max(s))
  }
}


#' Computing the log probability of keeping each event in Gt when shadowed by G.
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return lnp(keep gt when shadowed by G), gt in Gt: Vector of length N_Gt

"lnpKeep" <- function(Gt, G, thin = Thin, model = Model) {
  shadows = shadowMat(Gt, G, thin, model)
  lnp_keep = rowSums(log(1.0 - shadows))
  
  return(lnp_keep)
}


#' Computing the probability of keeping each event in Gt when shadowed by G.
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return p(keep gt when shadowed by G), gt in Gt: Vector of length N_Gt

"pKeep" <- function(Gt, G, thin = Thin, model = Model) {
  return(exp(lnpKeep(Gt, G, thin, model)))
}


#' Perform Matern thinning on events in F_.
#' @param F_ Matrix of shape (N_F, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return G, Gt. Matrix of shape (N_G, d+2) and (N_Gt, d+2)

"maternThin" <- function(F_, thin = Thin, model = Model) {
  F_ = to2d(F_)
  G = F_[order(F_[,ncol(F_)-1]), , drop = FALSE]
  Gt = NULL
  shadows <- shadowMat(G, G, thin, model)
  
  i <- 1
  while(i <= nrow(G)) {
    p_thin <- if((i+1)<=nrow(shadows)) shadows[(i+1):nrow(shadows), i] else NULL
    if_thin <- c(rep(FALSE, i), runif(length(p_thin)) < p_thin)
    Gt <- rbind(Gt, G[if_thin, , drop = FALSE])
    G <- G[!if_thin, , drop = FALSE]
    shadows <- shadows[!if_thin, !if_thin, drop = FALSE]
    i <- i + 1
  }
  
  return(list(G = G, Gt = Gt))
}


#' The log joint probability of (G, Gt) with mu and some constants ignored.
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param rate Numeric; Poisson mean intensity of F_
#' @param thin Thin
#' @param model Model
#' @param positive Logical; If true, number of events N is sampled conditioning on N > 0.
#' 
#' @return p(G, Gt).

"lnpMatern" <- function(G, Gt, rate, thin = Thin, model = Model, positive = TRUE) {
  # lnp below can be -Inf, (p = 0), and it doesn't cause any problem.
  suppressWarnings({
    N_F = nrow(G) + nrow(Gt)
    if(positive && N_F == 0) {
      return(-Inf) # lnp = -Inf -> p = 0
    }
    
    lnp_N = N_F * log(rate) # p(N) ~ PoissonP. no N! as time tags T provides ordering
    lnp_keep_G = sum(lnpKeep(G, G, thin, model)) # keep G
    lnp_thin_Gt = sum(log(1.0 - pKeep(Gt, G, thin, model))) # thin Gt
    lnp = -rate + lnp_N + lnp_keep_G + lnp_thin_Gt + ifelse(positive, (-log(1.0 - exp(-rate))), 0.0)
    
    return(lnp)
  })
}


#-------------------------------------------------------------------------------
#' GIBBS POSTERIOR UPDATES

#' Updating Gt given G.
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param rate Numeric; Poisson mean intensity of F
#' @param thin Thin
#' @param model Model
#' 
#' @return Gt. Matrix of shape (N_Gt, d+2)

"updateGt" <- function(G, rate, thin = Thin, model = Model) {
  G = to2d(G)
  Gt1 = samplePoissonEvents(model, rate=rate, positive=FALSE) # candidates for Gt
  p_thin = 1.0 - pKeep(Gt1, G, thin, model) # probability of being thinned
  if_thin = (runif(nrow(Gt1)) < p_thin)
  Gt = Gt1[if_thin, , drop=FALSE]
  
  return(Gt)
}


#' Updating time tags (T, or G[:, ncol(G)-1]) of events in G
#' given locations Theta and Gt
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' 
#' @return G with newly updated T (G[,ncol(G)-1])

"updateTimes" <- function(G, Gt, thin = Thin, model = Model) {
  G = to2d(G)
  Gt = to2d(Gt)
  
  # when either G or Gt has no event
  if(nrow(G) == 0) {
    return(G)
  }
  if(nrow(Gt) == 0) {
    TG_new = runif(nrow(G)) # from the prior
    G[, ncol(G)-1] = TG_new
    return(G)
  }
  
  # sort the time tags from low to high in Gt
  Gt = Gt[order(Gt[, ncol(Gt)-1]), , drop = FALSE]
  grid = c(0.0, Gt[, ncol(Gt)-1], 1.0) # grid created by time tags of events in Gt
  
  for(k in seq(nrow(G))) { # getting t_new for each g = (s, t, w) in G
    g = G[k,]
    G1 = G[-k, , drop = FALSE] # G - {g}
    
    # p(keep G) is constant, as long as the thinning kernel is symmetric and doesn't depend on t
    # The effect of thinning between g (with t_new) and events in G1 doesn't depend on t_new,
    # as p_keep stays the same no matter which event (g or an event in G1) comes first.
    p_keep_G = 1.0
    
    # p(thin Gt) = (p_pre_g = p(thin by G1) before t_new) * (p_post_g = p(thin by G=G1+g) after t_new)
    p_keep_s = 1.0 - as.vector(t(kernelMat(Gt, g, thin, model))) # the probability of keeping events in Gt by g without considering the time effect, i.e., only the kernel are considered (p_thin by location, s)
    p_keep_G1 = pKeep(Gt, G1, thin, model) # the probability of keeping events in Gt when shadowed by G1
    p_pre_g = c(1, cumprod(1 - p_keep_G1))
    p_post_g = c(rev(cumprod(1 - rev(p_keep_s * p_keep_G1))), 1.0)
    p_thin_Gt = p_pre_g * p_post_g
    
    # p(t_new) = (p(keep G=G1+g) with t_new) * (p(thin Gt) with t_new)
    p_t_new = p_keep_G * p_thin_Gt # p(t_new) for t_new located at each grid
    p_grid = (grid[-1] - grid[-length(grid)]) * p_t_new # p(t_new in grid)
    
    if (sum(p_grid) == 0) {
      stop("Oops! Something went wrong when sampling time tags (total p = 0)")
    }
    
    idx = sample(length(p_grid), size = 1, prob = p_grid / sum(p_grid))
    t_new = runif(1, grid[idx], grid[idx + 1])
    
    G[k, ncol(G)-1] = t_new
  }
  
  return(G)
}


#' Updating weights (W, G[,ncol(G)]) of events in G given data labels Z.
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param Z Vector of length N of int in {1,...,N_G}.
#' @param model Model
#' 
#' @return G with newly updated weights, (W, G[,ncol(G)])

"updateWeights" <- function(G, Z, model = Model) {
  return(updateW(model, G, Z))
}


#' Updating locations (s or theta) in G given data (X and Z) and Gt.
#' 
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param X Matrix of shape (N, dim_x) or Vector of length N when dim_x = 1
#' @param Z Vector of length N of int in {1,...,N_G}.
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param rate Numeric; Poisson mean intensity of F
#' @param thin Thin
#' @param model Model
#' @param ... additional parameters to pass to proposeSk
#' 
#' @return G with newly updated locations, (S,G[,1:(ncol(G)-2)])

"updateLocations" <- function(G, X, Z, Gt, rate, thin = Thin, model = Model, ...) {
  if(is.null(X) || is.null(Z)) {
    return(G)
  }
  
  G = to2d(G)
  X = to2d(X)
  
  for(k in seq(nrow(G))) {
    theta0 = G[k, 1:(ncol(G)-2)]
    lnp0 = lnpMatern(G=G, Gt=Gt, rate=rate, thin=thin, model=model)
    
    temp = proposeSk(model, theta0, X[Z==k, , drop=FALSE], k, ...)
    G[k, 1:(ncol(G)-2)] = temp[[1]]
    ln_ratio = temp[[2]] # propose new s & put it in G
    lnp1 = lnpMatern(G=G, Gt=Gt, rate=rate, thin=thin, model=model)
    
    if (log(runif(1)) > (lnp1 - lnp0 + ln_ratio)) { # rejected
      G[k, 1:(ncol(G)-2)] = theta0
    }
  }
  
  return(G)
}


#' Update thinning parameter.
#' 
#' @param G Matrix of shape (N_G, d+2) or Vector of length (d+2)
#' @param Gt Matrix of shape (N_Gt, d+2) or Vector of length (d+2)
#' @param thin Thin
#' @param model Model
#' @param MAX Numeric (optional); max value for thinning parameter.
#'
#' @return thin, thinning kernel with the updated thinning parameter

"updateThin" <- function(G, Gt, thin = Thin, model = Model, MAX = NULL) {
  eta0 = thin$thin
  lnp0 = lnpMatern(G, Gt, rate=1.0, thin=thin, model=model) # rate=1: acc-prob independent of Poisson rate
  
  temp = propose_eta(thin, m=maxSep(G, Gt, thin, model), M=minSep(G, model, MAX=MAX), inplace=TRUE)
  thin = temp$thin
  delta_lnp = temp$delta_lnp
  
  lnp1 = lnpMatern(G, Gt, rate=1.0, thin=thin, model=model)
  if(log(runif(1)) > (lnp1 - lnp0 + delta_lnp)) { # if not accept, rewind
    thin$thin = eta0
  }
  
  return(thin)
}


#-------------------------------------------------------------------------------
#' RELABELING

#' Relabeling all events f in H = [G, Gt, Ft] one at a time.
#' @param G Matrix of shape (N_G, dimS+2) or Vector of length (dimS+2)
#' @param Gt Matrix of shape (N_Gt, dimS+2) or Vector of length (dimS+2)
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1
#' @param rate Numeric; Poisson mean intensity of F
#' @param augRate Numeric; Poisson mean intensity of the augmented Ft
#' @param thin Thin
#' @param model Model
#' @param positive Logical; If true, number of events N is sampled conditioning on N > 0.
#' @param ... additional parameters for model
#' 
#' @return G, Gt, Ft with events relabelled.

"relabel" <- function(G, Gt, X, rate, augRate, thin = Thin, model = Model, positive = TRUE, ...) {
  suppressWarnings({
    # instantiate Ft
    Ft = samplePoissonEvents(model = model, rate = augRate, positive = FALSE)
    
    LABEL = list(G = 0, Gt = 1, Ft = 2, curr = 3)
    G = to2d(G); Gt = to2d(Gt); Ft = to2d(Ft); X = to2d(X);
    
    labels = c(rep(LABEL$G, nrow(G)),
               rep(LABEL$Gt, nrow(Gt)),
               rep(LABEL$Ft, nrow(Ft))
              )
    
    H = rbind(G, Gt, Ft)
    N_H = nrow(H); N = nrow(X);
    if (N_H == 0) {
      return(list(G = G, Gt = Gt))
    }
    
    # impute additional parameters
    kwargs_H = imputeParm(model, G, Gt, Ft, ...)
    wpx_H = wpX(model, H, X, kwargs_H) # weighted likelihood of each
    
    "lnpX" <- function(v0, v1) {
      # v0 = sum(w, w in G); v1 = [sum( w*p(x|s), (w, s) in G ) for x in X]
      log_v1 <- ifelse(is.na(log(v1)), -Inf, log(v1))
      return(-N * log(v0) + sum(log_v1))
    }
    
    # initialization
    N_G  = nrow(G)
    v0_G = sum(G[,ncol(G)])
    v1_G = colSums(wpx_H[1:nrow(G), ,drop=FALSE])
    
    # iterates through random shuffled indices
    J <- sample(1:N_H)
    for(j in J) {
      e = H[j, ]
      v0_e = H[j, ncol(H)]
      v1_e = wpx_H[j, ] # event k
      
      # remove event j
      if(labels[j] == LABEL$G) {
        if (N_G == 1) {
          next # skip when it is the only event in G
        }
        N_G = N_G - 1
        v0_eG = v0_G
        v1_eG = v1_G
        v0_G = v0_G - v0_e
        v1_G = v1_G - v1_e
      } else {
        v0_eG = v0_G + v0_e
        v1_eG = v1_G + v1_e
      }
      labels[j] = LABEL$curr
      
      G  = H[labels == LABEL$G, , drop=FALSE]
      Gt = H[labels == LABEL$Gt, , drop=FALSE]
      Ft = H[labels == LABEL$Ft, , drop=FALSE]
      
      eG  = rbind(e, G)
      eGt = rbind(e, Gt)
      
      # compute probabilities
      lnpX_G  = lnpX(v0_G, v1_G)
      lnpX_eG = lnpX(v0_eG, v1_eG)
      
      lnp_G  = lnpX_eG + lnpMatern(eG, Gt, rate, thin, model, positive=positive)
      lnp_Gt = lnpX_G + lnpMatern(G, eGt, rate, thin, model, positive=positive)
      lnp_Ft = log(augRate) + lnpX_G + lnpMatern(G, Gt, rate, thin, model, positive=positive)
      
      max_lnp = max(c(lnp_G, lnp_Gt, lnp_Ft))
      p_label = exp(c(lnp_G - max_lnp, lnp_Gt - max_lnp, lnp_Ft - max_lnp))
      p_label = p_label / sum(p_label)
      
      # relabel event j
      ind = sample(c("G", "Gt", "Ft"), size = 1, prob = p_label)
      labels[j] = LABEL[[ind]];
      if (labels[j] == LABEL$G) {
        v0_G = v0_eG
        v1_G = v1_eG
        N_G = N_G + 1
      }
    }
    
    G     = H[labels == LABEL$G, , drop=FALSE]
    Gt    = H[labels == LABEL$Gt, , drop=FALSE]
    parms = subsetParm(model, labels == LABEL$G, kwargs_H)
    
    return(list(G = G, Gt = Gt, parms = parms))
  })
}


#-------------------------------------------------------------------------------
#' SAMPLING

#' Generating samples from the prior.
#' @param rate Numeric; Poisson rate for F
#' @param thin Thin
#' @param model Model
#' @param positive Logical; If true, number of events N is sampled conditioning on N > 0.
#' 
#' @return G, Gt

"samplePrior" <- function(rate, thin = Thin, model = Model, positive = TRUE) {
  F_ = samplePoissonEvents(model, rate=rate, positive=positive)
  temp = maternThin(F_, thin=thin, model=model)
  G = temp$G; Gt = temp$Gt;
  
  return(list(G = G, Gt = Gt))
}


#' The Gibbs sampler
#' @param X Matrix of shape (N, dimX) or Vector of length N when dimX = 1.
#' @param model Model
#' @param thin Thin; thinning kernel
#' @param rate Numeric; primary Poisson rate
#' @param aug Numeric; augmentation factor
#' @param n_iter Integer; number of iterations
#' @param max_thin Numeric; maximum value for the thinning parameter
#' @param show_pbar Logical; whether to show the progress bar with ... Default to be FALSE.
#'
#' @return Posterior samples of G, Gt, Z, (rate, thin, parm), llik


"mrmm" <- function(X, model = Model, thin = Thin, rate = NULL, aug = 5.0,
                   n_iter = 1000, max_thin = NULL, show_pbar = FALSE) {
  suppressWarnings({
    # Pre-processing
    X = to2d(X, col_vec = (model$dimX == 1))
    if(ncol(X) != model$dimX) {
      stop("Dimensionality of X does not match model$dimX")
    }
    infer_thin = is.null(thin$thin)
    infer_rate = is.null(rate)
    
    # Initialization
    if(infer_rate) {
      rate = sampleRate(model)
    }
    augRate = aug * rate
    
    if(infer_thin) {
      thin = sample_eta(thin, inplace=TRUE)$thin
    }
    
    temp = samplePrior(rate, thin, model, positive=TRUE)
    G = temp$G; Gt = temp$Gt;
    parm = sampleParm(model, G) # additional parameters used in the model
    Z = updateZ(model, G, X, parm)
    llik = lnpX(model=model, X=X, G=G, wpX=NULL, parm)
    
    # Gibbs Updates
    Gs          = list() 
    Gts         = list()
    Zs          = list()
    rates       = list()
    thin_parms  = list()
    parms       = list()
    lliks       = list()
    Gdiff       = list()
    
    cat(sprintf("Generating MRMM posterior samples \n"))
    if(show_pbar) { pb <- txtProgressBar(min = 1, max = n_iter, style=3) }
    for(iter in 1:n_iter) {
      if (infer_rate) {
        rate = updateRate(model, G, Gt, rate)
        augRate = aug * rate
        rates[[iter]] = rate
      }
      
      if (infer_thin) {
        thin = updateThin(G, Gt, thin, model=model, MAX=max_thin)
        thin_parms[[iter]]  = thin$thin
      }
      
      Gt = updateGt(G, rate=rate, thin=thin, model=model)
      G = updateTimes(G, Gt, thin=thin, model=model)
      G = updateWeights(G, Z, model=model)
      G = updateLocations(G, X, Z, Gt, rate=rate, thin=thin, model=model, parm)
      
      G.pre = G
      temp = relabel(G, Gt, X=X, rate=rate, augRate=augRate, 
                     thin=thin, model=model, positive=TRUE, parm)
      G = temp$G
      Gt = temp$Gt
      parm = temp$parm
      Gdiff[[iter]] = (2 * nrow(unique(rbind(G.pre, G))) 
                       - nrow(unique(G.pre)) - nrow(unique(G)))
      Z = updateZ(model=model, G, X, parm)
      
      if (infer_parm(model)) {
        parm = updateParm(model, G, X, Z, parm)
        parms[[iter]] = parm
      }
      
      llik = lnpX(model=model, X=X, G=G, wpX=NULL, parm)
      
      # Record Posterior Samples
      Gs[[iter]]    = G
      Gts[[iter]]   = Gt
      Zs[[iter]]    = Z
      lliks[[iter]] = llik
      
      ## Update Progress bar
      if(show_pbar) { setTxtProgressBar(pb,iter) }
    }
    
    cat(sprintf("\nMCMC is done! \n"))
    
    out <- NULL
    out$G          = Gs
    out$Gt         = Gts
    out$Z          = Zs
    out$rate       = rates
    out$thin_parm  = thin_parms
    out$parm       = parms
    out$llik       = lliks
    out$Gdiff      = Gdiff
    
    return(out)
  })
}


# "mrmm" <- function(X, model = Model, thin = Thin, rate = NULL, aug = 5.0,
#                    n_iter = 1000, max_thin = NULL, show_pbar = FALSE) {
#   suppressWarnings({
#     # Pre-processing
#     X = to2d(X, col_vec = (model$dimX == 1))
#     if(ncol(X) != model$dimX) {
#       stop("Dimensionality of X does not match model$dimX")
#     }
#     infer_thin = is.null(thin$thin)
#     infer_rate = is.null(rate)
#     
#     # Initialization
#     if(infer_rate) {
#       rate = sampleRate(model)
#     }
#     augRate = aug * rate
#     
#     if(infer_thin) {
#       thin = sample_eta(thin, inplace=TRUE)$thin
#     }
#     
#     temp = samplePrior(rate, thin, model, positive=TRUE)
#     G = temp$G; Gt = temp$Gt;
#     parm = sampleParm(model, G) # additional parameters used in the model
#     Z = updateZ(model, G, X, parm)
#     
#     # Gibbs Updates
#     Gs          = list() 
#     Gts         = list()
#     Zs          = list()
#     rates       = list()
#     thin_parms  = list()
#     parms       = list()
#     Gdiff       = list()
#     
#     cat(sprintf("Generating MRMM posterior samples \n"))
#     if(show_pbar) { pb <- txtProgressBar(min = 1, max = n_iter, style=3) }
#     for(iter in 1:n_iter) {
#       if (infer_rate) {
#         rate = updateRate(model, G, Gt, rate)
#         augRate = aug * rate
#         rates[[iter]] = rate
#       }
#       
#       if (infer_thin) {
#         thin = updateThin(G, Gt, thin, model=model, MAX=max_thin)
#         thin_parms[[iter]]  = thin$thin
#       }
#       
#       Gt = updateGt(G, rate=rate, thin=thin, model=model)
#       G = updateTimes(G, Gt, thin=thin, model=model)
#       G = updateWeights(G, Z, model=model)
#       G = updateLocations(G, X, Z, Gt, rate=rate, thin=thin, model=model, parm)
#       
#       G.pre = G
#       temp = relabel(G, Gt, X=X, rate=rate, augRate=augRate, 
#                      thin=thin, model=model, positive=TRUE, parm)
#       G = temp$G
#       Gt = temp$Gt
#       parm = temp$parm
#       Gdiff[[iter]] = (2 * nrow(unique(rbind(G.pre, G))) 
#                        - nrow(unique(G.pre)) - nrow(unique(G)))
#       Z = updateZ(model=model, G, X, parm)
#       
#       if (infer_parm(model)) {
#         parm = updateParm(model, G, X, Z, parm)
#         parms[[iter]] = parm
#       }
#       
#       # Record Posterior Samples
#       Gs[[iter]]  = G
#       Gts[[iter]] = Gt
#       Zs[[iter]]  = Z
#       
#       ## Update Progress bar
#       if(show_pbar) { setTxtProgressBar(pb,iter) }
#     }
#     
#     cat(sprintf("\nMCMC is done! \n"))
#     
#     out <- NULL
#     out$G          = Gs
#     out$Gt         = Gts
#     out$Z          = Zs
#     out$rate       = rates
#     out$thin_parm  = thin_parms
#     out$parm       = parms
#     out$Gdiff      = Gdiff
#     
#     return(out)
#   })
# }


